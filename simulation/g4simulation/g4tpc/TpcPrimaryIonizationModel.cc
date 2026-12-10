#include "TpcPrimaryIonizationModel.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <stdexcept>
#include <vector>

namespace
{
  constexpr double argon_primary_clusters_per_cm = 23.0;
  constexpr double cf4_primary_clusters_per_cm = 51.0;
  constexpr double isobutane_primary_clusters_per_cm = 84.0;

  // Measured single-cluster electron multiplicities for Ar and CH4:
  // H. Fischle, J. Heintze, B. Schmidt, Nucl. Instrum. Meth. A 301
  // (1991) 202-214, doi:10.1016/0168-9002(91)90460-8.
  constexpr std::array<double, 19> argon_cluster_probabilities = {
      0.656, 0.150, 0.064, 0.035, 0.0225, 0.0155, 0.0105,
      0.0081, 0.0061, 0.0049, 0.0039, 0.0030, 0.0025, 0.0020,
      0.0016, 0.0012, 0.00095, 0.00075, 0.00063};

  constexpr std::array<double, 19> methane_cluster_probabilities = {
      0.786, 0.120, 0.034, 0.016, 0.0095, 0.0060, 0.0044,
      0.0034, 0.0027, 0.0021, 0.0017, 0.0013, 0.0010, 0.0008,
      0.0006, 0.00050, 0.00042, 0.00037, 0.00033};

  template <std::size_t Size>
  std::vector<double> build_cluster_probabilities(
      const std::array<double, Size> &measured)
  {
    std::vector<double> probabilities(
        TpcPrimaryIonizationModel::maximum_cluster_size + 1, 0.0);

    double measured_sum = 0.0;
    for (std::size_t index = 0; index < measured.size(); ++index)
    {
      probabilities[index + 1] = measured[index];
      measured_sum += measured[index];
    }

    if (!(measured_sum > 0.0 && measured_sum <= 1.0))
    {
      throw std::logic_error("invalid measured TPC cluster-size probabilities");
    }

    // The published table is used through n=19. Allocate its remaining
    // probability to a truncated 1/n^2 tail through the explicit cutoff.
    constexpr unsigned int tail_begin = Size + 1;
    double inverse_square_sum = 0.0;
    for (unsigned int size = tail_begin;
         size <= TpcPrimaryIonizationModel::maximum_cluster_size;
         ++size)
    {
      inverse_square_sum += 1.0 / static_cast<double>(size * size);
    }

    const double tail_normalization =
        (1.0 - measured_sum) / inverse_square_sum;
    for (unsigned int size = tail_begin;
         size <= TpcPrimaryIonizationModel::maximum_cluster_size;
         ++size)
    {
      probabilities[size] =
          tail_normalization / static_cast<double>(size * size);
    }

    return probabilities;
  }
}  // namespace

TpcPrimaryIonizationModel::TpcPrimaryIonizationModel(
    const GasFractions &fractions, const unsigned int max_cluster_size)
  : m_maxClusterSize(max_cluster_size)
{
  if (m_maxClusterSize < 1 || m_maxClusterSize > maximum_cluster_size)
  {
    throw std::invalid_argument(
        "TPC primary-ionization maximum cluster size must be in [1, 384]");
  }
  const std::array<double, 3> values = {
      fractions.argon, fractions.cf4, fractions.isobutane};
  for (const double fraction : values)
  {
    if (!std::isfinite(fraction) || fraction < 0.0)
    {
      throw std::invalid_argument(
          "TPC primary-ionization gas fractions must be finite and nonnegative");
    }
  }

  const double fraction_sum =
      fractions.argon + fractions.cf4 + fractions.isobutane;
  if (!std::isfinite(fraction_sum) || std::abs(fraction_sum - 1.0) > 1.e-6)
  {
    throw std::invalid_argument(
        "TPC primary-ionization gas fractions must sum to one");
  }

  const double argon_weight =
      fractions.argon * argon_primary_clusters_per_cm;
  const double cf4_weight = fractions.cf4 * cf4_primary_clusters_per_cm;
  const double isobutane_weight =
      fractions.isobutane * isobutane_primary_clusters_per_cm;
  m_primaryClustersPerCm = argon_weight + cf4_weight + isobutane_weight;

  if (!(m_primaryClustersPerCm > 0.0))
  {
    throw std::invalid_argument(
        "TPC primary-ionization gas mixture has zero cluster density");
  }

  const auto argon_probabilities =
      build_cluster_probabilities(argon_cluster_probabilities);
  const auto methane_probabilities =
      build_cluster_probabilities(methane_cluster_probabilities);

  // No validated CF4 or isobutane table is supplied by this first model.
  // CF4 therefore uses the Ar shape and isobutane uses CH4 as an explicit
  // proxy. Each component is weighted by its contribution to the primary
  // cluster density rather than by volume fraction alone.
  const double argon_shape_weight =
      (argon_weight + cf4_weight) / m_primaryClustersPerCm;
  const double methane_shape_weight =
      isobutane_weight / m_primaryClustersPerCm;

  m_clusterSizeCdf.resize(maximum_cluster_size + 1, 0.0);
  double cumulative_probability = 0.0;
  for (unsigned int size = 1; size <= maximum_cluster_size; ++size)
  {
    cumulative_probability +=
        argon_shape_weight * argon_probabilities[size] +
        methane_shape_weight * methane_probabilities[size];
    m_clusterSizeCdf[size] = cumulative_probability;
  }
  m_clusterSizeCdf[maximum_cluster_size] = 1.0;

  // optional truncation of the delta-electron tail (renormalized)
  if (m_maxClusterSize < maximum_cluster_size)
  {
    const double full_mean = mean_cluster_size();
    const double kept = m_clusterSizeCdf[m_maxClusterSize];
    if (!(kept > 0.0))
    {
      throw std::logic_error("TPC primary-ionization truncation removes every cluster size");
    }
    double kept_charge = 0.0;
    double previous_cdf = 0.0;
    for (unsigned int size = 1; size <= m_maxClusterSize; ++size)
    {
      kept_charge += static_cast<double>(size) * (m_clusterSizeCdf[size] - previous_cdf);
      previous_cdf = m_clusterSizeCdf[size];
    }
    m_truncatedChargeFraction = 1.0 - kept_charge / full_mean;
    // the removed clusters are the ones Geant4 now produces as delta electrons:
    // drop them from the cluster density and keep the size distribution of the rest
    m_primaryClustersPerCm *= kept;
    for (unsigned int size = 1; size <= maximum_cluster_size; ++size)
    {
      m_clusterSizeCdf[size] = (size < m_maxClusterSize) ? m_clusterSizeCdf[size] / kept : 1.0;
    }
  }
}

double TpcPrimaryIonizationModel::mean_primary_clusters(
    const double path_length_cm) const
{
  if (!std::isfinite(path_length_cm) || path_length_cm < 0.0)
  {
    throw std::invalid_argument(
        "TPC primary-ionization path length must be finite and nonnegative");
  }
  return m_primaryClustersPerCm * path_length_cm;
}

unsigned int TpcPrimaryIonizationModel::sample_cluster_size(
    const double uniform_01) const
{
  if (!std::isfinite(uniform_01) || uniform_01 < 0.0 || uniform_01 >= 1.0)
  {
    throw std::invalid_argument(
        "TPC cluster-size random variate must lie in [0, 1)");
  }

  const auto found = std::lower_bound(
      std::next(m_clusterSizeCdf.begin()),
      m_clusterSizeCdf.end(),
      uniform_01);
  return static_cast<unsigned int>(
      std::distance(m_clusterSizeCdf.begin(), found));
}

TpcPrimaryIonizationModel::BetheBlochScaling::BetheBlochScaling(
    const double mean_excitation_ev, const double plateau_betagamma)
  : m_logConst(2.0 * 0.51099895e6 / mean_excitation_ev)
  , m_plateau(plateau_betagamma)
{
  if (!std::isfinite(mean_excitation_ev) || mean_excitation_ev <= 0.0 ||
      !std::isfinite(plateau_betagamma) || plateau_betagamma <= 10.0)
  {
    throw std::invalid_argument(
        "TPC primary-cluster beta*gamma scaling: need I > 0 eV and plateau beta*gamma > 10");
  }
  // locate the minimum of the shape (logarithmic scan, then refine)
  double best_bg = 3.5;
  double best = shape(best_bg);
  for (double lbg = 0.0; lbg <= 2.0; lbg += 0.001)
  {
    const double bg = std::pow(10.0, lbg);
    const double v = shape(bg);
    if (v < best)
    {
      best = v;
      best_bg = bg;
    }
  }
  m_norm = best;
  m_bgAtMinimum = best_bg;
}

double TpcPrimaryIonizationModel::BetheBlochScaling::shape(const double betagamma) const
{
  const double bg = std::clamp(betagamma, minimum_betagamma_limit, m_plateau);
  const double beta2 = bg * bg / (1.0 + bg * bg);
  return (std::log(m_logConst * bg * bg) - beta2) / beta2;
}

double TpcPrimaryIonizationModel::BetheBlochScaling::factor(const double betagamma) const
{
  if (!std::isfinite(betagamma) || betagamma <= 0.0)
  {
    return maximum_factor;
  }
  return std::min(shape(betagamma) / m_norm, maximum_factor);
}

double TpcPrimaryIonizationModel::mean_cluster_size() const
{
  double previous_cdf = 0.0;
  double mean = 0.0;
  for (unsigned int size = 1; size <= maximum_cluster_size; ++size)
  {
    const double probability = m_clusterSizeCdf[size] - previous_cdf;
    mean += static_cast<double>(size) * probability;
    previous_cdf = m_clusterSizeCdf[size];
  }
  return mean;
}
