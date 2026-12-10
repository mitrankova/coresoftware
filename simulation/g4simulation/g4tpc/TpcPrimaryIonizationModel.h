// Tell emacs that this is a C++ source
// -*- C++ -*-.
#ifndef G4TPC_TPCPRIMARYIONIZATIONMODEL_H
#define G4TPC_TPCPRIMARYIONIZATIONMODEL_H

#include <vector>

/**
 * Fast, path-length-based, MIP-calibrated TPC primary-ionization model for
 * non-electron charged particles. PHG4TpcElectronDrift retains its established
 * energy-deposit response for electrons and positrons.
 *
 * The model supplies the mean primary-cluster density for a gas mixture and
 * samples the number of electrons in one primary cluster. Random-number
 * generation remains the responsibility of the caller so that this class is
 * deterministic and independently testable.
 */
class TpcPrimaryIonizationModel
{
 public:
  struct GasFractions
  {
    double argon{0.0};
    double cf4{0.0};
    double isobutane{0.0};
  };

  static constexpr unsigned int maximum_cluster_size = 384;

  /**
   * max_cluster_size truncates the cluster-size distribution (and renormalizes
   * it). Large clusters are delta electrons; when Geant4 tracks delta electrons
   * above its production cut explicitly, set this to E_cut / W so that each
   * delta electron is counted once: below the cut inside a cluster, above it
   * as a Geant4 track. The default keeps the full table (up to 384 electrons).
   */
  explicit TpcPrimaryIonizationModel(const GasFractions &fractions,
                                     unsigned int max_cluster_size = maximum_cluster_size);

  [[nodiscard]] unsigned int max_cluster_size() const { return m_maxClusterSize; }
  //! fraction of the electrons of the full table removed by the truncation
  [[nodiscard]] double truncated_charge_fraction() const { return m_truncatedChargeFraction; }

  [[nodiscard]] double primary_clusters_per_cm() const
  {
    return m_primaryClustersPerCm;
  }

  [[nodiscard]] double mean_primary_clusters(const double path_length_cm) const;
  [[nodiscard]] unsigned int sample_cluster_size(const double uniform_01) const;
  [[nodiscard]] double mean_cluster_size() const;

  /**
   * Optional velocity dependence of the primary-cluster density.
   * The path-length model above is calibrated at minimum ionization and has
   * no beta*gamma dependence. This Bethe-Bloch-shaped factor, normalized to 1
   * at its minimum, restores the 1/beta^2 rise of slow particles and the
   * relativistic rise:
   *   f(bg) = [ln(2 m_e c^2 bg^2 / I) - beta^2] / beta^2 / f_min
   * bg is limited to [minimum_betagamma, plateau_betagamma] (the upper limit
   * acts as a simple density-effect plateau), and f to maximum_factor.
   */
  class BetheBlochScaling
  {
   public:
    BetheBlochScaling(double mean_excitation_ev, double plateau_betagamma);
    [[nodiscard]] double factor(double betagamma) const;
    [[nodiscard]] double minimum_betagamma() const { return m_bgAtMinimum; }

    static constexpr double minimum_betagamma_limit = 0.05;
    static constexpr double maximum_factor = 50.0;

   private:
    [[nodiscard]] double shape(double betagamma) const;
    double m_logConst{0.0};  // 2 m_e c^2 / I
    double m_plateau{1000.0};
    double m_norm{1.0};
    double m_bgAtMinimum{3.5};
  };

 private:
  double m_primaryClustersPerCm{0.0};
  unsigned int m_maxClusterSize{maximum_cluster_size};
  double m_truncatedChargeFraction{0.0};
  std::vector<double> m_clusterSizeCdf;
};

#endif  // G4TPC_TPCPRIMARYIONIZATIONMODEL_H
