// Tell emacs that this is a C++ source
// -*- C++ -*-.
#ifndef G4TPC_PHG4TPCGARFIELDLUT_H
#define G4TPC_PHG4TPCGARFIELDLUT_H

#include <array>
#include <cstdint>
#include <iosfwd>
#include <memory>
#include <string>

class TDirectory;

/*!
 * \brief Simulation consumer of a deterministic PHGarfield forward-drift LUT.
 *
 * Reads the schema-9 "PHG4TpcGarfieldAdaptiveTransportLUT" written by
 * PHGarfieldForwardMapGenerator (calibrations/tpc/TpcForwardTransport).
 * For an ionization point in TPC-envelope local coordinates (cm) it returns
 * the deterministic endpoint at the readout plane, as delta r and r0*delta phi,
 * and the absolute Garfield drift duration (ns). Diffusion is not included;
 * PHG4TpcElectronDrift adds it on top of the deterministic endpoint.
 *
 * The LUT certifies most cells to its interpolation guard. The remaining
 * (noncertified) leaves are handled according to NonCertifiedPolicy:
 *  - DirectFallback: drift the point directly with PHGarfieldForwardTransport,
 *    configured from (and verified against) the inputs recorded in the LUT.
 *  - RelaxedInterpolation: interpolate noncertified leaves whose corner values
 *    are usable; discard the rest.
 *  - Discard: interpolate certified leaves only; discard all other sources.
 * Discards are counted separately and are never reported as physical losses.
 *
 * The header deliberately avoids TpcForwardTransport headers so that ROOT
 * macros can use the enums without parsing the transport library.
 */
class PHG4TpcGarfieldLut
{
 public:
  enum class NonCertifiedPolicy : int
  {
    DirectFallback = 0,
    RelaxedInterpolation = 1,
    Discard = 2
  };

  enum class Status : int
  {
    Reached = 0,        //!< deterministic endpoint available
    Lost = 1,           //!< physical loss found by direct Garfield transport
    PolicyDiscard = 2,  //!< not transported because of the noncertified policy
    Outside = 3,        //!< source point outside the gas volume of the LUT
    Error = 4           //!< malformed LUT value or fatal direct-transport failure
  };

  struct Sample
  {
    Status status{Status::Error};
    double delta_r_cm{0.};     //!< endpoint radius minus source radius
    double delta_rphi_cm{0.};  //!< source radius times endpoint-minus-source phi
    double drift_time_ns{0.};  //!< absolute drift duration from source to readout
  };

  //! Physical configuration recorded in the LUT metadata
  struct Metadata
  {
    int schema_version{0};
    std::string schema_name;
    std::string configuration_label;
    std::string configuration_fingerprint;
    std::string field_model;

    unsigned int phi_nodes{0};
    unsigned int radial_nodes{0};
    unsigned int longitudinal_nodes{0};
    double gas_inner_radius_cm{0.};
    double gas_outer_radius_cm{0.};
    double central_membrane_half_width_cm{0.};
    double readout_abs_z_cm{0.};

    double integration_step_ns{0.};
    double nominal_phg4_drift_velocity_cm_per_ns{0.};
    double maximum_drift_time_ns{0.};
    double guard_um{0.};
    double scale_zero_reference_time_side0_ns{0.};
    double scale_zero_reference_time_side1_ns{0.};
    double scale_zero_maximum_time_mismatch{0.};

    double tpc_place_x_cm{0.};
    double tpc_place_y_cm{0.};
    double tpc_place_z_cm{0.};
    double tpc_rotation_x_rad{0.};
    double tpc_rotation_y_rad{0.};
    double tpc_rotation_z_rad{0.};

    double nominal_electric_field_vcm{0.};
    double space_charge_scale_side0{0.};
    double space_charge_scale_side1{0.};
    std::array<double, 2> frame_charge_scale{{0., 0.}};
    std::array<double, 2> cm_field_factor{{1., 1.}};
    std::array<double, 4> field_cage_offsets_v{{0., 0., 0., 0.}};
    bool use_ifc_voltage_distortion{false};
    bool use_ofc_voltage_distortion{false};

    bool zero_magnetic_field{false};
    double magnetic_field_scale{0.};
    std::string magnetic_field_map;
    std::string magnetic_field_map_md5;
    std::string gas_file;
    std::string gas_file_md5;
    std::string electric_field_map;
    std::string electric_field_map_md5;
    std::array<std::string, 2> electric_field_map_3d{};
    std::array<std::string, 2> electric_field_map_3d_md5{};
    std::string frame_field_map;
    std::string frame_field_map_md5;
    std::array<std::string, 2> frame_field_map_3d{};
    std::array<std::string, 2> frame_field_map_3d_md5{};

    std::uint64_t leaf_count{0};
    std::uint64_t noncertified_leaf_count{0};
  };

  //! Query counters. One query is one deterministic source point.
  struct Counters
  {
    unsigned long long queries{0};
    unsigned long long readout_plane{0};
    unsigned long long certified{0};
    unsigned long long relaxed{0};
    unsigned long long direct_reached{0};
    unsigned long long direct_lost{0};
    unsigned long long direct_outside{0};
    unsigned long long discard_uncertified{0};
    unsigned long long discard_mixed{0};
    unsigned long long discard_sampled_all_lost{0};
    unsigned long long discard_numerical{0};
    unsigned long long outside{0};
    unsigned long long errors{0};
  };

  PHG4TpcGarfieldLut();
  ~PHG4TpcGarfieldLut();
  PHG4TpcGarfieldLut(const PHG4TpcGarfieldLut &) = delete;
  PHG4TpcGarfieldLut &operator=(const PHG4TpcGarfieldLut &) = delete;
  PHG4TpcGarfieldLut(PHG4TpcGarfieldLut &&) = delete;
  PHG4TpcGarfieldLut &operator=(PHG4TpcGarfieldLut &&) = delete;

  //!@name configuration, before Init
  //@{
  void set_filename(const std::string &filename) { m_filename = filename; }
  const std::string &filename() const { return m_filename; }

  void set_noncertified_policy(NonCertifiedPolicy policy) { m_policy = policy; }
  NonCertifiedPolicy noncertified_policy() const { return m_policy; }

  //! Euler step of the direct fallback; <= 0 uses the LUT integration step
  void set_direct_step_ns(double value) { m_direct_step_ns = value; }

  //! Compare the MD5 of every direct-fallback payload with the LUT record
  void set_verify_payloads(bool value) { m_verify_payloads = value; }

  void Verbosity(int value) { m_verbosity = value; }
  int Verbosity() const { return m_verbosity; }
  //@}

  //! Read, validate and (if needed) prepare the direct fallback
  bool Init(std::ostream &error);
  bool is_initialized() const { return m_initialized; }

  //! Deterministic transport of a source point in TPC-envelope local cm
  Sample query(double x_cm, double y_cm, double z_cm) const;

  const Metadata &metadata() const { return m_metadata; }
  const Counters &counters() const { return m_counters; }
  double direct_step_ns() const;

  void print_configuration(std::ostream &os) const;
  void print_summary(std::ostream &os) const;

  static const char *status_name(Status status);
  static const char *policy_name(NonCertifiedPolicy policy);

 private:
  struct Impl;

  bool read_metadata(TDirectory *directory, std::ostream &error);
  bool init_direct_fallback(std::ostream &error);
  Sample direct_query(double r_cm, double phi_rad, double z_cm) const;

  std::string m_filename;
  NonCertifiedPolicy m_policy{NonCertifiedPolicy::DirectFallback};
  double m_direct_step_ns{0.};
  bool m_verify_payloads{true};
  int m_verbosity{0};
  bool m_initialized{false};

  Metadata m_metadata;
  mutable Counters m_counters;
  std::unique_ptr<Impl> m_impl;
};

#endif  // G4TPC_PHG4TPCGARFIELDLUT_H
