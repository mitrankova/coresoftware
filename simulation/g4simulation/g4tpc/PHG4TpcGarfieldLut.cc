#include "PHG4TpcGarfieldLut.h"

#include <tpcforwardtransport/PHGarfieldAdaptiveMap.h>
#include <tpcforwardtransport/PHGarfieldCompactMap.h>
#include <tpcforwardtransport/PHGarfieldForwardMap.h>
#include <tpcforwardtransport/PHGarfieldForwardTransport.h>

#include <TDirectory.h>
#include <TFile.h>
#include <TNamed.h>
#include <TObject.h>
#include <TParameter.h>

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <iostream>
#include <memory>
#include <numbers>
#include <sstream>
#include <string>

namespace
{
  constexpr double kTolerance = 1.0e-9;
  constexpr const char *kMetadataPath = "GarfieldFullTransport/Metadata";
  constexpr const char *kRuntimePath = "GarfieldFullTransport/Runtime";

  using LeafClass = PHGarfieldAdaptiveMap::LeafClass;

  // TParameter and TNamed objects returned by TDirectoryFile::Get are not
  // attached to the directory, so the caller owns them.
  template <class T>
  bool read_parameter(TDirectory *directory, const char *name, T &value, std::ostream &error, bool required = true)
  {
    std::unique_ptr<TObject> object(directory->Get(name));
    const auto *parameter = dynamic_cast<const TParameter<T> *>(object.get());
    if (!parameter)
    {
      if (required)
      {
        error << "PHG4TpcGarfieldLut: missing or incorrectly typed LUT metadata '" << name << "'\n";
      }
      return !required;
    }
    value = parameter->GetVal();
    return true;
  }

  bool read_text(TDirectory *directory, const char *name, std::string &value, std::ostream &error, bool required = true)
  {
    std::unique_ptr<TObject> object(directory->Get(name));
    const auto *named = dynamic_cast<const TNamed *>(object.get());
    if (!named)
    {
      if (required)
      {
        error << "PHG4TpcGarfieldLut: missing LUT metadata text '" << name << "'\n";
      }
      return !required;
    }
    value = named->GetTitle();
    return true;
  }

  bool finite_values(std::initializer_list<double> values)
  {
    return std::all_of(values.begin(), values.end(), [](double v)
                       { return std::isfinite(v); });
  }

  double canonical_phi(double phi)
  {
    constexpr double two_pi = 2. * std::numbers::pi;
    phi = std::fmod(phi, two_pi);
    if (phi < 0.)
    {
      phi += two_pi;
    }
    if (phi >= two_pi)
    {
      phi = 0.;
    }
    return phi;
  }
}  // namespace

//____________________________________________________________________________
struct PHG4TpcGarfieldLut::Impl
{
  PHGarfieldCompactMap::Data data;
  std::unique_ptr<PHGarfieldForwardTransport> direct;
};

//____________________________________________________________________________
PHG4TpcGarfieldLut::PHG4TpcGarfieldLut()
  : m_impl(std::make_unique<Impl>())
{
}

PHG4TpcGarfieldLut::~PHG4TpcGarfieldLut() = default;

//____________________________________________________________________________
const char *PHG4TpcGarfieldLut::status_name(const Status status)
{
  switch (status)
  {
  case Status::Reached:
    return "Reached";
  case Status::Lost:
    return "Lost";
  case Status::PolicyDiscard:
    return "PolicyDiscard";
  case Status::Outside:
    return "Outside";
  case Status::Error:
    return "Error";
  }
  return "Unknown";
}

const char *PHG4TpcGarfieldLut::policy_name(const NonCertifiedPolicy policy)
{
  switch (policy)
  {
  case NonCertifiedPolicy::DirectFallback:
    return "DirectFallback";
  case NonCertifiedPolicy::RelaxedInterpolation:
    return "RelaxedInterpolation";
  case NonCertifiedPolicy::Discard:
    return "Discard";
  }
  return "Unknown";
}

double PHG4TpcGarfieldLut::direct_step_ns() const
{
  return m_direct_step_ns > 0. ? m_direct_step_ns : m_metadata.integration_step_ns;
}

//____________________________________________________________________________
bool PHG4TpcGarfieldLut::read_metadata(TDirectory *directory, std::ostream &error)
{
  auto &m = m_metadata;
  m = Metadata{};

  std::string transport_contract;
  std::string coordinate_frame;
  int phi_nodes = 0;
  int radial_nodes = 0;
  int longitudinal_nodes = 0;
  int zero_field = 0;
  int use_ifc = 0;
  int use_ofc = 0;
  std::string canonical_configuration;

  bool ok = read_text(directory, "schema_name", m.schema_name, error) &&
            read_parameter(directory, "schema_version", m.schema_version, error);
  if (!ok)
  {
    return false;
  }
  if (m.schema_name != PHGarfieldCompactMap::SchemaName ||
      m.schema_version != PHGarfieldCompactMap::SchemaVersion)
  {
    error << "PHG4TpcGarfieldLut: unsupported LUT format '" << m.schema_name << "' schema "
          << m.schema_version << "; this build reads '" << PHGarfieldCompactMap::SchemaName
          << "' schema " << PHGarfieldCompactMap::SchemaVersion
          << " written by PHGarfieldForwardMapGenerator. Older experimental LUTs must be regenerated.\n";
    return false;
  }

  ok = read_text(directory, "transport_contract", transport_contract, error) &&
       read_text(directory, "coordinate_frame", coordinate_frame, error) &&
       read_text(directory, "field_model", m.field_model, error) &&
       read_text(directory, "configuration_label", m.configuration_label, error, false) &&
       read_text(directory, "configuration_fingerprint_fnv1a64", m.configuration_fingerprint, error) &&
       read_text(directory, "canonical_configuration", canonical_configuration, error) &&
       read_parameter(directory, "phi_nodes", phi_nodes, error) &&
       read_parameter(directory, "radial_nodes", radial_nodes, error) &&
       read_parameter(directory, "longitudinal_nodes", longitudinal_nodes, error) &&
       read_parameter(directory, "gas_inner_radius_cm", m.gas_inner_radius_cm, error) &&
       read_parameter(directory, "gas_outer_radius_cm", m.gas_outer_radius_cm, error) &&
       read_parameter(directory, "central_membrane_half_width_cm", m.central_membrane_half_width_cm, error) &&
       read_parameter(directory, "readout_abs_z_cm", m.readout_abs_z_cm, error) &&
       read_parameter(directory, "integration_step_ns", m.integration_step_ns, error) &&
       read_parameter(directory, "nominal_phg4_drift_velocity_cm_per_ns", m.nominal_phg4_drift_velocity_cm_per_ns, error) &&
       read_parameter(directory, "scale_zero_reference_time_side0_ns", m.scale_zero_reference_time_side0_ns, error) &&
       read_parameter(directory, "scale_zero_reference_time_side1_ns", m.scale_zero_reference_time_side1_ns, error) &&
       read_parameter(directory, "scale_zero_maximum_time_mismatch", m.scale_zero_maximum_time_mismatch, error) &&
       read_parameter(directory, "tpc_place_x_cm", m.tpc_place_x_cm, error) &&
       read_parameter(directory, "tpc_place_y_cm", m.tpc_place_y_cm, error) &&
       read_parameter(directory, "tpc_place_z_cm", m.tpc_place_z_cm, error) &&
       read_parameter(directory, "tpc_rotation_x_rad", m.tpc_rotation_x_rad, error) &&
       read_parameter(directory, "tpc_rotation_y_rad", m.tpc_rotation_y_rad, error) &&
       read_parameter(directory, "tpc_rotation_z_rad", m.tpc_rotation_z_rad, error) &&
       read_parameter(directory, "nominal_electric_field_vcm", m.nominal_electric_field_vcm, error) &&
       read_parameter(directory, "space_charge_scale_side0", m.space_charge_scale_side0, error) &&
       read_parameter(directory, "space_charge_scale_side1", m.space_charge_scale_side1, error) &&
       read_parameter(directory, "magnetic_field_scale", m.magnetic_field_scale, error) &&
       read_parameter(directory, "zero_magnetic_field", zero_field, error) &&
       read_parameter(directory, "use_ifc_voltage_distortion", use_ifc, error) &&
       read_parameter(directory, "use_ofc_voltage_distortion", use_ofc, error) &&
       read_text(directory, "magnetic_field_map", m.magnetic_field_map, error) &&
       read_text(directory, "magnetic_field_map_md5", m.magnetic_field_map_md5, error) &&
       read_text(directory, "gas_file", m.gas_file, error) &&
       read_text(directory, "gas_file_md5", m.gas_file_md5, error) &&
       read_text(directory, "electric_field_map", m.electric_field_map, error) &&
       read_text(directory, "electric_field_map_md5", m.electric_field_map_md5, error) &&
       read_text(directory, "frame_field_map", m.frame_field_map, error) &&
       read_text(directory, "frame_field_map_md5", m.frame_field_map_md5, error);
  for (std::size_t side = 0; ok && side < 2; ++side)
  {
    const std::string tag = "_side" + std::to_string(side);
    ok = read_text(directory, ("electric_field_map_3d" + tag).c_str(), m.electric_field_map_3d[side], error) &&
         read_text(directory, ("electric_field_map_3d_md5" + tag).c_str(), m.electric_field_map_3d_md5[side], error) &&
         read_text(directory, ("frame_field_map_3d" + tag).c_str(), m.frame_field_map_3d[side], error) &&
         read_text(directory, ("frame_field_map_3d_md5" + tag).c_str(), m.frame_field_map_3d_md5[side], error) &&
         read_parameter(directory, ("frame_charge_scale" + tag).c_str(), m.frame_charge_scale[side], error) &&
         read_parameter(directory, ("cm_field_factor" + tag).c_str(), m.cm_field_factor[side], error);
  }
  for (std::size_t index = 0; ok && index < 4; ++index)
  {
    ok = read_parameter(directory, ("field_cage_offset_v_" + std::to_string(index)).c_str(), m.field_cage_offsets_v[index], error);
  }
  if (!ok)
  {
    return false;
  }

  if (transport_contract != PHGarfieldForwardMap::TransportContract || coordinate_frame != "TPC_ENVELOPE_LOCAL")
  {
    error << "PHG4TpcGarfieldLut: unexpected transport contract '" << transport_contract
          << "' or coordinate frame '" << coordinate_frame << "'\n";
    return false;
  }
  if (PHGarfieldForwardMap::Fingerprint(canonical_configuration) != m.configuration_fingerprint)
  {
    error << "PHG4TpcGarfieldLut: the canonical configuration does not match its recorded fingerprint\n";
    return false;
  }
  if (phi_nodes <= 0 || radial_nodes <= 1 || longitudinal_nodes <= 1)
  {
    error << "PHG4TpcGarfieldLut: invalid LUT node counts\n";
    return false;
  }
  m.phi_nodes = static_cast<unsigned int>(phi_nodes);
  m.radial_nodes = static_cast<unsigned int>(radial_nodes);
  m.longitudinal_nodes = static_cast<unsigned int>(longitudinal_nodes);
  m.zero_magnetic_field = zero_field != 0;
  m.use_ifc_voltage_distortion = use_ifc != 0;
  m.use_ofc_voltage_distortion = use_ofc != 0;

  if (!finite_values({m.gas_inner_radius_cm, m.gas_outer_radius_cm, m.central_membrane_half_width_cm,
                      m.readout_abs_z_cm, m.integration_step_ns, m.nominal_phg4_drift_velocity_cm_per_ns,
                      m.scale_zero_maximum_time_mismatch, m.tpc_place_x_cm, m.tpc_place_y_cm, m.tpc_place_z_cm,
                      m.tpc_rotation_x_rad, m.tpc_rotation_y_rad, m.tpc_rotation_z_rad,
                      m.nominal_electric_field_vcm, m.space_charge_scale_side0, m.space_charge_scale_side1,
                      m.magnetic_field_scale}) ||
      m.gas_inner_radius_cm <= 0. || m.gas_outer_radius_cm <= m.gas_inner_radius_cm ||
      m.central_membrane_half_width_cm < 0. || m.readout_abs_z_cm <= m.central_membrane_half_width_cm ||
      m.integration_step_ns <= 0. || m.nominal_phg4_drift_velocity_cm_per_ns <= 0.)
  {
    error << "PHG4TpcGarfieldLut: invalid physical metadata\n";
    return false;
  }
  return true;
}

//____________________________________________________________________________
bool PHG4TpcGarfieldLut::Init(std::ostream &error)
{
  m_initialized = false;
  m_counters = Counters{};
  m_impl = std::make_unique<Impl>();

  if (m_filename.empty())
  {
    error << "PHG4TpcGarfieldLut: no LUT filename\n";
    return false;
  }
  std::unique_ptr<TFile> file(TFile::Open(m_filename.c_str(), "READ"));
  if (!file || file->IsZombie() || file->TestBit(TFile::kRecovered))
  {
    error << "PHG4TpcGarfieldLut: cannot open a complete LUT file " << m_filename << '\n';
    return false;
  }
  auto *metadata = file->GetDirectory(kMetadataPath);
  auto *runtime = file->GetDirectory(kRuntimePath);
  if (!metadata || !runtime)
  {
    error << "PHG4TpcGarfieldLut: " << m_filename << " has no " << kMetadataPath << " and " << kRuntimePath
          << " directories (not a schema-9 forward-transport LUT)\n";
    return false;
  }
  if (!read_metadata(metadata, error))
  {
    return false;
  }

  PHGarfieldAdaptiveMap::Geometry geometry;
  geometry.phi_nodes = m_metadata.phi_nodes;
  geometry.radial_nodes = m_metadata.radial_nodes;
  geometry.longitudinal_nodes = m_metadata.longitudinal_nodes;
  geometry.inner_radius_cm = m_metadata.gas_inner_radius_cm;
  geometry.outer_radius_cm = m_metadata.gas_outer_radius_cm;
  geometry.central_membrane_half_width_cm = m_metadata.central_membrane_half_width_cm;
  geometry.readout_abs_z_cm = m_metadata.readout_abs_z_cm;
  geometry.nominal_velocity_cm_ns = m_metadata.nominal_phg4_drift_velocity_cm_per_ns;

  std::ostringstream read_error;
  const PHGarfieldCompactMap::Limits limits;
  if (!PHGarfieldCompactMap::Read(runtime, geometry, m_impl->data, limits, read_error, true))
  {
    error << "PHG4TpcGarfieldLut: cannot read a complete LUT from " << m_filename << ": " << read_error.str();
    return false;
  }
  file->Close();

  const auto &data = m_impl->data;
  if (data.configuration_fingerprint_fnv1a64 != m_metadata.configuration_fingerprint)
  {
    error << "PHG4TpcGarfieldLut: runtime arrays and metadata describe different physical configurations\n";
    return false;
  }
  m_metadata.maximum_drift_time_ns = data.maximum_drift_time_ns;
  m_metadata.guard_um = data.guard_um;
  m_metadata.leaf_count = static_cast<std::uint64_t>(std::count_if(
      data.nodes.begin(), data.nodes.end(), [](const PHGarfieldCompactMap::Node &node)
      { return (node.tag & 3U) == 3U; }));
  m_metadata.noncertified_leaf_count = PHGarfieldCompactMap::CountNonCertifiedLeaves(data);

  if (m_policy == NonCertifiedPolicy::DirectFallback && m_metadata.noncertified_leaf_count > 0 &&
      !init_direct_fallback(error))
  {
    return false;
  }

  m_initialized = true;
  return true;
}

//____________________________________________________________________________
bool PHG4TpcGarfieldLut::init_direct_fallback(std::ostream &error)
{
  const auto &m = m_metadata;
  if (m.field_model != "per_side_3d")
  {
    error << "PHG4TpcGarfieldLut: direct fallback supports the per_side_3d field model only (LUT: "
          << m.field_model << "). Choose RelaxedInterpolation or Discard.\n";
    return false;
  }
  // PHGarfieldForwardMapGenerator pins these to their neutral values. Refuse
  // to guess how a LUT made with other settings was configured.
  if (m.cm_field_factor[0] != 1. || m.cm_field_factor[1] != 1. ||
      m.use_ifc_voltage_distortion || m.use_ofc_voltage_distortion ||
      std::any_of(m.field_cage_offsets_v.begin(), m.field_cage_offsets_v.end(), [](double v)
                  { return v != 0.; }))
  {
    error << "PHG4TpcGarfieldLut: the LUT records non-default CM-field factors or field-cage settings;"
             " the direct fallback cannot reproduce them\n";
    return false;
  }

  if (m_verify_payloads)
  {
    bool ok = true;
    const auto verify = [&](const std::string &path, const std::string &md5, const char *what)
    {
      if (path.empty() || md5.empty())
      {
        return;
      }
      const auto actual = PHGarfieldForwardMap::PayloadMd5(path);
      if (actual != md5)
      {
        error << "PHG4TpcGarfieldLut: " << what << " " << path << " has MD5 '" << actual
              << "', the LUT was generated with '" << md5 << "'\n";
        ok = false;
      }
    };
    verify(m.gas_file, m.gas_file_md5, "gas file");
    if (!m.zero_magnetic_field)
    {
      verify(m.magnetic_field_map, m.magnetic_field_map_md5, "magnetic field map");
    }
    verify(m.electric_field_map, m.electric_field_map_md5, "electric field map");
    verify(m.frame_field_map, m.frame_field_map_md5, "frame field map");
    for (std::size_t side = 0; side < 2; ++side)
    {
      verify(m.electric_field_map_3d[side], m.electric_field_map_3d_md5[side], "3D electric field map");
      verify(m.frame_field_map_3d[side], m.frame_field_map_3d_md5[side], "3D frame field map");
    }
    if (!ok)
    {
      return false;
    }
  }

  // Same configuration sequence as PHGarfieldForwardMapGenerator.
  auto transport = std::make_unique<PHGarfieldForwardTransport>(
      "PHG4TpcGarfieldLutDirectFallback",
      m.electric_field_map,
      m.space_charge_scale_side0,
      m.space_charge_scale_side1,
      m.electric_field_map_3d[0],
      m.electric_field_map_3d[1]);
  transport->SetForwardTransportMode(true);
  transport->Verbosity(m_verbosity);
  transport->SetElectricFieldMap3D(m.electric_field_map_3d[0], m.electric_field_map_3d[1]);
  transport->SetFrameElectricFieldMap(m.frame_field_map);
  transport->SetFrameElectricFieldMap3D(m.frame_field_map_3d[0], m.frame_field_map_3d[1]);
  transport->SetFrameChargeScaleSide0(m.frame_charge_scale[0]);
  transport->SetFrameChargeScaleSide1(m.frame_charge_scale[1]);
  transport->SetUseSurveyGeometry(false);
  transport->SetUseBCOkEffs(false);
  transport->SetUsePTCorrection(false);
  transport->SetUseCDBDriftCorrections(false);
  transport->SetCMFieldRunFactor(1.0, 1.0);
  transport->SetDeltaT0Tbins(0.0, 0.0);
  transport->SetUseIFCVoltageDistortion(false);
  transport->SetUseOFCVoltageDistortion(false);
  transport->SetFieldCageVoltageOffsets(0.0, 0.0, 0.0, 0.0);
  transport->SetCMVoltageDefault(m.nominal_electric_field_vcm);
  transport->SetLoadTpcFeeMap(false);
  transport->SetCentralMembraneHalfWidth(m.central_membrane_half_width_cm);
  transport->SetDriftVolumeRadii(m.gas_inner_radius_cm, m.gas_outer_radius_cm);
  transport->SetZeroMagneticField(m.zero_magnetic_field);
  transport->MoveTpc(m.tpc_place_x_cm, m.tpc_place_y_cm, m.tpc_place_z_cm);
  transport->SetTpcRotation(m.tpc_rotation_x_rad, m.tpc_rotation_y_rad, m.tpc_rotation_z_rad);
  if (!m.gas_file.empty())
  {
    transport->SetGasFile(m.gas_file);
  }
  if (!m.zero_magnetic_field)
  {
    transport->SetMagneticFieldMap(m.magnetic_field_map, m.magnetic_field_scale);
  }

  if (transport->InitRun(nullptr) != 0 || !transport->IsReady())
  {
    error << "PHG4TpcGarfieldLut: direct-fallback PHGarfieldForwardTransport initialization failed\n";
    return false;
  }
  for (std::size_t side = 0; side < 2; ++side)
  {
    if ((!m.electric_field_map_3d[side].empty() && !transport->HasLoadedElectricFieldMap3D(side)) ||
        (!m.frame_field_map_3d[side].empty() && !transport->HasLoadedFrameElectricFieldMap3D(side)))
    {
      error << "PHG4TpcGarfieldLut: a 3D field payload recorded in the LUT was not loaded by the direct fallback\n";
      return false;
    }
  }
  if (!std::isfinite(direct_step_ns()) || direct_step_ns() <= 0.)
  {
    error << "PHG4TpcGarfieldLut: invalid direct-fallback step\n";
    return false;
  }
  m_impl->direct = std::move(transport);
  return true;
}

//____________________________________________________________________________
PHG4TpcGarfieldLut::Sample PHG4TpcGarfieldLut::direct_query(const double r_cm, const double phi_rad, const double z_cm) const
{
  Sample sample;
  const auto &transport = m_impl->direct;
  if (!transport)
  {
    ++m_counters.errors;
    return sample;
  }
  PHGarfieldForwardTransport::ForwardDriftResult result;
  transport->ForwardDrift(r_cm * std::cos(phi_rad), r_cm * std::sin(phi_rad), z_cm,
                          m_metadata.readout_abs_z_cm, direct_step_ns(), result, true);
  using DriftStatus = PHGarfieldForwardTransport::ForwardDriftStatus;
  if (result.status == DriftStatus::ReachedReadout && result.reached_readout)
  {
    const double r_end = std::hypot(result.x_cm, result.y_cm);
    const double phi_end = std::atan2(result.y_cm, result.x_cm);
    if (!finite_values({r_end, phi_end, result.drift_time_ns}) || result.drift_time_ns < 0.)
    {
      ++m_counters.errors;
      return sample;
    }
    sample.status = Status::Reached;
    sample.delta_r_cm = r_end - r_cm;
    sample.delta_rphi_cm = r_cm * std::remainder(phi_end - phi_rad, 2. * std::numbers::pi);
    sample.drift_time_ns = result.drift_time_ns;
    ++m_counters.direct_reached;
    return sample;
  }
  if (result.status == DriftStatus::LeftDriftVolume)
  {
    sample.status = Status::Lost;
    ++m_counters.direct_lost;
    return sample;
  }
  if (result.status == DriftStatus::OutsideDriftVolume)
  {
    sample.status = Status::Outside;
    ++m_counters.direct_outside;
    return sample;
  }
  if (m_verbosity > 0)
  {
    std::cerr << "PHG4TpcGarfieldLut: direct fallback failed with "
              << PHGarfieldForwardTransport::ForwardDriftStatusName(result.status)
              << " at (r,phi,z)=(" << r_cm << ", " << phi_rad << ", " << z_cm << ")" << std::endl;
  }
  ++m_counters.errors;
  return sample;
}

//____________________________________________________________________________
PHG4TpcGarfieldLut::Sample PHG4TpcGarfieldLut::query(const double x_cm, const double y_cm, const double z_cm) const
{
  Sample sample;
  ++m_counters.queries;
  if (!m_initialized || !finite_values({x_cm, y_cm, z_cm}))
  {
    ++m_counters.errors;
    return sample;
  }

  const auto &m = m_metadata;
  const double r = std::hypot(x_cm, y_cm);
  const double abs_z = std::abs(z_cm);
  if (r < m.gas_inner_radius_cm - kTolerance || r > m.gas_outer_radius_cm + kTolerance ||
      abs_z < m.central_membrane_half_width_cm - kTolerance || abs_z > m.readout_abs_z_cm + kTolerance ||
      z_cm == 0.)
  {
    sample.status = Status::Outside;
    ++m_counters.outside;
    return sample;
  }

  // Clamp roundoff at the gas boundaries onto the LUT domain.
  const unsigned int side = z_cm > 0. ? 1U : 0U;
  const double r_query = std::clamp(r, m.gas_inner_radius_cm, m.gas_outer_radius_cm);
  const double z_query = side == 1U
                             ? std::clamp(z_cm, m.central_membrane_half_width_cm, m.readout_abs_z_cm)
                             : std::clamp(z_cm, -m.readout_abs_z_cm, -m.central_membrane_half_width_cm);
  const double phi = canonical_phi(std::atan2(y_cm, x_cm));

  // An electron created on the readout plane is already there.
  if (std::abs(std::abs(z_query) - m.readout_abs_z_cm) <= kTolerance)
  {
    sample.status = Status::Reached;
    ++m_counters.readout_plane;
    return sample;
  }

  const auto &data = m_impl->data;
  PHGarfieldCompactMap::Lookup cell;
  if (!PHGarfieldCompactMap::FindLeaf(data, side, phi, r_query, z_query, cell))
  {
    ++m_counters.errors;
    return sample;
  }

  const auto accept = [&](const PHGarfieldForwardMap::NodeValue &value) -> bool
  {
    return value.reaches_readout &&
           finite_values({value.delta_r_cm, value.delta_rphi_cm, value.drift_time_ns}) &&
           value.drift_time_ns >= 0. && value.drift_time_ns <= data.maximum_drift_time_ns + kTolerance &&
           r_query + value.delta_r_cm >= m.gas_inner_radius_cm - kTolerance &&
           r_query + value.delta_r_cm <= m.gas_outer_radius_cm + kTolerance &&
           std::abs(value.delta_rphi_cm / r_query) <= std::numbers::pi + kTolerance;
  };
  const auto fill = [&](const PHGarfieldForwardMap::NodeValue &value)
  {
    sample.status = Status::Reached;
    sample.delta_r_cm = value.delta_r_cm;
    sample.delta_rphi_cm = value.delta_rphi_cm;
    sample.drift_time_ns = value.drift_time_ns;
  };

  PHGarfieldForwardMap::NodeValue value;
  if (cell.leaf_class == static_cast<int>(LeafClass::Certified))
  {
    if (!PHGarfieldCompactMap::Interpolate(data, cell, phi, r_query, z_query, value) || !accept(value))
    {
      ++m_counters.errors;
      return sample;
    }
    fill(value);
    ++m_counters.certified;
    return sample;
  }

  if (m_policy == NonCertifiedPolicy::DirectFallback)
  {
    return direct_query(r_query, phi, z_query);
  }

  if (m_policy == NonCertifiedPolicy::RelaxedInterpolation)
  {
    bool certified = false;
    if (PHGarfieldCompactMap::InterpolateRelaxed(data, cell, phi, r_query, z_query, value, certified) && accept(value))
    {
      fill(value);
      ++m_counters.relaxed;
      return sample;
    }
  }

  sample.status = Status::PolicyDiscard;
  switch (static_cast<LeafClass>(cell.leaf_class))
  {
  case LeafClass::Mixed:
    ++m_counters.discard_mixed;
    break;
  case LeafClass::AllLost:
    ++m_counters.discard_sampled_all_lost;
    break;
  case LeafClass::NumericallyUnresolved:
    ++m_counters.discard_numerical;
    break;
  default:
    ++m_counters.discard_uncertified;
    break;
  }
  return sample;
}

//____________________________________________________________________________
void PHG4TpcGarfieldLut::print_configuration(std::ostream &os) const
{
  const auto &m = m_metadata;
  os << "PHG4TpcGarfieldLut: " << m_filename << '\n'
     << "  schema " << m.schema_name << " v" << m.schema_version
     << ", label '" << m.configuration_label << "', fingerprint " << m.configuration_fingerprint << '\n'
     << "  gas r=[" << m.gas_inner_radius_cm << ", " << m.gas_outer_radius_cm << "] cm, CM half-width "
     << m.central_membrane_half_width_cm << " cm, readout |z|=" << m.readout_abs_z_cm << " cm\n"
     << "  TPC place (" << m.tpc_place_x_cm << ", " << m.tpc_place_y_cm << ", " << m.tpc_place_z_cm
     << ") cm, rotation (" << m.tpc_rotation_x_rad << ", " << m.tpc_rotation_y_rad << ", "
     << m.tpc_rotation_z_rad << ") rad\n"
     << "  E_CM " << m.nominal_electric_field_vcm << " V/cm, space-charge scales " << m.space_charge_scale_side0
     << " / " << m.space_charge_scale_side1 << ", frame scales " << m.frame_charge_scale[0] << " / "
     << m.frame_charge_scale[1] << '\n'
     << "  B " << (m.zero_magnetic_field ? std::string("zero") : m.magnetic_field_map) << " x "
     << m.magnetic_field_scale << '\n'
     << "  gas " << m.gas_file << '\n'
     << "  step " << m.integration_step_ns << " ns, PHG4 drift velocity " << m.nominal_phg4_drift_velocity_cm_per_ns
     << " cm/ns, scale-zero time mismatch " << m.scale_zero_maximum_time_mismatch << ", max drift time "
     << m.maximum_drift_time_ns << " ns, guard " << m.guard_um << " um\n"
     << "  leaves " << m.leaf_count << ", noncertified " << m.noncertified_leaf_count
     << ", policy " << policy_name(m_policy);
  if (m_policy == NonCertifiedPolicy::DirectFallback && m.noncertified_leaf_count > 0)
  {
    os << " (direct step " << direct_step_ns() << " ns)";
  }
  os << std::endl;
}

void PHG4TpcGarfieldLut::print_summary(std::ostream &os) const
{
  const auto &c = m_counters;
  os << "PHG4TpcGarfieldLut summary (" << policy_name(m_policy) << "): queries " << c.queries
     << "\n  reached: certified " << c.certified << ", relaxed " << c.relaxed << ", direct " << c.direct_reached
     << ", readout plane " << c.readout_plane
     << "\n  physical losses (direct): " << c.direct_lost
     << "\n  policy discards: uncertified " << c.discard_uncertified << ", mixed " << c.discard_mixed
     << ", sampled-all-lost " << c.discard_sampled_all_lost << ", numerical " << c.discard_numerical
     << "\n  outside gas volume " << c.outside + c.direct_outside << ", errors " << c.errors << std::endl;
}
