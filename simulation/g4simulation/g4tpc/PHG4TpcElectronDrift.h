// Tell emacs that this is a C++ source
// -*- C++ -*-.
#ifndef G4TPC_PHG4TPCELECTRONDRIFT_H
#define G4TPC_PHG4TPCELECTRONDRIFT_H

#include "PHG4TpcGarfieldLut.h"
#include "TpcClusterBuilder.h"

#include <trackbase/ActsGeometry.h>

#include <g4main/PHG4HitContainer.h>

#include <phparameter/PHParameterInterface.h>

#include <fun4all/SubsysReco.h>

#include <gsl/gsl_rng.h>

#include <array>
#include <cmath>
#include <fstream>
#include <limits>
#include <memory>
#include <string>

class PHG4TpcPadPlane;
class PHG4TpcDistortion;
class PHCompositeNode;
class TH1;
class TH2;
class TNtuple;
class TFile;
class TrkrHitSetContainer;
class TrkrHitTruthAssoc;
class TrkrTruthTrackContainer;
class TrkrClusterContainer;
class TrkrTruthTrack;
class DistortedTrackContainer;
class TpcClusterBuilder;
class PHG4TpcGeomContainer;
class ClusHitsVerbose;
class ActsGeometry;
class TpcPrimaryIonizationModel;  // noinst header: keep it out of this installed header
class PHG4TpcGeom;
class PHParameters;

class PHG4TpcElectronDrift : public SubsysReco, public PHParameterInterface
{
 public:
  PHG4TpcElectronDrift(const std::string &name = "PHG4TpcElectronDrift");
  ~PHG4TpcElectronDrift() override;
  int Init(PHCompositeNode *) override;
  int InitRun(PHCompositeNode *) override;
  int process_event(PHCompositeNode *) override;
  int End(PHCompositeNode *) override;

  void SetDefaultParameters() override;

  //! detector name
  void Detector(const std::string &d)
  {
    detector = d;
  }

  //! detector name
  const std::string &Detector() const
  {
    return detector;
  }

  //! random seed
  void set_seed(const unsigned int iseed);

  //! setup TPC distortion
  void setTpcDistortion(PHG4TpcDistortion *);

  //!@name deterministic drift from a PHGarfield forward-transport LUT
  //@{
  /*!
   * Replace the nominal straight drift by the deterministic PHGarfield
   * transport stored in a schema-9 LUT (PHGarfieldForwardMapGenerator).
   * The LUT gives the endpoint at the readout plane and the absolute drift
   * time; diffusion and the added smearing are applied on top. Exclusive with
   * setTpcDistortion. The LUT geometry, TPC placement, drift velocity and
   * magnetic field are checked against this job at InitRun.
   */
  void setGarfieldForwardLut(const std::string &filename) { m_garfieldLutFilename = filename; }
  const std::string &getGarfieldForwardLut() const { return m_garfieldLutFilename; }

  //! handling of noncertified LUT leaves (default: direct Garfield fallback)
  void set_garfield_lut_noncertified_policy(PHG4TpcGarfieldLut::NonCertifiedPolicy policy) { m_garfieldLutPolicy = policy; }

  //! Euler step of the direct fallback in ns; <= 0 uses the LUT integration step
  void set_garfield_lut_direct_step_ns(double value) { m_garfieldLutDirectStepNs = value; }

  //! check MD5 of the gas/field payloads used by the direct fallback (default true)
  void set_garfield_lut_verify_payloads(bool value) { m_garfieldLutVerifyPayloads = value; }

  //! maximum fractional mismatch of LUT and runtime drift velocity and timing (default 0.02)
  void set_garfield_lut_max_time_mismatch(double value) { m_garfieldLutMaxTimeMismatch = value; }

  //! abort when the Geant magnetic field differs from the LUT field (default true)
  void set_garfield_lut_require_field_match(bool value) { m_garfieldLutRequireFieldMatch = value; }

  //! LUT consumer, available after InitRun
  const PHG4TpcGarfieldLut *getGarfieldForwardLutConsumer() const { return m_garfieldLut.get(); }
  //@}

  //
  void set_flag_threshold_distortion(bool setflag, float setthreshold);

  //! setup readout plane
  void registerPadPlane(PHG4TpcPadPlane *padplane);

  // cluster the PHG4Tracks individually
  TpcClusterBuilder truth_clusterer{};
  void set_pixel_thresholdrat(double val) { truth_clusterer.set_pixel_thresholdrat(val); };
  void set_max_g4hitstep(float f) { max_g4hitstep = f; };
  void set_ClusHitsVerbose(bool set = true) { record_ClusHitsVerbose = set; };
  void set_zero_bfield_flag(bool flag) { zero_bfield = flag; };
  void set_zero_bfield_diffusion_factor(double f) { zero_bfield_diffusion_factor = f; };
  void use_PDG_gas_params() { m_use_PDG_gas_params = true; }
  ClusHitsVerbosev1 *mClusHitsVerbose{nullptr};

 private:
  int InitGarfieldLut(PHCompositeNode *topNode, const PHParameters *tpcparam, PHG4TpcGeom *layergeom);
  static bool GarfieldLutFieldMatches(PHCompositeNode *topNode, const PHG4TpcGarfieldLut &lut, std::string &message);

  TrkrHitSetContainer *hitsetcontainer{nullptr};
  TrkrHitTruthAssoc *hittruthassoc{nullptr};
  TrkrTruthTrackContainer *truthtracks{nullptr};
  TrkrTruthTrack *truth_track{nullptr};
  TrkrClusterContainer *truthclustercontainer{nullptr};  // the TrkrClusterContainer for truth clusters
  ActsGeometry *m_tGeometry{nullptr};
  PHG4TpcGeomContainer *seggeo{nullptr};

  TNtuple *nt{nullptr};
  TNtuple *nthit{nullptr};
  TNtuple *ntfinalhit{nullptr};
  TNtuple *ntpad{nullptr};

  ///@name evaluation histograms
  //@{
  TH1 *dlong{nullptr};
  TH1 *dtrans{nullptr};
  TH1 *ratioElectronsRR{nullptr};
  TH2 *hitmapstart{nullptr};
  TH2 *hitmapend{nullptr};
  TH2 *hitmapstart_z{nullptr};
  TH2 *hitmapend_z{nullptr};
  TH2 *z_startmap{nullptr};
  TH2 *deltaphi{nullptr};
  TH2 *deltar{nullptr};
  TH2 *deltaphinodiff{nullptr};
  TH2 *deltaRphinodiff{nullptr};
  TH2 *deltaphivsRnodiff{nullptr};
  TH2 *deltaphinodist{nullptr};
  TH2 *deltarnodiff{nullptr};
  TH2 *deltarnodist{nullptr};
  TH2 *deltaz{nullptr};
  //@}

  int event_num{0};

  float max_g4hitstep{7.};
  float thresholdforreachesreadout{0.5};

  double diffusion_trans = std::numeric_limits<double>::quiet_NaN();
  double added_smear_sigma_trans = std::numeric_limits<double>::quiet_NaN();
  double diffusion_long = std::numeric_limits<double>::quiet_NaN();
  double added_smear_sigma_long = std::numeric_limits<double>::quiet_NaN();
  double tpc_length = std::numeric_limits<double>::quiet_NaN();
  double electrons_per_gev = std::numeric_limits<double>::quiet_NaN();
  double min_active_radius = std::numeric_limits<double>::quiet_NaN();
  double max_active_radius = std::numeric_limits<double>::quiet_NaN();
  double min_time = std::numeric_limits<double>::quiet_NaN();
  double max_time = std::numeric_limits<double>::quiet_NaN();
  double zero_bfield_diffusion_factor{3.5};  // at drift voltage of 400 V

  bool record_ClusHitsVerbose{false};
  bool do_ElectronDriftQAHistos{false};
  bool do_getReachReadout{false};
  bool zero_bfield{false};
  bool m_use_primary_cluster_ionization{false};
  bool m_use_PDG_gas_params{false};

  std::unique_ptr<TrkrHitSetContainer> temp_hitsetcontainer;
  std::unique_ptr<TrkrHitSetContainer> single_hitsetcontainer;
  std::unique_ptr<PHG4TpcPadPlane> padplane;
  std::unique_ptr<PHG4TpcDistortion> m_distortionMap;
  std::unique_ptr<TpcPrimaryIonizationModel> m_primaryIonizationModel;
  std::array<double, 3> m_gasFractions{};  // Ar, CF4, isobutane
  double m_ionization_w_ev{std::numeric_limits<double>::quiet_NaN()};
  bool m_resolve_max_cluster_size{false};
  std::string m_tpcGasMaterialName{"sPHENIX_TPC_Gas"};  // PHG4TpcDetector
  int BuildPrimaryIonizationModel(unsigned int max_cluster_size);
  int ResolveMaxClusterSizeFromGeant();

  // PHGarfield forward-transport LUT
  std::string m_garfieldLutFilename;
  PHG4TpcGarfieldLut::NonCertifiedPolicy m_garfieldLutPolicy{PHG4TpcGarfieldLut::NonCertifiedPolicy::DirectFallback};
  double m_garfieldLutDirectStepNs{0.};
  double m_garfieldLutMaxTimeMismatch{0.02};
  bool m_garfieldLutVerifyPayloads{true};
  bool m_garfieldLutRequireFieldMatch{true};
  std::unique_ptr<PHG4TpcGarfieldLut> m_garfieldLut;
  unsigned long long m_garfieldLutElectronsReached{0};
  unsigned long long m_garfieldLutElectronsLost{0};
  unsigned long long m_garfieldLutElectronsDiscarded{0};
  unsigned long long m_garfieldLutElectronsOutside{0};
  unsigned long long m_garfieldLutElectronsOutOfTime{0};
  std::unique_ptr<TFile> m_outf;
  std::unique_ptr<TFile> EDrift_outf;

  std::string detector;
  std::string hitnodename;
  std::string seggeonodename;

  //! rng de-allocator
  class Deleter
  {
   public:
    //! deletion operator
    void operator()(gsl_rng *rng) const { gsl_rng_free(rng); }
  };
  std::unique_ptr<gsl_rng, Deleter> RandomGenerator;
};

#endif  // G4TPC_PHG4TPCELECTRONDRIFT_H