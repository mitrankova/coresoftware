#ifndef G4TPC_PHG4TPCPADPLANEREADOUT_H
#define G4TPC_PHG4TPCPADPLANEREADOUT_H

#include "PHG4TpcPadPlane.h"
#include "TpcClusterBuilder.h"

#include <g4main/PHG4HitContainer.h>

#include <gsl/gsl_rng.h>

#include <array>
#include <climits>
#include <cmath>
#include <string>  // for string
#include <vector>
#include <map>

typedef std::map<TrkrDefs::hitsetkey, std::vector<TrkrDefs::hitkey>> hitMaskTpc;

class PHCompositeNode;
class PHG4TpcGeomContainer;
class PHG4TpcGeom;
class TH2;
class TF1;
class TNtuple;
class TrkrHitSetContainer;
class TrkrHitTruthAssoc;

class PHG4TpcPadPlaneReadout : public PHG4TpcPadPlane
{
 public:
  PHG4TpcPadPlaneReadout(const std::string &name = "PHG4TpcPadPlaneReadout");

  ~PHG4TpcPadPlaneReadout() override;

  int InitRun(PHCompositeNode *topNode) override;

  void UseGain(const int flagToUseGain);
  void SetUseModuleGainWeights(const int flag) { m_use_module_gain_weights = flag; }
  void SetModuleGainWeightsFileName(const std::string &name) { m_tpc_module_gain_weights_file = name; }

  // Per-(side, sector, layer) relative GEM gain taken from a data map, e.g. the
  // dE/dx correction maps "Full_map_s0"/"Full_map_s1" (x = sector 0-11, y = layer index 0-47 = layer-7).
  // map_is_correction = true: the map is a factor applied to data ADC, so gain ~ 1/value.
  // normalization: 0 = mean weight 1 over the whole TPC (gem_amplification stays the average gain),
  //                1 = mean weight 1 in each (side, region): only structure inside a region is taken.
  // fix_region_edges: replace the first and last pad row of each region by the median of the
  //                   inner rows of the same (side, sector, region); the edge rows of a data
  //                   correction map mostly carry cluster truncation, which simulation already has.
  void SetUseDataGainMap(const bool flag) { m_use_data_gain_map = flag; }
  void SetDataGainMapFileName(const std::string &name) { m_data_gain_map_file = name; }
  void SetDataGainMapHistPrefix(const std::string &prefix) { m_data_gain_map_hist_prefix = prefix; }
  void SetDataGainMapIsCorrection(const bool flag) { m_data_gain_map_is_correction = flag; }
  void SetDataGainMapNormalization(const int mode) { m_data_gain_map_normalization = mode; }
  void SetDataGainMapFixRegionEdges(const bool flag) { m_data_gain_map_fix_region_edges = flag; }
  void SetDataGainMapWeightRange(const double wmin, const double wmax)
  {
    m_data_gain_map_wmin = wmin;
    m_data_gain_map_wmax = wmax;
  }

  // Pad response (how the avalanche cloud is shared between pads), parameter pad_response_mode:
  //   0: analytic zig-zag response of master (triangle-like, 1D in r-phi)          [default]
  //   1: real zig-zag pad polygons from the board files, tabulated at InitRun      (fast)
  //   2: real zig-zag pad polygons, direct 2D integration for every electron     (slow, validation)
  // pad_response_cross_rows = 1 shares the cloud with the neighbouring pad rows (all modes).
  // Board files (EAGLE .brd, pads named ZZ.<row>.<pad>), one per readout region R1/R2/R3:
  void SetZigZagPadPlaneFiles(const std::string &r1, const std::string &r2, const std::string &r3)
  {
    m_zz_brd_files = {r1, r2, r3};
  }
  void ReadGain();
  void SetUsePolyaGEMGain(const int flagPolya) { m_usePolya = flagPolya; }
  void SetUseLangauGEMGain(const int flagLangau) { m_useLangau = flagLangau; }
  void SetLangauParsFileName(const std::string &name) { m_tpc_langau_pars_file = name; }

  // otherwise warning of inconsistent overload since only one MapToPadPlane methow is overridden
  using PHG4TpcPadPlane::MapToPadPlane;

  void MapToPadPlane(TpcClusterBuilder &tpc_truth_clusterer, TrkrHitSetContainer *single_hitsetcontainer, TrkrHitSetContainer *hitsetcontainer, TrkrHitTruthAssoc * /*hittruthassoc*/, const double x_gem, const double y_gem, const double t_gem, const unsigned int side, PHG4HitContainer::ConstIterator hiter, TNtuple * /*ntpad*/, TNtuple * /*nthit*/) override;

  void SetDefaultParameters() override;
  void UpdateInternalParameters() override;
 
  void SetMaskChannelsFromFile() 
  {
    m_maskFromFile = true;
  } 
  void SetDeadChannelMapName(const std::string& dcmap) 
  {
    m_maskDeadChannels = true;
    m_deadChannelMapName = dcmap;
  }
  void SetHotChannelMapName(const std::string& hmap) 
  {
    m_maskHotChannels = true;
    m_hotChannelMapName = hmap;
  }

 private:
  //  void populate_rectangular_phibins(const unsigned int layernum, const double phi, const double cloud_sig_rp, std::vector<int> &pad_phibin, std::vector<double> &pad_phibin_share);
  void populate_zigzag_phibins(const unsigned int side, const unsigned int layernum, const double phi, const double cloud_sig_rp, std::vector<int> &phibin_pad, std::vector<double> &phibin_pad_share);

  void sampaTimeDistribution(double tzero,  std::vector<int> &adc_tbin, std::vector<double> &adc_tbin_share);
  double sampaShapingResponseFunction(double tzero, double t) const;
  
  double check_phi(const unsigned int side, const double phi, const double radius);

  void makeChannelMask(hitMaskTpc& aMask, const std::string& dbName, const std::string& totalChannelsToMask);

  int LoadDataGainMap();

  // pad response helpers
  struct PadShare
  {
    PHG4TpcGeom *geom {nullptr};
    unsigned int layer {0};
    int pad {-1};
    double share {0};
  };
  void buildPadShares(const unsigned int side, const unsigned int layernum, const double phi, const double rad_gem, std::vector<PadShare> &shares);
  void addAnalyticPadShares(const unsigned int side, const unsigned int layernum, const double phi, const double rad_gem, std::vector<PadShare> &shares);
  void addTablePadShares(const unsigned int side, const unsigned int layernum, const double phi, const double rad_gem, std::vector<PadShare> &shares);
  void addDirectPadShares(const unsigned int side, const unsigned int layernum, const double phi, const double rad_gem, std::vector<PadShare> &shares);
  std::vector<unsigned int> rowsInRadialWindow(const double rad, const double reach);
  void selectLayerGeom(PHG4TpcGeom *geom);
  int LoadZigZagPads();
  int BuildPadResponseTables();
  void rotatePointToReferenceSector(PHG4TpcGeom *geom, const double x, const double y, const unsigned int side, double &xNew, double &yNew);
  static int boardPadToLocalPhibin(int j, int n, unsigned int side);
  static bool pointInPolygon(const double x, const double y, const std::vector<std::array<double, 2>> &poly);
  double gaussianOverPolygon(const double xc, const double yc, const double sigma, const double reach, const double step, const std::vector<std::array<double, 2>> &poly) const;

  PHG4TpcGeomContainer *GeomContainer = nullptr;
  PHG4TpcGeom *LayerGeom = nullptr;

  double neffelectrons_threshold {std::numeric_limits<double>::quiet_NaN()};

  std::array<double, 3> MinRadius{};
  std::array<double, 3> MaxRadius{};

  static constexpr int NSides {2};
  static constexpr int NSectors {12};
  static const int NRSectors {3};

  double sigmaT {std::numeric_limits<double>::quiet_NaN()};
  std::array<double, 2> sigmaL{};
  double phi_bin_width{};

  int NTBins {std::numeric_limits<int>::max()};
  int m_NHits {0};
  // Using Gain maps is turned off by default
  int m_flagToUseGain {0};

  // Optionally apply a module-by-module weight to the GEM gain
  // Weights are input from a file for all 72 TPC modules
  bool m_use_module_gain_weights {false};
  std::string m_tpc_module_gain_weights_file;

  // data gain map, see SetUseDataGainMap
  static constexpr int NTpcLayers {48};
  static constexpr unsigned int FirstTpcLayer {7};
  bool m_use_data_gain_map {false};
  std::string m_data_gain_map_file;
  std::string m_data_gain_map_hist_prefix {"Full_map_s"};
  bool m_data_gain_map_is_correction {true};
  int m_data_gain_map_normalization {0};
  bool m_data_gain_map_fix_region_edges {true};
  double m_data_gain_map_wmin {0.2};
  double m_data_gain_map_wmax {5.0};
  std::array<std::array<std::array<double, NTpcLayers>, 12>, 2> m_data_gain_weight {};

  // pad response, see SetZigZagPadPlaneFiles
  int m_pad_response_mode {0};
  bool m_pad_response_cross_rows {false};
  bool m_pad_response_renormalize {true};
  double m_pad_response_nsigma {3.0};
  double m_pad_response_step_sigma {0.1};  // integration step in units of the cloud sigma
  int m_pad_response_nu {0};               // table nodes across one pad pitch (0: automatic)
  int m_pad_response_nv {0};               // table nodes across one pad row (0: automatic)
  static constexpr int PadResponseK {3};   // pads on each side of the nearest pad kept in the table
  std::array<std::string, 3> m_zz_brd_files {{"/sphenix/user/mitrankova/Simulation/PadPlane/AutoPad-R1-RevA.brd",
                                               "/sphenix/user/mitrankova/Simulation/PadPlane/AutoPad-R2-RevA-Pads.brd",
                                               "/sphenix/user/mitrankova/Simulation/PadPlane/AutoPad-R3-RevA.brd"}};
  struct ZigZagPad
  {
    std::vector<std::array<double, 2>> vertices;  // cm, frame of the reference sector of the board file
    double xmin {0}, xmax {0}, ymin {0}, ymax {0};
    double phi {0};
  };
  // index: layer; vector index: polygon index j, pad number in the sector = npads - 1 - j
  std::array<std::vector<ZigZagPad>, FirstTpcLayer + NTpcLayers> m_zz_pads;
  struct PadResponseTable
  {
    bool valid {false};
    int npads {0};
    double phi0 {0};     // angle of polygon 0 in the board frame
    double dphi {0};     // signed angular pitch between polygon j and j+1
    double radius {0};   // row centre
    double half {0};     // half row thickness
    int nu {0}, nv {0};
    std::vector<float> frac;  // [iu][iv][dr+1][dj+K], fraction of the cloud on pad (row+dr, j0+dj)
  };
  std::array<PadResponseTable, FirstTpcLayer + NTpcLayers> m_pr_table;

  // gaussian sampling
  static constexpr double _nsigmas {5};

  double Ts {55.0}; // SAMPA v5 peaking time

  double averageGEMGain {std::numeric_limits<double>::quiet_NaN()};
  double polyaTheta {std::numeric_limits<double>::quiet_NaN()};

  std::array<std::vector<double>, NSides> sector_min_Phi;
  std::array<std::vector<double>, NSides> sector_max_Phi;

  // return random distribution of number of electrons after amplification of GEM for each initial ionizing electron
  double getSingleEGEMAmplification();
  double getSingleEGEMAmplification(double weight);
  static double getSingleEGEMAmplification(TF1 *f);
  bool m_usePolya {false};

  bool m_useLangau {false};
  std::string m_tpc_langau_pars_file;

  gsl_rng *RandomGenerator {nullptr};

  std::array<TH2 *, 2> h_gain{nullptr};

  double m_module_gain_weight[2][3][12] {
      {{1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1},
       {1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1},
       {1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1}},
      {{1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1},
       {1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1},
       {1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1}}};

  TF1 *flangau[2][3][12] {{{nullptr}}};

  hitMaskTpc m_deadChannelMap;
  hitMaskTpc m_hotChannelMap; 

  bool m_maskDeadChannels {false};
  bool m_maskHotChannels {false};
  bool m_maskFromFile {false};
  std::string m_deadChannelMapName; 
  std::string m_hotChannelMapName; 
};

#endif
