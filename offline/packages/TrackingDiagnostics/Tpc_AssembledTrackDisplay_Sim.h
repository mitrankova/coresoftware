#ifndef TPC_ASSEMBLEDTRACKDISPLAY_SIM_H
#define TPC_ASSEMBLEDTRACKDISPLAY_SIM_H

// Simulation version of Tpc_AssembledTrackDisplay: the same per-event canvases
// (timebin, phi, radius) and (timebin, x, y) per side, with the generated particles added.
//
//   truth lines  dashed and thick, colored by species (pi blue, K green, p red, e magenta,
//                mu orange, other gray). They follow the particle's own readout signal:
//                TPC hits -> TRKR_HITTRUTHASSOC -> G4 hits -> G4TruthInfo, averaged per G4 step.
//   reco lines   solid and thin, colored by the species of the particle that gave most of the
//                track's ADC (gray if none); setRecoColorByTruth(false) restores the track palette.
//   hits         ADC boxes as in the data display; setDrawHits(false) draws only the lines
//                (and allocates only empty frames, which also keeps the memory small).
//
// Needs in the DST/node tree: TRKR_HITSET, TRKR_HITTRUTHASSOC, G4HIT_TPC, G4TruthInfo and the
// assembled-track node.

#include "Tpc_SimTruthDisplayTools.h"

#include <fun4all/SubsysReco.h>
#include <trackbase/TrkrDefs.h>

#include <string>

class PHCompositeNode;
class TFile;
class Tpc_AssembledTrackContainer;
class TrkrHitSetContainer;
class IdealPadMap;

class Tpc_AssembledTrackDisplay_Sim : public SubsysReco
{
 public:
  Tpc_AssembledTrackDisplay_Sim(const std::string& name = "Tpc_AssembledTrackDisplay_Sim",
                                const std::string& outfilename = "tpc_assembledtrack_display_sim.root",
                                const std::string& trackNodeName = "TPC_ASSEMBLEDTRACKS",
                                unsigned int maxEventDisplays = 5);
  ~Tpc_AssembledTrackDisplay_Sim() override;

  int Init(PHCompositeNode* topNode) override;
  int process_event(PHCompositeNode* topNode) override;
  int End(PHCompositeNode* topNode) override;

  struct HitPoint
  {
    HitPoint();

    bool ok;
    TrkrDefs::hitsetkey hitsetkey;
    TrkrDefs::hitkey hitkey;

    unsigned int layer;
    unsigned int region;
    unsigned int sector;
    int side;

    unsigned int pad;
    unsigned int tbin;
    unsigned short adc;

    double global_phi;
    double radius;
  };

  // ---- display fit (as Tpc_AssembledTrackDisplay)
  void setFitMode(int mode) { m_fitMode = mode; }
  void setFitWithSagitta(bool v) { m_fitMode = v ? 1 : 0; }
  void setFitWeightPower(double v) { m_fitWeightPower = v; }
  void setFitWeightFloorFrac(double v) { m_fitWeightFloorFrac = v; }
  void setFitWeights(double power, double floor_frac)
  {
    m_fitWeightPower = power;
    m_fitWeightFloorFrac = floor_frac;
  }

  // ---- plot filters for reconstructed tracks (as Tpc_AssembledTrackDisplay)
  void setPlotNModulesRange(unsigned int min_modules, unsigned int max_modules)
  {
    m_plotMinModules = min_modules;
    m_plotMaxModules = max_modules;
  }
  void setPlotModuleRange(unsigned int min_modules, unsigned int max_modules) { setPlotNModulesRange(min_modules, max_modules); }
  void setPlotDirectionRange(double min_direction, double max_direction)
  {
    m_plotMinDirection = min_direction;
    m_plotMaxDirection = max_direction;
  }
  void setPlotThetaRange(double min_theta, double max_theta)
  {
    m_plotMinTheta = min_theta;
    m_plotMaxTheta = max_theta;
  }
  void setPlotCurvatureRange(double min_curvature, double max_curvature)
  {
    m_plotMinCurvature = min_curvature;
    m_plotMaxCurvature = max_curvature;
  }
  void setPlotAllTracks()
  {
    m_plotMinModules = 0;
    m_plotMaxModules = 999999;
    m_plotMinDirection = -1.0e30;
    m_plotMaxDirection = 1.0e30;
    m_plotMinTheta = -1.0e30;
    m_plotMaxTheta = 1.0e30;
    m_plotMinCurvature = -1.0e30;
    m_plotMaxCurvature = 1.0e30;
  }

  // ---- what is drawn
  void setDrawHits(bool v) { m_drawHits = v; }            // false: only lines (empty frames)
  void setDrawRecoLines(bool v) { m_drawReco = v; }       // display fits of the assembled tracks
  void setDrawTruth(bool v) { m_drawTruth = v; }          // truth lines
  void setDrawLegend(bool v) { m_drawLegend = v; }
  void setDrawSingleModuleCanvases(bool v) { m_drawSingleModule = v; }
  void setRecoColorByTruth(bool v) { m_recoColorByTruth = v; }

  // ---- which particles get a truth line
  void setTruthEmbeddedOnly(bool v) { m_truthSel.embeddedOnly = v; }
  void setTruthPrimaryOnly(bool v) { m_truthSel.primaryOnly = v; }
  void setTruthMinLayers(unsigned int n) { m_truthSel.minLayers = n; }
  void setTruthMinPt(double pt) { m_truthSel.minPt = pt; }

  // ---- line styles
  void setTruthLineStyle(int style, int width)
  {
    m_style.truthStyle = style;
    m_style.truthWidth = width;
  }
  void setRecoLineStyle(int style, int width)
  {
    m_style.recoStyle = style;
    m_style.recoWidth = width;
  }

 private:
  bool get_nodes(PHCompositeNode* topNode);
  HitPoint make_hit_point(TrkrDefs::hitsetkey hsk, TrkrDefs::hitkey hk) const;

  std::string m_outfilename;
  std::string m_trackNodeName;
  unsigned int m_maxEventDisplays;
  unsigned int m_evt;
  unsigned int m_eventsSaved;

  TFile* m_outfile;
  Tpc_AssembledTrackContainer* m_tracks;
  TrkrHitSetContainer* m_hits;
  IdealPadMap* m_idealPadMap;
  int m_fitMode;
  double m_fitWeightPower;
  double m_fitWeightFloorFrac;
  unsigned int m_plotMinModules;
  unsigned int m_plotMaxModules;
  double m_plotMinDirection;
  double m_plotMaxDirection;
  double m_plotMinTheta;
  double m_plotMaxTheta;
  double m_plotMinCurvature;
  double m_plotMaxCurvature;

  bool m_drawHits;
  bool m_drawReco;
  bool m_drawTruth;
  bool m_drawLegend;
  bool m_drawSingleModule;
  bool m_recoColorByTruth;
  Tpc_SimTruthDisplayTools::Selection m_truthSel;
  Tpc_SimTruthDisplayTools::LineStyle m_style;
  Tpc_SimTruthDisplayTools::Collector m_truth;
};

#endif
