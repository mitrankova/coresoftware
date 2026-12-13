#ifndef TPC_MODULETRACKDISPLAY_SIM_H
#define TPC_MODULETRACKDISPLAY_SIM_H

// Simulation version of Tpc_ModuleTrackDisplay: per side/sector/module canvases in hardware
// coordinates (timebin, pad, layer) and in (timebin, phi, radius), with the generated particles added.
//
//   truth lines  dashed and thick, colored by species (pi blue, K green, p red, e magenta,
//                mu orange, other gray), through the particle's own readout signal
//                (TPC hits -> TRKR_HITTRUTHASSOC -> G4 hits -> G4TruthInfo, averaged per G4 step).
//                They are drawn on the unassociated-hit canvas too, to show what the module
//                tracking missed.
//   reco lines   solid and thin, colored by the species of the particle that gave most of the
//                track's ADC (gray if none); setRecoColorByTruth(false) restores the track palette.
//   hits         ADC boxes as in the data display; setDrawHits(false) draws only the lines and
//                allocates one-bin frames instead of the hit histograms.
//
// All histograms, lines and canvases of an event are deleted after they are written.

#include "Tpc_SimTruthDisplayTools.h"

#include <fun4all/SubsysReco.h>
#include <trackbase/TrkrDefs.h>

#include <string>

class PHCompositeNode;
class TFile;
class Tpc_ModuleTrackContainer;
class TrkrHitSetContainer;
class IdealPadMap;

class Tpc_ModuleTrackDisplay_Sim : public SubsysReco
{
 public:
  Tpc_ModuleTrackDisplay_Sim(const std::string& name = "Tpc_ModuleTrackDisplay_Sim",
                             const std::string& outfilename = "tpc_moduletrack_display_sim.root",
                             const std::string& trackNodeName = "TPC_MODULETRACKS",
                             unsigned int maxEventDisplays = 5);
  ~Tpc_ModuleTrackDisplay_Sim() override;

  int Init(PHCompositeNode* topNode) override;
  int process_event(PHCompositeNode* topNode) override;
  int End(PHCompositeNode* topNode) override;

  struct HitPoint
  {
    HitPoint();

    bool ok;
    TrkrDefs::hitsetkey hitsetkey;
    TrkrDefs::hitkey hitkey;

    int side;
    unsigned int sector;
    unsigned int layer;
    unsigned int pad;
    unsigned int tbin;
    unsigned short adc;

    double radius;
    double phi;
  };

  // ---- display fit (as Tpc_ModuleTrackDisplay)
  void setFitMode(int mode) { m_fitMode = mode; }
  void setFitWithSagitta(bool v) { m_fitMode = v ? 1 : 0; }
  void setFitWeightPower(double v) { m_fitWeightPower = v; }
  void setFitWeightFloorFrac(double v) { m_fitWeightFloorFrac = v; }

  // ---- what is drawn
  void setDrawHits(bool v) { m_drawHits = v; }                    // false: only lines (one-bin frames)
  void setDrawRecoLines(bool v) { m_drawReco = v; }
  void setDrawTruth(bool v) { m_drawTruth = v; }
  void setDrawLegend(bool v) { m_drawLegend = v; }
  void setDrawUnassociatedCanvas(bool v) { m_drawUnassociated = v; }
  void setDrawHardwareCanvas(bool v) { m_drawHardware = v; }      // (timebin, pad, layer)
  void setRecoColorByTruth(bool v) { m_recoColorByTruth = v; }
  // skip side/sector/module groups without reco track and without truth line (hit-only groups)
  void setSkipEmptyGroups(bool v) { m_skipEmptyGroups = v; }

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

  double ideal_radius(unsigned int layer) const;
  double ideal_phi(int side, unsigned int sector, unsigned int layer, unsigned int pad) const;

  std::string m_outfilename;
  std::string m_trackNodeName;
  unsigned int m_maxEventDisplays;
  unsigned int m_evt;
  unsigned int m_eventsSaved;

  TFile* m_outfile;
  Tpc_ModuleTrackContainer* m_tracks;
  TrkrHitSetContainer* m_hits;
  IdealPadMap* m_idealPadMap;

  int m_fitMode;
  double m_fitWeightPower;
  double m_fitWeightFloorFrac;

  bool m_drawHits;
  bool m_drawReco;
  bool m_drawTruth;
  bool m_drawLegend;
  bool m_drawUnassociated;
  bool m_drawHardware;
  bool m_recoColorByTruth;
  bool m_skipEmptyGroups;
  Tpc_SimTruthDisplayTools::Selection m_truthSel;
  Tpc_SimTruthDisplayTools::LineStyle m_style;
  Tpc_SimTruthDisplayTools::Collector m_truth;
};

#endif
