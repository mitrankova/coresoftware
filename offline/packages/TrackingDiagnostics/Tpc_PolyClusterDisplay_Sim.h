#ifndef TPC_POLYCLUSTERDISPLAY_SIM_H
#define TPC_POLYCLUSTERDISPLAY_SIM_H

// Simulation version of Tpc_PolyClusterDisplay: poly-cluster centroids, poly-track lines,
// PCA and collision vertices in global (z, x, y), with the generated particles added.
//
//   truth lines     dashed and thick, colored by species (pi blue, K green, p red, e magenta,
//                   mu orange, other gray): the generated trajectory itself, from the production
//                   vertex through the G4 hits of MVTX, INTT, TPC and TPOT, ordered by G4 time.
//                   These are true positions, so they show directly what the distortion
//                   correction and the clustering did to the reconstructed points.
//   truth vertices  open gray stars (setDrawTruthVertices)
//   reco            clusters, lines and PCA markers colored by the species of the particle that
//                   gave most of the track's ADC (gray if none); setRecoColorByTruth(false)
//                   restores the track palette.
//   clusters        setDrawClusters(false) draws only lines and vertices. Only clusters of
//                   assembled tracks with a final-track vertex inside the vertex z window are
//                   colored (as Tpc_PolyClusterDisplay); with setDrawUnselectedClusters(true), the
//                   default, all other valid clusters are added as small open gray circles.
//
// Needs G4TruthInfo and the G4HIT_* nodes; reco coloring also needs TRKR_HITSET,
// TRKR_HITTRUTHASSOC and G4HIT_TPC.

#include "Tpc_SimTruthDisplayTools.h"

#include <fun4all/SubsysReco.h>

#include <string>

class PHCompositeNode;
class Tpc_PolyTrackContainer;
class Tpc_PolyTrackVertexContainer;
class TFile;
class Tpc_PolyClusterContainer;

class Tpc_PolyClusterDisplay_Sim : public SubsysReco
{
 public:
  Tpc_PolyClusterDisplay_Sim(const std::string& name = "Tpc_PolyClusterDisplay_Sim",
                             const std::string& outfilename = "tpc_polycluster_display_sim.root",
                             const std::string& clusterNodeName = "TPC_POLYCLUSTERS",
                             unsigned int maxEventDisplays = 5);
  ~Tpc_PolyClusterDisplay_Sim() override;

  int Init(PHCompositeNode*) override;
  int process_event(PHCompositeNode*) override;
  int End(PHCompositeNode*) override;

  // ---- as Tpc_PolyClusterDisplay
  void setClusterNodeName(const std::string& n) { m_clusterNodeName = n; }
  void setTpc_PolyTrackNodeName(const std::string& n) { m_finalTrackNodeName = n; }
  void setTpc_PolyTrackVertexNodeName(const std::string& n) { m_finalTrackVertexNodeName = n; }
  void setMagneticFieldTesla(double b) { m_magneticFieldTesla = b; }
  void setZRange(double zmin, double zmax)
  {
    m_zmin = zmin;
    m_zmax = zmax;
  }
  void setTrackVertexZRange(double zmin, double zmax)
  {
    m_trackVertexZMin = zmin;
    m_trackVertexZMax = zmax;
  }
  void setXYRange(double xymax) { m_xymax = xymax; }
  void setUseStraightLineTracks(bool v) { m_useStraightLineTracks = v; }

  // ---- what is drawn
  void setDrawClusters(bool v) { m_drawClusters = v; }  // false: only lines and vertices
  void setDrawUnselectedClusters(bool v) { m_drawUnselectedClusters = v; }  // clusters without a selected final vertex, gray
  void setDrawRecoLines(bool v) { m_drawReco = v; }
  void setDrawTruth(bool v) { m_drawTruth = v; }
  void setDrawTruthVertices(bool v) { m_drawTruthVertices = v; }
  void setDrawLegend(bool v) { m_drawLegend = v; }
  void setRecoColorByTruth(bool v) { m_recoColorByTruth = v; }
  // truth line from the production vertex through the silicon (true) or TPC G4 hits only (false)
  void setTruthFromVertex(bool v) { m_truthFromVertex = v; }
  // apply setTrackVertexZRange also to the truth production vertex
  void setTruthVertexZCut(bool v) { m_truthVertexZCut = v; }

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

  std::string m_outfilename;
  std::string m_clusterNodeName;
  std::string m_finalTrackNodeName;
  std::string m_finalTrackVertexNodeName;
  unsigned int m_maxEventDisplays;
  unsigned int m_evt;
  unsigned int m_eventsSaved;
  double m_zmin;
  double m_zmax;
  double m_trackVertexZMin;
  double m_trackVertexZMax;
  double m_xymax;
  double m_magneticFieldTesla;
  bool m_useStraightLineTracks;

  bool m_drawClusters;
  bool m_drawUnselectedClusters;
  bool m_drawReco;
  bool m_drawTruth;
  bool m_drawTruthVertices;
  bool m_drawLegend;
  bool m_recoColorByTruth;
  bool m_truthFromVertex;
  bool m_truthVertexZCut;
  Tpc_SimTruthDisplayTools::Selection m_truthSel;
  Tpc_SimTruthDisplayTools::LineStyle m_style;
  Tpc_SimTruthDisplayTools::Collector m_truth;

  TFile* m_outfile;
  Tpc_PolyClusterContainer* m_clusters;
  Tpc_PolyTrackContainer* m_finalTracks;
  Tpc_PolyTrackVertexContainer* m_finalTrackVertices;
};

#endif
