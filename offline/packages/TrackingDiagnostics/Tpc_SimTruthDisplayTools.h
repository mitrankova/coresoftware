#ifndef TPC_SIMTRUTHDISPLAYTOOLS_H
#define TPC_SIMTRUTHDISPLAYTOOLS_H

// Truth information for the simulation event displays
// (Tpc_AssembledTrackDisplay_Sim, Tpc_ModuleTrackDisplay_Sim, Tpc_PolyClusterDisplay_Sim).
//
// Two kinds of truth trajectories are built for every generated particle:
//
//   signal  where the particle's charge was read out: TPC hits (TRKR_HITSET) are linked to G4 hits
//           through TRKR_HITTRUTHASSOC and to the particle through the G4 hit track id. The hits of
//           one G4 step are averaged (ADC weighted) to one point, in the readout coordinates of the
//           display (time bin, pad, layer, phi, radius), and the points are ordered by G4 time.
//           Drift and distortions are included, so the line lies on the particle's own hits.
//
//   g4      the generated trajectory itself: the production vertex followed by the G4 hits of
//           MVTX, INTT, TPC and TPOT, ordered by G4 time, in global x, y, z.
//
// Species colors: pi blue, K green, p red, e magenta, mu orange, anything else gray.

#include <trackbase/TrkrDefs.h>

#include <array>
#include <functional>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

class PHCompositeNode;
class TCanvas;
class TLegend;
class TObject;
class TPolyLine3D;

namespace Tpc_SimTruthDisplayTools
{
  enum Species
  {
    kPion = 0,
    kKaon,
    kProton,
    kElectron,
    kMuon,
    kOther,
    kNSpecies
  };

  int species_of_pid(int pid);
  int species_color(int species);
  const char* species_name(int species);

  // line attributes of truth and reconstructed lines
  // NOLINTBEGIN(misc-non-private-member-variables-in-classes)
  struct LineStyle
  {
    int truthStyle = 2;  // dashed
    int truthWidth = 6;
    int recoStyle = 1;  // solid
    int recoWidth = 2;
    int unmatchedRecoColor = 920 + 2;  // kGray + 2
  };

  // which generated particles get a truth line
  struct Selection
  {
    bool embeddedOnly = false;  // only particles from embedded generators (e.g. the simple gun)
    bool primaryOnly = false;   // only particles from the event generator (no Geant secondaries)
    unsigned int minLayers = 5;  // at least this many TPC layers with signal or with G4 hits
    double minPt = 0.0;          // GeV, at the production vertex
  };

  // one averaged point of the readout signal of a particle
  struct SignalPoint
  {
    int side = 0;
    int sector = 0;
    int module = 0;
    double layer = 0;   // ADC-weighted mean
    double pad = 0;     // ADC-weighted mean of the pad number as stored in the hit key
    double tbin = 0;
    double phi = 0;     // in (-pi, pi]
    double radius = 0;
    double time = 0;    // G4 time of the step, for ordering
    double weight = 0;  // ADC
  };

  enum G4PointSource
  {
    kVertex = 0,
    kMvtx,
    kIntt,
    kTpc,
    kTpot
  };

  struct G4Point
  {
    double x = 0;
    double y = 0;
    double z = 0;
    double t = 0;
    int source = kVertex;
  };

  struct Particle
  {
    int trackid = 0;
    int pid = 0;
    int species = kOther;
    int embed = 0;
    bool primary = false;
    double pt = 0;
    double eta = 0;
    double vx = 0;
    double vy = 0;
    double vz = 0;
    std::set<unsigned int> signalLayers;
    std::set<unsigned int> g4Layers;
    std::vector<SignalPoint> signal;  // ordered by time
    std::vector<G4Point> g4;          // vertex first, then ordered by time
  };
  // NOLINTEND(misc-non-private-member-variables-in-classes)

  // Maps a TPC hit to the display's (phi, radius); returns false if the hit is not drawable.
  using HitMapper = std::function<bool(TrkrDefs::hitsetkey, TrkrDefs::hitkey, double& phi, double& radius)>;
  using HitIndex = std::pair<TrkrDefs::hitsetkey, TrkrDefs::hitkey>;

  class Collector
  {
   public:
    // Collect the truth of one event. With signal = true the TPC hits are linked to the particles
    // (needs TRKR_HITSET, TRKR_HITTRUTHASSOC, G4HIT_TPC, G4TruthInfo and a mapper); with g4 = true
    // the G4 hits are collected (needs G4TruthInfo and the G4HIT_* nodes that exist).
    // Returns false if the needed nodes are missing.
    bool collect(PHCompositeNode* topNode, const HitMapper& mapper, bool signal, bool g4,
                 const Selection& sel, int verbosity);

    // selected particles, by G4 track id
    const std::map<int, Particle>& particles() const { return m_particles; }

    // truth particle of these hits (any particle, selected or not): each hit votes, with its ADC,
    // for the particle that deposited most of its charge; 0 if none. fraction = the winner's share
    // of the voting ADC.
    int dominant_particle(const std::vector<HitIndex>& hits, double* fraction = nullptr) const;

    // species of any particle that left signal or G4 hits in this event (kOther if unknown)
    int species_of_track(int trackid) const;

    void clear();

   private:
    std::map<int, Particle> m_particles;
    std::map<unsigned long long, std::vector<std::pair<int, double>>> m_hitTruth;  // hit -> (track id, ADC share by deposited energy)
    std::map<int, int> m_speciesAll;
  };

  unsigned long long hit_uid(TrkrDefs::hitsetkey hsk, TrkrDefs::hitkey hk);

  // style helpers
  void style_truth_line(TPolyLine3D* line, int species, const LineStyle& style);
  void style_reco_line(TPolyLine3D* line, int color, const LineStyle& style);

  // Polyline(s) through 3D points; a new line starts where breakBefore[i] is true.
  std::vector<TPolyLine3D*> make_lines(const std::vector<std::array<double, 3>>& points,
                                       const std::vector<bool>& breakBefore);

  // Legend with one colored entry per species in speciesPresent (all species if empty), then the
  // truth line style and, if withReco, the reco line style. Its height follows the number of rows.
  // The returned legend owns the dummy objects it shows; delete them with delete_legend().
  TLegend* make_legend(double x1, double y1, double x2, double y2, const LineStyle& style,
                       bool withReco, const std::set<int>& speciesPresent);
  void delete_legend(TLegend* legend);

  // Delete a canvas after it was written, without letting it delete the objects drawn in it:
  // they are first taken out of its list of primitives. The caller owns and deletes them, and
  // may draw the same objects in the next canvas.
  void close_canvas(TCanvas* canvas, const std::vector<TObject*>& drawn);
}  // namespace Tpc_SimTruthDisplayTools

#endif
