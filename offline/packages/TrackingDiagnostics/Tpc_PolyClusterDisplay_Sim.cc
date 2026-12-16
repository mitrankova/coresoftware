#include "Tpc_PolyClusterDisplay_Sim.h"

#include "tpctrackreco/Tpc_PolyCluster.h"
#include "tpctrackreco/Tpc_PolyClusterContainer.h"
#include "tpctrackreco/Tpc_PolyTrack.h"
#include "tpctrackreco/Tpc_PolyTrackContainer.h"
#include "tpctrackreco/Tpc_PolyTrackVertex.h"
#include "tpctrackreco/Tpc_PolyTrackVertexContainer.h"

#include <fun4all/Fun4AllReturnCodes.h>
#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>

#include <TCanvas.h>
#include <TColor.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TH3F.h>
#include <TLegend.h>
#include <TPolyLine3D.h>
#include <TPolyMarker3D.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <vector>

namespace
{
  // largest step between consecutive G4 points of one truth line: TPC G4 hits are about one
  // layer apart; between the vertex, MVTX, INTT and TPC the radial gaps are up to about 20 cm
  constexpr double kTruthTpcGap = 5.0;   // cm
  constexpr double kTruthAnyGap = 30.0;  // cm

  int cluster_color(const unsigned int icluster)
  {
    static const int colors[] = {
        kRed + 1, kBlue + 1, kGreen + 2, kMagenta + 1, kCyan + 2,
        kOrange + 7, kViolet + 1, kAzure + 1, kPink + 7, kTeal + 3};
    return colors[icluster % (sizeof(colors) / sizeof(colors[0]))];
  }

  bool cluster_group_z_range(const std::vector<const Tpc_PolyCluster*>& clusters,
                             const double display_zmin,
                             const double display_zmax,
                             double& zmin,
                             double& zmax)
  {
    if (clusters.empty())
    {
      return false;
    }

    zmin = std::numeric_limits<double>::max();
    zmax = -std::numeric_limits<double>::max();

    auto update_range = [&](const double z)
    {
      if (!std::isfinite(z))
      {
        return;
      }
      zmin = std::min(zmin, z);
      zmax = std::max(zmax, z);
    };

    for (const Tpc_PolyCluster* cluster : clusters)
    {
      if (!cluster || !cluster->isValid())
      {
        continue;
      }
      update_range(cluster->get_centroid_z());
    }

    if (zmin == std::numeric_limits<double>::max() || zmax == -std::numeric_limits<double>::max())
    {
      return false;
    }

    zmin = std::max(zmin, display_zmin);
    zmax = std::min(zmax, display_zmax);
    if (zmin > zmax)
    {
      return false;
    }

    if (zmin == zmax)
    {
      zmin = std::max(zmin - 0.1, display_zmin);
      zmax = std::min(zmax + 0.1, display_zmax);
    }

    return zmin < zmax;
  }

  bool track_vertex_z_selected(const Tpc_PolyTrackVertex* vtx,
                               const double vertex_zmin,
                               const double vertex_zmax)
  {
    if (!vtx)
    {
      return false;
    }
    const double z0 = vtx->get_z0();
    return std::isfinite(z0) && z0 >= vertex_zmin && z0 <= vertex_zmax;
  }

  bool poly_track_xy_at_z(const Tpc_PolyTrack* trk,
                          const double z,
                          const double magnetic_field_tesla,
                          const double arc_direction,
                          const bool use_straight_line,
                          double& x,
                          double& y)
  {
    if (!trk || trk->get_fit_status() == 0 || !std::isfinite(z))
    {
      return false;
    }

    const double x0 = trk->get_x();
    const double y0 = trk->get_y();
    const double z0 = trk->get_z();
    const double px = trk->get_px();
    const double py = trk->get_py();
    const double pz = trk->get_pz();
    const double charge = trk->get_charge();
    if (!std::isfinite(x0) || !std::isfinite(y0) || !std::isfinite(z0) ||
        !std::isfinite(px) || !std::isfinite(py) || !std::isfinite(pz) ||
        !std::isfinite(charge))
    {
      return false;
    }

    const double dz = z - z0;
    if (use_straight_line || std::fabs(charge * magnetic_field_tesla) < 1.0e-12)
    {
      if (std::fabs(pz) < 1.0e-12)
      {
        return false;
      }
      x = x0 + arc_direction * px / pz * dz;
      y = y0 + arc_direction * py / pz * dz;
      return std::isfinite(x) && std::isfinite(y);
    }

    const double pt = std::hypot(px, py);
    if (pt <= 0.0 || std::fabs(pz) < 1.0e-12)
    {
      return false;
    }

    const double signed_radius = pt / (0.003 * charge * magnetic_field_tesla);
    const double radius = std::fabs(signed_radius);
    if (!std::isfinite(radius) || radius <= 0.0)
    {
      return false;
    }

    const double tx = px / pt;
    const double ty = py / pt;
    const double sign = signed_radius > 0.0 ? 1.0 : -1.0;
    const double xc = x0 + sign * radius * ty;
    const double yc = y0 - sign * radius * tx;
    const double phi0 = std::atan2(y0 - yc, x0 - xc);
    const double dzds = pz / pt;
    if (std::fabs(dzds) < 1.0e-12)
    {
      return false;
    }

    const double arc = arc_direction * dz / dzds;
    const double phi = phi0 - sign * arc / radius;
    x = xc + radius * std::cos(phi);
    y = yc + radius * std::sin(phi);
    return std::isfinite(x) && std::isfinite(y);
  }

  double cluster_line_residual2(const Tpc_PolyTrack* poly_track,
                                const std::vector<const Tpc_PolyCluster*>& clusters,
                                const double magnetic_field_tesla,
                                const double arc_direction,
                                const bool use_straight_line)
  {
    if (!poly_track || clusters.empty())
    {
      return std::numeric_limits<double>::max();
    }

    double sum = 0.0;
    unsigned int n = 0;
    for (const Tpc_PolyCluster* cluster : clusters)
    {
      if (!cluster || !cluster->isValid())
      {
        continue;
      }
      const double cx = cluster->get_centroid_x();
      const double cy = cluster->get_centroid_y();
      const double cz = cluster->get_centroid_z();
      if (!std::isfinite(cx) || !std::isfinite(cy) || !std::isfinite(cz))
      {
        continue;
      }

      double x = 0.0;
      double y = 0.0;
      if (!poly_track_xy_at_z(poly_track, cz, magnetic_field_tesla, arc_direction, use_straight_line, x, y))
      {
        continue;
      }

      const double dx = x - cx;
      const double dy = y - cy;
      sum += dx * dx + dy * dy;
      ++n;
    }

    return n > 0 ? sum / static_cast<double>(n) : std::numeric_limits<double>::max();
  }

  TPolyLine3D* make_poly_track_line(const Tpc_PolyTrack* trk,
                                    const double zmin,
                                    const double zmax,
                                    const double xymax,
                                    const double magnetic_field_tesla,
                                    const double arc_direction,
                                    const bool use_straight_line,
                                    const int color)
  {
    if (!trk || trk->get_fit_status() == 0)
    {
      return nullptr;
    }

    std::vector<double> zs;
    std::vector<double> xs;
    std::vector<double> ys;
    const unsigned int nsteps = 80;
    zs.reserve(nsteps + 1);
    xs.reserve(nsteps + 1);
    ys.reserve(nsteps + 1);

    for (unsigned int istep = 0; istep <= nsteps; ++istep)
    {
      const double f = static_cast<double>(istep) / static_cast<double>(nsteps);
      const double z = zmin + f * (zmax - zmin);
      double x = 0.0;
      double y = 0.0;
      if (!poly_track_xy_at_z(trk, z, magnetic_field_tesla, arc_direction, use_straight_line, x, y))
      {
        continue;
      }
      if (std::fabs(x) > xymax || std::fabs(y) > xymax)
      {
        continue;
      }
      zs.push_back(z);
      xs.push_back(x);
      ys.push_back(y);
    }

    if (zs.size() < 2)
    {
      return nullptr;
    }
    TPolyLine3D* line = new TPolyLine3D(static_cast<int>(zs.size()));
    for (unsigned int i = 0; i < zs.size(); ++i)
    {
      line->SetPoint(static_cast<int>(i), zs[i], xs[i], ys[i]);
    }
    line->SetLineColor(color);
    line->SetLineWidth(3);
    return line;
  }

  TPolyMarker3D* make_cluster_marker(const double z,
                                     const double x,
                                     const double y,
                                     const int color)
  {
    TPolyMarker3D* marker = new TPolyMarker3D(1);
    marker->SetPoint(0, z, x, y);
    marker->SetMarkerColor(color);
    marker->SetMarkerStyle(20);
    marker->SetMarkerSize(1.4);
    return marker;
  }

  TPolyMarker3D* make_pca_marker(const Tpc_PolyTrackVertex* vtx,
                                 const double zmin,
                                 const double zmax,
                                 const double xymax,
                                 const int color)
  {
    if (!vtx || !vtx->get_pca_valid())
    {
      return nullptr;
    }

    const double x = vtx->get_pca_x();
    const double y = vtx->get_pca_y();
    const double z = vtx->get_pca_z();
    if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z))
    {
      return nullptr;
    }
    if (z < zmin || z > zmax)
    {
      return nullptr;
    }
    if (std::fabs(x) > xymax || std::fabs(y) > xymax)
    {
      return nullptr;
    }

    TPolyMarker3D* marker = new TPolyMarker3D(1);
    marker->SetPoint(0, z, x, y);
    marker->SetMarkerColor(color);
    marker->SetMarkerStyle(20);
    marker->SetMarkerSize(1.2);
    return marker;
  }

  TPolyMarker3D* make_collision_vertex_marker(const double x,
                                              const double y,
                                              const double z,
                                              const double zmin,
                                              const double zmax,
                                              const double xymax)
  {
    if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z))
    {
      return nullptr;
    }
    if (z < zmin || z > zmax)
    {
      return nullptr;
    }
    if (std::fabs(x) > xymax || std::fabs(y) > xymax)
    {
      return nullptr;
    }

    TPolyMarker3D* marker = new TPolyMarker3D(1);
    marker->SetPoint(0, z, x, y);
    marker->SetMarkerColor(kBlack);
    marker->SetMarkerStyle(29);
    marker->SetMarkerSize(2.0);
    return marker;
  }

  bool inside_display(const double z, const double x, const double y,
                      const double zmin, const double zmax, const double xymax)
  {
    return std::isfinite(x) && std::isfinite(y) && std::isfinite(z) &&
           z >= zmin && z <= zmax && std::fabs(x) <= xymax && std::fabs(y) <= xymax;
  }
}  // namespace

Tpc_PolyClusterDisplay_Sim::Tpc_PolyClusterDisplay_Sim(const std::string& name,
                                                       const std::string& outfilename,
                                                       const std::string& clusterNodeName,
                                                       const unsigned int maxEventDisplays)
  : SubsysReco(name)
  , m_outfilename(outfilename)
  , m_clusterNodeName(clusterNodeName)
  , m_finalTrackNodeName("TPC_POLYTRACKS")
  , m_finalTrackVertexNodeName("TPC_POLYTRACKVERTICES")
  , m_maxEventDisplays(maxEventDisplays)
  , m_evt(0)
  , m_eventsSaved(0)
  , m_zmin(-102.0)
  , m_zmax(102.0)
  , m_trackVertexZMin(-20.0)
  , m_trackVertexZMax(20.0)
  , m_xymax(85.0)
  , m_magneticFieldTesla(1.4)
  , m_useStraightLineTracks(false)
  , m_drawClusters(true)
  , m_drawUnselectedClusters(true)
  , m_drawReco(true)
  , m_drawTruth(true)
  , m_drawTruthVertices(true)
  , m_drawLegend(true)
  , m_recoColorByTruth(true)
  , m_truthFromVertex(true)
  , m_truthVertexZCut(true)
  , m_outfile(nullptr)
  , m_clusters(nullptr)
  , m_finalTracks(nullptr)
  , m_finalTrackVertices(nullptr)
{
}

Tpc_PolyClusterDisplay_Sim::~Tpc_PolyClusterDisplay_Sim()
{
  delete m_outfile;
  m_outfile = nullptr;
}

int Tpc_PolyClusterDisplay_Sim::Init(PHCompositeNode* /*unused*/)
{
  // cppcheck-suppress publicAllocationError
  m_outfile = new TFile(m_outfilename.c_str(), "RECREATE");
  if (!m_outfile || m_outfile->IsZombie())
  {
    std::cerr << Name() << "::Init - cannot open output file " << m_outfilename << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  m_outfile->mkdir("events");
  std::cout << Name() << "::Init - writing up to " << m_maxEventDisplays << " events to " << m_outfilename
            << (m_drawClusters ? "" : " (lines only, no clusters)") << (m_drawTruth ? ", with truth lines" : "") << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}

bool Tpc_PolyClusterDisplay_Sim::get_nodes(PHCompositeNode* topNode)
{
  m_clusters = findNode::getClass<Tpc_PolyClusterContainer>(topNode, m_clusterNodeName);
  if (!m_clusters)
  {
    std::cerr << Name() << " - missing " << m_clusterNodeName << std::endl;
    return false;
  }
  m_finalTracks = findNode::getClass<Tpc_PolyTrackContainer>(topNode, m_finalTrackNodeName);
  if (!m_finalTracks)
  {
    std::cerr << Name() << " - missing " << m_finalTrackNodeName << ", drawing clusters without fitted lines" << std::endl;
  }
  m_finalTrackVertices = findNode::getClass<Tpc_PolyTrackVertexContainer>(topNode, m_finalTrackVertexNodeName);
  if (!m_finalTrackVertices)
  {
    std::cerr << Name() << " - missing " << m_finalTrackVertexNodeName
              << ", drawing without final-track PCA/collision vertices" << std::endl;
  }
  return true;
}

int Tpc_PolyClusterDisplay_Sim::process_event(PHCompositeNode* topNode)
{
  ++m_evt;
  if (!get_nodes(topNode))
  {
    return Fun4AllReturnCodes::EVENT_OK;
  }
  if (!m_outfile || m_eventsSaved >= m_maxEventDisplays)
  {
    return Fun4AllReturnCodes::EVENT_OK;
  }

  // ---- truth: G4 trajectories for the lines, readout signal links for the reco colors
  if (m_drawTruth || m_drawTruthVertices || m_recoColorByTruth)
  {
    const Tpc_SimTruthDisplayTools::HitMapper any_hit =
        [](const TrkrDefs::hitsetkey /*hsk*/, const TrkrDefs::hitkey /*hk*/, double& phi, double& radius)
    {
      phi = 0.0;
      radius = 0.0;
      return true;
    };
    m_truth.collect(topNode, any_hit, m_recoColorByTruth, m_drawTruth || m_drawTruthVertices, m_truthSel, Verbosity());
  }
  else
  {
    m_truth.clear();
  }

  TDirectory* eventsTop = m_outfile->GetDirectory("events");
  if (!eventsTop)
  {
    eventsTop = m_outfile->mkdir("events");
  }
  eventsTop->cd();
  TDirectory* eventDir = eventsTop->mkdir(std::format("event_{:06}", m_evt).c_str());
  if (!eventDir)
  {
    return Fun4AllReturnCodes::EVENT_OK;
  }
  eventDir->cd();

  // the frame is never filled: one bin per axis keeps the same axes without memory
  auto* h3 = new TH3F(std::format("h3_evt{:06}_tpc_polycluster_centroids_bothsides", m_evt).c_str(),
                      std::format("event {} both sides Tpc_PolyCluster centroids and truth;z [cm];x [cm];y [cm]", m_evt).c_str(),
                      1, m_zmin, m_zmax, 1, -m_xymax, m_xymax, 1, -m_xymax, m_xymax);
  h3->SetStats(false);
  h3->SetDirectory(nullptr);

  std::vector<TPolyMarker3D*> markers;
  std::vector<TPolyMarker3D*> pca_markers;
  std::vector<TPolyMarker3D*> collision_vertex_markers;
  std::vector<TPolyMarker3D*> truth_vertex_markers;
  std::vector<TPolyLine3D*> lines;
  std::vector<TPolyLine3D*> truth_lines;
  std::map<unsigned int, const Tpc_PolyTrackVertex*> poly_track_vertices_by_assembled_track_id;
  std::map<unsigned int, std::vector<const Tpc_PolyCluster*>> clusters_by_assembled_track_id;
  std::vector<const Tpc_PolyCluster*> unselected_clusters;  // no final vertex in the z window
  const unsigned int nvertices = m_finalTrackVertices ? m_finalTrackVertices->size() : 0;
  for (unsigned int ivtx = 0; ivtx < nvertices; ++ivtx)
  {
    const Tpc_PolyTrackVertex* vtx = m_finalTrackVertices->get_vertex(ivtx);
    if (vtx)
    {
      poly_track_vertices_by_assembled_track_id[vtx->get_source_assembled_track_id()] = vtx;
    }
  }

  // ---- clusters, grouped by their assembled track
  const bool applyTrackVertexZRange = m_finalTrackVertices != nullptr;
  const unsigned int nclusters_total = m_clusters->size();
  unsigned int nclusters = 0;
  for (unsigned int icluster = 0; icluster < nclusters_total; ++icluster)
  {
    const Tpc_PolyCluster* cluster = m_clusters->get_cluster(icluster);
    if (!cluster || !cluster->isValid())
    {
      continue;
    }
    const unsigned int source_id = cluster->get_source_assembled_track_id();
    const auto vertex_iter = poly_track_vertices_by_assembled_track_id.find(source_id);
    if (applyTrackVertexZRange &&
        (vertex_iter == poly_track_vertices_by_assembled_track_id.end() ||
         !track_vertex_z_selected(vertex_iter->second, m_trackVertexZMin, m_trackVertexZMax)))
    {
      unselected_clusters.push_back(cluster);
      continue;
    }
    clusters_by_assembled_track_id[source_id].push_back(cluster);
    ++nclusters;
  }

  // ---- color of every assembled track: species of its dominant truth particle, or the palette
  std::map<unsigned int, int> track_colors;
  std::set<int> reco_species;  // species of the matched particles, for the legend
  for (const auto& kv : clusters_by_assembled_track_id)
  {
    int color = cluster_color(kv.first);
    if (m_recoColorByTruth)
    {
      std::vector<Tpc_SimTruthDisplayTools::HitIndex> hits;
      for (const Tpc_PolyCluster* cluster : kv.second)
      {
        for (const auto& h : cluster->get_hit_indices())
        {
          hits.emplace_back(h.first, h.second);
        }
      }
      const int truth_id = m_truth.dominant_particle(hits);
      if (truth_id != 0)
      {
        const int species = m_truth.species_of_track(truth_id);
        reco_species.insert(species);
        color = Tpc_SimTruthDisplayTools::species_color(species);
      }
      else
      {
        color = m_style.unmatchedRecoColor;
      }
    }
    track_colors[kv.first] = color;
  }
  auto color_of = [&](const unsigned int source_id, const unsigned int fallback)
  {
    auto it = track_colors.find(source_id);
    return it != track_colors.end() ? it->second : cluster_color(fallback);
  };

  unsigned int nclustersPlotted = 0;
  if (m_drawClusters)
  {
    for (const auto& kv : clusters_by_assembled_track_id)
    {
      for (const Tpc_PolyCluster* cluster : kv.second)
      {
        const double x = cluster->get_centroid_x();
        const double y = cluster->get_centroid_y();
        const double z = cluster->get_centroid_z();
        if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z) || z < m_zmin || z > m_zmax)
        {
          continue;
        }
        markers.push_back(make_cluster_marker(z, x, y, color_of(kv.first, kv.first)));
        ++nclustersPlotted;
      }
    }
    if (m_drawUnselectedClusters)
    {
      for (const Tpc_PolyCluster* cluster : unselected_clusters)
      {
        const double x = cluster->get_centroid_x();
        const double y = cluster->get_centroid_y();
        const double z = cluster->get_centroid_z();
        if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z) || z < m_zmin || z > m_zmax)
        {
          continue;
        }
        TPolyMarker3D* marker = make_cluster_marker(z, x, y, kGray + 1);
        marker->SetMarkerStyle(24);
        marker->SetMarkerSize(0.8);
        markers.push_back(marker);
      }
    }
  }

  // ---- reconstructed poly-track lines
  const unsigned int npoly_tracks = m_finalTracks ? m_finalTracks->size() : 0;
  for (unsigned int ifinal = 0; ifinal < npoly_tracks && m_drawReco; ++ifinal)
  {
    const Tpc_PolyTrack* trk = m_finalTracks->get_track(ifinal);
    if (!trk)
    {
      continue;
    }
    const auto cluster_iter = clusters_by_assembled_track_id.find(trk->get_source_assembled_track_id());
    if (cluster_iter == clusters_by_assembled_track_id.end())
    {
      continue;
    }
    double line_zmin = m_zmin;
    double line_zmax = m_zmax;
    if (!cluster_group_z_range(cluster_iter->second, m_zmin, m_zmax, line_zmin, line_zmax))
    {
      continue;
    }
    const bool use_straight_line = m_useStraightLineTracks || std::fabs(trk->get_charge() * m_magneticFieldTesla) < 1.0e-12;
    const double forward_residual2 = cluster_line_residual2(trk, cluster_iter->second, m_magneticFieldTesla, 1.0, use_straight_line);
    const double reverse_residual2 = cluster_line_residual2(trk, cluster_iter->second, m_magneticFieldTesla, -1.0, use_straight_line);
    const double arc_direction = forward_residual2 <= reverse_residual2 ? 1.0 : -1.0;
    const int color = color_of(trk->get_source_assembled_track_id(), trk->get_source_assembled_track_id());
    TPolyLine3D* line = make_poly_track_line(trk, line_zmin, line_zmax, m_xymax, m_magneticFieldTesla, arc_direction,
                                             use_straight_line, color);
    if (line)
    {
      Tpc_SimTruthDisplayTools::style_reco_line(line, color, m_style);
      lines.push_back(line);
    }
  }

  // ---- PCA and collision vertices (as Tpc_PolyClusterDisplay)
  for (unsigned int ivtx = 0; ivtx < nvertices; ++ivtx)
  {
    const Tpc_PolyTrackVertex* vtx = m_finalTrackVertices->get_vertex(ivtx);
    if (!vtx || !track_vertex_z_selected(vtx, m_trackVertexZMin, m_trackVertexZMax))
    {
      continue;
    }
    const int color = color_of(vtx->get_source_assembled_track_id(), vtx->get_track_id());
    TPolyMarker3D* marker = make_pca_marker(vtx, m_zmin, m_zmax, m_xymax, color);
    if (marker)
    {
      pca_markers.push_back(marker);
    }
  }
  const unsigned int ncollision_vertices = (m_finalTrackVertices && m_finalTrackVertices->get_collision_vertex_valid())
                                               ? m_finalTrackVertices->get_collision_vertex_count()
                                               : 0;
  for (unsigned int ivtx = 0; ivtx < ncollision_vertices; ++ivtx)
  {
    TPolyMarker3D* marker = make_collision_vertex_marker(m_finalTrackVertices->get_collision_x(ivtx),
                                                         m_finalTrackVertices->get_collision_y(ivtx),
                                                         m_finalTrackVertices->get_collision_z(ivtx),
                                                         m_zmin, m_zmax, m_xymax);
    if (marker)
    {
      collision_vertex_markers.push_back(marker);
    }
  }

  // ---- truth trajectories and production vertices
  std::set<int> species_present;
  if (m_drawReco || m_drawClusters)
  {
    species_present = reco_species;
  }
  std::set<std::array<long, 3>> truth_vertices_drawn;
  for (const auto& kv : m_truth.particles())
  {
    const Tpc_SimTruthDisplayTools::Particle& p = kv.second;
    if (m_truthVertexZCut && (p.vz < m_trackVertexZMin || p.vz > m_trackVertexZMax))
    {
      continue;
    }
    if (m_drawTruth)
    {
      std::vector<std::array<double, 3>> points;
      std::vector<bool> breaks;
      bool outside = false;
      const Tpc_SimTruthDisplayTools::G4Point* prev = nullptr;
      for (const auto& g : p.g4)
      {
        if (!m_truthFromVertex && g.source != Tpc_SimTruthDisplayTools::kTpc)
        {
          continue;
        }
        if (!inside_display(g.z, g.x, g.y, m_zmin, m_zmax, m_xymax))
        {
          outside = true;  // the next point inside starts a new segment
          continue;
        }
        // a jump between consecutive points means the particle left the detector (e.g. a looper
        // going out of the TPC and coming back): start a new segment instead of a straight bridge
        bool gap = false;
        if (prev)
        {
          const double d = std::sqrt((g.x - prev->x) * (g.x - prev->x) + (g.y - prev->y) * (g.y - prev->y) +
                                     (g.z - prev->z) * (g.z - prev->z));
          const bool bothTpc = g.source == Tpc_SimTruthDisplayTools::kTpc && prev->source == Tpc_SimTruthDisplayTools::kTpc;
          gap = d > (bothTpc ? kTruthTpcGap : kTruthAnyGap);
        }
        breaks.push_back(outside || gap);
        outside = false;
        prev = &g;
        points.push_back({g.z, g.x, g.y});
      }
      const size_t before = truth_lines.size();
      for (TPolyLine3D* line : Tpc_SimTruthDisplayTools::make_lines(points, breaks))
      {
        Tpc_SimTruthDisplayTools::style_truth_line(line, p.species, m_style);
        truth_lines.push_back(line);
      }
      if (truth_lines.size() > before)
      {
        species_present.insert(p.species);
      }
    }
    if (m_drawTruthVertices && inside_display(p.vz, p.vx, p.vy, m_zmin, m_zmax, m_xymax))
    {
      // one marker per production vertex (10 um grid)
      const std::array<long, 3> vkey = {std::lround(p.vx * 1e3), std::lround(p.vy * 1e3), std::lround(p.vz * 1e3)};
      if (truth_vertices_drawn.insert(vkey).second)
      {
        auto* marker = new TPolyMarker3D(1);
        marker->SetPoint(0, p.vz, p.vx, p.vy);
        marker->SetMarkerColor(kGray + 3);
        marker->SetMarkerStyle(30);
        marker->SetMarkerSize(2.2);
        truth_vertex_markers.push_back(marker);
      }
    }
  }

  // ---- canvas: truth first, reco on top
  auto* c3 = new TCanvas(std::format("c3_evt{:06}_tpc_polycluster_z_x_y_centroids_bothsides", m_evt).c_str(),
                         std::format("event {} both sides Tpc_PolyCluster centroids and truth", m_evt).c_str(),
                         1200, 900);
  h3->Draw();
  for (TPolyLine3D* line : truth_lines)
  {
    line->Draw("same");
  }
  for (TPolyLine3D* line : lines)
  {
    line->Draw("same");
  }
  for (auto* group : {&markers, &pca_markers, &collision_vertex_markers, &truth_vertex_markers})
  {
    for (TPolyMarker3D* marker : *group)
    {
      marker->Draw("same");
    }
  }
  TLegend* legend = nullptr;
  if (m_drawLegend && (m_drawTruth || m_recoColorByTruth))
  {
    legend = Tpc_SimTruthDisplayTools::make_legend(0.01, 0.70, 0.24, 0.99, m_style,
                                                  m_recoColorByTruth && (m_drawReco || m_drawClusters), species_present);
    legend->Draw();
  }
  c3->Modified();
  c3->Update();
  c3->Write();
  {
    std::vector<TObject*> drawn = {h3, legend};
    drawn.insert(drawn.end(), truth_lines.begin(), truth_lines.end());
    drawn.insert(drawn.end(), lines.begin(), lines.end());
    for (auto* group : {&markers, &pca_markers, &collision_vertex_markers, &truth_vertex_markers})
    {
      drawn.insert(drawn.end(), group->begin(), group->end());
    }
    Tpc_SimTruthDisplayTools::close_canvas(c3, drawn);
  }

  Tpc_SimTruthDisplayTools::delete_legend(legend);
  for (auto* group : {&markers, &pca_markers, &collision_vertex_markers, &truth_vertex_markers})
  {
    for (TPolyMarker3D* marker : *group)
    {
      delete marker;
    }
  }
  for (auto* group : {&lines, &truth_lines})
  {
    for (TPolyLine3D* line : *group)
    {
      delete line;
    }
  }
  delete h3;

  std::cout << Name() << " - saved event " << m_evt
            << " clusters=" << nclusters_total
            << " selected_clusters=" << nclusters
            << " plotted=" << nclustersPlotted
            << " poly_tracks=" << npoly_tracks
            << " lines=" << lines.size()
            << " truth_particles=" << m_truth.particles().size()
            << " truth_lines=" << truth_lines.size()
            << " poly_track_vertices=" << nvertices
            << " pca_markers=" << pca_markers.size()
            << " collision_vertices=" << ncollision_vertices << std::endl;

  ++m_eventsSaved;
  return Fun4AllReturnCodes::EVENT_OK;
}

int Tpc_PolyClusterDisplay_Sim::End(PHCompositeNode* /*unused*/)
{
  if (m_outfile)
  {
    m_outfile->Close();
    delete m_outfile;
    m_outfile = nullptr;
  }
  return Fun4AllReturnCodes::EVENT_OK;
}
