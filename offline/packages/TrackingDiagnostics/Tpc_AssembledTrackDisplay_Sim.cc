#include "Tpc_AssembledTrackDisplay_Sim.h"

#include "tpctrackreco/IdealPadMap.h"
#include "tpctrackreco/Tpc_AssembledTrack.h"
#include "tpctrackreco/Tpc_AssembledTrackContainer.h"
#include "tpctrackreco/Tpc_FittingTools.h"

#include <fun4all/Fun4AllReturnCodes.h>
#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>

#include <trackbase/TpcDefs.h>
#include <trackbase/TrkrHit.h>
#include <trackbase/TrkrHitSet.h>
#include <trackbase/TrkrHitSetContainer.h>

#include <TCanvas.h>
#include <TColor.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TH3F.h>
#include <TLegend.h>
#include <TMath.h>
#include <TPolyLine3D.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <iostream>
#include <limits>
#include <set>
#include <string>
#include <vector>

namespace
{
  double wrap_phi(double phi)
  {
    while (phi > TMath::Pi())
    {
      phi -= 2.0 * TMath::Pi();
    }
    while (phi <= -TMath::Pi())
    {
      phi += 2.0 * TMath::Pi();
    }
    return phi;
  }

  double unwrap_phi_near(const double phi, const double reference)
  {
    double out = phi;
    while (out - reference > TMath::Pi())
    {
      out -= 2.0 * TMath::Pi();
    }
    while (out - reference < -TMath::Pi())
    {
      out += 2.0 * TMath::Pi();
    }
    return out;
  }

  bool is_good_number(const double x)
  {
    return std::isfinite(x) && std::fabs(x) < 1.0e30;
  }

  int track_color(const unsigned int itrk)
  {
    static const int colors[] = {
        kRed + 1, kBlue + 1, kGreen + 2, kMagenta + 1, kCyan + 2,
        kOrange + 7, kViolet + 1, kAzure + 1, kPink + 7, kTeal + 3};
    return colors[itrk % (sizeof(colors) / sizeof(colors[0]))];
  }

  unsigned long long make_unique_hit_id(const TrkrDefs::hitsetkey hsk,
                                        const TrkrDefs::hitkey hk)
  {
    return (static_cast<unsigned long long>(hsk) << 32U) |
           static_cast<unsigned long long>(hk);
  }

  void style_fit_line_3d(TPolyLine3D* line, const int color)
  {
    if (!line)
    {
      return;
    }
    line->SetLineColor(color);
    line->SetLineWidth(4);
    line->SetLineStyle(1);
  }

  double sagitta_model_derivative(const double xrot,
                                  const double x0,
                                  const double invR)
  {
    const double dx = xrot - x0;
    const double dx2 = dx * dx;
    const double invR2 = invR * invR;
    const double invR3 = invR2 * invR;
    const double invR5 = invR3 * invR2;
    return -invR * dx - 0.5 * invR3 * dx2 * dx - 0.375 * invR5 * dx2 * dx2 * dx;
  }

  double sagitta_phi_at_radius(const double radius,
                               const Tpc_FittingTools::SagittaFit& fit)
  {
    const double c = std::cos(fit.theta);
    const double s = std::sin(fit.theta);
    double yy = std::tan(fit.theta) * radius;

    for (unsigned int iter = 0; iter < 25; ++iter)
    {
      const double xrot = c * radius + s * yy;
      const double yrot = -s * radius + c * yy;
      const double f = Tpc_FittingTools::sagittaModel(xrot, fit.S, fit.x0, fit.invR);
      const double g = yrot - f;
      const double df = sagitta_model_derivative(xrot, fit.x0, fit.invR);
      const double dg = c - df * s;
      if (std::fabs(dg) < 1.0e-12)
      {
        break;
      }
      const double step = g / dg;
      yy -= step;
      if (std::fabs(step) < 1.0e-10)
      {
        break;
      }
    }

    return fit.b + yy;
  }

  // NOLINTBEGIN(misc-non-private-member-variables-in-classes)
  struct RadiusSort
  {
    const std::vector<Tpc_AssembledTrackDisplay_Sim::HitPoint>* pts;
    explicit RadiusSort(const std::vector<Tpc_AssembledTrackDisplay_Sim::HitPoint>* p)
      : pts(p)
    {
    }
    bool operator()(unsigned int a, unsigned int b) const
    {
      const Tpc_AssembledTrackDisplay_Sim::HitPoint& pa = (*pts)[a];
      const Tpc_AssembledTrackDisplay_Sim::HitPoint& pb = (*pts)[b];
      if (pa.radius != pb.radius)
      {
        return pa.radius < pb.radius;
      }
      return pa.tbin < pb.tbin;
    }
  };

  struct FitResult
  {
    FitResult()
      : ok(false)
      , use_sagitta(false)
      , phi_slope(0.0)
      , phi_intercept(0.0)
      , tbin_slope(0.0)
      , tbin_intercept(0.0)
      , rmin(0.0)
      , rmax(0.0)
    {
    }

    bool ok;
    bool use_sagitta;
    double phi_slope;
    double phi_intercept;
    double tbin_slope;
    double tbin_intercept;
    Tpc_FittingTools::SagittaFit phi_sagitta;
    double rmin;
    double rmax;
  };

  // NOLINTEND(misc-non-private-member-variables-in-classes)

  FitResult fit_assembled_track_points(const std::vector<Tpc_AssembledTrackDisplay_Sim::HitPoint>& pts,
                                       const int fit_mode,
                                       const double weight_power,
                                       const double weight_floor_frac)
  {
    FitResult result;
    if (pts.size() < 2)
    {
      return result;
    }

    std::vector<unsigned int> order;
    order.reserve(pts.size());
    for (unsigned int i = 0; i < pts.size(); ++i)
    {
      order.push_back(i);
    }
    std::sort(order.begin(), order.end(), RadiusSort(&pts));

    double max_adc = 0.0;
    for (const auto& p : pts)
    {
      max_adc = std::max(max_adc, static_cast<double>(p.adc));
    }
    if (max_adc <= 0.0)
    {
      max_adc = 1.0;
    }

    std::vector<Tpc_FittingTools::FitPoint> radius_phi_points;
    std::vector<Tpc_FittingTools::FitPoint> radius_tbin_points;
    radius_phi_points.reserve(pts.size());
    radius_tbin_points.reserve(pts.size());

    bool first = true;
    double phi_reference = 0.0;
    result.rmin = std::numeric_limits<double>::max();
    result.rmax = -std::numeric_limits<double>::max();

    for (unsigned int io : order)
    {
      const Tpc_AssembledTrackDisplay_Sim::HitPoint& p = pts[io];
      if (!is_good_number(p.radius) || !is_good_number(p.global_phi))
      {
        continue;
      }

      double phi = p.global_phi;
      if (first)
      {
        phi_reference = phi;
        first = false;
      }
      else
      {
        phi = unwrap_phi_near(phi, phi_reference);
        phi_reference = phi;
      }

      const double w = Tpc_FittingTools::adcWeight(static_cast<double>(p.adc), max_adc,
                                                   weight_power, weight_floor_frac);
      radius_phi_points.emplace_back(p.radius, phi, w);
      radius_tbin_points.emplace_back(p.radius, static_cast<double>(p.tbin), w);
      result.rmin = std::min(result.rmin, p.radius);
      result.rmax = std::max(result.rmax, p.radius);
    }

    if (radius_phi_points.size() < 2 || radius_tbin_points.size() < 2)
    {
      return result;
    }

    const Tpc_FittingTools::LineFit phi_fit = Tpc_FittingTools::fitLine(radius_phi_points);
    const Tpc_FittingTools::LineFit tbin_fit = Tpc_FittingTools::fitLine(radius_tbin_points);
    if (!phi_fit.ok || !tbin_fit.ok)
    {
      return result;
    }

    result.ok = true;
    result.phi_slope = phi_fit.slope;
    result.phi_intercept = phi_fit.intercept;
    result.tbin_slope = tbin_fit.slope;
    result.tbin_intercept = tbin_fit.intercept;

    if (fit_mode == Tpc_FittingTools::FIT_SAGITTA && radius_phi_points.size() >= 3)
    {
      result.phi_sagitta = Tpc_FittingTools::fitSagitta(radius_phi_points);
      result.use_sagitta = result.phi_sagitta.ok;
    }

    return result;
  }

  double fit_direction(const FitResult& fit)
  {
    if (!fit.ok)
    {
      return 0.0;
    }
    return fit.use_sagitta ? fit.phi_sagitta.theta : std::atan(fit.phi_slope);
  }

  double fit_theta(const FitResult& fit)
  {
    if (!fit.ok)
    {
      return 0.0;
    }
    return std::atan(fit.tbin_slope);
  }

  double fit_curvature(const FitResult& fit)
  {
    if (!fit.ok)
    {
      return 0.0;
    }
    return fit.use_sagitta ? fit.phi_sagitta.invR : 0.0;
  }

  void flush_fit_segment(std::vector<TPolyLine3D*>& lines,
                         std::vector<double>& tbin_values,
                         std::vector<double>& phi_values,
                         std::vector<double>& radius_values,
                         const int color,
                         const bool draw_xy)
  {
    if (tbin_values.size() < 2)
    {
      tbin_values.clear();
      phi_values.clear();
      radius_values.clear();
      return;
    }

    TPolyLine3D* line = new TPolyLine3D(static_cast<int>(tbin_values.size()));
    for (unsigned int i = 0; i < tbin_values.size(); ++i)
    {
      if (draw_xy)
      {
        const double x = radius_values[i] * std::cos(phi_values[i]);
        const double y = radius_values[i] * std::sin(phi_values[i]);
        line->SetPoint(static_cast<int>(i), tbin_values[i], x, y);
      }
      else
      {
        line->SetPoint(static_cast<int>(i), tbin_values[i], phi_values[i], radius_values[i]);
      }
    }
    style_fit_line_3d(line, color);
    lines.push_back(line);

    tbin_values.clear();
    phi_values.clear();
    radius_values.clear();
  }

  void add_fit_lines(std::vector<TPolyLine3D*>& lines,
                     const FitResult& fit,
                     const int color,
                     const bool draw_xy)
  {
    if (!fit.ok || fit.rmax <= fit.rmin)
    {
      return;
    }

    const int npts = 120;
    std::vector<double> seg_tbin;
    std::vector<double> seg_phi;
    std::vector<double> seg_radius;
    double previous_phi = 0.0;
    bool have_previous = false;

    for (int i = 0; i < npts; ++i)
    {
      const double f = static_cast<double>(i) / static_cast<double>(npts - 1);
      const double radius = fit.rmin + f * (fit.rmax - fit.rmin);
      double phi = fit.use_sagitta ? sagitta_phi_at_radius(radius, fit.phi_sagitta)
                                   : fit.phi_slope * radius + fit.phi_intercept;
      phi = wrap_phi(phi);
      const double tbin = fit.tbin_slope * radius + fit.tbin_intercept;

      if (!is_good_number(phi) || !is_good_number(tbin) || !is_good_number(radius))
      {
        continue;
      }

      const bool crosses_phi_edge = have_previous && std::fabs(phi - previous_phi) > TMath::Pi();
      if (crosses_phi_edge)
      {
        flush_fit_segment(lines, seg_tbin, seg_phi, seg_radius, color, draw_xy);
      }

      seg_tbin.push_back(tbin);
      seg_phi.push_back(phi);
      seg_radius.push_back(radius);
      previous_phi = phi;
      have_previous = true;
    }

    flush_fit_segment(lines, seg_tbin, seg_phi, seg_radius, color, draw_xy);
  }
}  // namespace

namespace
{
  // truth line breaks: a new segment starts across the phi = +-pi edge (phi view) or after a gap
  constexpr double kTruthRadiusGap = 6.0;  // cm
  constexpr double kTruthTbinGap = 40.0;   // time bins

  void add_truth_lines(const Tpc_SimTruthDisplayTools::Particle& p,
                       const int side,
                       const bool draw_xy,
                       const Tpc_SimTruthDisplayTools::LineStyle& style,
                       std::vector<TPolyLine3D*>& out)
  {
    std::vector<std::array<double, 3>> points;
    std::vector<bool> breaks;
    const Tpc_SimTruthDisplayTools::SignalPoint* prev = nullptr;
    for (const auto& s : p.signal)
    {
      if (s.side != side)
      {
        continue;
      }
      bool brk = false;
      if (prev)
      {
        brk = std::fabs(s.radius - prev->radius) > kTruthRadiusGap ||
              std::fabs(s.tbin - prev->tbin) > kTruthTbinGap ||
              (!draw_xy && std::fabs(s.phi - prev->phi) > TMath::Pi());
      }
      if (draw_xy)
      {
        points.push_back({s.tbin, s.radius * std::cos(s.phi), s.radius * std::sin(s.phi)});
      }
      else
      {
        points.push_back({s.tbin, s.phi, s.radius});
      }
      breaks.push_back(brk);
      prev = &s;
    }
    for (TPolyLine3D* line : Tpc_SimTruthDisplayTools::make_lines(points, breaks))
    {
      Tpc_SimTruthDisplayTools::style_truth_line(line, p.species, style);
      out.push_back(line);
    }
  }

  // NOLINTBEGIN(misc-non-private-member-variables-in-classes)
  struct DrawnTrack
  {
    unsigned int side = 0;
    bool single_module = false;
    int color = kBlack;
    int species = -1;  // species of the matched particle, -1 if none
    std::vector<Tpc_AssembledTrackDisplay_Sim::HitPoint> pts;
    FitResult fit;
  };
  // NOLINTEND(misc-non-private-member-variables-in-classes)

  void draw_lines(const std::vector<TPolyLine3D*>& lines)
  {
    for (TPolyLine3D* line : lines)
    {
      if (line)
      {
        line->Draw("same");
      }
    }
  }

  void delete_lines(std::vector<TPolyLine3D*>& lines)
  {
    for (TPolyLine3D* line : lines)
    {
      delete line;
    }
    lines.clear();
  }
}  // namespace

Tpc_AssembledTrackDisplay_Sim::HitPoint::HitPoint()
  : ok(false)
  , hitsetkey(0)
  , hitkey(0)
  , layer(0)
  , region(0)
  , sector(0)
  , side(0)
  , pad(0)
  , tbin(0)
  , adc(0)
  , global_phi(0.0)
  , radius(0.0)
{
}

Tpc_AssembledTrackDisplay_Sim::Tpc_AssembledTrackDisplay_Sim(const std::string& name,
                                                             const std::string& outfilename,
                                                             const std::string& trackNodeName,
                                                             const unsigned int maxEventDisplays)
  : SubsysReco(name)
  , m_outfilename(outfilename)
  , m_trackNodeName(trackNodeName)
  , m_maxEventDisplays(maxEventDisplays)
  , m_evt(0)
  , m_eventsSaved(0)
  , m_outfile(nullptr)
  , m_tracks(nullptr)
  , m_hits(nullptr)
  , m_idealPadMap(new IdealPadMap())
  , m_fitMode(Tpc_FittingTools::FIT_SAGITTA)
  , m_fitWeightPower(1.0)
  , m_fitWeightFloorFrac(0.05)
  , m_plotMinModules(0)
  , m_plotMaxModules(999999)
  , m_plotMinDirection(-1.0e30)
  , m_plotMaxDirection(1.0e30)
  , m_plotMinTheta(-1.0e30)
  , m_plotMaxTheta(1.0e30)
  , m_plotMinCurvature(-1.0e30)
  , m_plotMaxCurvature(1.0e30)
  , m_drawHits(true)
  , m_drawReco(true)
  , m_drawTruth(true)
  , m_drawLegend(true)
  , m_drawSingleModule(true)
  , m_recoColorByTruth(true)
{
}

Tpc_AssembledTrackDisplay_Sim::~Tpc_AssembledTrackDisplay_Sim()
{
  delete m_idealPadMap;
  m_idealPadMap = nullptr;
}

int Tpc_AssembledTrackDisplay_Sim::Init(PHCompositeNode* /*unused*/)
{
  // cppcheck-suppress publicAllocationError
  m_outfile = new TFile(m_outfilename.c_str(), "RECREATE");
  if (!m_outfile || m_outfile->IsZombie())
  {
    std::cerr << Name() << "::Init - cannot open output file " << m_outfilename << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  if (!m_idealPadMap)
  {
    m_idealPadMap = new IdealPadMap();
  }
  if (!m_idealPadMap->is_loaded() && m_idealPadMap->load_from_cdb(Verbosity()) != 0)
  {
    std::cerr << Name() << "::Init - failed to load IdealPadMap from CDB" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  m_outfile->mkdir("events");
  std::cout << Name() << "::Init - writing up to " << m_maxEventDisplays << " events to " << m_outfilename
            << (m_drawHits ? "" : " (lines only, no hits)") << (m_drawTruth ? ", with truth lines" : "") << std::endl;

  return Fun4AllReturnCodes::EVENT_OK;
}

int Tpc_AssembledTrackDisplay_Sim::process_event(PHCompositeNode* topNode)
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

  // ---- truth of this event, in the same (timebin, phi, radius) coordinates as the hits
  if (m_drawTruth || m_recoColorByTruth)
  {
    const Tpc_SimTruthDisplayTools::HitMapper mapper =
        [this](const TrkrDefs::hitsetkey hsk, const TrkrDefs::hitkey hk, double& phi, double& radius)
    {
      const HitPoint p = make_hit_point(hsk, hk);
      if (!p.ok)
      {
        return false;
      }
      phi = p.global_phi;
      radius = p.radius;
      return true;
    };
    m_truth.collect(topNode, mapper, true, false, m_truthSel, Verbosity());
  }
  else
  {
    m_truth.clear();
  }

  const unsigned int ntracks = m_tracks ? m_tracks->size() : 0;

  TDirectory* eventsTop = m_outfile->GetDirectory("events");
  if (!eventsTop)
  {
    eventsTop = m_outfile->mkdir("events");
  }
  eventsTop->cd();

  TDirectory* eventDir = eventsTop->mkdir(std::format("event_{:06}", m_evt).c_str());
  if (!eventDir)
  {
    std::cerr << Name() << "::process_event - failed to create event directory" << std::endl;
    return Fun4AllReturnCodes::EVENT_OK;
  }
  eventDir->cd();

  // ---- reconstructed tracks that pass the plot filters
  std::vector<DrawnTrack> drawn;
  for (unsigned int itrk = 0; itrk < ntracks; ++itrk)
  {
    const Tpc_AssembledTrack* trk = m_tracks->get_track(itrk);
    if (!trk)
    {
      continue;
    }
    const int trk_side = trk->get_side();
    if (trk_side < 0 || trk_side > 1)
    {
      continue;
    }
    const unsigned int nmodules = trk->get_nsegments();
    if (nmodules < m_plotMinModules || nmodules > m_plotMaxModules)
    {
      continue;
    }

    DrawnTrack d;
    d.side = static_cast<unsigned int>(trk_side);
    d.single_module = (nmodules == 1U);
    d.pts.reserve(trk->size_hit_indices());
    std::vector<Tpc_SimTruthDisplayTools::HitIndex> hit_indices;
    for (unsigned int ih = 0; ih < trk->size_hit_indices(); ++ih)
    {
      const Tpc_AssembledTrack::HitIndex idx = trk->get_hit_index(ih);
      const HitPoint p = make_hit_point(idx.first, idx.second);
      if (!p.ok)
      {
        continue;
      }
      d.pts.push_back(p);
      hit_indices.emplace_back(idx.first, idx.second);
    }

    d.fit = fit_assembled_track_points(d.pts, m_fitMode, m_fitWeightPower, m_fitWeightFloorFrac);
    if (!d.fit.ok)
    {
      continue;
    }
    const double direction = fit_direction(d.fit);
    const double theta = fit_theta(d.fit);
    const double curvature = fit_curvature(d.fit);
    if (direction < m_plotMinDirection || direction > m_plotMaxDirection ||
        theta < m_plotMinTheta || theta > m_plotMaxTheta ||
        curvature < m_plotMinCurvature || curvature > m_plotMaxCurvature)
    {
      continue;
    }

    if (m_recoColorByTruth)
    {
      const int tid = m_truth.dominant_particle(hit_indices);
      if (tid != 0)
      {
        d.species = m_truth.species_of_track(tid);
        d.color = Tpc_SimTruthDisplayTools::species_color(d.species);
      }
      else
      {
        d.color = m_style.unmatchedRecoColor;
      }
    }
    else
    {
      d.color = track_color(itrk);
    }
    drawn.push_back(std::move(d));
  }

  // ---- one side at a time: histograms, lines, canvases; everything is deleted after writing
  unsigned int ntruth_lines = 0;
  for (unsigned int side = 0; side < 2; ++side)
  {
    // truth lines of this side, shared by the full and single-module canvases
    std::vector<TPolyLine3D*> truth_tpr;
    std::vector<TPolyLine3D*> truth_txy;
    std::set<int> species_present;
    if (m_drawTruth)
    {
      for (const auto& kv : m_truth.particles())
      {
        const size_t before = truth_tpr.size();
        add_truth_lines(kv.second, static_cast<int>(side), false, m_style, truth_tpr);
        add_truth_lines(kv.second, static_cast<int>(side), true, m_style, truth_txy);
        if (truth_tpr.size() > before)
        {
          species_present.insert(kv.second.species);
        }
      }
      ntruth_lines += truth_tpr.size();
    }
    if (m_drawReco)
    {
      for (const auto& d : drawn)
      {
        if (d.side == side && d.species >= 0)
        {
          species_present.insert(d.species);
        }
      }
    }

    // frames: full binning with hits, one bin per axis without (no memory, same axes)
    const int nt = m_drawHits ? 512 : 1;
    const int nphi = m_drawHits ? 720 : 1;
    const int nr = m_drawHits ? 100 : 1;
    const int nxy = m_drawHits ? 160 : 1;
    auto make_frame = [&](const std::string& name, const std::string& title, bool xy)
    {
      TH3F* h = xy ? new TH3F(name.c_str(), title.c_str(), nt, -0.5, 511.5, nxy, -80.0, 80.0, nxy, -80.0, 80.0)
                   : new TH3F(name.c_str(), title.c_str(), nt, -0.5, 511.5, nphi, -TMath::Pi(), TMath::Pi(), nr, 30.0, 80.0);
      h->SetStats(false);
      h->SetDirectory(nullptr);
      return h;
    };
    TH3F* h3 = make_frame(std::format("h3_evt{:06}_tpc_assembledtrack_hits_side{}", m_evt, side),
                          std::format("event {} side {} assembled tracks;timebin;global #phi;radius [cm]", m_evt, side), false);
    TH3F* h3xy = make_frame(std::format("h3_evt{:06}_tpc_assembledtrack_hits_xy_side{}", m_evt, side),
                            std::format("event {} side {} assembled tracks;timebin;x [cm];y [cm]", m_evt, side), true);
    TH3F* h3_single = m_drawSingleModule
                          ? make_frame(std::format("h3_evt{:06}_single_module_tpc_assembledtrack_hits_side{}", m_evt, side),
                                       std::format("event {} side {} single-module assembled tracks;timebin;global #phi;radius [cm]", m_evt, side), false)
                          : nullptr;

    std::vector<TPolyLine3D*> reco_tpr;
    std::vector<TPolyLine3D*> reco_txy;
    std::vector<TPolyLine3D*> reco_tpr_single;
    std::set<unsigned long long> filled;
    std::set<unsigned long long> filled_single;

    for (const auto& d : drawn)
    {
      if (d.side != side)
      {
        continue;
      }
      if (m_drawHits)
      {
        for (const auto& p : d.pts)
        {
          const unsigned long long uid = make_unique_hit_id(p.hitsetkey, p.hitkey);
          const double phi = wrap_phi(p.global_phi);
          const double x = p.radius * std::cos(p.global_phi);
          const double y = p.radius * std::sin(p.global_phi);
          if (filled.insert(uid).second)
          {
            h3->Fill(static_cast<double>(p.tbin), phi, p.radius, static_cast<double>(p.adc));
            h3xy->Fill(static_cast<double>(p.tbin), x, y, static_cast<double>(p.adc));
          }
          if (h3_single && d.single_module && filled_single.insert(uid).second)
          {
            h3_single->Fill(static_cast<double>(p.tbin), phi, p.radius, static_cast<double>(p.adc));
          }
        }
      }
      if (m_drawReco)
      {
        std::vector<TPolyLine3D*> tmp;
        add_fit_lines(tmp, d.fit, d.color, false);
        for (TPolyLine3D* l : tmp)
        {
          Tpc_SimTruthDisplayTools::style_reco_line(l, d.color, m_style);
          reco_tpr.push_back(l);
        }
        tmp.clear();
        add_fit_lines(tmp, d.fit, d.color, true);
        for (TPolyLine3D* l : tmp)
        {
          Tpc_SimTruthDisplayTools::style_reco_line(l, d.color, m_style);
          reco_txy.push_back(l);
        }
        if (h3_single && d.single_module)
        {
          tmp.clear();
          add_fit_lines(tmp, d.fit, d.color, false);
          for (TPolyLine3D* l : tmp)
          {
            Tpc_SimTruthDisplayTools::style_reco_line(l, d.color, m_style);
            reco_tpr_single.push_back(l);
          }
        }
      }
    }

    const char* hist_option = m_drawHits ? "BOX2Z" : "";
    std::vector<TLegend*> legends;
    auto write_canvas = [&](const std::string& name, const std::string& title, TH3F* frame,
                            const std::vector<TPolyLine3D*>& truth, const std::vector<TPolyLine3D*>& reco)
    {
      auto* c = new TCanvas(name.c_str(), title.c_str(), 1200, 900);
      frame->Draw(hist_option);
      draw_lines(truth);  // truth below, reco on top
      draw_lines(reco);
      TLegend* leg = nullptr;
      if (m_drawLegend && (m_drawTruth || m_recoColorByTruth))
      {
        leg = Tpc_SimTruthDisplayTools::make_legend(0.01, 0.70, 0.24, 0.99, m_style,
                                                   m_drawReco && m_recoColorByTruth, species_present);
        leg->Draw();
        legends.push_back(leg);
      }
      c->Modified();
      c->Update();
      c->Write();
      // the truth lines are shared with the single-module canvas: the canvas must not delete them
      std::vector<TObject*> canvas_objects = {frame, leg};
      canvas_objects.insert(canvas_objects.end(), truth.begin(), truth.end());
      canvas_objects.insert(canvas_objects.end(), reco.begin(), reco.end());
      Tpc_SimTruthDisplayTools::close_canvas(c, canvas_objects);
    };

    write_canvas(std::format("c3_evt{:06}_timebin_phi_radius_fits_side{}", m_evt, side),
                 std::format("event {} side {} assembled tracks and truth", m_evt, side), h3, truth_tpr, reco_tpr);
    write_canvas(std::format("c3_evt{:06}_timebin_x_y_fits_side{}", m_evt, side),
                 std::format("event {} side {} assembled tracks and truth", m_evt, side), h3xy, truth_txy, reco_txy);
    if (h3_single)
    {
      write_canvas(std::format("c3_evt{:06}_timebin_phi_radius_fits_single_module_side{}", m_evt, side),
                   std::format("event {} side {} single-module assembled tracks and truth", m_evt, side),
                   h3_single, truth_tpr, reco_tpr_single);
    }

    for (TLegend* leg : legends)
    {
      Tpc_SimTruthDisplayTools::delete_legend(leg);
    }
    delete_lines(truth_tpr);
    delete_lines(truth_txy);
    delete_lines(reco_tpr);
    delete_lines(reco_txy);
    delete_lines(reco_tpr_single);
    delete h3;
    delete h3xy;
    delete h3_single;
  }

  std::cout << Name() << " - saved event " << m_evt << " with " << ntracks << " assembled tracks, "
            << drawn.size() << " drawn, " << m_truth.particles().size() << " truth particles, "
            << ntruth_lines << " truth line segments" << std::endl;

  ++m_eventsSaved;
  return Fun4AllReturnCodes::EVENT_OK;
}

int Tpc_AssembledTrackDisplay_Sim::End(PHCompositeNode* /*unused*/)
{
  if (m_outfile)
  {
    m_outfile->Close();
    delete m_outfile;
    m_outfile = nullptr;
  }

  std::cout << Name() << "::End - events seen: " << m_evt << ", events written: " << m_eventsSaved
            << ", output file: " << m_outfilename << std::endl;

  return Fun4AllReturnCodes::EVENT_OK;
}

bool Tpc_AssembledTrackDisplay_Sim::get_nodes(PHCompositeNode* topNode)
{
  m_hits = findNode::getClass<TrkrHitSetContainer>(topNode, "TRKR_HITSET");
  m_tracks = findNode::getClass<Tpc_AssembledTrackContainer>(topNode, m_trackNodeName);

  if (!m_tracks)
  {
    const char* candidate_names[] = {
        "TPC_ASSEMBLEDTRACKS",
        "Tpc_AssembledTracks",
        "Tpc_AssembledTrackContainer",
        "TPC_ASSEMBLEDTRACKCONTAINER",
        "TPC_ASSEMBLEDTRACKS_CONTAINER"};

    for (unsigned int i = 0; i < sizeof(candidate_names) / sizeof(candidate_names[0]) && !m_tracks; ++i)
    {
      m_tracks = findNode::getClass<Tpc_AssembledTrackContainer>(topNode, candidate_names[i]);
      if (m_tracks)
      {
        m_trackNodeName = candidate_names[i];
      }
    }
  }

  if (!m_idealPadMap)
  {
    m_idealPadMap = new IdealPadMap();
  }

  if (!m_tracks)
  {
    std::cerr << Name() << " - could not find Tpc_AssembledTrackContainer node" << std::endl;
    return false;
  }
  if (!m_hits)
  {
    std::cerr << Name() << " - missing TRKR_HITSET" << std::endl;
    return false;
  }
  if (!m_idealPadMap || !m_idealPadMap->is_loaded())
  {
    std::cerr << Name() << " - IdealPadMap is not loaded" << std::endl;
    return false;
  }
  return true;
}

Tpc_AssembledTrackDisplay_Sim::HitPoint
Tpc_AssembledTrackDisplay_Sim::make_hit_point(const TrkrDefs::hitsetkey hsk, const TrkrDefs::hitkey hk) const
{
  HitPoint p;

  TrkrHitSet* hitset = m_hits ? m_hits->findHitSet(hsk) : nullptr;
  if (!hitset)
  {
    return p;
  }
  TrkrHit* hit = hitset->getHit(hk);
  if (!hit)
  {
    return p;
  }

  p.hitsetkey = hsk;
  p.hitkey = hk;
  p.layer = TrkrDefs::getLayer(hsk);
  p.side = static_cast<int>(TpcDefs::getSide(hsk));
  p.pad = TpcDefs::getPad(hk);
  p.tbin = TpcDefs::getTBin(hk);
  p.adc = hit->getAdc();

  if (p.layer < 7 || p.layer > 54)
  {
    return p;
  }
  p.region = static_cast<unsigned int>((p.layer - 7) / 16);

  if (!m_idealPadMap)
  {
    return p;
  }
  const unsigned int pads_per_sector = m_idealPadMap->get_pads_per_sector_for_layer(p.layer);
  if (pads_per_sector == 0U)
  {
    return p;
  }

  p.sector = (p.pad / pads_per_sector) % 12U;
  p.radius = m_idealPadMap->get_radius(p.layer);
  p.global_phi = wrap_phi(m_idealPadMap->get_phi(static_cast<unsigned int>(p.side), p.layer, p.pad));

  if (!is_good_number(p.radius) || !is_good_number(p.global_phi))
  {
    return p;
  }

  p.ok = true;
  return p;
}
