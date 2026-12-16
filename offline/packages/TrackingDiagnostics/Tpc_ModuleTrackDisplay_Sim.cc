#include "Tpc_ModuleTrackDisplay_Sim.h"

#include "tpctrackreco/IdealPadMap.h"
#include "tpctrackreco/Tpc_FittingTools.h"
#include "tpctrackreco/Tpc_ModuleTrack.h"
#include "tpctrackreco/Tpc_ModuleTrackContainer.h"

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
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace
{
  int track_color(const unsigned int itrk)
  {
    static const int colors[] = {
        kRed + 1, kBlue + 1, kGreen + 2, kMagenta + 1, kCyan + 2,
        kOrange + 7, kViolet + 1, kAzure + 1, kPink + 7, kTeal + 3};
    return colors[itrk % (sizeof(colors) / sizeof(colors[0]))];
  }

  int layer_to_module(const unsigned int layer)
  {
    if (layer < 7 || layer > 54)
    {
      return -1;
    }
    const int module = static_cast<int>((layer - 7) / 16);
    return (module >= 0 && module < 3) ? module : -1;
  }

  unsigned long long make_unique_hit_id(const TrkrDefs::hitsetkey hsk,
                                        const TrkrDefs::hitkey hk)
  {
    return (static_cast<unsigned long long>(hsk) << 32U) |
           static_cast<unsigned long long>(hk);
  }

  bool is_good_number(const double x)
  {
    return std::isfinite(x) && std::fabs(x) < 1.0e30;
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

  bool sagitta_y_at_x(const double x,
                      const double mean_y,
                      const Tpc_FittingTools::SagittaFit& fit,
                      double& y_out)
  {
    if (!fit.ok || !is_good_number(x) || !is_good_number(mean_y))
    {
      return false;
    }
    if (!is_good_number(fit.S) || !is_good_number(fit.x0) ||
        !is_good_number(fit.invR) || !is_good_number(fit.theta) ||
        !is_good_number(fit.b))
    {
      return false;
    }

    const double c = std::cos(fit.theta);
    const double st = std::sin(fit.theta);
    const double ymin = mean_y - 0.8;
    const double ymax = mean_y + 0.8;
    const int nscan = 240;

    bool have_best = false;
    double best_y = 0.0;
    double best_dist = 1.0e99;

    double yprev = ymin;
    double xprev_rot = c * x + st * (yprev - fit.b);
    double yprev_rot = -st * x + c * (yprev - fit.b);
    double gprev = yprev_rot - Tpc_FittingTools::sagittaModel(xprev_rot, fit.S, fit.x0, fit.invR);

    double best_abs_g = std::fabs(gprev);
    double best_abs_y = yprev;

    for (int iscan = 1; iscan <= nscan; ++iscan)
    {
      const double ycur = ymin + (ymax - ymin) * static_cast<double>(iscan) / static_cast<double>(nscan);
      const double xcur_rot = c * x + st * (ycur - fit.b);
      const double ycur_rot = -st * x + c * (ycur - fit.b);
      const double gcur = ycur_rot - Tpc_FittingTools::sagittaModel(xcur_rot, fit.S, fit.x0, fit.invR);

      if (std::fabs(gcur) < best_abs_g)
      {
        best_abs_g = std::fabs(gcur);
        best_abs_y = ycur;
      }

      const bool bracket =
          gprev == 0.0 || gcur == 0.0 ||
          (gprev < 0.0 && gcur > 0.0) ||
          (gprev > 0.0 && gcur < 0.0);

      if (bracket)
      {
        double ya = yprev;
        double yb = ycur;
        double ga = gprev;

        for (int ib = 0; ib < 50; ++ib)
        {
          const double ym = 0.5 * (ya + yb);
          const double xm_rot = c * x + st * (ym - fit.b);
          const double ym_rot = -st * x + c * (ym - fit.b);
          const double gm = ym_rot - Tpc_FittingTools::sagittaModel(xm_rot, fit.S, fit.x0, fit.invR);

          if ((ga < 0.0 && gm <= 0.0) || (ga > 0.0 && gm >= 0.0))
          {
            ya = ym;
            ga = gm;
          }
          else
          {
            yb = ym;
          }
        }

        const double y = 0.5 * (ya + yb);
        const double dist = std::fabs(y - mean_y);
        if (!have_best || dist < best_dist)
        {
          have_best = true;
          best_dist = dist;
          best_y = y;
        }
      }

      yprev = ycur;
      gprev = gcur;
    }

    if (have_best)
    {
      y_out = best_y;
      return true;
    }

    if (best_abs_g < 2.0e-2)
    {
      y_out = best_abs_y;
      return true;
    }

    return false;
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


  // NOLINTBEGIN(misc-non-private-member-variables-in-classes)
  struct GroupKey
  {
    GroupKey()
      : side(-1)
      , sector(-1)
      , module(-1)
    {
    }
    GroupKey(const int s, const int sec, const int mod)
      : side(s)
      , sector(sec)
      , module(mod)
    {
    }

    int side;
    int sector;
    int module;

    bool operator<(const GroupKey& rhs) const
    {
      if (side != rhs.side)
      {
        return side < rhs.side;
      }
      if (sector != rhs.sector)
      {
        return sector < rhs.sector;
      }
      return module < rhs.module;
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
      , mean_phi(0.0)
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
    double mean_phi;
    double rmin;
    double rmax;
  };

  struct HardwareFitResult
  {
    HardwareFitResult()
      : ok(false)
      , use_sagitta(false)
      , pad_slope(0.0)
      , pad_intercept(0.0)
      , tbin_slope(0.0)
      , tbin_intercept(0.0)
      , mean_pad(0.0)
      , layer_min(0.0)
      , layer_max(0.0)
    {
    }

    bool ok;
    bool use_sagitta;
    double pad_slope;
    double pad_intercept;
    double tbin_slope;
    double tbin_intercept;
    Tpc_FittingTools::SagittaFit pad_sagitta;
    double mean_pad;
    double layer_min;
    double layer_max;
  };


  HardwareFitResult fit_hardware_track_points(const std::vector<Tpc_ModuleTrackDisplay_Sim::HitPoint>& pts,
                                              const int fit_mode,
                                              const double weight_power,
                                              const double weight_floor_frac)
  {
    HardwareFitResult result;
    if (pts.size() < 2)
    {
      return result;
    }

    double max_adc = 0.0;
    for (const auto& p : pts)
    {
      max_adc = std::max(max_adc, static_cast<double>(p.adc));
    }
    if (max_adc <= 0.0)
    {
      max_adc = 1.0;
    }

    std::vector<Tpc_FittingTools::FitPoint> layer_pad_points;
    std::vector<Tpc_FittingTools::FitPoint> layer_tbin_points;
    layer_pad_points.reserve(pts.size());
    layer_tbin_points.reserve(pts.size());

    result.layer_min = static_cast<double>(pts.front().layer);
    result.layer_max = static_cast<double>(pts.front().layer);
    result.mean_pad = 0.0;

    for (const auto& p : pts)
    {
      const double layer = static_cast<double>(p.layer);
      const double pad = static_cast<double>(p.pad);
      const double tbin = static_cast<double>(p.tbin);
      const double w = Tpc_FittingTools::adcWeight(static_cast<double>(p.adc), max_adc,
                                                   weight_power, weight_floor_frac);

      layer_pad_points.emplace_back(layer, pad, w);
      layer_tbin_points.emplace_back(layer, tbin, w);
      result.mean_pad += pad;
      result.layer_min = std::min(result.layer_min, layer);
      result.layer_max = std::max(result.layer_max, layer);
    }

    result.mean_pad /= static_cast<double>(layer_pad_points.size());

    const Tpc_FittingTools::LineFit pad_fit = Tpc_FittingTools::fitLine(layer_pad_points);
    const Tpc_FittingTools::LineFit tbin_fit = Tpc_FittingTools::fitLine(layer_tbin_points);

    if (!pad_fit.ok || !tbin_fit.ok)
    {
      return result;
    }

    result.ok = true;
    result.pad_slope = pad_fit.slope;
    result.pad_intercept = pad_fit.intercept;
    result.tbin_slope = tbin_fit.slope;
    result.tbin_intercept = tbin_fit.intercept;

    if (fit_mode == Tpc_FittingTools::FIT_SAGITTA)
    {
      result.pad_sagitta = Tpc_FittingTools::fitSagitta(layer_pad_points);
      result.use_sagitta = result.pad_sagitta.ok;
    }

    return result;
  }

  FitResult fit_track_points(const std::vector<Tpc_ModuleTrackDisplay_Sim::HitPoint>& pts,
                             const int fit_mode,
                             const double weight_power,
                             const double weight_floor_frac)
  {
    FitResult result;
    if (pts.size() < 2)
    {
      return result;
    }

    double max_adc = 0.0;
    for (const auto& p : pts)
    {
      max_adc = std::max(max_adc, static_cast<double>(p.adc));
    }
    if (max_adc <= 0.0)
    {
      max_adc = 1.0;
    }

    const double phi_ref = pts.front().phi;
    std::vector<Tpc_FittingTools::FitPoint> radius_phi_points;
    std::vector<Tpc_FittingTools::FitPoint> radius_tbin_points;
    radius_phi_points.reserve(pts.size());
    radius_tbin_points.reserve(pts.size());

    result.rmin = pts.front().radius;
    result.rmax = pts.front().radius;
    result.mean_phi = 0.0;

    for (const auto& p : pts)
    {
      if (!is_good_number(p.radius) || !is_good_number(p.phi))
      {
        continue;
      }
      const double w = Tpc_FittingTools::adcWeight(static_cast<double>(p.adc), max_adc,
                                                   weight_power, weight_floor_frac);
      const double phi_unwrapped = unwrap_phi_near(p.phi, phi_ref);
      radius_phi_points.emplace_back(p.radius, phi_unwrapped, w);
      radius_tbin_points.emplace_back(p.radius, static_cast<double>(p.tbin), w);
      result.mean_phi += phi_unwrapped;
      result.rmin = std::min(result.rmin, p.radius);
      result.rmax = std::max(result.rmax, p.radius);
    }

    if (radius_phi_points.empty())
    {
      return result;
    }
    result.mean_phi /= static_cast<double>(radius_phi_points.size());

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

    if (fit_mode == Tpc_FittingTools::FIT_SAGITTA)
    {
      result.phi_sagitta = Tpc_FittingTools::fitSagitta(radius_phi_points);
      result.use_sagitta = result.phi_sagitta.ok;
    }

    return result;
  }


  // NOLINTEND(misc-non-private-member-variables-in-classes)


  // NOLINTBEGIN(misc-non-private-member-variables-in-classes)
  struct Fill
  {
    double x;
    double y;
    double z;
    double w;
  };

  // Everything of one side/sector/module group. Histograms are made only when the group is
  // written, so that one group's histograms are in memory at a time.
  struct GraphBundle
  {
    bool ok = false;
    double phi_reference = 0.0;
    double phi_min = 0.0;
    double phi_max = 0.0;
    double radius_min = 0.0;
    double radius_max = 0.0;
    int pad_min = 0;
    int pad_max = 0;
    int npads = 0;
    int layer_min = 0;
    int layer_max = 0;

    std::vector<Fill> hardware_fills;      // (timebin, pad, layer, ADC)
    std::vector<Fill> adc_fills;           // (timebin, phi, radius, ADC)
    std::vector<Fill> unassociated_fills;  // (timebin, phi, radius, ADC)
    std::set<unsigned long long> filled_hit_ids;

    std::vector<TPolyLine3D*> hardware_fit_lines_3d;
    std::vector<std::string> hardware_fit_line_names_3d;
    std::vector<TPolyLine3D*> fit_lines_3d;
    std::vector<TPolyLine3D*> truth_lines_hardware;
    std::vector<TPolyLine3D*> truth_lines_adc;
    std::set<int> species_present;
    bool has_reco = false;
  };
  // NOLINTEND(misc-non-private-member-variables-in-classes)

  void add_hardware_fit_objects(GraphBundle& b,
                                const GroupKey& key,
                                const unsigned int tid,
                                const int color,
                                const HardwareFitResult& fit)
  {
    if (!fit.ok || fit.layer_max <= fit.layer_min)
    {
      return;
    }

    const std::string tag = std::format("s{}_sec{:02}_mod{}_trk{}", key.side, key.sector, key.module, tid);

    const int npts = 51;
    TPolyLine3D* line3 = new TPolyLine3D(npts);
    const std::string line_name = std::format("line3_{}_layer_pad_tbin_fit", tag);

    for (int i = 0; i < npts; ++i)
    {
      const double f = static_cast<double>(i) / static_cast<double>(npts - 1);
      const double layer = fit.layer_min + f * (fit.layer_max - fit.layer_min);
      double pad = fit.pad_slope * layer + fit.pad_intercept;
      if (fit.use_sagitta)
      {
        double pad_sagitta = 0.0;
        if (sagitta_y_at_x(layer, fit.mean_pad, fit.pad_sagitta, pad_sagitta))
        {
          pad = pad_sagitta;
        }
      }
      const double tbin = fit.tbin_slope * layer + fit.tbin_intercept;
      line3->SetPoint(i, tbin, pad, layer);
    }

    style_fit_line_3d(line3, color);
    b.hardware_fit_lines_3d.push_back(line3);
    b.hardware_fit_line_names_3d.push_back(line_name);
  }

  constexpr double kTruthTbinGap = 40.0;  // time bins
  constexpr double kTruthLayerGap = 3.0;  // layers

  void make_bundle_ranges(GraphBundle& b, const GroupKey& key, const IdealPadMap* idealPadMap)
  {
    if (!idealPadMap)
    {
      return;
    }
    const int layer_min = 7 + 16 * key.module;
    const int layer_max = layer_min + 15;
    const double radius_min = idealPadMap->get_radius(static_cast<unsigned int>(layer_min));
    const double radius_max = idealPadMap->get_radius(static_cast<unsigned int>(layer_max));

    const unsigned int pads_per_sector = idealPadMap->get_pads_per_sector(static_cast<unsigned int>(key.module));
    if (pads_per_sector < 2U)
    {
      return;
    }
    const unsigned int layer_ref = static_cast<unsigned int>(layer_min);
    const double phi_first = idealPadMap->get_phi(key.side, static_cast<unsigned int>(key.sector), layer_ref, 0);
    const double phi_last_wrapped = idealPadMap->get_phi(key.side, static_cast<unsigned int>(key.sector), layer_ref, pads_per_sector - 1);
    const double phi_last = unwrap_phi_near(phi_last_wrapped, phi_first);  // NOLINT(readability-suspicious-call-argument)
    const double dphi = (phi_last - phi_first) / static_cast<double>(pads_per_sector - 1);

    double phi_min = phi_first - 0.5 * dphi;
    double phi_max = phi_last + 0.5 * dphi;
    if (phi_max < phi_min)
    {
      std::swap(phi_min, phi_max);
    }

    b.ok = true;
    b.phi_reference = 0.5 * (phi_min + phi_max);
    b.phi_min = phi_min;
    b.phi_max = phi_max;
    b.radius_min = std::min(radius_min, radius_max) - 1.0;
    b.radius_max = std::max(radius_min, radius_max) + 1.0;
    b.npads = static_cast<int>(pads_per_sector);
    b.pad_min = b.npads * key.sector;
    b.pad_max = b.pad_min + b.npads - 1;
    b.layer_min = layer_min;
    b.layer_max = layer_max;
  }

  GraphBundle& get_bundle(std::map<GroupKey, GraphBundle>& bundles, const GroupKey& key, const IdealPadMap* idealPadMap)
  {
    auto it = bundles.find(key);
    if (it == bundles.end())
    {
      it = bundles.emplace(key, GraphBundle()).first;
      make_bundle_ranges(it->second, key, idealPadMap);
    }
    return it->second;
  }

  // reco display fit in (timebin, phi, radius), as Tpc_ModuleTrackDisplay
  void add_fit_objects(GraphBundle& b, const FitResult& fit, const int color)
  {
    if (!fit.ok || fit.rmax <= fit.rmin)
    {
      return;
    }
    const int npts = 51;
    auto* line3 = new TPolyLine3D(npts);
    for (int i = 0; i < npts; ++i)
    {
      const double f = static_cast<double>(i) / static_cast<double>(npts - 1);
      const double r = fit.rmin + f * (fit.rmax - fit.rmin);
      double phi = fit.phi_slope * r + fit.phi_intercept;
      if (fit.use_sagitta)
      {
        double phi_sagitta = 0.0;
        if (sagitta_y_at_x(r, fit.mean_phi, fit.phi_sagitta, phi_sagitta))
        {
          phi = phi_sagitta;
        }
      }
      const double tbin = fit.tbin_slope * r + fit.tbin_intercept;
      line3->SetPoint(i, tbin, unwrap_phi_near(phi, b.phi_reference), r);
    }
    style_fit_line_3d(line3, color);
    b.fit_lines_3d.push_back(line3);
  }

  void add_truth_lines(GraphBundle& b, const GroupKey& key, const Tpc_SimTruthDisplayTools::Particle& p,
                       const Tpc_SimTruthDisplayTools::LineStyle& style)
  {
    std::vector<std::array<double, 3>> hw;
    std::vector<std::array<double, 3>> adc;
    std::vector<bool> breaks;
    const Tpc_SimTruthDisplayTools::SignalPoint* prev = nullptr;
    for (const auto& s : p.signal)
    {
      if (s.side != key.side || s.sector != key.sector || s.module != key.module)
      {
        continue;
      }
      breaks.push_back(prev && (std::fabs(s.tbin - prev->tbin) > kTruthTbinGap || std::fabs(s.layer - prev->layer) > kTruthLayerGap));
      hw.push_back({s.tbin, s.pad, s.layer});
      adc.push_back({s.tbin, unwrap_phi_near(s.phi, b.phi_reference), s.radius});
      prev = &s;
    }
    const size_t before = b.truth_lines_adc.size();
    for (TPolyLine3D* line : Tpc_SimTruthDisplayTools::make_lines(hw, breaks))
    {
      Tpc_SimTruthDisplayTools::style_truth_line(line, p.species, style);
      b.truth_lines_hardware.push_back(line);
    }
    for (TPolyLine3D* line : Tpc_SimTruthDisplayTools::make_lines(adc, breaks))
    {
      Tpc_SimTruthDisplayTools::style_truth_line(line, p.species, style);
      b.truth_lines_adc.push_back(line);
    }
    if (b.truth_lines_adc.size() > before)
    {
      b.species_present.insert(p.species);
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

  // NOLINTBEGIN(misc-non-private-member-variables-in-classes)
  struct WriteOptions
  {
    bool drawHits = true;
    bool drawHardware = true;
    bool drawUnassociated = true;
    bool legend = true;
    bool legendReco = true;
  };
  // NOLINTEND(misc-non-private-member-variables-in-classes)

  void write_bundle(GraphBundle& b, const GroupKey& key, const unsigned int evt, const WriteOptions& opt,
                    const Tpc_SimTruthDisplayTools::LineStyle& style)
  {
    if (!b.ok)
    {
      return;
    }
    const std::string tag = std::format("s{}_sec{:02}_mod{}", key.side, key.sector, key.module);
    const int nt = opt.drawHits ? 512 : 1;
    const int nphi = opt.drawHits ? b.npads : 1;
    const char* hist_option = opt.drawHits ? "BOX2Z" : "";

    auto write_canvas = [&](const std::string& cname, const std::string& ctitle, TH3F* frame,
                            const std::vector<TPolyLine3D*>& truth, const std::vector<TPolyLine3D*>& reco, bool reco_legend)
    {
      auto* c = new TCanvas(cname.c_str(), ctitle.c_str(), 1200, 900);
      frame->Draw(hist_option);
      for (TPolyLine3D* l : truth)
      {
        l->Draw("same");
      }
      for (TPolyLine3D* l : reco)
      {
        l->Draw("same");
      }
      TLegend* leg = nullptr;
      if (opt.legend && (!truth.empty() || reco_legend))
      {
        leg = Tpc_SimTruthDisplayTools::make_legend(0.01, 0.70, 0.24, 0.99, style, reco_legend, b.species_present);
        leg->Draw();
      }
      c->Modified();
      c->Update();
      c->Write();
      // the same truth lines are drawn again in the next canvas: the canvas must not delete them
      std::vector<TObject*> drawn = {frame, leg};
      drawn.insert(drawn.end(), truth.begin(), truth.end());
      drawn.insert(drawn.end(), reco.begin(), reco.end());
      Tpc_SimTruthDisplayTools::close_canvas(c, drawn);
      Tpc_SimTruthDisplayTools::delete_legend(leg);
    };

    if (opt.drawHardware)
    {
      auto* h = new TH3F(std::format("h3_{}_hardware_hits", tag).c_str(),
                         std::format("event {} side {} sector {} module {} associated hits;timebin;pad;layer", evt, key.side, key.sector, key.module).c_str(),
                         nt, -0.5, 511.5,
                         opt.drawHits ? b.npads : 1, static_cast<double>(b.pad_min) - 0.5, static_cast<double>(b.pad_max) + 0.5,
                         opt.drawHits ? 16 : 1, static_cast<double>(b.layer_min) - 0.5, static_cast<double>(b.layer_max) + 0.5);
      h->SetStats(false);
      h->SetDirectory(nullptr);
      for (const auto& f : b.hardware_fills)
      {
        h->Fill(f.x, f.y, f.z, f.w);
      }
      write_canvas(std::format("c3_{}_hardware_hits_fits", tag),
                   std::format("side {} sector {} module {} hardware hits, display fits and truth", key.side, key.sector, key.module),
                   h, b.truth_lines_hardware, b.hardware_fit_lines_3d, opt.legendReco && b.has_reco);
      delete h;
    }

    {
      auto* h = new TH3F(std::format("h3_{}_adc_hits", tag).c_str(),
                         std::format("event {} side {} sector {} module {} associated hits;timebin;#phi;radius [cm]", evt, key.side, key.sector, key.module).c_str(),
                         nt, -0.5, 511.5, nphi, b.phi_min, b.phi_max, opt.drawHits ? 20 : 1, b.radius_min, b.radius_max);
      h->SetStats(false);
      h->SetDirectory(nullptr);
      for (const auto& f : b.adc_fills)
      {
        h->Fill(f.x, f.y, f.z, f.w);
      }
      write_canvas(std::format("c3_{}_adc_hits_fits", tag),
                   std::format("side {} sector {} module {} ADC hits, display fits and truth", key.side, key.sector, key.module),
                   h, b.truth_lines_adc, b.fit_lines_3d, opt.legendReco && b.has_reco);
      delete h;
    }

    if (opt.drawUnassociated)
    {
      auto* h = new TH3F(std::format("h3_{}_adc_unassociated_hits", tag).c_str(),
                         std::format("event {} side {} sector {} module {} unassociated hits;timebin;#phi;radius [cm]", evt, key.side, key.sector, key.module).c_str(),
                         nt, -0.5, 511.5, nphi, b.phi_min, b.phi_max, opt.drawHits ? 16 : 1, b.radius_min, b.radius_max);
      h->SetStats(false);
      h->SetDirectory(nullptr);
      for (const auto& f : b.unassociated_fills)
      {
        h->Fill(f.x, f.y, f.z, f.w);
      }
      const std::vector<TPolyLine3D*> no_reco;
      write_canvas(std::format("c3_{}_adc_unassociated_hits", tag),
                   std::format("side {} sector {} module {} unassociated ADC hits and truth", key.side, key.sector, key.module),
                   h, b.truth_lines_adc, no_reco, false);
      delete h;
    }
  }

  void delete_bundle(GraphBundle& b)
  {
    delete_lines(b.hardware_fit_lines_3d);
    delete_lines(b.fit_lines_3d);
    delete_lines(b.truth_lines_hardware);
    delete_lines(b.truth_lines_adc);
    b.hardware_fills.clear();
    b.adc_fills.clear();
    b.unassociated_fills.clear();
  }
}  // namespace

Tpc_ModuleTrackDisplay_Sim::HitPoint::HitPoint()
  : ok(false)
  , hitsetkey(0)
  , hitkey(0)
  , side(-1)
  , sector(0)
  , layer(0)
  , pad(0)
  , tbin(0)
  , adc(0)
  , radius(0.0)
  , phi(0.0)
{
}

Tpc_ModuleTrackDisplay_Sim::Tpc_ModuleTrackDisplay_Sim(const std::string& name,
                                                       const std::string& outfilename,
                                                       const std::string& trackNodeName,
                                                       unsigned int maxEventDisplays)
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
  , m_drawHits(true)
  , m_drawReco(true)
  , m_drawTruth(true)
  , m_drawLegend(true)
  , m_drawUnassociated(true)
  , m_drawHardware(true)
  , m_recoColorByTruth(true)
  , m_skipEmptyGroups(false)
{
}

Tpc_ModuleTrackDisplay_Sim::~Tpc_ModuleTrackDisplay_Sim()
{
  delete m_idealPadMap;
  m_idealPadMap = nullptr;
}

int Tpc_ModuleTrackDisplay_Sim::Init(PHCompositeNode* /*unused*/)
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

int Tpc_ModuleTrackDisplay_Sim::process_event(PHCompositeNode* topNode)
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
  const unsigned int ntracks = m_tracks ? m_tracks->size() : 0;

  // ---- truth of this event, in the same coordinates as the hits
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
      phi = p.phi;
      radius = p.radius;
      return true;
    };
    m_truth.collect(topNode, mapper, true, false, m_truthSel, Verbosity());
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
    std::cerr << Name() << "::process_event - failed to create event directory" << std::endl;
    return Fun4AllReturnCodes::EVENT_OK;
  }
  eventDir->cd();

  std::map<GroupKey, GraphBundle> bundles;
  std::set<unsigned long long> associated_hit_ids;

  // ---- reconstructed module tracks
  for (unsigned int itrk = 0; itrk < ntracks; ++itrk)
  {
    const Tpc_ModuleTrack* trk = m_tracks->get_track(itrk);
    if (!trk)
    {
      continue;
    }
    const unsigned int tid = trk->get_track_id();

    std::map<GroupKey, std::vector<HitPoint>> points_by_group;
    std::vector<Tpc_SimTruthDisplayTools::HitIndex> hit_indices;
    for (unsigned int ih = 0; ih < trk->size_hit_indices(); ++ih)
    {
      const Tpc_ModuleTrack::HitIndex idx = trk->get_hit_index(ih);
      const HitPoint p = make_hit_point(idx.first, idx.second);
      if (!p.ok)
      {
        continue;
      }
      associated_hit_ids.insert(make_unique_hit_id(p.hitsetkey, p.hitkey));
      hit_indices.emplace_back(idx.first, idx.second);
      const int module = layer_to_module(p.layer);
      if (module < 0)
      {
        continue;
      }
      points_by_group[GroupKey(p.side, static_cast<int>(p.sector), module)].push_back(p);
    }

    int color = track_color(itrk);
    int reco_species = -1;  // species of the matched particle, for the legend
    if (m_recoColorByTruth)
    {
      const int truth_id = m_truth.dominant_particle(hit_indices);
      if (truth_id != 0)
      {
        reco_species = m_truth.species_of_track(truth_id);
        color = Tpc_SimTruthDisplayTools::species_color(reco_species);
      }
      else
      {
        color = m_style.unmatchedRecoColor;
      }
    }

    for (auto& pg : points_by_group)
    {
      const GroupKey& key = pg.first;
      const std::vector<HitPoint>& pts = pg.second;
      if (pts.empty())
      {
        continue;
      }
      GraphBundle& b = get_bundle(bundles, key, m_idealPadMap);
      b.has_reco = true;
      if (reco_species >= 0)
      {
        b.species_present.insert(reco_species);
      }

      if (m_drawHits)
      {
        for (const auto& p : pts)
        {
          if (b.filled_hit_ids.insert(make_unique_hit_id(p.hitsetkey, p.hitkey)).second)
          {
            b.hardware_fills.push_back({static_cast<double>(p.tbin), static_cast<double>(p.pad), static_cast<double>(p.layer), static_cast<double>(p.adc)});
            b.adc_fills.push_back({static_cast<double>(p.tbin), unwrap_phi_near(p.phi, b.phi_reference), p.radius, static_cast<double>(p.adc)});
          }
        }
      }

      if (m_drawReco)
      {
        const FitResult fit = fit_track_points(pts, m_fitMode, m_fitWeightPower, m_fitWeightFloorFrac);
        const size_t n_before = b.fit_lines_3d.size();
        add_fit_objects(b, fit, color);
        for (size_t i = n_before; i < b.fit_lines_3d.size(); ++i)
        {
          Tpc_SimTruthDisplayTools::style_reco_line(b.fit_lines_3d[i], color, m_style);
        }

        const HardwareFitResult hardwareFit = fit_hardware_track_points(pts, m_fitMode, m_fitWeightPower, m_fitWeightFloorFrac);
        const size_t nh_before = b.hardware_fit_lines_3d.size();
        add_hardware_fit_objects(b, key, tid, color, hardwareFit);
        for (size_t i = nh_before; i < b.hardware_fit_lines_3d.size(); ++i)
        {
          Tpc_SimTruthDisplayTools::style_reco_line(b.hardware_fit_lines_3d[i], color, m_style);
        }
      }
    }
  }

  // ---- TRKR_HITSET hits not associated with any module track (only when hits are drawn)
  if (m_drawHits)
  {
    const auto hitset_range = m_hits->getHitSets(TrkrDefs::tpcId);
    for (auto hsiter = hitset_range.first; hsiter != hitset_range.second; ++hsiter)
    {
      TrkrHitSet* hitset = hsiter->second;
      if (!hitset)
      {
        continue;
      }
      const TrkrDefs::hitsetkey hsk = hsiter->first;
      const int module = layer_to_module(TrkrDefs::getLayer(hsk));
      if (module < 0)
      {
        continue;
      }
      const GroupKey key(static_cast<int>(TpcDefs::getSide(hsk)), static_cast<int>(TpcDefs::getSectorId(hsk)), module);
      GraphBundle& b = get_bundle(bundles, key, m_idealPadMap);

      const auto hit_range = hitset->getHits();
      for (auto hiter = hit_range.first; hiter != hit_range.second; ++hiter)
      {
        const TrkrDefs::hitkey hk = hiter->first;
        if (associated_hit_ids.contains(make_unique_hit_id(hsk, hk)))
        {
          continue;
        }
        const HitPoint p = make_hit_point(hsk, hk);
        if (!p.ok)
        {
          continue;
        }
        b.unassociated_fills.push_back({static_cast<double>(p.tbin), unwrap_phi_near(p.phi, b.phi_reference), p.radius, static_cast<double>(p.adc)});
      }
    }
  }

  // ---- truth lines, per side/sector/module
  if (m_drawTruth)
  {
    for (const auto& kv : m_truth.particles())
    {
      std::set<GroupKey> keys;
      for (const auto& s : kv.second.signal)
      {
        keys.insert(GroupKey(s.side, s.sector, s.module));
      }
      for (const auto& key : keys)
      {
        GraphBundle& b = get_bundle(bundles, key, m_idealPadMap);
        add_truth_lines(b, key, kv.second, m_style);
      }
    }
  }

  // ---- write, one group at a time
  WriteOptions opt;
  opt.drawHits = m_drawHits;
  opt.drawHardware = m_drawHardware;
  opt.drawUnassociated = m_drawUnassociated;
  opt.legend = m_drawLegend;
  opt.legendReco = m_drawReco && m_recoColorByTruth;
  unsigned int nwritten = 0;
  for (auto& bundle : bundles)
  {
    GraphBundle& b = bundle.second;
    const bool empty = !b.has_reco && b.truth_lines_adc.empty();
    if (!(empty && (m_skipEmptyGroups || !m_drawHits)))
    {
      eventDir->cd();
      write_bundle(b, bundle.first, m_evt, opt, m_style);
      ++nwritten;
    }
    delete_bundle(b);
  }

  std::cout << Name() << " - saved event " << m_evt << " with " << ntracks << " tracks, "
            << m_truth.particles().size() << " truth particles and " << nwritten
            << " side/sector/module groups" << std::endl;

  ++m_eventsSaved;
  return Fun4AllReturnCodes::EVENT_OK;
}

int Tpc_ModuleTrackDisplay_Sim::End(PHCompositeNode* /*unused*/)
{
  if (m_outfile)
  {
    std::cout << Name() << "::End - events seen: " << m_evt << std::endl;
    m_outfile->Close();
    delete m_outfile;
    m_outfile = nullptr;
  }
  std::cout << Name() << "::End - wrote " << m_outfilename << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}

bool Tpc_ModuleTrackDisplay_Sim::get_nodes(PHCompositeNode* topNode)
{
  m_hits = findNode::getClass<TrkrHitSetContainer>(topNode, "TRKR_HITSET");
  m_tracks = findNode::getClass<Tpc_ModuleTrackContainer>(topNode, m_trackNodeName);

  if (!m_tracks)
  {
    const char* candidate_names[] = {
        "TPC_MODULETRACKS",
        "Tpc_ModuleTrackReco",
        "Tpc_ModuleTrackContainer",
        "TPC_MODULETRACKCONTAINER",
        "TPC_MODULETRACKS_CONTAINER"};
    for (unsigned int i = 0; i < sizeof(candidate_names) / sizeof(candidate_names[0]) && !m_tracks; ++i)
    {
      m_tracks = findNode::getClass<Tpc_ModuleTrackContainer>(topNode, candidate_names[i]);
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
    std::cerr << Name() << " - could not find Tpc_ModuleTrackContainer node" << std::endl;
    return false;
  }
  if (!m_hits)
  {
    std::cerr << Name() << " - missing TRKR_HITSET" << std::endl;
    return false;
  }
  return true;
}

Tpc_ModuleTrackDisplay_Sim::HitPoint
Tpc_ModuleTrackDisplay_Sim::make_hit_point(const TrkrDefs::hitsetkey hsk, const TrkrDefs::hitkey hk) const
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
  p.side = static_cast<int>(TpcDefs::getSide(hsk));
  p.sector = static_cast<unsigned int>(TpcDefs::getSectorId(hsk));
  p.layer = TrkrDefs::getLayer(hsk);
  p.pad = TpcDefs::getPad(hk);
  p.tbin = TpcDefs::getTBin(hk);
  p.adc = hit->getAdc();

  if (layer_to_module(p.layer) < 0)
  {
    return p;
  }
  p.radius = ideal_radius(p.layer);
  p.phi = ideal_phi(p.side, p.sector, p.layer, p.pad);
  if (!is_good_number(p.radius) || !is_good_number(p.phi))
  {
    return p;
  }
  p.ok = true;
  return p;
}

double Tpc_ModuleTrackDisplay_Sim::ideal_radius(const unsigned int layer) const
{
  return m_idealPadMap ? m_idealPadMap->get_radius(layer) : 0.0;
}

double Tpc_ModuleTrackDisplay_Sim::ideal_phi(const int side, const unsigned int sector, const unsigned int layer,
                                             const unsigned int pad) const
{
  if (!m_idealPadMap)
  {
    return 0.0;
  }
  const unsigned int pads_per_sector = m_idealPadMap->get_pads_per_sector_for_layer(layer);
  if (pads_per_sector == 0U)
  {
    return 0.0;
  }
  return m_idealPadMap->get_phi(side, sector, layer, pad % pads_per_sector);
}
