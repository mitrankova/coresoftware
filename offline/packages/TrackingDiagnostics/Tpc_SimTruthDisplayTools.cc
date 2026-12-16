#include "Tpc_SimTruthDisplayTools.h"

#include <g4main/PHG4Hit.h>
#include <g4main/PHG4HitContainer.h>
#include <g4main/PHG4HitDefs.h>
#include <g4main/PHG4Particle.h>
#include <g4main/PHG4TruthInfoContainer.h>
#include <g4main/PHG4VtxPoint.h>

#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>

#include <trackbase/TpcDefs.h>
#include <trackbase/TrkrHit.h>
#include <trackbase/TrkrHitSet.h>
#include <trackbase/TrkrHitSetContainer.h>
#include <trackbase/TrkrHitTruthAssoc.h>

#include <TCanvas.h>
#include <TLegend.h>
#include <TList.h>
#include <TLine.h>
#include <TMath.h>
#include <TPolyLine3D.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <tuple>

namespace Tpc_SimTruthDisplayTools
{
  namespace
  {
    double unwrap_near(double phi, const double reference)
    {
      while (phi - reference > TMath::Pi())
      {
        phi -= 2.0 * TMath::Pi();
      }
      while (phi - reference < -TMath::Pi())
      {
        phi += 2.0 * TMath::Pi();
      }
      return phi;
    }

    double wrap(double phi)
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

    // ADC-weighted accumulation of the hits of one G4 step in one side/sector/module
    struct Accumulator
    {
      double w = 0;
      double layer = 0;
      double pad = 0;
      double tbin = 0;
      double phi = 0;
      double radius = 0;
      double phiRef = 0;
      double time = 0;
      bool init = false;
      int side = 0;
      int sector = 0;
      int module = 0;
    };

    std::map<TLegend*, std::vector<TObject*>>& legend_objects()
    {
      static std::map<TLegend*, std::vector<TObject*>> objects;
      return objects;
    }
  }  // namespace

  int species_of_pid(const int pid)
  {
    switch (std::abs(pid))
    {
    case 211:
      return kPion;
    case 321:
      return kKaon;
    case 2212:
      return kProton;
    case 11:
      return kElectron;
    case 13:
      return kMuon;
    default:
      return kOther;
    }
  }

  int species_color(const int species)
  {
    switch (species)
    {
    case kPion:
      return kAzure + 2;
    case kKaon:
      return kGreen + 2;
    case kProton:
      return kRed + 1;
    case kElectron:
      return kMagenta + 1;
    case kMuon:
      return kOrange + 7;
    default:
      return kGray + 2;
    }
  }

  const char* species_name(const int species)
  {
    switch (species)
    {
    case kPion:
      return "#pi^{#pm}";
    case kKaon:
      return "K^{#pm}";
    case kProton:
      return "p, #bar{p}";
    case kElectron:
      return "e^{#pm}";
    case kMuon:
      return "#mu^{#pm}";
    default:
      return "other";
    }
  }

  unsigned long long hit_uid(const TrkrDefs::hitsetkey hsk, const TrkrDefs::hitkey hk)
  {
    return (static_cast<unsigned long long>(hsk) << 32U) | static_cast<unsigned long long>(hk);
  }

  void Collector::clear()
  {
    m_particles.clear();
    m_hitTruth.clear();
    m_speciesAll.clear();
  }

  bool Collector::collect(PHCompositeNode* topNode, const HitMapper& mapper, const bool signal, const bool g4,
                          const Selection& sel, const int verbosity)
  {
    clear();

    auto* truth = findNode::getClass<PHG4TruthInfoContainer>(topNode, "G4TruthInfo");
    if (!truth)
    {
      std::cout << "Tpc_SimTruthDisplayTools - G4TruthInfo not found, no truth drawn" << std::endl;
      return false;
    }

    std::map<int, Particle> candidates;
    auto candidate = [&](const int trackid) -> Particle*
    {
      auto it = candidates.find(trackid);
      if (it != candidates.end())
      {
        return &it->second;
      }
      PHG4Particle* part = truth->GetParticle(trackid);
      if (!part)
      {
        return nullptr;
      }
      Particle p;
      p.trackid = trackid;
      p.pid = part->get_pid();
      p.species = species_of_pid(p.pid);
      p.embed = truth->isEmbeded(trackid);
      p.primary = part->get_parent_id() == 0;
      const double px = part->get_px();
      const double py = part->get_py();
      const double pz = part->get_pz();
      p.pt = std::hypot(px, py);
      const double pmag = std::sqrt(px * px + py * py + pz * pz);
      p.eta = (pmag > std::fabs(pz)) ? 0.5 * std::log((pmag + pz) / (pmag - pz)) : 0.0;
      if (PHG4VtxPoint* vtx = truth->GetVtx(part->get_vtx_id()))
      {
        p.vx = vtx->get_x();
        p.vy = vtx->get_y();
        p.vz = vtx->get_z();
        p.g4.push_back(G4Point{vtx->get_x(), vtx->get_y(), vtx->get_z(), vtx->get_t(), kVertex});
      }
      m_speciesAll[trackid] = p.species;
      return &candidates.emplace(trackid, p).first->second;
    };

    //______________________________________________ readout signal
    if (signal)
    {
      auto* hits = findNode::getClass<TrkrHitSetContainer>(topNode, "TRKR_HITSET");
      auto* assoc = findNode::getClass<TrkrHitTruthAssoc>(topNode, "TRKR_HITTRUTHASSOC");
      auto* g4tpc = findNode::getClass<PHG4HitContainer>(topNode, "G4HIT_TPC");
      if (!hits || !assoc || !g4tpc || !mapper)
      {
        std::cout << "Tpc_SimTruthDisplayTools - missing TRKR_HITSET, TRKR_HITTRUTHASSOC or G4HIT_TPC:"
                  << " no signal truth lines" << std::endl;
      }
      else
      {
        // (track id, G4 hit key, side/sector/module) -> accumulated hits
        std::map<std::tuple<int, PHG4HitDefs::keytype, int>, Accumulator> acc;
        unsigned long long nhits = 0;
        unsigned long long nmatched = 0;
        const auto range = hits->getHitSets(TrkrDefs::tpcId);
        for (auto hsiter = range.first; hsiter != range.second; ++hsiter)
        {
          const TrkrDefs::hitsetkey hsk = hsiter->first;
          TrkrHitSet* hitset = hsiter->second;
          const unsigned int layer = TrkrDefs::getLayer(hsk);
          if (!hitset || layer < 7 || layer > 54)
          {
            continue;
          }
          const int side = static_cast<int>(TpcDefs::getSide(hsk));
          const int sector = static_cast<int>(TpcDefs::getSectorId(hsk));
          const int module = static_cast<int>((layer - 7) / 16);
          const int bundle = side * 100 + sector * 3 + module;

          const auto hrange = hitset->getHits();
          for (auto hiter = hrange.first; hiter != hrange.second; ++hiter)
          {
            const TrkrDefs::hitkey hk = hiter->first;
            const double adc = hiter->second ? static_cast<double>(hiter->second->getAdc()) : 0.0;
            if (adc <= 0)
            {
              continue;
            }
            ++nhits;
            double phi = 0;
            double radius = 0;
            if (!mapper(hsk, hk, phi, radius))
            {
              continue;
            }
            TrkrHitTruthAssoc::MMap g4map;
            assoc->getG4Hits(hsk, hk, g4map);
            // the G4 hits of this TPC hit; the hit's ADC is shared among them by deposited energy
            // (equal shares if no energy is stored)
            std::vector<std::pair<PHG4Hit*, PHG4HitDefs::keytype>> g4hits;
            double esum = 0;
            for (const auto& entry : g4map)
            {
              const PHG4HitDefs::keytype g4key = entry.second.second;
              PHG4Hit* g4hit = g4tpc->findHit(g4key);
              if (!g4hit)
              {
                continue;
              }
              g4hits.emplace_back(g4hit, g4key);
              esum += std::max(0.0, static_cast<double>(g4hit->get_edep()));
            }
            if (g4hits.empty())
            {
              continue;
            }
            ++nmatched;
            std::map<int, double> share;  // track id -> ADC share of this hit
            for (const auto& [g4hit, g4key] : g4hits)
            {
              const double w = esum > 0 ? adc * std::max(0.0, static_cast<double>(g4hit->get_edep())) / esum
                                        : adc / static_cast<double>(g4hits.size());
              const int trackid = g4hit->get_trkid();
              share[trackid] += w;
              if (w <= 0)
              {
                continue;
              }
              Particle* p = candidate(trackid);
              if (!p)
              {
                continue;
              }
              p->signalLayers.insert(layer);
              Accumulator& a = acc[std::make_tuple(trackid, g4key, bundle)];
              if (!a.init)
              {
                a.init = true;
                a.phiRef = phi;
                a.time = g4hit->get_avg_t();
                a.side = side;
                a.sector = sector;
                a.module = module;
              }
              a.w += w;
              a.layer += w * layer;
              a.pad += w * TpcDefs::getPad(hk);
              a.tbin += w * TpcDefs::getTBin(hk);
              a.phi += w * unwrap_near(phi, a.phiRef);
              a.radius += w * radius;
            }
            auto& truthOfHit = m_hitTruth[hit_uid(hsk, hk)];
            for (const auto& kv : share)
            {
              truthOfHit.emplace_back(kv.first, kv.second);
            }
          }
        }
        for (const auto& kv : acc)
        {
          const Accumulator& a = kv.second;
          if (a.w <= 0)
          {
            continue;
          }
          auto it = candidates.find(std::get<0>(kv.first));
          if (it == candidates.end())
          {
            continue;
          }
          SignalPoint s;
          s.side = a.side;
          s.sector = a.sector;
          s.module = a.module;
          s.layer = a.layer / a.w;
          s.pad = a.pad / a.w;
          s.tbin = a.tbin / a.w;
          s.phi = wrap(a.phi / a.w);
          s.radius = a.radius / a.w;
          s.time = a.time;
          s.weight = a.w;
          it->second.signal.push_back(s);
        }
        if (verbosity > 0)
        {
          std::cout << "Tpc_SimTruthDisplayTools - TPC hits " << nhits << ", with truth " << nmatched << std::endl;
        }
      }
    }

    //______________________________________________ G4 trajectory
    if (g4)
    {
      const std::vector<std::pair<const char*, int>> nodes = {
          {"G4HIT_MVTX", kMvtx}, {"G4HIT_INTT", kIntt}, {"G4HIT_TPC", kTpc}, {"G4HIT_MICROMEGAS", kTpot}};
      for (const auto& node : nodes)
      {
        auto* container = findNode::getClass<PHG4HitContainer>(topNode, node.first);
        if (!container)
        {
          continue;
        }
        const bool isTpc = node.second == kTpc;
        const auto range = container->getHits();
        for (auto it = range.first; it != range.second; ++it)
        {
          PHG4Hit* hit = it->second;
          if (!hit)
          {
            continue;
          }
          Particle* p = candidate(hit->get_trkid());
          if (!p)
          {
            continue;
          }
          p->g4.push_back(G4Point{hit->get_avg_x(), hit->get_avg_y(), hit->get_avg_z(), hit->get_avg_t(), node.second});
          if (isTpc)
          {
            p->g4Layers.insert(hit->get_layer());
          }
        }
      }
    }

    //______________________________________________ selection and ordering
    for (auto& kv : candidates)
    {
      Particle& p = kv.second;
      if (sel.embeddedOnly && p.embed <= 0)
      {
        continue;
      }
      if (sel.primaryOnly && !p.primary)
      {
        continue;
      }
      if (p.pt < sel.minPt)
      {
        continue;
      }
      const size_t nlayers = std::max(p.signalLayers.size(), p.g4Layers.size());
      if (nlayers < sel.minLayers)
      {
        continue;
      }
      std::stable_sort(p.signal.begin(), p.signal.end(),
                       [](const SignalPoint& a, const SignalPoint& b) { return a.time < b.time; });
      if (p.g4.size() > 1)
      {
        // keep the vertex first
        std::stable_sort(p.g4.begin() + 1, p.g4.end(),
                         [](const G4Point& a, const G4Point& b) { return a.t < b.t; });
      }
      m_particles.emplace(kv.first, std::move(p));
    }
    if (verbosity > 0)
    {
      std::cout << "Tpc_SimTruthDisplayTools - particles with signal or G4 hits " << candidates.size()
                << ", selected " << m_particles.size() << std::endl;
    }
    return true;
  }

  int Collector::dominant_particle(const std::vector<HitIndex>& hits, double* fraction) const
  {
    // Each hit votes, with its ADC, for the particle that gave most of its charge. Summing the
    // shares instead lets a delta electron, which puts all its energy into a few hits of its
    // parent's track, outweigh the parent on short tracks.
    std::map<int, double> votes;
    double total = 0;
    std::set<unsigned long long> seen;
    for (const auto& h : hits)
    {
      const unsigned long long uid = hit_uid(h.first, h.second);
      if (!seen.insert(uid).second)
      {
        continue;
      }
      auto it = m_hitTruth.find(uid);
      if (it == m_hitTruth.end() || it->second.empty())
      {
        continue;
      }
      int top = 0;
      double topw = -1;
      double adc = 0;
      for (const auto& tw : it->second)
      {
        adc += tw.second;
        if (tw.second > topw)
        {
          topw = tw.second;
          top = tw.first;
        }
      }
      votes[top] += adc;
      total += adc;
    }
    int best = 0;
    double bestw = 0;
    for (const auto& kv : votes)
    {
      if (kv.second > bestw)
      {
        bestw = kv.second;
        best = kv.first;
      }
    }
    if (fraction)
    {
      *fraction = total > 0 ? bestw / total : 0.0;
    }
    return best;
  }

  int Collector::species_of_track(const int trackid) const
  {
    auto it = m_speciesAll.find(trackid);
    return it == m_speciesAll.end() ? static_cast<int>(kOther) : it->second;
  }

  void style_truth_line(TPolyLine3D* line, const int species, const LineStyle& style)
  {
    if (!line)
    {
      return;
    }
    line->SetLineColor(species_color(species));
    line->SetLineStyle(style.truthStyle);
    line->SetLineWidth(style.truthWidth);
  }

  void style_reco_line(TPolyLine3D* line, const int color, const LineStyle& style)
  {
    if (!line)
    {
      return;
    }
    line->SetLineColor(color);
    line->SetLineStyle(style.recoStyle);
    line->SetLineWidth(style.recoWidth);
  }

  std::vector<TPolyLine3D*> make_lines(const std::vector<std::array<double, 3>>& points,
                                       const std::vector<bool>& breakBefore)
  {
    std::vector<TPolyLine3D*> lines;
    std::vector<std::array<double, 3>> segment;
    auto flush = [&]()
    {
      if (segment.size() >= 2)
      {
        auto* line = new TPolyLine3D(static_cast<int>(segment.size()));
        for (size_t i = 0; i < segment.size(); ++i)
        {
          line->SetPoint(static_cast<int>(i), segment[i][0], segment[i][1], segment[i][2]);
        }
        lines.push_back(line);
      }
      segment.clear();
    };
    for (size_t i = 0; i < points.size(); ++i)
    {
      if (i < breakBefore.size() && breakBefore[i])
      {
        flush();
      }
      segment.push_back(points[i]);
    }
    flush();
    return lines;
  }

  TLegend* make_legend(const double x1, const double y1, const double x2, const double y2, const LineStyle& style,
                       const bool withReco, const std::set<int>& speciesPresent)
  {
    // one colored box per species (truth or reco lines of that color), then the two line styles
    std::vector<int> species;
    for (int s = 0; s < kNSpecies; ++s)
    {
      if (speciesPresent.empty() || speciesPresent.contains(s))
      {
        species.push_back(s);
      }
    }
    const int rows = static_cast<int>(species.size()) + 1 + (withReco ? 1 : 0);
    constexpr double kRowHeight = 0.045;
    const double ylow = std::max(y1, y2 - rows * kRowHeight);

    auto* legend = new TLegend(x1, ylow, x2, y2);
    legend->SetBorderSize(1);
    legend->SetFillColor(kWhite);
    legend->SetFillStyle(1001);
    legend->SetTextSize(0.025);
    auto& owned = legend_objects()[legend];
    for (const int s : species)
    {
      auto* box = new TLine();
      box->SetLineColor(species_color(s));
      box->SetLineStyle(1);
      box->SetLineWidth(8);
      owned.push_back(box);
      legend->AddEntry(box, species_name(s), "l");
    }
    auto* truthLine = new TLine();
    truthLine->SetLineColor(kGray + 2);
    truthLine->SetLineStyle(style.truthStyle);
    truthLine->SetLineWidth(style.truthWidth);
    owned.push_back(truthLine);
    legend->AddEntry(truthLine, "truth trajectory", "l");
    if (withReco)
    {
      auto* recoLine = new TLine();
      recoLine->SetLineColor(kGray + 2);
      recoLine->SetLineStyle(style.recoStyle);
      recoLine->SetLineWidth(style.recoWidth);
      owned.push_back(recoLine);
      legend->AddEntry(recoLine, "reco (color of matched particle)", "l");
    }
    return legend;
  }

  void close_canvas(TCanvas* canvas, const std::vector<TObject*>& drawn)
  {
    if (!canvas)
    {
      return;
    }
    if (TList* primitives = canvas->GetListOfPrimitives())
    {
      for (TObject* obj : drawn)
      {
        if (!obj)
        {
          continue;
        }
        // an object drawn more than once in this pad appears more than once
        while (primitives->Remove(obj))
        {
        }
      }
    }
    delete canvas;
  }

  void delete_legend(TLegend* legend)
  {
    if (!legend)
    {
      return;
    }
    auto& objects = legend_objects();
    auto it = objects.find(legend);
    if (it != objects.end())
    {
      for (TObject* o : it->second)
      {
        delete o;
      }
      objects.erase(it);
    }
    delete legend;
  }
}  // namespace Tpc_SimTruthDisplayTools
