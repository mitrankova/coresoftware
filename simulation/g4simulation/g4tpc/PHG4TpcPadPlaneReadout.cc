#include "PHG4TpcPadPlaneReadout.h"

#include <fun4all/Fun4AllReturnCodes.h>
#include <g4detectors/PHG4CellDefs.h>  // for genkey, keytype
#include <g4detectors/PHG4TpcGeom.h>
#include <g4detectors/PHG4TpcGeomContainer.h>

#include <g4main/PHG4Hit.h>  // for PHG4Hit
#include <g4main/PHG4HitContainer.h>

#include <phool/PHRandomSeed.h>
#include <phool/getClass.h>

#include <cdbobjects/CDBTTree.h>
#include <ffamodules/CDBInterface.h>

// Move to new storage containers
#include <trackbase/TpcDefs.h>
#include <trackbase/TrkrDefs.h>  // for hitkey, hitse...
#include <trackbase/TrkrHit.h>   // for TrkrHit
#include <trackbase/TrkrHitSet.h>
#include <trackbase/TrkrHitSetContainer.h>
#include <trackbase/TrkrHitv2.h>  // for TrkrHit

#include <g4tracking/TrkrTruthTrack.h>
#include <g4tracking/TrkrTruthTrackContainer.h>
#include <g4tracking/TrkrTruthTrackContainerv1.h>
#include <g4tracking/TrkrTruthTrackv1.h>

#include <phool/phool.h>  // for PHWHERE

#include <TF1.h>
#include <TFile.h>
#include <TH2.h>
#include <TSystem.h>

#include <gsl/gsl_randist.h>
#include <gsl/gsl_rng.h>  // for gsl_rng_alloc

#include <algorithm>
#include <cmath>
#include <cstdlib>  // for getenv
#include <format>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>      // for _Rb_tree_cons...
#include <utility>  // for pair

class PHCompositeNode;
class TrkrHitTruthAssoc;

namespace
{
  //! convenient square function
  template <class T>
  constexpr T square(const T &x)
  {
    return x * x;
  }

  template <class T>
  inline T get_r(const T &x, const T &y)
  {
    return std::sqrt(square(x) + square(y));
  }

  //! return normalized gaussian centered on zero and of width sigma
  template <class T>
  inline T gaus(const T &x, const T &sigma)
  {
    return std::exp(-square(x / sigma) / 2) / (sigma * std::sqrt(2 * M_PI));
  }

  constexpr unsigned int print_layer = 18;

}  // namespace

PHG4TpcPadPlaneReadout::PHG4TpcPadPlaneReadout(const std::string &name)
  : PHG4TpcPadPlane(name)
  , RandomGenerator(gsl_rng_alloc(gsl_rng_mt19937))
{
  InitializeParameters();
  // if(m_flagToUseGain==1)
  ReadGain();

  gsl_rng_set(RandomGenerator, PHRandomSeed());  // fixed seed is handled in this funtcion

  return;
}

PHG4TpcPadPlaneReadout::~PHG4TpcPadPlaneReadout()
{
  gsl_rng_free(RandomGenerator);
  for (auto *his : h_gain)
  {
    delete his;
  }
}

//_________________________________________________________
int PHG4TpcPadPlaneReadout::InitRun(PHCompositeNode *topNode)
{
  // base class
  const auto reply = PHG4TpcPadPlane::InitRun(topNode);
  if (reply != Fun4AllReturnCodes::EVENT_OK)
  {
    return reply;
  }
  const std::string seggeonodename = "TPCGEOMCONTAINER";
  GeomContainer = findNode::getClass<PHG4TpcGeomContainer>(topNode, seggeonodename);
  assert(GeomContainer);
  
  PHG4TpcGeom *layergeom =  GeomContainer->GetLayerCellGeom(20);  // z geometry is the same for all layers
  double tpc_adc_clock = layergeom->get_adc_clock();
  double extended_readout_time = layergeom->get_extended_readout_time();
  double maxdriftlength = layergeom->get_max_driftlength();
  double drift_velocity_sim = layergeom->get_drift_velocity_sim();
  const double TBinWidth = tpc_adc_clock;
  const double MaxT = extended_readout_time + 2.0 * maxdriftlength / drift_velocity_sim;  // allows for extended time readout
  const double MinT = 0;
  NTBins = (int) ((MaxT - MinT) / TBinWidth) + 1;

  if (m_use_module_gain_weights)
  {
    int side;
    int region;
    int sector;
    double weight;
    std::ifstream weights_file(m_tpc_module_gain_weights_file);
    if (!weights_file.is_open())
    {
      std::cout << ".In PHG4TpcPadPlaneReadout: Option to use module gain weights enabled, but weights file not found. Aborting." << std::endl;
      return Fun4AllReturnCodes::ABORTEVENT;
    }

    for (int iside = 0; iside < 2; ++iside)
    {
      for (int isec = 0; isec < 12; ++isec)
      {
        for (int ir = 0; ir < 3; ++ir)
        {
          weights_file >> side >> region >> sector >> weight;
          m_module_gain_weight[side][region][sector] = weight;
          std::cout << " iside " << iside << " side " << side << " ir " << ir
                    << " region " << region << " isec " << isec
                    << " sector " << sector << " weight " << weight << std::endl;
        }
      }
    }
  }

  if (m_use_data_gain_map)
  {
    const int ret = LoadDataGainMap();
    if (ret != Fun4AllReturnCodes::EVENT_OK)
    {
      return ret;
    }
  }

  if (m_pad_response_mode == 1 || m_pad_response_mode == 2)
  {
    // PHG4TpcElectronDrift ignores the return code of this InitRun, so a failure stops the job here
    if (LoadZigZagPads() != Fun4AllReturnCodes::EVENT_OK)
    {
      gSystem->Exit(1);
    }
    if (m_pad_response_mode == 1 && BuildPadResponseTables() != Fun4AllReturnCodes::EVENT_OK)
    {
      gSystem->Exit(1);
    }
  }

  if (m_useLangau)
  {
    int side;
    int region;
    int sector;
    double par0;
    double par1;
    double par2;
    double par3;
    std::ifstream pars_file(m_tpc_langau_pars_file);
    if (!pars_file.is_open())
    {
      std::cout << ".In PHG4TpcPadPlaneReadout: Option to use Langau parameters enabled, but parameter file not found. Aborting." << std::endl;
      return Fun4AllReturnCodes::ABORTEVENT;
    }

    for (int iside = 0; iside < 2; ++iside)
    {
      for (int isec = 0; isec < 12; ++isec)
      {
        for (int ir = 0; ir < 3; ++ir)
        {
          pars_file >> side >> region >> sector >> par0 >> par1 >> par2 >> par3;
          flangau[side][region][sector] = new TF1(std::format("flangau_{}_{}_{}", side, region, sector).c_str(), [](double *x, double *par)
                                                  {
		    Double_t invsq2pi = 0.3989422804014;
		    Double_t mpshift  = -0.22278298;
		    Double_t np = 100.0;
		    Double_t sc =   5.0;
		    Double_t xx;
		    Double_t mpc;
		    Double_t fland;
		    Double_t sum = 0.0;
		    Double_t xlow;
		    Double_t xupp;
		    Double_t step;
		    Double_t i;
		    mpc = par[1] - mpshift * par[0]; 
		    xlow = x[0] - sc * par[3];
		    xupp = x[0] + sc * par[3];
		    step = (xupp-xlow) / np;
		    for(i=1.0; i<=np/2; i++) 
		    {
		      xx = xlow + (i-.5) * step;
		      fland = TMath::Landau(xx,mpc,par[0]) / par[0];
		      sum += fland * TMath::Gaus(x[0],xx,par[3]);
		      
		      xx = xupp - (i-.5) * step;
		      fland = TMath::Landau(xx,mpc,par[0]) / par[0];
		      sum += fland * TMath::Gaus(x[0],xx,par[3]);
		    }
      
		    return (par[2] * step * sum * invsq2pi / par[3]); }, 0, 5000, 4);

          flangau[side][region][sector]->SetParameters(par0, par1, par2, par3);
          // std::cout << " iside " << iside << " side " << side << " ir " << ir
          //	    << " region " << region << " isec " << isec
          //	    << " sector " << sector << " weight " << weight << std::endl;
        }
      }
    }
  }
  if (m_maskDeadChannels)
  {
    makeChannelMask(m_deadChannelMap, m_deadChannelMapName, "TotalDeadChannels");
  }
  if (m_maskHotChannels)
  {
    makeChannelMask(m_hotChannelMap, m_hotChannelMapName, "TotalHotChannels");
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

//_________________________________________________________
double PHG4TpcPadPlaneReadout::getSingleEGEMAmplification()
{
  // Jin H.: For the GEM gain in sPHENIX TPC,
  //         Bob pointed out the PHENIX HBD measured it as the Polya function with theta parameter = 0.8.
  //         Just talked with Tom too, he suggest us to start the TPC modeling with simpler exponential function
  //         with lambda parameter of 1/2000, (i.e. Polya function with theta parameter = 0, q_bar = 2000). Please note, this gain variation need to be sampled for each initial electron individually.
  //         Summing over ~30 initial electrons, the distribution is pushed towards more Gauss like.
  // Bob A.: I like Tom's suggestion to use the exponential distribution as a first approximation
  //         for the single electron gain distribution -
  //         and yes, the parameter you're looking for is of course the slope, which is the inverse gain.
  double nelec = gsl_ran_exponential(RandomGenerator, averageGEMGain);
  if (m_usePolya)
  {
    double y;
    double xmax = 5000;
    double ymax = 0.376;
    while (true)
    {
      nelec = gsl_ran_flat(RandomGenerator, 0, xmax);
      y = gsl_rng_uniform(RandomGenerator) * ymax;
      if (y <= pow((1 + polyaTheta) * (nelec / averageGEMGain), polyaTheta) * exp(-(1 + polyaTheta) * (nelec / averageGEMGain)))
      {
        break;
      }
    }
  }
  // Put gain reading here

  return nelec;
}

//_________________________________________________________
double PHG4TpcPadPlaneReadout::getSingleEGEMAmplification(double weight)
{
  // Jin H.: For the GEM gain in sPHENIX TPC,
  //         Bob pointed out the PHENIX HBD measured it as the Polya function with theta parameter = 0.8.
  //         Just talked with Tom too, he suggest us to start the TPC modeling with simpler exponential function
  //         with lambda parameter of 1/2000, (i.e. Polya function with theta parameter = 0, q_bar = 2000). Please note, this gain variation need to be sampled for each initial electron individually.
  //         Summing over ~30 initial electrons, the distribution is pushed towards more Gauss like.
  // Bob A.: I like Tom's suggestion to use the exponential distribution as a first approximation
  //         for the single electron gain distribution -
  //         and yes, the parameter you're looking for is of course the slope, which is the inverse gain.
  double q_bar = averageGEMGain * weight;
  double nelec = gsl_ran_exponential(RandomGenerator, q_bar);
  if (m_usePolya)
  {
    double y;
    double xmax = 5000;
    double ymax = 0.376;
    while (true)
    {
      nelec = gsl_ran_flat(RandomGenerator, 0, xmax);
      y = gsl_rng_uniform(RandomGenerator) * ymax;
      if (y <= pow((1 + polyaTheta) * (nelec / q_bar), polyaTheta) * exp(-(1 + polyaTheta) * (nelec / q_bar)))
      {
        break;
      }
    }
  }
  // Put gain reading here

  return nelec;
}

//_________________________________________________________
double PHG4TpcPadPlaneReadout::getSingleEGEMAmplification(TF1 *f)
{
  double nelec = f->GetRandom(0, 5000);
  // Put gain reading here

  return nelec;
}

void PHG4TpcPadPlaneReadout::MapToPadPlane(
    TpcClusterBuilder &tpc_truth_clusterer,
    TrkrHitSetContainer *single_hitsetcontainer,
    TrkrHitSetContainer *hitsetcontainer,
    TrkrHitTruthAssoc * /*hittruthassoc*/,
    const double x_gem, const double y_gem, const double t_gem, const unsigned int side,
    PHG4HitContainer::ConstIterator hiter, TNtuple * /*ntpad*/, TNtuple * /*nthit*/)
{
  // One electron per call of this method
  // The x_gem and y_gem values have already been randomized within the transverse drift diffusion width
  // The t_gem value already reflects the drift time of the primary electron from the production point, and is randomized within the longitudinal diffusion witdth

  double phi = atan2(y_gem, x_gem);
  if (phi > +M_PI)
  {
    phi -= 2 * M_PI;
  }
  if (phi < -M_PI)
  {
    phi += 2 * M_PI;
  }

  double rad_gem = get_r(x_gem, y_gem);

  // Moving electrons from dead area to a closest pad
  for (int iregion = 0; iregion < 3; ++iregion)
  {
    double daR = 0;
    if (iregion == 0 || iregion == 2)
    {
      daR = 1.0;  // 1.0cm edge to collect electrons from
    }
    else
    {
      daR = MinRadius[iregion] - MaxRadius[iregion - 1];
    }
    if (rad_gem <= MinRadius[iregion] && rad_gem >= MinRadius[iregion] - daR)
    {
      if (rad_gem <= MinRadius[iregion] - daR / 2)
      {
        rad_gem = MinRadius[iregion] - (1.1 * daR);
      }
      else
      {
        rad_gem = MinRadius[iregion] + 0.1 * daR;
      }
    }
  }

  unsigned int layernum = 0;
  /* TpcClusterBuilder pass_data {}; */

  // Find which readout layer this electron ends up in

  PHG4TpcGeomContainer::ConstRange layerrange = GeomContainer->get_begin_end();
  for (PHG4TpcGeomContainer::ConstIterator layeriter = layerrange.first;
       layeriter != layerrange.second;
       ++layeriter)
  {
    double rad_low = layeriter->second->get_radius() - layeriter->second->get_thickness() / 2.0;
    double rad_high = layeriter->second->get_radius() + layeriter->second->get_thickness() / 2.0;

    if (rad_gem > rad_low && rad_gem < rad_high)
    {
      // capture the layer where this electron hits the gem stack
      LayerGeom = layeriter->second;

      layernum = LayerGeom->get_layer();
      /* pass_data.layerGeom = LayerGeom; */
      /* pass_data.layer = layernum; */
      if (Verbosity() > 1000)
      {
        std::cout << " g4hit id " << hiter->first << " rad_gem " << rad_gem << " rad_low " << rad_low << " rad_high " << rad_high
                  << " layer  " << hiter->second->get_layer() << " want to change to " << layernum << std::endl;
      }
      hiter->second->set_layer(layernum);  // have to set here, since the stepping action knows nothing about layers
    }
  }

  if (layernum == 0)
  {
    return;
  }

  sector_min_Phi = LayerGeom->get_sector_min_phi();
  sector_max_Phi = LayerGeom->get_sector_max_phi();
  phi_bin_width = LayerGeom->get_phistep();

  phi = check_phi(side, phi, rad_gem);

  // Create the distribution function of charge on the pad plane around the electron position

  // The resolution due to pad readout includes the charge spread during GEM multiplication.
  // this now defaults to 400 microns during construction from Tom (see 8/11 email).
  // Use the setSigmaT(const double) method to update...
  // We use a double gaussian to represent the smearing due to the SAMPA chip shaping time - default values of fShapingLead and fShapingTail are for 80 ns SAMPA

  // amplify the single electron in the gem stack
  //===============================

  double nelec = getSingleEGEMAmplification();
  // Applying weight with respect to the rad_gem and phi after electrons are redistributed
  double phi_gain = phi;
  if (phi < 0)
  {
    phi_gain += 2 * M_PI;
  }
  double gain_weight = 1.0;
  if (m_flagToUseGain == 1)
  {
    gain_weight = h_gain[side]->GetBinContent(h_gain[side]->FindBin(rad_gem * 10, phi_gain));  // rad_gem in cm -> *10 to get mm
    nelec = nelec * gain_weight;
  }

  if (m_use_module_gain_weights)
  {
    double phistep = 30.0;
    int sector = 0;

    if ((phi_gain * 180.0 / M_PI) >= 15 && (phi_gain * 180.0 / M_PI) < 345)
    {
      sector = 1 + (int) ((phi_gain * 180.0 / M_PI - 15) / phistep);
    }
    else
    {
      sector = 0;
    }

    int this_region = -1;
    for (int iregion = 0; iregion < 3; ++iregion)
    {
      if (rad_gem < MaxRadius[iregion] && rad_gem > MinRadius[iregion])
      {
        this_region = iregion;
      }
    }
    if (this_region > -1)
    {
      gain_weight = m_module_gain_weight[side][this_region][sector];
    }
    // regenerate nelec with the new distribution
    //    double original_nelec = nelec;
    nelec = getSingleEGEMAmplification(gain_weight);
    //  std::cout << " side " << side << " this_region " << this_region
    //	<<  " sector " << sector << " original nelec "
    //	<< original_nelec << " new nelec " << nelec << std::endl;
  }

  if (m_useLangau)
  {
    double phistep = 30.0;
    int sector = 0;

    if ((phi_gain * 180.0 / M_PI) >= 15 && (phi_gain * 180.0 / M_PI) < 345)
    {
      sector = 1 + (int) ((phi_gain * 180.0 / M_PI - 15) / phistep);
    }
    else
    {
      sector = 0;
    }

    int this_region = -1;
    for (int iregion = 0; iregion < 3; ++iregion)
    {
      if (rad_gem < MaxRadius[iregion] && rad_gem > MinRadius[iregion])
      {
        this_region = iregion;
      }
    }
    if (this_region > -1)
    {
      nelec = getSingleEGEMAmplification(flangau[side][this_region][sector]);
    }
    else
    {
      nelec = getSingleEGEMAmplification();
    }
  }

  // std::cout<<"PHG4TpcPadPlaneReadout::MapToPadPlane gain_weight = "<<gain_weight<<std::endl;
  /* pass_data.neff_electrons = nelec; */

  // Distribute the charge between the pads in phi
  //====================================

  if (Verbosity() > 200)
  {
    std::cout << "  populate phi bins for "
              << " layernum " << layernum
              << " phi " << phi
              << " sigmaT " << sigmaT
              //<< " zigzag_pads " << zigzag_pads
              << std::endl;
  }

  // Distribute the avalanche over the pads (and, optionally, neighbouring pad rows)
  //====================================
  std::vector<PadShare> pad_shares;
  buildPadShares(side, layernum, phi, rad_gem, pad_shares);
  if (pad_shares.empty())
  {
    m_NHits++;
    return;
  }

  // Distribute the charge between the pads in t
  //====================================
  if (Verbosity() > 100 && layernum == print_layer)
  {
    std::cout << "  populate t bins for layernum " << layernum
              << " with t_gem " << t_gem << " SAMPA peaking time  " << Ts << std::endl;
  }

  std::vector<int> adc_tbin;
  std::vector<double> adc_tbin_share;
  sampaTimeDistribution(t_gem, adc_tbin, adc_tbin_share);

  // Normalize the shares so that they add up to 1
  double tnorm = 0.0;
  for (double bin_share : adc_tbin_share)
  {
    tnorm += bin_share;
  }
  if (!(tnorm > 0.))
  {
    return;
  }
  for (unsigned int it = 0; it < adc_tbin.size(); ++it)
  {
    m_NHits++;
    return;
  }
  for (double &bin_share : adc_tbin_share)
  {
    bin_share /= tnorm;
  }

  // Fill HitSetContainer
  //===============
  // These are used to do a quick clustering for checking
  double phi_integral = 0.0;
  double t_integral = 0.0;
  double weight = 0.0;

  for (const auto &ps : pad_shares)
  {
    PHG4TpcGeom *geom = ps.geom;
    const unsigned int padlayer = ps.layer;
    const int pad_num = ps.pad;
    const double pad_share = ps.share;
    const int phibins = geom->get_phibins();
    const int tbins = geom->get_zbins();
    if (pad_num < 0 || pad_num >= phibins)
    {
      std::cout << " Error making key: pad_phibin " << pad_num << " nphibins " << phibins << std::endl;
      continue;
    }
    // get the Tpc readout sector - there are 12 sectors with how many pads each?
    const unsigned int pads_per_sector = phibins / 12;
    const unsigned int sector = pad_num / pads_per_sector;

    for (unsigned int it = 0; it < adc_tbin.size(); ++it)
    {
      int tbin_num = adc_tbin[it];
      double adc_bin_share = adc_tbin_share[it];

      // Divide electrons from avalanche between bins
      float neffelectrons = nelec * (pad_share) * (adc_bin_share);
      if (m_use_data_gain_map && sector < 12 && padlayer >= FirstTpcLayer && padlayer < FirstTpcLayer + NTpcLayers)
      {
        // a multiplicative factor on the avalanche is exact for both the exponential and the Polya gain
        neffelectrons *= m_data_gain_weight[side][sector][padlayer - FirstTpcLayer];
      }
      if (neffelectrons < neffelectrons_threshold)
      {
        continue;  // skip signals that will be below the noise suppression threshold
      }

      if (tbin_num < 0 || tbin_num >= tbins)
      {
        std::cout << " Error making key: adc_tbin " << tbin_num << " ntbins " << tbins << std::endl;
        continue;
      }

      // collect information to do simple clustering
      double tcenter = geom->get_zcenter(tbin_num);
      double phicenter = geom->get_phicenter(pad_num, side);
      phi_integral += phicenter * neffelectrons;
      t_integral += tcenter * neffelectrons;
      weight += neffelectrons;
      if (Verbosity() > 1 && padlayer == print_layer)
      {
        std::cout << "   layer " << padlayer << " tbin_num " << tbin_num << " tcenter " << tcenter << " pad_num " << pad_num << " phicenter " << phicenter
                  << " neffelectrons " << neffelectrons << " neffelectrons_threshold " << neffelectrons_threshold << std::endl;
      }

      // The hitset key includes the layer, sector, side
      TrkrDefs::hitsetkey hitsetkey = TpcDefs::genHitSetKey(padlayer, sector, side);
      TrkrDefs::hitkey hitkey;

      if (m_maskDeadChannels)
      {
        hitkey = TpcDefs::genHitKey((unsigned int) pad_num, 0);
        if (m_deadChannelMap.contains(hitsetkey) &&
            std::find(m_deadChannelMap[hitsetkey].begin(), m_deadChannelMap[hitsetkey].end(), hitkey) != m_deadChannelMap[hitsetkey].end())
        {
          continue;
        }
      }
      if (m_maskHotChannels)
      {
        hitkey = TpcDefs::genHitKey((unsigned int) pad_num, 0);
        if (m_hotChannelMap.contains(hitsetkey) &&
            std::find(m_hotChannelMap[hitsetkey].begin(), m_hotChannelMap[hitsetkey].end(), hitkey) != m_hotChannelMap[hitsetkey].end())
        {
          continue;
        }
      }
      // Use existing hitset or add new one if needed
      TrkrHitSetContainer::Iterator hitsetit = hitsetcontainer->findOrAddHitSet(hitsetkey);
      TrkrHitSetContainer::Iterator single_hitsetit = single_hitsetcontainer->findOrAddHitSet(hitsetkey);

      // generate the key for this hit, requires tbin and phibin
      hitkey = TpcDefs::genHitKey((unsigned int) pad_num, (unsigned int) tbin_num);

      // See if this hit already exists
      TrkrHit *hit = hitsetit->second->getHit(hitkey);
      if (!hit)
      {
        // create a new one
        hit = new TrkrHitv2();
        hitsetit->second->addHitSpecificKey(hitkey, hit);
      }
      // Either way, add the energy to it  -- adc values will be added at digitization
      hit->addEnergy(neffelectrons);

      tpc_truth_clusterer.addhitset(hitsetkey, hitkey, neffelectrons);

      // repeat for the single_hitsetcontainer
      TrkrHit *single_hit = single_hitsetit->second->getHit(hitkey);
      if (!single_hit)
      {
        single_hit = new TrkrHitv2();
        single_hitsetit->second->addHitSpecificKey(hitkey, single_hit);
      }
      single_hit->addEnergy(neffelectrons);
    }  // end of loop over adc T bins
  }  // end of loop over pads
  /* pass_data.phi_integral = phi_integral; */
  /* pass_data.time_integral = t_integral; */

  /*
  // Capture the input values at the gem stack and the quick clustering results, elecron-by-electron
  if (Verbosity() > 0)
  {
    assert(ntpad);
    ntpad->Fill(layernum, phi, phi_integral / weight, t_gem, t_integral / weight);
  }
  */

  if (Verbosity() > 100)
  {
    if (layernum == print_layer)
    {
      std::cout << " hit " << m_NHits << " quick centroid for this electron " << std::endl;
      std::cout << "      phi centroid = " << phi_integral / weight << " phi in " << phi << " phi diff " << phi_integral / weight - phi << std::endl;
      std::cout << "      t centroid = " << t_integral / weight << " t in " << t_gem << " t diff " << t_integral / weight - t_gem << std::endl;
      // For a single track event, this captures the distribution of single electron centroids on the pad plane for layer print_layer.
      // The centroid of that should match the cluster centroid found by PHG4TpcClusterizer for layer print_layer, if everything is working
      //   - matches to < .01 cm for a few cases that I checked

      /*
      assert(nthit);
      nthit->Fill(hit, layernum, phi, phi_integral / weight, t_gem, t_integral / weight, weight);
      */
    }
  }

  m_NHits++;
  /* return pass_data; */
}
double PHG4TpcPadPlaneReadout::check_phi(const unsigned int side, const double phi, const double radius)
{
  double new_phi = phi;
  int p_region = -1;
  for (int iregion = 0; iregion < 3; ++iregion)
  {
    if (radius < MaxRadius[iregion] && radius > MinRadius[iregion])
    {
      p_region = iregion;
    }
  }

  if (p_region >= 0)
  {
    for (int s = 0; s < 12; s++)
    {
      double daPhi = 0;
      if (s == 0)
      {
        daPhi = fabs(sector_min_Phi[side][11] + 2 * M_PI - sector_max_Phi[side][s]);
      }
      else
      {
        daPhi = fabs(sector_min_Phi[side][s - 1] - sector_max_Phi[side][s]);
      }
      double min_phi = sector_max_Phi[side][s];
      double max_phi = sector_max_Phi[side][s] + daPhi;
      if (new_phi <= max_phi && new_phi >= min_phi)
      {
        if (fabs(max_phi - new_phi) > fabs(new_phi - min_phi))
        {
          new_phi = min_phi - phi_bin_width / 5;
        }
        else
        {
          new_phi = max_phi + phi_bin_width / 5;
        }
      }
    }
    if (new_phi < sector_min_Phi[side][11] && new_phi >= -M_PI)
    {
      new_phi += 2 * M_PI;
    }
  }

  return new_phi;
}

void PHG4TpcPadPlaneReadout::populate_zigzag_phibins(const unsigned int side, const unsigned int layernum, const double phi, const double cloud_sig_rp, std::vector<int> &phibin_pad, std::vector<double> &phibin_pad_share)
{
  const double radius = LayerGeom->get_radius();
  const double phistepsize = LayerGeom->get_phistep();
  const auto phibins = LayerGeom->get_phibins();

  // make the charge distribution gaussian
  double rphi = phi * radius;
  if (Verbosity() > 100)
  {
    if (LayerGeom->get_layer() == print_layer)
    {
      std::cout << " populate_zigzag_phibins for layer " << layernum << " with radius " << radius << " phi " << phi
                << " rphi " << rphi << " phistepsize " << phistepsize << std::endl;
      std::cout << " fcharge created: radius " << radius << " rphi " << rphi << " cloud_sig_rp " << cloud_sig_rp << std::endl;
    }
  }

  // Get the range of phi values that completely contains all pads  that touch the charge distribution - (nsigmas + 1/2 pad width) in each direction
  const double philim_low_calc = phi - (_nsigmas * cloud_sig_rp / radius) - phistepsize;
  const double philim_high_calc = phi + (_nsigmas * cloud_sig_rp / radius) + phistepsize;

  // Find the pad range that covers this phi range
  const double philim_low = check_phi(side, philim_low_calc, radius);
  const double philim_high = check_phi(side, philim_high_calc, radius);

  int phibin_low = LayerGeom->get_phibin(philim_high, side);
  int phibin_high = LayerGeom->get_phibin(philim_low, side);
  int npads = phibin_high - phibin_low;

  if (Verbosity() > 1000)
  {
    if (layernum == print_layer)
    {
      std::cout << "           zigzags: phi " << phi << " philim_low " << philim_low << " phibin_low " << phibin_low
                << " philim_high " << philim_high << " phibin_high " << phibin_high << " npads " << npads << std::endl;
    }
  }

  if (npads < 0 || npads > 9)
  {
    npads = 9;  // can happen if phibin_high wraps around. If so, limit to 10 pads and fix below
  }

  // Calculate the maximum extent in r-phi of pads in this layer. Pads are assumed to touch the center of the next phi bin on both sides.
  const double pad_rphi = 2.0 * LayerGeom->get_phistep() * radius;

  // Make a TF1 for each pad in the phi range
  using PadParameterSet = std::array<double, 2>;
  std::array<PadParameterSet, 10> pad_parameters{};
  std::array<int, 10> pad_keep{};

  // Now make a loop that steps through the charge distribution and evaluates the response at that point on each pad
  std::array<double, 10> overlap = {{0, 0, 0, 0, 0, 0, 0, 0, 0, 0}};
  double pads_phi[10] = {0., 0., 0., 0., 0., 0., 0., 0., 0., 0.};
  double sum_of_pads_phi = 0.;
  double sum_of_pads_absphi = 0.;
  for (int ipad = 0; ipad <= npads; ipad++)
  {
    int pad_now = phibin_low + ipad;
    if (pad_now >= phibins)
    {
      pad_now -= phibins;
    }
    pads_phi[ipad] = LayerGeom->get_phicenter(pad_now, side);
    sum_of_pads_phi += pads_phi[ipad];
    sum_of_pads_absphi += fabs(pads_phi[ipad]);
  }

  for (int ipad = 0; ipad <= npads; ipad++)
  {
    int pad_now = phibin_low + ipad;
    // if(phibin_low<0 && phibin_high<0) pad_now = phibin_high + ipad;
    //  check that we do not exceed the maximum number of pads, wrap if necessary
    if (pad_now >= phibins)
    {
      pad_now -= phibins;
    }

    pad_keep[ipad] = pad_now;
    double phi_now = pads_phi[ipad];
    const double rphi_pad_now = phi_now * radius;
    pad_parameters[ipad] = {{pad_rphi / 2.0, rphi_pad_now}};

    if (Verbosity() > 1000)
    {
      if (layernum == print_layer)
      {
        std::cout << " zigzags: make fpad for ipad " << ipad << " pad_now " << pad_now << " pad_rphi/2 " << pad_rphi / 2.0
                  << " rphi_pad_now " << rphi_pad_now << std::endl;
      }
    }
    //}

    // use analytic integral
    // for (int ipad = 0; ipad <= npads; ipad++)
    //{
    // const double pitch = pad_parameters[ipad][0];
    // const double x_loc = pad_parameters[ipad][1] - rphi;
    // const double sigma = cloud_sig_rp;

    const double pitch = pad_rphi / 2.0;     // eshulga
    double x_loc_tmp = rphi_pad_now - rphi;  // eshulga
    const double sigma = cloud_sig_rp;       // eshulga

    // Checking if the pads are on the same side of the TPC in phi
    if (fabs(sum_of_pads_phi) != sum_of_pads_absphi)
    {
      if (phi < -M_PI / 2 && phi_now > 0)
      {
        x_loc_tmp = (phi_now - 2 * M_PI) * radius - rphi;
      }
      if (phi > M_PI / 2 && phi_now < 0)
      {
        x_loc_tmp = (phi_now + 2 * M_PI) * radius - rphi;
      }
      if (phi < 0 && phi_now > 0)
      {
        x_loc_tmp = (phi_now + fabs(phi)) * radius;
      }
      if (phi > 0 && phi_now < 0)
      {
        x_loc_tmp = (2 * M_PI - phi_now + phi) * radius;
      }
    }

    const double x_loc = x_loc_tmp;
    // calculate fraction of the total charge on this strip
    /*
    this corresponds to integrating the charge distribution Gaussian function (centered on rphi and of width cloud_sig_rp),
    convoluted with a strip response function, which is triangular from -pitch to +pitch, with a maximum of 1. at stript center
    */
    overlap[ipad] =
        (pitch - x_loc) * (std::erf(x_loc / (M_SQRT2 * sigma)) - std::erf((x_loc - pitch) / (M_SQRT2 * sigma))) / (pitch * 2) + (pitch + x_loc) * (std::erf((x_loc + pitch) / (M_SQRT2 * sigma)) - std::erf(x_loc / (M_SQRT2 * sigma))) / (pitch * 2) + (gaus(x_loc - pitch, sigma) - gaus(x_loc, sigma)) * square(sigma) / pitch + (gaus(x_loc + pitch, sigma) - gaus(x_loc, sigma)) * square(sigma) / pitch;
  }

  // now we have the overlap for each pad
  for (int ipad = 0; ipad <= npads; ipad++)
  {
    phibin_pad.push_back(pad_keep[ipad]);
    phibin_pad_share.push_back(overlap[ipad]);
  }

  return;
}

int PHG4TpcPadPlaneReadout::LoadDataGainMap()
{
  // never leave the weights at 0: that would remove all TPC charge
  for (auto &side_weights : m_data_gain_weight)
  {
    for (auto &sector_weights : side_weights)
    {
      sector_weights.fill(1.);
    }
  }

  TFile *file = TFile::Open(m_data_gain_map_file.c_str(), "READ");
  if (!file || file->IsZombie())
  {
    std::cout << PHWHERE << " data gain map enabled, but cannot open " << m_data_gain_map_file << ". Exiting." << std::endl;
    delete file;
    // PHG4TpcElectronDrift ignores the return code of the pad plane InitRun, so stop here
    gSystem->Exit(1);
    return Fun4AllReturnCodes::ABORTRUN;
  }

  // raw map values, NaN = missing
  std::array<std::array<std::array<double, NTpcLayers>, NSectors>, NSides> value {};
  for (int side = 0; side < NSides; ++side)
  {
    const std::string hname = m_data_gain_map_hist_prefix + std::to_string(side);
    auto *h = dynamic_cast<TH2 *>(file->Get(hname.c_str()));
    if (!h)
    {
      std::cout << PHWHERE << " histogram " << hname << " not found in " << m_data_gain_map_file << ". Exiting." << std::endl;
      file->Close();
      delete file;
      gSystem->Exit(1);
      return Fun4AllReturnCodes::ABORTRUN;
    }
    // y axis: layer index 0-47, or the absolute layer 7-54 if the axis goes beyond 48
    const bool absolute_layer = h->GetYaxis()->GetXmax() > NTpcLayers + 0.5;
    for (int sector = 0; sector < NSectors; ++sector)
    {
      for (int il = 0; il < NTpcLayers; ++il)
      {
        const double y = (absolute_layer ? il + FirstTpcLayer : il) + 0.5;
        const double v = h->GetBinContent(h->GetXaxis()->FindBin(sector + 0.5), h->GetYaxis()->FindBin(y));
        value[side][sector][il] = (std::isfinite(v) && v > 0) ? v : std::numeric_limits<double>::quiet_NaN();
      }
    }
  }
  file->Close();
  delete file;

  // pad-row index ranges of the three readout regions (16 rows each)
  constexpr int rows_per_region = NTpcLayers / NRSectors;
  auto median = [](std::vector<double> v)
  {
    if (v.empty())
    {
      return std::numeric_limits<double>::quiet_NaN();
    }
    std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end());
    return v[v.size() / 2];
  };

  // relative gain per cell, before normalization
  int nmissing = 0;
  int nedge = 0;
  for (int side = 0; side < NSides; ++side)
  {
    for (int sector = 0; sector < NSectors; ++sector)
    {
      for (int region = 0; region < NRSectors; ++region)
      {
        const int first = region * rows_per_region;
        const int last = first + rows_per_region - 1;
        std::vector<double> inner;
        for (int il = first + 1; il < last; ++il)
        {
          if (std::isfinite(value[side][sector][il]))
          {
            inner.push_back(value[side][sector][il]);
          }
        }
        const double inner_median = median(inner);
        for (int il = first; il <= last; ++il)
        {
          double v = value[side][sector][il];
          if (m_data_gain_map_fix_region_edges && (il == first || il == last) && std::isfinite(inner_median))
          {
            v = inner_median;
            ++nedge;
          }
          if (!std::isfinite(v))
          {
            v = inner_median;
            ++nmissing;
          }
          double g = std::numeric_limits<double>::quiet_NaN();
          if (std::isfinite(v) && v > 0)
          {
            g = m_data_gain_map_is_correction ? 1. / v : v;
          }
          m_data_gain_weight[side][sector][il] = g;
        }
      }
    }
  }

  // normalization
  auto normalize = [this](int side_min, int side_max, int row_min, int row_max)
  {
    double sum = 0;
    int n = 0;
    for (int side = side_min; side <= side_max; ++side)
    {
      for (int sector = 0; sector < NSectors; ++sector)
      {
        for (int il = row_min; il <= row_max; ++il)
        {
          if (std::isfinite(m_data_gain_weight[side][sector][il]))
          {
            sum += m_data_gain_weight[side][sector][il];
            ++n;
          }
        }
      }
    }
    const double mean = n > 0 ? sum / n : 1.;
    for (int side = side_min; side <= side_max; ++side)
    {
      for (int sector = 0; sector < NSectors; ++sector)
      {
        for (int il = row_min; il <= row_max; ++il)
        {
          double &w = m_data_gain_weight[side][sector][il];
          w = std::isfinite(w) ? w / mean : 1.;
        }
      }
    }
  };
  if (m_data_gain_map_normalization == 1)
  {
    for (int side = 0; side < NSides; ++side)
    {
      for (int region = 0; region < NRSectors; ++region)
      {
        normalize(side, side, region * rows_per_region, (region + 1) * rows_per_region - 1);
      }
    }
  }
  else
  {
    normalize(0, NSides - 1, 0, NTpcLayers - 1);
  }

  // clamp and print a summary
  int nclamped = 0;
  std::array<std::array<double, NRSectors>, NSides> region_mean {};
  double wmin = 1e9;
  double wmax = 0;
  for (int side = 0; side < NSides; ++side)
  {
    for (int sector = 0; sector < NSectors; ++sector)
    {
      for (int il = 0; il < NTpcLayers; ++il)
      {
        double &w = m_data_gain_weight[side][sector][il];
        const double wc = std::clamp(w, m_data_gain_map_wmin, m_data_gain_map_wmax);
        if (wc != w)
        {
          ++nclamped;
          w = wc;
        }
        region_mean[side][il / rows_per_region] += w / (NSectors * rows_per_region);
        wmin = std::min(wmin, w);
        wmax = std::max(wmax, w);
      }
    }
  }
  std::cout << "PHG4TpcPadPlaneReadout: data gain map " << m_data_gain_map_file << " (" << m_data_gain_map_hist_prefix << "0/1)"
            << ", gain " << (m_data_gain_map_is_correction ? "~ 1/value" : "~ value")
            << ", normalization " << (m_data_gain_map_normalization == 1 ? "per side and region" : "whole TPC")
            << ", edge rows replaced " << nedge << ", missing cells " << nmissing << ", clamped " << nclamped
            << ", weight range " << wmin << " - " << wmax << std::endl;
  for (int side = 0; side < NSides; ++side)
  {
    std::cout << "PHG4TpcPadPlaneReadout: data gain map side " << side << " mean weight R1/R2/R3 "
              << region_mean[side][0] << " / " << region_mean[side][1] << " / " << region_mean[side][2] << std::endl;
  }
  if (Verbosity() > 0)
  {
    for (int side = 0; side < NSides; ++side)
    {
      for (int sector = 0; sector < NSectors; ++sector)
      {
        std::cout << " side " << side << " sector " << sector << " weights:";
        for (int il = 0; il < NTpcLayers; ++il)
        {
          std::cout << " " << m_data_gain_weight[side][sector][il];
        }
        std::cout << std::endl;
      }
    }
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

//_________________________________________________________
void PHG4TpcPadPlaneReadout::selectLayerGeom(PHG4TpcGeom *geom)
{
  LayerGeom = geom;
  sector_min_Phi = geom->get_sector_min_phi();
  sector_max_Phi = geom->get_sector_max_phi();
  phi_bin_width = geom->get_phistep();
}

//_________________________________________________________
std::vector<unsigned int> PHG4TpcPadPlaneReadout::rowsInRadialWindow(const double rad, const double reach)
{
  std::vector<unsigned int> rows;
  const auto range = GeomContainer->get_begin_end();
  for (auto it = range.first; it != range.second; ++it)
  {
    const double r = it->second->get_radius();
    const double half = 0.5 * it->second->get_thickness();
    if (r + half > rad - reach && r - half < rad + reach)
    {
      rows.push_back(it->second->get_layer());
    }
  }
  return rows;
}

//_________________________________________________________
void PHG4TpcPadPlaneReadout::buildPadShares(const unsigned int side, const unsigned int layernum, const double phi, const double rad_gem, std::vector<PadShare> &shares)
{
  shares.clear();
  PHG4TpcGeom *primary = LayerGeom;
  if (m_pad_response_mode == 1)
  {
    addTablePadShares(side, layernum, phi, rad_gem, shares);
  }
  else if (m_pad_response_mode == 2)
  {
    addDirectPadShares(side, layernum, phi, rad_gem, shares);
  }
  if (shares.empty())
  {
    // mode 0, or no pad polygons for this row
    addAnalyticPadShares(side, layernum, phi, rad_gem, shares);
  }
  selectLayerGeom(primary);

  double total = 0;
  for (const auto &s : shares)
  {
    total += s.share;
  }
  if (!(total > 0))
  {
    shares.clear();
    return;
  }
  if (m_pad_response_renormalize)
  {
    for (auto &s : shares)
    {
      s.share /= total;
    }
  }
}

//_________________________________________________________
void PHG4TpcPadPlaneReadout::addAnalyticPadShares(const unsigned int side, const unsigned int layernum, const double phi, const double rad_gem, std::vector<PadShare> &shares)
{
  std::vector<unsigned int> rows;
  if (m_pad_response_cross_rows)
  {
    rows = rowsInRadialWindow(rad_gem, _nsigmas * sigmaT);
  }
  if (rows.empty())
  {
    rows.push_back(layernum);
  }
  const double inv_sqrt2_sigma = 1.0 / (M_SQRT2 * sigmaT);
  for (const unsigned int row : rows)
  {
    PHG4TpcGeom *geom = GeomContainer->GetLayerCellGeom(row);
    if (!geom)
    {
      continue;
    }
    double radw = 1.0;
    if (m_pad_response_cross_rows)
    {
      // fraction of the cloud radially inside this row
      const double r = geom->get_radius();
      const double half = 0.5 * geom->get_thickness();
      radw = 0.5 * (std::erf((r + half - rad_gem) * inv_sqrt2_sigma) - std::erf((r - half - rad_gem) * inv_sqrt2_sigma));
      if (!(radw > 0))
      {
        continue;
      }
    }
    selectLayerGeom(geom);
    const double phi_row = (row == layernum) ? phi : check_phi(side, phi, rad_gem);
    std::vector<int> bins;
    std::vector<double> share;
    populate_zigzag_phibins(side, row, phi_row, sigmaT, bins, share);
    double norm = 0;
    for (const double s : share)
    {
      norm += s;
    }
    if (!(norm > 0))
    {
      continue;
    }
    for (size_t i = 0; i < bins.size(); ++i)
    {
      shares.push_back({geom, row, bins[i], radw * share[i] / norm});
    }
  }
}

//_________________________________________________________
void PHG4TpcPadPlaneReadout::rotatePointToReferenceSector(PHG4TpcGeom *geom, const double x, const double y, const unsigned int side, double &xNew, double &yNew)
{
  // Board-file pads are drawn in the frame of sector 2 (as in the ZigZagSimulation branch):
  // rotate by the difference of the sector boundaries, and mirror x for the south side.
  const auto wrap = [](double a)
  { return std::remainder(a, 2. * M_PI); };
  const auto &smin = geom->get_sector_min_phi();
  const auto &smax = geom->get_sector_max_phi();
  const double R = std::hypot(x, y);
  const double phi = wrap(std::atan2(y, x));

  int sector = -1;
  for (int s = 0; s < NSectors; ++s)
  {
    const double lo = wrap(smin[side][s]);
    const double hi = wrap(smax[side][s]);
    const bool inside = (lo <= hi) ? (phi >= lo && phi < hi) : (phi >= lo || phi < hi);
    if (inside)
    {
      sector = s;
      break;
    }
  }
  if (sector < 0)
  {
    // in a gap: nearest sector centre
    double best = 1e9;
    for (int s = 0; s < NSectors; ++s)
    {
      const double lo = smin[side][s];
      const double centre = wrap(lo + 0.5 * wrap(smax[side][s] - lo));
      const double d = std::fabs(wrap(phi - centre));
      if (d < best)
      {
        best = d;
        sector = s;
      }
    }
  }
  constexpr int refSector = 2;
  const double dphi = (side == 0) ? wrap(smin[side][sector] - smin[side][refSector])
                                  : wrap(smax[side][sector] - smax[side][refSector]);
  const double phiRot = wrap(phi - dphi);
  xNew = R * std::cos(phiRot);
  yNew = R * std::sin(phiRot);
  if (side == 0)
  {
    xNew = -xNew;
  }
}

//_________________________________________________________
int PHG4TpcPadPlaneReadout::boardPadToLocalPhibin(const int j, const int n, const unsigned int side)
{
  // The phi bin of a pad runs from the sector's max phi downwards on both sides
  // (PHG4TpcGeomv2::get_phi: phi = sector_max_phi - (bin + 0.5) * phistep).
  // On the north side (side 1) the board frame of rotatePointToReferenceSector is only rotated,
  // and the board pad index maps to the phi bin reversed (n - 1 - j); this reproduces the G4
  // trajectories. On the south side (side 0) the frame is also mirrored (x -> -x), which reverses
  // the phi order of the board pads once more, so there the board pad index is the phi bin.
  // Reversing it on side 0 as well put all side-0 charge on the pad mirrored about the sector
  // centre, which flips the curvature (and the reconstructed charge) of every side-0 track.
  return (side == 0) ? j : (n - 1 - j);
}

//_________________________________________________________
bool PHG4TpcPadPlaneReadout::pointInPolygon(const double x, const double y, const std::vector<std::array<double, 2>> &poly)
{
  const size_t n = poly.size();
  if (n < 3)
  {
    return false;
  }
  bool inside = false;
  for (size_t i = 0, j = n - 1; i < n; j = i++)
  {
    const double xi = poly[i][0];
    const double yi = poly[i][1];
    const double xj = poly[j][0];
    const double yj = poly[j][1];
    if ((yi > y) != (yj > y) && x < xj + (xi - xj) * (y - yj) / (yi - yj))
    {
      inside = !inside;
    }
  }
  return inside;
}

//_________________________________________________________
double PHG4TpcPadPlaneReadout::gaussianOverPolygon(const double xc, const double yc, const double sigma, const double reach, const double step, const std::vector<std::array<double, 2>> &poly) const
{
  double xmin = poly[0][0];
  double xmax = xmin;
  double ymin = poly[0][1];
  double ymax = ymin;
  for (const auto &p : poly)
  {
    xmin = std::min(xmin, p[0]);
    xmax = std::max(xmax, p[0]);
    ymin = std::min(ymin, p[1]);
    ymax = std::max(ymax, p[1]);
  }
  const double x0 = std::max(xmin, xc - reach);
  const double x1 = std::min(xmax, xc + reach);
  const double y0 = std::max(ymin, yc - reach);
  const double y1 = std::min(ymax, yc + reach);
  if (x1 <= x0 || y1 <= y0)
  {
    return 0;
  }
  const int nx = static_cast<int>(std::ceil((x1 - x0) / step));
  const int ny = static_cast<int>(std::ceil((y1 - y0) / step));
  const double inv2s2 = 1. / (2. * sigma * sigma);
  double total = 0;
  for (int ix = 0; ix < nx; ++ix)
  {
    const double x = x0 + (ix + 0.5) * step;
    for (int iy = 0; iy < ny; ++iy)
    {
      const double y = y0 + (iy + 0.5) * step;
      const double d2 = (x - xc) * (x - xc) + (y - yc) * (y - yc);
      if (d2 > reach * reach || !pointInPolygon(x, y, poly))
      {
        continue;
      }
      total += std::exp(-d2 * inv2s2);
    }
  }
  return total * step * step / (2. * M_PI * sigma * sigma);
}

//_________________________________________________________
void PHG4TpcPadPlaneReadout::addDirectPadShares(const unsigned int side, const unsigned int layernum, const double phi, const double rad_gem, std::vector<PadShare> &shares)
{
  const double reach = m_pad_response_nsigma * sigmaT;
  const double step = m_pad_response_step_sigma * sigmaT;
  std::vector<unsigned int> rows;
  if (m_pad_response_cross_rows)
  {
    rows = rowsInRadialWindow(rad_gem, reach);
  }
  if (rows.empty())
  {
    rows.push_back(layernum);
  }
  const double x = rad_gem * std::cos(phi);
  const double y = rad_gem * std::sin(phi);
  for (const unsigned int row : rows)
  {
    if (row >= m_zz_pads.size())
    {
      continue;
    }
    const auto &pads = m_zz_pads[row];
    PHG4TpcGeom *geom = GeomContainer->GetLayerCellGeom(row);
    if (!geom || pads.size() < 2 || static_cast<int>(pads.size()) != geom->get_phibins() / NSectors)
    {
      continue;
    }
    const int n = static_cast<int>(pads.size());
    selectLayerGeom(geom);
    double xn = 0;
    double yn = 0;
    rotatePointToReferenceSector(geom, x, y, side, xn, yn);
    const double dphi = std::remainder(pads[n - 1].phi - pads[0].phi, 2. * M_PI) / (n - 1);
    const int j0 = static_cast<int>(std::lround(std::remainder(std::atan2(yn, xn) - pads[0].phi, 2. * M_PI) / dphi));
    const int sector = geom->get_phibin(phi, side) / n;
    for (int j = std::max(0, j0 - PadResponseK); j <= std::min(n - 1, j0 + PadResponseK); ++j)
    {
      const double f = gaussianOverPolygon(xn, yn, sigmaT, reach, step, pads[j].vertices);
      if (f > 0)
      {
        shares.push_back({geom, row, sector * n + boardPadToLocalPhibin(j, n, side), f});
      }
    }
  }
}

//_________________________________________________________
void PHG4TpcPadPlaneReadout::addTablePadShares(const unsigned int side, const unsigned int layernum, const double phi, const double rad_gem, std::vector<PadShare> &shares)
{
  if (layernum >= m_pr_table.size() || !m_pr_table[layernum].valid)
  {
    return;
  }
  const auto &tab = m_pr_table[layernum];
  PHG4TpcGeom *geom = GeomContainer->GetLayerCellGeom(layernum);
  selectLayerGeom(geom);
  const int n = tab.npads;

  double xn = 0;
  double yn = 0;
  rotatePointToReferenceSector(geom, rad_gem * std::cos(phi), rad_gem * std::sin(phi), side, xn, yn);
  const double s = std::remainder(std::atan2(yn, xn) - tab.phi0, 2. * M_PI) / tab.dphi;
  int j0 = static_cast<int>(std::lround(s));
  double u = s - j0;
  if (j0 < 0)
  {
    j0 = 0;
    u = -0.5;
  }
  else if (j0 >= n)
  {
    j0 = n - 1;
    u = 0.5;
  }
  const double v = std::clamp(std::hypot(xn, yn) - tab.radius, -tab.half, tab.half);
  const int sector = geom->get_phibin(phi, side) / n;

  // bilinear interpolation between table nodes
  const double fu = (u + 0.5) * (tab.nu - 1);
  const int iu = std::clamp(static_cast<int>(std::floor(fu)), 0, tab.nu - 2);
  const double au = std::clamp(fu - iu, 0., 1.);
  const double fv = (v + tab.half) / (2. * tab.half) * (tab.nv - 1);
  const int iv = std::clamp(static_cast<int>(std::floor(fv)), 0, tab.nv - 2);
  const double av = std::clamp(fv - iv, 0., 1.);
  constexpr int nk = 2 * PadResponseK + 1;
  const auto node = [&](int a, int b)
  { return static_cast<size_t>((a * tab.nv + b) * 3 * nk); };
  const size_t n00 = node(iu, iv);
  const size_t n10 = node(iu + 1, iv);
  const size_t n01 = node(iu, iv + 1);
  const size_t n11 = node(iu + 1, iv + 1);

  for (int dr = -1; dr <= 1; ++dr)
  {
    if (dr != 0 && !m_pad_response_cross_rows)
    {
      continue;
    }
    const int row = static_cast<int>(layernum) + dr;
    if (row < static_cast<int>(FirstTpcLayer) || row >= static_cast<int>(FirstTpcLayer + NTpcLayers))
    {
      continue;
    }
    PHG4TpcGeom *rowgeom = (dr == 0) ? geom : GeomContainer->GetLayerCellGeom(row);
    if (!rowgeom)
    {
      continue;
    }
    for (int dj = -PadResponseK; dj <= PadResponseK; ++dj)
    {
      const size_t k = static_cast<size_t>((dr + 1) * nk + dj + PadResponseK);
      const double f = (1 - au) * (1 - av) * tab.frac[n00 + k] + au * (1 - av) * tab.frac[n10 + k] +
                       (1 - au) * av * tab.frac[n01 + k] + au * av * tab.frac[n11 + k];
      if (f <= 1e-7)
      {
        continue;
      }
      const int j = j0 + dj;
      if (j < 0 || j >= n)
      {
        continue;  // beyond the module edge
      }
      shares.push_back({rowgeom, static_cast<unsigned int>(row), sector * n + boardPadToLocalPhibin(j, n, side), f});
    }
  }
}

//_________________________________________________________
int PHG4TpcPadPlaneReadout::LoadZigZagPads()
{
  for (auto &v : m_zz_pads)
  {
    v.clear();
  }
  for (int region = 0; region < NRSectors; ++region)
  {
    std::ifstream in(m_zz_brd_files[region]);
    if (!in)
    {
      std::cout << PHWHERE << " cannot open pad-plane board file " << m_zz_brd_files[region] << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    struct Entry
    {
      int row;
      int pad;
      ZigZagPad poly;
    };
    std::vector<Entry> entries;
    std::string line;
    bool inSignal = false;
    bool keep = false;
    bool inPolygon = false;
    std::string name;
    ZigZagPad current;
    ZigZagPad last;
    bool have_last = false;
    const auto attribute = [](const std::string &text, const std::string &key, std::string &value)
    {
      const size_t a = text.find(key + "=\"");
      if (a == std::string::npos)
      {
        return false;
      }
      const size_t b = text.find('"', a + key.size() + 2);
      value = text.substr(a + key.size() + 2, b - a - key.size() - 2);
      return true;
    };
    while (std::getline(in, line))
    {
      const size_t first = line.find_first_not_of(" \t");
      if (first == std::string::npos)
      {
        continue;
      }
      line = line.substr(first);
      if (!inSignal && line.starts_with("<signal "))
      {
        inSignal = true;
        have_last = false;
        attribute(line, "name", name);
        keep = name.starts_with("ZZ");
        continue;
      }
      if (inSignal && keep && !inPolygon && line.starts_with("<polygon"))
      {
        inPolygon = true;
        current = ZigZagPad();
        continue;
      }
      if (inPolygon && line.starts_with("<vertex"))
      {
        std::string xs;
        std::string ys;
        if (attribute(line, "x", xs) && attribute(line, "y", ys))
        {
          current.vertices.push_back({std::stod(xs) / 10., std::stod(ys) / 10.});  // mm -> cm
        }
        continue;
      }
      if (inPolygon && line.starts_with("</polygon>"))
      {
        inPolygon = false;
        last = current;  // as in the ZigZagSimulation branch: the last polygon of a signal is the pad
        have_last = current.vertices.size() >= 3;
        continue;
      }
      if (inSignal && line.starts_with("</signal>"))
      {
        inSignal = false;
        int row = -1;
        int pad = -1;
        if (keep && have_last && std::sscanf(name.c_str(), "ZZ.%d.%d", &row, &pad) == 2)
        {
          entries.push_back({row, pad, last});
        }
        keep = false;
      }
    }
    if (entries.empty())
    {
      std::cout << PHWHERE << " no ZZ pads found in " << m_zz_brd_files[region] << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    int rowmin = 1000;
    int padmin = 100000;
    for (const auto &e : entries)
    {
      rowmin = std::min(rowmin, e.row);
      padmin = std::min(padmin, e.pad);
    }
    // per row: order by pad number of the name; report if the file order differs
    std::map<int, std::vector<const Entry *>> byrow;
    for (const auto &e : entries)
    {
      byrow[e.row - rowmin].push_back(&e);
    }
    bool file_order_matches = true;
    for (auto &[row, list] : byrow)
    {
      for (size_t i = 0; i < list.size(); ++i)
      {
        if (list[i]->pad - padmin != static_cast<int>(i))
        {
          file_order_matches = false;
        }
      }
      std::sort(list.begin(), list.end(), [](const Entry *a, const Entry *b)
                { return a->pad < b->pad; });
      const unsigned int layer = FirstTpcLayer + region * 16 + row;
      if (row < 0 || row >= 16 || layer >= m_zz_pads.size())
      {
        continue;
      }
      auto &pads = m_zz_pads[layer];
      for (const auto *e : list)
      {
        ZigZagPad p = e->poly;
        double cx = 0;
        double cy = 0;
        p.xmin = p.xmax = p.vertices[0][0];
        p.ymin = p.ymax = p.vertices[0][1];
        for (const auto &vtx : p.vertices)
        {
          cx += vtx[0];
          cy += vtx[1];
          p.xmin = std::min(p.xmin, vtx[0]);
          p.xmax = std::max(p.xmax, vtx[0]);
          p.ymin = std::min(p.ymin, vtx[1]);
          p.ymax = std::max(p.ymax, vtx[1]);
        }
        p.phi = std::atan2(cy, cx);
        pads.push_back(p);
      }
    }
    std::cout << "PHG4TpcPadPlaneReadout: zig-zag pads from " << m_zz_brd_files[region] << ": " << entries.size()
              << " pads in " << byrow.size() << " rows (row numbers from " << rowmin << ", pad numbers from " << padmin
              << "), file order " << (file_order_matches ? "matches" : "DIFFERS FROM") << " pad-number order" << std::endl;
  }
  // completeness per row
  int incomplete = 0;
  for (unsigned int layer = FirstTpcLayer; layer < FirstTpcLayer + NTpcLayers; ++layer)
  {
    PHG4TpcGeom *geom = GeomContainer->GetLayerCellGeom(layer);
    if (!geom || static_cast<int>(m_zz_pads[layer].size()) != geom->get_phibins() / NSectors)
    {
      ++incomplete;
      std::cout << "PHG4TpcPadPlaneReadout: layer " << layer << " has " << m_zz_pads[layer].size() << " zig-zag pads, geometry "
                << (geom ? geom->get_phibins() / NSectors : -1) << " per sector: analytic response used there" << std::endl;
    }
  }
  if (incomplete == static_cast<int>(NTpcLayers))
  {
    std::cout << PHWHERE << " no layer has a complete set of zig-zag pads" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

//_________________________________________________________
int PHG4TpcPadPlaneReadout::BuildPadResponseTables()
{
  const double sigma = sigmaT;
  const double reach = m_pad_response_nsigma * sigma;
  const double step = m_pad_response_step_sigma * sigma;
  constexpr int nk = 2 * PadResponseK + 1;
  int nbuilt = 0;
  double worst_periodicity = 0;
  double worst_uncovered = 0;
  int max_nodes = 0;
  for (unsigned int layer = FirstTpcLayer; layer < FirstTpcLayer + NTpcLayers; ++layer)
  {
    auto &tab = m_pr_table[layer];
    tab = PadResponseTable();
    const auto &pads = m_zz_pads[layer];
    PHG4TpcGeom *geom = GeomContainer->GetLayerCellGeom(layer);
    const int n = static_cast<int>(pads.size());
    if (!geom || n < nk + 2 || n != geom->get_phibins() / NSectors)
    {
      continue;
    }
    tab.npads = n;
    tab.phi0 = pads[0].phi;
    tab.dphi = std::remainder(pads[n - 1].phi - pads[0].phi, 2. * M_PI) / (n - 1);
    tab.radius = geom->get_radius();
    tab.half = 0.5 * geom->get_thickness();
    // node spacing sigma/4 unless set: the interpolation error is then below ~1% of the cloud per pad
    tab.nu = m_pad_response_nu > 0 ? m_pad_response_nu : std::max(9, static_cast<int>(std::ceil(std::fabs(tab.dphi) * tab.radius / (0.25 * sigma))) + 1);
    tab.nv = m_pad_response_nv > 0 ? m_pad_response_nv : std::max(9, static_cast<int>(std::ceil(2 * tab.half / (0.25 * sigma))) + 1);
    max_nodes = std::max(max_nodes, tab.nu * tab.nv);
    for (int j = 0; j < n; ++j)
    {
      const double dev = std::fabs(std::remainder(pads[j].phi - (tab.phi0 + j * tab.dphi), 2. * M_PI) / tab.dphi);
      worst_periodicity = std::max(worst_periodicity, dev);
    }

    // candidate polygons around the reference pad, in this row and (optionally) the neighbouring rows of the same module
    const int jref = n / 2;
    struct Candidate
    {
      int code;
      const ZigZagPad *pad;
    };
    std::vector<Candidate> cands;
    const int region = (layer - FirstTpcLayer) / 16;
    for (int dr = -1; dr <= 1; ++dr)
    {
      if (dr != 0 && !m_pad_response_cross_rows)
      {
        continue;
      }
      const int row = static_cast<int>(layer) + dr;
      if (row < static_cast<int>(FirstTpcLayer) || row >= static_cast<int>(FirstTpcLayer + NTpcLayers) ||
          (row - static_cast<int>(FirstTpcLayer)) / 16 != region || static_cast<int>(m_zz_pads[row].size()) != n)
      {
        continue;
      }
      for (int dj = -PadResponseK; dj <= PadResponseK; ++dj)
      {
        cands.push_back({(dr + 1) * nk + dj + PadResponseK, &m_zz_pads[row][jref + dj]});
      }
    }

    // ownership raster in a local frame (t along the row, rho radial) at the reference pad
    const double aref = tab.phi0 + jref * tab.dphi;
    const double er[2] = {std::cos(aref), std::sin(aref)};
    const double et[2] = {-std::sin(aref), std::cos(aref)};
    const double cx = tab.radius * er[0];
    const double cy = tab.radius * er[1];
    const double tmax = 0.5 * std::fabs(tab.dphi) * (tab.radius + tab.half) + reach + 2 * step;
    const double rmax = tab.half + reach + 2 * step;
    const int nt = static_cast<int>(std::ceil(2 * tmax / step));
    const int nr = static_cast<int>(std::ceil(2 * rmax / step));
    std::vector<int> owner(static_cast<size_t>(nt) * nr, -1);
    int inrow = 0;
    int inrow_uncovered = 0;
    for (int it = 0; it < nt; ++it)
    {
      const double t = -tmax + (it + 0.5) * step;
      for (int ir = 0; ir < nr; ++ir)
      {
        const double rho = -rmax + (ir + 0.5) * step;
        const double x = cx + rho * er[0] + t * et[0];
        const double y = cy + rho * er[1] + t * et[1];
        int code = -1;
        for (const auto &cand : cands)
        {
          const auto &p = *cand.pad;
          if (x < p.xmin || x > p.xmax || y < p.ymin || y > p.ymax)
          {
            continue;
          }
          if (pointInPolygon(x, y, p.vertices))
          {
            code = cand.code;
            break;
          }
        }
        owner[static_cast<size_t>(it) * nr + ir] = code;
        if (std::fabs(rho) < tab.half - 2 * step && std::fabs(t) < 0.5 * std::fabs(tab.dphi) * tab.radius)
        {
          ++inrow;
          if (code < 0)
          {
            ++inrow_uncovered;
          }
        }
      }
    }
    if (inrow > 0)
    {
      worst_uncovered = std::max(worst_uncovered, static_cast<double>(inrow_uncovered) / inrow);
    }

    // response at the table nodes: cloud centred at (u pitches, v cm) from the centre of the nearest pad
    tab.frac.assign(static_cast<size_t>(tab.nu) * tab.nv * 3 * nk, 0.f);
    const double inv2s2 = 1. / (2 * sigma * sigma);
    const int w = static_cast<int>(std::ceil(reach / step)) + 1;
    std::array<double, 3 * nk> acc {};
    for (int iu = 0; iu < tab.nu; ++iu)
    {
      const double u = -0.5 + static_cast<double>(iu) / (tab.nu - 1);
      for (int iv = 0; iv < tab.nv; ++iv)
      {
        const double v = -tab.half + 2. * tab.half * iv / (tab.nv - 1);
        const double a = aref + u * tab.dphi;
        const double qx = (tab.radius + v) * std::cos(a) - cx;
        const double qy = (tab.radius + v) * std::sin(a) - cy;
        const double tq = qx * et[0] + qy * et[1];
        const double rq = qx * er[0] + qy * er[1];
        const int it0 = static_cast<int>(std::floor((tq + tmax) / step));
        const int ir0 = static_cast<int>(std::floor((rq + rmax) / step));
        acc.fill(0);
        double wsum = 0;
        for (int it = std::max(0, it0 - w); it <= std::min(nt - 1, it0 + w); ++it)
        {
          const double dt = -tmax + (it + 0.5) * step - tq;
          for (int ir = std::max(0, ir0 - w); ir <= std::min(nr - 1, ir0 + w); ++ir)
          {
            const double drho = -rmax + (ir + 0.5) * step - rq;
            const double d2 = dt * dt + drho * drho;
            if (d2 > reach * reach)
            {
              continue;
            }
            const double g = std::exp(-d2 * inv2s2);
            wsum += g;
            const int code = owner[static_cast<size_t>(it) * nr + ir];
            if (code >= 0)
            {
              acc[code] += g;
            }
          }
        }
        if (wsum > 0)
        {
          const size_t base = (static_cast<size_t>(iu) * tab.nv + iv) * 3 * nk;
          for (int k = 0; k < 3 * nk; ++k)
          {
            tab.frac[base + k] = static_cast<float>(acc[k] / wsum);
          }
        }
      }
    }
    tab.valid = true;
    ++nbuilt;
    if (Verbosity() > 0)
    {
      const size_t centre = (static_cast<size_t>(tab.nu / 2) * tab.nv + tab.nv / 2) * 3 * nk;
      std::cout << "PHG4TpcPadPlaneReadout: pad response table layer " << layer << ": " << n << " pads, pitch "
                << std::fabs(tab.dphi) * tab.radius << " cm, cloud at pad centre ->";
      for (int k = 0; k < 3 * nk; ++k)
      {
        if (tab.frac[centre + k] > 1e-3)
        {
          std::cout << " (row " << k / nk - 1 << ", pad " << k % nk - PadResponseK << ") " << tab.frac[centre + k];
        }
      }
      std::cout << std::endl;
    }
  }
  std::cout << "PHG4TpcPadPlaneReadout: zig-zag pad response tables for " << nbuilt << " of " << NTpcLayers << " layers ("
            << "up to " << max_nodes << " nodes per pad, cloud sigma " << sigma << " cm, "
            << m_pad_response_nsigma << " sigma, step " << step * 1e4 << " um)"
            << ", largest deviation from a uniform pad pitch " << worst_periodicity << " pitch"
            << ", largest uncovered fraction inside a pad row " << worst_uncovered << std::endl;
  if (worst_periodicity > 0.1)
  {
    std::cout << "PHG4TpcPadPlaneReadout: WARNING the pad centroids are not evenly spaced; the table assumes a periodic pad row" << std::endl;
  }
  if (nbuilt == 0)
  {
    std::cout << PHWHERE << " no pad response table could be built" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

void PHG4TpcPadPlaneReadout::UseGain(const int flagToUseGain)
{
  m_flagToUseGain = flagToUseGain;
  if (m_flagToUseGain == 1 && Verbosity() > 0)
  {
    std::cout << "PHG4TpcPadPlaneReadout: UseGain: TRUE " << std::endl;
  }
}

void PHG4TpcPadPlaneReadout::ReadGain()
{
  // Reading TPC Gain Maps from the file
  if (m_flagToUseGain == 1)
  {
    char *calibrationsroot = getenv("CALIBRATIONROOT");
    if (calibrationsroot != nullptr)
    {
      std::string gain_maps_filename = std::string(calibrationsroot) + std::string("/TPC/GainMaps/TPCGainMaps.root");
      TFile *fileGain = TFile::Open(gain_maps_filename.c_str(), "READ");
      h_gain[0] = (TH2 *) fileGain->Get("RadPhiPlot0")->Clone();
      h_gain[1] = (TH2 *) fileGain->Get("RadPhiPlot1")->Clone();
      h_gain[0]->SetDirectory(nullptr);
      h_gain[1]->SetDirectory(nullptr);
      fileGain->Close();
    }
  }
}
void PHG4TpcPadPlaneReadout::SetDefaultParameters()
{
  set_default_double_param("tpc_minradius_inner", 31.105);  // 30.0);  // cm
  set_default_double_param("tpc_minradius_mid", 41.153);    // 40.0);
  set_default_double_param("tpc_minradius_outer", 58.367);  // 60.0);

  set_default_double_param("tpc_maxradius_inner", 40.249);  // 40.0);  // cm
  set_default_double_param("tpc_maxradius_mid", 57.475);    // 60.0);
  set_default_double_param("tpc_maxradius_outer", 75.911);  // 77.0);  // from Tom

  set_default_double_param("neffelectrons_threshold", 1.0);
  set_default_double_param("gem_cloud_sigma", 0.04);     // cm = 400 microns
  set_default_double_param("sampa_shaping_lead", 32.0);  // ns, for 80 ns SAMPA
  set_default_double_param("sampa_shaping_tail", 48.0);  // ns, for 80 ns SAMPA

  set_default_double_param("tpc_sector_phi_inner", 0.5024);  // 2 * M_PI / 12 );//sector size in phi for R1 sector
  set_default_double_param("tpc_sector_phi_mid", 0.5087);    // 2 * M_PI / 12 );//sector size in phi for R2 sector
  set_default_double_param("tpc_sector_phi_outer", 0.5097);  // 2 * M_PI / 12 );//sector size in phi for R3 sector

  set_default_int_param("ntpc_phibins_inner", 1128);  // 94 * 12
  set_default_int_param("ntpc_phibins_mid", 1536);    // 128 * 12
  set_default_int_param("ntpc_phibins_outer", 2304);  // 192 * 12

  // GEM Gain
  /*
  hp (2020/09/04): gain changed from 2000 to 1400, to accomodate gas mixture change
  from Ne/CF4 90/10 to Ne/CF4 50/50, and keep the average charge per particle per pad constant
  */
  set_default_double_param("gem_amplification", 1400);
  set_default_double_param("polya_theta", 0.8);
  set_default_int_param("use_polya", 0);  // 0: exponential single-electron gain (as before); 1: Polya with polya_theta

  // pad response: 0 analytic (master), 1 zig-zag polygons tabulated, 2 zig-zag polygons direct
  set_default_int_param("pad_response_mode", 0);
  set_default_int_param("pad_response_cross_rows", 0);   // 1: share the cloud with neighbouring pad rows
  set_default_int_param("pad_response_renormalize", 1);  // 1: shares add up to 1 (charge between pads is not lost)
  set_default_double_param("pad_response_nsigma", 3.0);  // cloud extent used by modes 1 and 2
  set_default_double_param("pad_response_step_sigma", 0.1);  // integration step / cloud sigma, modes 1 and 2
  set_default_int_param("pad_response_table_nu", 0);   // table nodes across one pad pitch (0: node spacing sigma/4)
  set_default_int_param("pad_response_table_nv", 0);   // table nodes across one pad row (0: node spacing sigma/4)
  return;
}

void PHG4TpcPadPlaneReadout::UpdateInternalParameters()
{
  neffelectrons_threshold = get_double_param("neffelectrons_threshold");

  MinRadius =
      {{get_double_param("tpc_minradius_inner"),
        get_double_param("tpc_minradius_mid"),
        get_double_param("tpc_minradius_outer")}};

  MaxRadius =
      {{get_double_param("tpc_maxradius_inner"),
        get_double_param("tpc_maxradius_mid"),
        get_double_param("tpc_maxradius_outer")}};

  sigmaT = get_double_param("gem_cloud_sigma");
  sigmaL = {{get_double_param("sampa_shaping_lead"),
             get_double_param("sampa_shaping_tail")}};


  averageGEMGain = get_double_param("gem_amplification");
  polyaTheta = get_double_param("polya_theta");
  m_usePolya = m_usePolya || (get_int_param("use_polya") != 0);
  m_pad_response_mode = get_int_param("pad_response_mode");
  m_pad_response_cross_rows = get_int_param("pad_response_cross_rows") != 0;
  m_pad_response_renormalize = get_int_param("pad_response_renormalize") != 0;
  m_pad_response_nsigma = get_double_param("pad_response_nsigma");
  m_pad_response_step_sigma = get_double_param("pad_response_step_sigma");
  m_pad_response_nu = get_int_param("pad_response_table_nu");
  m_pad_response_nv = get_int_param("pad_response_table_nv");
  if (m_pad_response_mode < 0 || m_pad_response_mode > 2 || !(m_pad_response_nsigma > 0) || !(m_pad_response_step_sigma > 0) ||
      (m_pad_response_nu != 0 && m_pad_response_nu < 3) || (m_pad_response_nv != 0 && m_pad_response_nv < 3))
  {
    std::cout << PHWHERE << " invalid pad response parameters: mode " << m_pad_response_mode << " nsigma " << m_pad_response_nsigma
              << " step " << m_pad_response_step_sigma << " table " << m_pad_response_nu << " x " << m_pad_response_nv << std::endl;
    gSystem->Exit(1);
  }
  if (!(Ts > 0.) || !(averageGEMGain > 0.) || (m_usePolya && !(polyaTheta >= 0.)))
  {
    std::cout << PHWHERE << " invalid parameters: sampa_peaking_time " << Ts << " gem_amplification "
              << averageGEMGain << " polya_theta " << polyaTheta << std::endl;
    gSystem->Exit(1);
  }
  std::cout << "PHG4TpcPadPlaneReadout: GEM gain " << averageGEMGain << " per electron, "
            << (m_usePolya ? "Polya theta " + std::to_string(polyaTheta) : std::string("exponential"))
            << ", GEM cloud sigma " << sigmaT << " cm, SAMPA peaking time " << Ts << " ns"
            << ", pad response " << (m_pad_response_mode == 0 ? "analytic" : (m_pad_response_mode == 1 ? "zig-zag polygons (table)" : "zig-zag polygons (direct)"))
            << (m_pad_response_cross_rows ? ", shared with neighbouring rows" : "") << std::endl;
}

void PHG4TpcPadPlaneReadout::makeChannelMask(hitMaskTpc &aMask, const std::string &dbName, const std::string &totalChannelsToMask)
{
  CDBTTree *cdbttree;
  if (m_maskFromFile)
  {
    cdbttree = new CDBTTree(dbName);
  }
  else // mask using CDB TTree, default
  {
    std::string database = CDBInterface::instance()->getUrl(dbName);
    cdbttree = new CDBTTree(database);
  }
  
  std::cout << "Masking TPC Channel Map: " << dbName << std::endl;

  int NChan = -1;
  NChan = cdbttree->GetSingleIntValue(totalChannelsToMask);

  for (int i = 0; i < NChan; i++)
  {
    int Layer = cdbttree->GetIntValue(i, "layer");
    int Sector = cdbttree->GetIntValue(i, "sector");
    int Side = cdbttree->GetIntValue(i, "side");
    int Pad = cdbttree->GetIntValue(i, "pad");
    if (Verbosity() > VERBOSITY_A_LOT)
    {
      std::cout << dbName << ": Will mask layer: " << Layer << ", sector: " << Sector << ", side: " << Side << ", Pad: " << Pad << std::endl;
    }

    TrkrDefs::hitsetkey DeadChannelHitKey = TpcDefs::genHitSetKey(Layer, Sector, Side);
    TrkrDefs::hitkey DeadHitKey = TpcDefs::genHitKey((unsigned int) Pad, 0);
    aMask[DeadChannelHitKey].push_back(DeadHitKey);
  }

  delete cdbttree;
}

void PHG4TpcPadPlaneReadout::sampaTimeDistribution(double tzero,  std::vector<int> &adc_tbin, std::vector<double> &adc_tbin_share)
{
  // tzero is the arrival time of the electron at the GEM
  // Ts is the sampa peaking time
  // Assume the response is over after 8 clock cycles (400 ns)
  int nclocks = 8;

  double tstepsize = LayerGeom->get_zstep();
  const int tbins = LayerGeom->get_zbins();
  const int tbinzero = std::isfinite(tzero) ? LayerGeom->get_zbin(tzero) : -1;
  if (tbinzero < 0 || tbinzero >= tbins)
  {
    return;
  }

  // the first clock bin is a special case
  double tfirst_end = LayerGeom->get_zcenter(tbinzero) + tstepsize/2.0;
  double vfirst_end =  sampaShapingResponseFunction(tzero, tfirst_end); 
  double first_integral = (vfirst_end / 2.0) * (tfirst_end - tzero);
    
  adc_tbin.push_back(tbinzero);
  adc_tbin_share.push_back(first_integral);

  /*
  if (LayerGeom->get_layer() == print_layer)
    {
      std::cout << "     tzero " << tzero << " tbinzero " << tbinzero << " iclock  0 "  
		<< " tfirst_end " << tfirst_end << " vfirst_end " << vfirst_end << " first_integral " << first_integral << std::endl;      
    }
  */
  
  for(int iclock = 1; iclock < nclocks; ++iclock)
    {
      int tbin = tbinzero + iclock;
      if (tbin >= tbins)
      {
        break;
      }

      // get the beginning and end of this clock bin
      double tcenter = LayerGeom->get_zcenter(tbin);
      double tlow = tcenter - tstepsize/2.0;

      // sample the voltage in this bin at nsamples-1 locations
      int nsamples = 6;
      double sample_step = tstepsize / (double) nsamples;
      double sintegral = 0;
      for(int isample = 0; isample < nsamples; ++isample)
	{
	  double tnow = tlow + (double) isample * sample_step + sample_step / 2.0;	  
	  double vnow = sampaShapingResponseFunction(tzero, tnow);
	  sintegral += vnow * sample_step;

	  /*
	  if (LayerGeom->get_layer() == print_layer)
	    {
	      std::cout << "     tzero " << tzero << " tbinzero " << tbinzero << " iclock " << iclock << " tbin " << tbin << " isample " << isample
			<< " tnow " << tnow << " vnow " << vnow  << " sintegral " << sintegral << std::endl;
	    }
	  */
	}

	  
      adc_tbin.push_back(tbin);
      adc_tbin_share.push_back(sintegral);      
    }
}
  
double PHG4TpcPadPlaneReadout::sampaShapingResponseFunction(double tzero, double t) const
  {
    double v = exp(-4*(t-tzero)/Ts) * pow( (t-tzero)/Ts, 4.0);

    return v;
  }
