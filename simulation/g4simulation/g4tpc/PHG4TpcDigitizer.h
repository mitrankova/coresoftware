// Tell emacs that this is a C++ source
//  -*- C++ -*-.
#ifndef G4TPC_PHG4TPCDIGITIZER_H
#define G4TPC_PHG4TPCDIGITIZER_H

#include <fun4all/SubsysReco.h>

#include <trackbase/TrkrDefs.h>
#include <trackbase/TrkrHitSet.h>

#include <gsl/gsl_rng.h>

#include <limits>
#include <map>
#include <string>   // for string
#include <utility>  // for pair, make_pair
#include <vector>

class PHCompositeNode;
class TrkrHit;
class TrkrHitSetContainer;

class PHG4TpcDigitizer : public SubsysReco
{
 public:
  PHG4TpcDigitizer(const std::string &name = "PHG4TpcDigitizer");
  ~PHG4TpcDigitizer() override;

  //! run initialization
  int InitRun(PHCompositeNode *topNode) override;

  //! event processing
  int process_event(PHCompositeNode *topNode) override;

  void set_adc_scale(const int layer, const unsigned int max_adc, const float energy_per_adc)
  {
    _max_adc.insert(std::make_pair(layer, max_adc));
    _energy_scale.insert(std::make_pair(layer, energy_per_adc));
  }

  void SetTpcMinLayer(const int minlayer) { TpcMinLayer = minlayer; };
  void SetADCThreshold(const float thresh) { ADCThreshold = thresh; };
  void SetENC(const float enc) { TpcEnc = enc; };
  void set_skip_noise_flag(const bool skip) { skip_noise = skip; }

  //! Data-like zero suppression (default off = historical behaviour).
  //! When on, every time bin is digitized on its own: the pedestal is subtracted
  //! and the sample is kept only if (adc - pedestal) > threshold, with the
  //! threshold given by SetADCThreshold (electrons above pedestal, converted to ADC).
  //! Stored ADC values are pedestal-subtracted, as in real data, so the
  //! reconstruction must use pedestal 0. The 5-bin readout window is not used.
  void set_data_like_zero_suppression(const bool flag) { m_data_like_zs = flag; }

 private:
  void CalculateCylinderCellADCScale(PHCompositeNode *topNode);
  void DigitizeCylinderCells(PHCompositeNode *topNode);
  float added_noise();
  float add_noise_to_bin(float signal);

  unsigned int TpcMinLayer {7};
  unsigned int TpcNLayers {48};
  float ADCThreshold {2700};
  float ADCThreshold_mV {0};
  float TpcEnc {670};
  float Pedestal {50000};
  float ChargeToPeakVolts {20};
  float ADCSignalConversionGain {std::numeric_limits<float>::quiet_NaN()};
  float ADCNoiseConversionGain {std::numeric_limits<float>::quiet_NaN()};

  bool skip_noise {false};

  // data-like zero suppression
  void DigitizeBinsDataLike(unsigned int layer, unsigned int side, unsigned int iphi, int ntbins, int nphibins,
                            TrkrHitSetContainer *trkrhitsetcontainer);
  float VoltageToAdc(float input_mV) const;
  bool m_data_like_zs {false};
  float m_pedestal_adc {0};       // set in InitRun
  float m_zs_threshold_adc {0};   // set in InitRun

  std::vector<std::vector<TrkrHitSet::ConstIterator> > phi_sorted_hits;
  std::vector<float> adc_input;
  std::vector<TrkrHit *> signal_hit_by_tbin;

  // settings
  std::map<int, unsigned int> _max_adc;
  std::map<int, float> _energy_scale;

  //! random generator that conform with sPHENIX standard
  gsl_rng *RandomGenerator {nullptr};
};

#endif
