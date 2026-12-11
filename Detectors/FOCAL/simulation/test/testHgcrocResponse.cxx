// Copyright 2019-2020 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

#define BOOST_TEST_MODULE Test FOCAL HgcrocResponse
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "FOCALSimulation/HgcrocResponse.h"
#include "FOCALSimulation/PadSimParam.h"
#include "FOCALBase/Geometry.h"
#include "FOCALBase/PadIndex.h"
#include "CommonUtils/ConfigurableParam.h"

#include <TRandom3.h>
#include <TString.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <set>
#include <vector>

namespace o2
{
namespace focal
{

namespace
{
// noise off (exact results) or on (test values)
void setNoise(bool noiseOn)
{
  o2::conf::ConfigurableParam::updateFromString(noiseOn ? "FOCALPadSimParam.mNoiseADC=1.5;FOCALPadSimParam.mCMNADC=4.5;FOCALPadSimParam.mTOTSmear=2"
                                                        : "FOCALPadSimParam.mNoiseADC=0;FOCALPadSimParam.mCMNADC=0;FOCALPadSimParam.mTOTSmear=0");
}

// same geometry file as the digitizer workflow
Geometry* getGeometry()
{
  TString geoFile = "$O2_ROOT/share/Detectors/Geometry/FOC/geometryFiles/geometry_Sheets.txt";
  gSystem->ExpandPathName(geoFile);
  return Geometry::getInstance(geoFile.Data());
}

// initializes HgcrocResponse and implements other helpers
struct Setup {
  Geometry* geometry = nullptr;
  PadIndex padIndex;
  TRandom3 randomGenerator;
  HgcrocResponse response;

  explicit Setup(bool noiseOn = false, unsigned int seed = 1)
  {
    setNoise(noiseOn);
    geometry = getGeometry();
    padIndex = geometry->getPadIndex();
    randomGenerator.SetSeed(seed);
    response.setRandomGenerator(&randomGenerator);
    response.init(PadSimParam::Instance(), *geometry);
    response.startCollision();
  }

  // returns the indices for 3 pads in different layers
  std::vector<int> testPads() const
  {
    return {padIndex.getIndexFromLayerRowCol(0, 10, 20), padIndex.getIndexFromLayerRowCol(5, 40, 45), padIndex.getIndexFromLayerRowCol(19, 87, 89)};
  }

  // returns the calibration for a given pad index
  const HgcrocResponse::ChannelCalib& calib(int index) const
  {
    const auto& address = response.getChannelLookup()[index];
    return response.getCalibParams()[address.tbASIC][address.channel];
  }
};
} // namespace

// checks that every pad receives a calibration, and that each half of the readout ASIC
// receives one common mode noise entry
BOOST_AUTO_TEST_CASE(ChannelLookup)
{
  Setup setup;
  BOOST_CHECK(setup.response.isInitialized());

  const auto& config = setup.response.getConfig();
  const auto& lookup = setup.response.getChannelLookup();
  BOOST_REQUIRE_EQUAL(int(lookup.size()), setup.padIndex.getNChannels());

  int nWrong = 0;
  for (int index = 0; index < int(lookup.size()); ++index) {
    const auto [layer, row, col] = setup.padIndex.getLayerRowColFromIndex(index);
    const auto& address = lookup[index];
    if (setup.geometry->isPixelLayer(layer)) {
      // for a pixel layer, all entries should be -1 (see HgcrocResponse.cxx)
      nWrong += (address.tbASIC >= 0);
    } else {
      nWrong += (address.tbASIC < 0 || address.tbASIC >= config.mNAsics || address.channel < 0 || address.channel >= config.mNChannels);
    }
  }
  BOOST_CHECK_EQUAL(nWrong, 0);

  // the pads of one sensor: all channels, each once, in two common-mode-noise groups (ASIC halves)
  auto loc = setup.padIndex.getPadLocation(setup.testPads()[0]);
  std::set<int> channels, cmnIndices;
  for (int padX = 0; padX < setup.padIndex.getNPadsXInSensor(); ++padX) {
    for (int padY = 0; padY < setup.padIndex.getNPadsYInSensor(); ++padY) {
      loc.padX = padX;
      loc.padY = padY;
      const auto& address = lookup[setup.padIndex.getIndexFromPadLocation(loc)];
      channels.insert(address.channel);
      cmnIndices.insert(address.cmnIndex);
    }
  }
  BOOST_CHECK_EQUAL(int(channels.size()), config.mNChannels);
  BOOST_CHECK_EQUAL(int(cmnIndices.size()), 2);
}

// checks that after bad fits are substituted by ASIC-half mean (or mean of the other half or of the whole detector),
// all calibration parameters are sane
BOOST_AUTO_TEST_CASE(CalibrationIsSane)
{
  Setup setup;
  const auto& config = setup.response.getConfig();

  int nWrong = 0;
  for (const auto& asic : setup.response.getCalibParams()) {
    for (const auto& c : asic) {
      nWrong += (c.adcSlope < config.mADCSlopeMin || c.adcSlope > config.mADCSlopeMax);
      nWrong += (c.adcMargin <= 0);
      nWrong += (c.totSlope < config.mTOTSlopeMin || c.totSlope > config.mTOTSlopeMax);
      nWrong += (c.totSlopeHigh < config.mTOTSlopeHighRangeMin || c.totSlopeHigh > config.mTOTSlopeHighRangeMax);
      nWrong += (c.qTOT < config.mTOTLowFitMin);
      nWrong += (c.totSlopeHigh == config.mTOTHighRangeDefaultSlope && c.totConstHigh == config.mTOTHighRangeDefaultConst);
    }
  }
  BOOST_CHECK_EQUAL(nWrong, 0);
}

// checks that, for noise off, zero charge gives the pedestal
BOOST_AUTO_TEST_CASE(ZeroChargeGivesPedestal)
{
  Setup setup;
  const auto& config = setup.response.getConfig();

  for (const int index : setup.testPads()) {
    const auto data = setup.response.simulateResponse(index, 0.);
    BOOST_CHECK_EQUAL(data.adc, std::clamp(int(std::round(setup.calib(index).adcConst)), 0, config.mADCMax));
    BOOST_CHECK_EQUAL(data.tot, 0);
    BOOST_CHECK_EQUAL(data.toa, 0);
    BOOST_CHECK_EQUAL(int(data.flags), 0);
    BOOST_CHECK_EQUAL(data.noisyCharge, 0.);
  }
}

// for noise off, scan charge and check for ADC and ToT monotonicity, if each fit range starts where expected,
// and if the ADC and ToT response flags are correct
BOOST_AUTO_TEST_CASE(ResponseScan)
{
  Setup setup;
  const auto& config = setup.response.getConfig();

  for (const int index : setup.testPads()) {
    const auto& c = setup.calib(index);
    int previousADC = 0, previousTOT = 0;

    for (double q = 0.001; q < 100.; q *= 1.05) {
      const auto data = setup.response.simulateResponse(index, q);
      BOOST_CHECK_GE(data.adc, previousADC);
      BOOST_CHECK_GE(data.tot, previousTOT);
      BOOST_CHECK_EQUAL(data.tot == 0, q < c.qTOT);
      if (q >= c.qSat) {
        BOOST_CHECK_EQUAL(data.adc, config.mADCMax);
      }
      BOOST_CHECK_EQUAL(data.toa == 1, q > config.mTOAThreshold);
      BOOST_CHECK_EQUAL(bool(data.flags & HgcrocResponse::kTOTPresent), data.tot > 0);
      BOOST_CHECK_EQUAL(bool(data.flags & HgcrocResponse::kADCSaturated), data.adc >= config.mADCMax && data.tot == 0);
      previousADC = data.adc;
      previousTOT = data.tot;
    }

    const auto overflow = setup.response.simulateResponse(index, 100.);
    BOOST_CHECK_EQUAL(overflow.adc, config.mADCMax);
    BOOST_CHECK_EQUAL(overflow.tot, config.mTOTMax);
  }
}

// for noise off, check that getCharge() gives back the input charge in the ADC range
// (before ADC saturation) and in the three ToT ranges (before ToT overflow)
BOOST_AUTO_TEST_CASE(Closure)
{
  Setup setup;
  const auto& config = setup.response.getConfig();

  for (const int index : setup.testPads()) {
    const auto& c = setup.calib(index);
    BOOST_REQUIRE_LT(c.qTOT, config.mTOTTransitionLow);

		const double qOverflowTOT = (config.mTOTMax - c.totConstHigh) / c.totSlopeHigh;

    const std::vector<double> charges{
      0.5 * std::min(c.qLin, c.qTOT),                               // linear ADC, no ToT
      0.5 * (c.qTOT + config.mTOTTransitionLow),                    // ToT low range
      0.5 * (config.mTOTTransitionLow + config.mTOTTransitionHigh), // ToT transition
      0.5 * (config.mTOTTransitionHigh + qOverflowTOT)};            // ToT high range (pC), before ToT overflow

    for (const double q : charges) {
      const auto data = setup.response.simulateResponse(index, q);
      BOOST_CHECK_CLOSE(setup.response.getCharge(index, data.adc, data.tot), q, 1.); // within 1 % (rounding)
    }
  }
}

// for noise on, check that the same seed gives the same output, and that noise is really applied
BOOST_AUTO_TEST_CASE(Reproducibility)
{
  Setup first(true, 123);
  Setup second(true, 123);

  bool noiseApplied = false;
  for (const int index : first.testPads()) {
    for (const double q : {0., 0.1, 1.}) {
      const auto a = first.response.simulateResponse(index, q);
      const auto b = second.response.simulateResponse(index, q);
      BOOST_CHECK_EQUAL(a.adc, b.adc);
      BOOST_CHECK_EQUAL(a.tot, b.tot);
      BOOST_CHECK_EQUAL(a.toa, b.toa);
      BOOST_CHECK_EQUAL(int(a.flags), int(b.flags));
      BOOST_CHECK_EQUAL(a.noisyCharge, b.noisyCharge);
      noiseApplied = noiseApplied || (a.noisyCharge != q);
    }
  }
  BOOST_CHECK(noiseApplied);
}

} // namespace focal
} // namespace o2