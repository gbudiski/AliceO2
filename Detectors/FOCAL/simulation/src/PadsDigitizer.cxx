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

#include "FOCALSimulation/PadsDigitizer.h"
#include "FOCALBase/Geometry.h"
#include "FOCALSimulation/PadSimParam.h"
#include "SimConfig/DigiParams.h"

#include <fairlogger/Logger.h>

#include <chrono>
#include <map>

namespace o2
{
namespace focal
{

void PadsDigitizer::init()
{
  mIsInitialized = false;
  clear();

  // If Digi.Params has a set seed, use it; else, a random seed is used
  if (o2::conf::DigiParams::Instance().seed != 0) {
    setRandomSeed(o2::conf::DigiParams::Instance().seed);
  } else {
		auto randomSeed = std::chrono::high_resolution_clock::now().time_since_epoch().count();
		setRandomSeed(randomSeed);
	}

	if (!mGeometry) {
		LOG(fatal) << "focal:PadsDigitizer: mGeometry must be set before calling init()";
	}

	auto& pars = PadSimParam::Instance();
  mHgcrocResponse.setRandomGenerator(&mRandomGenerator);
  mHgcrocResponse.init(pars, *mGeometry);
  mReadoutAllSensors = pars.mReadoutAllSensors;

  if (pars.mDebugStream) {
    mDebugStream = std::make_unique<o2::utils::TreeStreamRedirector>("focaldigitsDebug.root", "RECREATE");
  }

  // listing the index of pad channel (0,0) of each sensor in the detector,
  // which is used in process()
  mPadIndex = mGeometry->getPadIndex();
  for (int index = 0; index < mPadIndex.getNChannels(); ++index) {
    const auto [layer, row, col] = mPadIndex.getLayerRowColFromIndex(index);
    if (mGeometry->isPixelLayer(layer)) {
      continue;
    }

    mListAllSensors.insert(getSensorKey(index));
  }

  mIsInitialized = true;
}

void PadsDigitizer::clear()
{
	mDigits.clear();
  mTriggerRecords.clear();
  mLabels.clear();
}

void PadsDigitizer::finish()
{
  // Long term: digit buffer here when pileup is implemented
}

double PadsDigitizer::chargeFromEnergy(double energy) const
{
  const PadSimParam& pars = PadSimParam::Instance();
  return pars.mCCE * energy / pars.mEnergyPerPair / 6241.5 / 1000.;
}

// for any pad index, return the index of pad (0,0) in the same sensor, uniquely identifying each sensor
int PadsDigitizer::getSensorKey(int index) const
{
  auto loc = mPadIndex.getPadLocation(index);
  loc.padX = 0;
  loc.padY = 0;
  return mPadIndex.getIndexFromPadLocation(loc);
}

// digitizes a vector of LabeledSDigits from the same collision
void PadsDigitizer::process(const std::vector<LabeledSDigit>& sDigits)
{
  if (!mIsInitialized) {
    LOG(fatal) << "focal::PadsDigitizer: init() must be called before process()";
  }

  std::map<int, int> sDigitPerIndex; // index -> position in sDigits vector
  std::set<int> sensors;             // set of sensors to digitize

  // fill sDigitPerIndex and determine which sensors must be digitized
  // for now, if any channel of a sensor gets a digit, all pads of the sensors
  // are digitized (no zero-suppression)
  for (int i = 0; i < int(sDigits.size()); ++i) {
    if (!sDigits[i].getSDigit().isPadDigit()) {
      continue;
    }
    const int index = sDigits[i].getIndex();
    sDigitPerIndex[index] = i;
    sensors.insert(getSensorKey(index));
  }
  // if mReadoutAllSensors, digitize all sensors instead
  const auto& sensorsToDigitize = mReadoutAllSensors ? mListAllSensors : sensors;

  mHgcrocResponse.startCollision();
  const int firstDigit = mDigits.size();

  for (int sensor : sensorsToDigitize) {
    auto loc = mPadIndex.getPadLocation(sensor);
    for (int padX = 0; padX < mPadIndex.getNPadsXInSensor(); ++padX) {
      for (int padY = 0; padY < mPadIndex.getNPadsYInSensor(); ++padY) {
        loc.padX = padX;
        loc.padY = padY;
        const int index = mPadIndex.getIndexFromPadLocation(loc);
        const auto foundDigit = sDigitPerIndex.find(index);
        const int digitIndex = mDigits.size();

        double energy, charge;
        if (foundDigit != sDigitPerIndex.end()) {
          energy = sDigits[foundDigit->second].getEnergy();
          charge = chargeFromEnergy(energy);
          mLabels.addElements(digitIndex, sDigits[foundDigit->second].getLabels());
        } else {
          energy = 0.;
          charge = 0.;                                        // pads with no digit read charge = 0 (noise added in HgcrocResponse)
          mLabels.addElement(digitIndex, MCLabel(true, 1.0)); // noise label
        }

        const auto response = mHgcrocResponse.simulateResponse(index, charge);
        const int adc = response.adc;
        const int tot = response.tot;
        const int toa = response.toa;
        const double noisyCharge = response.noisyCharge;
        mDigits.emplace_back(index, adc, toa, tot, response.flags);

        const auto [layer, row, col] = mPadIndex.getLayerRowColFromIndex(index);

        // determine from which test-beam ASIC the channel has imported its calibration
        auto channelAddress = mHgcrocResponse.getChannelLookup()[index];
        const int tbASIC = channelAddress.tbASIC;
        const int channel = channelAddress.channel;

        // write debug stream
        if (mDebugStream) {
          (*mDebugStream).GetFile()->cd();
          (*mDebugStream) << "FOCAL Pads"
                          << "Index=" << index
                          << "Layer=" << layer
                          << "Row=" << row
                          << "Col=" << col
                          << "tbASIC=" << tbASIC
                          << "channel=" << channel
                          << "E=" << energy
                          << "Q=" << charge
                          << "Qn=" << noisyCharge
                          << "ADC=" << adc
                          << "TOT=" << tot
                          << "TOA=" << toa
                          << "\n";
        }
      }
    }
  }

  mTriggerRecords.emplace_back(mCurrentInteraction, firstDigit, int(mDigits.size()) - firstDigit);
}

} // namespace focal
} // namespace o2
