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

#include <fairlogger/Logger.h>

#include <chrono>

namespace o2
{
namespace focal
{

void PadsDigitizer::init()
{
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
	mHgcrocResponse.setRandomGenerator(mRandomGenerator);
	mHgcrocResponse.init(pars, *geometry);
}

void PadsDigitizer::clear()
{
	mDigits.clear();
  mTriggerRecords.clear();
  mLabels.clear();
}

void PadsDigitizer::startCollision()
{
	mHgcrocResponse.startCollision();
}

void PadsDigitizer::process(std::vector<LabeledSDigit> sDigits)
{

}



} // namespace focal
} // namespace o2
