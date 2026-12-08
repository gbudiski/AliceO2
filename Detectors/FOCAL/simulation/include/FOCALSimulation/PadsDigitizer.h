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

#ifndef ALICEO2_FOCAL_PADSDIGITIZER_H_
#define ALICEO2_FOCAL_PADSDIGITIZER_H_

#include "FOCALBase/Geometry.h" // MAYBE FORWARD DECLARATION???
#include "FOCALSimulation/HgcrocResponse.h"
#include "DataFormatsFOCAL/Digit.h"
#include "FOCALSimulation/LabeledSDigit.h"
#include "DataFormatsFOCAL/TriggerRecord.h"
#include "SimulationDataFormat/MCTruthContainer.h"
#include "DataFormatsFOCAL/MCLabel.h"

#include "TRandom3.h"

#include <vector>

namespace o2
{
namespace focal
{

class PadsDigitizer
{
 public:
  void init();
	void clear();
	void startCollision();
	void process(std::vector<LabeledSDigit> sDigits);

	void setGeometry(Geometry* geometry) { mGeometry = geometry; }
	void setRandomSeed(unsigned int seed) { mRandomGenerator.SetSeed(seed); }

 private:
  Geometry* mGeometry;
	TRandom3 mRandomGenerator;
	HgcrocResponse mHgcrocResponse;

	std::vector<Digit> mDigits; //ADD DICTIONARY
	std::vector<TriggerRecord> mTriggerRecords; //ADD DICTIONARY
	o2::dataformats::MCTruthContainer<MCLabel> mLabels; //ADD DICTIONARY
};

} // namespace focal
} //namespace o2

#endif
