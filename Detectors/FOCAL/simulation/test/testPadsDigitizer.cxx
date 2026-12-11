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

#define BOOST_TEST_MODULE Test FOCAL PadsDigitizer
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "FOCALSimulation/PadsDigitizer.h"
#include "FOCALSimulation/HgcrocResponse.h"
#include "FOCALSimulation/LabeledSDigit.h"
#include "FOCALSimulation/PadSimParam.h"
#include "FOCALBase/Geometry.h"
#include "FOCALBase/PadIndex.h"
#include "DataFormatsFOCAL/SDigit.h"
#include "DataFormatsFOCAL/Digit.h"
#include "DataFormatsFOCAL/MCLabel.h"
#include "CommonUtils/ConfigurableParam.h"
#include "CommonDataFormat/InteractionRecord.h"

#include <TString.h>
#include <TSystem.h>

#include <set>
#include <string>
#include <vector>

namespace o2
{
namespace focal
{

namespace
{
// noise off and fixed seed, so that every result is exact and reproducible
void setParameters(bool readoutAllSensors)
{
  std::string config = "FOCALPadSimParam.mNoiseADC=0;FOCALPadSimParam.mCMNADC=0;FOCALPadSimParam.mTOTSmear=0;DigiParams.seed=1;";
  config += readoutAllSensors ? "FOCALPadSimParam.mReadoutAllSensors=true" : "FOCALPadSimParam.mReadoutAllSensors=false";
  o2::conf::ConfigurableParam::updateFromString(config);
}

// same geometry file as the digitizer workflow
Geometry* getGeometry()
{
  TString geoFile = "$O2_ROOT/share/Detectors/Geometry/FOC/geometryFiles/geometry_Sheets.txt";
  gSystem->ExpandPathName(geoFile);
  return Geometry::getInstance(geoFile.Data());
}

// initializes digitizer and a few helpers, created at the start of each test
struct Setup {
  Geometry* geometry = nullptr;
  PadIndex padIndex;
  PadsDigitizer digitizer;
  int nPads = 0; // number of pads per sensor

  explicit Setup(bool readoutAllSensors = false)
  {
    setParameters(readoutAllSensors);
    geometry = getGeometry();
    padIndex = geometry->getPadIndex();
    nPads = padIndex.getNPadsXInSensor() * padIndex.getNPadsYInSensor();
    digitizer.setGeometry(geometry);
    digitizer.init();
  }

  // for pad in (layer, row, col), return its index
  int getIndex(int layer, int row, int col) const { return padIndex.getIndexFromLayerRowCol(layer, row, col); }

  // creates and returns a LabeledSDigit object, to be used in tests
  LabeledSDigit padSDigit(int absID, double energy = 1.e6, int trackID = 1) const
  {
    const auto [layer, row, col] = padIndex.getLayerRowColFromIndex(absID);
    SDigit sDigit(col, row, layer, 0., energy);
    sDigit.setIndex(absID);
    sDigit.setSubsystem(SDigit::kEPads);
    return LabeledSDigit(sDigit, MCLabel(trackID, 0, 0, false, 1.0));
  }

  void runCollision(const std::vector<LabeledSDigit>& sDigits)
  {
    digitizer.setEventTime(o2::InteractionTimeRecord{});
    digitizer.process(sDigits);
  }
};
} // namespace

// for one SDigit, tests if readout returns 72 channels (no zero-suppression in v1, see PadsDigitizer.cxx)
// additionally, checks whether all 72 pads are unique and that all belong to the same pad sensor, and also
// checks that exactly one TriggerRecord is written for the collision, with the correct quantities
BOOST_AUTO_TEST_CASE(OneSDigitGivesOneFullSensor)
{
  Setup setup;
  const int absID = setup.getIndex(0, 10, 20);
  setup.runCollision({setup.padSDigit(absID)});

  const auto& digits = setup.digitizer.getDigits();
  BOOST_REQUIRE_EQUAL(int(digits.size()), setup.nPads);

  std::set<int> absIDs;
  for (const auto& digit : digits) {
    absIDs.insert(digit.getAbsID());
    BOOST_CHECK_EQUAL(setup.digitizer.getSensorKey(digit.getAbsID()), setup.digitizer.getSensorKey(absID)); // same sensor
  }
  BOOST_CHECK_EQUAL(int(absIDs.size()), setup.nPads); // all pads different
  BOOST_CHECK(absIDs.count(absID) == 1);              // the pad with the SDigit is read out

  const auto& triggerRecords = setup.digitizer.getTriggerRecords();
  BOOST_REQUIRE_EQUAL(int(triggerRecords.size()), 1);
  BOOST_CHECK_EQUAL(triggerRecords[0].getFirstEntry(), 0);
  BOOST_CHECK_EQUAL(triggerRecords[0].getNumberOfObjects(), setup.nPads);
}

// checks that the pad with the SDigit receives the correct label, and that every
// other channel of the sensor gets a noise label
BOOST_AUTO_TEST_CASE(LabelsFollowDigits)
{
  Setup setup;
  const int absID = setup.getIndex(0, 10, 20);
  const int trackID = 42;
  setup.runCollision({setup.padSDigit(absID, 1.e6, trackID)});

  const auto& digits = setup.digitizer.getDigits();
  const auto& labels = setup.digitizer.getMCLabels();
  BOOST_REQUIRE_EQUAL(labels.getIndexedSize(), digits.size());

  for (int i = 0; i < int(digits.size()); ++i) {
    const auto digitLabels = labels.getLabels(i);
    BOOST_REQUIRE_EQUAL(int(digitLabels.size()), 1);
    if (digits[i].getAbsID() == absID) {
      BOOST_CHECK(!digitLabels[0].isNoise());
      BOOST_CHECK_EQUAL(digitLabels[0].getTrackID(), trackID);
    } else {
      BOOST_CHECK(digitLabels[0].isNoise());
    }
  }
}

// checks that the pad with the signal gives back its charge, and that the other
// pads in the same sensor read zero charge (noise off)
BOOST_AUTO_TEST_CASE(SignalOnTheRightPad)
{
  Setup setup;
  const int index = setup.getIndex(0, 10, 20);

  HgcrocResponse response;
  response.init(PadSimParam::Instance(), *setup.geometry);
  const auto& address = response.getChannelLookup()[index];
  const auto& calib = response.getCalibParams()[address.tbASIC][address.channel];

  const double inputCharge = 0.5 * std::min(calib.qLin, calib.qTOT); // charge value in the linear ADC range, below ToT start
                                                                     // guarantees that ADC is not saturated

  const double energy = inputCharge / setup.digitizer.chargeFromEnergy(1.); // eV, energy necessary to create inputCharge
  setup.runCollision({setup.padSDigit(index, energy)});

  for (const auto& digit : setup.digitizer.getDigits()) {
    const double charge = response.getCharge(digit.getAbsID(), digit.getADC(), digit.getTOT());
    if (digit.getAbsID() == index) {
      BOOST_CHECK_CLOSE(charge, inputCharge, 1.); // within 1 percent (ADC rounding)
    } else {
      BOOST_CHECK_SMALL(charge, 1.e-3); // check that charge is zero (with a small tolerance)
    }
  }
}

// checks that for digits in pads of the same sensor, the full sensor is digitized and also that
// for digits in two different sensors, both sensors get digitized (no zero-suppression in v1)
// also checks that hcal SDigits are not digitized by PadsDigitizer
BOOST_AUTO_TEST_CASE(SensorsAreGrouped)
{
  Setup setup;
  const int pad1 = setup.getIndex(0, 10, 20);
  const int pad2 = setup.getIndex(0, 11, 21); // neighbouring pad, same sensor
  const int pad3 = setup.getIndex(1, 10, 20); // next layer: other sensor
  BOOST_REQUIRE_EQUAL(setup.digitizer.getSensorKey(pad1), setup.digitizer.getSensorKey(pad2));
  BOOST_REQUIRE_NE(setup.digitizer.getSensorKey(pad1), setup.digitizer.getSensorKey(pad3));

  setup.runCollision({setup.padSDigit(pad1), setup.padSDigit(pad2)});
  BOOST_CHECK_EQUAL(int(setup.digitizer.getDigits().size()), setup.nPads);

  setup.digitizer.clear();
  setup.runCollision({setup.padSDigit(pad1), setup.padSDigit(pad3)});
  BOOST_CHECK_EQUAL(int(setup.digitizer.getDigits().size()), 2 * setup.nPads);

  setup.digitizer.clear();
  SDigit hcalSDigit(0, 20, 0., 1.e6);
  hcalSDigit.setSubsystem(SDigit::kHCAL);
  setup.runCollision({LabeledSDigit(hcalSDigit, MCLabel(1, 0, 0, false, 1.0))});
  BOOST_CHECK(setup.digitizer.getDigits().empty());
  // still one trigger record, with 0 digits:
  BOOST_REQUIRE_EQUAL(int(setup.digitizer.getTriggerRecords().size()), 1);
  BOOST_CHECK_EQUAL(setup.digitizer.getTriggerRecords()[0].getNumberOfObjects(), 0);
}

// checks that digits, trigger records and MC labels are correctly stored for sequential collisions
// (considers no zero-suppression)
BOOST_AUTO_TEST_CASE(SeveralCollisionsAndClear)
{
  Setup setup;
  const int pad1 = setup.getIndex(0, 10, 20);
  const int pad3 = setup.getIndex(1, 10, 20);
  setup.runCollision({setup.padSDigit(pad1)});                        // 1 sensor digitized
  setup.runCollision({setup.padSDigit(pad1), setup.padSDigit(pad3)}); // 2 sensors digitized

  const auto& triggerRecords = setup.digitizer.getTriggerRecords();
  BOOST_REQUIRE_EQUAL(int(triggerRecords.size()), 2);
  BOOST_CHECK_EQUAL(triggerRecords[0].getFirstEntry(), 0);
  BOOST_CHECK_EQUAL(triggerRecords[0].getNumberOfObjects(), setup.nPads);
  BOOST_CHECK_EQUAL(triggerRecords[1].getFirstEntry(), setup.nPads);
  BOOST_CHECK_EQUAL(triggerRecords[1].getNumberOfObjects(), 2 * setup.nPads);
  BOOST_CHECK_EQUAL(int(setup.digitizer.getDigits().size()), 3 * setup.nPads);
  BOOST_CHECK_EQUAL(int(setup.digitizer.getMCLabels().getIndexedSize()), 3 * setup.nPads);

  setup.digitizer.clear();
  BOOST_CHECK(setup.digitizer.getDigits().empty());
  BOOST_CHECK(setup.digitizer.getTriggerRecords().empty());
  BOOST_CHECK_EQUAL(int(setup.digitizer.getMCLabels().getIndexedSize()), 0);
}

// checks that with mReadoutAllSensors, every pad of the detector is read out,
// even without any digits in the detector
BOOST_AUTO_TEST_CASE(ReadoutAllSensors)
{
  Setup setup(true);
  setup.runCollision({});

  int nPadChannels = 0;
  for (int layer = 0; layer < setup.padIndex.getNLayers(); ++layer) {
    if (!setup.geometry->isPixelLayer(layer)) {
      nPadChannels += setup.padIndex.getNChannelsPerLayer();
    }
  }
  BOOST_CHECK_EQUAL(int(setup.digitizer.getDigits().size()), nPadChannels); // 142560 with the current geometry
}

} // namespace focal
} // namespace o2