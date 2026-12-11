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

#include "FOCALSimulation/HgcrocResponse.h"
#include "FOCALBase/PadIndex.h"
#include "DataFormatsFOCAL/Digit.h"
#include "FOCALSimulation/LabeledSDigit.h"
#include "DataFormatsFOCAL/TriggerRecord.h"
#include "SimulationDataFormat/MCTruthContainer.h"
#include "DataFormatsFOCAL/MCLabel.h"
#include "CommonUtils/TreeStreamRedirector.h"
#include "CommonDataFormat/InteractionRecord.h"

#include "TRandom3.h"

#include <vector>
#include <set>

namespace o2
{
namespace focal
{

class Geometry;

/// \class PadsDigitizer
/// \brief FOCAL-E pads digitizer: SDigits (energy per pad) -> Digits (ADC, ToT, ToA)
///
/// For each collision, all 72 pads of every sensor with at least one SDigit are digitized
/// with the HGCROC response (all sensors if PadSimParam::mReadoutAllSensors is set).
/// Output: the digits, one TriggerRecord per collision, and the MC labels.
/// \ingroup FOCALsimulation
class PadsDigitizer
{
 public:
  PadsDigitizer() = default;
  ~PadsDigitizer() = default;
  PadsDigitizer(const PadsDigitizer&) = delete; // not copyable: the HGCROC response points to mRandomGenerator
  PadsDigitizer& operator=(const PadsDigitizer&) = delete;

  /// \brief Initialize the digitizer: random seed (DigiParams.seed), HGCROC response, list of sensors
  /// The geometry must be set before (setGeometry()).
  void init();

  /// \brief Clear the output (digits, trigger records and MC labels)
  void clear();

  /// \brief Finish the time frame, after the last collision (placeholder for now)
  void finish();

  /// \brief Close the debug stream file, if open
  void endDebugStream() { mDebugStream.reset(); }

  bool isInitialized() const { return mIsInitialized; }

  /// \brief Convert a deposited energy (eV) into a charge (pC)
  double chargeFromEnergy(double energy) const;

  /// \brief Get the key of the sensor a pad belongs to
  /// \param index Pad index
  /// \return index of pad (0,0) of the same sensor: the same for all 72 pads of a sensor, different between sensors
  int getSensorKey(int index) const;

  /// \brief Set the interaction record of the collision, stored in its TriggerRecord
  void setEventTime(const o2::InteractionTimeRecord& ir) { mCurrentInteraction = ir; }

  /// \brief Digitize one collision and append its digits, MC labels and TriggerRecord to the output
  /// \param sDigits Labeled SDigits for the collision
  void process(const std::vector<LabeledSDigit>& sDigits);

  /// \brief Set the geometry (needed before init())
  void setGeometry(Geometry* geometry) { mGeometry = geometry; }

  /// \brief Set the random seed (init() sets it from DigiParams.seed, so call it after init())
  void setRandomSeed(unsigned int seed) { mRandomGenerator.SetSeed(seed); }

  const std::vector<Digit>& getDigits() const { return mDigits; }
  const std::vector<TriggerRecord>& getTriggerRecords() const { return mTriggerRecords; }
  const o2::dataformats::MCTruthContainer<MCLabel>& getMCLabels() const { return mLabels; }

 private:
  Geometry* mGeometry = nullptr;  ///< FOCAL geometry (not owned)
  TRandom3 mRandomGenerator;      ///< Random generator, also used by the HGCROC response
  HgcrocResponse mHgcrocResponse; ///< HGCROC response: charge -> ADC, ToT, ToA
  PadIndex mPadIndex;             ///< Pad numbering

  std::vector<Digit> mDigits;                         ///< Digits of all processed collisions
  std::vector<TriggerRecord> mTriggerRecords;         ///< trigger record of all processed collisions (one per collision)
  o2::dataformats::MCTruthContainer<MCLabel> mLabels; ///< MC labels: entry i holds all labels of mDigits[i]

  o2::InteractionTimeRecord mCurrentInteraction;
  bool mIsInitialized = false;                                   ///< init() has been called
  bool mReadoutAllSensors = false;                               ///< Read out all sensors (PadSimParam)
  std::set<int> mListAllSensors;                                 ///< Keys of all pad sensors (see getSensorKey())
  std::unique_ptr<o2::utils::TreeStreamRedirector> mDebugStream; ///< Debug stream, null if disabled
};

} // namespace focal
} // namespace o2

#endif
