// Copyright (c) 2002-present, OpenMS Team -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/config.h>
#include <OpenMS/CHEMISTRY/AASequence.h>

#include <string>
#include <vector>

namespace OpenMS
{
  namespace ML
  {
    /**
      @brief Describes a shared Foundation forward model.

      The metadata is deliberately independent of the execution backend.  A concrete predictor can
      use the fields to describe its model artifact and the prediction outputs it provides.
    */
    struct OPENMS_DLLAPI FoundationModelMetadata
    {
      /// Human-readable model name.
      std::string name;

      /// Model identifier or artifact version supplied by the model publisher.
      std::string version;

      /// Whether the predictor provides retention time predictions.
      bool predicts_retention_time = false;

      /// Whether the predictor provides collision cross section predictions.
      bool predicts_collision_cross_section = false;

      /// Whether the predictor provides MS2 fragment intensity predictions.
      bool predicts_ms2 = false;
    };

    /**
      @brief Input batch for a shared Foundation forward model.

      All per-peptide vectors must have the same size.  Optional precursor and fragmentation metadata
      are represented by empty vectors when the model does not require them.
    */
    struct OPENMS_DLLAPI FoundationInput
    {
      /// Peptides to predict.
      std::vector<OpenMS::AASequence> peptides;

      /// Precursor charge for each peptide, when required by the model.
      std::vector<int> charges;

      /// Normalized collision energy for each peptide, when required for MS2 prediction.
      std::vector<float> collision_energies;

      /// Instrument identifier for each peptide, when required for MS2 prediction.
      std::vector<std::string> instruments;
    };

    /**
      @brief Combined output of a shared Foundation forward model.

      Output vectors follow the order of @ref FoundationInput::peptides.  An output that is not
      provided by a concrete predictor remains empty.  Each MS2 entry contains the predicted
      fragment intensities for the corresponding peptide.
    */
    struct OPENMS_DLLAPI FoundationPrediction
    {
      /// Predicted retention time for each peptide.
      std::vector<float> retention_times;

      /// Predicted collision cross section for each peptide.
      std::vector<float> collision_cross_sections;

      /// Predicted MS2 fragment intensities for each peptide.
      std::vector<std::vector<float>> ms2_intensities;
    };

    /**
      @brief Backend-independent contract for a shared Foundation forward model.

      Implementations own model loading and execution.  This interface intentionally contains no
      dependency on a particular inference runtime.
    */
    class OPENMS_DLLAPI FoundationPredictor
    {
    public:
      virtual ~FoundationPredictor() = default;

      /// Return metadata describing the model and outputs supported by this predictor.
      virtual const FoundationModelMetadata& getModelMetadata() const = 0;

      /**
        @brief Predict retention time, collision cross section, and/or MS2 intensities.

        @param[in] input Peptide batch and optional model inputs.
        @return Combined predictions in the same peptide order as @p input.
      */
      virtual FoundationPrediction predict(const FoundationInput& input) const = 0;
    };
  } // namespace ML
} // namespace OpenMS
