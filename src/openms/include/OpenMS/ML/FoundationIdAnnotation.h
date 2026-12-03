// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/ML/FoundationPredictor.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>

#include <optional>
#include <string>

namespace OpenMS
{
  namespace ML
  {
    /// What the Foundation tool needs from a checkpoint sidecar (metadata.yaml or JSON).
    struct OPENMS_DLLAPI FoundationModelSidecar
    {
      FoundationTargetNormalization normalization;
      /// MS2 values per fragment position (model.peptide.ms2_fragment_channels).
      Size ms2_fragment_channels = 0;
    };

    /**
      @brief Read target normalization and MS2 layout from a Foundation checkpoint sidecar.

      Accepts the Redeem checkpoint metadata.yaml or an equivalent JSON object with the keys
      target_normalization.{rt,ccs}.{mean,standard_deviation} and model.peptide.ms2_fragment_channels.

      @throws Exception::FileNotFound or Exception::ParseError if a required key is missing (fail closed).
    */
    OPENMS_DLLAPI FoundationModelSidecar loadFoundationModelSidecar(const std::string& path);

    struct OPENMS_DLLAPI FoundationAnnotationOptions
    {
      std::optional<double> nce;
      std::optional<uint32_t> instrument_id;
      bool annotate_ms2 = true;
      Size batch_size = 64;
    };

    struct OPENMS_DLLAPI FoundationAnnotationStats
    {
      Size annotated = 0;
      /// Hits skipped because their chemistry is not supported by the Foundation featurizer.
      Size skipped_unsupported = 0;
    };

    /**
      @brief Annotate every PeptideHit with Foundation predictions.

      Sets meta values @c foundation_rt (harmonized RT coordinate, not seconds), @c foundation_ccs
      and, if requested, @c foundation_ms2 (comma-separated, (length-1) x channels values,
      fragment-position-major). Charge comes from the hit, precursor m/z from the identification.
      Hits with unsupported chemistry are left unchanged and counted.
    */
    OPENMS_DLLAPI FoundationAnnotationStats annotateFoundationPredictions(const FoundationPredictor& predictor,
                                                                          const FoundationModelSidecar& sidecar,
                                                                          PeptideIdentificationList& peptides,
                                                                          const FoundationAnnotationOptions& options = {});
  } // namespace ML
} // namespace OpenMS
