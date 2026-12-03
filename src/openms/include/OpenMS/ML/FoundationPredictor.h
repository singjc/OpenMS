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

#include <cstddef>
#include <cstdint>
#include <string>
#include <variant>
#include <vector>

namespace OpenMS
{
  namespace ML
  {
    struct OPENMS_DLLAPI FoundationModelMetadata
    {
      std::string name;
      std::string version;
      bool predicts_retention_time = false;
      bool predicts_collision_cross_section = false;
      bool predicts_ms2 = false;
    };

    enum class FoundationTensorDType
    {
      FLOAT32,
      INT64
    };

    /** A typed row-major tensor for the exported Foundation model contract. */
    struct OPENMS_DLLAPI FoundationTensor
    {
      std::vector<int64_t> shape;
      FoundationTensorDType dtype = FoundationTensorDType::FLOAT32;
      std::variant<std::vector<float>, std::vector<int64_t>> values = std::vector<float>{};
    };

    /**
      Input for a Foundation predictor.

      The peptide metadata fields support higher-level integrations. For direct execution of the
      exported numeric ONNX graph, `tensors` must contain the graph inputs in the configured order.
    */
    struct OPENMS_DLLAPI FoundationInput
    {
      std::vector<OpenMS::AASequence> peptides;
      std::vector<int> charges;
      std::vector<float> collision_energies;
      std::vector<std::string> instruments;
      std::vector<FoundationTensor> tensors;
    };

    struct OPENMS_DLLAPI FoundationPrediction
    {
      std::vector<float> retention_times;
      std::vector<float> collision_cross_sections;
      std::vector<std::vector<float>> ms2_intensities;
    };

    class OPENMS_DLLAPI FoundationPredictor
    {
    public:
      virtual ~FoundationPredictor() = default;
      virtual const FoundationModelMetadata& getModelMetadata() const = 0;
      virtual FoundationPrediction predict(const FoundationInput& input) const = 0;
    };
  } // namespace ML
} // namespace OpenMS
