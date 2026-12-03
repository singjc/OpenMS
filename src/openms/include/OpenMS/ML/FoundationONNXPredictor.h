// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/config.h>
#include <OpenMS/ML/FoundationPredictor.h>
#include <OpenMS/ML/ONNX/ONNXPredictorBase.h>

#include <cstddef>
#include <string>
#include <vector>

namespace OpenMS
{
  namespace ML
  {
    /**
      @brief Maps named model outputs to the stable Foundation prediction fields.
    */
    struct OPENMS_DLLAPI FoundationOutputMapping
    {
      /// Index of the retention-time output in the requested output list.
      std::size_t retention_time = 0;

      /// Index of the collision-cross-section output in the requested output list.
      std::size_t collision_cross_section = 1;

      /// Index of the MS2 output in the requested output list.
      std::size_t ms2 = 2;
    };



    /**
      @brief Single-session ONNX Runtime adapter for a Foundation forward model.

      The graph exposes a variable number of named numeric input tensors and named float outputs.
      Names are explicit constructor arguments so the adapter does not depend on graph ordering.

      @ingroup ML
    */
    class OPENMS_DLLAPI FoundationONNXPredictor final : public FoundationPredictor
    {
    public:
      /**
        @brief Load one Foundation ONNX graph.

        @param[in] model_path Path to the Foundation ONNX model.
        @param[in] input_names Named numeric input tensors in export-manifest order.
        @param[in] output_names Named outputs requested from the graph.
        @param[in] output_mapping Indices mapping requested outputs to stable prediction fields.
        @param[in] threads Number of ONNX Runtime intra-op threads.
      */
      FoundationONNXPredictor(const std::string& model_path,
                               const std::vector<std::string>& input_names,
                               const std::vector<std::string>& output_names,
                               FoundationOutputMapping output_mapping = {},
                               int threads = 1);

      ~FoundationONNXPredictor() override = default;

      const FoundationModelMetadata& getModelMetadata() const override;
      FoundationPrediction predict(const FoundationInput& input) const override;

    private:
      ONNXPredictorBase model_;
      std::vector<std::string> input_names_;
      std::vector<std::string> output_names_;
      FoundationOutputMapping output_mapping_;
      FoundationModelMetadata metadata_;
    };
  } // namespace ML
} // namespace OpenMS
