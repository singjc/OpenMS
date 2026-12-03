// Copyright (c) 2002-present, OpenMS Team -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/config.h>
#include <OpenMS/CONCEPT/Types.h>
#include <OpenMS/CHEMISTRY/AASequence.h>

#include <cstddef>
#include <cstdint>
#include <optional>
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
      INT64,
      UINT32
    };

    /** A typed row-major tensor for the exported Foundation model contract. */
    struct OPENMS_DLLAPI FoundationTensor
    {
      std::vector<int64_t> shape;
      FoundationTensorDType dtype = FoundationTensorDType::FLOAT32;
      std::variant<std::vector<float>, std::vector<int64_t>, std::vector<uint32_t>> values = std::vector<float>{};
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

    /**
      @brief Canonical typed tensor payload at the Foundation graph boundary.

      The first five tensors are the serialized graph tensors from the Redeem
      `FoundationTensorBatch` boundary. The eight context tensors are supplied
      by the caller in the exact order required by the Foundation export
      manifest. Context values are opaque here on purpose: charge, instrument,
      RT, CCS, and MS2 values must never be inferred by this adapter.
    */
    struct OPENMS_DLLAPI FoundationTensorBatch
    {
      Size batch_size = 0;
      Size max_sequence_len = 0;
      Size max_atoms_per_residue = 0;
      Size atom_feature_dim = 0;
      std::vector<float> atom_features;
      std::vector<float> adjacency;
      std::vector<float> atom_mask;
      std::vector<uint32_t> residue_ids;
      std::vector<float> residue_mask;
      std::vector<FoundationTensor> context_tensors;

      /**
        @brief Flatten graph and explicit context tensors into ONNX input order.

        @return The thirteen tensors in graph-then-context order.
        @throws Exception::IllegalArgument if the boundary is incomplete or
        tensors do not share a batch dimension.
      */
      FoundationInput toFoundationInput() const;
    };

    enum class FoundationTensorBridgeError
    {
      CanonicalChemistryMappingUnavailable,
      ExplicitContextTensorsRequired
    };

    /**
      @brief Fail-closed result for high-level AASequence tensor construction.

      OpenMS does not currently own a proven mapping from AASequence residue and
      modification chemistry to the canonical Foundation graph vocabulary. It
      also cannot infer the eight exported context tensors. This result type
      makes that missing contract explicit instead of manufacturing tensors.
    */
    struct OPENMS_DLLAPI FoundationTensorBridgeResult
    {
      std::variant<FoundationTensorBatch, FoundationTensorBridgeError> value;

      bool hasValue() const;
      const FoundationTensorBatch& batch() const;
      FoundationTensorBridgeError error() const;
    };

    OPENMS_DLLAPI FoundationTensorBridgeResult foundationTensorBatchFromAASequences(
        const std::vector<OpenMS::AASequence>& peptides);

    struct OPENMS_DLLAPI FoundationPrediction
    {
      std::vector<float> retention_times;
      std::vector<float> collision_cross_sections;
      std::vector<std::vector<float>> ms2_intensities;
    };

    /**
      @brief Per-peptide scalar context for the Foundation v3 graph.

      An unset field is encoded as value 0 with its presence flag 0, matching
      the Redeem featurizer convention for unknown context.
    */
    struct OPENMS_DLLAPI FoundationContext
    {
      std::optional<double> charge;
      std::optional<double> precursor_mz;
      std::optional<double> nce;
      /// Instrument vocabulary id; 0 is the learned "unknown" category and is encoded as absent.
      std::optional<uint32_t> instrument_id;
    };

    /**
      @brief Build the eight Foundation v3 context tensors in FoundationV3::ContextField order.

      Use FoundationV3::inputNames() for the matching ONNX input names.
      @throws Exception::IllegalArgument if @p contexts is empty.
    */
    OPENMS_DLLAPI std::vector<FoundationTensor> foundationContextTensors(const std::vector<FoundationContext>& contexts);

    /// Train-time standardization of RT and CCS targets (value = raw * std + mean).
    struct OPENMS_DLLAPI FoundationTargetNormalization
    {
      double rt_mean = 0.0;
      double rt_standard_deviation = 1.0;
      double ccs_mean = 0.0;
      double ccs_standard_deviation = 1.0;
    };

    /// Map standardized RT and CCS model outputs back to physical units in place. MS2 is unchanged.
    OPENMS_DLLAPI void denormalizeFoundationPrediction(FoundationPrediction& prediction,
                                                       const FoundationTargetNormalization& normalization);

    class OPENMS_DLLAPI FoundationPredictor
    {
    public:
      virtual ~FoundationPredictor() = default;
      virtual const FoundationModelMetadata& getModelMetadata() const = 0;
      virtual FoundationPrediction predict(const FoundationInput& input) const = 0;
    };
  } // namespace ML
} // namespace OpenMS
