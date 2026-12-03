// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include <OpenMS/ML/FoundationPredictor.h>
#include <OpenMS/CONCEPT/Exception.h>

#include <algorithm>
namespace OpenMS
{
  namespace ML
  {
    FoundationInput FoundationTensorBatch::toFoundationInput() const
    {
      constexpr Size context_tensor_count = 8;
      const Size atom_count = batch_size * max_sequence_len * max_atoms_per_residue;
      const Size residue_count = batch_size * max_sequence_len;
      const Size expected_atom_features = atom_count * atom_feature_dim;
      const Size expected_adjacency = atom_count * max_atoms_per_residue;
      if (context_tensors.size() != context_tensor_count || batch_size == 0 || max_sequence_len == 0 ||
          max_atoms_per_residue == 0 || atom_feature_dim == 0 || atom_features.size() != expected_atom_features ||
          adjacency.size() != expected_adjacency || atom_mask.size() != atom_count || residue_ids.size() != residue_count ||
          residue_mask.size() != residue_count ||
          std::any_of(context_tensors.begin(), context_tensors.end(), [this](const FoundationTensor& tensor) {
            return tensor.shape.empty() || tensor.shape.front() != static_cast<int64_t>(batch_size);
          }))
      {
        throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                         "FoundationTensorBatch shape or explicit context contract is incomplete.");
      }

      FoundationInput input;
      input.tensors.reserve(5 + context_tensor_count);
      input.tensors.push_back({{static_cast<int64_t>(batch_size), static_cast<int64_t>(max_sequence_len),
                                static_cast<int64_t>(max_atoms_per_residue), static_cast<int64_t>(atom_feature_dim)},
                               FoundationTensorDType::FLOAT32, atom_features});
      input.tensors.push_back({{static_cast<int64_t>(batch_size), static_cast<int64_t>(max_sequence_len),
                                static_cast<int64_t>(max_atoms_per_residue), static_cast<int64_t>(max_atoms_per_residue)},
                               FoundationTensorDType::FLOAT32, adjacency});
      input.tensors.push_back({{static_cast<int64_t>(batch_size), static_cast<int64_t>(max_sequence_len),
                                static_cast<int64_t>(max_atoms_per_residue)},
                               FoundationTensorDType::FLOAT32, atom_mask});
      input.tensors.push_back({{static_cast<int64_t>(batch_size), static_cast<int64_t>(max_sequence_len)},
                               FoundationTensorDType::UINT32, residue_ids});
      input.tensors.push_back({{static_cast<int64_t>(batch_size), static_cast<int64_t>(max_sequence_len)},
                               FoundationTensorDType::FLOAT32, residue_mask});
      input.tensors.insert(input.tensors.end(), context_tensors.begin(), context_tensors.end());
      return input;
    }

    bool FoundationTensorBridgeResult::hasValue() const
    {
      return std::holds_alternative<FoundationTensorBatch>(value);
    }

    const FoundationTensorBatch& FoundationTensorBridgeResult::batch() const
    {
      if (!hasValue())
      {
        throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                         "Foundation AASequence bridge did not produce tensors.");
      }
      return std::get<FoundationTensorBatch>(value);
    }

    FoundationTensorBridgeError FoundationTensorBridgeResult::error() const
    {
      if (hasValue())
      {
        throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                         "Foundation AASequence bridge has no error.");
      }
      return std::get<FoundationTensorBridgeError>(value);
    }

    FoundationTensorBridgeResult foundationTensorBatchFromAASequences(
        const std::vector<OpenMS::AASequence>& peptides)
    {
      if (peptides.empty())
      {
        return FoundationTensorBridgeResult{{FoundationTensorBridgeError::ExplicitContextTensorsRequired}};
      }
      return FoundationTensorBridgeResult{{FoundationTensorBridgeError::CanonicalChemistryMappingUnavailable}};
    }
  } // namespace ML
} // namespace OpenMS
