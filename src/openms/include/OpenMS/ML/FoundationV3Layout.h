// Copyright (c) 2002-present OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/CONCEPT/Types.h>

#include <string>
#include <vector>

namespace OpenMS
{
  namespace ML
  {
    /**
      @brief Constants and row-major indexing helpers for the Foundation v3 input contract.

      The contract is shared with the slim Redeem featurizer. The five graph tensors are
      followed by eight explicit scalar context tensors in the order declared by ContextField.
    */
    namespace FoundationV3
    {
      constexpr Size MAX_SEQUENCE_LENGTH = 64;
      constexpr Size MAX_ATOMS_PER_RESIDUE = 24;
      constexpr Size ATOM_FEATURE_DIMENSION = 12;
      constexpr Size CONTEXT_TENSOR_COUNT = 8;

      enum class ContextField : Size
      {
        InstrumentIds = 0,
        Charge = 1,
        ChargePresent = 2,
        PrecursorMz = 3,
        PrecursorMzPresent = 4,
        Nce = 5,
        NcePresent = 6,
        InstrumentPresent = 7
      };

      /// ONNX input name of a context field.
      inline const char* contextFieldName(ContextField field)
      {
        switch (field)
        {
          case ContextField::InstrumentIds: return "instrument_ids";
          case ContextField::Charge: return "charge";
          case ContextField::ChargePresent: return "charge_present";
          case ContextField::PrecursorMz: return "precursor_mz";
          case ContextField::PrecursorMzPresent: return "precursor_mz_present";
          case ContextField::Nce: return "nce";
          case ContextField::NcePresent: return "nce_present";
          case ContextField::InstrumentPresent: return "instrument_present";
        }
        return "";
      }

      /// The thirteen ONNX input names in FoundationTensorBatch::toFoundationInput() order.
      inline std::vector<std::string> inputNames()
      {
        std::vector<std::string> names{"atom_features", "adjacency", "atom_mask", "residue_ids", "residue_mask"};
        for (Size i = 0; i < CONTEXT_TENSOR_COUNT; ++i) names.emplace_back(contextFieldName(static_cast<ContextField>(i)));
        return names;
      }

      /// The ONNX output names in the default FoundationOutputMapping order.
      inline std::vector<std::string> outputNames() { return {"rt", "ccs", "ms2"}; }

      constexpr Size atomFeaturesSize(Size batch_size)
      {
        return batch_size * MAX_SEQUENCE_LENGTH * MAX_ATOMS_PER_RESIDUE * ATOM_FEATURE_DIMENSION;
      }

      constexpr Size adjacencySize(Size batch_size)
      {
        return batch_size * MAX_SEQUENCE_LENGTH * MAX_ATOMS_PER_RESIDUE * MAX_ATOMS_PER_RESIDUE;
      }

      constexpr Size atomMaskSize(Size batch_size)
      {
        return batch_size * MAX_SEQUENCE_LENGTH * MAX_ATOMS_PER_RESIDUE;
      }

      constexpr Size residueTensorSize(Size batch_size)
      {
        return batch_size * MAX_SEQUENCE_LENGTH;
      }

      constexpr Size atomFeaturesOffset(Size batch, Size residue, Size atom, Size feature)
      {
        return (((batch * MAX_SEQUENCE_LENGTH + residue) * MAX_ATOMS_PER_RESIDUE + atom) * ATOM_FEATURE_DIMENSION) + feature;
      }

      constexpr Size adjacencyOffset(Size batch, Size residue, Size source_atom, Size target_atom)
      {
        return (((batch * MAX_SEQUENCE_LENGTH + residue) * MAX_ATOMS_PER_RESIDUE + source_atom) * MAX_ATOMS_PER_RESIDUE) + target_atom;
      }

      constexpr Size atomMaskOffset(Size batch, Size residue, Size atom)
      {
        return ((batch * MAX_SEQUENCE_LENGTH + residue) * MAX_ATOMS_PER_RESIDUE) + atom;
      }

      constexpr Size residueOffset(Size batch, Size residue)
      {
        return batch * MAX_SEQUENCE_LENGTH + residue;
      }
    }
  }
}
