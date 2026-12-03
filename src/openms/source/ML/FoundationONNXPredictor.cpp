// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include <OpenMS/ML/FoundationONNXPredictor.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/Types.h>
#include <onnxruntime_cxx_api.h>

#include <algorithm>
#include <array>
#include <numeric>

namespace OpenMS
{
  namespace ML
  {
    FoundationONNXPredictor::FoundationONNXPredictor(const std::string& model_path,
                                                     const std::vector<std::string>& input_names,
                                                     const std::vector<std::string>& output_names,
                                                     FoundationOutputMapping output_mapping,
                                                     int threads) :
      model_(model_path, threads),
      input_names_(input_names),
      output_names_(output_names),
      output_mapping_(output_mapping),
      metadata_{"Foundation", "onnx", true, true, true}
    {
      if (input_names_.empty() || output_names_.empty() || output_mapping_.retention_time >= output_names_.size() ||
          output_mapping_.collision_cross_section >= output_names_.size() || output_mapping_.ms2 >= output_names_.size())
      {
        throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                      "Foundation ONNX input and output mappings must be non-empty and in range.",
                                      model_path);
      }

      const std::vector<std::string> graph_inputs = model_.getInputNames();
      const std::vector<std::string> graph_outputs = model_.getOutputNames();
      for (const std::string& name : input_names_)
      {
        if (std::find(graph_inputs.begin(), graph_inputs.end(), name) == graph_inputs.end())
        {
          throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                        "Foundation ONNX input name is not present in the graph.", name);
        }
      }
      for (const std::string& name : output_names_)
      {
        if (std::find(graph_outputs.begin(), graph_outputs.end(), name) == graph_outputs.end())
        {
          throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                        "Foundation ONNX output name is not present in the graph.", name);
        }
      }
    }

    const FoundationModelMetadata& FoundationONNXPredictor::getModelMetadata() const
    {
      return metadata_;
    }

    FoundationPrediction FoundationONNXPredictor::predict(const FoundationInput& input) const
    {
      const auto tensor_element_count = [](const FoundationTensor& tensor) {
        const Size elements = std::accumulate(tensor.shape.begin(), tensor.shape.end(), Size{1},
                                               [](Size value, int64_t dimension) {
                                                 return dimension > 0 ? value * static_cast<Size>(dimension) : Size{0};
                                               });
        const Size value_count = std::visit([](const auto& values) { return values.size(); }, tensor.values);
        const bool type_matches = (tensor.dtype == FoundationTensorDType::FLOAT32 &&
                                   std::holds_alternative<std::vector<float>>(tensor.values)) ||
                                  (tensor.dtype == FoundationTensorDType::INT64 &&
                                   std::holds_alternative<std::vector<int64_t>>(tensor.values)) ||
                                  (tensor.dtype == FoundationTensorDType::UINT32 &&
                                   std::holds_alternative<std::vector<uint32_t>>(tensor.values));
        if (tensor.shape.empty() || elements != value_count || !type_matches)
        {
          throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                           "Foundation tensor shape does not match its values.");
        }
        return elements;
      };
      if (input.tensors.empty() || input.tensors.size() != input_names_.size())
      {
        throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                         "Foundation input tensor count must match the named input count.");
      }
      const FoundationTensor& first_tensor = input.tensors.front();
      if (first_tensor.shape.empty())
      {
        throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                         "Foundation input tensors must have at least one dimension.");
      }
      const Size batch_size = static_cast<Size>(first_tensor.shape.front());
      for (const FoundationTensor& tensor : input.tensors)
      {
        tensor_element_count(tensor);
        if (tensor.shape.empty() || tensor.shape.front() != static_cast<int64_t>(batch_size))
        {
          throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                           "Foundation input tensors must share the same batch dimension.");
        }
      }
      if (batch_size == 0)
      {
        throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                         "Foundation tensors must be non-empty.");
      }

      std::vector<Ort::Value> inputs;
      inputs.reserve(input.tensors.size());
      std::vector<std::vector<float>> float_values;
      float_values.reserve(input.tensors.size());
      std::vector<std::vector<int64_t>> integer_values;
      integer_values.reserve(input.tensors.size());
      std::vector<std::vector<uint32_t>> unsigned_values;
      unsigned_values.reserve(input.tensors.size());
      for (const FoundationTensor& tensor : input.tensors)
      {
        if (tensor.dtype == FoundationTensorDType::FLOAT32)
        {
          float_values.push_back(std::get<std::vector<float>>(tensor.values));
          inputs.push_back(Ort::Value::CreateTensor<float>(model_.memoryInfo(), float_values.back().data(),
                                                           float_values.back().size(), tensor.shape.data(),
                                                           tensor.shape.size()));
        }
        else if (tensor.dtype == FoundationTensorDType::INT64)
        {
          integer_values.push_back(std::get<std::vector<int64_t>>(tensor.values));
          inputs.push_back(Ort::Value::CreateTensor<int64_t>(model_.memoryInfo(), integer_values.back().data(),
                                                              integer_values.back().size(), tensor.shape.data(),
                                                              tensor.shape.size()));
        }
        else
        {
          unsigned_values.push_back(std::get<std::vector<uint32_t>>(tensor.values));
          inputs.push_back(Ort::Value::CreateTensor<uint32_t>(model_.memoryInfo(), unsigned_values.back().data(),
                                                               unsigned_values.back().size(), tensor.shape.data(),
                                                               tensor.shape.size()));
        }
      }

      std::vector<const char*> input_names(input_names_.size());
      std::transform(input_names_.begin(), input_names_.end(), input_names.begin(),
                     [](const std::string& name) { return name.c_str(); });
      std::vector<const char*> output_names(output_names_.size());
      std::transform(output_names_.begin(), output_names_.end(), output_names.begin(),
                     [](const std::string& name) { return name.c_str(); });
      Ort::RunOptions run_options;
      std::vector<Ort::Value> outputs = const_cast<ONNXPredictorBase&>(model_).session().Run(
          run_options, input_names.data(), inputs.data(), inputs.size(), output_names.data(), output_names.size());

      FoundationPrediction prediction;
      const auto read_vector = [](const Ort::Value& value) {
        const auto info = value.GetTensorTypeAndShapeInfo();
        const size_t elements = info.GetElementCount();
        const float* data = value.GetTensorData<float>();
        return std::vector<float>(data, data + elements);
      };
      prediction.retention_times = read_vector(outputs[output_mapping_.retention_time]);
      prediction.collision_cross_sections = read_vector(outputs[output_mapping_.collision_cross_section]);
      const std::vector<float> ms2 = read_vector(outputs[output_mapping_.ms2]);
      const auto ms2_shape = outputs[output_mapping_.ms2].GetTensorTypeAndShapeInfo().GetShape();
      if (ms2_shape.size() < 2 || ms2_shape[0] != static_cast<int64_t>(batch_size))
      {
        throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                      "Foundation MS2 output must have shape [peptide_count, ...].",
                                      std::to_string(ms2_shape.size()));
      }
      const size_t fragment_count = std::accumulate(ms2_shape.begin() + 1, ms2_shape.end(), size_t{1},
                                                    [](size_t value, int64_t dimension) {
                                                      return dimension > 0 ? value * static_cast<size_t>(dimension) : 0;
                                                    });
      prediction.ms2_intensities.resize(batch_size);
      for (Size i = 0; i < batch_size; ++i)
      {
        prediction.ms2_intensities[i].assign(ms2.begin() + i * fragment_count,
                                             ms2.begin() + (i + 1) * fragment_count);
      }
      if (prediction.retention_times.size() != batch_size || prediction.collision_cross_sections.size() != batch_size)
      {
        throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                      "Foundation RT and CCS outputs must have one value per peptide.",
                                      std::to_string(batch_size));
      }
      return prediction;
    }
  } // namespace ML
} // namespace OpenMS
