// Copyright (c) 2002-present, OpenMS Team -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/ML/FoundationONNXPredictor.h>
#include <OpenMS/ML/FoundationV3Layout.h>

#include <type_traits>
#include <filesystem>
#include <fstream>

START_TEST(FoundationONNXPredictor, "$Id$")

START_SECTION(compile-gated ONNX implementation)
  TEST_TRUE((std::is_base_of_v<OpenMS::ML::FoundationPredictor, OpenMS::ML::FoundationONNXPredictor>))
  TEST_TRUE((std::is_constructible_v<OpenMS::ML::FoundationONNXPredictor,
                                     std::string,
                                     std::vector<std::string>,
                                     std::vector<std::string>,
                                     OpenMS::ML::FoundationOutputMapping,
                                     int>))
END_SECTION

START_SECTION(typed Foundation tensor contract)
  OpenMS::ML::FoundationTensor residue_ids;
  residue_ids.shape = {2, 3};
  residue_ids.dtype = OpenMS::ML::FoundationTensorDType::INT64;
  residue_ids.values = std::vector<int64_t>{1, 2, 3, 4, 5, 6};
  TEST_EQUAL(std::get<std::vector<int64_t>>(residue_ids.values).size(), 6)

  OpenMS::ML::FoundationTensor unsigned_ids;
  unsigned_ids.shape = {2, 3};
  unsigned_ids.dtype = OpenMS::ML::FoundationTensorDType::UINT32;
  unsigned_ids.values = std::vector<uint32_t>{1, 2, 3, 4, 5, 6};
  TEST_EQUAL(std::get<std::vector<uint32_t>>(unsigned_ids.values).size(), 6)

  OpenMS::ML::FoundationTensor collision_energy;
  collision_energy.shape = {2, 1};
  collision_energy.values = std::vector<float>{25.0F, 30.0F};
  TEST_EQUAL(collision_energy.dtype, OpenMS::ML::FoundationTensorDType::FLOAT32)
END_SECTION

START_SECTION(explicit FoundationTensorBatch adapter)
  OpenMS::ML::FoundationTensorBatch batch;
  batch.batch_size = 2;
  batch.max_sequence_len = 1;
  batch.max_atoms_per_residue = 1;
  batch.atom_feature_dim = 1;
  batch.atom_features = {1.0F, 2.0F};
  batch.adjacency = {0.0F, 0.0F};
  batch.atom_mask = {1.0F, 1.0F};
  batch.residue_ids = {1, 2};
  batch.residue_mask = {1.0F, 1.0F};
  for (int i = 0; i < 8; ++i)
  {
    OpenMS::ML::FoundationTensor tensor;
    tensor.shape = {2, 1};
    tensor.values = std::vector<float>{static_cast<float>(10 + i), static_cast<float>(11 + i)};
    batch.context_tensors.push_back(tensor);
  }
  const OpenMS::ML::FoundationInput input = batch.toFoundationInput();
  TEST_EQUAL(input.tensors.size(), 13)
  TEST_EQUAL(input.tensors[0].shape, std::vector<int64_t>({2, 1, 1, 1}))
  TEST_EQUAL(input.tensors[3].dtype, OpenMS::ML::FoundationTensorDType::UINT32)
  TEST_EQUAL(std::get<std::vector<uint32_t>>(input.tensors[3].values)[0], 1)
  TEST_EQUAL(std::get<std::vector<float>>(input.tensors[12].values)[0], 17.0F)

  batch.context_tensors.pop_back();
  TEST_EXCEPTION(OpenMS::Exception::IllegalArgument, batch.toFoundationInput())

  batch.context_tensors.push_back(input.tensors.back());
  batch.context_tensors.front().shape.front() = 1;
  TEST_EXCEPTION(OpenMS::Exception::IllegalArgument, batch.toFoundationInput())
END_SECTION

START_SECTION(AASequence bridge emits canonical chemistry tensors)
  const std::vector<OpenMS::AASequence> peptides = {OpenMS::AASequence::fromString("PEPTIDE")};
  const auto result = OpenMS::ML::foundationTensorBatchFromAASequences(peptides);
  TEST_TRUE(result.hasValue())
  const auto& batch = result.batch();
  TEST_EQUAL(batch.batch_size, 1)
  TEST_EQUAL(batch.max_sequence_len, OpenMS::ML::FoundationV3::MAX_SEQUENCE_LENGTH)
  TEST_EQUAL(batch.max_atoms_per_residue, OpenMS::ML::FoundationV3::MAX_ATOMS_PER_RESIDUE)
  TEST_EQUAL(batch.atom_feature_dim, OpenMS::ML::FoundationV3::ATOM_FEATURE_DIMENSION)
  TEST_EQUAL(batch.residue_ids[0], 13)
  TEST_EQUAL(batch.residue_ids[1], 4)
  TEST_EQUAL(batch.residue_mask[6], 1.0F)
  TEST_EQUAL(batch.residue_mask[7], 0.0F)

  const auto empty_result = OpenMS::ML::foundationTensorBatchFromAASequences({});
  TEST_FALSE(empty_result.hasValue())
  TEST_EQUAL(empty_result.error(), OpenMS::ML::FoundationTensorBridgeError::ExplicitContextTensorsRequired)
END_SECTION

START_SECTION(Foundation v3 parity cases preserve explicit context)
  std::ifstream cases(std::filesystem::path(__FILE__).parent_path().parent_path() / "data" / "foundation_v3_cases.tsv");
  TEST_TRUE(cases.good())
  std::string line;
  OpenMS::Size case_count = 0;
  bool saw_unknown_context = false;
  while (std::getline(cases, line))
  {
    if (line.empty() || line.front() == '#') continue;
    if (case_count++ == 0) continue;
    if (line.rfind("open_mass_and_unknown_context\t", 0) == 0)
    {
      saw_unknown_context = true;
      TEST_TRUE(line.find("\t0.0\t0.0\t0.0\t0.0\t0.0\t0.0\t0\t0.0") != std::string::npos)
    }
  }
  TEST_EQUAL(case_count, 5)
  TEST_TRUE(saw_unknown_context)
END_SECTION

END_TEST
