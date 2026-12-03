// Copyright (c) 2002-present, OpenMS Team -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/ML/FoundationONNXPredictor.h>

#include <type_traits>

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

  OpenMS::ML::FoundationTensor collision_energy;
  collision_energy.shape = {2, 1};
  collision_energy.values = std::vector<float>{25.0F, 30.0F};
  TEST_EQUAL(collision_energy.dtype, OpenMS::ML::FoundationTensorDType::FLOAT32)
END_SECTION

END_TEST
