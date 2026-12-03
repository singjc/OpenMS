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

END_TEST
