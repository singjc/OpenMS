// Copyright (c) 2002-present, OpenMS Team -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/ML/FoundationPredictor.h>

#include <cmath>
#include <filesystem>

using namespace OpenMS;

namespace
{
  bool compareValues(const std::vector<float>& expected,
                     const std::vector<float>& actual,
                     float absolute_tolerance,
                     float relative_tolerance)
  {
    if (expected.size() != actual.size()) return false;
    for (Size i = 0; i < expected.size(); ++i)
    {
      const float delta = std::fabs(expected[i] - actual[i]);
      const float limit = absolute_tolerance + relative_tolerance * std::fabs(expected[i]);
      if (!std::isfinite(delta) || delta > limit) return false;
    }
    return true;
  }

  bool comparePrediction(const ML::FoundationPrediction& expected,
                         const ML::FoundationPrediction& actual,
                         float absolute_tolerance,
                         float relative_tolerance)
  {
    if (!compareValues(expected.retention_times, actual.retention_times, absolute_tolerance, relative_tolerance)) return false;
    if (!compareValues(expected.collision_cross_sections, actual.collision_cross_sections, absolute_tolerance, relative_tolerance)) return false;
    if (expected.ms2_intensities.size() != actual.ms2_intensities.size()) return false;
    for (Size i = 0; i < expected.ms2_intensities.size(); ++i)
    {
      if (!compareValues(expected.ms2_intensities[i], actual.ms2_intensities[i], absolute_tolerance, relative_tolerance)) return false;
    }
    return true;
  }
}

class TestFoundationPredictor final : public ML::FoundationPredictor
{
public:
  const ML::FoundationModelMetadata& getModelMetadata() const override
  {
    return metadata_;
  }

  ML::FoundationPrediction predict(const ML::FoundationInput& input) const override
  {
    const Size count = !input.tensors.empty() ? input.tensors.front().shape.front() : input.peptides.size();
    ML::FoundationPrediction prediction;
    prediction.retention_times.resize(count, 1.0F);
    prediction.collision_cross_sections.resize(count, 2.0F);
    prediction.ms2_intensities.resize(count);
    return prediction;
  }

private:
  ML::FoundationModelMetadata metadata_{"test-model", "test", true, true, true};
};

START_TEST(FoundationPredictor, "$Id$")

START_SECTION(Foundation data types)
  ML::FoundationInput input;
  input.peptides.push_back(AASequence::fromString("PEPTIDE"));
  input.charges.push_back(2);
  input.collision_energies.push_back(30.0F);
  input.instruments.emplace_back("test");
  input.tensors.push_back({{1, 2}, {1.0F, 2.0F}});

  TEST_EQUAL(input.peptides.size(), 1)
  TEST_EQUAL(input.charges.size(), 1)
  TEST_EQUAL(input.tensors.size(), 1)
  TEST_EQUAL(input.tensors[0].values.size(), 2)

  ML::FoundationPrediction prediction;
  prediction.retention_times.push_back(12.5F);
  prediction.collision_cross_sections.push_back(145.0F);
  prediction.ms2_intensities.push_back({1.0F, 2.0F});
  TEST_EQUAL(prediction.retention_times.size(), 1)
  TEST_EQUAL(prediction.ms2_intensities.front().size(), 2)
END_SECTION

START_SECTION(FoundationPredictor)
  TestFoundationPredictor predictor;
  TEST_EQUAL(predictor.getModelMetadata().name, "test-model")
  TEST_TRUE(predictor.getModelMetadata().predicts_ms2)

  ML::FoundationInput input;
  input.peptides.push_back(AASequence::fromString("PEPTIDE"));
  const ML::FoundationPrediction prediction = predictor.predict(input);
  TEST_EQUAL(prediction.retention_times.size(), 1)
  TEST_EQUAL(prediction.collision_cross_sections.size(), 1)
  TEST_EQUAL(prediction.ms2_intensities.size(), 1)
END_SECTION

START_SECTION(Foundation parity comparison)
  ML::FoundationPrediction expected;
  expected.retention_times = {10.0F};
  expected.collision_cross_sections = {200.0F};
  expected.ms2_intensities = {{0.1F, 0.2F, 0.3F}};
  ML::FoundationPrediction actual = expected;
  actual.retention_times[0] += 0.0001F;
  actual.collision_cross_sections[0] += 0.01F;
  TEST_TRUE(comparePrediction(expected, actual, 0.001F, 0.0001F))
  actual.ms2_intensities[0].pop_back();
  TEST_FALSE(comparePrediction(expected, actual, 0.001F, 0.0001F))
  const std::filesystem::path missing_artifact = "foundation-artifact-does-not-exist.onnx";
  TEST_FALSE(std::filesystem::is_regular_file(missing_artifact))
END_SECTION

END_TEST
