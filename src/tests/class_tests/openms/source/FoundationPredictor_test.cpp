// Copyright (c) 2002-present, OpenMS Team -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/ML/FoundationPredictor.h>

using namespace OpenMS;

class TestFoundationPredictor final : public ML::FoundationPredictor
{
public:
  const ML::FoundationModelMetadata& getModelMetadata() const override
  {
    return metadata_;
  }

  ML::FoundationPrediction predict(const ML::FoundationInput& input) const override
  {
    ML::FoundationPrediction prediction;
    prediction.retention_times.resize(input.peptides.size(), 1.0F);
    prediction.collision_cross_sections.resize(input.peptides.size(), 2.0F);
    prediction.ms2_intensities.resize(input.peptides.size());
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

  TEST_EQUAL(input.peptides.size(), 1)
  TEST_EQUAL(input.charges.size(), 1)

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

END_TEST
