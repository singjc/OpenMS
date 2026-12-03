// Copyright (c) 2002-present, OpenMS Team -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/ML/FoundationONNXPredictor.h>
#include <OpenMS/ML/FoundationIdAnnotation.h>
#include <OpenMS/ML/FoundationV3Layout.h>

#include <type_traits>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>
#include <OpenMS/CHEMISTRY/AASequence.h>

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

START_SECTION(AASequence bridge matches Redeem golden graph tensors)
  const auto data_dir = std::filesystem::path(__FILE__).parent_path().parent_path() / "data";
  auto split = [](const std::string& s, char d) { std::vector<std::string> out; std::string item; std::istringstream in(s); while (std::getline(in, item, d)) out.push_back(item); if (!s.empty() && s.back() == d) out.emplace_back(); return out; };
  // case_id -> tensor -> (size, sparse index->value)
  std::map<std::string, std::map<std::string, std::pair<size_t, std::map<size_t, double>>>> golden;
  {
    std::ifstream in(data_dir / "foundation_v3_golden_tensors.tsv");
    TEST_TRUE(in.good())
    std::string line; bool header = true;
    while (std::getline(in, line))
    {
      if (line.empty() || line.front() == '#') continue;
      if (header) { header = false; continue; }
      const auto f = split(line, '\t');
      auto& t = golden[f[0]][f[1]];
      t.first = std::stoul(f[2]);
      if (f.size() > 3 && !f[3].empty()) for (const auto& kv : split(f[3], ',')) { const auto eq = kv.find('='); t.second[std::stoul(kv.substr(0, eq))] = std::stod(kv.substr(eq + 1)); }
    }
  }
  std::ifstream cases(data_dir / "foundation_v3_cases.tsv");
  std::string line; bool header = true; OpenMS::Size compared = 0;
  while (std::getline(cases, line))
  {
    if (line.empty() || line.front() == '#') continue;
    if (header) { header = false; continue; }
    const auto f = split(line, '\t');
    // Translate the Redeem fixture modification encoding into an OpenMS peptide string.
    std::vector<std::string> suffix(f[1].size());
    std::string nterm;
    if (!f[2].empty()) for (const auto& m : split(f[2], ';'))
    {
      const auto p = split(m, ':');
      const std::string tag = p[1] == "UniMod" ? "(UniMod:" + p[2] + ")" : "[+" + p[2] + "]";
      if (p[0] == "N-term") nterm = "." + tag; else suffix[std::stoul(p[0])] += tag;
    }
    std::string seq = nterm;
    for (OpenMS::Size i = 0; i < f[1].size(); ++i) seq += f[1][i] + suffix[i];
    const auto result = OpenMS::ML::foundationTensorBatchFromAASequences({OpenMS::AASequence::fromString(seq)});
    TEST_TRUE(result.hasValue())
    if (!result.hasValue()) continue;
    const auto& b = result.batch();
    const auto& g = golden.at(f[0]);
    auto check = [&](const std::string& name, const auto& actual, double tol)
    {
      const auto& [size, nz] = g.at(name);
      TEST_EQUAL(actual.size(), size)
      OpenMS::Size mismatches = 0;
      for (size_t i = 0; i < std::min<size_t>(size, actual.size()); ++i)
      {
        const auto it = nz.find(i);
        const double expected = it == nz.end() ? 0.0 : it->second;
        if (std::abs(static_cast<double>(actual[i]) - expected) > tol)
        {
          if (mismatches++ < 10) std::cerr << "golden mismatch " << f[0] << " " << name << "[" << i << "] expected " << expected << " got " << actual[i] << "\n";
        }
      }
      TEST_EQUAL(mismatches, 0)
    };
    check("residue_ids", b.residue_ids, 0.0);
    check("residue_mask", b.residue_mask, 0.0);
    check("atom_mask", b.atom_mask, 0.0);
    check("adjacency", b.adjacency, 1e-6);
    check("atom_features", b.atom_features, 1e-6);
    ++compared;
  }
  TEST_EQUAL(compared, 4)
END_SECTION

START_SECTION(foundationContextTensors and denormalizeFoundationPrediction)
  using OpenMS::ML::FoundationV3::ContextField;
  OpenMS::ML::FoundationContext known;
  known.charge = 2; known.precursor_mz = 500.0; known.nce = 30.0; known.instrument_id = 3U;
  const auto t = OpenMS::ML::foundationContextTensors({known, OpenMS::ML::FoundationContext{}});
  TEST_EQUAL(t.size(), 8)
  const auto f = [&](ContextField c) { return std::get<std::vector<float>>(t[static_cast<OpenMS::Size>(c)].values); };
  const auto& ids = std::get<std::vector<uint32_t>>(t[static_cast<OpenMS::Size>(ContextField::InstrumentIds)].values);
  TEST_EQUAL(ids[0], 3) TEST_EQUAL(ids[1], 0)
  TEST_REAL_SIMILAR(f(ContextField::Charge)[0], 2.0) TEST_REAL_SIMILAR(f(ContextField::ChargePresent)[1], 0.0)
  TEST_REAL_SIMILAR(f(ContextField::PrecursorMz)[0], 500.0) TEST_REAL_SIMILAR(f(ContextField::NcePresent)[0], 1.0)
  TEST_REAL_SIMILAR(f(ContextField::InstrumentPresent)[0], 1.0) TEST_REAL_SIMILAR(f(ContextField::InstrumentPresent)[1], 0.0)
  TEST_EQUAL(t[0].shape.front(), 2)
  const auto names = OpenMS::ML::FoundationV3::inputNames();
  TEST_EQUAL(names.size(), 13) TEST_EQUAL(names[5], "instrument_ids") TEST_EQUAL(names[12], "instrument_present")
  TEST_EXCEPTION(OpenMS::Exception::IllegalArgument, OpenMS::ML::foundationContextTensors({}))
  OpenMS::ML::FoundationContext unknown_instrument; unknown_instrument.instrument_id = 0U;
  const auto t0 = OpenMS::ML::foundationContextTensors({unknown_instrument});
  TEST_REAL_SIMILAR(std::get<std::vector<float>>(t0[static_cast<OpenMS::Size>(ContextField::InstrumentPresent)].values)[0], 0.0)

  OpenMS::ML::FoundationPrediction p; p.retention_times = {-1.0F}; p.collision_cross_sections = {1.0F};
  OpenMS::ML::denormalizeFoundationPrediction(p, {50.0, 20.0, 400.0, 100.0});
  TEST_REAL_SIMILAR(p.retention_times[0], 30.0) TEST_REAL_SIMILAR(p.collision_cross_sections[0], 500.0)
END_SECTION

START_SECTION(loadFoundationModelSidecar fails closed)
  const auto dir = std::filesystem::temp_directory_path();
  { std::ofstream(dir / "fa_ok.yaml") << "model:\n  peptide:\n    ms2_fragment_channels: 8\n  rt_objective: Harmonized\ntarget_normalization:\n  rt:\n    mean: 50.0\n    standard_deviation: 20.0\n  ccs:\n    mean: 400.0 # comment\n    standard_deviation: 100.0\ninstrument_names:\n- unknown\n"; }
  const auto s = OpenMS::ML::loadFoundationModelSidecar((dir / "fa_ok.yaml").string());
  TEST_REAL_SIMILAR(s.normalization.rt_mean, 50.0) TEST_REAL_SIMILAR(s.normalization.ccs_standard_deviation, 100.0)
  TEST_EQUAL(s.ms2_fragment_channels, 8)
  { std::ofstream(dir / "fa_ok.json") << R"({"model":{"peptide":{"ms2_fragment_channels":8}},"target_normalization":{"rt":{"mean":1,"standard_deviation":2},"ccs":{"mean":3,"standard_deviation":4}}})"; }
  TEST_REAL_SIMILAR(OpenMS::ML::loadFoundationModelSidecar((dir / "fa_ok.json").string()).normalization.ccs_mean, 3.0)
  { std::ofstream(dir / "fa_bad.yaml") << "target_normalization:\n  rt:\n    mean: 50.0\n"; }
  TEST_EXCEPTION(OpenMS::Exception::ParseError, OpenMS::ML::loadFoundationModelSidecar((dir / "fa_bad.yaml").string()))
  TEST_EXCEPTION(OpenMS::Exception::FileNotFound, OpenMS::ML::loadFoundationModelSidecar((dir / "fa_missing.yaml").string()))
END_SECTION

START_SECTION(annotateFoundationPredictions)
  struct Mock : OpenMS::ML::FoundationPredictor
  {
    OpenMS::ML::FoundationModelMetadata m;
    const OpenMS::ML::FoundationModelMetadata& getModelMetadata() const override { return m; }
    OpenMS::ML::FoundationPrediction predict(const OpenMS::ML::FoundationInput& in) const override
    {
      const auto n = static_cast<OpenMS::Size>(in.tensors[0].shape[0]);
      OpenMS::ML::FoundationPrediction p;
      // charge tensor (index 6 = Charge in context order) echoed back as RT to check context wiring
      const auto& charge = std::get<std::vector<float>>(in.tensors[5 + static_cast<OpenMS::Size>(OpenMS::ML::FoundationV3::ContextField::Charge)].values);
      p.retention_times = charge;
      p.collision_cross_sections.assign(n, 1.0F);
      p.ms2_intensities.assign(n, std::vector<float>(63 * 2, 0.5F));
      return p;
    }
  } mock;
  OpenMS::ML::FoundationModelSidecar sidecar; sidecar.ms2_fragment_channels = 2;
  sidecar.normalization = {10.0, 1.0, 400.0, 100.0};
  OpenMS::PeptideIdentificationList ids(1);
  ids[0].setMZ(500.0);
  std::vector<OpenMS::PeptideHit> hits(3);
  hits[0].setSequence(OpenMS::AASequence::fromString("PEPTIDEK")); hits[0].setCharge(3);
  hits[1].setSequence(OpenMS::AASequence::fromString("PEPTIDEX")); hits[1].setCharge(2);
  hits[2].setSequence(OpenMS::AASequence::fromString("AC")); hits[2].setCharge(2);
  ids[0].setHits(hits);
  OpenMS::ML::FoundationAnnotationOptions options; options.batch_size = 1;
  const auto stats = OpenMS::ML::annotateFoundationPredictions(mock, sidecar, ids, options);
  TEST_EQUAL(stats.annotated, 2) TEST_EQUAL(stats.skipped_unsupported, 1)
  const auto& h = ids[0].getHits();
  TEST_REAL_SIMILAR(double(h[0].getMetaValue("foundation_rt")), 13.0)
  TEST_REAL_SIMILAR(double(h[0].getMetaValue("foundation_ccs")), 500.0)
  const std::string ms2 = h[0].getMetaValue("foundation_ms2").toString();
  TEST_EQUAL(std::count(ms2.begin(), ms2.end(), ','), 7 * 2 - 1)
  TEST_FALSE(h[1].metaValueExists("foundation_rt"))
  TEST_TRUE(h[2].metaValueExists("foundation_ms2"))
END_SECTION

// Opt-in: OPENMS_FOUNDATION_ONNX_MODEL=<foundation_v3_seed20261006.onnx>
//         OPENMS_FOUNDATION_PARITY_DIR=<parity/v3_seed20261006> (raw float32 native_rt, native_ccs, native_ms2 from Redeem)
START_SECTION(end-to-end AASequence -> ONNX -> decoded predictions match Redeem native)
  const char* model = std::getenv("OPENMS_FOUNDATION_ONNX_MODEL");
  const char* parity = std::getenv("OPENMS_FOUNDATION_PARITY_DIR");
  if (model == nullptr || parity == nullptr)
  {
    STATUS("skipped: set OPENMS_FOUNDATION_ONNX_MODEL and OPENMS_FOUNDATION_PARITY_DIR")
  }
  else
  {
    const auto read = [&](const std::string& name) {
      std::ifstream in(std::filesystem::path(parity) / name, std::ios::binary);
      std::vector<float> v((std::filesystem::file_size(std::filesystem::path(parity) / name)) / sizeof(float));
      in.read(reinterpret_cast<char*>(v.data()), static_cast<std::streamsize>(v.size() * sizeof(float)));
      return v;
    };
    // The parity case: PEPTIDEK, charge 2, precursor m/z 500, NCE 30, unknown instrument.
    auto batch = OpenMS::ML::foundationTensorBatchFromAASequences({OpenMS::AASequence::fromString("PEPTIDEK")}).batch();
    OpenMS::ML::FoundationContext context; context.charge = 2; context.precursor_mz = 500.0; context.nce = 30.0;
    batch.context_tensors = OpenMS::ML::foundationContextTensors({context});

    // Featurized graph inputs must equal the tensors Redeem fed to its native model.
    const auto close = [](const std::vector<float>& a, const std::vector<float>& b, double tol) {
      if (a.size() != b.size()) return false;
      for (OpenMS::Size i = 0; i < a.size(); ++i) if (std::abs(a[i] - b[i]) > tol) return false;
      return true;
    };
    TEST_TRUE(close(batch.atom_features, read("atom_features"), 1e-6))
    TEST_TRUE(close(batch.adjacency, read("adjacency"), 1e-6))
    TEST_TRUE(close(batch.atom_mask, read("atom_mask"), 0.0))

    OpenMS::ML::FoundationONNXPredictor predictor(model, OpenMS::ML::FoundationV3::inputNames(), OpenMS::ML::FoundationV3::outputNames());
    auto prediction = predictor.predict(batch.toFoundationInput());
    // target_normalization of checkpoint student_compact_v3_seed20261006 (metadata.yaml).
    OpenMS::ML::denormalizeFoundationPrediction(prediction, {51.75197348460411, 22.014160822645533, 458.4474824107793, 105.58183846308388});
    TOLERANCE_ABSOLUTE(1e-3)
    TEST_REAL_SIMILAR(prediction.retention_times[0], read("native_rt")[0])
    TEST_REAL_SIMILAR(prediction.collision_cross_sections[0], read("native_ccs")[0])
    TEST_EQUAL(prediction.ms2_intensities.size(), 1)
    TEST_TRUE(close(prediction.ms2_intensities[0], read("native_ms2"), 1e-4))
  }
END_SECTION

// Opt-in: OPENMS_FOUNDATION_ONNX_MODEL as above and OPENMS_FOUNDATION_EXPECTED_DIR=<redeem-artifacts/expected>
// (expected.tsv plus per-case raw input tensors and 63x8 ms2 written by Redeem for foundation_v3_cases.tsv).
START_SECTION(end-to-end all Foundation v3 fixture cases match Redeem expected outputs)
  const char* model = std::getenv("OPENMS_FOUNDATION_ONNX_MODEL");
  const char* expected_dir = std::getenv("OPENMS_FOUNDATION_EXPECTED_DIR");
  if (model == nullptr || expected_dir == nullptr)
  {
    STATUS("skipped: set OPENMS_FOUNDATION_ONNX_MODEL and OPENMS_FOUNDATION_EXPECTED_DIR")
  }
  else
  {
    namespace fs = std::filesystem;
    auto split = [](const std::string& s, char d) { std::vector<std::string> out; std::string item; std::istringstream in(s); while (std::getline(in, item, d)) out.push_back(item); if (!s.empty() && s.back() == d) out.emplace_back(); return out; };
    const auto raw = [](const fs::path& p) {
      std::ifstream in(p, std::ios::binary);
      std::vector<char> b(fs::file_size(p));
      in.read(b.data(), static_cast<std::streamsize>(b.size()));
      return b;
    };
    std::map<std::string, std::pair<double, double>> expected;
    {
      std::ifstream in(fs::path(expected_dir) / "expected.tsv");
      std::string line; std::getline(in, line);
      while (std::getline(in, line)) { const auto f = split(line, '\t'); if (f.size() > 2) expected[f[0]] = {std::stod(f[1]), std::stod(f[2])}; }
    }
    TEST_EQUAL(expected.size(), 4)
    OpenMS::ML::FoundationONNXPredictor predictor(model, OpenMS::ML::FoundationV3::inputNames(), OpenMS::ML::FoundationV3::outputNames());
    const OpenMS::ML::FoundationTargetNormalization normalization{51.75197348460411, 22.014160822645533, 458.4474824107793, 105.58183846308388};
    std::ifstream cases(fs::path(__FILE__).parent_path().parent_path() / "data" / "foundation_v3_cases.tsv");
    std::string line; bool header = true; OpenMS::Size compared = 0;
    while (std::getline(cases, line))
    {
      if (line.empty() || line.front() == '#') continue;
      if (header) { header = false; continue; }
      const auto f = split(line, '\t');
      std::vector<std::string> suffix(f[1].size());
      std::string nterm;
      if (!f[2].empty()) for (const auto& m : split(f[2], ';'))
      {
        const auto p = split(m, ':');
        const std::string tag = p[1] == "UniMod" ? "(UniMod:" + p[2] + ")" : "[+" + p[2] + "]";
        if (p[0] == "N-term") nterm = "." + tag; else suffix[std::stoul(p[0])] += tag;
      }
      std::string seq = nterm;
      for (OpenMS::Size i = 0; i < f[1].size(); ++i) seq += f[1][i] + suffix[i];
      OpenMS::ML::FoundationContext context;
      if (std::stod(f[4]) > 0) context.charge = std::stod(f[3]);
      if (std::stod(f[6]) > 0) context.precursor_mz = std::stod(f[5]);
      if (std::stod(f[8]) > 0) context.nce = std::stod(f[7]);
      context.instrument_id = static_cast<uint32_t>(std::stoul(f[9]));
      auto batch = OpenMS::ML::foundationTensorBatchFromAASequences({OpenMS::AASequence::fromString(seq)}).batch();
      batch.context_tensors = OpenMS::ML::foundationContextTensors({context});
      const auto input = batch.toFoundationInput();
      const auto names = OpenMS::ML::FoundationV3::inputNames();
      const fs::path case_dir = fs::path(expected_dir) / f[0];
      // Inputs must be bit-identical to the tensors Redeem fed to the model.
      for (OpenMS::Size i = 0; i < names.size(); ++i)
      {
        const auto bytes = raw(case_dir / names[i]);
        const bool same = std::visit([&](const auto& v) {
          return bytes.size() == v.size() * sizeof(v[0]) && std::memcmp(bytes.data(), v.data(), bytes.size()) == 0;
        }, input.tensors[i].values);
        if (!same) std::cerr << "input mismatch " << f[0] << " " << names[i] << "\n";
        TEST_TRUE(same)
      }
      auto prediction = predictor.predict(input);
      OpenMS::ML::denormalizeFoundationPrediction(prediction, normalization);
      TOLERANCE_ABSOLUTE(1e-3)
      TEST_REAL_SIMILAR(prediction.retention_times[0], expected.at(f[0]).first)
      TEST_REAL_SIMILAR(prediction.collision_cross_sections[0], expected.at(f[0]).second)
      const auto ms2_bytes = raw(case_dir / "ms2");
      std::vector<float> ms2(ms2_bytes.size() / sizeof(float));
      std::memcpy(ms2.data(), ms2_bytes.data(), ms2_bytes.size());
      TEST_EQUAL(prediction.ms2_intensities[0].size(), ms2.size())
      double worst = 0.0;
      for (OpenMS::Size i = 0; i < std::min(ms2.size(), prediction.ms2_intensities[0].size()); ++i) worst = std::max(worst, double(std::abs(ms2[i] - prediction.ms2_intensities[0][i])));
      TEST_TRUE(worst <= 1e-4)
      ++compared;
    }
    TEST_EQUAL(compared, 4)
  }
END_SECTION

END_TEST
