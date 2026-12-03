// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include <OpenMS/ML/FoundationIdAnnotation.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/LogStream.h>

#include <nlohmann/json.hpp>

#include <cmath>
#include <fstream>
#include <map>
#include <sstream>

namespace OpenMS
{
  namespace ML
  {
    namespace
    {
      /// Flatten a block-style YAML mapping into dotted keys ("a.b.c" -> scalar). Lists and flow syntax are ignored.
      std::map<std::string, std::string> flattenYaml(std::istream& in)
      {
        std::map<std::string, std::string> out;
        std::vector<std::pair<Size, std::string>> stack; // (indent, key)
        std::string line;
        while (std::getline(in, line))
        {
          const auto hash = line.find(" #");
          if (hash != std::string::npos) line.erase(hash);
          const Size indent = line.find_first_not_of(' ');
          if (indent == std::string::npos || line[indent] == '#' || line[indent] == '-') continue;
          const auto colon = line.find(':', indent);
          if (colon == std::string::npos) continue;
          const std::string key = line.substr(indent, colon - indent);
          std::string value = line.substr(colon + 1);
          value.erase(0, value.find_first_not_of(" \t"));
          value.erase(value.find_last_not_of(" \t\r") + 1);
          while (!stack.empty() && stack.back().first >= indent) stack.pop_back();
          std::string path;
          for (const auto& [i, k] : stack) path += k + ".";
          path += key;
          if (value.empty()) stack.emplace_back(indent, key);
          else out[path] = value;
        }
        return out;
      }

      void flattenJson(const nlohmann::json& j, const std::string& prefix, std::map<std::string, std::string>& out)
      {
        if (j.is_object())
        {
          for (const auto& [k, v] : j.items()) flattenJson(v, prefix.empty() ? k : prefix + "." + k, out);
        }
        else if (j.is_number()) out[prefix] = j.dump();
        else if (j.is_string()) out[prefix] = j.get<std::string>();
      }
    }

    FoundationModelSidecar loadFoundationModelSidecar(const std::string& path)
    {
      std::ifstream in(path);
      if (!in) throw Exception::FileNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path);
      std::stringstream buffer;
      buffer << in.rdbuf();
      const std::string text = buffer.str();
      std::map<std::string, std::string> kv;
      const Size first = text.find_first_not_of(" \t\r\n");
      if (first != std::string::npos && text[first] == '{')
      {
        try { flattenJson(nlohmann::json::parse(text), "", kv); }
        catch (const nlohmann::json::exception& e)
        {
          throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path, e.what());
        }
      }
      else
      {
        std::istringstream yaml(text);
        kv = flattenYaml(yaml);
      }
      const auto number = [&](const std::string& key) {
        const auto it = kv.find(key);
        double value = 0.0;
        try { if (it != kv.end()) value = std::stod(it->second); }
        catch (const std::exception&) { value = std::nan(""); }
        if (it == kv.end() || !std::isfinite(value))
        {
          throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path,
                                      "Foundation model sidecar is missing numeric key '" + key + "'");
        }
        return value;
      };
      FoundationModelSidecar s;
      s.normalization.rt_mean = number("target_normalization.rt.mean");
      s.normalization.rt_standard_deviation = number("target_normalization.rt.standard_deviation");
      s.normalization.ccs_mean = number("target_normalization.ccs.mean");
      s.normalization.ccs_standard_deviation = number("target_normalization.ccs.standard_deviation");
      s.ms2_fragment_channels = static_cast<Size>(number("model.peptide.ms2_fragment_channels"));
      if (s.normalization.rt_standard_deviation <= 0 || s.normalization.ccs_standard_deviation <= 0 || s.ms2_fragment_channels == 0)
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path,
                                    "Foundation model sidecar has non-positive standard deviation or MS2 channel count");
      }
      return s;
    }

    FoundationAnnotationStats annotateFoundationPredictions(const FoundationPredictor& predictor,
                                                            const FoundationModelSidecar& sidecar,
                                                            PeptideIdentificationList& peptides,
                                                            const FoundationAnnotationOptions& options)
    {
      FoundationAnnotationStats stats;
      struct Pending { PeptideHit* hit; Size length; FoundationContext context; };
      std::vector<Pending> pending;
      std::vector<AASequence> sequences;
      const auto flush = [&]() {
        if (pending.empty()) return;
        const auto bridge = foundationTensorBatchFromAASequences(sequences);
        FoundationTensorBatch batch = bridge.batch();
        std::vector<FoundationContext> contexts;
        for (const Pending& p : pending) contexts.push_back(p.context);
        batch.context_tensors = foundationContextTensors(contexts);
        FoundationPrediction prediction = predictor.predict(batch.toFoundationInput());
        denormalizeFoundationPrediction(prediction, sidecar.normalization);
        for (Size i = 0; i < pending.size(); ++i)
        {
          PeptideHit& hit = *pending[i].hit;
          hit.setMetaValue("foundation_rt", static_cast<double>(prediction.retention_times[i]));
          hit.setMetaValue("foundation_ccs", static_cast<double>(prediction.collision_cross_sections[i]));
          if (options.annotate_ms2)
          {
            const auto& ms2 = prediction.ms2_intensities[i];
            const Size n = std::min(ms2.size(), (pending[i].length - 1) * sidecar.ms2_fragment_channels);
            std::ostringstream out;
            for (Size k = 0; k < n; ++k) out << (k ? "," : "") << ms2[k];
            hit.setMetaValue("foundation_ms2", out.str());
          }
          ++stats.annotated;
        }
        pending.clear();
        sequences.clear();
      };

      for (PeptideIdentification& id : peptides)
      {
        for (PeptideHit& hit : id.getHits())
        {
          const AASequence& seq = hit.getSequence();
          // Validate chemistry on its own so one unsupported hit does not fail a whole batch.
          bool supported = seq.size() >= 2;
          if (supported)
          {
            try { supported = foundationTensorBatchFromAASequences({seq}).hasValue(); }
            catch (const Exception::BaseException&) { supported = false; }
          }
          if (!supported)
          {
            ++stats.skipped_unsupported;
            continue;
          }
          FoundationContext context;
          if (hit.getCharge() != 0) context.charge = hit.getCharge();
          if (id.hasMZ()) context.precursor_mz = id.getMZ();
          context.nce = options.nce;
          context.instrument_id = options.instrument_id;
          pending.push_back({&hit, seq.size(), context});
          sequences.push_back(seq);
          if (pending.size() >= std::max<Size>(options.batch_size, 1)) flush();
        }
      }
      flush();
      return stats;
    }
  } // namespace ML
} // namespace OpenMS
