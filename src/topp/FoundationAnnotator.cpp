// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include <OpenMS/APPLICATIONS/TOPPBase.h>

#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>
#include <OpenMS/METADATA/ProteinIdentification.h>
#include <OpenMS/ML/FoundationIdAnnotation.h>
#include <OpenMS/ML/FoundationONNXPredictor.h>
#include <OpenMS/ML/FoundationV3Layout.h>

using namespace OpenMS;
using namespace std;

/**
@page TOPP_FoundationAnnotator FoundationAnnotator

@brief Annotates peptide hits with retention time, CCS and MS2 predictions of a Redeem Foundation v3 ONNX model.

Each PeptideHit receives the meta values @p foundation_rt (the model's harmonized RT coordinate, not seconds),
@p foundation_ccs and, unless @p no_ms2 is set, @p foundation_ms2 (comma-separated intensities, fragment-position-major).
Charge is taken from the hit and precursor m/z from its PeptideIdentification. NCE and instrument are optional;
when not given they are passed to the model as absent. Hits with chemistry the Foundation featurizer does not
support are left unchanged and counted.

The target normalization and MS2 layout are read from the checkpoint sidecar given by @p model_metadata
(the Redeem checkpoint metadata.yaml, or an equivalent JSON file).

<B>The command line parameters of this tool are:</B>
@verbinclude TOPP_FoundationAnnotator.cli
<B>INI file documentation of this tool:</B>
@htmlinclude TOPP_FoundationAnnotator.html
*/

/// @cond TOPPCLASSES

class TOPPFoundationAnnotator : public TOPPBase
{
public:
  TOPPFoundationAnnotator() :
    TOPPBase("FoundationAnnotator", "Annotates peptide hits with Redeem Foundation RT, CCS and MS2 predictions")
  {
  }

protected:
  void registerOptionsAndFlags_() override
  {
    registerInputFile_("in", "<file>", "", "Input identifications");
    setValidFormats_("in", ListUtils::create<std::string>("idXML,idparquet"));
    registerOutputFile_("out", "<file>", "", "Output identifications with Foundation meta values");
    setValidFormats_("out", ListUtils::create<std::string>("idXML,idparquet"));
    registerInputFile_("model", "<file>", "", "Foundation v3 ONNX model");
    registerInputFile_("model_metadata", "<file>", "", "Checkpoint sidecar (metadata.yaml or JSON) with target_normalization and MS2 layout");
    registerDoubleOption_("nce", "<value>", -1.0, "Normalized collision energy; negative = absent", false);
    registerIntOption_("instrument_id", "<id>", -1, "Foundation instrument vocabulary id (index into the sidecar instrument_names); 0 is the learned unknown instrument, negative = absent (same as 0)", false);
    registerIntOption_("batch_size", "<n>", 64, "Peptides per ONNX call", false, true);
    setMinInt_("batch_size", 1);
    registerFlag_("no_ms2", "Do not store the foundation_ms2 meta value");
  }

  ExitCodes main_(int, const char**) override
  {
    const std::string in = getStringOption_("in"), out = getStringOption_("out");
    const ML::FoundationModelSidecar sidecar = ML::loadFoundationModelSidecar(getStringOption_("model_metadata"));
    const ML::FoundationONNXPredictor predictor(getStringOption_("model"), ML::FoundationV3::inputNames(),
                                                ML::FoundationV3::outputNames(), {}, getIntOption_("threads"));

    ML::FoundationAnnotationOptions options;
    if (getDoubleOption_("nce") >= 0) options.nce = getDoubleOption_("nce");
    if (getIntOption_("instrument_id") >= 0) options.instrument_id = static_cast<uint32_t>(getIntOption_("instrument_id"));
    options.annotate_ms2 = !getFlag_("no_ms2");
    options.batch_size = static_cast<Size>(getIntOption_("batch_size"));

    vector<ProteinIdentification> proteins;
    PeptideIdentificationList peptides;
    const FileTypes::Type in_type = FileHandler::getType(in);
    FileHandler().loadIdentifications(in, proteins, peptides, {FileTypes::IDXML, FileTypes::IDPARQUET});

    const ML::FoundationAnnotationStats stats = ML::annotateFoundationPredictions(predictor, sidecar, peptides, options);

    FileHandler().storeIdentifications(out, proteins, peptides, {in_type == FileTypes::IDPARQUET ? FileTypes::IDPARQUET : FileTypes::IDXML});
    OPENMS_LOG_INFO << "[FoundationAnnotator] Annotated " << stats.annotated << " peptide hits; skipped "
                    << stats.skipped_unsupported << " with unsupported chemistry." << endl;
    if (stats.skipped_unsupported > 0)
    {
      OPENMS_LOG_WARN << "Warning: " << stats.skipped_unsupported << " peptide hits were not annotated (unsupported Foundation chemistry)." << endl;
    }
    return EXECUTION_OK;
  }
};

int main(int argc, const char** argv)
{
  TOPPFoundationAnnotator tool;
  return tool.main(argc, argv);
}

/// @endcond
