# FASTA library serial spans

Date: 2026-12-30

## Codon observations

The four cold runs used AMD EPYC 9555 with 16 allowed threads. The stage CPU summary reports these serial or near-serial spans:

| Span | lowFAIMS | Exploris | Astral | diaPASEF | Cores | Code cause |
|---|---:|---:|---:|---:|---:|---|
| FASTA survey library | 1473 s | 1627 s | 1722 s | 1564 s | 10.7 to 11.9 | `Preparation::writeSurveyLibrary` predicts batches, then writes each completed chunk in pair order. `predictMS2` is the main work. |
| FASTA survey | 180 s | 250 s | 386 s | 1952 s | 3.2 to 6.4 | Survey search and model fitting in `FastaWorkflow` and `SurveyModel::learnedSurvey`. The diaPASEF value includes its large survey search workload. |
| FASTA final library | 70 s | 75 s | 65 s | 65 s | 1.3 to 1.4 | `Preparation::writeFinal` emits two Parquet libraries row by row. It must preserve pair order and byte output. |
| FASTA library | 45 s | 46 s | 45 s | 45 s | 1.0 to 1.3 | `FastaWorkflow::buildLibrary` finalization, cache keys, and library preparation around the final write. |
| FASTA prefilter | 36 s | 30 s | 35 s | 35 s | about 1.0 | `FastaWorkflow` visitor scans the survey library, counts fragments, selects panel pairs, and builds the keep mask. |
| FASTA | 15 s | 15 s | 15 s | 15 s | 1.0 | `Preparation::readFasta` digestion and candidate setup. |
| learned coefficients | about 50 s | about 50 s | about 50 s | about 50 s | 1.0 | `SurveyModel::learnedSurvey`, especially serial fold setup, `pairQ`, and deterministic logistic reductions. |

## Verification

The stage boundaries and causes above are verified from `mem.txt` stage CPU summaries, run logs, and source inspection. The survey-library span is not a single serial function. Its CPU average is 10.7 to 11.9 cores because `predictMS2` and fragment conversion are parallel, while Parquet emission and each batch boundary are ordered.

The final-library and prefilter spans are confirmed to use ordered visitors and ordered Parquet writers. Parallelizing their output directly would change row-group or row order and could change the required byte-identical Parquet files. No code change is made in this mapping step.

Perf report output from the Codon `perf.data` files was attempted with `--time` windows derived from `mem.txt`. The files have a zero data-size field and `perf report` rejects them as incomplete. The available completed report still identifies `MlasGemmFloatKernelAvx512F` as the dominant symbol. The stage-level mapping remains valid.
