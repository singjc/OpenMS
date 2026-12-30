# Run-stage memory attribution

## Scope

This report uses the 20 to 45 million window runs on Codon. The earlier local report used 577 thousand windows and did not represent the peak.

The run stage has these large resident objects. The sizes below are per window unless stated otherwise.

| Object | Element size | Lifetime | Approximate size at 35 M windows |
|---|---:|---|---:|
| `RunResult::windows` (`RunWindow`) | about 88 bytes | Search through final report | about 2.9 GB |
| `boundary` | 5 x 4 bytes | Extraction through feature fill | 0.7 GB |
| `evidence_block` | 12 x 4 bytes | Extraction through feature fill | 1.7 GB |
| `mf_block` | 9 x 4 bytes | Extraction through feature fill | 1.3 GB |
| `interference` | 4 x 4 bytes | Extraction through feature fill | 0.5 GB |
| `claim_block` | 4 x 4 bytes when enabled | Extraction through feature fill | 0.5 GB |
| `core_areas` | 12 x 8 bytes | Extraction through feature fill | 3.1 GB |
| `grid_evidence` | 6 x 4 bytes | Extraction through feature fill | 0.8 GB |
| `byions` | 2 x 2 bytes | Extraction through feature fill | 0.1 GB |
| `result.features` before siblings | 51 x 4 bytes | Feature fill and scorer | 6.7 GB |
| scorer metadata | 4-byte and 1-byte columns | Scorer and rescoring | several GB at 35 M windows |

Their combined storage is about 8.7 GB at 35 M windows before allocator overhead. The feature table adds about 6.7 GB. This explains why extraction and feature fill form the large transient after the workflow knows the search population.

The extraction collectors are group-local. The trace tensor budget limits each group to `trace_tensor_gb / parallel`. The completed per-window arrays remain until feature fill. The workflow releases the extraction state immediately after the feature table is complete, before scorer setup.

## RSS interpretation

Codon `mem.txt` samples RSS every 5 seconds. `stagecpu.py` reports the peak for each log stage. The p3pr1 layout runs one sample at a time with 16 threads, so its extraction transient is the per-run peak. The p3sgbm layout runs two samples at once and approximately adds two extraction transients.

The observed benchmark context is:

| Set | Windows per run | Run-stage peak with two runs |
|---|---:|---:|
| Exploris | about 20 M | 40 GB |
| Astral | about 30 M | 66 GB |
| lowFAIMS | 35.0 M in the probe | 74 GB |
| diaPASEF | about 45 M | 126 GB |

The spectrum cache is a separate step. It leaves a 9 to 13 GB floor between runs. The extraction arrays scale linearly with the window count, while collector peaks also depend on the admitted group parallelism.

## Implemented lifetime cuts

The scorer dense precursor and pair maps are only needed while building scorer input. The workflow frees them before seed construction. The `best_of`, `anchor_window`, and `negative_rows` seed-selection objects are only needed while building seeds. The workflow frees them before the first scorer call. These cuts preserve values and output order.

The existing extraction release occurs after feature fill. It frees the per-window extraction arrays before scorer input construction. No output table or score calculation changes.
