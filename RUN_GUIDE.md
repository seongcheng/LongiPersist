# Run guide

Run commands from the code directory. Use fresh output directories; commands reject existing results. The default data location is `../LongiPersist_data`. Alternatively set `LONGIPERSIST_DATA_DIR` to an explicit data-release directory. Local logs, caches, temporary files and compiled executables are not release inputs.

## Prepare and check inputs

```sh
python tools/verify_release.py
python tools/check_public_inputs.py
python tools/check_model_math.py
python tools/prepare_cohort.py --output local_outputs/cohort
python tools/prepare_counts.py --geo-root ../LongiPersist_data/resources/geo --sample P04_M1-1 --output local_outputs/counts_P04
```

Omitting `--sample` requests all 67 specimens and requires all original GEO matrices, feature and barcode files. Cohort construction uses the distributed 67 summaries and does not need to reprocess those matrices. The raw annotation and specimen identifiers are public GEO identifiers.

## Compile and fit

Install CmdStan 2.39.0 separately. Substitute its directory for `CMDSTAN_DIR`:

```sh
python tools/build_native.py --target main --cmdstan CMDSTAN_DIR --output local_outputs/native
python tools/build_native.py --target pilot --cmdstan CMDSTAN_DIR --output local_outputs/native
python tools/build_native.py --target auxiliary --cmdstan CMDSTAN_DIR --output local_outputs/native
python tools/run_native.py --analysis main --outer 1 --chain 1 --check
python tools/run_native.py --analysis main --outer 1 --chain 1 --output local_outputs/main/post_o1_c1
```

The main producer combines `src/baseline_kernel` baseline sampling and `src/main` conditional sampling. The pilot producer uses the same baseline kernel and the shorter conditional profile. The auxiliary producer uses the distinct early joint kernel. `--analysis auxiliary` selects that kernel; `baseline` selects the published long baseline profile. `COPY`, `T0`, `T1-short` use the pilot; `main` and `T1-long` use the main producer.

Repeat main fitting for outer states 1–16 and chains 1–4, giving each job its own output directory. The frozen files specify seeds, initialization, warmup, saved iterations, thinning and diagnostic thresholds. `PLAN.json` and `omega_1.json` … `omega_16.json` are required native filenames. Do not rename these files or mix states between analyses.

## Summaries and diagnostics

```sh
python tools/reproduce_scores.py --analysis main --output local_outputs/main_scores
python tools/reproduce_scores.py --analysis T1-long --output local_outputs/T1_scores
python tools/recompute_diagnostics.py --analysis main --outer 1 --output local_outputs/main_diag1
python tools/recompute_diagnostics.py --analysis baseline --targets scores --output local_outputs/baseline_score_diag
python tools/recompute_ppc.py --output local_outputs/ppc
python tools/reproduce_fixed_reference.py --method fixed_selected16 --output local_outputs/fixed16
python tools/export_tables.py --output local_outputs/tables
```

Score reproduction uses archived draws unless `--draws-root local_outputs/main` is supplied. Diagnostic `--draws-root` accepts flat part files for the chosen state; omit it to check archived draws. Full baseline diagnostics (`--targets all`) are much larger than score-target checks. Score-target diagnostics are explicitly partial and cannot certify a full analysis. Full-transition BFMI is unavailable from thinned baseline draws; retained lag-4 BFMI is separately labelled. The short T1 archive is incomplete and the full-mixture command fails rather than silently dropping states.

## Conditional simulations and diagnostic examples

```sh
python tools/prepare_simulation.py --case C1 --replicate 1 --output local_outputs/C1_001
python tools/prepare_simulation.py --case Z0 --replicate 1 --output local_outputs/Z0_001
python tools/verify_summaries.py --output local_outputs/simulation400.json
python tools/audit_low_coverage.py --output local_outputs/coverage241
```

`prepare_simulation.py` preserves the recorded generator and chain seeds. Fit its jobs with `run_native.py --jobfile local_outputs/C1_001/omega_1.json --job post_o1_c1 --producer local_outputs/native/producer_main --output local_outputs/C1_draws/post_o1_c1`, repeating for all required states/chains. Then run:

```sh
python tools/evaluate_simulation.py --input local_outputs/C1_001 --draws local_outputs/C1_draws --output local_outputs/C1_evaluated
```

This recomputes all 1,571 conditional targets, enforces the recorded R-hat/ESS/divergence/depth gates, and forms the mixture only after all states pass. Truth is not read during fitting. Complete refitting of 400 datasets is not implicit in summary verification.

For endpoint or low-coverage replay, place each evaluation directory at `FITTED_REPLICATE_ROOT/C1/rNNNN` or `FITTED_REPLICATE_ROOT/Z0/rNNNN` and copy the corresponding `TRUTH.json` from the preparation directory into it. Keep its matching summary, 16 state inputs, diagnostics and 64 compact arrays together.

`audit_endpoints.py --replicates FITTED_REPLICATE_ROOT --dataset C1/r0001 --output local_outputs/endpoint` requires these complete fitted inputs. The distributed 400-summary archive does not contain all full parameter or compact chains. Their absence is an explicit limitation; stored selected endpoint and low-coverage results remain under `analysis/endpoint` and `analysis/coverage`. The corresponding replay and oracle-summary calculations are in `src/coverage/audit.py` and `src/endpoint/analysis.py`.

## MultiNicheNet

```sh
python tools/fetch_resources.py --check
python tools/run_multinichenet.py --mode startup --rlib R_LIBRARY --output local_outputs/mnn_startup
python tools/run_multinichenet.py --mode accept --rlib R_LIBRARY --output local_outputs/mnn_fixture
python tools/run_multinichenet.py --mode real --rlib R_LIBRARY --output local_outputs/mnn
```

Use the documented arguments in `python tools/fetch_resources.py --help` to download missing priors. The ordinary R source retains the formal version-2 calculation. The Python producer retains the original cell selection and sparse counts. Binary input/output is spooled to temporary ordinary files. The small acceptance fixtures exercise numerical library interfaces; they are not the full real-data analysis. The frozen R packages require host CPU information that some restricted execution environments do not expose.

## English figures

In the separate figure environment:

```sh
python tools/render_figures.py --figure 1 --output local_outputs/figure1
python tools/render_figure5.py --output local_outputs/figure5
```

Figure choices are `1`, `2`, `3`, `4`, `S1`, `S2`, `S3`; Figure 5 has its own command. Executable plot code is ordinary source under `src/plotting`; archives supply scientific data only. Source-table values and geometry are preserved.

## Seed locations and integrity

- Baseline and auxiliary: `analysis/baseline/PLAN.json`, `analysis/auxiliary/PLAN.json`, job seed fields.
- Main: `analysis/main/omega_N.json`, with selected baseline chain/index in the same file.
- COPY/T0/T1 short: `analysis/sensitivity/<case>/omega_N.json` and `SEEDS.json`.
- T1 long: `analysis/t1_long/omega_N.json`; state 6 is in `analysis/t1_long_state6`.
- Simulations: per-replicate `SEEDS.json` in `simulation/B_SOURCE_DATA_REPRODUCIBILITY.zip`; generator formula in `src/simulation/science.py`.
- PPC: `analysis/sensitivity/SEEDS.json`.

`data_sha256` hashes scientific model-input serialization. Native `payload_sha256` hashes numerical draw bytes. `PUBLIC_MANIFEST.json`, `DATA_MANIFEST.json` and ZIP member manifests hash the current distributed files. These serve different purposes and must not be substituted for one another. No historical-hash translation is performed.
