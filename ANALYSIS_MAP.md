# Analysis and output map

| Analysis / manuscript material | Command | Inputs in data release | Output / scope |
|---|---|---|---|
| Input construction; sample/clinical mappings; Table S1 | `prepare_counts.py`, `prepare_cohort.py`, `export_tables.py` | GEO matrices, annotations, 67 specimen summaries, S1 cell table | Baseline/post JSON, cohort, clinical rows, direct counts |
| Baseline model and two kernels | `build_native.py`, `run_native.py --analysis baseline/auxiliary` | Respective PLAN.json | Four chains; early and final kernels remain distinct |
| Main 16-state analysis; Figures 2–4, Table 1, Table S5, Figures S1–S2 | `run_native.py --analysis main`, `reproduce_scores.py` | Main omega states and four-chain draws | Exact-fraction changes, equal-state mixture, components |
| Four-chain diagnostics | `recompute_diagnostics.py` | Native parts, cohort, center, state inputs | R-hat, bulk/tail ESS, events, BFMI, explicit failures |
| Fixed reference | `reproduce_fixed_reference.py` | Main draws and exact rational references | Fixed-reference scores and limiting components |
| Supplementary PPC | `recompute_ppc.py` | Selected baseline states, main draws, fixed PPC seeds | 512 replicates, observed statistics and undefined cases |
| COPY, T0, T1 | `run_native.py`, `reproduce_scores.py`, `recompute_diagnostics.py` | Separate sensitivity job files / seeds / raw draws | Per-state and complete mixtures where present; short T1 remains incomplete |
| MultiNicheNet; Figure 2c, Table S3 | `run_multinichenet.py` | Ten public matrices, cell labels, mapping, official NicheNet priors | Expression, differential expression, activities, ranking and axis results |
| Direct-count comparison | `export_tables.py` | Cohort counts and PROGENy weights | Direct counts, Pearson and rank correlation |
| 400 conditional evaluations; Table 2, Figure 5, Tables S7–S8 | `prepare_simulation.py`, `evaluate_simulation.py`, `verify_summaries.py` | Fixed bank, C1/Z0 seeds, recorded summaries | Regeneration, gated evaluation and 400-dataset metrics |
| Endpoint/oracle checks | `audit_endpoints.py`; `oracle_summary` in source | Complete fitted example arrays for replay; recorded examples distributed | Endpoint events, subset interval checks; incomplete oracle outcomes retained |
| Low-coverage checks | `audit_low_coverage.py`; `replay` in source | 241 recorded input/truth/summary sets; full compact draws needed for replay | Descriptive features/associations; original selected-case replay records retained |
| Source tables, Table 1 and diagnostic/PPC tables | `export_tables.py` | Recorded exact tables, diagnoses, clinical cell table | Current flat CSV tables without manuscript generation |
| English Figures 1–4, S1–S3 and Figure 5 | `render_figures.py`, `render_figure5.py` | Scientific source tables | PDF, SVG, PNG; no executable code inside data archives |
