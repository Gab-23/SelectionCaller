# framework/ — the scripts the current selection framework actually runs

Collected 23/12/2026 from the cluster (`burners/` and the repo root), renamed `<omic>_<NN>_<name>`
where `NN` is the order of execution. **This folder is canonical** (Gab, 23/12): the cluster pulls and
runs from here; `burners/` is no longer the source of truth.

Everything is byte-identical to what produced the 22/12 results EXCEPT `atac_03`, `atac_04` and
`atac_05`, changed 23/12 to count fragments directly at 100 kb (below).

Everything runs from a project root (real or shadow) holding `data/feature_matrix/`, `resources/`,
`config/` and `analyses/v4/<COHORT>/<W>bp/`. Pilot env:
`.snakemake/conda/56a4e7b4dc24521ebcee3d03f716b893_/bin/python`.

`atac_09` (parametric NB on the GLM expectation) and `atac_11` (re-placement null) both produce calls
and are kept side by side on purpose — comparing them is how you see whether a call depends on the
background being right in absolute terms.

Three layers, three different nulls. `syn`, `cna_gain` and `cna_loss` share one core; ATAC adds its
own modules on top of that core; mutations use none of it. Closing that gap is the open work.

---

## shared/ — built once, used by every layer

| file | does | reads | writes |
|---|---|---|---|
| `shared_01_context_weighted_sites.py` | possible single-base substitutions per bin and per gene, weighted by trinucleotide context (96 classes); weights = cohort synonymous rate per context, `(obs+0.5)/possible` | genome, GTF, COSMIC events, backbone, feature matrix | `context_weighted_sites_pooled/` (`wsites_syn`, `wsites_mis`, `wsites_trunc`) |
| `shared_02_copy_neutral_syn_counts.py` | synonymous counts per bin with the copy-number dosage removed: in each bin only patients whose segment over the bin midpoint is copy-neutral are counted | COSMIC mutations, GDC segments | `copy_neutral_syn/` |
| `shared_04_pilot_omics_background.py` | v4 background pilot (XGBoost per omic, interleaved block CV, decoys/shadows). Not part of the call chain; the ATAC magnitude route (`atac_m1`–`m3`) feeds it | feature-matrix copy with the sc logFC | `bg_sc_*/` |
| `shared_03_core_group_test.py` | **two jobs.** (1) groups correlated predictors and finds the *core*: groups carrying signal in every layer (`syn`, `cna_gain`, `cna_loss`) → `core_group_threshold/groups.tsv`. (2) with `--step2_null`, fits the CNA breakpoint propensity and runs the patient-aware null (see `cna/`) | feature matrix, `shared_01`, `shared_02` | `core_group_threshold/`, `core_group_freq_*/seed_N/` |

Layer definitions in (1): `syn` = `mut_n_syn` per bin, offset = context-weighted synonymous sites,
bins with `cds_bp >= --min_exonic_bp`; `cna_gain` / `cna_loss` = patients with ≥1 **breakpoint** of a
gain/loss segment in the bin, offset = patients × mean array probes.

## atac/ — single-cell, BRCA

`01`–`06` build the per-pair events; `07`–`09` are the framework proper; `10` wraps `07`–`09`.

| file | does | reads | writes |
|---|---|---|---|
| `atac_01_cell_type_table.R` | per-cell-type counts and QC medians per sample | HTAN snATAC `.rds` | one TSV per sample |
| `atac_02_extract_barcodes.R` | barcodes per group; `epithelial` = the three benign duct populations (both label vocabularies harmonised), `tumor` = the Tumor cluster; strips the `<sample>_` prefix | `.rds`, `config/HTAN_BREAST_celltype_groups` | `barcodes/<sample>.{epithelial,tumor}.barcodes.txt`, `.groups.tsv` |
| `atac_03_pseudobulk_one.sh` | streams a fragments file, keeps barcodes of the group, assigns each fragment to its bin at `bin_size` (default 100000; crossing fragments counted in both bins, as `bedtools coverage -counts` does for bulk) | fragments, barcodes, 20 kb backbone | per-sample bin counts (`n_fragments`, `n_readpairs`) |
| `atac_04_build_matrices.py` | assembles the per-sample counts into epithelial / tumour matrices; `MIN_CELLS = 50` per sample **and** per group | `atac_03` output | `matrices/{epithelial,tumor}_counts_100kb_min50.tsv.gz` |
| `atac_05_counts_for_edger.py` | reshapes to `<sample>_T` / `<sample>_E` columns for the 14 samples with ≥50 of both, and reindexes onto the feature matrix's bins — this is where 27,165 comes from | `atac_04` output | `edger/{counts_100kb,library_sizes,samples,cna_freq}.tsv` |
| `atac_06_pair_events.R` | **the ATAC signal.** Also writes the PER-PAIR indicators (23/12) that `atac_11` re-places. edgeR per pair, mirroring the bulk `atac_pair_events.R`: TMM, per-column GC loess offset, trended dispersion from the 14 benign epithelial columns, GLM + LRT, BH within the pair, event at FDR < 0.05. `--correct yes` adds the CNA-predicted shift to the tumour offset so only what the TCGA CNA frequencies do not explain can produce an event | `atac_05` output, GC | `atac_pair_events/bin_events.tsv` (bin → how many of the 14 pairs opened / closed), `pair_events_{open,close}.tsv.gz` |
| `atac_07_layers_signal.py` | builds the two occurrence layers from `bin_events.tsv` (`--atac_source patients`), tunes ridge, tests held-out signal, and recomputes the core across all five layers | `bin_events.tsv`, feature matrix, `core_group_threshold/` | `atac_layers_signal/{atac_counts.tsv,coefficients_atac.tsv,signal.tsv}` |
| `atac_08_forward_modules.py` | per-layer forward selection on top of the core | `atac_07` output | `atac_layers_signal/forward/forward_final_sets.tsv` |
| `atac_09_selection_test.py` | **the calls.** Ridge Poisson GLM on core + that layer's modules, leave-one-chromosome-out, trained on bins outside driver windows, predicting all; `E = tested pieces × exp(eta)`; `O ~ NB(E, θ)` with θ by method of moments excluding the top 1% Poisson z; genes inherit their midpoint bin; BH per layer × direction | `atac_07`, `atac_08`, `step2_genes.tsv.gz` | `atac_layers_signal/selection/atac_test_{bins,genes}.tsv.gz`, `calibration.tsv` |
| `atac_11_pair_null.py` | **the re-placement null (23/12).** Each pair keeps its own event count and only the positions are randomised, drawn without replacement with probability ∝ `exp_<layer>` from `atac_09`. No model refitted. Reports two p-values: `p_empirical` (exceedance, floored at 1/(R+1)) and `p_excess` (Poisson-binomial tail from the analytic inclusion probabilities, no floor); the simulation validates the analytic form | `atac_06` per-pair files, `atac_09` bins, `step2_genes.tsv.gz` | `atac_layers_signal/null/{atac_null_bins.tsv.gz, atac_null_genes.tsv.gz, calibration.tsv}` |
| `atac_10_run_chain.sh` | builds the shadow root and runs `07` → `08` → `09`. Needed because the framework scripts predate the `{atacseq_mode}` token in the dataset name | — | — |

**Magnitude route** (`m1`–`m3`) — a *different* target, the mean logFC. It feeds the background pilot
only; it produces no calls and no layer. `m1_paired_contrast` = within-sample tumour-vs-benign
contrast over the 14 pairs; `m2_make_target` writes `binID`/`logFC` in the DAR format;
`m3_correct_and_swap` regresses out `ampl.frequency + del.frequency` and writes a feature-matrix copy
carrying the corrected logFC.

## cna/

| file | does |
|---|---|
| `cna_01_run_step2_null.sh` | calls `shared_03` with `--step2_null` (core-5) and `--step2_null_loss_extra` (the `cna_loss` modules; `cna_gain` took none), `--patient_null 100`, `--fix_large_events`, `--short_max_bp 3000000`, `--merge_gap 1000000`, `--length_weight inverse`, censoring and `--drop_driver_segments`. One run per seed; 20 seeds → 2000 replicates |
| `cna_02_focal_test.py` | pools the seeds. `p_excess = (1 + #reps ≥ obs) / (R+1)`, floor 1/2001; genes inherit their midpoint bin; BH per layer × direction → `focal_test_genes.tsv.gz` |

The null re-places each patient's merged events at random free positions drawn with the fitted
propensity `b(x) = probe_density(x) × exp(alpha + x·beta)` (arm and chromosome events held fixed).
`--length_weight inverse` (`w = min(1, 1/L_Mb)` per breakpoint) shapes **that propensity only** — the
tested statistic is an unweighted count of patients covering the bin.

## mut/ — v4 pilot, NOT the current framework

These produced the 25 mutation genes in the reading map. They do not use the core, the modules or any
shared background, which is why mutation calls are not comparable with the other two layers.

| file | does |
|---|---|
| `mut_01_gene_level_drivers_classes.py` | per gene and class (syn / missense / truncating): observed events on the canonical transcript, expected from the bin rate per site × the gene's sites, NB tail with θ by method of moments |
| `mut_02_combine_classes.py` | combines missense and truncating per gene — `fisher`, `minp`, `lrt` — and scores AP against IntOGen. The reading-map genes are BH on `p_fisher` at q < 0.05 |

## diagnostics/

| file | does |
|---|---|
| `diag_atac_basal_composition.py` | tests whether the ATAC calls are driven by the benign arm's basal-progenitor content (13–94% across pairs). Per-pair log2FC vs basal fraction, Spearman per bin, against bins changing equally often. Result 23/12: `atac_close` calls no worse than baseline (p 0.153); `atac_open` calls worse (p 0.020) |

---

## Known state

- Italian headers remain in `shared_01`, `mut_01`, `mut_02` (translation is a standing TODO, not done here).
- `atac_10_run_chain.sh` and `cna_01_run_step2_null.sh` carry hardcoded cluster paths and the
  pre-`{atacseq_mode}` dataset name.
- `shared_03_core_group_test.py` hardcodes that same old dataset name, which is why the shadow root exists.
- `burners/` on the cluster still holds the old copies. They are superseded; delete or ignore them.

## Changed 23/12/2026 — direct 100 kb binning

`atac_03` takes `bin_size` (default 100000) and streams fragments straight into 100 kb bins; `atac_04`
reads the 100 kb backbone and writes `*_100kb_min50`; `atac_05` lost its 20 kb → 100 kb groupby.

Two real effects, not just simplification: no fragment is double-counted at an internal 20 kb boundary,
and the bin set is exactly the 28,402 of the 100 kb backbone instead of the 28,534 that summing 20 kb
bins produced (132 of which are not in the 100 kb backbone, because blacklisting differs by resolution).
The cost is that going finer than 100 kb now requires re-streaming every fragments file.


## Added 23/12/2026 — the ATAC re-placement null

`atac_11_pair_null.py`. The GLM stops being a predicted count and becomes a placement preference: each
pair throws its own N_s events back onto the genome, drawn without replacement with probability ∝ the
propensity. Observed and null are then produced the same way, so a constant error in the background
cancels — which is what the parametric test cannot do.

Counting exceedances floors p at 1/(R+1) (5e-4 at R=2000) and ties every strong bin. Because events are
placed independently across pairs, the null count is a Poisson-binomial over the 14 pairs, so the tail
is computed exactly from the inclusion probabilities `pi[s,b] = 1 - exp(-lambda_s * u_b)`, with
`lambda_s` solved so `sum_b pi[s,b] = N_s`. The simulation's job is to **validate** that form: the log
reports `pi` analytic vs simulated and `p_empirical` vs `p_poisbinom` where both resolve.

Toy test (200 bins, 5 pairs, one bin planted as closed by every pair): `sum(pi)` matches `N_s` to 1e-15,
`r(pi analytic, pi simulated) = 0.997`, `r(log10 p_empirical, log10 p_poisbinom) = 0.998`, and the
planted bin is the only call — at `p = 1.2e-4`, below the empirical floor of 5e-4.

**It does not fix the lineage confound.** A bin genuinely hit by most pairs stays significant, and the
propensity has no predictor that knows a bin is basal-specific. That needs a basal-specificity
predictor or the luminal-only reference.

`atac_06_pair_events.R` gained one additive change to support this: it writes `pair_events_open.tsv.gz`
and `pair_events_close.tsv.gz`, the per-pair indicators it already computed. No test or threshold moved.
