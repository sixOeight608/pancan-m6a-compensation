# m6a-compensation-pancancer

**Code and machine-readable results for the review article:**
*"Crosstalk between promoter DNA hypermethylation and RNA m6A modification in cancer: mechanisms and a pre-registered pan-cancer atlas analysis"*（论文标题以最终稿为准；DOI 待分配：[article DOI to be assigned]）

This repository accompanies the review's pre-registered empirical component: a systematic test of the "m6A compensation for DNA-methylation-driven repression" hypothesis across all 33 TCGA cancer types, including data freezing (149 registered input files with SHA-256 hashes), a pre-specified sensitivity grid (S1–S10), orthogonal validation in seven GEO MeRIP-seq/m6A-seq cohorts, and a post-hoc decomposition analysis (Appendix C amendment #5).

> **Repository name pending owner confirmation**: `m6a-compensation-pancancer`（待用户确认）.

## Repository layout

```
code/              All analysis scripts (35 files)
  pancan_*.py      26 scripts of the 33-cancer pipeline (entry point: pancan_run_all.py)
  stats_utils.py, analysis_utils.py   Self-contained statistics utilities (no scipy needed)
  02_preprocess.py … 07_candidates.py Stage-1 (12-cancer gene-level quadrant) scripts
preregistration/   Pre-registered analysis plan and data-freeze archive
  PLAN_v1.1.md     Analysis plan v1.1 (5 Appendix-C amendments)
  PLAN sha256 sidecar, freeze_log.md (149 inputs with SHA-256), GEO cohort appendix,
  sample_counts.tsv, _sha_manifest_*.txt (hash manifests)
results/
  pancan/          pancan_summary.csv, pilot_summary.csv,
    tables/        206 files: numbered outputs (O0–O8), meta_S_c, D1 decomposition,
                   per-cancer result tables (except the large *_HMS_genes.tsv, see MANIFEST)
  tables/          19 stage-1 machine-readable tables (main_tests, interaction_tests,
                   meta_analysis, meta_regression, top50 candidates, robustness, controls)
docs/              Supplementary Methods, limitations, interpretation memo, results inventory,
                   terminology table
README.md, DATA_AVAILABILITY.md, .gitignore
```

## Requirements

- Python 3.12 (tested: 3.12.13, Windows)
- pandas 3.0.2, numpy 2.4.4, matplotlib 3.10.9, seaborn 0.13.2 (exact versions as recorded in `docs/补充材料_Methods.md`)
- **No scipy/statsmodels required** — all statistics (t/Wilcoxon/χ²/HC3/ssGSEA) are self-implemented and validated in `code/stats_utils.py`
- Random seed fixed to 42 throughout

## Reproduction

1. **Data**: raw data are NOT included. Download them from the public sources listed in `DATA_AVAILABILITY.md` (UCSC Xena PanCanAtlas/GDC/Toil hubs, NCBI GEO, m6A-Atlas v2.0, GEO GPL13534, GENCODE v22, Aran et al. 2015). Expected SHA-256 hashes for integrity checking are provided there and in `preregistration/_sha_manifest_*.txt`.
2. **Paths**: scripts contain working-directory-relative paths; some stage-1 scripts contain hard-coded absolute paths from the original workstation (`D:\DNARNAme\任务001\`). Adjust these to your local layout before running (left unchanged intentionally to avoid introducing bugs — see `preregistration/freeze_log.md` for the exact original layout).
3. **Run order** (33-cancer pipeline): preprocessing (`pancan_01*` → `pancan_02*` → `pancan_03*`) → scoring (`pancan_04_ssgsea.py`) → modules A–D via the orchestrator **`python code/pancan_run_all.py COAD LIHC LUAD …`** (modules A–D, idempotent, seed 42) → meta/figures (`pancan_09`–`pancan_11`) → sensitivity (`pancan_12`, `pancan_13_O7`) → orthogonal validation (`pancan_13_orthogonal`) → decomposition (`pancan_15*`).
4. Full method details: `docs/补充材料_Methods.md`; analysis plan: `preregistration/PLAN_v1.1.md`.

## License

MIT License（占位，待用户确认）— see `LICENSE`（将在确认后添加；未确认前请勿视为已授权）.

## Citation

If you use this code or results, please cite the associated review article（引用占位，论文 DOI 待分配：[citation to be provided upon publication]）.
