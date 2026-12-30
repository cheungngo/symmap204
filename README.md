# `symmap204` — Standalone Repository Extract from `cheungngo/enter-conjectures`

Standalone Git repository packaging all scripts, verification tests, notebooks, audit docs, and empirical results for study **`symmap204`** (*Non-Coding Regulatory Genomics, ENCODE cCREs & Epigenomic Damage Memory: LMNB1 Multi-Omic & SymMap Resilience Study (symmap204)*), pulled from [`cheungngo/enter-conjectures`](https://github.com/cheungngo/enter-conjectures) (`v154.0.0`, commit `fc5bcb598a0b5c86c6ed1805f31b90be935f1fc9`, `2026-12-30 01:31:08 +0900`) together with the full upstream `SymMap_ALL_500_R2` (`v2.0.0`) and original Wave-3 `SymMap_R3` (`v1.0.0`) execution and data-fetching scripts.

## Headline Empirical Summary (`symmap204`)

| Field | Verified Value |
| :--- | :--- |
| **Study ID / Revision** | `symmap204` (`SymMap_ALL_500_R2_v2.0.0`, orig. `SymMap_R3`) |
| **Wave / Track / Super-Domain** | `W11` / `T21` / `SD05_Oncology_Epigenomics` |
| **Certification** | Rigor `S1_GOLD` (100.0/100) · Finding Tier `A+` · Drift `DRIFT-147` |
| **Primary / Secondary Gene** | `LMNB1` (chr5, UniProt `P20700`) / `GRIA3` |
| **GWAS Trait** | `alzheimers_disease` |
| **Paired Phytochemical (`enter-mol` v0.9.0)** | `Formononetin` (PubChem CID `5280378`, `10/10` gates, `CERTAINLY_NONDOMINATED`) |
| **6-Cohort Human GEO (N=630)** | DL β = `0.36473`, DL Z = `3.00422` (p = `2.6626e-03`), Correlated-Stouffer Z = `3.28223` |
| **Colocalization (`enter_coloc`)** | `125` SNPs (`500.0` SNPs/Mb), PP.H4 = `0.99989` |
| **Mendelian Randomization (`enter_mr`)** | Debiased-IVW β = `0.65679` ± `0.07502` (p = `2.047e-18`, mean F = `71.4`) |
| **Omnibus Meta-Significance** | Z = `8.7147`, log10(p) = `-17.53519`, BH q = `2.417e-17` |
| **Knowledge Graph Links** | `BRIDGE-004` · `HYP-EC-0045` · `KIS20-CONTRA-044` · `LINK-01` |

## Repository Structure

- `scripts/verify_symmap204.py` — Standalone deterministic integrity & SHA-256 verifier for `symmap204`.
- `scripts/r2/` — Full `SymMap_ALL_500_R2` public data fetcher (`fetch_all500_r2_public_data.py`) and execution engine (`run_symmap_all500_r2_engine.py`).
- `scripts/r3/` — Original Wave-3 `SymMap_R3` public data fetcher (`fetch_r3_public_data.py`) and engine (`run_symmap_r3_engine.py`).
- `src/suite_symmap/` — Verbatim `verify_symmap_r2.py` verifier from `cheungngo/enter-conjectures`.
- `notebooks/` — `SymMap_ALL_500_R2_Reproducible_Notebook.ipynb` and `SymMap_R3_Master_Notebook.ipynb`.
- `tests/` — Standalone dual-mode `-O`-safe `test_symmap204_repo.py` plus upstream `enter-conjectures`, R2, and R3 test suites.
- `docs/` — Upstream audit report (`AUDIT_SymMap_ALL_500_R2_v153.md`) and R2/R3 detailed empirical reports.
- `results/symmap204/` — Extracted `symmap204.json` (verbatim from `enter-conjectures`), original R3 record, 3 sub-claims (`SC1`–`SC3`), `LMNB1`/`GRIA3` GEO atlas rows, `Formononetin` 10-gate Pareto row, `ENTER-KIS-CLAIM/2.0` claim, grader/drift records, and linked `connections/knowledge/` records.
- `results/suite_context/` — Suite-level R2/R3 summary JSONs, master CSVs, SHA-256 manifests, `DELTA_MANIFEST_v153_from_v152.json`, and 4 publication figures.
- `results/REPO_SHA256_MANIFEST.json` — SHA-256 digest and Merkle root sealing all files in this repository.

## Quick Verification

```bash
python3 scripts/verify_symmap204.py
python3 -m pytest tests/test_symmap204_repo.py
python3 -O -m pytest tests/test_symmap204_repo.py
```
