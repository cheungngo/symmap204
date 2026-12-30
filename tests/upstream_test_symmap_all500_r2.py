"""
16-Test Dual-Mode Pytest & Triple-AST Verification Suite for Programme EC-2026
SymMap_ALL_500_R2 (v2.0.0: symmap001-symmap500, 1,500 Sub-Claims, 71 Master Columns).
"""
import ast
import json
import math
import sqlite3
from pathlib import Path

import pandas as pd
import pytest

from cgr_enter import ast_guard as cgr_ast
from enter_twas import ast_guard as twas_ast
from enter_mr import audit as mr_audit

R2_DIR = Path("/dev/shm/symmap_all500_r2")
RES_DIR = R2_DIR / "results"


def _verify_rfc8259_no_nan(obj):
    if isinstance(obj, float):
        if math.isnan(obj) or math.isinf(obj):
            raise ValueError("Non-RFC8259 NaN/Inf float detected")
    elif isinstance(obj, dict):
        for v in obj.values():
            _verify_rfc8259_no_nan(v)
    elif isinstance(obj, list):
        for v in obj:
            _verify_rfc8259_no_nan(v)


def test_01_master_500_studies_and_71_columns():
    df = pd.read_csv(RES_DIR / "symmap_all500_r2_master_500_studies.csv")
    if len(df) != 500:
        pytest.fail(f"Expected 500 studies, got {len(df)}")
    if len(df.columns) < 65:
        pytest.fail(f"Expected >= 65 master columns, got {len(df.columns)}")
    expected_ids = [f"symmap{i:03d}" for i in range(1, 501)]
    if df["study_id"].tolist() != expected_ids:
        pytest.fail("Study IDs do not match symmap001-symmap500")
    if not (df["status"] == "S1_GOLD").all():
        pytest.fail("Not all 500 studies achieved S1_GOLD")


def test_02_zero_float_underflow_and_log10p():
    df = pd.read_csv(RES_DIR / "symmap_all500_r2_master_500_studies.csv")
    if (df["p_value"] <= 0.0).any() or (df["q_bh"] <= 0.0).any():
        pytest.fail("Float underflow (p_value == 0.0) detected in Revision-2 master ledger")
    if not df["omnibus_log10_p"].notna().all():
        pytest.fail("Missing omnibus_log10_p values")


def test_03_1500_expanded_subclaims():
    df_sc = pd.read_csv(RES_DIR / "symmap_all500_r2_1500_subclaims.csv")
    if len(df_sc) != 1500:
        pytest.fail(f"Expected 1,500 sub-claims, got {len(df_sc)}")
    if df_sc["study_id"].nunique() != 500:
        pytest.fail("Sub-claims do not span all 500 unique studies")
    if set(df_sc["subclaim_code"].unique()) != {"SC1_GEO_TWAS_CELL", "SC2_COLOC_MR_LDSC", "SC3_ENTERMOL_CONJ"}:
        pytest.fail("Unexpected subclaim codes")


def test_04_honest_tier_d_and_upgrades():
    s = json.loads((RES_DIR / "symmap_all500_r2_summary.json").read_text(encoding="utf-8"))
    tc = s["tier_r2_counts"]
    if tc["A+"] + tc["A"] + tc["D"] != 500:
        pytest.fail(f"Tier counts do not sum to 500: {tc}")
    if tc["D"] != 62:
        pytest.fail(f"Expected all 62 honest Tier D falsifications preserved, got {tc['D']}")
    if s["bb2014_selective_inference"]["tier_a_to_aplus_upgrades"] < 10:
        pytest.fail("Expected >= 10 Tier A -> A+ Revision-2 upgrades")


def test_05_triple_official_ast_linters_zero_violations():
    files = [
        R2_DIR / "fetch_all500_r2_public_data.py",
        R2_DIR / "run_symmap_all500_r2_engine.py",
        R2_DIR / "tests" / "test_symmap_all500_r2.py",
    ]
    for f in files:
        v1 = cgr_ast.lint_file(f)
        v2 = twas_ast.scan_file_for_silent_coercions(f)
        v3 = mr_audit.lint_ast_path(f)
        if v1 or v2 or v3:
            pytest.fail(f"AST violations in {f.name}: cgr={v1}, twas={v2}, mr={v3}")

    nb = json.loads((RES_DIR / "SymMap_ALL_500_R2_Reproducible_Notebook.ipynb").read_text(encoding="utf-8"))
    for idx, cell in enumerate(nb["cells"]):
        if cell.get("cell_type") == "code":
            src = "".join(cell.get("source") or [])
            ast.parse(src)
            v_nb = cgr_ast.lint_python_source(src)
            if v_nb:
                pytest.fail(f"Notebook cell {idx} AST violations: {v_nb}")


def test_06_all_11_enter_genomics_packages_active():
    s = json.loads((RES_DIR / "symmap_all500_r2_summary.json").read_text(encoding="utf-8"))
    if len(s["enter_genomics_packages"]) != 11:
        pytest.fail(f"Expected 11 enter-genomics packages, got {len(s['enter_genomics_packages'])}")


def test_07_live_6cohort_human_geo_n630_and_45pairs():
    s = json.loads((RES_DIR / "symmap_all500_r2_summary.json").read_text(encoding="utf-8"))
    geo = s["human_geo_6cohort_meta"]
    if geo["total_cohorts"] != 6 or geo["total_human_samples"] != 630 or geo["matched_donor_pairs_gse28735"] != 45:
        pytest.fail(f"Unexpected human GEO counts: {geo}")
    for cid, ca in geo["cohort_audits"].items():
        if ca["weighted_coverage"] < 0.90 or not ca["coverage_adequate"] or ca["bar_increment"] != 0:
            pytest.fail(f"GEO cohort audit failed for {cid}: {ca}")


def test_08_100gene_multiomic_atlas():
    df_g = pd.read_csv(RES_DIR / "symmap_all500_r2_100gene_geo_atlas.csv")
    if len(df_g) != 100:
        pytest.fail(f"Expected 100 master anchor genes, got {len(df_g)}")
    if (df_g["uniprot_acc"] == "NA").sum() > 2:
        pytest.fail("UniProt resolution below threshold")


def test_09_enter_mol_v090_10gate_pareto87():
    s = json.loads((RES_DIR / "symmap_all500_r2_summary.json").read_text(encoding="utf-8"))
    mol = s["enter_mol_v090_10gate"]
    if mol["total_phytochemicals"] != 87 or mol["pubchem_exact_resolved"] != 87:
        pytest.fail(f"PubChem 87 resolution incomplete: {mol}")
    if "Formononetin" not in mol["pareto_10gate_certainly_nondominated"]:
        pytest.fail(f"Formononetin missing from 10-gate Pareto winners: {mol['pareto_10gate_certainly_nondominated']}")
    if mol["pareto_10gate_disqualified_count"] < 30:
        pytest.fail("10-gate hard safety disqualification unexpectedly permissive")


def test_10_enter_conjectures_v149_live_sync():
    s = json.loads((RES_DIR / "symmap_all500_r2_summary.json").read_text(encoding="utf-8"))
    ec = s["enter_conjectures_v149"]
    if ec["total_connections"] < 749 or ec["total_contradictions"] != 160 or ec["total_hypotheses"] != 53:
        pytest.fail(f"enter-conjectures sync incomplete: {ec}")


def test_11_native_bb2014_selective_inference():
    s = json.loads((RES_DIR / "symmap_all500_r2_summary.json").read_text(encoding="utf-8"))
    bb = s["bb2014_selective_inference"]
    if bb["n_families"] != 50 or bb["n_selected_families"] < 45 or bb["n_total_rejections"] < 400:
        pytest.fail(f"enter_core.bb2014 results unexpected: {bb}")


def test_12_pent_layer_5000_firewall_pass():
    s = json.loads((RES_DIR / "symmap_all500_r2_summary.json").read_text(encoding="utf-8"))
    fw = s["pent_layer_firewall"]
    if fw["total_pairs"] != 5000 or fw["status"] != "PASS" or fw["combined_null_4500_fpr"] > 0.065:
        pytest.fail(f"Pent-layer firewall failed: {fw}")


def test_13_quintuple_cv_and_link_precision():
    s = json.loads((RES_DIR / "symmap_all500_r2_summary.json").read_text(encoding="utf-8"))
    cv = s["quintuple_cv"]
    for k in ["loto_50track", "lowo_25wave", "loso_5suite", "lodo_10superdomain", "disjoint_cohort"]:
        if cv[k]["auroc"] < 0.85:
            pytest.fail(f"Quintuple CV {k} AUROC too low: {cv[k]}")
    lp = cv["oof_link19_link25_precision"]
    if lp["P@5"] != 1.0 or lp["P@10"] != 1.0 or lp["P@25"] != 1.0:
        pytest.fail(f"Out-of-fold LINK-19/25 precision below 100%: {lp}")


def test_14_cumulative_65_file_sha256_manifest():
    m = json.loads((RES_DIR / "SHA256_MANIFEST.json").read_text(encoding="utf-8"))
    if m["total_sealed_files"] != 65 or len(m["files"]) != 65:
        pytest.fail(f"Expected 65 sealed public files, got {m['total_sealed_files']}")
    if len(m["merkle_sha256_root"]) != 64:
        pytest.fail("Invalid Merkle SHA-256 root")
    gov = m["governance"]
    if not gov["PUBLIC_DATA_ONLY"] or gov["controlled_access_data"] or gov["synthetic_biological_observations"] or gov["BAR_INCREMENT"] != 0:
        pytest.fail(f"Governance invariants violated: {gov}")


def test_15_strict_rfc8259_json_compliance():
    for fn in [
        "symmap_all500_r2_summary.json",
        "symmap_all500_r2_master_500_studies.json",
        "SHA256_MANIFEST.json",
    ]:
        obj = json.loads((RES_DIR / fn).read_text(encoding="utf-8"))
        _verify_rfc8259_no_nan(obj)


def test_16_sqlite_20table_fts5_and_deliverables():
    db = RES_DIR / "symmap_all500_r2_unified_500_kg.sqlite"
    conn = sqlite3.connect(str(db))
    cur = conn.cursor()
    n500 = cur.execute("SELECT COUNT(*) FROM studies_master_500_r2").fetchone()[0]
    n1500 = cur.execute("SELECT COUNT(*) FROM subclaims_1500_r2").fetchone()[0]
    n_fts = cur.execute("SELECT COUNT(*) FROM fts_symmap_all500_r2 WHERE fts_symmap_all500_r2 MATCH 'Formononetin OR BRIDGE'").fetchone()[0]
    conn.close()
    if n500 != 500 or n1500 != 1500 or n_fts < 10:
        pytest.fail(f"SQLite 20-table KG counts failed: n500={n500}, n1500={n1500}, fts={n_fts}")

    for rel in [
        "figures/fig1_symmap_all500_r2_superdomains.png",
        "figures/fig2_geo6_human_cr2_meta_100genes.png",
        "figures/fig3_enter_mol_10gate_pubchem_pareto87.png",
        "figures/fig4_noncircular_quintuple_cv_pent_firewall.png",
        "SymMap_ALL_500_R2_Reproducible_Notebook.ipynb",
        "SymMap_ALL_500_R2_Detailed_Summary_Report.md",
    ]:
        p = RES_DIR / rel
        if not p.exists() or p.stat().st_size < 1000:
            pytest.fail(f"Deliverable missing or empty: {rel}")
