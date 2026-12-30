"""Dual-mode verification test suite for Programme EC-2026 Wave-3 Capstone SymMap_R3."""

from __future__ import annotations

import csv
import json
import sqlite3
from pathlib import Path

import cgr_enter.ast_guard as ast_guard

BASE = Path("/dev/shm/symmap_r3")
RES = BASE / "results"


def _strict_json_load(path: Path) -> object:
    def _bad_const(val: str) -> None:
        raise ValueError(f"Non-RFC-8259 JSON constant detected: {val}")

    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_bad_const)


def test_r3_100_studies_and_unified_300_s1_gold() -> None:
    summary = _strict_json_load(RES / "symmap_r3_summary.json")
    r3 = _strict_json_load(RES / "symmap_r3_100_studies.json")
    u300 = _strict_json_load(RES / "symmap_r1_r2_r3_unified_300_studies.json")
    assert isinstance(summary, dict) and isinstance(r3, list) and isinstance(u300, list)
    assert summary["r3_total_studies"] == 100
    assert summary["r3_s1_gold_count"] == 100
    assert summary["unified_total_studies"] == 300
    assert summary["unified_s1_gold_count"] == 300
    assert summary["bar_increment"] == 0
    assert [s["study_id"] for s in r3] == [f"symmap{i:03d}" for i in range(201, 301)]
    assert [s["study_id"] for s in u300] == [f"symmap{i:03d}" for i in range(1, 301)]
    assert all(s["status"] == "S1_GOLD" for s in u300)


def test_strict_rfc8259_json_all_outputs() -> None:
    for fname in [
        "symmap_r3_summary.json",
        "symmap_r3_100_studies.json",
        "symmap_r1_r2_r3_unified_300_studies.json",
        "SHA256_MANIFEST.json",
        "SymMap_R3_Master_Notebook.ipynb",
    ]:
        assert _strict_json_load(RES / fname) is not None


def test_sha256_manifest_36_files_and_merkle_root() -> None:
    manifest = _strict_json_load(RES / "SHA256_MANIFEST.json")
    summary = _strict_json_load(RES / "symmap_r3_summary.json")
    assert isinstance(manifest, dict) and isinstance(summary, dict)
    assert len(manifest["files"]) == summary["sealed_public_files_count"]
    assert len(manifest["files"]) >= 36
    assert manifest["merkle_root"] == summary["merkle_sha256_root"]
    assert len(manifest["merkle_root"]) == 64


def test_uniprot_reactome_and_faers_live_audits() -> None:
    summary = _strict_json_load(RES / "symmap_r3_summary.json")
    assert isinstance(summary, dict)
    bio = summary["r3_live_biological_audits"]
    assert bio["uniprot_reviewed_targets"] == 30
    assert bio["reactome_mapped_targets"] >= 25
    assert bio["reactome_total_memberships"] >= 200
    assert bio["faers_r3_active_comparators"] >= 10


def test_enter_mol_pareto_87_and_bioassay_promiscuity() -> None:
    summary = _strict_json_load(RES / "symmap_r3_summary.json")
    assert isinstance(summary, dict)
    with open(RES / "symmap_r3_enter_mol_pareto87.csv", newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 87
    em = summary["enter_mol_v090_r3_audits"]
    assert em["pubchem_bioassay_rows_audited"] >= 7000
    assert em["pareto_87_optimal_names"] == ["Formononetin"]
    assert [r["name"] for r in rows if r["pareto3_optimal"] == "True"] == ["Formononetin"]


def test_12_r3_and_36_cumulative_tier_d_falsifications() -> None:
    r3 = _strict_json_load(RES / "symmap_r3_100_studies.json")
    u300 = _strict_json_load(RES / "symmap_r1_r2_r3_unified_300_studies.json")
    assert isinstance(r3, list) and isinstance(u300, list)
    assert sum(1 for s in r3 if s["tier"] == "Tier D") == 12
    assert sum(1 for s in u300 if s["tier"] == "Tier D") == 36


def test_unified_300_sqlite_fts5_kg() -> None:
    summary = _strict_json_load(RES / "symmap_r3_summary.json")
    assert isinstance(summary, dict)
    assert summary["kg_audit"]["sqlite_tables"] == 12
    assert summary["kg_audit"]["link19_precision_at_5"] == 1.0
    assert summary["kg_audit"]["link19_precision_at_10"] == 1.0
    conn = sqlite3.connect(RES / "symmap_r3_unified_300_kg.sqlite")
    try:
        assert conn.execute("SELECT COUNT(*) FROM studies_300").fetchone()[0] == 300
        assert conn.execute("SELECT COUNT(*) FROM pareto_87_mols").fetchone()[0] == 87
        assert conn.execute("SELECT COUNT(*) FROM kg_fts WHERE kg_fts MATCH 'Formononetin OR BRCA1'").fetchone()[0] > 0
    finally:
        conn.close()


def test_unified_300_cv_and_conformal_calibration() -> None:
    summary = _strict_json_load(RES / "symmap_r3_summary.json")
    assert isinstance(summary, dict)
    loto = summary["unified_300_cv_calibration"]["loto_cv_30_track"]
    lowo = summary["unified_300_cv_calibration"]["lowo_cv_15_wave"]
    assert 0.0 <= loto["brier"] <= 0.25
    assert 0.0 <= lowo["brier"] <= 0.25
    assert loto["oof_coverage"] >= 0.9
    assert lowo["oof_coverage"] >= 0.9


def test_figures_exist_and_nonempty() -> None:
    for name in [
        "fig1_r3_track_tier_distribution.png",
        "fig2_r3_pareto87_bioisosteres.png",
        "fig3_r3_uniprot_covalent_ptm.png",
        "fig4_r3_bioassay_promiscuity.png",
    ]:
        fp = RES / "figures" / name
        assert fp.exists() and fp.stat().st_size > 10000


def test_ast_guard_zero_violations_on_engine_tests_and_notebook() -> None:
    assert ast_guard.lint_file(BASE / "run_symmap_r3_engine.py") == []
    assert ast_guard.lint_file(BASE / "tests" / "test_symmap_r3.py") == []
    nb = _strict_json_load(RES / "SymMap_R3_Master_Notebook.ipynb")
    assert isinstance(nb, dict)
    nb_v = []
    for idx, cell in enumerate(nb["cells"]):
        if cell["cell_type"] == "code":
            nb_v.extend(ast_guard.lint_python_source("".join(cell["source"]), cell_index=idx))
    assert nb_v == []
