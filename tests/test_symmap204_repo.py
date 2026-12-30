"""Dual-mode (-O safe) integrity tests for the standalone symmap204 repository."""

from __future__ import annotations

import ast
import csv
import json
from pathlib import Path
import sys

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))

from verify_symmap204 import verify_symmap204_repo


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_verify_symmap204_integrity() -> None:
    res = verify_symmap204_repo(REPO_ROOT)
    _check(res["status"] == "PASS", f"Verifier failed: {res}")
    _check(res["study_id"] == "symmap204", f"Wrong study_id: {res['study_id']}")
    _check(res["primary_gene"] == "LMNB1", f"Wrong primary_gene: {res['primary_gene']}")
    _check(res["secondary_gene"] == "GRIA3", f"Wrong secondary_gene: {res['secondary_gene']}")
    _check(res["symmap_phytochemical"] == "Formononetin", f"Wrong phytochemical: {res['symmap_phytochemical']}")
    _check(res["upstream_symmap204_sha256_match"] is True, "Upstream SHA-256 verification failed")


def test_symmap204_records_cross_consistency() -> None:
    s204 = json.loads((REPO_ROOT / "results/symmap204/symmap204.json").read_text(encoding="utf-8"))
    claim = json.loads((REPO_ROOT / "results/symmap204/symmap204_enter_connections_claim.json").read_text(encoding="utf-8"))
    grader = json.loads((REPO_ROOT / "results/symmap204/symmap204_grader_records.json").read_text(encoding="utf-8"))

    _check(claim["claim_id"] == "CLM-symmap204", f"Unexpected claim_id: {claim.get('claim_id')}")
    _check(claim["omnibus_z"] == s204["omnibus_z"], "omnibus_z mismatch between study and claim")
    _check(grader["study_grade"]["rigor_tier"] == "S1_GOLD", "Expected S1_GOLD study grade")
    _check(grader["finding_grade"]["finding_tier"] == "A+", "Expected A+ finding grade")
    _check(grader["drift_audit"]["issue_id"] == "DRIFT-147", "Expected DRIFT-147 audit record")

    with (REPO_ROOT / "results/symmap204/symmap204_geo_genes.csv").open(encoding="utf-8") as f:
        genes = {r["gene"] for r in csv.DictReader(f)}
    _check(genes == {"LMNB1", "GRIA3"}, f"Unexpected GEO genes: {genes}")

    with (REPO_ROOT / "results/symmap204/symmap204_formononetin_pareto.csv").open(encoding="utf-8") as f:
        mols = list(csv.DictReader(f))
    _check(len(mols) == 1 and mols[0]["pareto_10gate_status"] == "CERTAINLY_NONDOMINATED", f"Unexpected Pareto row: {mols}")


def test_no_bare_asserts_in_local_verifier() -> None:
    src = (REPO_ROOT / "scripts/verify_symmap204.py").read_text(encoding="utf-8")
    tree = ast.parse(src)
    n_assert = sum(1 for node in ast.walk(tree) if isinstance(node, ast.Assert))
    _check(n_assert == 0, f"Found {n_assert} bare assert statements in verify_symmap204.py")
