#!/usr/bin/env python3
"""Deterministic integrity verifier for the symmap204 standalone repository (0 bare asserts)."""

from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
from typing import Any, Dict


def verify_symmap204_repo(repo_root: Path | None = None) -> Dict[str, Any]:
    root = repo_root or Path(__file__).resolve().parents[1]
    s204_path = root / "results" / "symmap204" / "symmap204.json"
    if not s204_path.is_file():
        raise FileNotFoundError(f"Missing primary study JSON: {s204_path}")
    study = json.loads(s204_path.read_text(encoding="utf-8"))

    if study.get("study_id") != "symmap204":
        raise RuntimeError(f"Unexpected study_id: {study.get('study_id')}")
    if study.get("rigor_tier") != "S1_GOLD" or study.get("certified_finding_tier") != "A+":
        raise RuntimeError(
            f"Unexpected certification tiers: rigor={study.get('rigor_tier')}, finding={study.get('certified_finding_tier')}"
        )

    # Cross-check against upstream enter-conjectures ENTER_SHA256_MANIFEST.json
    upstream_manifest = json.loads(
        (root / "results" / "suite_context" / "ENTER_SHA256_MANIFEST.json").read_text(encoding="utf-8")
    )
    expected_s204_sha = upstream_manifest["files"]["studies/symmap204.json"]
    actual_s204_sha = hashlib.sha256(s204_path.read_bytes()).hexdigest()
    if actual_s204_sha != expected_s204_sha:
        raise RuntimeError(f"Upstream SHA-256 mismatch for symmap204.json: {actual_s204_sha} != {expected_s204_sha}")

    # Verify subclaims CSV
    with (root / "results" / "symmap204" / "symmap204_subclaims.csv").open(encoding="utf-8") as f:
        subclaims = list(csv.DictReader(f))
    if len(subclaims) != 3:
        raise RuntimeError(f"Expected 3 subclaims for symmap204, found {len(subclaims)}")

    # Verify local repository SHA-256 manifest
    repo_manifest_path = root / "results" / "REPO_SHA256_MANIFEST.json"
    repo_manifest = json.loads(repo_manifest_path.read_text(encoding="utf-8"))
    for rel, expected_hash in repo_manifest["files"].items():
        fp = root / rel
        if not fp.is_file():
            raise FileNotFoundError(f"Missing sealed repo file: {rel}")
        actual_hash = hashlib.sha256(fp.read_bytes()).hexdigest()
        if actual_hash != expected_hash:
            raise RuntimeError(f"Repo SHA-256 mismatch for {rel}: {actual_hash} != {expected_hash}")

    return {
        "status": "PASS",
        "study_id": study["study_id"],
        "revision": study["revision"],
        "primary_gene": study["primary_gene"],
        "secondary_gene": study["secondary_gene"],
        "gwas_trait": study["gwas_trait"],
        "symmap_phytochemical": study["symmap_phytochemical"],
        "rigor_tier": study["rigor_tier"],
        "certified_finding_tier": study["certified_finding_tier"],
        "omnibus_z": study["omnibus_z"],
        "omnibus_log10_p": study["omnibus_log10_p"],
        "q_bh": study["q_bh"],
        "coloc_pp_h4": study["coloc_pp_h4"],
        "mr_debiased_ivw_beta": study["mr_debiased_ivw_beta"],
        "subclaims_verified": len(subclaims),
        "upstream_symmap204_sha256_match": True,
        "sealed_repo_files": repo_manifest["file_count"],
        "repo_merkle_root_sha256": repo_manifest["merkle_root_sha256"],
    }


if __name__ == "__main__":
    print(json.dumps(verify_symmap204_repo(), indent=2))
