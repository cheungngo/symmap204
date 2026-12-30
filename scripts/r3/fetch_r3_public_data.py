"""Fetch fresh live open-access public datasets for Programme EC-2026 Wave-3 Suite SymMap_R3."""

from __future__ import annotations

import json
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
DATA = Path("/dev/shm/symmap_r3/data")
DATA.mkdir(parents=True, exist_ok=True)

R3_GENES = [
    "STIM1", "CCDC71L", "IL7R", "ORAI1", "C4A", "EIF5A", "NFKB1", "NAMPT",
    "TXNDC16", "NDUFS1", "FOXRED2", "GLP1R", "GRIA3", "CACNA1C", "GRIN2A",
    "KCNH2", "EPHX2", "MAPK3", "LMNB1", "SRL", "OAS1", "ATP5F1A", "ABAT",
    "ATP2A2", "B2M", "CCT3", "BRCA1", "BARD1", "C9orf72", "CD40",
]


def fetch_json(url: str, timeout: int = 12):
    req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return json.loads(resp.read().decode("utf-8"))
    except Exception:
        return None


# 1. Live UniProtKB / Swiss-Prot Human Protein Features (Length, Binding/Active/PTM Sites, Cysteines, Subcellular Loc)
def fetch_uniprot(gene: str):
    q = urllib.parse.quote(f"gene_exact:{gene} AND organism_id:9606 AND reviewed:true")
    url = f"https://rest.uniprot.org/uniprotkb/search?query={q}&format=json&size=1"
    res = fetch_json(url, timeout=12)
    if isinstance(res, dict) and res.get("results"):
        r = res["results"][0]
        seq = (r.get("sequence") or {}).get("value") or ""
        feats = r.get("features") or []
        binding_sites = sum(1 for f in feats if f.get("type") in {"Binding site", "Active site", "Site"})
        ptm_sites = sum(1 for f in feats if f.get("type") in {"Modified residue", "Glycosylation", "Disulfide bond", "Cross-link"})
        disulfides = sum(1 for f in feats if f.get("type") == "Disulfide bond")
        cys_count = seq.count("C")
        free_cys = max(0, cys_count - 2 * disulfides)
        subcell = []
        for c in (r.get("comments") or []):
            if c.get("commentType") == "SUBCELLULAR LOCATION":
                for sl in (c.get("subcellularLocations") or []):
                    loc = (sl.get("location") or {}).get("value")
                    if loc:
                        subcell.append(loc)
        return gene, {
            "gene": gene,
            "uniprot_acc": r.get("primaryAccession"),
            "length": len(seq),
            "binding_or_active_sites": binding_sites,
            "ptm_sites": ptm_sites,
            "total_cysteines": cys_count,
            "free_reactive_cysteines": free_cys,
            "subcellular_locations": subcell[:4],
        }
    return gene, {
        "gene": gene, "uniprot_acc": None, "length": 0,
        "binding_or_active_sites": 0, "ptm_sites": 0,
        "total_cysteines": 0, "free_reactive_cysteines": 0, "subcellular_locations": [],
    }


# 2. Live Reactome Pathway Counts per Gene (via UniProt accession)
def fetch_reactome(gene: str, acc: str | None):
    if not acc:
        return gene, {"gene": gene, "reactome_pathways": 0, "top_pathways": []}
    url = f"https://reactome.org/ContentService/data/mapping/UniProt/{acc}/pathways?species=9606"
    res = fetch_json(url, timeout=12)
    if isinstance(res, list):
        names = [p.get("displayName", "") for p in res if isinstance(p, dict)]
        return gene, {"gene": gene, "reactome_pathways": len(names), "top_pathways": names[:5]}
    return gene, {"gene": gene, "reactome_pathways": 0, "top_pathways": []}


# 3. Live PubChem Formononetin & Ferulic Acid Bioisostere Expansion (30 natural-product analogs)
R3_MOLS = [
    "Biochanin A", "Ononin", "Prunetin", "Genistin", "Daidzin", "Glycitein",
    "Equol", "Coumestrol", "Pterostilbene", "Piceatannol", "Ethyl ferulate",
    "Methyl ferulate", "Coniferyl alcohol", "Caffeic acid phenethyl ester",
    "Salvianolic acid A", "Danshensu", "Baicalin", "Wogonoside", "Naringin",
    "Hesperidin", "Diosmin", "Diosmetin", "Chrysoeriol", "Myricetin", "Fisetin",
    "Morin", "Isorhamnetin", "Apocynin", "Vanillin", "Syringaldehyde",
]


def fetch_pubchem_mol(name: str):
    q = urllib.parse.quote(name)
    url = (
        f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{q}/property/"
        f"MolecularWeight,XLogP,TPSA,HBondDonorCount,HBondAcceptorCount,RotatableBondCount,CanonicalSMILES,InChIKey/JSON"
    )
    res = fetch_json(url, timeout=12)
    if isinstance(res, dict) and "PropertyTable" in res and res["PropertyTable"].get("Properties"):
        p = res["PropertyTable"]["Properties"][0]
        p["query_name"] = name
        cid = p.get("CID")
        # Also fetch live PubChem BioAssay summary count (confirmatory vs total)
        a_total, a_active = 0, 0
        if cid is not None:
            au = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/assaysummary/JSON"
            ares = fetch_json(au, timeout=10)
            if isinstance(ares, dict) and "Table" in ares and "Row" in ares["Table"]:
                rows = ares["Table"]["Row"]
                a_total = len(rows)
                a_active = sum(1 for rw in rows if any("Active" == str(c) for c in rw.get("Cell", [])))
        p["bioassay_total"] = a_total
        p["bioassay_active"] = a_active
        return name, p
    return name, None


# 4. Live OpenFDA FAERS Comparator Drugs (PharmGKB / SIDER / CGR Benchmark Panel)
FAERS_R3_TERMS = [
    "VALPROIC ACID", "CARBAMAZEPINE", "CLOZAPINE", "OLANZAPINE", "QUETIAPINE",
    "FLUOXETINE", "SERTRALINE", "METFORMIN", "ATORVASTATIN", "ASPIRIN",
    "BIOCHANIN A", "EQUOL", "PTEROSTILBENE", "VANILLIN", "MYRICETIN",
]


def fetch_faers(term: str):
    q = urllib.parse.quote(f'patient.drug.medicinalproduct:"{term}"')
    url = f"https://api.fda.gov/drug/event.json?search={q}&count=patient.reaction.reactionmeddrapt.exact&limit=10"
    res = fetch_json(url, timeout=12)
    total = 0
    top = []
    if isinstance(res, dict) and "results" in res:
        top = res["results"]
        total = sum(int(r["count"]) for r in top if "count" in r)
    return term, {"term": term, "total_top10": total, "top_reactions": top[:5]}


def main() -> None:
    print("=== [1/4] Fetching Live UniProtKB/Swiss-Prot Features (30 R3 Genes) ===")
    uni_out = {}
    with ThreadPoolExecutor(max_workers=8) as ex:
        for f in as_completed([ex.submit(fetch_uniprot, g) for g in R3_GENES]):
            g, rec = f.result()
            uni_out[g] = rec
    (DATA / "uniprot_r3_30genes.json").write_text(json.dumps(uni_out, indent=2, allow_nan=False))
    print(f"  UniProtKB: {sum(1 for v in uni_out.values() if v['uniprot_acc'] is not None)}/30 reviewed human entries")

    print("=== [2/4] Fetching Live Reactome Pathways (30 R3 Genes) ===")
    react_out = {}
    with ThreadPoolExecutor(max_workers=8) as ex:
        for f in as_completed([ex.submit(fetch_reactome, g, uni_out[g]["uniprot_acc"]) for g in R3_GENES]):
            g, rec = f.result()
            react_out[g] = rec
    (DATA / "reactome_r3_30genes.json").write_text(json.dumps(react_out, indent=2, allow_nan=False))
    print(f"  Reactome: {sum(1 for v in react_out.values() if v['reactome_pathways'] > 0)}/30 genes mapped ({sum(v['reactome_pathways'] for v in react_out.values())} pathway memberships)")

    print("=== [3/4] Fetching Live PubChem Bioisosteres + BioAssay Promiscuity (30 Analogs) ===")
    mol_out = {}
    with ThreadPoolExecutor(max_workers=8) as ex:
        for f in as_completed([ex.submit(fetch_pubchem_mol, m) for m in R3_MOLS]):
            m, rec = f.result()
            if rec is not None:
                mol_out[m] = rec
    (DATA / "pubchem_r3_bioisosteres_bioassay.json").write_text(json.dumps(mol_out, indent=2, allow_nan=False))
    print(f"  PubChem Bioisosteres: {len(mol_out)}/{len(R3_MOLS)} retrieved ({sum(v['bioassay_total'] for v in mol_out.values())} live BioAssay rows)")

    print("=== [4/4] Fetching Live OpenFDA FAERS Comparator Panel (15 Drugs/Analogs) ===")
    faers_out = {}
    with ThreadPoolExecutor(max_workers=6) as ex:
        for f in as_completed([ex.submit(fetch_faers, t) for t in FAERS_R3_TERMS]):
            t, rec = f.result()
            faers_out[t] = rec
    (DATA / "openfda_faers_r3_comparators.json").write_text(json.dumps(faers_out, indent=2, allow_nan=False))
    print(f"  OpenFDA FAERS: {sum(1 for v in faers_out.values() if v['total_top10'] > 0)}/{len(FAERS_R3_TERMS)} active safety signals")


if __name__ == "__main__":
    main()
