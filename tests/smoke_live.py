"""Live smoke test: calls the REAL APIs through server.py and checks invariants.

Two kinds of checks:
- EXTERNAL: facts that do not come from this code (approved drugs, known
  diseases). They catch a pipeline that runs fine but tells the analyst
  something false, which offline fixtures cannot.
- REGRESSION: real defects already fixed once (9E3S G12N, salts, antibodies).
Plus anti-hallucination checks on the output: unnamed things stay unnamed,
every link in the report is backed by the dossier.

Dossiers go to a temp folder; dossiers/ is never touched.
Run:  uv run python tests/smoke_live.py              (all, ~2-3 min)
      uv run python tests/smoke_live.py --skip-slow  (without EGFR, ~1 min)
      uv run python tests/smoke_live.py kras pcsk9   (only these groups)
Groups: kras pcsk9 egfr notfound tnf prep (Phase 2 downloads, BRAF V600E) interfaces (PCSK9, RCSB + PISA).
      pymol: chat control of a real PyMOL window; only when named and PROTEIN_MCP_PYMOL is set.
      dock: dock_ligand + dock_status with real Meeko and Vina (BRAF V600E), and
            build_experiment_report over the runs they produced; only when named and
            PROTEIN_MCP_VINA is set. It uses every core and launches detached processes, and its
            duration has not been measured yet (four Vina runs of 1-2 min each, plus downloads).
Exit code 1 if any check fails.
"""
import asyncio
import json
import logging
import re
import sys
import tempfile
import time
from pathlib import Path

from protein_mcp import dossier
from protein_mcp import server

logging.basicConfig(level=logging.WARNING, stream=sys.stderr)
logging.getLogger("httpx").setLevel(logging.WARNING)

RESULTS = []   # (group, kind, name, ok, detail)
GROUP = ""


def check(kind, name, ok, detail=""):
    RESULTS.append((GROUP, kind, name, bool(ok), "" if ok else str(detail)[:300]))


def names(items):   # non-dict items (old bare-id format) count as unnamed
    return {x.get("name") for x in items or [] if isinstance(x, dict)}


def by_name(items, name):
    return next((x for x in items or [] if isinstance(x, dict) and x.get("name") == name), {})


def links_backed_by_dossier(md, folder):
    """Every URL in the report is in the dossier, or built from an id that is."""
    blob = "".join(p.read_text(encoding="utf-8") for p in folder.glob("*.json"))
    bad = []
    for url in re.findall(r"\]\((https?://[^)\s]+)\)", md):
        if url in blob:
            continue
        m = re.fullmatch(r"https://pubmed\.ncbi\.nlm\.nih\.gov/(\d+)/", url) \
            or re.fullmatch(r"https://www\.ebi\.ac\.uk/chembl/target_report_card/(CHEMBL\d+)/", url)
        if not (m and f'"{m.group(1)}"' in blob):
            bad.append(url)
    return bad


# ------------------------------------------------------------------ groups
async def kras():
    r = await server.resolve_protein("KRAS")
    check("EXTERNAL", "resolve KRAS -> P01116 first",
          r["candidates"] and r["candidates"][0]["uniprot_id"] == "P01116", r.get("candidates"))

    lig = await server.get_ligands("P01116", mutation="G12C")
    ligs = lig.get("ligands") or []
    for drug in ("SOTORASIB", "ADAGRASIB"):
        check("EXTERNAL", f"G12C ligands include approved {drug}",
              (by_name(ligs, drug).get("max_phase") or 0) >= 4, [(l["name"], l["max_phase"]) for l in ligs[:6]])
    check("REGRESSION", "G12C label/text conflicts are flagged (23 real rows labelled G12C, text G12D)",
          (lig.get("activities") or {}).get("excluded", {}).get("mutation_label_conflicts_description", 0) > 0,
          lig.get("activities"))
    check("ANTI-HALLUCINATION", "unnamed research compounds stay None",
          any(l.get("name") is None for l in ligs), "every ligand has a name: names may be invented")
    check("ANTI-HALLUCINATION", "each ligand link is built from its own ChEMBL id",
          all(l["chembl_id"] in (l.get("link") or "") for l in ligs))

    st = await server.get_structures("P01116", mutation="G12D", max_models=4)
    exp = st.get("experimental") or {}
    returned = exp.get("structures") or []
    check("REGRESSION", "G12D filter: every returned entry names G12D",
          returned and all("G12D" in (s.get("mutations") or []) + (s.get("mutations_from_title") or [])
                           for s in returned), [(s.get("pdb_id"), s.get("mutations")) for s in returned])
    check("REGRESSION", "9E3S (G12N) is never returned for G12D",
          all(s.get("pdb_id") != "9E3S" for s in returned))
    af = st.get("alphafold") or {}
    check("REGRESSION", "AlphaFold keeps the canonical model (not isoform P01116-2)",
          af.get("is_canonical_sequence") is True, af.get("entry_id"))

    pr = await server.get_protein_profile("P01116", max_diseases=5)
    dis = ((pr.get("uniprot") or {}).get("diseases") or {}).get("items") or []
    check("EXTERNAL", "UniProt diseases include Noonan syndrome 3", "Noonan syndrome 3" in names(dis), names(dis))
    check("ANTI-HALLUCINATION", "diseases without a UniProt name stay None and carry the note",
          all(d.get("note") for d in dis if d.get("name") is None)
          and sum(d.get("name") is None for d in dis) >= 1, dis)
    ot = (pr.get("open_targets") or {})
    onc = ((ot.get("associations") or {}).get("top_oncology") or [{}])[0]
    check("EXTERNAL", "Open Targets top oncology = non-small cell lung carcinoma",
          onc.get("name") == "non-small cell lung carcinoma", onc.get("name"))
    check("EXTERNAL", "Open Targets: KRAS small molecule has an approved drug",
          "Approved Drug" in ((ot.get("tractability") or {}).get("small molecule") or {}).get("yes", []))

    lit = await server.search_literature("P01116", max_results=5)
    papers = lit.get("papers") or []
    check("REGRESSION", "literature returns papers", len(papers) > 0, lit.get("error"))
    bad = []
    for p in papers:
        for url in re.findall(r"https://pubmed\.ncbi\.nlm\.nih\.gov/(\d+)/", json.dumps(p)):
            if url != p.get("pmid"):
                bad.append((p.get("pmid"), url))
    check("ANTI-HALLUCINATION", "every PubMed link uses the paper's own PMID", not bad, bad)

    rep = await server.build_report("P01116")
    if rep.get("ok"):
        md = Path(rep["markdown_path"]).read_text(encoding="utf-8")
        bad = links_backed_by_dossier(md, Path(rep["markdown_path"]).parent)
        check("ANTI-HALLUCINATION", "every report link is backed by the dossier", not bad, bad[:5])
    else:
        check("REGRESSION", "build_report works", False, rep.get("error"))


async def pcsk9():
    lig = await server.get_ligands("Q8NBP7")
    mech = lig.get("mechanism_compounds_without_qualifying_activity") or []
    for drug in ("EVOLOCUMAB", "ALIROCUMAB"):
        x = by_name(mech, drug)
        check("EXTERNAL", f"PCSK9: {drug} listed as an approved antibody",
              x.get("molecule_type") == "Antibody" and (x.get("max_phase") or 0) >= 4, mech[:3])
    check("REGRESSION", "PCSK9: mechanism compounds are objects, not bare ids",
          mech and all(isinstance(x, dict) for x in mech), mech[:3])
    pr = await server.get_protein_profile("Q8NBP7", max_diseases=5)
    dis = names(((pr.get("uniprot") or {}).get("diseases") or {}).get("items"))
    check("EXTERNAL", "PCSK9: UniProt disease is familial hypercholesterolemia",
          any("ypercholesterolemia" in (n or "") for n in dis), dis)


async def egfr():
    t = time.time()
    lig = await server.get_ligands("P00533")
    a = lig.get("activities") or {}
    check("REGRESSION", "EGFR: truncation declared with its pChEMBL cutoff",
          a.get("truncated") and a.get("ranked_download_cutoff_pchembl") is not None, a)
    ligs = lig.get("ligands") or []
    for drug in ("OSIMERTINIB", "ERLOTINIB", "GEFITINIB"):
        check("EXTERNAL", f"EGFR: approved {drug} is ranked", (by_name(ligs, drug).get("max_phase") or 0) >= 4,
              sorted(n for n in names(ligs) if n))
    check("REGRESSION", "EGFR: erlotinib found via its parent id (mechanism recorded on the salt)",
          by_name(ligs, "ERLOTINIB").get("chembl_id") == "CHEMBL553")
    mech = names(lig.get("mechanism_compounds_without_qualifying_activity"))
    for drug in ("CETUXIMAB", "PANITUMUMAB"):
        check("EXTERNAL", f"EGFR: antibody {drug} listed", drug in mech, mech)
    conf = lig.get("confidence") or {}
    check("REGRESSION", "EGFR: every assay record read (5966 > old 5000 cap; a third went unfiltered)",
          conf.get("assay_records_total") and conf.get("assay_records_read") == conf.get("assay_records_total"), conf)
    check("INFO", f"EGFR get_ligands time {time.time() - t:.0f}s, chat {len(json.dumps(lig)) / 1024:.0f} KB", True)

    mut = await server.get_ligands("P00533", mutation="C797S")
    other = names(mut.get("mechanism_compounds_other_variants_only"))
    none_ = names(mut.get("mechanism_compounds_without_qualifying_activity"))
    check("REGRESSION", "EGFR C797S: lapatinib (IC50 on other variants) is 'other variants only', not 'no IC50'",
          "LAPATINIB" in other and "LAPATINIB" not in none_, {"other": sorted(n for n in other if n),
                                                              "none": sorted(n for n in none_ if n)})
    check("EXTERNAL", "EGFR C797S: antibody cetuximab still listed as without IC50/Ki/Kd", "CETUXIMAB" in none_, none_)


async def notfound():
    pr = await server.get_protein_profile("P0DZZ9")
    check("REGRESSION", "nonexistent accession -> clear error in get_protein_profile",
          pr.get("ok") is False and "not found" in (pr.get("error") or ""), pr)
    pr = await server.get_protein_profile("Q0ZZZ9")
    check("REGRESSION", "inactive accession (HTTP 200 Inactive) -> error",
          pr.get("ok") is False, pr)
    mouse = await server.get_protein_profile("P32883")
    check("ANTI-HALLUCINATION", "mouse Kras: Open Targets says 'no record' (human only)",
          (mouse.get("open_targets") or {}).get("found") is False and "no record" in mouse["open_targets"].get("note", ""),
          mouse.get("open_targets"))
    for tool in (server.get_ligands, server.get_structures):
        for acc, text in (("P0DZZ9", "not found"), ("Q0ZZZ9", "inactive"), ("P01118", "P01116"), ("ABCDEF", "not a valid")):
            got = await tool(acc)
            check("REGRESSION", f"{tool.__name__}({acc}) -> error naming '{text}', no dossier",
                  got.get("ok") is False and text in (got.get("error") or "")
                  and not (dossier.DOSSIER_DIR / acc).exists(), got)
    merged = await server.get_protein_profile("P01118")
    check("REGRESSION", "merged P01118: get_protein_profile refuses it instead of saving KRAS under P01118",
          merged.get("ok") is False and "P01116" in (merged.get("error") or "")
          and not (dossier.DOSSIER_DIR / "P01118").exists(), merged)
    merged = await server.search_literature("P01118")
    check("REGRESSION", "merged P01118: search_literature refuses it too",
          merged.get("ok") is False and "P01116" in (merged.get("error") or ""), merged)


async def tnf():
    pr = await server.get_protein_profile("P01375")
    ot = pr.get("open_targets") or {}
    check("REGRESSION", "TNF: 7 Ensembl genes in UniProt, Open Targets found on a later one (not 'no record')",
          ot.get("found") is True and ot.get("symbol") == "TNF" and ot.get("uniprot_crosscheck") is True,
          {k: ot.get(k) for k in ("found", "ensembl_gene_id", "ensembl_genes_without_target")})
    check("EXTERNAL", "TNF: at least one gene was skipped before the one with a target",
          len(ot.get("ensembl_genes_without_target") or []) >= 1, ot.get("ensembl_genes_without_target"))


async def prep():
    """Phase 2 steps 1-4: prepare_structures, open_in_pymol and select_structure on BRAF V600E (defects found in the 8.2 validation and Desktop tests)."""
    st = await server.get_structures("P15056", mutation="V600E")
    have = {s["pdb_id"] for s in (st.get("experimental") or {}).get("structures") or []}
    wanted = ["3OG7", "5JSM", "7ZR0", "8C7Y"]
    check("EXTERNAL", "BRAF V600E structures include 3OG7, 5JSM, 7ZR0 and 8C7Y (needed by this group)",
          set(wanted) <= have, sorted(have))
    rep = await server.prepare_structures("P15056", mutation="V600E", pdb_ids=wanted + ["1UWH"])
    check("REGRESSION", "prepare_structures works", rep.get("ok"), rep.get("error"))
    if not rep.get("ok"):
        return
    check("ANTI-HALLUCINATION", "an ID outside the dossier file is not downloaded",
          rep["pdb_ids_not_in_dossier"] == ["1UWH"] and not any(s["pdb_id"] == "1UWH" for s in rep["structures"]),
          rep["pdb_ids_not_in_dossier"])
    base = Path(rep["prep_dir"])
    m = json.loads(Path(rep["manifest_path"]).read_text(encoding="utf-8"))
    by_id = {s["pdb_id"]: s for s in m["structures"]}
    o = by_id.get("3OG7") or {}
    chains = [c["auth_asym_id"] for t in o.get("target_entities") or [] for c in t["chains"]]
    check("REGRESSION", "3OG7: target chains A, B from RCSB (its mmCIF _struct_ref cites Q5IBP5)",
          chains == ["A", "B"], chains)
    lig = [i for i in o.get("nonpolymer_instances") or [] if i["comp_id"] == "032"]
    check("REGRESSION", "3OG7: one vemurafenib (032) instance, on chain A only",
          len(lig) == 1 and [v["auth_asym_id"] for v in lig[0]["neighbor_target_chains"].values()] == ["A"], lig)
    z = by_id.get("7ZR0") or {}
    zc = [c for t in z.get("target_entities") or [] for c in t["chains"]]
    check("REGRESSION", "7ZR0: BRAF chain is label D, auth K", zc == [{"label_asym_id": "D", "auth_asym_id": "K"}], zc)
    atp = [i for i in z.get("nonpolymer_instances") or [] if i["comp_id"] == "ATP"]
    check("REGRESSION", "7ZR0: ATP touches HSP90 only, no BRAF chain",
          atp and all(not i["neighbor_target_chains"] and i["neighbor_other_chains"] for i in atp), atp)
    six = [i for i in (by_id.get("5JSM") or {}).get("nonpolymer_instances") or [] if i["comp_id"] == "6NB"]
    poses = {(base / i["sdf"]["path"]).read_text().splitlines()[4] for i in six if (i["sdf"] or {}).get("ok")}
    check("REGRESSION", "5JSM: two 6NB instances, two SDFs with different poses", len(six) == 2 and len(poses) == 2,
          [i["label_asym_id"] for i in six])
    recs = [m["sequence"]] + ([m["alphafold"]["file"]] if m["alphafold"] else []) + [s["file"] for s in m["structures"]]         + [i["sdf"] for s in m["structures"] for i in s["nonpolymer_instances"] or [] if i["sdf"]]
    import hashlib
    bad = [r.get("path") or r.get("url") for r in recs if not r.get("ok")
           or hashlib.sha256((base / r["path"]).read_bytes()).hexdigest() != r["sha256"]]
    check("ANTI-HALLUCINATION", "every file in the manifest exists with its SHA-256", not bad, bad)
    src = json.dumps(st)
    urls = re.findall(r'https?://[^"\s]+', json.dumps(m))
    unbacked = [u for u in urls if u not in src and not any(i in u for i in by_id) and "P15056" not in u]
    check("ANTI-HALLUCINATION", "every manifest URL comes from the dossier or a returned ID", not unbacked, unbacked[:5])

    # step 2: cleaning, chain checks, pocket (gemmi)
    c3 = next((s for s in rep["structures"] if s["pdb_id"] == "3OG7"), {})
    checks = [(c["auth_asym_id"], c.get("variant")) for c in c3.get("chain_checks") or []]
    check("REGRESSION", "3OG7: V600E not modelled in chain A (ligand chain), GLU 600 in chain B",
          checks == [("A", "not modelled"), ("B", "variant")], checks)
    pk = (c3.get("pockets") or [{}])[0]
    check("REGRESSION", "3OG7: vemurafenib pocket = 22 residues incl. K483 and DFG, next to missing 597-614",
          pk.get("n_residues") == 22 and all(f"A:{r}" in pk.get("residues", "") for r in ("K483", "D594", "F595", "G596"))
          and {"auth_asym_id": "A", "missing_uniprot_range": [597, 614]} in pk.get("adjacent_missing_ranges", []), pk)
    rec = base / (c3.get("receptor") or "missing")
    het = {line[17:20].strip() for line in rec.read_text().splitlines() if line.startswith("HETATM")} if rec.is_file() else None
    check("REGRESSION", "3OG7: receptor has chains only, no ligand or water", het == set(), het)
    check("EXTERNAL", "AlphaFold is wild type (VAL) at 600",
          ((rep.get("alphafold") or {}).get("variant_position") or {}).get("residue") == "VAL", rep.get("alphafold"))

    # step 2.1 (Desktop test 2026-10-26): ligand names, bivalent ligand, failures in the manifest
    vem = next((x for x in c3.get("ligand_instances") or [] if x["comp_id"] == "032"), {})
    check("EXTERNAL", "3OG7: RCSB (wwPDB) names 032 Vemurafenib / PLX4032, no DrugBank synonyms",
          vem.get("synonyms") == ["Vemurafenib", "PLX4032"], vem)
    c5 = next((s for s in rep["structures"] if s["pdb_id"] == "5JSM"), {})
    p5 = [(p.get("residues_by_chain"), p.get("spans_target_chains")) for p in c5.get("pockets") or []]
    check("REGRESSION", "5JSM: each linked-vemurafenib 6NB pocket spans two chains (24 + 23 residues)",
          p5 == [({"A": 24, "B": 23}, True), ({"C": 24, "D": 23}, True)] and "VEM-3-VEM" in (c5.get("title") or ""), p5)
    check("ANTI-HALLUCINATION", "manifest lists the same failed downloads as the reply",
          m.get("failed_downloads") == rep.get("failed_downloads"), m.get("failed_downloads"))
    sm = rep.get("summary") or {}
    pv = sm.get("pockets_with_variant_in_pocket_chain") or []
    check("ANTI-HALLUCINATION", "summary: V600E modelled in the pocket chain of 8C7Y TXV (A) and 5JSM 6NB, not 3OG7 032",
          "8C7Y TXV U: chain A variant (26 pocket residues); single-chain pocket" in pv
          and any(x.startswith("5JSM 6NB J: chain A variant") for x in pv)
          and any(x.startswith("3OG7 032 C: chain A not modelled") for x in sm.get("pockets_without_variant_in_pocket_chain", [])),
          pv)
    check("ANTI-HALLUCINATION", "summary: 8C7Y chain A has no internal gap; 8C7Y is first by resolution and R-free",
          any(c.startswith("8C7Y:A ") for c in sm.get("chains_without_internal_gaps", [])) and (sm.get("by_resolution") or [""])[0].startswith("8C7Y")
          and (sm.get("by_r_free") or [""])[0].startswith("8C7Y"), {k: sm.get(k) for k in ("chains_without_internal_gaps", "by_resolution", "by_r_free")})

    # step 3: PyMOL session from the manifest (file only: no window during the smoke test)
    view = await server.open_in_pymol("P15056", start=False)
    check("REGRESSION", "open_in_pymol writes the session", view.get("ok"), view.get("error"))
    if view.get("ok"):
        pml = Path(view["pml_path"]).read_bytes()
        check("REGRESSION", "session.pml is pure ASCII (PyMOL reads it in cp1252)", pml.isascii(), pml[:80])
        vb = {s["pdb_id"]: s for s in view["structures"]}
        want = {(s["pdb_id"], p["comp_id"], p["label_asym_id"]): len(p["residues"])
                for s in m["structures"] for p in (s.get("prepared") or {}).get("pockets") or [] if not p.get("error")}
        got = {(pdb, p["comp_id"], p["label_asym_id"]): p["n_residues"]
               for pdb, s in vb.items() for p in s["pockets"] if p["selection"]}
        check("ANTI-HALLUCINATION", "one pocket selection per manifest pocket, same residue counts", got == want,
              {"manifest": want, "session": got})
        check("REGRESSION", "8C7Y: variant position shown only in chain A (B not modelled)",
              (vb.get("8C7Y", {}).get("variant_position") or {}).get("chains") == ["A"], vb.get("8C7Y", {}).get("variant_position"))
        check("REGRESSION", "7ZR0: ATP loaded but flagged as not on a target chain",
              [l["on_target_chain"] for l in vb.get("7ZR0", {}).get("ligands", []) if l["comp_id"] == "ATP"] == [False, False],
              vb.get("7ZR0", {}).get("ligands"))
        check("REGRESSION", "7ZR0: each ATP names its HSP90-beta chain from RCSB (A and B; CDC37 is C)",
              [l["partner_chains"] for l in vb.get("7ZR0", {}).get("ligands", []) if l["comp_id"] == "ATP"]
              == [["A: Heat shock protein HSP 90-beta"], ["B: Heat shock protein HSP 90-beta"]],
              vb.get("7ZR0", {}).get("ligands"))
        check("REGRESSION", "5JSM: the bivalent 6NB pocket selection covers chains A and B",
              b"pocket_5JSM_6NB_J', 'rec_5JSM and ((chain A and resi" in pml and b") or (chain B and resi" in pml, None)

    # step 4: the user's choice, checked against the manifest, kept across a rebuild, shown in the report
    bad = await server.select_structure("P15056", "8C7Y", reason="smoke", pocket="TXV")
    check("ANTI-HALLUCINATION", "select_structure: an ambiguous pocket (8C7Y has TXV U and X) is rejected, nothing written",
          not bad.get("ok") and "matches 2 pockets" in bad.get("error", "")
          and json.loads(Path(rep["manifest_path"]).read_text(encoding="utf-8"))["user_choice"] is None, bad.get("error"))
    sel = await server.select_structure("P15056", "8C7Y", reason="V600E modelled in the pocket chain", pocket="TXV U")
    uc = sel.get("user_choice") or {}
    pk8 = next((p for p in by_id["8C7Y"]["prepared"]["pockets"] if p["label_asym_id"] == "U"), {})
    check("ANTI-HALLUCINATION", "select_structure copies 8C7Y TXV U from the manifest (chain A variant, same box)",
          sel.get("ok") and [c["auth_asym_id"] for c in uc.get("chains", [])] == ["A"]
          and uc["chains"][0].get("variant_status") == "variant" and (uc.get("pocket") or {}).get("box") == pk8.get("box")
          and (base / uc["pocket"]["sdf"]).is_file() and (base / uc["receptor"]).is_file(), sel.get("error") or uc)
    again = await server.prepare_structures("P15056", mutation="V600E", pdb_ids=wanted)
    check("REGRESSION", "prepare_structures again with the same entries keeps the choice",
          (again.get("user_choice") or {}).get("kept") == "8C7Y chain A, pocket TXV U", again.get("user_choice"))
    rb = await server.build_report("P15056")
    md = Path(rb["markdown_path"]).read_text(encoding="utf-8") if rb.get("ok") else ""
    sec6 = md.split("## 6. Structure preparation")[-1].split("## 7. Methods")[0] if "## 6. Structure preparation" in md else ""
    check("ANTI-HALLUCINATION", "report section 6 shows the choice and only manifest links",
          "- Choice: 8C7Y chain A, pocket TXV U" in sec6
          and all(u in Path(rep["manifest_path"]).read_text(encoding="utf-8")
                  for u in re.findall(r"\]\((https?://[^)\s]+)\)", sec6)), rb.get("error") or sec6[:300])
    drop = await server.prepare_structures("P15056", mutation="V600E", pdb_ids=["3OG7"], include_alphafold=False)
    check("REGRESSION", "prepare_structures without 8C7Y drops the choice into the history, with the reason",
          (drop.get("user_choice") or {}).get("dropped") == "8C7Y chain A, pocket TXV U", drop.get("user_choice"))

    ks = await server.get_structures("P01116", mutation="G12C")
    nuc = [s["pdb_id"] for s in (ks.get("experimental") or {}).get("structures") or [] if "GDP" in s.get("nucleotides", [])][:1]
    kr = await server.prepare_structures("P01116", mutation="G12C", pdb_ids=nuc, include_alphafold=False) if nuc else {}
    kst = (kr.get("structures") or [{}])[0]
    krec = Path(kr["prep_dir"]) / kst["receptor"] if kst.get("receptor") else None
    khet = {line[17:20].strip() for line in krec.read_text().splitlines() if line.startswith("HETATM")} if krec else None
    check("REGRESSION", f"KRAS G12C {nuc}: receptor keeps GDP and its Mg2+, CYS 12 modelled",
          khet is not None and {"GDP", "MG"} <= khet and [c.get("variant") for c in kst.get("chain_checks", [])][:1] == ["variant"],
          {"het": khet, "checks": kst.get("chain_checks"), "error": kr.get("error")})


async def interfaces():
    """Step 5: analyze_interfaces on PCSK9 (real RCSB + PDBe PISA). 2W2N: PCSK9 prodomain + catalytic
    domain + LDLR EGF-A with His tags; 3H42: PCSK9 + Fab. Values checked on 2026-10-28 (8.2)."""
    st = await server.get_structures("Q8NBP7")
    have = {s["pdb_id"] for s in (st.get("experimental") or {}).get("structures") or []}
    wanted = [p for p in ("2W2N", "3H42") if p in have]
    check("EXTERNAL", "PCSK9 structures include 2W2N and 3H42 (needed by this group)", len(wanted) == 2, sorted(have))
    if not wanted:
        return
    rep = await server.prepare_structures("Q8NBP7", pdb_ids=wanted, include_alphafold=False)
    check("REGRESSION", "prepare_structures 2W2N + 3H42", rep.get("ok"), rep.get("error"))
    r = await server.analyze_interfaces("Q8NBP7")
    check("REGRESSION", "analyze_interfaces works", r.get("ok"), r.get("error") or r.get("skipped"))
    if not r.get("ok"):
        return
    # the substring has to match what interfaces.py actually emits: "PISA interfaces not available"
    # and "PISA multimers not available", one per key. It used to look for "PISA not available",
    # which the key in the middle means NEVER matches, so this control could not fail: on
    # 2026-12-26 PISA returned non-XML for both structures and this check still passed.
    check("EXTERNAL", "PDBe PISA answered for every structure",
          not any(f"PISA {k} not available" in w for w in r["warnings"] for k in ("interfaces", "multimers")),
          r["warnings"])
    m = json.loads(Path(r["manifest_path"]).read_text(encoding="utf-8"))
    blocks = {s["pdb_id"]: s.get("interfaces") or {} for s in m["structures"]}
    if "2W2N" in blocks:
        b = blocks["2W2N"]
        by = {(c["target_chain"], c["partner_chain"], c["symmetry"]["code"]): c for c in b.get("contacts") or []}
        ae = by.get(("A", "E", "1_555")) or {}
        check("REGRESSION", "2W2N: PCSK9 A touches LDLR E in the asymmetric unit (16 residues, PISA css < 0.1)",
              ae.get("n_target_residues") == 16 and (ae.get("pisa_interface") or {}).get("css", 1) < 0.1, ae)
        check("REGRESSION", "2W2N: RCSB assembly is the asymmetric unit; LDLR construct flagged with its run of histidines",
              (b.get("rcsb_assemblies") or [{}])[0].get("equals_asymmetric_unit") is True
              and any("consecutive histidines" in f for s in b.get("sequences") or [] if s["entity_id"] == "2" for f in s["flags"]),
              b.get("rcsb_assemblies"))
    if "3H42" in blocks:
        b = blocks["3H42"]
        part = {c["partner_chain"] for c in b.get("contacts") or [] if c["partner_role"] == "partner" and c["in_asymmetric_unit"]}
        names = {s["description"] for s in b.get("sequences") or [] if s["role"] == "partner"}
        check("ANTI-HALLUCINATION", "3H42: Fab chains named only from RCSB descriptions; they touch PCSK9 in the asymmetric unit",
              part and all("Fab" in n for n in names), {"partners": names, "touching": part})
    every = [c for b in blocks.values() for c in b.get("contacts") or []]
    pisa_ids = {(pdb, i["id"]) for pdb, b in blocks.items() for i in (b.get("pisa") or {}).get("interfaces") or []}
    check("ANTI-HALLUCINATION", "every cited PISA interface exists in PISA's own list",
          all((pdb, c["pisa_interface"]["id"]) in pisa_ids for pdb, b in blocks.items() for c in b.get("contacts") or []
              if c.get("pisa_interface")), None)
    check("REGRESSION", "no contact is labelled biological or crystal packing", not any(
        k in json.dumps(every).lower() for k in ("biological", "packing")), None)
    again = await server.prepare_structures("Q8NBP7", pdb_ids=wanted, include_alphafold=False)
    check("REGRESSION", "prepare_structures again keeps the interface analyses (same files)",
          sorted((again.get("interfaces") or {}).get("kept") or []) == sorted(wanted), again.get("interfaces"))
    rb = await server.build_report("Q8NBP7")
    md = Path(rb["markdown_path"]).read_text(encoding="utf-8") if rb.get("ok") else ""
    check("REGRESSION", "report section 6 has the protein-protein interfaces", "### Protein-protein interfaces" in md
          and "structures analysed" in md, rb.get("error"))


async def pymol():
    """Step 4b: chat control of a REAL PyMOL window (needs PROTEIN_MCP_PYMOL; opens and closes a window)."""
    import os
    import subprocess
    if not os.environ.get("PROTEIN_MCP_PYMOL"):
        check("INFO", "pymol group skipped: PROTEIN_MCP_PYMOL is not set", True)
        return
    await server.get_structures("P15056", mutation="V600E")
    rep = await server.prepare_structures("P15056", mutation="V600E", pdb_ids=["3OG7", "8C7Y"])
    check("REGRESSION", "prepare_structures 3OG7 + 8C7Y", rep.get("ok"), rep.get("error"))
    view = await server.open_in_pymol("P15056")
    ctl_path = Path(rep["prep_dir"]) / "pymol" / "control.json"
    for _ in range(60):                            # loading can take longer than the 5 s launch check
        if ctl_path.is_file() and json.loads(ctl_path.read_text()).get("session") == view["control"]["session_id"]:
            break
        await asyncio.sleep(0.5)
    check("REGRESSION", "PyMOL started and its receiver wrote control.json for this session",
          view.get("pymol", {}).get("launched") and ctl_path.is_file(), view.get("pymol"))
    if not ctl_path.is_file():
        return
    pid = json.loads(ctl_path.read_text())["pid"]
    try:
        st = await server.pymol_view("P15056", "status")
        shown = {s["pdb_id"]: s["shown"] for s in st.get("structures") or []}
        check("REGRESSION", "status: the first structure (8C7Y) shown, 3OG7 hidden, AlphaFold hidden",
              st.get("ok") and shown == {"8C7Y": True, "3OG7": False} and st["alphafold"]["shown"] is False, st)
        sw = await server.pymol_view("P15056", "show_structure", structure="3OG7")
        st = await server.pymol_view("P15056", "status")
        check("REGRESSION", "show_structure 3OG7 is applied by PyMOL (status: 3OG7 shown, 8C7Y hidden)",
              sw.get("ok") and {s["pdb_id"]: s["shown"] for s in st.get("structures", [])} == {"8C7Y": False, "3OG7": True}, st)
        res = await server.pymol_view("P15056", "show_residues", structure="3OG7", chain="A", residues="594-596, 600")
        check("ANTI-HALLUCINATION", "3OG7 chain A: 594-596 shown (ASP PHE GLY), 600 reported as not modelled",
              res.get("ok") and res.get("not_modelled") == [600] and len(res.get("residues", [])) == 3, res)
        col = await server.pymol_view("P15056", "color_chain", structure="3OG7", chain="B", color="red")
        foc = await server.pymol_view("P15056", "focus_pocket", structure="3OG7", pocket="032")
        hid = await server.pymol_view("P15056", "hide", target="boxes")
        rst = await server.pymol_view("P15056", "reset")
        check("REGRESSION", "color_chain, focus_pocket, hide boxes and reset: every command applied",
              all(r.get("ok") and r["applied"] == r["sent"] for r in (col, foc, hid, rst)),
              [r.get("error") or r.get("failed") for r in (col, foc, hid, rst)])
        bad = await server.pymol_view("P15056", "color_chain", structure="3OG7", chain="Z", color="red")
        check("ANTI-HALLUCINATION", "a chain that is not in 3OG7 is refused before anything is sent",
              not bad.get("ok") and bad.get("options") == {"chains": ["A", "B"]}, bad)
        from protein_mcp.files import control as ctl
        raw = ctl.send(json.loads(ctl_path.read_text()), [["load", ["x.pml"]], ["label", ["all", "1"]]])
        check("ANTI-HALLUCINATION", "the real receiver refuses cmd.load and cmd.label (they run code)",
              [r["ok"] for r in raw.get("results", [])] == [False, False], raw)
    finally:
        subprocess.run(["taskkill", "/PID", str(pid), "/F"], capture_output=True)
    await asyncio.sleep(1)
    gone = await server.pymol_view("P15056", "status")
    check("REGRESSION", "after PyMOL is closed, pymol_view says it is not open", gone.get("pymol_open") is False, gone)


async def _await_dock(accession: str, structure: str, timeout=900.0):
    """Poll dock_status the way the chat does, until the run is no longer live.
    Returns (status, run, seen_running)."""
    deadline = time.monotonic() + timeout
    st, run, seen = {}, {}, False
    while time.monotonic() < deadline:
        await asyncio.sleep(5)
        st = await server.dock_status(accession, structure=structure)
        run = (st.get("runs") or [{}])[0] if st.get("ok") else {}
        if run.get("state") in ("queued", "running"):
            seen = True
            continue
        return st, run, seen
    return st, run, seen


async def dock():
    """Phase 3 steps 2 and 2.1: dock_ligand launches and dock_status reads the result, with REAL
    Meeko and Vina on BRAF V600E (needs PROTEIN_MCP_VINA; duration not measured yet)."""
    import hashlib
    import os
    import subprocess
    from protein_mcp.files import dock as dock_mod
    if not os.environ.get("PROTEIN_MCP_VINA"):
        check("INFO", "dock group skipped: PROTEIN_MCP_VINA is not set", True)
        return
    await server.get_structures("P15056", mutation="V600E")
    rep = await server.prepare_structures("P15056", mutation="V600E", pdb_ids=["3OG7", "5JSM", "8C7Y"])
    # ok alone is not enough: with RCSB down the call is ok with only AlphaFold in the manifest
    prepared = set()
    if rep.get("ok"):
        prepared = {s["pdb_id"] for s in json.loads(Path(rep["manifest_path"]).read_text(encoding="utf-8"))["structures"]}
    check("REGRESSION", "prepare_structures 3OG7 + 5JSM + 8C7Y: all three in the manifest",
          prepared == {"3OG7", "5JSM", "8C7Y"}, rep.get("error") or rep.get("warnings") or sorted(prepared))
    if prepared != {"3OG7", "5JSM", "8C7Y"}:
        return
    t0 = time.monotonic()
    big = await server.dock_ligand("P15056", structure="5JSM", pocket="6NB J")
    check("REGRESSION", "5JSM 6NB J (large_box, spans chains; did not finish in 26.7 min in step 1) refused before Vina",
          not big.get("ok") and "large_box" in big.get("error", "") and time.monotonic() - t0 < 30, big)

    # step 2.1: the chat call only launches. The transport cuts a request at 60 s (Desktop,
    # measured 2026-11-05), so the launching call has to answer well inside that.
    t0 = time.monotonic()
    started = await server.dock_ligand("P15056", structure="3OG7", pocket="032 C")
    launch_seconds = round(time.monotonic() - t0, 1)
    check("EXTERNAL", f"dock_ligand launches and answers in {launch_seconds} s (transport cuts at 60 s)",
          started.get("ok") and started.get("launched") and launch_seconds < 30, started.get("error") or launch_seconds)
    if started.get("ok"):
        check("REGRESSION", f"the run is detached ({started['run'].get('launch_flags')}) and its worker reports its own pid",
              started["run"]["state"] in ("queued", "running"), started["run"])
        busy = await server.dock_ligand("P15056", structure="3OG7", pocket="032 C", conformer="crystal")
        check("REGRESSION", "a second request while one Vina runs is refused, naming the live run",
              not busy.get("ok") and "already in progress" in busy.get("error", "")
              and not busy.get("launched"), busy)
        live = await server.dock_status("P15056", structure="3OG7")
        lr = live["runs"][0] if live.get("ok") else {}
        check("ANTI-HALLUCINATION", "while it runs, dock_status reports a state and no result",
              lr.get("state") in ("queued", "running") and "redocking" not in lr, lr)
    st, r, seen = await _await_dock("P15056", "3OG7")
    check("REGRESSION", "3OG7 032 C regenerated: the background run finishes with a result",
          r.get("state") == "finished" and "redocking" in r, r.get("error") or r.get("state"))
    check("REGRESSION", "the run was seen running before it finished, and the lock is free afterwards",
          seen and not dock_mod.lock_path("P15056").exists(), seen)
    if r.get("state") == "finished":
        rd = r["redocking"]
        check("EXTERNAL", f"pre-registered control: top pose RMSD {rd['top_pose_rmsd_angstrom']} Å <= 2.0 Å "
              f"(step 1: 0.6116 from ChEMBL SMILES; Vina {r['vina']['wall_seconds']} s)",
              rd["is_preregistered_control"] and rd["within_criterion"] and rd["top_pose_rmsd_angstrom"] <= 2.0, rd)
        check("INFO", f"Vina used {r['vina'].get('cpu_seconds')} s of CPU in {r['vina']['wall_seconds']} s of wall "
              f"time = {r['vina'].get('cpu_per_wall_second')} s of CPU per second on "
              f"{r['vina'].get('logical_cpus')} logical CPUs", True)
        check("REGRESSION", "3OG7: Meeko deletes no residue (passes at once in step 1); 9 poses; 7 torsions",
              r["receptor_preparation"]["deleted_residues"] == [] and r["poses_returned"].startswith("9 of")
              and r["ligand"]["rotatable_torsions"] == 7, r["receptor_preparation"])
        check("ANTI-HALLUCINATION", "scores are labelled calculated, never affinity",
              all("(calculated)" in p and "affinity" not in p for p in r["poses"]) and "not a measured" in r["notes"][0], r["poses"][:2])
        prep_dir = Path(rep["prep_dir"])
        m = json.loads(Path(rep["manifest_path"]).read_text(encoding="utf-8"))
        run = next(s for s in m["structures"] if s["pdb_id"] == "3OG7")["docking"]["032 C"]["runs"]["032_regenerated"]
        check("REGRESSION", "every docking file in the manifest exists with its SHA-256; RMSD negative control = 5 Å",
              all(hashlib.sha256((prep_dir / f["path"]).read_bytes()).hexdigest() == f["sha256"] for f in run["files"].values())
              and run["redocking"]["rmsd_negative_control"]["crystal_moved_5A_angstrom"] == 5.0, run["files"])
    launched = await server.dock_ligand("P15056", structure="8C7Y", pocket="TXV U", exhaustiveness=8)
    check("REGRESSION", "a new run is allowed once the previous one ended", launched.get("ok"), launched.get("error"))
    _, e, _ = await _await_dock("P15056", "8C7Y")
    check("REGRESSION", "8C7Y TXV U: Meeko deletes A:607, A:608, A:609 (no template, outside the box) and names them",
          e.get("state") == "finished"
          and [d.split(" ")[0] for d in e["receptor_preparation"]["deleted_residues"]] == ["A:607", "A:608", "A:609"]
          and e["redocking"]["is_preregistered_control"] is False,       # exhaustiveness 8 is not the pre-registered run
          e.get("error") or e.get("receptor_preparation"))

    # stopping a live run: with REAL Vina, so this also checks that the process really dies
    live = await server.dock_ligand("P15056", structure="3OG7", pocket="032 C", conformer="crystal")
    check("REGRESSION", "a crystal-conformer run launches", live.get("ok"), live.get("error"))
    if live.get("ok"):
        vina_pid = None
        for _ in range(40):                       # wait until Vina itself is running
            await asyncio.sleep(2)
            s = await server.dock_status("P15056", structure="3OG7", conformer="crystal")
            vina_pid = (s.get("runs") or [{}])[0].get("vina_pid") if s.get("ok") else None
            if vina_pid:
                break
        out = await server.dock_status("P15056", structure="3OG7", conformer="crystal", stop=True)
        check("REGRESSION", "dock_status(stop=True) stops the run and says nothing was written",
              out.get("stopped") and out["run"]["state"] == "stopped"
              and "Stopped on request" in (out["run"].get("error") or ""), out)
        await asyncio.sleep(1)
        alive = subprocess.run(["tasklist", "/FI", f"PID eq {vina_pid}", "/NH"],
                               capture_output=True, text=True).stdout if vina_pid else ""
        check("REGRESSION", f"the real Vina process ({vina_pid}) is gone after the stop and the lock is free",
              str(vina_pid) not in alive and not dock_mod.lock_path("P15056").exists(), alive.strip()[:200])
        m = json.loads(Path(rep["manifest_path"]).read_text(encoding="utf-8"))
        runs = next(s for s in m["structures"] if s["pdb_id"] == "3OG7")["docking"]["032 C"]["runs"]
        check("ANTI-HALLUCINATION", "the stopped run left no block in the manifest",
              "032_crystal" not in runs, list(runs))

    await experiment_report_checks(Path(rep["manifest_path"]))


async def experiment_report_checks(manifest_path: Path):
    """Phase 3 step 3: the separate experiment record, over the runs just produced."""
    blob = manifest_path.read_text(encoding="utf-8")
    m = json.loads(blob)
    runs = {f"{s['pdb_id']} {key} {run_id}": run
            for s in m["structures"] for key, block in (s.get("docking") or {}).items()
            for run_id, run in (block.get("runs") or {}).items()}
    # with no run every check below would pass on an empty record
    check("REGRESSION", f"the manifest holds docking runs to report ({len(runs)})", bool(runs), list(runs))
    if not runs:
        return
    r = await server.build_experiment_report("P15056")
    check("REGRESSION", "build_experiment_report writes the separate record of the runs in the manifest",
          r.get("ok") and len(r.get("docking_runs") or []) == len(runs) and r.get("pages", 0) >= 2,
          r.get("error") or r)
    if not r.get("ok"):
        return
    md = Path(r["markdown_path"]).read_text(encoding="utf-8")
    urls = re.findall(r"\]\((https?://[^)\s]+)\)", md)
    bad = [u for u in urls if u not in blob]
    check("ANTI-HALLUCINATION", f"every link in the experiment record is in the manifest ({len(urls)} links)",
          urls and not bad, bad or "no link at all")
    for key, run in runs.items():
        run_id = key.split(" ")[3]          # "<PDB> <comp> <label> <run id>"
        top = run["redocking"]["top_pose_rmsd_angstrom"]
        check("ANTI-HALLUCINATION", f"{key}: RMSD, scope and provenance quoted from the manifest",
              f"{top:.4f}" in md and run["redocking"]["scope"] in md
              and run["ligand"]["sdf_sha256"] in md and run["files"]["receptor.pdbqt"]["sha256"] in md,
              {"top": top, "scope": run["redocking"]["scope"]})
        log = manifest_path.parent / run["files"][f"vina_{run_id}.log"]["path"]
        header = "mode |   affinity | dist from best mode"
        check("ANTI-HALLUCINATION", f"{key}: Vina's 'affinity' log header is in the dossier log and NOT in the record",
              header in log.read_text(encoding="utf-8") and header not in md, log)
    mentions = [l for l in md.splitlines() if "IC50" in l or "Ki/Kd" in l]
    check("ANTI-HALLUCINATION", "ChEMBL potency is not in the experiment record: every IC50/Ki/Kd line is the caveat",
          mentions and all("not comparable" in l for l in mentions) and "CHEMBL" not in md, mentions)
    check("REGRESSION", "molecular dynamics and ADMET are declared not run, with the step that would fill them",
          "Not run." in md.split("## 2. Molecular dynamics")[1] and "analyze_md" in md
          and "analyze_admet" in md
          and r["sections_not_run"][:2] == ["molecular dynamics (no analyze_md result in the manifest)",
                                            "ADMET (no analyze_admet result in the manifest)"],
          r["sections_not_run"])
    research = await server.build_report("P15056")
    sec6 = (Path(research["markdown_path"]).read_text(encoding="utf-8")
            .split("## 6. Structure preparation (Phase 2)")[1].split("## 7. Methods")[0]) if research.get("ok") else ""
    figures = [f for f in ("kcal/mol", "exhaustiveness", "Vina") + tuple(
        f"{run['redocking']['top_pose_rmsd_angstrom']:.4f}" for run in runs.values()) if f in sec6]
    check("REGRESSION", "the research report gains one line about the experiment record, with no figures in it",
          research.get("ok") and f"{len(runs)} docking run" in sec6
          and 'build_experiment_report("P15056")' in sec6 and not figures, figures or research.get("error"))


GROUPS = {"kras": kras, "pcsk9": pcsk9, "egfr": egfr, "notfound": notfound, "tnf": tnf, "prep": prep,
          "interfaces": interfaces, "pymol": pymol, "dock": dock}
SLOW = {"egfr", "dock"}
# only when named on the command line, because they reach outside this process: pymol opens a
# window, and dock starts the real Vina on every core plus detached processes (on this 8 GB
# machine such a run had to be aborted for memory)
WINDOW = {"pymol", "dock"}


async def main(argv):
    global GROUP
    chosen = [a for a in argv if a in GROUPS] or [g for g in GROUPS if g not in WINDOW
                                                  and not ("--skip-slow" in argv and g in SLOW)]
    dossier.DOSSIER_DIR = Path(tempfile.mkdtemp(prefix="smoke_"))
    for g in chosen:
        GROUP = g
        try:
            await GROUPS[g]()
        except Exception as e:   # an API down must show as a failure, not stop the run
            check("ERROR", f"{g} crashed", False, f"{type(e).__name__}: {e}")
    fails = [r for r in RESULTS if not r[3]]
    for g, kind, name, ok, detail in RESULTS:
        print(f"{'PASS' if ok else 'FAIL'}  [{g}/{kind}] {name}" + (f"\n      -> {detail}" if detail else ""))
    print(f"\n{len(RESULTS) - len(fails)} passed, {len(fails)} failed. Dossiers: {dossier.DOSSIER_DIR}")
    print("ALL OK" if not fails else "FAILURES")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(asyncio.run(main(sys.argv[1:])))
