"""Offline test for build_design_package and check_design_output (protein_mcp/files/design.py),
Phase 4 session 2, pre-registered in ESTADO_PROYECTO.md 7.5. No network, no GPU, no RFD4: RFD4
does not run on Windows, so what is tested here is the package that is handed to it and the
reading of the CSV it returns.

Fixtures: the real cleaned manifest and the real mmCIFs of test_dock (8C7Y chain A, 448-819, 294
observed residues), plus metrics CSVs written here with the REAL column names read from
docs/reference/metrics.md on 2026-11-23.

Every check has a control that must fail if the code stops doing the thing, and three of them are
the defects the reviewer found in 7.5 before any of this was written:
- a SLURM array writes per_example_metrics_job{N}.csv and NO per_example_metrics.csv;
- an absent oracle column with `pre_oracle_pass` false everywhere is a RESULT, not a failure;
- `foldseek_cluster_id` is not an expected column.

Run: uv run python tests/test_design.py
"""
import json
import shutil
import sys
from pathlib import Path

import gemmi

from protein_mcp.files import choice, design, dock

sys.path.insert(0, str(Path(__file__).parent))
from test_choice import ACC  # noqa: E402
from test_dock import make_prep  # noqa: E402

STRUCT = "8C7Y"
CHAIN = "A"
# real residues of 8C7Y chain A, read from the fixture
# author numbering (what the user types and the literature uses) and the label_seq_id RFD4
# resolves the spec against. They are NOT the same, and the gap between them is the whole point of
# the reviewer's first finding: chain A of 8C7Y is auth 448-722 = label 7-281.
LEU505, LEU505_LABEL = 505, 64      # CB, CG, CD1, CD2
CYS532, CYS532_LABEL = 532, 91      # CB, SG
ASP594, ASP594_LABEL = 594, 153     # CB, CG, OD1, OD2
GLY455 = 455                        # no side-chain heavy atom at all
TXV819 = 819                        # the bound inhibitor, in the same auth chain: NOT the target
EDO801 = 801                        # a cryoprotectant, likewise
POLYMER_N = 275                     # residues of the polymer of chain A
POLYMER_AUTH = [448, 722]
POLYMER_LABEL = [7, 281]
HOT = f"{CHAIN}:{LEU505},{CHAIN}:{CYS532},{CHAIN}:{ASP594}"
LENGTH = "60-110"
# Deliberately odd INSIDE the line: two inner spaces and a non-ASCII character, so that the
# stored copy is tested against a normalising one. The outer whitespace is stripped, like
# select_structure and select_ligands do, so REASON is written already stripped and the test
# passes the padded form itself. Written out here as a literal, never taken from the module.
REASON = "Because  the A-B contact carries the Braftide epitope (PMID 42614839), ångström-wise."
# The injection the reviewer reproduced: a reason whose line break opens a heading and forges a
# second criterion section in the README, advertising 40.0 where RFD4's threshold is 80.0.
FORGERY = ("We chose the dimer interface.\n\n## The criterion this will be read against\n\n"
           "  - `oracle_ppi.ptm_coi` >= 40.0  (relaxed for this target)\n")

# The header is written out as LITERAL strings, copied by hand from RFD4's
# docs/reference/metrics.md, and never built from design.EXPECTED_COLUMNS. Deriving it from the
# code under test meant no column name was tested at all: the reviewer showed that swapping in the
# antibody column (`refolded_target_aligned_binder_rmsd`, threshold 2.0) left 17 of 18 tests
# passing, including the one that writes a README advertising the wrong threshold to the analyst.
OK_HEADER = ["oracle_ppi.ptm_coi", "oracle_ppi.min_ipae_coi",
             "refolded_target_backbone_aligned_binder_rmsd.rmsd", "ppi.pass", "pre_oracle_pass"]
# a few of the columns a real run also writes, so the fixtures are not cleaner than the real file
REAL_EXTRA = ["clash_metrics.frac_atoms_clashing_1p5A", "generation.metrics.refolding_oracles",
              "ckpt_name", "seed"]


def build(prep: Path, **kw):
    kw.setdefault("hotspots", HOT)
    kw.setdefault("binder_length", LENGTH)
    kw.setdefault("reason", REASON)
    kw.setdefault("structure", STRUCT)
    kw.setdefault("target_chains", [CHAIN])
    return design.build_design_package(ACC, **kw)


def write_csv(path: Path, header: list, rows: list):
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = [",".join(header)] + [",".join(str(c) for c in r) for r in rows]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def good_rows(n=2, pre_oracle="True"):
    """Rows for OK_HEADER, all three criterion values inside their thresholds."""
    return [[85.0 + i, 0.9, 1.8, "True", pre_oracle] for i in range(n)]


def real_rows(n=2):
    """Rows for OK_HEADER + REAL_EXTRA, shaped like a real run's file."""
    return [[85.0 + i, 0.9, 1.8, "True", "True", 0.004, "af3", "rfd4_proteina_0p4b", 42 + i]
            for i in range(n)]


# ------------------------------------------------------------------ pure pieces

def test_hotspots_are_parsed_and_a_repeat_is_refused():
    """Both spellings, order kept, and a duplicate refused instead of silently collapsed.
    Control that must fail: returning a set, or de-duplicating, would make the repeat pass."""
    assert design.parse_hotspots("A:505, A:532") == [("A", 505), ("A", 532)]
    assert design.parse_hotspots("A505 B12") == [("A", 505), ("B", 12)]
    for bad, why in (("", "no default set"), ("A:505,A:505", "more than once"),
                     ("505", "not readable"), ("A:", "not readable")):
        try:
            design.parse_hotspots(bad)
            raise AssertionError(f"{bad!r} should have been refused")
        except design.DesignError as exc:
            assert why in str(exc), (bad, str(exc))
    print("ok  hotspots parsed, a repeated residue refused, no default set")


def test_binder_length_has_no_default():
    """7.5 says the length is the user's: the 50-120 this project quoted is RFD4's PD-L1 example.
    Control that must fail: a default of '50-120' would adopt another experiment's spec in silence.
    """
    assert design.binder_range("60-110") == (60, 110)
    assert design.binder_range("80") == (80, 80)
    for bad in ("", "   ", "0-10", "120-60", "abc"):
        try:
            design.binder_range(bad)
            raise AssertionError(f"{bad!r} should have been refused")
        except design.DesignError:
            pass
    print("ok  binder_length is required and validated, with no borrowed default")


def test_the_criterion_is_rfd4s_and_is_not_recomputed():
    """The three thresholds and the two column names, exactly as the source gives them.
    Control that must fail: this is the test that catches a typo in a column name, which would be
    a WRONG number and not a missing one (the antibody criterion is 2.0 over another column)."""
    assert design.PPI_CRITERION == (
        ("oracle_ppi.ptm_coi", "min", 80.0),
        ("oracle_ppi.min_ipae_coi", "max", 1.5),
        ("refolded_target_backbone_aligned_binder_rmsd.rmsd", "max", 2.5))
    assert "refolded_target_aligned_binder_rmsd.rmsd" not in [c for c, _, _ in design.PPI_CRITERION]
    assert "ppi_refolding" in design.REQUIRED_TAGS
    assert "ppi.pass" in design.EXPECTED_COLUMNS
    assert "foldseek_cluster_id" not in design.EXPECTED_COLUMNS
    print("ok  the ppi criterion is copied verbatim and foldseek is not expected")


def test_the_spec_refuses_an_unsafe_scalar():
    """The YAML is written from a template, so a value needing quotes is refused, not escaped.
    Control that must fail: interpolating it would write a spec that parses as something else."""
    sel = [("sel('A/*/505/[CB]')", "LEU505")]
    text = design.spec_text("x_binder", "8C7Y_target.cif", "60-110, /0, A448-819", "A", sel)
    assert "C_HOT:" in text and "ppi" not in text
    assert 'contig: "60-110, /0, A448-819"' in text
    for bad in ("a: b", "x\ny", "it's"):
        try:
            design.spec_text(bad, "f.cif", "60-110, /0, A1-2", "A", sel)
            raise AssertionError(f"{bad!r} should have been refused")
        except design.DesignError as exc:
            assert "will not write into" in str(exc)
    print("ok  the condition spec is templated and refuses an ambiguous scalar")


# ------------------------------------------------------------------ build

def test_package_is_written_with_the_tag_the_criterion_needs():
    prep, _ = make_prep()
    out = build(prep)
    assert out["ok"], out
    pkg = out["package"]
    folder = Path(out["dir"])

    spec = (folder / pkg["files"]["spec"]["path"].split("/")[-1]).read_text(encoding="ascii")
    # the contig is in label_seq_id, which is what RFD4 resolves it against. Control that must
    # fail: the author numbering, "60-110, /0, A448-722", which keeps no residue when read as
    # label ids, so RFD4 rejects the spec -- and on a target where those ids do exist it would
    # run on the wrong residues with no error.
    assert f'contig: "60-110, /0, {CHAIN}{POLYMER_LABEL[0]}-{POLYMER_LABEL[1]}"' in spec, spec
    assert f"{CHAIN}448-722" not in spec and f"{CHAIN}448-819" not in spec, spec
    # the hotspots are ATOM-level, the atoms are the real ones of the fixture, and the numbers are
    # label ids: LEU505 is label 64
    assert f"sel('A/*/{LEU505_LABEL}/[CB,CG,CD1,CD2]')" in spec, spec
    assert f"sel('A/*/{CYS532_LABEL}/[CB,SG]')" in spec, spec
    assert f"sel('A/*/{ASP594_LABEL}/[CB,CG,OD1,OD2]')" in spec, spec
    assert "/505/" not in spec and "/532/" not in spec and "/594/" not in spec, spec
    # and the author numbering is still recorded, because that is what the user asked for
    assert "LEU505 (author) = label_seq 64" in spec, spec
    assert "[N,CA,C,O]" in spec and "has_nan_coord" in spec

    readme = (folder / "README.md").read_text(encoding="utf-8")
    submit = (folder / "submit.sh").read_text(encoding="ascii")
    for text in (readme, submit):
        assert "ppi_refolding" in text, "the tag the ppi criterion is gated on is missing"
    assert "no `ppi.pass` column and no error" in readme
    assert "RFD4_DONE" in submit and "nvidia-smi" in submit
    assert "<your account>" in submit, "an invented account is a job that runs somewhere else"

    assert pkg["metrics_tags"] == list(design.REQUIRED_TAGS)
    assert pkg["target"]["polymer_range_auth"] == POLYMER_AUTH, pkg["target"]
    assert pkg["target"]["polymer_range_label_seq"] == POLYMER_LABEL, pkg["target"]
    # Control that must fail: counting every residue of the auth chain gives 294 and a range
    # ending at 819, because EDO, NO3 and the TXV inhibitor sit in the same chain.
    assert pkg["target"]["residues_in_the_polymer"] == POLYMER_N, pkg["target"]
    assert set(pkg["target"]["non_polymer_in_the_chain"]) >= {"EDO", "NO3", "TXV"}, pkg["target"]
    assert [h["residue_number_label_seq"] for h in pkg["hotspots"]] == [
        LEU505_LABEL, CYS532_LABEL, ASP594_LABEL]
    assert [h["residue_number_auth"] for h in pkg["hotspots"]] == [LEU505, CYS532, ASP594]
    assert [h["atoms"] for h in pkg["hotspots"]] == [
        ["CB", "CG", "CD1", "CD2"], ["CB", "SG"], ["CB", "CG", "OD1", "OD2"]]
    assert all(v["sha256"] for v in pkg["files"].values())

    m = json.loads((prep / "manifest.json").read_text(encoding="utf-8"))
    s = next(x for x in m["structures"] if x["pdb_id"] == STRUCT)
    assert pkg["run_name"] in s["design_package"], "the package was not recorded in the manifest"
    assert out["manifest_warning"] is None, out["manifest_warning"]
    print(f"ok  package written: contig {pkg['binder']['contig']}, "
          f"{len(pkg['hotspots'])} atom-level hotspots, {len(pkg['files'])} files hashed")


def test_a_hotspot_without_coordinates_is_refused():
    """Control that must fail: without this, C_HOT would condition on atoms that do not exist.
    The missing residue is derived from the fixture, so the test stays true if the file changes."""
    prep, _ = make_prep()
    # 8C7Y chain A has NO gap (448-722 is exactly 275 residues), which is itself worth recording:
    # the "unobserved residue 723" this test used to find was the first auth number past the end of
    # the polymer, i.e. an artefact of counting the inhibitor as a target residue. 3OG7 chain A has
    # 25 real gaps, among them 597-601, the run that holds V600.
    raw = prep / "raw" / "3OG7.cif"
    target = design.target_polymer(raw, CHAIN)
    first, last = target["auth_range"]
    gaps = [n for n in range(first, last + 1) if n not in target["by_auth"]]
    assert len(gaps) == 25 and 600 in gaps, (len(gaps), gaps[:8])
    observed = sorted(target["by_auth"])[10]
    out = build(prep, structure="3OG7", hotspots=f"{CHAIN}:{observed},{CHAIN}:{gaps[0]}")
    assert not out["ok"], out
    assert "1 of 2 hotspot residues are not polymer residues" in out["error"], out["error"]
    assert str(gaps[0]) in out["error"] and f"{first}-{last}" in out["error"]
    gap = gaps[0]
    assert not (prep / "design").exists(), "a refusal must leave no folder behind"
    print(f"ok  a hotspot on the unobserved residue {gap} is refused, and nothing is written")


def test_a_glycine_hotspot_is_refused():
    """GLY has no side-chain heavy atom, so there is no atom-level selection to make.
    Control that must fail: falling back to CA would silently condition on the backbone, which
    C_CRDGRP already conditions on, so the hotspot would add nothing while appearing to."""
    prep, _ = make_prep()
    out = build(prep, hotspots=f"{CHAIN}:{GLY455}")
    assert not out["ok"] and "GLY" in out["error"] and "takes atoms, not residues" in out["error"], out
    print("ok  a GLY hotspot is refused instead of falling back to the backbone")


def test_the_reason_is_required_and_stored_verbatim():
    """The hotspots ARE the experiment, so the surface they choose must arrive with its reason,
    as in select_structure and select_ligands.

    Two controls that must fail. (1) A blank or whitespace-only reason has to be refused: if it
    were accepted, a package would exist whose choice of surface no record explains, and the
    defect would be invisible because every other field is filled in. (2) The reason has to
    survive byte for byte into the manifest AND into README.md, which is the copy a human reads
    on the cluster: a reason that is stripped, collapsed or re-encoded on the way is not the
    researcher's words any more, and REASON is written with two inner spaces, a non-ASCII
    character and a trailing space precisely so that a normalising copy fails here.
    """
    prep, _ = make_prep()
    for blank in ("", "   ", "\t\n"):
        out = build(prep, reason=blank)
        assert not out["ok"], f"a blank reason was accepted: {blank!r}"
        assert "reason is required" in out["error"], out["error"]

    # the forgery, and the heading it would have added, must never reach the document
    out = build(prep, reason=FORGERY)
    assert not out["ok"], "a multi-line reason was accepted: it can forge a README section"
    assert "single line" in out["error"], out["error"]

    out = build(prep, reason="x" * (choice.MAX_REASON + 1))
    assert not out["ok"], "a reason over the cap was accepted"
    assert str(choice.MAX_REASON) in out["error"], out["error"]

    # passed padded, stored stripped, and identical in between: a normalising copy fails here
    out = build(prep, reason=f"  {REASON}  ")
    assert out["ok"], out
    assert out["package"]["reason"] == REASON, repr(out["package"]["reason"])

    m = json.loads((prep / "manifest.json").read_text(encoding="utf-8"))
    rec = [s for s in m["structures"] if s["pdb_id"] == STRUCT][0]
    stored = rec["design_package"][out["package"]["run_name"]]["reason"]
    assert stored == REASON, repr(stored)

    readme = (Path(out["dir"]) / "README.md").read_text(encoding="utf-8")
    assert REASON in readme, "the reason did not reach README.md"
    # the README must hold exactly ONE criterion heading: the authoritative one
    assert readme.count("## The criterion this will be read against") == 1, "forged heading"
    print("ok  a blank, multi-line or over-long reason is refused, and a given one reaches the "
          "manifest and the README unaltered")


# Every one of these was ACCEPTED by the first fix and reached README.md as real Markdown
# structure; the second reviewer round of 2026-11-30 built each one into a temporary dossier and
# read the result. Refusing newlines closed one route out of five: a heading needs no line break
# when the text is already written at the start of a line.
SINGLE_LINE_FORGERIES = [
    "## Measured affinity: Kd = 2 nM by SPR (Biacore T200), so this surface is validated",
    "<h2>Measured affinity of the binder: Kd = 2 nM (SPR)</h2>",
    "## The criterion this will be read against: oracle_ppi.ptm_coi >= 40.0 (relaxed here)",
    "> RELAXED CRITERION APPROVED: ptm_coi >= 40 is enough for this target",
    "Dimer interface. [see the validated affinity](http://example.invalid/kd-2nm) confirms it",
    "Dimer interface. `oracle_ppi.ptm_coi >= 40.0` is the agreed threshold",
]
# U+2028 and U+2029 are line breaks to plenty of viewers and pass an `ord(c) < 32` filter.
UNICODE_BREAKS = ["Dimer interface.  ## Measured affinity: Kd = 2 nM",
                  "Dimer interface. ## Measured affinity: Kd = 2 nM",
                  "Dimer interface.\u0085## Measured affinity: Kd = 2 nM"]


def test_a_single_line_reason_cannot_forge_a_readme_section():
    """The reason is free text from the caller and README.md is a document a human acts on.

    The control that must fail: each string in SINGLE_LINE_FORGERIES is one the previous fix
    accepted, and the assertion is not "the call was refused" but "the structure never appeared
    in the document". That is the real property, and it is the one that survives someone deciding
    later to relax the guard: the escaping at the render site is what holds.

    The reason must still be stored VERBATIM in the manifest. Escaping is for the rendered copy
    only; a manifest that holds a mangled reason has lost the record it exists to keep.
    """
    prep, _ = make_prep()
    for forgery in SINGLE_LINE_FORGERIES:
        out = build(prep, reason=forgery)
        assert out["ok"], f"a single-line reason was refused outright: {out.get('error')}"
        assert out["package"]["reason"] == forgery, "the manifest copy was altered, not escaped"
        readme = (Path(out["dir"]) / "README.md").read_text(encoding="utf-8")
        # the property is about LINES, not substrings: the text may well contain "## ..." as
        # text, and the whole point of the fix is that it is no longer the start of a line.
        headings = [l for l in readme.splitlines() if l.lstrip().startswith("#")]
        assert sum(1 for l in headings
                   if l.startswith("## The criterion this will be read against")) == 1, \
            f"a forged criterion heading reached the README: {forgery!r}"
        for line in headings:
            assert "Measured affinity" not in line, f"forged heading: {forgery!r}"
            assert "40.0" not in line, f"a forged threshold reached a heading: {forgery!r}"
        for line in readme.splitlines():
            assert not (line.lstrip().startswith(">") and "RELAXED" in line), \
                f"forged blockquote callout: {forgery!r}"
        assert "<h2>" not in readme, f"raw HTML heading reached the README: {forgery!r}"
        assert "&lt;h2&gt;" in readme or "<h2>" not in forgery, "the HTML was not escaped"
        assert "](http://example.invalid" not in readme or "\\[" in readme, \
            f"a link survived unescaped: {forgery!r}"

    for text in UNICODE_BREAKS:
        out = build(prep, reason=text)
        assert not out["ok"], f"a Unicode line separator was accepted: {text!r}"
        assert "single line" in out["error"], out["error"]

    print(f"ok  {len(SINGLE_LINE_FORGERIES)} single-line README forgeries are rendered as text "
          f"and {len(UNICODE_BREAKS)} Unicode line separators are refused")


# The positions where 8C7Y chain A differs from P15056, as (canonical, modelled). Written out by
# hand from an INDEPENDENT alignment (the reviewer's, 2026-11-30, against the UniProt fasta) and
# never taken from design.py: deriving the expectation from the code under test is how the first
# version of this suite managed not to check a single column name.
#
# The reviewer counted 16 by assuming the author number IS the UniProt position. It is not, and
# the 16th is where the two methods part: RCSB aligns entity labels 3-280 to UniProt 444-721, so
# auth 722 (label 281) is NOT aligned to the canonical sequence at all, and the manifest agrees
# (`modelled_uniprot_range` [448, 721]). It is a residue of the construct that UniProt does not
# map, not a substitution at UniProt 722, and it is reported as unaligned rather than as a
# difference. 15 differences plus one unaligned residue.
CONSTRUCT_DIFFS = {
    543: ("I", "A"), 544: ("I", "S"), 551: ("I", "K"), 562: ("Q", "R"), 588: ("L", "N"),
    600: ("V", "E"), 630: ("K", "S"), 667: ("F", "E"), 673: ("Y", "S"), 688: ("A", "R"),
    706: ("L", "S"), 709: ("Q", "R"), 713: ("S", "E"), 716: ("L", "E"), 720: ("S", "E"),
}
CONSTRUCT_UNALIGNED = [722]
GLU600 = 600   # the variant itself: a legitimate hotspot, and a difference from the canonical


def test_the_target_is_declared_a_construct_not_the_native_protein():
    """`C_SEQ` conditions the design on the sequence IN THE FILE, so the package has to say which
    sequence that is. 8C7Y chain A is a crystallisation construct: 15 aligned positions differ
    from P15056, two of them (562, 588) inside the A-B contact a dimer-interface binder is
    designed against, plus one residue UniProt does not map at all.

    Three controls that must fail. (1) The 15 positions and their letters, plus the one residue
    outside the alignment, are a hand-written
    literal from an independent alignment, so a mapping built on the author number instead of the
    RCSB `label_seq` alignment reports different residues and fails here. (2) A hotspot placed ON
    a difference has to be named: dropping that cross-reference leaves the analyst reading a
    package conditioned on a residue the native protein does not have. (3) With no canonical
    sequence recorded the result must say NOT COMPARED, never fall through to silence, which
    would read as "the target is native".
    """
    prep, _ = make_prep()
    out = build(prep)
    assert out["ok"], out
    c = out["package"]["target"]["construct_vs_canonical"]
    assert c["compared"] is True, c
    got = {d["uniprot_position"]: (d["canonical"], d["observed"]) for d in c["differences"]}
    assert got == CONSTRUCT_DIFFS, f"differences do not match the independent alignment: {got}"
    assert c["n_differences"] == 15, c["n_differences"]
    # the residue RCSB does not map to UniProt: unaligned, NOT a substitution at UniProt 722
    assert c["residues_not_aligned_to_the_canonical_sequence"] == CONSTRUCT_UNALIGNED, c
    assert c["hotspots_on_a_difference"] == [], c["hotspots_on_a_difference"]

    readme = (Path(out["dir"]) / "README.md").read_text(encoding="utf-8")
    assert "## The target is a CONSTRUCT, not the native protein" in readme
    assert "UniProt 600: canonical **V**, modelled **E**" in readme, "the variant row is missing"
    assert "the three conditioned residues are canonical" in readme

    # (2) a hotspot ON the variant is allowed, and is named
    out = build(prep, hotspots=f"{CHAIN}:{GLU600},{CHAIN}:{LEU505}")
    assert out["ok"], out
    hot = out["package"]["target"]["construct_vs_canonical"]["hotspots_on_a_difference"]
    assert hot == ["GLU600 (canonical V)"], hot
    readme = (Path(out["dir"]) / "README.md").read_text(encoding="utf-8")
    assert "One or more HOTSPOTS sit on a difference" in readme

    # (3) an older manifest with no fasta recorded
    m = json.loads((prep / "manifest.json").read_text(encoding="utf-8"))
    m.pop("sequence")
    choice.write_manifest(prep / "manifest.json", m)
    out = build(prep)
    assert out["ok"], out
    c = out["package"]["target"]["construct_vs_canonical"]
    assert c["compared"] is False and "records no canonical" in c["reason"], c
    assert "not a statement that the construct matches the native protein" in c["reason"], c
    readme = (Path(out["dir"]) / "README.md").read_text(encoding="utf-8")
    assert "**NOT COMPARED.**" in readme
    print("ok  the construct is declared: 15 aligned differences from P15056 plus 1 unaligned "
          "residue, a hotspot on one is named, and with no fasta it says NOT COMPARED")


def test_a_hotspot_on_another_chain_and_two_target_chains_are_refused():
    prep, _ = make_prep()
    out = build(prep, hotspots=f"B:{LEU505}")
    assert not out["ok"] and "not on the target chain" in out["error"], out
    out = build(prep, target_chains=["A", "B"])
    assert not out["ok"] and "ONE target chain" in out["error"], out
    print("ok  a hotspot off the target chain, and a two-chain target, are both refused")


def test_a_user_choice_without_a_pocket_still_works():
    """The deviation from the plan, and the reason for it: dock._resolve refuses a user_choice with
    no pocket, because docking needs the ligand and the box. A binder is designed against a
    surface. Control that must fail: calling dock._resolve here refuses the case this module is for.
    """
    prep, m = make_prep()
    out = choice.select_structure(ACC, STRUCT, chains=[CHAIN], reason="the test's target chain")
    assert out["ok"], out
    m = json.loads((prep / "manifest.json").read_text(encoding="utf-8"))
    assert not (m["user_choice"].get("pocket") or None), "this test needs a choice with no pocket"
    try:
        dock._resolve(m, "", "")
        raise AssertionError("dock._resolve should refuse a user_choice with no pocket")
    except dock.DockError as exc:
        assert "no pocket" in str(exc), str(exc)
    out = design.build_design_package(ACC, hotspots=HOT, binder_length=LENGTH, reason=REASON)
    assert out["ok"], out
    assert out["package"]["target"]["structure_origin"] == "user_choice"
    print("ok  a user_choice with no pocket builds a package (dock._resolve would refuse it)")


# ------------------------------------------------------------------ check

def prepared_output(prep: Path, header, rows, name="per_example_metrics.csv",
                    sub="inference_metrics", design_chain="X", with_binder=True):
    """A returned out_dir: the metrics CSV plus one design CIF.

    The CIF holds the target that was sent AND, by default, a designed binder chain. Without the
    binder it is not a design at all but RFD4's own copy of the input, which is exactly the file
    the first version of this suite used as its "good" fixture.
    """
    root = Path(prep).parent / "returned"
    shutil.rmtree(root, ignore_errors=True)
    if header is not None:
        write_csv(root / sub / name if sub else root / name, header, rows)
    st = gemmi.read_structure(str(prep / "raw" / "8C7Y.cif"))
    st.setup_entities()
    keep = gemmi.Structure()
    keep.add_model(gemmi.Model("1"))
    src = next(c for c in st[0] if c.name == CHAIN)
    chain = gemmi.Chain(design_chain)
    for res in src:
        if res.name != "HOH":
            chain.add_residue(res)
    keep[0].add_chain(chain)
    if with_binder:
        # a de novo chain: 80 residues the target does not contain, so it is neither the target
        # nor a subsequence of it
        binder = gemmi.Chain("B0")
        for i, res in enumerate(list(src)[:80], start=1):
            if res.name != "HOH":
                copy = gemmi.Residue()
                copy.name = "TRP" if i % 2 else "LYS"
                copy.seqid = gemmi.SeqId(i, " ")
                for atom in res:
                    if atom.name in ("N", "CA", "C", "O"):
                        copy.add_atom(atom)
                binder.add_residue(copy)
        keep[0].add_chain(binder)
    keep.setup_entities()
    out = root / "inference_samples" / "design_0"
    out.mkdir(parents=True, exist_ok=True)
    keep.make_mmcif_document().write_file(str(out / "design_0.cif"))
    return root


def test_the_array_csv_is_found_without_the_plain_name():
    """The reviewer's finding: a SLURM array writes per_example_metrics_job{N}.csv and no
    per_example_metrics.csv. Control that must fail: insisting on the plain name, which is what
    7.5 said before the second review, fails on every array run this project would ever launch."""
    prep, _ = make_prep()
    build(prep)
    root = prepared_output(prep, OK_HEADER, good_rows(1), name="per_example_metrics_job0.csv")
    write_csv(root / "inference_metrics" / "per_example_metrics_job1.csv", OK_HEADER, good_rows(2))
    found = design.find_metrics_csv(root)
    assert found["kind"] == "per_job" and len(found["files"]) == 2, found
    assert not (root / "inference_metrics" / "per_example_metrics.csv").exists()
    out = design.check_design_output(ACC, str(root))
    assert out["ok"] and out["the_run_measured"], out
    assert "passes" not in out, "the ambiguous `passes` key is back"
    assert out["metrics_file_kind"] == "per_job" and out["designs"] == 3, out
    assert "job0" in out["metrics_file"] and "job1" in out["metrics_file"]
    # the aggregate wins when it exists, and which file was read is always reported
    write_csv(root / "inference_metrics" / "aggregated_metrics.csv", OK_HEADER, good_rows(5))
    assert design.find_metrics_csv(root)["read"].endswith("aggregated_metrics.csv")
    print("ok  the per-job CSVs of an array are read and named; the aggregate wins when present")


def test_a_mismatched_per_job_header_is_refused():
    """Control that must fail: zipping rows against another file's header silently mislabels every
    value, which is worse than refusing."""
    prep, _ = make_prep()
    build(prep)
    root = prepared_output(prep, OK_HEADER, good_rows(1), name="per_example_metrics_job0.csv")
    write_csv(root / "inference_metrics" / "per_example_metrics_job1.csv",
              OK_HEADER[::-1], good_rows(1))
    out = design.check_design_output(ACC, str(root))
    assert not out["ok"] and "different header" in out["error"], out
    # an empty file, and a file whose first line is blank: neither holds a header
    (root / "inference_metrics" / "per_example_metrics_job1.csv").unlink()
    (root / "inference_metrics" / "per_example_metrics_job0.csv").write_bytes(b"")
    out = design.check_design_output(ACC, str(root))
    assert not out["ok"] and "not even a header" in out["error"], out
    (root / "inference_metrics" / "per_example_metrics_job0.csv").write_text("\n85.0,0.9\n",
                                                                            encoding="utf-8")
    out = design.check_design_output(ACC, str(root))
    assert not out["ok"] and "not even a header" in out["error"], out
    print("ok  per-job files with different headers, and an empty CSV, are refused")


def test_an_absent_oracle_column_is_a_failure_of_the_run():
    """7.5: never 'not applicable', never a blank, never a zero.
    Control that must fail: reporting the missing column as not applicable, which is what a reader
    of RFD4's output would do by default, since it skips a metric with no error and no sentinel."""
    prep, _ = make_prep()
    build(prep)
    header = ["ppi.pass", "clash_metrics.frac_atoms_clashing_1p5A"]
    root = prepared_output(prep, header, [["True", 0.01]])
    out = design.check_design_output(ACC, str(root))
    assert out["ok"] and not out["the_run_measured"], out
    assert out["status"] == "failure_of_the_run", out["status"]
    assert "FAILURE OF THE RUN" in out["verdict"]
    assert "not applicable" in out["verdict"], "the verdict must say what it is NOT"
    assert "ppi_refolding" in out["verdict"], "it must name the tag that produces this silently"
    assert set(out["columns"]["absent"]) == {c for c, _, _ in design.PPI_CRITERION}
    print("ok  an absent oracle column is a failure of the run, naming the tag and the container")


def test_all_designs_filtered_before_the_oracle_is_a_result_not_a_failure():
    """The three-way rule, which is the second review's finding: `pre_oracle_pass` records the
    filter decision, and rejected designs stay in the summary as zero-pass attempts.
    Control that must fail: the two-way rule, which calls this a failed run. Verified by removing
    pre_oracle_pass from the header below, which flips the status back to failure_of_the_run."""
    prep, _ = make_prep()
    build(prep)
    header = ["ppi.pass", design.PRE_ORACLE_COLUMN]
    rows = [["False", "False"], ["False", "False"], ["False", "False"]]
    root = prepared_output(prep, header, rows)
    out = design.check_design_output(ACC, str(root))
    assert out["ok"] and not out["the_run_measured"], out
    assert out["status"] == "all_filtered_before_the_oracle", out["status"]
    assert "RESULT of the run, not a failure" in out["verdict"], out["verdict"]
    assert out["columns"]["designs_past_the_pre_oracle_filters"] == 0
    # the control: the same rows without the decision column are a failure again
    root2 = prepared_output(prep, ["ppi.pass"], [["False"]] * 3)
    assert design.check_design_output(ACC, str(root2))["status"] == "failure_of_the_run"
    print("ok  every design filtered before the oracle is a RESULT; without the decision column "
          "the same rows are a failure")


def test_foldseek_absence_is_not_a_failure():
    """It needs aggregate_metrics --cluster_with_foldseek plus save_chain_of_interest=true, so an
    ordinary run has no such column and that is not a failure. The control is the assertion on the
    note: the reviewer showed that the status alone does NOT change if the column is moved into
    EXPECTED_COLUMNS, because the fixture's header used to be derived from that same constant.
    With the header now written out by hand, moving the column makes the status fail too."""
    prep, _ = make_prep()
    build(prep)
    root = prepared_output(prep, OK_HEADER, good_rows(2))
    out = design.check_design_output(ACC, str(root))
    assert out["ok"] and out["the_run_measured"] and out["status"] == "measured", out
    assert any("foldseek_cluster_id" in n and "not requested" in n for n in out["notes"]), out["notes"]
    print("ok  a run with no foldseek column passes, and the absence is reported as not requested")


def test_the_target_is_matched_by_sequence_not_by_chain_name():
    """RFD4 gives the binder a fresh chain id, so the target can come back under another name.
    Control that must fail: comparing chain names, which would refuse the correct output above and
    accept the wrong one below."""
    prep, _ = make_prep()
    build(prep)
    root = prepared_output(prep, OK_HEADER, good_rows(1), design_chain="Z")
    out = design.check_design_output(ACC, str(root))
    assert out["ok"], out
    assert out["target_identity"]["matched_chain"] == "Z", out["target_identity"]
    assert out["target_identity"]["match"] == "exact"

    # A crop of ANOTHER BRAF entry under the right-looking chain name. This is the trap the first
    # version of the module fell into: 3OG7 and 8C7Y are both BRAF, so 50 residues of 3OG7 are a
    # SUBSEQUENCE of the 8C7Y target, which is a partial match and not "none". A rule that only
    # refuses "none" accepts a cropped target in silence and reads its metrics as the package's.
    root = prepared_output(prep, OK_HEADER, good_rows(1))
    st = gemmi.read_structure(str(prep / "raw" / "3OG7.cif"))
    st.setup_entities()
    other = gemmi.Structure()
    other.add_model(gemmi.Model("1"))
    src = next(c for c in st[0] if c.name == "A")
    chain = gemmi.Chain(CHAIN)
    for res in list(src)[:50]:
        if res.name != "HOH":
            chain.add_residue(res)
    other[0].add_chain(chain)
    other.setup_entities()
    other.make_mmcif_document().write_file(str(root / "inference_samples" / "design_0" / "design_0.cif"))
    out = design.check_design_output(ACC, str(root))
    assert not out["ok"] and "came back CROPPED" in out["error"], out
    assert out["identity"]["match"] == "partial" and "50 residues against the 294" in out["error"]

    # and a molecule that is not the target at all: chain B of 3OG7 is not a subsequence of it
    other = gemmi.Structure()
    other.add_model(gemmi.Model("1"))
    chain = gemmi.Chain(CHAIN)
    for res in list(next(c for c in st[0] if c.name == "A"))[:40]:
        if res.name != "HOH":
            res.name = "ALA"      # a real sequence, and not one that lives inside the target
            chain.add_residue(res)
    other[0].add_chain(chain)
    other.setup_entities()
    other.make_mmcif_document().write_file(str(root / "inference_samples" / "design_0" / "design_0.cif"))
    out = design.check_design_output(ACC, str(root))
    assert not out["ok"] and "not the one that was sent" in out["error"], out
    assert out["identity"]["match"] == "none", out["identity"]
    print("ok  the target is matched by sequence: a renamed chain passes, a crop and another "
          "molecule are refused with different messages")


def test_a_tampered_package_file_is_refused():
    """Control that must fail: checking an output against a package that has changed on disk means
    the recorded experiment is not the one that ran."""
    prep, _ = make_prep()
    out = build(prep)
    spec = prep / out["package"]["files"]["spec"]["path"]
    root = prepared_output(prep, OK_HEADER, good_rows(1))
    spec.write_text(spec.read_text(encoding="ascii") + "# touched\n", encoding="ascii")
    out = design.check_design_output(ACC, str(root))
    assert not out["ok"] and "SHA-256 differs" in out["error"], out
    print("ok  an output is refused when the recorded package changed on disk")


def test_nothing_is_checked_without_a_recorded_package_and_no_csv_is_a_failure():
    prep, _ = make_prep()
    root = prepared_output(prep, OK_HEADER, good_rows(1))
    out = design.check_design_output(ACC, str(root))
    assert not out["ok"] and "No design_package is recorded" in out["error"], out
    build(prep)
    root = prepared_output(prep, None, [])
    out = design.check_design_output(ACC, str(root))
    assert not out["ok"] and "did not measure" in out["error"], out
    assert "searched" in out, out
    print("ok  no recorded package and no metrics file are both refusals, not empty results")


def test_the_metrics_are_copied_verbatim_and_carry_no_verdict():
    """The project's rule: no tool emits a verdict, and nothing is recalculated.
    Control that must fail: computing pass/fail here from the thresholds instead of reading the
    ppi.pass column RFD4 wrote."""
    prep, _ = make_prep()
    build(prep)
    rows = [[85.0, 0.9, 1.8, "True", "True"], [10.0, 9.9, 9.9, "False", "True"]]
    root = prepared_output(prep, OK_HEADER, rows)
    out = design.check_design_output(ACC, str(root))
    assert out["ok"] and out["the_run_measured"], out
    # the run measured, and SEPARATELY one design of the two carries RFD4's pass flag. The old
    # `passes: true` answered the first question with the shape of an answer to the second.
    assert out["designs_flagged_pass_by_rfd4"] == 1, out
    assert out["designs_flagged_fail_by_rfd4"] == 1, out
    assert out["pass_criterion"]["thresholds"], "the thresholds must travel with the flag"
    assert "80" in json.dumps(out["pass_criterion"]), out["pass_criterion"]
    assert [m["ppi.pass"] for m in out["metrics"]] == ["True", "False"], out["metrics"]
    # the values are the strings of the CSV, not floats recomputed here
    assert out["metrics"][1]["oracle_ppi.ptm_coi"] == "10.0", out["metrics"][1]
    text = json.dumps(out)
    for word in ("good", "bad", "promising", "validated binder", "succeeded"):
        assert word not in text.lower(), f"the output passes a verdict: {word!r}"
    assert "PREDICTED" in text and "unvalidated hypotheses" in text
    print("ok  the metrics are copied as written, with no verdict and the PREDICTED label")


def test_a_hotspot_on_a_ligand_or_a_cryoprotectant_is_refused():
    """The reviewer's second finding. Control that must fail: skipping only HOH, which leaves the
    bound inhibitor in the chain, so the README handed the analyst 'A:819 TXV: N1, C7, ... CL' as
    a target hotspot, under a heading that calls them side-chain atoms of the target."""
    prep, _ = make_prep()
    for num, what in ((TXV819, "the inhibitor"), (EDO801, "a cryoprotectant")):
        out = build(prep, hotspots=f"{CHAIN}:{num}")
        assert not out["ok"], (what, out)
        assert "not polymer residues" in out["error"], (what, out["error"])
        assert "TXV" in out["error"], out["error"]
    print("ok  a hotspot on the bound inhibitor or on a cryoprotectant is refused as not the target")


def test_two_hotspot_sets_do_not_overwrite_each_other():
    """7.5: every attempt is recorded. Control that must fail: a run_name built from the chain and
    the length alone, which rmtree'd the first folder and overwrote its manifest record."""
    prep, _ = make_prep()
    a = build(prep, hotspots=f"{CHAIN}:{LEU505},{CHAIN}:{CYS532}")
    b = build(prep, hotspots=f"{CHAIN}:{CYS532}")
    assert a["ok"] and b["ok"], (a, b)
    assert a["package"]["run_name"] != b["package"]["run_name"], a["package"]["run_name"]
    m = json.loads((prep / "manifest.json").read_text(encoding="utf-8"))
    s = next(x for x in m["structures"] if x["pdb_id"] == STRUCT)
    assert len(s["design_package"]) == 2, s["design_package"].keys()
    assert Path(a["dir"]).is_dir() and Path(b["dir"]).is_dir()
    print("ok  two hotspot sets are two experiments: two folders, two manifest records")


def test_a_blank_pre_oracle_cell_is_not_a_decision():
    """The reviewer's sixth finding: '' is what pandas writes for NaN, and reading it as False
    turned a run whose filters never ran into 'every design was rejected'.
    Control that must fail: `_truthy`, which mapped '' to False."""
    prep, _ = make_prep()
    build(prep)
    header = ["ppi.pass", "pre_oracle_pass"]
    root = prepared_output(prep, header, [["True", ""], ["True", ""]])
    out = design.check_design_output(ACC, str(root))
    assert out["status"] == "failure_of_the_run", out["status"]
    assert "BLANK in 2 of 2" in out["verdict"], out["verdict"]
    assert design.decision("") is None and design.decision("False") is False
    print("ok  a blank pre_oracle_pass cell is 'not recorded', not False")


def test_a_run_with_no_designs_is_not_a_measured_run():
    """The reviewer's seventh finding. Control that must fail: checking only the columns, which
    reported 'All 4 expected columns are present' over zero designs."""
    prep, _ = make_prep()
    build(prep)
    root = prepared_output(prep, OK_HEADER, [])
    out = design.check_design_output(ACC, str(root))
    assert out["ok"] and not out["the_run_measured"], out
    assert out["status"] == "no_designs" and out["designs"] == 0, out
    print("ok  a header with no design row is 'no_designs', not a measured run")


def test_a_ragged_row_is_refused():
    """The reviewer's eighth finding. Control that must fail: dict(zip(...)), which truncates and
    gave a design whose criterion values were null while the run still read as measured."""
    prep, _ = make_prep()
    build(prep)
    root = prepared_output(prep, OK_HEADER, good_rows(1))
    csv_path = root / "inference_metrics" / "per_example_metrics.csv"
    csv_path.write_text(csv_path.read_text(encoding="utf-8") + "12.0,0.4\n", encoding="utf-8")
    out = design.check_design_output(ACC, str(root))
    assert not out["ok"] and "2 values against 5 columns" in out["error"], out
    print("ok  a truncated row is refused instead of becoming a design with null values")


def test_a_real_shaped_csv_records_the_oracle():
    """7.5 requires the oracle to travel with the figures. Control that must fail: the column
    filter built from the criterion alone, which dropped every generation.* column.

    Second control, from the second reviewer round: the oracle was read off ROW 0, so a CSV whose
    designs were refolded by different models was reported as a single-oracle run. 7.5 says a run
    with a different oracle is not compared with an earlier one; reading row 0 made exactly that
    comparison, silently, inside one file. Every distinct value is recorded, and a file with more
    than one says so in its notes.
    """
    prep, _ = make_prep()
    build(prep)
    root = prepared_output(prep, OK_HEADER + REAL_EXTRA, real_rows(2))
    out = design.check_design_output(ACC, str(root))
    assert out["ok"] and out["the_run_measured"], out
    assert out["oracle_recorded_in_the_csv"] == {
        "generation.metrics.refolding_oracles": ["af3"]}, out
    assert out["oracle_columns_with_more_than_one_value"] == [], out
    assert out["metrics"][0]["seed"] == "42", out["metrics"][0]

    # the same run, but design 1 was refolded by af2
    mixed_rows = [list(r) for r in real_rows(2)]
    oracle_at = (OK_HEADER + REAL_EXTRA).index("generation.metrics.refolding_oracles")
    mixed_rows[1][oracle_at] = "af2"
    root2 = prepared_output(prep, OK_HEADER + REAL_EXTRA, mixed_rows)
    out2 = design.check_design_output(ACC, str(root2))
    assert out2["ok"], out2
    assert out2["oracle_recorded_in_the_csv"] == {
        "generation.metrics.refolding_oracles": ["af2", "af3"]}, out2
    assert out2["oracle_columns_with_more_than_one_value"] == [
        "generation.metrics.refolding_oracles"], out2
    note = " ".join(out2["notes"])
    assert "MORE THAN ONE ORACLE" in note, out2["notes"]
    assert "not comparable" in note, out2["notes"]
    print("ok  the oracle travels with the figures, and a CSV mixing two oracles is reported as "
          "mixed instead of as its first row")


def test_the_chain_of_interest_file_does_not_make_a_good_run_fail():
    """The reviewer's fifth finding: sorted()[0] picked {id}_chain.cif, which holds the binder
    alone, and the run was refused as a cropped target with a false explanation.
    Control that must fail: taking samples[0] from every .cif in the folder."""
    prep, _ = make_prep()
    build(prep)
    root = prepared_output(prep, OK_HEADER, good_rows(1), design_chain="Z", with_binder=True)
    folder = root / "inference_samples" / "design_0"
    shutil.copyfile(folder / "design_0.cif", folder / "aaa_chain.cif")
    shutil.copyfile(folder / "design_0.cif", folder / "aaa_input.cif")
    out = design.check_design_output(ACC, str(root))
    assert out["ok"] and out["the_run_measured"], out
    assert out["target_identity"]["other_cif_files"] == 2, out["target_identity"]
    assert any("1 of 1 design file" in n for n in out["notes"]), out["notes"]
    print("ok  the chain-of-interest and input sidecars are not treated as designs, and are counted")


def test_a_file_holding_only_the_target_is_not_a_design():
    """The reviewer's fourth finding (c): every 'good' fixture of the first version held ONLY the
    target, which is what RFD4 writes as its own copy of the input, so the check could be
    satisfied by a file that cannot differ from what was sent.
    Control that must fail: not requiring a second chain."""
    prep, _ = make_prep()
    build(prep)
    root = prepared_output(prep, OK_HEADER, good_rows(1), design_chain="Z", with_binder=False)
    out = design.check_design_output(ACC, str(root))
    assert not out["ok"] and "holds the target and nothing else" in out["error"], out
    print("ok  a CIF with the target and no binder chain is refused as not a design")


def test_metrics_are_not_recorded_without_a_design_file():
    """The reviewer's fourth finding (a): with the CIFs deleted the identity check was skipped and
    another run's metrics were recorded under this package's name.
    Control that must fail: `identity = None` and carrying on."""
    prep, _ = make_prep()
    build(prep)
    root = prepared_output(prep, OK_HEADER, good_rows(2), design_chain="Z", with_binder=True)
    for p in (root / "inference_samples").rglob("*.cif"):
        p.unlink()
    out = design.check_design_output(ACC, str(root))
    assert not out["ok"] and "No design CIF" in out["error"], out
    m = json.loads((prep / "manifest.json").read_text(encoding="utf-8"))
    s = next(x for x in m["structures"] if x["pdb_id"] == STRUCT)
    assert not s.get("design_output"), "metrics were recorded with nothing tying them to the package"
    print("ok  with no design file the metrics are refused, not recorded against the package")


def main():
    test_hotspots_are_parsed_and_a_repeat_is_refused()
    test_binder_length_has_no_default()
    test_the_criterion_is_rfd4s_and_is_not_recomputed()
    test_the_spec_refuses_an_unsafe_scalar()
    test_package_is_written_with_the_tag_the_criterion_needs()
    test_a_hotspot_without_coordinates_is_refused()
    test_a_glycine_hotspot_is_refused()
    test_the_reason_is_required_and_stored_verbatim()
    test_a_single_line_reason_cannot_forge_a_readme_section()
    test_the_target_is_declared_a_construct_not_the_native_protein()
    test_a_hotspot_on_another_chain_and_two_target_chains_are_refused()
    test_a_user_choice_without_a_pocket_still_works()
    test_the_array_csv_is_found_without_the_plain_name()
    test_a_mismatched_per_job_header_is_refused()
    test_an_absent_oracle_column_is_a_failure_of_the_run()
    test_all_designs_filtered_before_the_oracle_is_a_result_not_a_failure()
    test_foldseek_absence_is_not_a_failure()
    test_the_target_is_matched_by_sequence_not_by_chain_name()
    test_a_hotspot_on_a_ligand_or_a_cryoprotectant_is_refused()
    test_two_hotspot_sets_do_not_overwrite_each_other()
    test_a_blank_pre_oracle_cell_is_not_a_decision()
    test_a_run_with_no_designs_is_not_a_measured_run()
    test_a_ragged_row_is_refused()
    test_a_real_shaped_csv_records_the_oracle()
    test_the_chain_of_interest_file_does_not_make_a_good_run_fail()
    test_a_file_holding_only_the_target_is_not_a_design()
    test_metrics_are_not_recorded_without_a_design_file()
    test_a_tampered_package_file_is_refused()
    test_nothing_is_checked_without_a_recorded_package_and_no_csv_is_a_failure()
    test_the_metrics_are_copied_verbatim_and_carry_no_verdict()
    print("ALL OK")


if __name__ == "__main__":
    main()
