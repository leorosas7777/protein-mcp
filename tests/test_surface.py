"""Offline tests for protein_mcp/files/surface.py (the burial proxy that chose the hotspots).

Run: uv run python tests/test_surface.py

The expected numbers are NOT derived from the module under test. They come from two independent
computations of 2026-11-30: the throwaway script that originally chose the hotspots of the first
design package, and the reviewer's reimplementation, which agreed on 24.6 / 41.0 / 59.2 only
after the conventions were made explicit.

The controls are computed HERE, by `independent()` below, which is a second implementation of the
method with each convention switchable. The first version of this file asserted instead that the
module does not return 34.4 or 60.0, directly after asserting that it returns 24.6 and 59.2 -
assertions that cannot fail, because the equality above them already implies them. The second
reviewer round of 2026-11-30 said so, and it was right: those were decorations, not controls. A
control has to be a number this suite computes for itself from a different piece of code.

That round also corrected a figure recorded in three places: probe-only exclusion gives 34.3, not
34.4. 34.4 needs probe-only exclusion AND counting altloc duplicates, so quoting it as the
evidence for the exclusion convention silently folded in a second one.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

from protein_mcp.files import surface  # noqa: E402

FIX = Path(__file__).parent / "fixtures" / "prep"
CIF = FIX / "8C7Y.cif.gz"

# chain A of 8C7Y, author numbering -> burial proxy, from the two independent computations
EXPECTED = {509: 24.6, 511: 41.0, 515: 59.2, 510: 69.2, 517: 73.5, 508: 88.7, 516: 96.4,
            463: 56.2}
GLY = 593          # no side-chain heavy atom
BACKBONE = {"N", "CA", "C", "O", "OXT"}


def by_num(result):
    return {r["residue_number_auth"]: r for r in result["residues"]}


def independent(num, chain="A", cutoff=8.0, *, one_chain=True, polymer_only=True,
                whole_residue=True, collapse_altloc=True, average=True):
    """A second implementation of the burial proxy, with every convention switchable.

    Deliberately NOT a call into `surface`: it is written from gemmi directly so that the numbers
    it produces are evidence about the method, not an echo of the module. Each keyword set to
    False is one convention dropped, which is how the controls below get their figures.
    """
    import gemmi

    st = gemmi.read_structure(str(CIF))
    st.setup_entities()
    st.remove_hydrogens()
    model = st[0]

    def heavy(res):
        out, seen = [], set()
        for atom in res:
            name = atom.name.strip().upper()
            if atom.element.is_hydrogen or not name:
                continue
            if collapse_altloc:
                if name in seen:
                    continue
                seen.add(name)
            out.append(atom)
        return out

    chains = [c for c in model if (c.name == chain if one_chain else True)]
    pool, target = [], None
    for ch in chains:
        residues = list(ch.get_polymer()) if polymer_only else list(ch)
        for res in residues:
            for atom in heavy(res):
                pool.append((res, atom))
            if ch.name == chain and res.seqid.num == num:
                target = res
    assert target is not None, f"{num} not found in chain {chain}"

    side = [a for a in heavy(target) if a.name.strip().upper() not in BACKBONE]
    total = 0
    for probe in side:
        for (other, candidate) in pool:
            skip = (other is target) if whole_residue else (candidate is probe)
            if skip:
                continue
            if probe.pos.dist(candidate.pos) <= cutoff:
                total += 1
    return round(total / len(side), 1) if average else float(total)


def test_the_recorded_figures_are_reproduced():
    """The whole reason this module exists: the numbers in the record must come back.

    `independent()` is asked for the same residues, so the agreement is between two separate
    implementations rather than between the module and a list copied out of its own output.
    """
    out = surface.surface_burial(CIF, "A", list(EXPECTED) + [GLY])
    assert out["ok"], out
    rows = by_num(out)
    for num, want in EXPECTED.items():
        got = rows[num]["burial_proxy"]
        assert got == want, f"{num}: {got} != {want}"
        mine = independent(num)
        assert mine == want, f"{num}: the independent implementation gives {mine}, not {want}"
    assert out["range"] == [24.6, 96.4], out["range"]
    print("ok  the recorded figures are reproduced, and a second implementation agrees")


def test_each_convention_changes_the_number_and_the_module_has_the_right_one():
    """The real controls: every figure here is computed by `independent()`, not asserted blind.

    One convention dropped at a time, each giving a number the module must NOT return. These are
    the numbers `METHOD` quotes, so this test is also what keeps that text honest - including the
    correction of the second round, that probe-only exclusion gives 34.3 and not the 34.4 three
    places in this project used to record.
    """
    right = independent(509)
    assert right == 24.6, right
    wrong = {
        "the pool was both chains' polymers, so the dimer partner buried the interface":
            independent(509, one_chain=False),
        "the pool was every atom in the file":
            independent(509, one_chain=False, polymer_only=False),
        "the pool included ligands, ions and solvent of the chain":
            independent(509, polymer_only=False),
        "only the probe atom was excluded, not the whole residue":
            independent(509, whole_residue=False),
        "altloc duplicates were counted":
            independent(509, collapse_altloc=False),
        "the count was a total, not an average per side-chain atom":
            independent(509, average=False),
    }
    got = by_num(surface.surface_burial(CIF, "A", [509]))[509]["burial_proxy"]
    for why, value in wrong.items():
        assert value != right, f"dropping a convention changed nothing: {why}"
        assert got != value, f"{why} (got {got})"
    # the figures METHOD quotes, each one computed here
    assert wrong["the pool was both chains' polymers, so the dimer partner buried the "
                 "interface"] == 93.4
    assert wrong["the pool was every atom in the file"] == 103.1
    assert wrong["the pool included ligands, ions and solvent of the chain"] == 30.3
    assert wrong["only the probe atom was excluded, not the whole residue"] == 34.3
    assert wrong["altloc duplicates were counted"] == 24.7
    assert wrong["the count was a total, not an average per side-chain atom"] == 172.0
    assert independent(515, collapse_altloc=False) == 60.0
    # and the 34.4 of the record is what TWO broken conventions give, which is why it was wrong
    # to offer it as the evidence for one of them
    assert independent(509, whole_residue=False, collapse_altloc=False) == 34.4
    method = surface.METHOD.format(cutoff=8.0)
    for figure in ("93.4", "103.1", "30.3", "34.3", "24.7", "172.0", "60.0", "24.6"):
        assert figure in method, f"METHOD does not quote {figure}"
    assert "34.4" not in method, "METHOD still quotes the figure the second round corrected"
    print(f"ok  each convention changes the answer ({right} right; "
          f"{', '.join(str(v) for v in wrong.values())} wrong) and METHOD quotes these figures")


def test_a_residue_without_a_side_chain_has_no_number():
    """GLY gets None, never 0: a 0 would sort first and read as maximally exposed."""
    out = surface.surface_burial(CIF, "A", [GLY, 509])
    rows = by_num(out)
    assert rows[GLY]["burial_proxy"] is None, rows[GLY]
    assert rows[GLY]["side_chain_heavy_atoms"] == 0, rows[GLY]
    assert "0 would" in rows[GLY]["reason"], rows[GLY]
    assert out["residues_without_a_side_chain"] == [GLY], out
    # and it sorts last, not first
    assert out["residues"][-1]["residue_number_auth"] == GLY, out["residues"][-1]
    print("ok  a residue with no side chain gets None and sorts last, never 0 first")


def test_the_neighbour_pool_is_one_chain_and_that_changes_the_answer():
    """The control that protects the decision this module was written for.

    8C7Y holds two copies of the kinase domain. If the partner chain's atoms were in the pool,
    the residues of the A-B interface would look BURIED precisely because the partner sits on
    them, which inverts the answer for anyone choosing a surface to design against. ARG509 is an
    interface residue, so its proxy over chain A must be far lower than over A+B.

    The first version of this test asserted that and never computed an A+B pool; its only
    assertion was a cross-copy comparison that survived every mutation the second reviewer round
    applied, including the all-chain pool. The A+B figure is computed here now.
    """
    out = surface.surface_burial(CIF, "A", [509])
    a = by_num(out)[509]["burial_proxy"]
    both = independent(509, one_chain=False)
    assert a == 24.6, a
    assert both == 93.4, both
    assert both > 3 * a, f"A {a} vs A+B {both}: the partner chain barely changed the answer"
    assert "chain A only" in out["neighbour_pool"], out["neighbour_pool"]
    assert "only its polymer" in out["neighbour_pool"], out["neighbour_pool"]
    # the same residue of the other copy is a real, independent measurement of the same site
    b = by_num(surface.surface_burial(CIF, "B", [509]))[509]["burial_proxy"]
    assert b is not None and abs(a - b) < 15, f"A {a} vs B {b}: the two copies disagree wildly"
    print(f"ok  the pool is one chain's polymer (ARG509: {a} in A, {b} in the other copy, "
          f"{both} if the partner chain is counted)")


def test_it_emits_no_verdict_and_declares_its_method():
    """7.1's vocabulary: this is CALCULATED, never MEASURED, and it is not SASA."""
    out = surface.surface_burial(CIF, "A", [509, 511])
    assert out["method"].startswith("CALCULATED, not measured"), out["method"]
    assert "NOT SASA" in out["method"], out["method"]
    assert "8.0 A" in out["method"], out["method"]
    # the verdict check is over the per-residue ROWS, which is where a verdict would do harm.
    # The notes are where the disclaimer lives, so they legitimately contain "recommended".
    rows = str(out["residues"]).lower()
    for word in ("exposed enough", "recommend", "pass", "fail", "good", "suitable", "best"):
        assert word not in rows, f"a residue row carries a verdict: {word!r}"
    assert "no residue is recommended" in " ".join(out["notes"]), out["notes"]
    # the selection is always reported as "N of total", the rule of this project
    assert "of 275 polymer residues" in out["selection"], out["selection"]
    print("ok  the result is labelled CALCULATED, says it is not SASA, and emits no verdict")


def test_refusals():
    out = surface.surface_burial(CIF, "A", [509, 99999])
    assert "99999" in out["selection"], out["selection"]
    for chain, msg in (("Z", "is not in"),):
        try:
            surface.surface_burial(CIF, chain, [509])
            raise AssertionError(f"chain {chain} should have been refused")
        except ValueError as exc:
            assert msg in str(exc), str(exc)
    print("ok  a residue not in the polymer is named in the selection, a missing chain refused")


def main():
    test_the_recorded_figures_are_reproduced()
    test_each_convention_changes_the_number_and_the_module_has_the_right_one()
    test_a_residue_without_a_side_chain_has_no_number()
    test_the_neighbour_pool_is_one_chain_and_that_changes_the_answer()
    test_it_emits_no_verdict_and_declares_its_method()
    test_refusals()
    print("ALL OK")


if __name__ == "__main__":
    main()
