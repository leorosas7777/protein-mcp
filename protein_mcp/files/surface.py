"""surface_burial: how exposed a residue's side chain is, as a reproducible neighbour count.

Written on 2026-11-30 because the figures that chose the hotspots of the first real design
package (ESTADO_PROYECTO.md section 8, task 12) came from a throwaway script that was not in the
repository. The reviewer could not reproduce them from the prose that described them: implemented
literally, "protein heavy atoms within 8 A of each side-chain heavy atom" gives 34.3 for ARG509
of 8C7Y, not the 24.6 that was recorded. FOUR conventions were missing, and they are written
into this module's docstrings and into its result so that the numbers can be regenerated.

The 34.4 this module used to quote was itself wrong: the second reviewer round showed that 34.4
needs TWO broken conventions (probe-only exclusion AND counting altloc duplicates), while
probe-only alone gives 34.3. A number offered as the evidence for one convention must be the
number that convention alone produces, so it was corrected.

**It is a NEIGHBOUR COUNT, not SASA.** This project has no solvent-accessible-surface tool and
none is implied here: a low count means few protein atoms nearby, which is a proxy for being on
the outside, and it is labelled CALCULATED, never MEASURED (the vocabulary of 7.1: "measured" is
only for what was retrieved from a source).

No network, no MCP tool: a pure function plus a CLI, `python -m protein_mcp.files.surface`. It is
decision support for choosing hotspots, so it is deliberately NOT registered as a tool - it emits
no verdict and applies no threshold, exactly like the readings of `analyze_md`.
"""
import argparse
import json
import sys
from pathlib import Path

from protein_mcp.common import log, utc_now

# A heavy atom of the protein this close to a side-chain heavy atom counts as a neighbour.
CUTOFF = 8.0
# The backbone, excluded from the probe atoms: the question is about the SIDE CHAIN, which is
# what a binder's interface contacts and what C_HOT conditions on.
BACKBONE = {"N", "CA", "C", "O", "OXT"}

METHOD = (
    "CALCULATED, not measured. For each residue: the heavy atoms of the neighbour pool within "
    "{cutoff} A of each of its side-chain heavy atoms are counted and the count is AVERAGED over "
    "those side-chain atoms. FOUR conventions, each of which changes the number: (1) the "
    "neighbour pool is the POLYMER OF ONE CHAIN ONLY - not the whole file, and not the "
    "non-polymer of that chain either (ligands, ions, solvent are out). This is the convention "
    "with the largest effect by far: for ARG509 of 8C7Y, 24.6 here against 93.4 over both "
    "chains' polymers, 103.1 over every atom in the file and 30.3 if this chain's own ligands, "
    "ions and waters are counted - because the partner of a dimer sits on exactly the residues "
    "an interface binder is designed against; "
    "(2) the average is per side-chain atom, not a total, so side chains of different "
    "sizes stay comparable (a total gives 172.0 for ARG509); (3) EVERY atom of the residue "
    "itself is excluded from the neighbour pool, not only the probe atom (probe-only gives 34.3); "
    "(4) altloc duplicates are collapsed by atom name, so a residue modelled in two "
    "conformations does not count its own neighbours twice (counting them gives 24.7 here, and "
    "60.0 for LEU515). Hydrogens are dropped, and backbone atoms are never probes. A LOW number "
    "means few protein atoms nearby, which is a proxy for lying on the outside. It is NOT SASA "
    "and no threshold is applied here."
)


def _heavy(residue):
    """The heavy atoms of a residue, altloc duplicates collapsed by name."""
    out, names = [], set()
    for atom in residue:
        name = atom.name.strip().upper()
        if atom.element.is_hydrogen or not name or name in names:
            continue
        names.add(name)
        out.append(atom)
    return out


def surface_burial(cif: Path, chain: str, residues=None, cutoff: float = CUTOFF) -> dict:
    """Per-residue burial proxy over ONE chain of an mmCIF. Reads the file, writes nothing.

    Only the named chain's POLYMER is the neighbour pool, which is the first thing that has to be
    declared: counting a partner chain's atoms makes the residues of an interface look buried
    precisely BECAUSE the partner sits on them, which inverts the answer for anyone choosing a
    surface to design against. Pass the chain whose monomer surface is the question.

    `residues` is a list of author residue numbers, or None for every polymer residue of the
    chain. A residue with no side-chain heavy atom (GLY) gets `None`, never a number: it has no
    side chain to be exposed, and a 0 would read as "maximally exposed".
    """
    import gemmi

    st = gemmi.read_structure(str(cif))
    st.setup_entities()
    st.remove_hydrogens()
    if not len(st):
        raise ValueError(f"{cif.name} holds no model")
    found = next((c for c in st[0] if c.name == chain), None)
    if found is None:
        raise ValueError(f"chain {chain} is not in {cif.name} "
                         f"(chains: {', '.join(c.name for c in st[0]) or 'none'})")
    polymer = [r for r in found.get_polymer()]
    if not polymer:
        raise ValueError(f"chain {chain} of {cif.name} holds no polymer")

    pool = [(r, a) for r in polymer for a in _heavy(r)]
    wanted = polymer if residues is None else [r for r in polymer if r.seqid.num in set(residues)]
    missing = ([] if residues is None
               else sorted(set(residues) - {r.seqid.num for r in wanted}))

    rows = []
    for res in wanted:
        side = [a for a in _heavy(res) if a.name.strip().upper() not in BACKBONE]
        if not side:
            # GLY has no side chain by definition; anything else with none has one that was NOT
            # MODELLED (disorder), which is a different fact and must not be filed as the first.
            # A reader who takes "no side chain" for a disordered ARG concludes the residue is
            # small, when what is true is that nobody knows where its side chain is.
            why = ("GLY has no side-chain heavy atom: nothing to measure, and 0 would read as "
                   "maximally exposed"
                   if res.name.upper() == "GLY" else
                   f"{res.name.upper()} HAS a side chain but none of its heavy atoms are "
                   "modelled in this file (disorder), so it cannot be measured here; this is "
                   "not a statement that the residue is small or buried")
            rows.append({"residue_number_auth": res.seqid.num, "residue_name": res.name.upper(),
                         "side_chain_heavy_atoms": 0, "burial_proxy": None,
                         "side_chain": "none in this residue type" if res.name.upper() == "GLY"
                                       else "not modelled",
                         "reason": why})
            continue
        total = 0
        for atom in side:
            for (other, candidate) in pool:
                if other is res:          # the WHOLE residue, not just this atom
                    continue
                if atom.pos.dist(candidate.pos) <= cutoff:
                    total += 1
        rows.append({"residue_number_auth": res.seqid.num, "residue_name": res.name.upper(),
                     "side_chain_heavy_atoms": len(side),
                     "burial_proxy": round(total / len(side), 1)})

    scored = [r["burial_proxy"] for r in rows if r["burial_proxy"] is not None]
    return {
        "ok": True,
        "generated_by": "surface_burial",
        "generated_at": utc_now(),
        "file": cif.name,
        "chain": chain,
        "cutoff_angstrom": cutoff,
        "selection": (f"{len(rows)} of {len(polymer)} polymer residues of chain {chain}"
                      + (f"; requested and not in the polymer: "
                         f"{', '.join(str(n) for n in missing)}" if missing else "")),
        "neighbour_pool": (f"chain {chain} only, and only its polymer: {len(pool)} heavy atoms. "
                           "No other chain, and no ligand, ion or solvent of this one."),
        "residues": sorted(rows, key=lambda r: (r["burial_proxy"] is None, r["burial_proxy"])),
        "range": [min(scored), max(scored)] if scored else None,
        "residues_without_a_side_chain": [r["residue_number_auth"] for r in rows
                                          if r["burial_proxy"] is None
                                          and r.get("side_chain") != "not modelled"],
        "residues_whose_side_chain_is_not_modelled": [r["residue_number_auth"] for r in rows
                                                      if r.get("side_chain") == "not modelled"],
        "method": METHOD.format(cutoff=cutoff),
        "notes": ["No threshold is applied and no residue is recommended: this is decision "
                  "support for choosing hotspots, and the choice is the researcher's.",
                  "The ordering is by the proxy, lowest (most exposed) first."],
    }


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m protein_mcp.files.surface",
                                 description=__doc__.splitlines()[0])
    ap.add_argument("cif", help="path to an mmCIF (e.g. a dossier's raw/8C7Y.cif)")
    ap.add_argument("--chain", required=True, help="auth chain id; the neighbour pool too")
    ap.add_argument("--residues", default="",
                    help="comma separated author residue numbers; omit for the whole chain")
    ap.add_argument("--cutoff", type=float, default=CUTOFF)
    a = ap.parse_args(argv)
    nums = [int(x) for x in a.residues.replace(" ", ",").split(",") if x.strip()]
    try:
        result = surface_burial(Path(a.cif), a.chain, nums or None, a.cutoff)
    except (OSError, ValueError) as exc:
        log.exception("surface_burial failed")
        result = {"ok": False, "error": str(exc)}
    sys.stdout.buffer.write((json.dumps(result, ensure_ascii=False, indent=1) + "\n").encode("utf-8"))
    return 0 if result.get("ok") else 1


if __name__ == "__main__":
    raise SystemExit(main())
