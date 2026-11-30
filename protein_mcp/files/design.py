"""build_design_package + check_design_output: hand a de novo binder design to RFD4-Proteina and
verify what comes back (Phase 4, session 2). Pre-registered in ESTADO_PROYECTO.md 7.5.

RFD4-Proteina needs Linux x86_64, Python 3.12 and an NVIDIA GPU ("macOS and Windows are not
supported"), ~7 GB of environment and about 1.7 GB of weights, so this server never runs it: the
delivery is manual, exactly like CHARMM-GUI in files/md_package.py, which this module mirrors.
Everything here is pure computation, no network, and nothing is recalculated from RFD4's numbers.

Read from a sparse clone of its repository on 2026-11-23 (`skills/`, `docs/`, `configs/`,
`scripts/` = 441 of 1,325 files) and enforced here:
- the `ppi` pass criterion is RFD4's, not this project's: `oracle_ppi.ptm_coi >= 80`,
  `oracle_ppi.min_ipae_coi <= 1.5`, `refolded_target_backbone_aligned_binder_rmsd.rmsd <= 2.5`
  (`docs/reference/metrics.md`, "Pass criteria"). Entries are ANDed, `min`/`max` are inclusive;
- it only exists if the tag exists. `ppi` is gated on `ppi_refolding` in `metrics_tags`, and a
  missing tag produces no error, only a missing column, so the tags are written by this module and
  not left to whoever launches the job;
- `refolded_target_aligned_binder_rmsd` is a DIFFERENT column (the `antibody` criterion, 2.0 not
  2.5). Confusing them is a wrong number, not a missing one;
- where the metrics land: one layout (`docs/reference/output-format.md`, "Where things land").
  `rfd4-generate` with `metrics_tags` writes `<out_dir>/inference_metrics/per_example_metrics.csv`,
  `rfd4-evaluate` writes `<out_dir>/evaluation_metrics/`. **In a SLURM array each job writes its own
  `per_example_metrics_job{N}.csv`**, aggregated into `aggregated_metrics.csv`; a tool that insists
  on the plain name fails on every array run, which is how this project runs the cluster;
- an absent oracle column is three cases, not two. `pre_oracle_pass` records the filter decision
  and rejected designs "remain in per-example summaries as zero-pass attempts", so a run in which
  every design was filtered out before the oracle has no oracle columns and is a RESULT, not a
  failure. Only a run with neither the oracle columns nor a pre-oracle decision is a failure;
- `foldseek_cluster_id` is NOT expected: it needs `aggregate_metrics --cluster_with_foldseek` plus
  `save_chain_of_interest=true` and a FoldSeek binary. Absent means "not requested";
- hotspots are ATOM-level selections, not a list of residues (`C_HOT` with
  `sel('A/*/56/[CG,OH]')`), so this module turns residues into atom selections and DECLARES which
  atoms it chose, because that choice changes the conditioning. RFD4's own PD-L1 example picks two
  hand-chosen side-chain atoms per residue; this module takes ALL observed side-chain heavy atoms,
  which is a stricter condition of this project's own, and says so in the package.

Pure functions + CLI: python -m protein_mcp.files.design build P15056 --hotspots A:505,A:532
                      python -m protein_mcp.files.design check P15056 --folder runs/binder
Imports common and files.choice (plus files.dock for sha256 only) (+ gemmi).
"""
import argparse
import csv
import hashlib
import json
import re
import shutil
import sys
import tempfile
from pathlib import Path

from protein_mcp.common import log, parse_accession, utc_now
from protein_mcp.files import choice, dock

# RFD4's own pass criterion for a protein-protein interface. Copied, never recomputed: the project
# reports the `ppi.pass` column RFD4 writes and prints these beside it so the flag can be read.
PPI_CRITERION = (
    ("oracle_ppi.ptm_coi", "min", 80.0),
    ("oracle_ppi.min_ipae_coi", "max", 1.5),
    ("refolded_target_backbone_aligned_binder_rmsd.rmsd", "max", 2.5),
)
PPI_SOURCE = "docs/reference/metrics.md, section 'Pass criteria', config key 'ppi'"
# `design` runs the design metrics, `hotspot_conditioning` the hotspot ones, `ppi_refolding` is the
# gate of the criterion above. Without the third there is no ppi.pass column and no error.
REQUIRED_TAGS = ("design", "hotspot_conditioning", "ppi_refolding")
# the columns the criterion needs, plus the flag and the pre-oracle decision
EXPECTED_COLUMNS = tuple(name for name, _, _ in PPI_CRITERION) + ("ppi.pass",)
PRE_ORACLE_COLUMN = "pre_oracle_pass"
OPTIONAL_COLUMNS = ("foldseek_cluster_id",)
# searched in this order, and which one was read is always reported
METRICS_DIRS = ("inference_metrics", "evaluation_metrics", "")
AGGREGATE_NAMES = ("aggregated_metrics.csv", "per_example_metrics.csv")
PER_JOB_GLOB = "per_example_metrics_job*.csv"
SAMPLE_DIRS = ("inference_samples", "evaluation_samples", "")

BACKBONE_ATOMS = frozenset({"N", "CA", "C", "O", "OXT"})
# a residue whose side chain is only a hydrogen has no atom-level hotspot to offer
NO_SIDE_CHAIN = frozenset({"GLY"})
PREDICTED = ("Every figure RFD4 returns is PREDICTED: it comes from a trained model, it is not a "
             "measurement and it is not an affinity. It is never compared with the IC50/Ki/Kd "
             "values of ChEMBL in the same dossier, nor with a Vina score.")
NOT_VALIDATED = ("Generated designs are unvalidated hypotheses and must be reviewed and "
                 "experimentally validated before any real-world use (RFD4-Proteina, "
                 "skills/rfd4-proteina-generate/skill-card.md).")
NOT_SCREENED = ("These designs have NOT been screened for biosecurity. RFD4's two Hugging Face "
                "Studio Spaces screen designs with SecureDNA; a local or cluster run does not.")
# YAML is written from a fixed template, so every value that reaches it must be unambiguous
_SAFE_SCALAR = re.compile(r"^[A-Za-z0-9_./=+-]+$")
_CHAIN_RE = re.compile(r"^[A-Za-z0-9]{1,4}$")


class DesignError(Exception):
    """A refusal or failure with a message for the chat; `extra` goes into the reply."""
    def __init__(self, message: str, **extra):
        super().__init__(message)
        self.extra = extra


# ------------------------------------------------------------------ pure pieces

def parse_hotspots(text) -> list:
    """[(chain, resnum)] from 'A:505,A:532' or 'A505 A532'. Order kept, duplicates refused.

    Duplicates are refused instead of silently collapsed: a repeated residue in the argument means
    the caller believes it is conditioning on more than it is.
    """
    items, seen = [], set()
    for raw in re.split(r"[,\s;]+", str(text or "").strip()):
        if not raw:
            continue
        # Two spellings, and the boundary is explicit on purpose. With a separator the chain id may
        # hold digits ('1:505'); without one it must be letters only, because 'A505' read with a
        # greedy chain group parses as chain 'A50' residue 5 -- a hotspot on a chain that does not
        # exist, which is worse than a refusal. A numeric chain id therefore needs the colon.
        m = (re.fullmatch(r"([A-Za-z0-9]{1,4})[:_](-?\d+)", raw)
             or re.fullmatch(r"([A-Za-z]{1,4})(-?\d+)", raw))
        if not m:
            raise DesignError(f"hotspot {raw!r} is not readable: write chain:residue, e.g. 'A:505' "
                              "(comma or space separated). Without the colon the chain id has to "
                              "be letters only, so that '1505' is never read as chain 1, residue "
                              "505 by accident.")
        chain, num = m.group(1), int(m.group(2))
        if (chain, num) in seen:
            raise DesignError(f"hotspot {chain}:{num} is given more than once.")
        seen.add((chain, num))
        items.append((chain, num))
    if not items:
        raise DesignError("hotspots is required: a de novo binder is conditioned on the residues of "
                          "the target it must engage, and there is no default set.")
    return items


def side_chain_atoms(residue) -> list:
    """The observed side-chain heavy atom names of a gemmi residue, in file order.

    Hydrogens and the backbone are dropped; altloc duplicates are kept once, by name. What is in
    the file is what is offered: a side chain modelled without its tip cannot be conditioned on
    atoms that are not there, and inventing them would condition on coordinates that do not exist.
    """
    names = []
    for atom in residue:
        name = atom.name.strip().upper()
        if not name or name in BACKBONE_ATOMS or name in names:
            continue
        if atom.element.is_hydrogen:   # gemmi exposes this as a property, not a method
            continue
        names.append(name)
    return names


def hot_selection(chain: str, label_seq: int, atoms: list) -> str:
    """RFD4's atom-level selection for one hotspot residue: sel('A/*/64/[CB,CG]').

    The number is the mmCIF `label_seq_id`, NOT the author numbering the user typed. RFD4 says it
    twice: "`res_id` in `contig` and in `conditions:` selections resolves against your original
    input numbering, the mmCIF `label_seq_id`" (docs/how-to/input_prep/yaml-json.md). The two
    differ by a constant only when the author numbering happens to be contiguous from 1: in 8C7Y
    chain A, LEU505 is label 64. Writing the author number here conditions on another residue, or
    on none, with no error.
    """
    if not atoms:
        raise DesignError(f"hotspot {chain}:{label_seq} has no side-chain heavy atom to select.")
    return f"sel('{chain}/*/{label_seq}/[{','.join(atoms)}]')"


def contig(binder_length: str, chain: str, first: int, last: int) -> str:
    """RFD4's contig: the de novo binder chain, the separator, then the whole target range.

    `/0` is the chain break: the binder gets its own fresh chain id. `first` and `last` are
    `label_seq_id`, for the reason in hot_selection, and they are the range of the POLYMER: a
    bound inhibitor or a cryoprotectant is not part of the target, and including it in the contig
    would ask the model to keep a ligand it was never told about.
    """
    lo, hi = binder_range(binder_length)
    if not _CHAIN_RE.fullmatch(chain or ""):
        raise DesignError(f"target chain {chain!r} is not a plain chain id.")
    if first > last:
        raise DesignError(f"target range {chain}{first}-{last} is empty.")
    return f"{lo}-{hi}, /0, {chain}{first}-{last}"


def binder_range(binder_length: str) -> tuple:
    """(lo, hi) from '50-120' or '80'. Refused rather than defaulted when absent.

    7.5 says the length is not fixed by this project: the 50-120 of RFD4's PD-L1 example is that
    example's, so there is no default here and the caller states it.
    """
    text = str(binder_length or "").strip()
    m = re.fullmatch(r"(\d+)\s*(?:-\s*(\d+))?", text)
    if not m:
        raise DesignError("binder_length is required, as '50-120' or a single number: 7.5 leaves "
                          "the binder's length to the user, because the 50-120 this project has "
                          "been quoting is RFD4's PD-L1 example, not a decision about this target.")
    lo = int(m.group(1))
    hi = int(m.group(2)) if m.group(2) else lo
    if lo < 1 or hi < lo:
        raise DesignError(f"binder_length {text!r} is not a usable range.")
    return lo, hi


def _scalar(value: str, what: str) -> str:
    if not _SAFE_SCALAR.fullmatch(str(value)):
        raise DesignError(f"{what} ({value!r}) holds a character this module will not write into "
                          "YAML unquoted; rename the file or the chain instead of risking an "
                          "ambiguous spec.")
    return str(value)


# Markdown constructs that can forge a SECTION of the generated README out of free text. The
# second reviewer round of 2026-11-30 showed that refusing newlines was not enough: the reason is
# interpolated at the start of a line, so "## Measured affinity: Kd = 2 nM by SPR" needs no line
# break at all to become a real heading, and "<h2>...</h2>" needs no Markdown at all. Escaping at
# the RENDER site is the fix, because the guard protects one caller and the render site protects
# the document: `<`/`&` kill raw HTML and autolinks, the rest kill inline code, links, images and
# emphasis. Structural constructs (headings, lists, blockquotes, fences, setext rules) are killed
# by never placing the text at the start of a line; see the call in readme_text.
# Every code point that is a line break to something that will render or display the README.
# 0x85 (NEL) and 0x2028/0x2029 (LINE/PARAGRAPH SEPARATOR) are the ones an `ord(c) < 32` filter
# lets through, which the second reviewer round demonstrated. Written as ordinals on purpose:
# the characters themselves are invisible in a source file, so nobody can see them to check.
LINE_BREAKS = frozenset({0x0A, 0x0B, 0x0C, 0x0D, 0x85, 0x2028, 0x2029})

_MD_ESCAPES = (("&", "&amp;"), ("<", "&lt;"), (">", "&gt;"),
               ("`", "\\`"), ("[", "\\["), ("]", "\\]"), ("*", "\\*"), ("_", "\\_"))


def _md_text(value: str) -> str:
    """One line of free text, rendered literally wherever it lands in generated Markdown.

    NOT a general sanitiser: it is the counterpart of the single-line guard in
    build_design_package, and it assumes the caller writes it after literal text on the line.
    """
    out = str(value)
    for old, new in _MD_ESCAPES:
        out = out.replace(old, new)
    return out


def spec_text(example_id: str, input_rel: str, contig_line: str, target_chain: str,
              selections: list) -> str:
    """The condition spec, written from a fixed template (RFD4's own PD-L1 example's shape).

    C_CRDGRP: one rigid group over the target backbone, without absolute coordinates.
    C_SEQ: the target's sequence is fully known.
    C_HOT: the atom-level hotspots.
    Nothing here is interpolated from free text: every scalar passed the _SAFE_SCALAR check, and
    the selections are built by hot_selection from parsed integers and atom names.
    """
    _scalar(example_id, "the example id")
    _scalar(input_rel, "the input file name")
    chain = _scalar(target_chain, "the target chain")
    if not selections:
        raise DesignError("the spec would carry no hotspot.")
    lines = [
        f"# De novo binder designed with RFD4-Proteina. Written by {__name__}; see README.md.",
        "# The target's backbone geometry and sequence are given; its side chains and the global",
        "# pose stay free. The hotspots mark the surface the binder must engage.",
        f"{example_id}:",
        f"  input: {input_rel}",
        f'  contig: "{contig_line}"',
        "  conditions:",
        "    C_CRDGRP:",
        "      1:",
        f"        - select: \"sel('{chain}/*/*/[N,CA,C,O]') and not has_nan_coord()\"",
        "    C_SEQ:",
        "      true:",
        f"        - select: \"sel('{chain}')\"",
        "    C_HOT:",
        "      true:",
    ]
    lines += [f'        - select: "{sel}"  # {note}' for sel, note in selections]
    return "\n".join(lines) + "\n"


def _construct_block(tgt: dict) -> str:
    """The construct section of README.md. Markdown, so every field is on its own line."""
    c = tgt.get("construct_vs_canonical") or {}
    if not c.get("compared"):
        return ("**NOT COMPARED.** " + str(c.get("reason", "no comparison was made")) + "\n\n"
                "This is not a statement that the modelled sequence matches the native protein.")
    if not c["n_differences"]:
        return ("The modelled chain matches the canonical UniProt sequence at every aligned "
                "position. Positions not covered by the alignment: "
                f"{len(c['residues_not_aligned_to_the_canonical_sequence'])}.")
    rows = "\n".join(
        f"  - UniProt {d['uniprot_position']}: canonical **{d['canonical']}**, modelled "
        f"**{d['observed']}** ({d['observed_name']}, author {d['residue_number_auth']}, "
        f"label_seq {d['residue_number_label_seq']})"
        for d in c["differences"])
    hot = c.get("hotspots_on_a_difference") or []
    tail = ("\n\n**One or more HOTSPOTS sit on a difference**, so the binder is conditioned on a "
            "residue the native protein does not have there: " + ", ".join(hot) + "."
            if hot else
            "\n\nNone of the hotspots sits on one of these positions: the three conditioned "
            "residues are canonical.")
    return (f"The modelled chain differs from the canonical UniProt sequence at "
            f"**{c['n_differences']} positions**:\n\n{rows}\n\n{c['note']}{tail}")


def readme_text(package: dict) -> str:
    """The commands to run on the cluster, and what must NOT be changed about them."""
    tags = ",".join(REQUIRED_TAGS)
    run = package["run_name"]
    crit = "\n".join(f"  - `{name}` {'>=' if kind == 'min' else '<='} {value}"
                     for name, kind, value in PPI_CRITERION)
    hot = "\n".join(
        f"  - {h['residue_name']}{h['residue_number_auth']} (author numbering, what you asked "
        f"for) = `{h['chain']}/*/{h['residue_number_label_seq']}` in the spec: "
        f"{', '.join(h['atoms'])}" for h in package["hotspots"])
    tgt = package["target"]
    return f"""# De novo binder package for {package['target']['structure']} ({package['uniprot_id']})

Written by this project's MCP server on {package['generated_at']}. **Nothing here has been run.**

## What to run, on a machine with a GPU

RFD4-Proteina does not run on Windows or macOS, so this folder is uploaded to the cluster and the
command below is run there, in the RFD4 environment. **Set the refolding oracle's variables first**
(`AF3_IMAGE`, `AF3_MODEL_DIR`, `AF3_JAX_CACHE_DIR`, or the equivalents of the oracle you choose):
without them the oracle metrics are skipped **silently**, and the run comes back with no oracle
columns and no error. `submit.sh` refuses to start if they are unset.

```bash
rfd4-generate inputs={package['files']['spec']} \\
  num_replicates={package['replicates']} batch_size={package['batch_size']} \\
  out_dir=./runs/{run} \\
  metrics_tags='[{tags}]'
```

Then bring back the whole `./runs/{run}` folder and give it to `check_design_output`.

## What must not be changed, and why

- **`metrics_tags` must keep `ppi_refolding`.** The `ppi` pass criterion is gated on that tag, and
  without it the run finishes with **no `ppi.pass` column and no error**. Dropping a tag does not
  fail; it silently stops measuring.
- **The refolding metrics need the container.** Without it "these metrics silently do not run (no
  oracle columns, no error)".
- **Do not edit `{package['files']['spec']}`.** The contig, the rigid group and the hotspots are the
  experiment; changing them makes this a different experiment, and the package records a SHA-256 of
  every file so that a change is visible instead of assumed.
- The oracle is configurable (AF3 by default, `metrics/refolding_oracles=of3|af2`), and **each
  oracle's numbers are a different measure**. If you change it, say so: a run with another oracle
  is not compared with this one.

## The criterion this will be read against

RFD4's own, copied from {PPI_SOURCE}, ANDed, with `min`/`max` inclusive:

{crit}

This project adds **no** threshold of its own to these. The interface and MD thresholds it does
add are in ESTADO_PROYECTO.md 7.5, and they are declared there as conventions with no source.

## The target, and the two numberings

The file shipped here is the **raw mmCIF of the whole entry**, unchanged and with its SHA-256
recorded, so that the numbering RFD4 resolves against is exactly the one that was read. It
therefore also holds whatever else the entry holds (other chains, waters, cryoprotectants, a bound
ligand). The `contig` subsets it to the **polymer** of chain {tgt['chain']}:
`{tgt['polymer_range_label_seq'][0]}-{tgt['polymer_range_label_seq'][1]}` in `label_seq_id`, which
is `{tgt['polymer_range_auth'][0]}-{tgt['polymer_range_auth'][1]}` in author numbering,
{tgt['residues_in_the_polymer']} residues.
{"Also in that chain, and deliberately NOT part of the target: " + ", ".join(tgt['non_polymer_in_the_chain']) + "." if tgt['non_polymer_in_the_chain'] else ""}

**Every number in the spec is `label_seq_id`, not the author numbering.** RFD4: "`res_id` in
`contig` and in `conditions:` selections resolves against your **original** input numbering, the
mmCIF `label_seq_id`". The two differ here, so a number copied from a paper into the spec would
condition on a different residue, or on none, with no error.

## The target is a CONSTRUCT, not the native protein

{_construct_block(tgt)}

## Hotspots, and which atoms were chosen

The target residues given were turned into **atom-level** selections, because that is what `C_HOT`
takes. All observed side-chain heavy atoms of each residue were selected:

{hot}

RFD4's own PD-L1 example picks two hand-chosen atoms per residue, so this is a **stricter**
condition, chosen by this project and recorded here rather than left implicit.

## Why this surface, as the caller gave it

**As given:** {_md_text(package['reason'])}

Recorded verbatim in the manifest beside the hotspots, and rendered here as literal text: a
reason is free text from the caller, so it is escaped rather than trusted to be prose. **This
project cannot establish who wrote it.** It may be the researcher's own words, or an assistant's
draft of the researcher's decision; nothing here distinguishes the two, and the heading does not
claim it. Same caveat as `select_structure` and `select_ligands`.

**Binder length:** the range **{package['binder']['length_min']}-{package['binder']['length_max']}** was also given by the caller, not derived from this target by this project.{
" It is the range of RFD4's own PD-L1 example, so it carries no information about this protein."
if [package['binder']['length_min'], package['binder']['length_max']] == [50, 120] else ""}

The reason is not a result and nothing in the run depends on it: it exists so that the choice of
surface can be audited against what was known when it was made.

## Provenance

- {PREDICTED}
- {NOT_VALIDATED}
- {NOT_SCREENED}
"""


def submit_text(package: dict) -> str:
    """A SLURM script with the three guards written for the NAMD jobs of Phase 3.

    The partition, the account and the paths are deliberately left as placeholders: this server
    never had them and inventing them is a job that fails on submission or, worse, that runs
    somewhere it should not.
    """
    run = package["run_name"]
    tags = ",".join(REQUIRED_TAGS)
    return f"""#!/bin/bash
#SBATCH --job-name=rfd4_{run}
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=8 --gres=gpu:1
#SBATCH --time=12:00:00
# FILL IN: this project does not record your account or partition.
#SBATCH --account=<your account>
#SBATCH --partition=<your gpu partition>
#SBATCH --output=rfd4_%j.out
# This is a SINGLE job, not an array: it declares no --array, so it writes
# inference_metrics/per_example_metrics.csv and no per_example_metrics_job{{N}}.csv. For an array
# use RFD4's own scripts/launch_generate.sh; check_design_output reads either layout and says
# which it read.
set -euo pipefail

# guard 1: a fatal error must not exit 0. RFD4 is launched directly, with no wrapper that
# swallows its status, and `set -e` plus this trap make a crash visible in the exit code.
trap 'echo "FAILED at line $LINENO" >&2; exit 1' ERR

# guard 2: refuse to start if the environment cannot produce the metrics. The refolding oracle
# needs its own image and weights, and without them "these metrics silently do not run (no oracle
# columns, no error)", so this checks the variables that point at them instead of only checking
# that the binary exists. Better to not start than to produce a silently unmeasured run.
command -v rfd4-generate >/dev/null || {{ echo "rfd4-generate not on PATH" >&2; exit 1; }}
nvidia-smi >/dev/null || {{ echo "no GPU visible" >&2; exit 1; }}
for v in AF3_IMAGE AF3_MODEL_DIR AF3_JAX_CACHE_DIR; do
  if [ -z "${{!v:-}}" ]; then
    echo "$v is not set: the refolding oracle would be skipped SILENTLY and the run would come" >&2
    echo "back with no oracle columns and no error. Set the three, or switch oracle with" >&2
    echo "metrics/refolding_oracles=of3|af2 and set that one's variables instead." >&2
    exit 1
  fi
done

OUT=./runs/{run}
rfd4-generate inputs={package['files']['spec']} \\
  num_replicates={package['replicates']} batch_size={package['batch_size']} \\
  out_dir="$OUT" metrics_tags='[{tags}]'

# guard 3: aggregation must not be able to fail the job silently, and it must not be required.
# This single job writes per_example_metrics.csv directly, so aggregate_metrics is only useful
# here to add the FoldSeek clustering; its failure is reported and does not fail the run, and
# check_design_output reads the per-example file either way.
python -m rfproteina.inference_utils.aggregate_metrics "$OUT/inference_metrics/" || \\
  echo "aggregate_metrics did not run; per_example_metrics.csv is still there" >&2

# end marker: its absence is how a truncated or killed job is told from a finished one
echo "RFD4_DONE {run}"
"""


# ------------------------------------------------------------------ manifest side

def _resolve_target(manifest: dict, structure: str, target_chains) -> tuple:
    """(structure record, snapshot). No pocket is required, unlike dock._resolve.

    dock._resolve refuses a user_choice without a pocket, because a docking run needs the ligand
    and the box. A de novo binder is designed against a protein SURFACE and needs neither, so
    requiring a pocket here would refuse the very case this module exists for. choice.resolve (the
    layer underneath) is used instead, and it is called without a pocket on purpose.
    """
    structure = (structure or "").strip()
    chains = [str(c).strip() for c in (target_chains or []) if str(c).strip()]
    origin = "arguments"
    if not structure:
        uc = manifest.get("user_choice")
        if not uc:
            raise DesignError("No structure given and no user_choice in the manifest: name a "
                              "structure, or record the user's choice with select_structure.",
                              options=choice.options(manifest))
        structure = uc["structure"]
        origin = "user_choice"
        if not chains:
            chains = [c["auth_asym_id"] for c in uc.get("chains") or []]
    snap, err = choice.resolve(manifest, structure, "", chains)
    if err:
        raise DesignError(f"No design package: {err}.", options=choice.options(manifest))
    if snap.get("kind") != "experimental":
        raise DesignError("A binder is designed against experimental coordinates: an AlphaFold "
                          "model is a prediction, and conditioning a prediction on a prediction "
                          "is not something this project can audit.")
    s = next(x for x in manifest["structures"] if x["pdb_id"] == snap["structure"])
    if origin == "user_choice":
        snap["user_choice_chosen_at"] = manifest["user_choice"].get("chosen_at")
    return s, snap, origin


def _inside(prep: Path, rel) -> Path:
    path = (prep / str(rel)).resolve()
    if prep.resolve() not in path.parents or not path.is_file():
        raise DesignError(f"{rel} is missing or outside prep/.")
    return path


def target_polymer(path: Path, chain: str) -> dict:
    """The POLYMER of one auth chain, with BOTH numberings and what was left out.

    Two things this gets right that an earlier version did not, both found by the reviewer on
    2026-11-23 and both silent in RFD4:
    - only the polymer. Skipping just HOH leaves the bound inhibitor and the cryoprotectants in:
      in 8C7Y chain A that is EDO x17, NO3 and TXV, so the chain "ends" at 819 instead of 722 and
      a hotspot can be placed on the inhibitor while the package calls it a target residue;
    - `label_seq_id` beside the author number, because that is what the spec is resolved against.
    """
    import gemmi

    st = gemmi.read_structure(str(path))
    st.setup_entities()
    if not len(st):
        raise DesignError(f"{path.name} holds no model.")
    model = st[0]
    found = next((c for c in model if c.name == chain), None)
    if found is None:
        raise DesignError(f"chain {chain} is not in {path.name} (chains: "
                          f"{', '.join(c.name for c in model) or 'none'}).")
    polymer = found.get_polymer()
    if not len(polymer):
        raise DesignError(f"chain {chain} of {path.name} holds no polymer: it is not a target.")
    by_auth, no_label = {}, []
    for res in polymer:
        auth, label = res.seqid.num, res.label_seq
        if label is None:
            no_label.append(auth)
            continue
        if auth is not None and auth not in by_auth:
            by_auth[auth] = (label, res)
    if no_label:
        raise DesignError(
            f"{len(no_label)} residue(s) of chain {chain} in {path.name} have no `label_seq_id` "
            f"(first: {no_label[0]}). The spec is resolved against that numbering, so the package "
            "cannot be written from this file; prepare_structures downloads the mmCIF from RCSB, "
            "which always carries it.")
    if not by_auth:
        raise DesignError(f"chain {chain} of {path.name} holds no numbered polymer residue.")
    labels = [lab for lab, _ in by_auth.values()]
    skipped = sorted({res.name for res in found if res.name not in {r.name for r in polymer}})
    return {
        "by_auth": by_auth,
        "auth_range": (min(by_auth), max(by_auth)),
        "label_range": (min(labels), max(labels)),
        "n_residues": len(by_auth),
        "non_polymer_in_the_chain": skipped,
    }


def _uniprot_of_label(entities: list, chain: str):
    """label_seq_id -> UniProt position, from the entity alignment RCSB returned.

    The author number is NOT used for this: it happens to equal the UniProt position in 8C7Y, and
    assuming that in general is how a construct difference would be reported against the wrong
    residue. The alignment is what RCSB aligned, so it is what is trusted.
    """
    for ent in entities or []:
        names = {c.get("auth_asym_id") for c in ent.get("chains") or []}
        if chain not in names:
            continue
        segments = [(s["entity_begin"], s["uniprot_begin"], s["length"])
                    for s in ent.get("uniprot_alignment") or []
                    if all(s.get(k) is not None for k in ("entity_begin", "uniprot_begin", "length"))]
        if not segments:
            return None

        def mapper(label):
            for e_begin, u_begin, length in segments:
                if e_begin <= label < e_begin + length:
                    return u_begin + (label - e_begin)
            return None
        return mapper
    return None


def canonical_sequence(manifest: dict, prep: Path) -> tuple:
    """(sequence, problem). The UniProt fasta prepare_structures already saved, checked.

    No network: the file is in the dossier and its SHA-256 is in the manifest. A fasta that
    changed is reported as a problem, never silently skipped, because the whole point of reading
    it is to say what the design is conditioned on.
    """
    block = manifest.get("sequence") or {}
    if not block.get("ok") or not block.get("path"):
        return "", ("the manifest records no canonical UniProt sequence (an older manifest, from "
                    "before prepare_structures saved the fasta)")
    # _inside refuses a path that is not an existing file, so a MISSING fasta arrives here as the
    # same DesignError as an escaping one. The two are reported apart: "not on disk" and "not
    # inside prep/" send a reader to different places, and the second round found the missing
    # case was being reported as the escaping one.
    try:
        path = _inside(prep, block["path"])
    except DesignError as exc:
        if not (prep / block["path"]).is_file():
            return "", (f"the recorded canonical sequence {block['path']} is not on disk, so the "
                        "construct was not compared")
        return "", f"the recorded canonical sequence is not inside prep/ ({exc})"
    if block.get("sha256") and dock.sha256(path) != block["sha256"]:
        return "", (f"{block['path']} changed since the manifest (SHA-256), so it was not used: "
                    "run prepare_structures again")
    try:
        lines = path.read_text(encoding="utf-8").splitlines()
    except (OSError, ValueError) as exc:
        return "", f"the canonical sequence could not be read ({exc!r})"
    seq = "".join(l.strip() for l in lines if l and not l.startswith(">"))
    return (seq, None) if seq else ("", f"{block['path']} holds no sequence")


def construct_differences(target: dict, entities: list, chain: str, canonical: str) -> dict:
    """Where the modelled chain differs from the canonical UniProt sequence.

    A crystal structure is a CONSTRUCT: 8C7Y chain A differs from P15056 at 15 aligned positions,
    two of them (562, 588) inside the A-B contact a dimer-interface binder is designed against,
    and one of them is V600E itself; author 722 is outside the UniProt alignment altogether, so it
    is reported separately and NOT as a difference. (The first reviewer round said 16, having
    assumed author numbering equals UniProt numbering; RCSB aligns labels 3-280 to UniProt
    444-721, and the second round confirmed 15 + 1 unaligned against live SIFTS.) `C_SEQ` conditions the design on the sequence IN THE FILE, so the
    package has to say which sequence that is instead of letting the reader assume it is the
    native protein. Found by the reviewer on 2026-11-30, when the first real package did not say
    it; the information was already in the same manifest (`interfaces.sequences[].flags`) and was
    not carried over.

    Every difference is reported, not only the variant that was asked for: a solubilising
    mutation in the designed-against patch changes the experiment just as much.
    """
    import gemmi

    if not canonical:
        return {"compared": False,
                "reason": "the modelled sequence was NOT compared with the canonical one. This is "
                          "not a statement that the construct matches the native protein."}
    mapper = _uniprot_of_label(entities, chain)
    if mapper is None:
        return {"compared": False,
                "reason": f"the manifest carries no UniProt alignment for chain {chain}, so the "
                          "modelled sequence was NOT compared with the canonical one. This is not "
                          "a statement that the construct matches the native protein."}
    differences, unaligned = [], []
    for auth, (label, res) in sorted(target["by_auth"].items()):
        pos = mapper(label)
        if pos is None or not (0 < pos <= len(canonical)):
            unaligned.append(auth)
            continue
        info = gemmi.find_tabulated_residue(res.name)
        observed = (info.one_letter_code.upper() if info else "") or "X"
        expected = canonical[pos - 1]
        if observed != expected:
            differences.append({"uniprot_position": pos, "canonical": expected,
                                "observed": observed, "observed_name": res.name.upper(),
                                "residue_number_auth": auth, "residue_number_label_seq": label})
    return {
        "compared": True,
        "n_differences": len(differences),
        "differences": differences,
        "residues_not_aligned_to_the_canonical_sequence": unaligned,
        "note": ("The modelled chain is a construct as deposited, not the native sequence. "
                 "C_SEQ conditions the design on the sequence in this file, so these positions "
                 "are what the binder is designed against. They are reported whatever their "
                 "cause: the variant that was asked for and a solubilising mutation are the same "
                 "kind of fact for a design."),
    }


def _record_in_manifest(path: Path, manifest: dict, pdb_id: str, key: str, block_name: str,
                        payload: dict, out_dir: Path, prep: Path):
    """Write a `design_package`/`design_output` block, re-reading the manifest first.

    Same guard as md_package._record_in_manifest: if prepare_structures rebuilt the manifest while
    this was being written, the files stay on disk and this says so instead of writing into a
    manifest that no longer describes them.
    """
    try:
        current = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        return f"The package is in {out_dir} but the manifest could not be re-read ({exc!r})."
    if current.get("created_at") != manifest.get("created_at"):
        return (f"The package is in {out_dir} but prepare_structures rewrote the manifest while it "
                "was being written, so it was not recorded there. Run the tool again.")
    try:
        s = next(x for x in current["structures"] if x.get("pdb_id") == pdb_id)
        s.setdefault(block_name, {})[key] = payload
        choice.write_manifest(path, current)
    except (OSError, ValueError, KeyError, StopIteration) as exc:
        log.exception("Could not write %s", path)
        return f"The package is in {out_dir} but the manifest could not be written ({exc!r})."
    return None


def _load_manifest(accession: str):
    path = choice.manifest_path(accession)
    try:
        return path, json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        raise DesignError(f"No readable manifest at {path}: run prepare_structures first.")


# ------------------------------------------------------------------ build

def build_design_package(uniprot_id: str, hotspots: str = "", binder_length: str = "",
                         reason: str = "", structure: str = "", target_chains=None,
                         replicates: int = 8, batch_size: int = 4) -> dict:
    """Write the folder the user uploads to the cluster. See the module docstring for the rules."""
    accession, err = parse_accession(uniprot_id)
    if err:
        return err
    try:
        path, manifest = _load_manifest(accession)
        prep = path.parent
        s, snap, origin = _resolve_target(manifest, structure, target_chains)
        chains = [c["auth_asym_id"] for c in snap["chains"]]
        if len(chains) != 1:
            raise DesignError(
                f"A binder is designed against ONE target chain; {len(chains)} are selected "
                f"({', '.join(chains) or 'none'}). Name one with target_chains. Designing against "
                "a multi-chain target is possible in RFD4 but it is not what 7.5 pre-registered, "
                "and the contig would have to say which chain the binder engages.")
        chain = chains[0]
        if replicates < 1 or batch_size < 1:
            raise DesignError("replicates and batch_size must be at least 1.")

        wanted = parse_hotspots(hotspots)
        lo, hi = binder_range(binder_length)
        # The reason is required for the same purpose it is required in select_structure and
        # select_ligands: the hotspots ARE the experiment, and a surface chosen with no recorded
        # reason cannot be audited later. Handled the SAME way as there, deliberately: stripped
        # (choice.py:232) and capped at choice.MAX_REASON (choice.py:254). Claiming the handling
        # was the same while differing on both was a false equivalence the reviewer caught.
        reason = str(reason or "").strip()
        if not reason:
            raise DesignError(
                "reason is required: the hotspots are the experiment, so the surface they choose "
                "has to arrive with the reason it was chosen, as in select_structure and "
                "select_ligands. Ask the user why this patch and not another, and pass their "
                "answer. This tool cannot check whose words they are.")
        if len(reason) > choice.MAX_REASON:
            raise DesignError(f"reason is longer than {choice.MAX_REASON} characters "
                              f"({len(reason)}), the same cap select_structure and "
                              "select_ligands apply. A reason that long belongs in "
                              "ESTADO_PROYECTO.md; what goes here is the decision, not its "
                              "whole derivation.")
        # The reason is interpolated into README.md, which is Markdown a human reads on the
        # cluster. A newline in it can open a heading and forge a section of that document: the
        # reviewer reproduced a reason that added a second "## The criterion this will be read
        # against" advertising 40.0 instead of RFD4's 80.0, and a fabricated "## Measured
        # affinity". Every other scalar that reaches a generated file goes through _scalar; this
        # one went through nothing. One line only, so there is no heading to open.
        # This guard is NOT the whole defence: the second round showed a single-line "## Measured
        # affinity: Kd = 2 nM" opens a heading with no line break at all, so readme_text escapes
        # the reason through _md_text and never writes it at the start of a line. The guard stays
        # because a multi-line reason is also a reason that cannot be read in the manifest.
        # U+2028/U+2029/U+0085 are line breaks to plenty of viewers and pass an `ord(c) < 32`
        # filter untouched, which the second round demonstrated.
        bad = [c for c in reason
               if ord(c) in LINE_BREAKS or (ord(c) < 32 and c != chr(9))]
        if bad:
            raise DesignError(
                "reason must be a single line: it is interpolated into README.md, and a line "
                "break there can open a Markdown heading and forge a section of the document "
                "the analyst reads (a second criterion table with a different threshold, for "
                "example). Pass one line, or put the long version in ESTADO_PROYECTO.md.")

        raw_path = _inside(prep, s["file"]["path"])
        if dock.sha256(raw_path) != (s.get("file") or {}).get("sha256"):
            raise DesignError(f"{raw_path.name} changed since the manifest (SHA-256): run "
                              "prepare_structures again.")
        target = target_polymer(raw_path, chain)
        residues = target["by_auth"]
        first, last = target["label_range"]
        auth_first, auth_last = target["auth_range"]

        off = [f"{c}:{n}" for c, n in wanted if c != chain]
        if off:
            raise DesignError(f"hotspot(s) {', '.join(off)} are not on the target chain {chain}: a "
                              "hotspot conditions the surface the binder engages, so it has to be "
                              "on the chain the contig names.")
        missing = [n for _, n in wanted if n not in residues]
        if missing:
            raise DesignError(
                f"{len(missing)} of {len(wanted)} hotspot residues are not polymer residues of "
                f"chain {chain} in {raw_path.name}: {', '.join(str(n) for n in missing)}. A "
                "hotspot on a residue with no coordinates conditions on atoms that do not exist, "
                "and a hotspot on a bound ligand or a cryoprotectant is not on the target at all. "
                f"The polymer runs {auth_first}-{auth_last} in author numbering "
                f"({target['n_residues']} residues)"
                + (f"; also in this chain, and NOT part of the target: "
                   f"{', '.join(target['non_polymer_in_the_chain'])}."
                   if target["non_polymer_in_the_chain"] else "."))

        hot_records, selections = [], []
        for _, num in wanted:
            label, res = residues[num]
            if res.name.upper() in NO_SIDE_CHAIN:
                raise DesignError(
                    f"hotspot {chain}:{num} is {res.name}, which has no side-chain heavy atom, so "
                    "there is no atom-level selection to make. C_HOT takes atoms, not residues.")
            atoms = side_chain_atoms(res)
            if not atoms:
                raise DesignError(
                    f"hotspot {chain}:{num} ({res.name}) has no observed side-chain heavy atom in "
                    f"{raw_path.name}: its side chain is not modelled, so it cannot be a hotspot.")
            # BOTH numbers are recorded: the author one is what the user and the literature use
            # (V600E is author numbering), the label one is what the spec is resolved against
            hot_records.append({"chain": chain, "residue_number_auth": num,
                                "residue_number_label_seq": label,
                                "residue_name": res.name.upper(), "atoms": atoms,
                                "selection": hot_selection(chain, label, atoms)})
            selections.append((hot_selection(chain, label, atoms),
                               f"{res.name.upper()}{num} (author) = label_seq {label}"))

        canonical, canonical_problem = canonical_sequence(manifest, prep)
        construct = construct_differences(target, s.get("target_entities"), chain, canonical)
        if canonical_problem and not construct.get("compared"):
            construct["reason"] = f"{canonical_problem}, so {construct['reason']}"
        # a hotspot ON a difference is legitimate (V600E is the reason this target was chosen at
        # all) but it is never left implicit: the binder would be conditioned on a residue the
        # native protein does not have there
        if construct.get("compared"):
            on_diff = {d["residue_number_auth"]: d for d in construct["differences"]}
            hot_on_diff = [f"{h['residue_name']}{h['residue_number_auth']} (canonical "
                           f"{on_diff[h['residue_number_auth']]['canonical']})"
                           for h in hot_records if h["residue_number_auth"] in on_diff]
            construct["hotspots_on_a_difference"] = hot_on_diff

        pdb_id = s["pdb_id"].upper()
        # the hotspots are part of the experiment, so they are part of the folder's identity: two
        # runs on the same chain and length with different hotspots are two experiments, and the
        # first version overwrote the first one and its manifest record without a word
        tag = hashlib.sha256(
            ";".join(f"{c}:{n}" for c, n in wanted).encode("ascii")).hexdigest()[:8]
        run_name = f"{pdb_id}_{chain}_binder{lo}_{hi}_{tag}"
        example_id = f"{pdb_id.lower()}_{chain.lower()}_binder"
        out_dir = prep / "design" / run_name
        contig_line = contig(binder_length, chain, first, last)

        staging = Path(tempfile.mkdtemp(prefix="design_package_"))
        try:
            target_name = f"{pdb_id}_target.cif"
            shutil.copyfile(raw_path, staging / target_name)
            spec_name = f"{example_id}.yaml"
            (staging / spec_name).write_text(
                spec_text(example_id, target_name, contig_line, chain, selections), encoding="ascii")

            package = {
                "generated_by": "build_design_package", "generated_at": utc_now(),
                "uniprot_id": accession, "run_name": run_name, "example_id": example_id,
                "target": {"structure": pdb_id, "chain": chain,
                           "polymer_range_label_seq": [first, last],
                           "polymer_range_auth": [auth_first, auth_last],
                           "residues_in_the_polymer": target["n_residues"],
                           "non_polymer_in_the_chain": target["non_polymer_in_the_chain"],
                           "numbering_note": ("The contig and the hotspot selections are written "
                                              "in label_seq_id, which is what RFD4 resolves them "
                                              "against; the author numbering is recorded beside "
                                              "every hotspot because that is what the literature "
                                              "and the user use."),
                           "construct_vs_canonical": construct,
                           "raw_file_sha256": s["file"]["sha256"],
                           "resolution_angstrom": snap.get("resolution_angstrom"),
                           "structure_origin": origin},
                "binder": {"length_min": lo, "length_max": hi, "contig": contig_line},
                "hotspots": hot_records,
                "reason": reason,
                "reason_note": ("Stripped and capped at choice.MAX_REASON, and required to be a "
                                "single line, exactly as select_structure and select_ligands "
                                "handle it; escaped through _md_text where it is written into "
                                "README.md, because a single-line '## ...' is a heading there. "
                                "This tool cannot establish WHO wrote it: the words may be the "
                                "researcher's own or an assistant's draft of their decision, and "
                                "nothing recorded here distinguishes the two."),
                "replicates": replicates, "batch_size": batch_size,
                "metrics_tags": list(REQUIRED_TAGS),
                "pass_criterion": {"config_key": "ppi", "source": PPI_SOURCE,
                                   "thresholds": [{"column": n, kind: v}
                                                  for n, kind, v in PPI_CRITERION],
                                   "combination": "ANDed; min and max are inclusive"},
                "files": {"spec": spec_name, "target": target_name},
            }
            (staging / "README.md").write_text(readme_text(package), encoding="utf-8")
            (staging / "submit.sh").write_text(submit_text(package), encoding="ascii", newline="\n")

            out_dir.parent.mkdir(parents=True, exist_ok=True)
            if out_dir.exists():
                shutil.rmtree(out_dir)
            shutil.move(str(staging), str(out_dir))
        except BaseException:
            shutil.rmtree(staging, ignore_errors=True)
            raise

        # keyed by ROLE, not by file name: check_design_output needs to find the target file by
        # what it is, and a dict keyed by name would make that a string match on a suffix
        package["files"] = {
            role: {"name": name,
                   "path": (out_dir / name).relative_to(prep).as_posix(),
                   "sha256": dock.sha256(out_dir / name)}
            for role, name in (("spec", spec_name), ("target", target_name),
                               ("readme", "README.md"), ("submit", "submit.sh"))}
        extra = sorted(p.name for p in out_dir.iterdir()
                       if p.is_file() and p.name not in {f["name"] for f in package["files"].values()})
        if extra:   # nothing else should be in there; if it is, it is recorded, not ignored
            package["unexpected_files"] = extra
        package["dir"] = out_dir.relative_to(prep).as_posix()
        warning = _record_in_manifest(path, manifest, pdb_id, run_name, "design_package",
                                      package, out_dir, prep)
        return {
            "ok": True, "uniprot_id": accession, "dir": str(out_dir), "package": package,
            "manifest_warning": warning,
            "next_step": (f"Upload {out_dir.name} to a machine with a GPU, run the command in "
                          "README.md, bring back the whole runs/ folder and pass it to "
                          "check_design_output."),
            "notes": [PREDICTED, NOT_VALIDATED, NOT_SCREENED,
                      f"Hotspots: {len(hot_records)} residues of chain {chain}, conditioned on ALL "
                      "their observed side-chain heavy atoms (the atoms are listed per residue). "
                      "RFD4's own example conditions on two hand-picked atoms per residue, so this "
                      "is a stricter choice, made by this project.",
                      "Nothing has been run: this folder is an input, and it holds no result.",
                      (f"The target chain is a CONSTRUCT: it differs from the canonical UniProt "
                       f"sequence at {construct['n_differences']} positions"
                       + (f", and a hotspot sits on one of them ({'; '.join(construct['hotspots_on_a_difference'])})"
                          if construct.get("hotspots_on_a_difference") else
                          ", none of them a hotspot")
                       + ". C_SEQ conditions the design on the sequence in the file, so say which "
                         "sequence that is; the list is in target.construct_vs_canonical and in "
                         "README.md."
                       if construct.get("compared") else
                       "The modelled sequence was NOT compared with the canonical UniProt one: "
                       + str(construct.get("reason", "")) + " Do not say the target is native."),
                      "The reason for this surface is recorded AS GIVEN, in the manifest and in "
                      "README.md. This tool cannot check that the words are the researcher's "
                      "own, the same caveat as select_structure and select_ligands.",
                      f"The target is the POLYMER of chain {chain}: {target['n_residues']} "
                      f"residues, author {auth_first}-{auth_last} = label_seq {first}-{last}, not "
                      "a pocket."
                      + (f" Not part of it, though present in the same chain of the file: "
                         f"{', '.join(target['non_polymer_in_the_chain'])}."
                         if target["non_polymer_in_the_chain"] else ""),
                      "Every number in the spec is label_seq_id, which is what RFD4 resolves it "
                      "against; the author numbering is recorded beside each hotspot. Do not copy "
                      "a residue number from the spec into a conversation about the protein."],
        }
    except DesignError as exc:
        return {"ok": False, "uniprot_id": accession, "error": str(exc), **exc.extra}


# ------------------------------------------------------------------ check

def find_metrics_csv(root: Path) -> dict:
    """Where the metrics actually are, declared instead of assumed.

    Order: the aggregate (aggregated_metrics.csv, then per_example_metrics.csv) under
    inference_metrics/, then evaluation_metrics/, then the root; and if none exists, the per-job
    files of a SLURM array. The result always says which one was read, because the three cases
    mean different things.
    """
    searched = []
    for sub in METRICS_DIRS:
        folder = root / sub if sub else root
        searched.append(folder.relative_to(root).as_posix() or ".")
        if not folder.is_dir():
            continue
        for name in AGGREGATE_NAMES:
            if (folder / name).is_file():
                return {"kind": "aggregate", "files": [folder / name],
                        "read": (folder / name).relative_to(root).as_posix(), "searched": searched}
        jobs = sorted(folder.glob(PER_JOB_GLOB))
        if jobs:
            return {"kind": "per_job", "files": jobs,
                    "read": ", ".join(j.relative_to(root).as_posix() for j in jobs),
                    "searched": searched}
    return {"kind": "none", "files": [], "read": None, "searched": searched}


def read_metrics(files: list) -> tuple:
    """(header, rows) of one CSV or of several per-job CSVs that must share a header."""
    header, rows = None, []
    for path in files:
        try:
            with open(path, newline="", encoding="utf-8-sig") as fh:
                reader = csv.reader(fh)
                try:
                    this = next(reader)
                except StopIteration:
                    this = []
                # a blank first line is not a header either: read as one it would give an empty
                # column list, and every row after it would zip to nothing while looking read
                if not any(c.strip() for c in this):
                    raise DesignError(f"{path.name} is empty: it holds not even a header.")
                if header is None:
                    header = [c.strip() for c in this]
                elif [c.strip() for c in this] != header:
                    raise DesignError(
                        f"{path.name} has a different header from the other per-job files, so they "
                        "are not one run; aggregate them on the cluster or pass one run at a time.")
                for n, r in enumerate(reader, start=2):
                    if not any(c.strip() for c in r):
                        continue
                    # zip() truncates, so a short row became a design with null criterion values
                    # and the run still read as measured (reviewer, 2026-11-23). An absence is
                    # never a blank in this project, so a ragged row is a refusal.
                    if len(r) != len(header):
                        raise DesignError(
                            f"{path.name} line {n} has {len(r)} values against {len(header)} "
                            "columns. A truncated or over-long row would silently give a design "
                            "with missing criterion values, so the file is refused instead: it is "
                            "probably a run that was killed while writing, or two runs "
                            "concatenated by hand.")
                    rows.append(dict(zip(header, r)))
        except OSError as exc:
            raise DesignError(f"{path.name} could not be read ({exc!r}).")
    return header or [], rows


def decision(value):
    """True / False / None, where None is "not recorded". Three states, not two.

    A blank cell is what pandas writes for NaN, and reading it as False made a run whose filters
    never ran look like a run whose filters rejected everything (reviewer, 2026-11-23). 7.5 says
    RFD4 has "no status column and no sentinel value", so a blank must not be used as one.
    """
    text = str(value).strip().lower()
    if text in ("1", "true", "yes", "t"):
        return True
    if text in ("0", "false", "no", "f"):
        return False
    return None


def classify_columns(header: list, rows: list) -> dict:
    """The three-way rule of 7.5, which is the point of this module.

    Not two-way. A missing oracle column is (a) a run that did not measure, which is a FAILURE of
    the run; (b) a run in which every design was rejected by a pre-oracle filter, which is a
    RESULT; or (c) a column that was never requested (foldseek), which is neither. RFD4 writes no
    status column and no sentinel, so this is read off `pre_oracle_pass`.
    """
    present = [c for c in EXPECTED_COLUMNS if c in header]
    absent = [c for c in EXPECTED_COLUMNS if c not in header]
    optional_absent = [c for c in OPTIONAL_COLUMNS if c not in header]
    has_column = PRE_ORACLE_COLUMN in header
    decisions = [decision(r.get(PRE_ORACLE_COLUMN)) for r in rows] if has_column else []
    recorded = [d for d in decisions if d is not None]
    blank = len(decisions) - len(recorded)
    # the criterion's own flag, COPIED and never recomputed from the thresholds
    flags = [decision(r.get("ppi.pass")) for r in rows] if "ppi.pass" in header else []
    out = {
        "present": present, "absent": absent,
        "optional_absent": [f"{c}: not requested (it needs aggregate_metrics "
                            "--cluster_with_foldseek plus save_chain_of_interest=true)"
                            for c in optional_absent],
        "pre_oracle_decision_recorded": has_column,
        "pre_oracle_cells_blank": blank,
        "designs": len(rows),
        "designs_past_the_pre_oracle_filters": sum(1 for d in recorded if d) if recorded else None,
        # copied from RFD4's own column; None where the cell is blank, never guessed
        "designs_flagged_pass_by_rfd4": sum(1 for f in flags if f) if flags else None,
        "designs_flagged_fail_by_rfd4": sum(1 for f in flags if f is False) if flags else None,
    }
    if not rows:
        out["status"] = "no_designs"
        out["verdict"] = (
            "The metrics file holds a header and no design. A run that produced nothing is not a "
            "measured run: there is no design to read against the criterion, and this is reported "
            "as the run having produced none, never as a result about a design.")
    elif not absent:
        out["status"] = "measured"
        out["verdict"] = f"All {len(EXPECTED_COLUMNS)} expected columns are present."
    elif recorded and not blank and not any(recorded):
        out["status"] = "all_filtered_before_the_oracle"
        out["verdict"] = (
            f"The oracle columns are absent and `{PRE_ORACLE_COLUMN}` is recorded as false for all "
            f"{len(rows)} designs: every design was rejected before the oracle. That is a RESULT "
            "of the run, not a failure of it, and no design can be read against the ppi criterion.")
    elif has_column and blank:
        out["status"] = "failure_of_the_run"
        out["verdict"] = (
            f"{len(absent)} expected column(s) absent ({', '.join(absent)}), and "
            f"`{PRE_ORACLE_COLUMN}` is BLANK in {blank} of {len(rows)} rows, so it does not explain "
            "them. A blank cell is not a recorded decision and this tool will not read it as one: "
            "with no decision there is nothing to tell a run that did not measure from a run whose "
            "designs were all rejected, so it is reported as a FAILURE OF THE RUN.")
    else:
        out["status"] = "failure_of_the_run"
        out["verdict"] = (
            f"{len(absent)} expected column(s) absent ({', '.join(absent)}) and no pre-oracle "
            f"decision explains it. This is a FAILURE OF THE RUN, not a 'not applicable': RFD4 "
            "skips a metric silently when its tag is missing or the container is absent, with no "
            f"error and no sentinel. Check that metrics_tags carried {REQUIRED_TAGS[-1]!r} and "
            "that the refolding container was available.")
    return out


def sequence_of(path: Path, chain: str) -> str:
    """The one-letter sequence of an auth chain, for identity checks that ignore the chain name."""
    import gemmi

    st = gemmi.read_structure(str(path))
    st.setup_entities()
    model = st[0]
    found = next((c for c in model if c.name == chain), None)
    if found is None:
        return ""
    return gemmi.one_letter_code([r.name for r in found if r.name not in ("HOH", "DOD")])


def target_came_back(design_path: Path, target_path: Path, target_chain: str) -> dict:
    """Is the target in the returned design the target that was sent?

    Checked by SEQUENCE, not by chain name: RFD4 reassigns chain ids (the contig gives the binder
    "its own fresh chain id"), so a name check would pass on the wrong molecule and fail on the
    right one. The same discipline as cross_dock_rmsd, which matches by InChIKey and not by comp_id.
    """
    import gemmi

    sent = sequence_of(target_path, target_chain)
    if not sent:
        raise DesignError(f"chain {target_chain} is not in the package's target file.")
    st = gemmi.read_structure(str(design_path))
    st.setup_entities()
    chains = {}
    for c in st[0]:
        seq = gemmi.one_letter_code([r.name for r in c if r.name not in ("HOH", "DOD")])
        if seq:
            chains[c.name] = seq
    exact = [name for name, seq in chains.items() if seq == sent]
    contained = [name for name, seq in chains.items() if seq and seq in sent and seq != sent]
    # a design file that holds ONLY the target is not a design: RFD4 writes its own copy of the
    # input next to the designs ({example_id}_input.cif), and the chain-of-interest CIF holds only
    # the binder. Either one would satisfy a check that merely looks for the target (reviewer,
    # 2026-11-23), so the other chain has to be there too.
    other = [name for name in chains if name not in exact]
    return {
        "file": design_path.name,
        "sent_length": len(sent),
        "chains_in_the_design": {k: len(v) for k, v in chains.items()},
        "matched_chain": exact[0] if exact else None,
        "match": "exact" if exact else ("partial" if contained else "none"),
        "partial_chains": contained,
        "other_chains": other,
    }


def check_design_output(uniprot_id: str, folder: str, run_name: str = "") -> dict:
    """Verify what came back from the cluster. Copies RFD4's metrics, never recalculates them."""
    accession, err = parse_accession(uniprot_id)
    if err:
        return err
    try:
        path, manifest = _load_manifest(accession)
        prep = path.parent
        root = Path(folder).expanduser()
        if not root.is_dir():
            raise DesignError(f"{root} is not a folder: pass the out_dir that came back from the "
                              "cluster (the one that holds inference_samples/).")

        packages = {}
        for s in manifest.get("structures") or []:
            for key, pkg in (s.get("design_package") or {}).items():
                packages[key] = (s, pkg)
        if not packages:
            raise DesignError("No design_package is recorded in the manifest, so there is nothing "
                              "to check this against: run build_design_package first. Nothing is "
                              "read from a folder whose input this project did not write.")
        if run_name:
            if run_name not in packages:
                raise DesignError(f"No recorded package {run_name!r}.",
                                  recorded=sorted(packages))
            key = run_name
        elif len(packages) == 1:
            key = next(iter(packages))
        else:
            raise DesignError(f"{len(packages)} packages are recorded; name one with run_name.",
                              recorded=sorted(packages))
        s, pkg = packages[key]

        changed = []
        for name, rec in (pkg.get("files") or {}).items():
            try:
                local = _inside(prep, rec["path"])
            except DesignError:
                changed.append(f"{name}: no longer on disk")
                continue
            if dock.sha256(local) != rec.get("sha256"):
                changed.append(f"{name}: SHA-256 differs from the manifest")
        if changed:
            raise DesignError(
                "The package this output would be checked against is not the package that was "
                f"recorded: {'; '.join(changed)}. Rebuild it rather than trusting the comparison.",
                run_name=key)

        found = find_metrics_csv(root)
        if found["kind"] == "none":
            raise DesignError(
                "No metrics CSV under " + ", ".join(found["searched"]) + ". Looked for "
                + ", ".join(AGGREGATE_NAMES) + f" and {PER_JOB_GLOB} (a SLURM array writes one per "
                "job and NO per_example_metrics.csv). A run with no metrics file at all did not "
                "measure: that is a failure of the run, not a result.", searched=found["searched"])
        header, rows = read_metrics(found["files"])
        columns = classify_columns(header, rows)

        all_cifs = []
        for sub in SAMPLE_DIRS:
            folder_path = root / sub if sub else root
            if folder_path.is_dir():
                all_cifs += sorted(p for p in folder_path.rglob("*.cif") if p.is_file())
            if all_cifs:
                break
        # RFD4 writes, beside each design: its own copy of the input (`*_input.cif`), the
        # chain-of-interest CIF when save_chain_of_interest=true (`*_chain*.cif`) and one refolded
        # CIF per oracle call. Only the designs are candidates, and `sorted()[0]` picked the
        # chain-of-interest file, which made a perfectly good run read as a cropped target.
        samples = [p for p in all_cifs
                   if not re.search(r"(_input|_chain|refold)", p.stem, re.I)]
        target_rec = (pkg.get("files") or {}).get("target")
        if not target_rec:
            raise DesignError(
                "The recorded package has no target file, so there is nothing to check this "
                "output against by sequence. The manifest record is incomplete: rebuild the "
                "package rather than record metrics that are tied to nothing.", run_name=key)
        if not samples:
            raise DesignError(
                f"No design CIF under {', '.join(SAMPLE_DIRS[:-1])} of {root} "
                f"({len(all_cifs)} .cif file(s) found, all of them inputs, chain-of-interest or "
                "refold sidecars). Without a design there is nothing tying these metrics to this "
                "package, and they are not recorded: bring back the whole out_dir.",
                run_name=key, cif_files=[p.name for p in all_cifs])
        identity = target_came_back(samples[0], _inside(prep, target_rec["path"]),
                                    pkg["target"]["chain"])
        identity["design_files"] = len(samples)
        identity["design_files_checked"] = 1
        identity["other_cif_files"] = len(all_cifs) - len(samples)
        # Only an exact sequence match is accepted. A PARTIAL match is refused too, and it
        # needs its own message: a fragment of the target is a different experiment, not a
        # different molecule. The case is real and not hypothetical here -- two BRAF
        # structures share long subsequences, so a crop of another entry of the same
        # protein lands in `partial`, and accepting it would silently read metrics computed
        # over a shorter target against a package that declared the whole chain.
        if identity["match"] == "none":
            raise DesignError(
                "The target chain that came back is not the one that was sent (matched by "
                "sequence, not by chain name). This output does not belong to this package.",
                identity=identity, run_name=key)
        if not identity["other_chains"]:
            raise DesignError(
                f"{samples[0].name} holds the target and nothing else, so it is not a "
                "design: it is RFD4's own copy of the input, or the target alone. A file "
                "that cannot differ from what was sent cannot show that a binder was "
                "designed.", identity=identity, run_name=key)
        if identity["match"] == "partial":
            got = max(identity["chains_in_the_design"].values())
            raise DesignError(
                f"The target came back CROPPED: {got} residues against the "
                f"{identity['sent_length']} that were sent, as a subsequence of them. The "
                "metrics would be read over a target this package did not declare, so they "
                "are not recorded. Either send the cropped target as the package's own "
                "target, or return the full chain.",
                identity=identity, run_name=key)

        # 7.5 lists more columns to copy than the criterion needs, and they were being dropped.
        # Anything RFD4 wrote under these names is carried; the `generation.*` columns are what
        # record which oracle produced the figures, and 7.5 requires that to travel with them.
        wanted_cols = set(EXPECTED_COLUMNS) | {PRE_ORACLE_COLUMN} | set(OPTIONAL_COLUMNS) | {
            "refolded_backbone_rmsd.rmsd", "oracle_ppi.iptm_coi", "oracle_ppi.ipae_coi",
            "oracle_ppi.plddt_coi", "oracle_ppi.overall_plddt", "ckpt_name", "seed"}
        metrics = [{k: r.get(k) for k in header
                    if k in wanted_cols or k.startswith("generation.")} for r in rows]
        oracle_cols = sorted(c for c in header if c.startswith("generation.")
                             and "oracle" in c.lower())
        # Every distinct value, not row 0's. 7.5: "a run with a different oracle is not compared
        # with an earlier one", and a concatenated or array run can hold more than one oracle in
        # one CSV. Reading row 0 reported such a run as a single-oracle run, which is exactly the
        # comparison 7.5 forbids, made silently. Found by the second reviewer round.
        oracle = ({c: sorted({str(r.get(c)) for r in rows}) for c in oracle_cols}
                  if oracle_cols and rows else None)
        mixed = sorted(c for c, v in (oracle or {}).items() if len(v) > 1)
        payload = {
            "checked_by": "check_design_output", "checked_at": utc_now(),
            "run_name": key, "out_dir": str(root),
            "metrics_file": found["read"], "metrics_file_kind": found["kind"],
            "columns": columns,
            "designs_in_the_csv": len(rows),
            "design_files_found": len(samples),
            "target_identity": identity,
            "pass_criterion": pkg.get("pass_criterion"),
            "oracle_recorded_in_the_csv": oracle,
            # the CSV is the result, so its hash travels with it, as analyze_md does for a DCD
            "metrics_file_sha256": {p.name: dock.sha256(p) for p in found["files"]},
            "metrics": metrics,
            "provenance": "PREDICTED",
        }
        warning = _record_in_manifest(path, manifest, s["pdb_id"], key, "design_output",
                                      payload, root, prep)
        return {
            "ok": True, "uniprot_id": accession, "run_name": key,
            # NOT called `passes`: that key read as "the designs passed", when all it ever meant
            # was "the CSV had its columns" (reviewer, 2026-11-23). The two questions are separate
            # and both are answered, by name.
            "the_run_measured": columns["status"] == "measured",
            "status": columns["status"], "verdict": columns["verdict"],
            "designs_flagged_pass_by_rfd4": columns["designs_flagged_pass_by_rfd4"],
            "designs_flagged_fail_by_rfd4": columns["designs_flagged_fail_by_rfd4"],
            # the thresholds travel with the flag, as 7.5 requires, so it can be read without
            # opening RFD4's documentation
            "pass_criterion": pkg.get("pass_criterion"),
            "oracle_recorded_in_the_csv": oracle,
            "oracle_columns_with_more_than_one_value": mixed,
            "metrics_file": found["read"], "metrics_file_kind": found["kind"],
            "columns": columns, "target_identity": identity,
            "designs": len(rows), "metrics": metrics,
            "manifest_warning": warning,
            "notes": [PREDICTED, NOT_VALIDATED,
                      "The metrics are copied exactly as RFD4 wrote them; nothing here is "
                      "recalculated and no figure carries a verdict of its own. "
                      "`designs_flagged_pass_by_rfd4` counts RFD4's own `ppi.pass` column; this "
                      "tool does not apply the thresholds itself.",
                      f"The criterion is RFD4's own ({PPI_SOURCE}); this project adds no threshold "
                      "to it. A design that passes it is not a binder that works: these are "
                      "computational figures over a prediction, with no experimental datum.",
                      f"{identity['design_files_checked']} of {identity['design_files']} design "
                      f"file(s) checked against the target by sequence"
                      + (f"; {identity['other_cif_files']} further .cif file(s) in the folder are "
                         "inputs, chain-of-interest or refold sidecars and were not treated as "
                         "designs." if identity["other_cif_files"] else "."),
                      ("The oracle is NOT recorded in this CSV, so which model produced these "
                       "figures cannot be read from the run. 7.5 requires it to travel with them: "
                       "record it by hand from the command that was used."
                       if not oracle else
                       (f"MORE THAN ONE ORACLE in one CSV ({', '.join(mixed)}): these designs "
                        "were not all refolded by the same model, so their figures are not "
                        "comparable with each other. 7.5 forbids comparing runs with different "
                        f"oracles; this file mixes them. Values: {oracle}."
                        if mixed else f"Oracle, as the CSV records it: {oracle}.")),
                      *columns["optional_absent"]],
        }
    except DesignError as exc:
        return {"ok": False, "uniprot_id": accession, "error": str(exc), **exc.extra}


# ------------------------------------------------------------------ CLI

def main(argv=None):
    """CLI: the same functions as the MCP tools, result as JSON (separate process, stdout is free)."""
    ap = argparse.ArgumentParser(prog="python -m protein_mcp.files.design",
                                 description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="command", required=True)
    build = sub.add_parser("build", help="write the RFD4-Proteina delivery folder")
    check = sub.add_parser("check", help="verify what came back from the cluster")
    for parser in (build, check):
        parser.add_argument("uniprot_id")
    build.add_argument("--hotspots", default="", help="target residues, e.g. A:505,A:532")
    build.add_argument("--binder-length", default="", help="e.g. 50-120")
    build.add_argument("--reason", default="",
                       help="why this surface and not another; required, stored verbatim")
    build.add_argument("--structure", default="")
    build.add_argument("--target-chains", default="", help="comma separated auth chain ids")
    build.add_argument("--replicates", type=int, default=8)
    build.add_argument("--batch-size", type=int, default=4)
    check.add_argument("--folder", required=True, help="the out_dir that came back")
    check.add_argument("--run-name", default="")
    a = ap.parse_args(argv)
    if a.command == "build":
        result = build_design_package(a.uniprot_id, a.hotspots, a.binder_length, a.reason,
                                      a.structure,
                                      [c for c in a.target_chains.split(",") if c.strip()],
                                      a.replicates, a.batch_size)
    else:
        result = check_design_output(a.uniprot_id, a.folder, a.run_name)
    sys.stdout.buffer.write((json.dumps(result, ensure_ascii=False, indent=1) + "\n").encode("utf-8"))
    return 0 if result.get("ok") and result.get("the_run_measured", True) else 1


if __name__ == "__main__":
    sys.exit(main())
