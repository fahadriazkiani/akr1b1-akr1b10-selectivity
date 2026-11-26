"""
Interaction fingerprint analysis with ProLIF  --  version 3

For every docked pose, works out which specific contacts the compound makes
with the enzyme: hydrogen bonds, hydrophobic contacts, pi-stacking and so on,
judged by geometry rather than by raw distance. Then compares each glycoside
against its own aglycone, in both enzymes, to see whether the selectivity
shift seen in the docking scores has a consistent structural explanation.

RUN from the Carthamus Project folder:
    python scripts/interactions_v3.py

Writes:
    results/interactions_AKR1B1.csv     one row per contact
    results/interactions_AKR1B10.csv
    results/interaction_report.txt      the readable summary
    results/interaction_pairs.csv       the glycoside / aglycone comparison
    results/_v3/                         working files, safe to delete

Three things learned the hard way, recorded here so they are not lost:

1. The protein is read with RDKit's PDB reader using amino-acid templates
   plus distance-based bonding. Templates alone leave the hydrogens
   unconnected; MDAnalysis's distance guessing gave one hydrogen in 1ZUA two
   bonds, which is chemically impossible and made RDKit reject the protein.
   This combination was tested against both structures and works for both.

2. ProLIF normally spreads work across CPU cores. On Windows that means each
   worker re-imports this file, so anything at the top level runs again in
   every worker. Hence n_jobs=1 and the __main__ guard at the bottom.

3. A docked pose carries no bond orders, so Open Babel has to guess which
   bonds are double and which rings aromatic. On polyphenols it sometimes
   guesses wrong. Since the verified structures already exist in ligands/,
   the correct bond orders are copied from there onto the docked coordinates.
   Matching is done on heavy atoms only, because Open Babel deprotonates
   carboxylic acids at pH 7.4 when building the PDBQT while the SDF keeps
   the acid neutral, so the hydrogen counts legitimately differ.
"""
import os
import re
import csv
import glob
import subprocess
from collections import defaultdict, Counter

import prolif as plf
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit import RDLogger

RDLogger.DisableLog("rdApp.*")

import warnings
warnings.filterwarnings("ignore")

# ----------------------------------------------------------------- settings
TARGETS = {
    # name:      (prepared structure,                 numbering offset)
    "AKR1B1":  ("proteins/prepared/1us0_prepared.pdb", 0),
    "AKR1B10": ("proteins/prepared/1zua_prepared.pdb", -1),
}
SEED = 42
TMP = "results/_v3"

# Compounds whose ids start with S are the spiro sesquiterpene fucosides.
# Everything else in the glycoside set is a flavonoid, phenolic or sterol.
# This split is the one the docking scores separated on, so the report keeps
# the two groups apart rather than averaging over them.
def chemotype(cid):
    return "sesquiterpene" if cid.startswith("S") else "flavonoid/phenolic"


# -------------------------------------------------------------- the protein
def load_protein(pdb, tag):
    """Read the enzyme and hand it to ProLIF.

    Only the amino-acid atoms are kept. The NADP cofactor is left out
    deliberately: it is a non-standard residue with no bond records, so
    including it breaks the reader, and its contacts would need to be
    discussed separately anyway. This is a limitation to state in Methods.
    """
    os.makedirs(TMP, exist_ok=True)
    clean = f"{TMP}/{tag}_protein_only.pdb"
    n = 0
    with open(pdb) as fin, open(clean, "w") as fout:
        for line in fin:
            if line.startswith("ATOM"):
                fout.write(line)
                n += 1
        fout.write("END\n")

    mol = Chem.MolFromPDBFile(clean, removeHs=False, sanitize=True,
                              proximityBonding=True)
    if mol is None:
        raise RuntimeError(f"RDKit could not read {clean}")
    prot = plf.Molecule(mol)
    print(f"    {n} protein atoms, {len(prot.residues)} residues")
    return prot


# -------------------------------------------------------------- the ligand
def pose_to_sdf(pdbqt, out):
    """Top-scoring pose only, converted to SDF so RDKit can read it."""
    if os.path.exists(out) and os.path.getsize(out) > 0:
        return True
    subprocess.run(["obabel", pdbqt, "-O", out, "-f", "1", "-l", "1"],
                   capture_output=True, text=True)
    return os.path.exists(out) and os.path.getsize(out) > 0


def heavy_only(mol):
    """Drop every hydrogen, remembering where each remaining atom came from.

    Returns the hydrogen-free molecule and a list where position i holds the
    index that atom i had in the original molecule.
    """
    hydrogens = {a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 1}
    keep = [i for i in range(mol.GetNumAtoms()) if i not in hydrogens]
    rw = Chem.RWMol(mol)
    for i in sorted(hydrogens, reverse=True):
        rw.RemoveAtom(i)
    return rw.GetMol(), keep


def restore_bond_orders(pose, template):
    """Put the correct chemistry back onto the docked coordinates.

    The pose has the right positions but guessed bond orders. The template,
    built earlier from the verified SMILES, has the right bond orders but the
    wrong positions. Matching the two heavy-atom skeletons lets the bond
    orders, aromaticity and formal charges be copied across while every atom
    stays exactly where Vina put it.
    """
    tpl_heavy, _ = heavy_only(template)
    pose_heavy, back = heavy_only(pose)

    fixed = AllChem.AssignBondOrdersFromTemplate(tpl_heavy, pose_heavy)

    rw = Chem.RWMol(pose)
    for bond in fixed.GetBonds():
        i = back[bond.GetBeginAtomIdx()]
        j = back[bond.GetEndAtomIdx()]
        target = rw.GetBondBetweenAtoms(i, j)
        if target is not None:
            target.SetBondType(bond.GetBondType())
            target.SetIsAromatic(bond.GetIsAromatic())
    for new_idx, old_idx in enumerate(back):
        src = fixed.GetAtomWithIdx(new_idx)
        dst = rw.GetAtomWithIdx(old_idx)
        dst.SetFormalCharge(src.GetFormalCharge())
        dst.SetIsAromatic(src.GetIsAromatic())

    out = rw.GetMol()
    Chem.SanitizeMol(out)
    return out


def load_pose(pdbqt, cid, tag):
    """Returns (ProLIF molecule, how the chemistry was obtained)."""
    sdf = f"{TMP}/{tag}_{cid}.sdf"
    if not pose_to_sdf(pdbqt, sdf):
        raise RuntimeError("Open Babel produced no output")

    raw = Chem.MolFromMolFile(sdf, removeHs=False, sanitize=False)
    if raw is None:
        raise RuntimeError("RDKit could not read the converted pose")

    tpl_path = f"ligands/{cid}.sdf"
    if os.path.exists(tpl_path):
        template = Chem.MolFromMolFile(tpl_path, removeHs=False)
        if template is not None:
            try:
                return plf.Molecule.from_rdkit(restore_bond_orders(raw, template)), "template"
            except Exception:
                pass  # fall through and report it honestly below

    Chem.SanitizeMol(raw)
    return plf.Molecule.from_rdkit(raw), "obabel"


# ------------------------------------------------------------- one target
def run_target(name):
    pdb, offset = TARGETS[name]
    print(f"  loading {name} from {pdb}")
    protein = load_protein(pdb, name)

    poses = sorted(glob.glob(f"results/poses/{name}_*_{SEED}.pdbqt"))
    suffix = f"_{SEED}.pdbqt"
    rows, failed, how = [], [], Counter()

    for n, path in enumerate(poses, 1):
        cid = os.path.basename(path)[len(name) + 1:-len(suffix)]
        try:
            ligand, route = load_pose(path, cid, name)
            how[route] += 1

            fp = plf.Fingerprint()
            fp.run_from_iterable([ligand], protein, progress=False, n_jobs=1)
            df = fp.to_dataframe()
        except Exception as e:
            failed.append(f"{cid} ({type(e).__name__}: {str(e)[:60]})")
            continue

        for col in df.columns:
            if not df[col].iloc[0]:
                continue
            resid = str(col[1])
            itype = str(col[2])
            resname = "".join(c for c in resid.split(".")[0] if c.isalpha())[:3]
            digits = "".join(c for c in resid.split(".")[0] if c.isdigit())
            aligned = int(digits) + offset if digits else ""
            rows.append({"compound": cid, "residue": resid,
                         "aligned_pos": aligned, "resname": resname,
                         "interaction": itype})

        if n % 10 == 0:
            print(f"    {n}/{len(poses)} poses")

    out = f"results/interactions_{name}.csv"
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["compound", "residue",
                                           "aligned_pos", "resname",
                                           "interaction"])
        w.writeheader()
        w.writerows(rows)

    print(f"  {name}: {len(poses) - len(failed)}/{len(poses)} poses, "
          f"{len(rows)} contacts  "
          f"[bond orders: {how['template']} from template, "
          f"{how['obabel']} from Open Babel]")
    if failed:
        print("  could not process:")
        for f in failed:
            print(f"     {f}")
    return rows


# ------------------------------------------------------- pairs and report
def find_pairs(ids):
    """Work out which compound is the parent of which breakdown product.

    C07_AGLYC belongs to C07. C06_C12_AGLYC is the shared aglycone of both
    C06 and C12, so it pairs with each. C09_HYD1 and C09_HYD2 come from C09.
    """
    pairs = []
    for cid in sorted(ids):
        stem = None
        if cid.endswith("_AGLYC"):
            stem = cid[:-len("_AGLYC")]
        elif re.search(r"_HYD\d*$", cid):
            stem = re.sub(r"_HYD\d*$", "", cid)
        if stem is None:
            continue
        for parent in stem.split("_"):
            if parent in ids and parent != cid:
                pairs.append((parent, cid))
    return pairs


def label(aligned, resname):
    return f"{resname}{aligned}"


def main():
    print("ProLIF interaction fingerprints - single core, this takes a few minutes\n")

    data = {t: run_target(t) for t in TARGETS}

    # contacts[target][compound] = set of (position, residue name, interaction)
    contacts = {t: defaultdict(set) for t in TARGETS}
    for t, rows in data.items():
        for r in rows:
            contacts[t][r["compound"]].add(
                (r["aligned_pos"], r["resname"], r["interaction"]))

    ids = set(contacts["AKR1B1"]) | set(contacts["AKR1B10"])
    pairs = find_pairs(ids)

    selectivity = {}
    try:
        with open("results/selectivity.csv", encoding="utf-8-sig") as fh:
            for r in csv.DictReader(fh):
                selectivity[r["id"]] = float(r["selectivity"])
    except (OSError, KeyError, ValueError):
        pass

    def residues(t, cid):
        return {label(p, rn) for p, rn, _ in contacts[t][cid]}

    # ------------------------------------------------- per compound table
    out = []
    out.append("INTERACTION FINGERPRINTS - GLYCOSIDE versus AGLYCONE")
    out.append("=" * 96)
    out.append("SEL      selectivity from docking; positive favours AKR1B1 (aldose reductase)")
    out.append("n(B1)    number of distinct contacts detected in AKR1B1")
    out.append("n(B10)   the same in AKR1B10")
    out.append("GAIN     residues contacted in AKR1B1 but not in AKR1B10")
    out.append("")
    out.append("If selectivity has a structural basis, a compound with a high SEL should")
    out.append("contact more residues in AKR1B1 than in AKR1B10, and the extra contacts")
    out.append("should fall on the positions where the two enzymes differ.")
    out.append("")
    out.append(f"{'COMPOUND':<18}{'SEL':>7}{'n(B1)':>7}{'n(B10)':>8}{'DIFF':>7}   AKR1B1-ONLY RESIDUES")
    out.append("-" * 96)

    pair_rows = []
    for parent, child in pairs:
        for cid in (parent, child):
            b1 = contacts["AKR1B1"].get(cid, set())
            b10 = contacts["AKR1B10"].get(cid, set())
            if not b1 and not b10:
                continue
            only_b1 = sorted(residues("AKR1B1", cid) - residues("AKR1B10", cid))
            sel = selectivity.get(cid)
            sel_txt = f"{sel:>7.2f}" if sel is not None else f"{'-':>7}"
            out.append(f"{cid:<18}{sel_txt}{len(b1):>7}{len(b10):>8}"
                       f"{len(b1) - len(b10):>7}   {', '.join(only_b1[:7])}")

        # what changes when the sugar comes off
        gained_b1 = residues("AKR1B1", child) - residues("AKR1B1", parent)
        lost_b1 = residues("AKR1B1", parent) - residues("AKR1B1", child)
        d_sel = None
        if parent in selectivity and child in selectivity:
            d_sel = selectivity[child] - selectivity[parent]
        out.append(f"{'  on deglycosylation':<18}"
                   f"{(f'{d_sel:+.2f}' if d_sel is not None else '-'):>7}"
                   f"   gains in B1: {', '.join(sorted(gained_b1)[:6]) or 'none'}")
        out.append(f"{'':<25}   loses in B1: {', '.join(sorted(lost_b1)[:6]) or 'none'}")
        out.append("")

        pair_rows.append({
            "parent": parent, "aglycone": child,
            "chemotype": chemotype(parent),
            "sel_parent": selectivity.get(parent, ""),
            "sel_aglycone": selectivity.get(child, ""),
            "delta_sel": f"{d_sel:.2f}" if d_sel is not None else "",
            "n_b1_parent": len(contacts["AKR1B1"].get(parent, set())),
            "n_b1_aglycone": len(contacts["AKR1B1"].get(child, set())),
            "n_b10_parent": len(contacts["AKR1B10"].get(parent, set())),
            "n_b10_aglycone": len(contacts["AKR1B10"].get(child, set())),
            "gained_in_b1": ";".join(sorted(gained_b1)),
            "lost_in_b1": ";".join(sorted(lost_b1)),
        })

    # ----------------------------------------- does the trend hold up?
    out.append("")
    out.append("=" * 96)
    out.append("IS THERE A SHARED SIGNATURE?")
    out.append("=" * 96)
    out.append("For each chemotype, how often a residue is gained or lost in AKR1B1")
    out.append("when the sugar is removed. A residue appearing in most pairs of a")
    out.append("group is a real signature. Residues appearing once or twice are noise.")
    out.append("")

    for ctype in ("sesquiterpene", "flavonoid/phenolic"):
        group = [r for r in pair_rows if r["chemotype"] == ctype]
        if not group:
            continue
        gained = Counter()
        lost = Counter()
        for r in group:
            gained.update(x for x in r["gained_in_b1"].split(";") if x)
            lost.update(x for x in r["lost_in_b1"].split(";") if x)
        out.append(f"{ctype}  ({len(group)} pairs)")
        deltas = [float(r["delta_sel"]) for r in group if r["delta_sel"]]
        if deltas:
            out.append(f"   mean selectivity change on deglycosylation: "
                       f"{sum(deltas) / len(deltas):+.2f} kcal/mol")
        out.append("   gained in AKR1B1:  " + (", ".join(
            f"{res} ({n}/{len(group)})" for res, n in gained.most_common(8)) or "none"))
        out.append("   lost in AKR1B1:    " + (", ".join(
            f"{res} ({n}/{len(group)})" for res, n in lost.most_common(8)) or "none"))
        out.append("")

    out.append("Read this honestly. A signature present in most pairs of one group and")
    out.append("absent from the other supports the mechanism. A scatter of one-off")
    out.append("residues does not, and in that case the score trend should be reported")
    out.append("as an observation without a structural explanation attached to it.")

    with open("results/interaction_pairs.csv", "w", newline="",
              encoding="utf-8") as fh:
        if pair_rows:
            w = csv.DictWriter(fh, fieldnames=list(pair_rows[0].keys()))
            w.writeheader()
            w.writerows(pair_rows)

    text = "\n".join(out)
    with open("results/interaction_report.txt", "w", encoding="utf-8") as fh:
        fh.write(text)
    print("\n" + text)
    print("\nWritten: results/interactions_AKR1B1.csv")
    print("         results/interactions_AKR1B10.csv")
    print("         results/interaction_pairs.csv")
    print("         results/interaction_report.txt")


# The guard matters on Windows. Without it, any process ProLIF or a library
# starts would re-import this file and run the whole analysis again.
if __name__ == "__main__":
    main()
