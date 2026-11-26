"""
Interaction fingerprint analysis with ProLIF  --  version 4, seed consensus

What version 3 did, but using all three docking seeds instead of one, and
testing the specificity-pocket hypothesis explicitly.

A contact is only counted if it appears in at least two of the three seeds.
A contact seen in one seed only is a feature of that particular run, not of
the binding mode, and reporting it would overstate what docking can tell us.

RUN from the Carthamus Project folder:
    python scripts/interactions_v4.py

Writes:
    results/interactions_v4_AKR1B1.csv     one row per consensus contact
    results/interactions_v4_AKR1B10.csv
    results/interactions_v4_byseed.csv     every contact, with its seed
    results/interaction_pairs_v4.csv       glycoside / aglycone comparison
    results/interaction_report_v4.txt      the readable summary
    results/_v4/                            working files, safe to delete

See interactions_v3.py for the three technical problems this pipeline had to
solve: protein bond perception, the Windows multiprocessing loop, and
restoring bond orders onto the docked poses.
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

try:
    from scipy import stats as sps
except ImportError:
    sps = None

# ----------------------------------------------------------------- settings
TARGETS = {
    "AKR1B1":  ("proteins/prepared/1us0_prepared.pdb", 0),
    "AKR1B10": ("proteins/prepared/1zua_prepared.pdb", -1),
}
SEEDS = [42, 1337, 2024]
MIN_SEEDS = 2          # a contact must appear in at least this many seeds
TMP = "results/_v4"

# The four positions where the two enzymes differ, in AKR1B1 numbering.
# AKR1B1 -> AKR1B10:  Thr113 -> Gln,  Ala299 -> Asn,  Leu300 -> Val,
#                     Cys303 -> Ser.
# These are fixed from the sequence alignment before looking at any results.
POCKET = ["THR113", "ALA299", "LEU300", "CYS303"]


def chemotype(cid):
    """Three classes, because they are three different chemistries.

    S..        spiro sesquiterpene fucosides; the sugar is a fucose
    .._HYD..   ester hydrolysis products of a caffeoylquinic acid, NOT
               O-glycoside aglycones; different bond being broken
    otherwise  flavonoid, phenolic or sterol O-glycosides
    """
    if cid.startswith("S"):
        return "sesquiterpene glycoside"
    if "_HYD" in cid:
        return "ester hydrolysis product"
    return "flavonoid/phenolic glycoside"


# -------------------------------------------------------------- the protein
def load_protein(pdb, tag):
    """Amino-acid atoms only. The NADP cofactor is excluded: it is a
    non-standard residue with no bond records, and its contacts would need
    separate treatment. State this in Methods."""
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
    if os.path.exists(out) and os.path.getsize(out) > 0:
        return True
    subprocess.run(["obabel", pdbqt, "-O", out, "-f", "1", "-l", "1"],
                   capture_output=True, text=True)
    return os.path.exists(out) and os.path.getsize(out) > 0


def heavy_only(mol):
    hydrogens = {a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 1}
    keep = [i for i in range(mol.GetNumAtoms()) if i not in hydrogens]
    rw = Chem.RWMol(mol)
    for i in sorted(hydrogens, reverse=True):
        rw.RemoveAtom(i)
    return rw.GetMol(), keep


def restore_bond_orders(pose, template):
    """Correct chemistry from the verified structure, coordinates from the
    docked pose. Matched on heavy atoms only, because Open Babel deprotonates
    acids at pH 7.4 when building the PDBQT while the SDF keeps them neutral."""
    tpl_heavy, _ = heavy_only(template)
    pose_heavy, back = heavy_only(pose)
    fixed = AllChem.AssignBondOrdersFromTemplate(tpl_heavy, pose_heavy)

    rw = Chem.RWMol(pose)
    for bond in fixed.GetBonds():
        target = rw.GetBondBetweenAtoms(back[bond.GetBeginAtomIdx()],
                                        back[bond.GetEndAtomIdx()])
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


def load_pose(pdbqt, cid, seed, tag):
    sdf = f"{TMP}/{tag}_{cid}_{seed}.sdf"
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
                return (plf.Molecule.from_rdkit(restore_bond_orders(raw, template)),
                        "template")
            except Exception:
                pass
    Chem.SanitizeMol(raw)
    return plf.Molecule.from_rdkit(raw), "obabel"


def split_name(basename, target):
    """AKR1B1_C06_C12_AGLYC_1337.pdbqt  ->  ("C06_C12_AGLYC", 1337)"""
    stem = basename[len(target) + 1:-len(".pdbqt")]
    cid, seed = stem.rsplit("_", 1)
    return cid, int(seed)


# ------------------------------------------------------------- one target
def run_target(name, seed_rows):
    pdb, offset = TARGETS[name]
    print(f"  loading {name} from {pdb}")
    protein = load_protein(pdb, name)

    poses = sorted(glob.glob(f"results/poses/{name}_*.pdbqt"))
    per_seed = defaultdict(dict)        # cid -> seed -> set of contacts
    failed, how = [], Counter()

    for n, path in enumerate(poses, 1):
        try:
            cid, seed = split_name(os.path.basename(path), name)
        except ValueError:
            continue
        if seed not in SEEDS:
            continue

        try:
            ligand, route = load_pose(path, cid, seed, name)
            how[route] += 1
            fp = plf.Fingerprint()
            fp.run_from_iterable([ligand], protein, progress=False, n_jobs=1)
            df = fp.to_dataframe()
        except Exception as e:
            failed.append(f"{cid} seed {seed} ({type(e).__name__}: {str(e)[:60]})")
            continue

        found = set()
        for col in df.columns:
            if not df[col].iloc[0]:
                continue
            resid = str(col[1])
            itype = str(col[2])
            core = resid.split(".")[0]
            resname = "".join(c for c in core if c.isalpha())[:3]
            digits = "".join(c for c in core if c.isdigit())
            aligned = int(digits) + offset if digits else ""
            found.add((aligned, resname, itype))
            seed_rows.append({"target": name, "compound": cid, "seed": seed,
                              "residue": resid, "aligned_pos": aligned,
                              "resname": resname, "interaction": itype})
        per_seed[cid][seed] = found

        if n % 25 == 0:
            print(f"    {n}/{len(poses)} poses")

    # keep only what reproduces across seeds
    consensus, dropped, total = {}, 0, 0
    for cid, seeds in per_seed.items():
        tally = Counter()
        for contacts in seeds.values():
            tally.update(contacts)
        total += len(tally)
        consensus[cid] = {c for c, k in tally.items() if k >= MIN_SEEDS}
        dropped += len(tally) - len(consensus[cid])

    out = f"results/interactions_v4_{name}.csv"
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["compound", "aligned_pos",
                                           "resname", "interaction"])
        w.writeheader()
        for cid in sorted(consensus):
            for pos, rn, it in sorted(consensus[cid], key=lambda x: str(x)):
                w.writerow({"compound": cid, "aligned_pos": pos,
                            "resname": rn, "interaction": it})

    kept = sum(len(v) for v in consensus.values())
    pct = 100 * dropped / total if total else 0
    print(f"  {name}: {len(per_seed)} compounds x {len(SEEDS)} seeds, "
          f"{kept} reproducible contacts "
          f"({dropped} of {total} seen in only one seed, {pct:.0f}% discarded)  "
          f"[bond orders: {how['template']} template, {how['obabel']} Open Babel]")
    if failed:
        print("  could not process:")
        for f in failed[:20]:
            print(f"     {f}")
    return consensus


# ------------------------------------------------------- pairs and report
def find_pairs(ids):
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


def main():
    print(f"ProLIF fingerprints, {len(SEEDS)} seeds, consensus of "
          f"{MIN_SEEDS}/{len(SEEDS)} - single core, allow several minutes\n")

    seed_rows = []
    contacts = {t: run_target(t, seed_rows) for t in TARGETS}

    with open("results/interactions_v4_byseed.csv", "w", newline="",
              encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["target", "compound", "seed",
                                           "residue", "aligned_pos",
                                           "resname", "interaction"])
        w.writeheader()
        w.writerows(seed_rows)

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
        return {f"{rn}{p}" for p, rn, _ in contacts[t].get(cid, set())}

    out = []
    out.append("INTERACTION FINGERPRINTS - SEED CONSENSUS")
    out.append("=" * 96)
    out.append(f"Only contacts reproduced in at least {MIN_SEEDS} of "
               f"{len(SEEDS)} independent docking runs are counted.")
    out.append("SEL is the docking selectivity; positive favours AKR1B1.")
    out.append("")
    out.append(f"{'COMPOUND':<20}{'SEL':>7}{'n(B1)':>7}{'n(B10)':>8}{'DIFF':>7}   AKR1B1-ONLY RESIDUES")
    out.append("-" * 96)

    rows = []
    for parent, child in pairs:
        for cid in (parent, child):
            b1 = contacts["AKR1B1"].get(cid, set())
            b10 = contacts["AKR1B10"].get(cid, set())
            if not b1 and not b10:
                continue
            only = sorted(residues("AKR1B1", cid) - residues("AKR1B10", cid))
            s = selectivity.get(cid)
            out.append(f"{cid:<20}{(f'{s:.2f}' if s is not None else '-'):>7}"
                       f"{len(b1):>7}{len(b10):>8}{len(b1) - len(b10):>7}   "
                       f"{', '.join(only[:7])}")

        gained = residues("AKR1B1", child) - residues("AKR1B1", parent)
        lost = residues("AKR1B1", parent) - residues("AKR1B1", child)
        d = None
        if parent in selectivity and child in selectivity:
            d = selectivity[child] - selectivity[parent]
        pocket_hit = sorted(gained & set(POCKET))
        out.append(f"{'  deglycosylation':<20}{(f'{d:+.2f}' if d is not None else '-'):>7}"
                   f"   pocket gained: {', '.join(pocket_hit) or 'none'}")
        out.append(f"{'':<27}   other gained: "
                   f"{', '.join(sorted(gained - set(POCKET))[:6]) or 'none'}")
        out.append(f"{'':<27}   lost:         {', '.join(sorted(lost)[:6]) or 'none'}")
        out.append("")

        rows.append({"parent": parent, "aglycone": child,
                     "chemotype": chemotype(parent),
                     "sel_parent": selectivity.get(parent, ""),
                     "sel_product": selectivity.get(child, ""),
                     "delta_sel": round(d, 3) if d is not None else "",
                     "n_pocket_gained": len(pocket_hit),
                     "pocket_gained": ";".join(pocket_hit),
                     "gained_in_b1": ";".join(sorted(gained)),
                     "lost_in_b1": ";".join(sorted(lost)),
                     "n_b1_parent": len(contacts["AKR1B1"].get(parent, set())),
                     "n_b1_product": len(contacts["AKR1B1"].get(child, set())),
                     "n_b10_parent": len(contacts["AKR1B10"].get(parent, set())),
                     "n_b10_product": len(contacts["AKR1B10"].get(child, set()))})

    # ------------------------------------------- the specificity pocket test
    out.append("")
    out.append("=" * 96)
    out.append("THE SPECIFICITY POCKET TEST")
    out.append("=" * 96)
    out.append("The two enzymes differ at four contact positions, fixed from the")
    out.append("sequence alignment before any of this was run:")
    out.append("   Thr113 -> Gln,  Ala299 -> Asn,  Leu300 -> Val,  Cys303 -> Ser")
    out.append("")
    out.append("The question: when the sugar is removed and selectivity for AKR1B1")
    out.append("increases, is the molecule reaching INTO this pocket?")
    out.append("")
    out.append(f"{'PAIR':<30}{'dSEL':>8}{'POCKET':>8}   WHICH")
    out.append("-" * 96)

    ranked = sorted((r for r in rows if r["delta_sel"] != ""),
                    key=lambda r: -float(r["delta_sel"]))
    for r in ranked:
        out.append(f"{r['parent'] + ' -> ' + r['aglycone']:<30}"
                   f"{float(r['delta_sel']):>+8.2f}{r['n_pocket_gained']:>8}   "
                   f"{r['pocket_gained'].replace(';', ', ') or '-'}")

    xs = [r["n_pocket_gained"] for r in ranked]
    ys = [float(r["delta_sel"]) for r in ranked]
    out.append("")
    if sps is not None and len(xs) > 3 and len(set(xs)) > 1:
        rho, p = sps.spearmanr(xs, ys)
        out.append(f"Spearman correlation between pocket residues gained and the")
        out.append(f"change in selectivity:  rho = {rho:+.3f}, p = {p:.4f}, n = {len(xs)}")
        out.append("")
        out.append("This uses no cut-off and no grouping, so it cannot be tuned after")
        out.append("the fact. With n of this size, read it as support for the pattern,")
        out.append("not as proof of a mechanism.")
    else:
        out.append("scipy not available, or not enough variation, so no correlation"
                   " was computed.")

    # per chemotype summary
    out.append("")
    out.append("=" * 96)
    out.append("BY CHEMOTYPE")
    out.append("=" * 96)
    for ctype in ("flavonoid/phenolic glycoside", "sesquiterpene glycoside",
                  "ester hydrolysis product"):
        group = [r for r in rows if r["chemotype"] == ctype]
        if not group:
            continue
        ds = [float(r["delta_sel"]) for r in group if r["delta_sel"] != ""]
        gained = Counter()
        lost = Counter()
        for r in group:
            gained.update(x for x in r["gained_in_b1"].split(";") if x)
            lost.update(x for x in r["lost_in_b1"].split(";") if x)
        out.append(f"{ctype}  ({len(group)} pairs)")
        if ds:
            out.append(f"   mean change in selectivity: {sum(ds) / len(ds):+.2f} kcal/mol"
                       f"   (range {min(ds):+.2f} to {max(ds):+.2f})")
        npg = [r["n_pocket_gained"] for r in group]
        out.append(f"   pocket residues gained: mean {sum(npg) / len(npg):.1f} of 4")
        out.append("   gained:  " + (", ".join(
            f"{k} ({v}/{len(group)})" for k, v in gained.most_common(8)) or "none"))
        out.append("   lost:    " + (", ".join(
            f"{k} ({v}/{len(group)})" for k, v in lost.most_common(6)) or "none"))
        out.append("")

    out.append("=" * 96)
    out.append("WHAT THIS CAN AND CANNOT SUPPORT")
    out.append("=" * 96)
    out.append("Can:  that the predicted binding modes of the aglycones occupy a")
    out.append("      region lined by the residues that differ between the enzymes,")
    out.append("      while the glycosides do not, and that this tracks the change")
    out.append("      in predicted selectivity.")
    out.append("Cannot: that these residues determine selectivity. That needs")
    out.append("      mutagenesis or an enzyme assay. Docking contacts are a")
    out.append("      hypothesis about why, not a measurement of it.")
    out.append("Also note: hydroxyl hydrogens sit where Vina left them and are not")
    out.append("      rotationally optimised, so some hydrogen bonds may be missed;")
    out.append("      the NADP cofactor is excluded from the contact analysis.")

    if rows:
        with open("results/interaction_pairs_v4.csv", "w", newline="",
                  encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

    text = "\n".join(out)
    with open("results/interaction_report_v4.txt", "w", encoding="utf-8") as fh:
        fh.write(text)
    print("\n" + text)
    print("\nWritten: results/interactions_v4_AKR1B1.csv")
    print("         results/interactions_v4_AKR1B10.csv")
    print("         results/interactions_v4_byseed.csv")
    print("         results/interaction_pairs_v4.csv")
    print("         results/interaction_report_v4.txt")


if __name__ == "__main__":
    main()
