"""
Interaction fingerprint analysis with ProLIF.

For every compound, in both enzymes, identifies the specific interactions it
makes - hydrogen bonds, hydrophobic contacts, pi-stacking, cation-pi and so on
- by geometry rather than raw proximity. Then compares each glycoside against
its aglycone to see whether the selectivity shift has a consistent interaction
signature.

SETUP (once):
    conda activate dock
    conda install -c conda-forge prolif -y

RUN from the Carthamus Project folder:
    python scripts/interactions.py

Writes: results/interactions_AKR1B1.csv
        results/interactions_AKR1B10.csv
        results/interaction_report.txt
"""
import os, glob, subprocess, sys, csv
from collections import defaultdict

try:
    import prolif as plf
    import MDAnalysis as mda
    from rdkit import Chem
except ImportError as e:
    sys.exit(f"Missing package: {e}\nRun:  conda install -c conda-forge prolif -y")

from rdkit import RDLogger
RDLogger.DisableLog('rdApp.*')

TARGETS = {"AKR1B1":  ("proteins/prepared/1us0_prepared.pdb", 0),
           "AKR1B10": ("proteins/prepared/1zua_prepared.pdb", -1)}
SEED = 42
TMP = "results/_poses_sdf"
os.makedirs(TMP, exist_ok=True)

# ---------------------------------------------------------------- pose -> sdf
def pose_to_sdf(pdbqt, out):
    """Top-scoring pose only, as SDF with bond orders restored."""
    if os.path.exists(out) and os.path.getsize(out) > 0:
        return True
    r = subprocess.run(["obabel", pdbqt, "-O", out, "-f", "1", "-l", "1"],
                       capture_output=True, text=True)
    return os.path.exists(out) and os.path.getsize(out) > 0

# ---------------------------------------------------------------- run one target
def load_protein(pdb):
    """PDB files carry no bond records for protein, so MDAnalysis has to infer
    them. Without this every residue looks fragmented and ProLIF refuses."""
    u = mda.Universe(pdb)
    try:
        u.atoms.guess_bonds()
    except Exception:
        u.atoms.guess_bonds(vdwradii={"H": 1.05})
    sel = u.select_atoms("protein")
    print(f"    {len(sel)} protein atoms, {len(sel.bonds)} bonds inferred")
    return plf.Molecule.from_mda(sel)

def run_target(name):
    pdb, offset = TARGETS[name]
    print(f"  loading {name} from {pdb}")
    prot = load_protein(pdb)

    poses = sorted(glob.glob(f"results/poses/{name}_*_{SEED}.pdbqt"))
    rows, failed = [], []

    for p in poses:
        cid = os.path.basename(p)[len(name) + 1:-len(f"_{SEED}.pdbqt")]
        sdf = f"{TMP}/{name}_{cid}.sdf"
        if not pose_to_sdf(p, sdf):
            failed.append(cid); continue
        try:
            lig = plf.sdf_supplier(sdf)
            fp = plf.Fingerprint()
            fp.run_from_iterable(lig, prot, progress=False)
            df = fp.to_dataframe()
        except Exception:
            failed.append(cid); continue

        for (_, resid, itype) in df.columns:
            if df[(_, resid, itype)].iloc[0]:
                rn = "".join(c for c in str(resid) if c.isalpha())[:3]
                num = "".join(c for c in str(resid) if c.isdigit())
                aligned = (int(num) + offset) if num else ""
                rows.append({"compound": cid, "residue": str(resid),
                             "aligned_pos": aligned, "resname": rn,
                             "interaction": itype})

    with open(f"results/interactions_{name}.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["compound","residue","aligned_pos","resname","interaction"])
        w.writeheader(); w.writerows(rows)

    print(f"{name}: {len(poses)-len(failed)} poses analysed, {len(rows)} interactions")
    if failed:
        print(f"   could not process: {', '.join(failed)}")
    return rows

# ---------------------------------------------------------------- main
print("Running ProLIF - this takes a few minutes\n")
data = {t: run_target(t) for t in TARGETS}

byc = {t: defaultdict(set) for t in TARGETS}
for t, rows in data.items():
    for r in rows:
        byc[t][r["compound"]].add((r["aligned_pos"], r["resname"], r["interaction"]))

PAIRS = [("S01","S01_AGLYC"),("S02","S02_AGLYC"),("S03","S03_AGLYC"),
         ("S04","S04_AGLYC"),("S05","S05_AGLYC"),("S06","S06_AGLYC"),
         ("J07","J07_AGLYC"),("C06","C06_C12_AGLYC"),("C07","C07_AGLYC"),
         ("C10","C10_AGLYC"),("C01","C01_AGLYC"),("C05","C05_AGLYC")]

sel = {}
try:
    for r in csv.DictReader(open("results/selectivity.csv", encoding="utf-8-sig")):
        sel[r["id"]] = float(r["selectivity"])
except OSError:
    pass

out = []
out.append("INTERACTION FINGERPRINT - GLYCOSIDE vs AGLYCONE")
out.append("=" * 88)
out.append("n(B1) and n(B10) = number of distinct interactions detected in each enzyme.")
out.append("A compound that interacts more in AKR1B1 than AKR1B10 should be selective.\n")
out.append(f"{'COMPOUND':<18}{'SEL':>7}{'n(B1)':>7}{'n(B10)':>8}{'DIFF':>7}   TOP AKR1B1-ONLY CONTACTS")
out.append("-" * 88)

for g, a in PAIRS:
    for cid in (g, a):
        b1, b10 = byc["AKR1B1"].get(cid, set()), byc["AKR1B10"].get(cid, set())
        if not b1 and not b10: continue
        only1 = sorted({f"{rn}{p}" for p, rn, _ in b1} - {f"{rn}{p}" for p, rn, _ in b10})
        s = sel.get(cid, float("nan"))
        out.append(f"{cid:<18}{s:>7.2f}{len(b1):>7}{len(b10):>8}{len(b1)-len(b10):>7}   {', '.join(only1[:6])}")
    out.append("")

txt = "\n".join(out)
open("results/interaction_report.txt", "w", encoding="utf-8").write(txt)
print("\n" + txt)
print("\nWritten: results/interactions_*.csv and results/interaction_report.txt")
