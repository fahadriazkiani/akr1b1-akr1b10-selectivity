"""
DIAGNOSTIC - not the analysis. Finds out which way of loading the protein
and the ligand actually works on this machine, and prints the real errors
instead of hiding them.

RUN from the Carthamus Project folder:
    python scripts/diag_prolif.py

Takes about a minute. Prints a verdict at the end. Writes nothing important.
"""
import os, sys, glob, subprocess, traceback

import prolif as plf
import MDAnalysis as mda
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit import RDLogger
RDLogger.DisableLog("rdApp.*")

import warnings
warnings.filterwarnings("ignore")

PDBS = {"AKR1B1": "proteins/prepared/1us0_prepared.pdb",
        "AKR1B10": "proteins/prepared/1zua_prepared.pdb"}
TMP = "results/_diag"
os.makedirs(TMP, exist_ok=True)


def short(e):
    s = str(e).replace("\n", " ")
    return s[:200] + (" ..." if len(s) > 200 else "")


# ------------------------------------------------------------ protein routes
def protein_only_pdb(src, dst):
    """Keep just the amino-acid atoms. Drops NADP, waters, ANISOU, SEQRES."""
    keep = 0
    with open(src) as fin, open(dst, "w") as fout:
        for line in fin:
            if line.startswith("ATOM"):
                fout.write(line)
                keep += 1
        fout.write("END\n")
    return keep


def route_rdkit_templates(pdb, tag):
    clean = f"{TMP}/{tag}_protonly.pdb"
    n = protein_only_pdb(pdb, clean)
    mol = Chem.MolFromPDBFile(clean, removeHs=False, sanitize=True,
                              proximityBonding=False)
    if mol is None:
        raise RuntimeError("RDKit returned None (could not parse or sanitize)")
    return plf.Molecule(mol), f"{n} atoms, templates only"


def route_rdkit_proximity(pdb, tag):
    clean = f"{TMP}/{tag}_protonly.pdb"
    n = protein_only_pdb(pdb, clean)
    mol = Chem.MolFromPDBFile(clean, removeHs=False, sanitize=True,
                              proximityBonding=True)
    if mol is None:
        raise RuntimeError("RDKit returned None (could not parse or sanitize)")
    return plf.Molecule(mol), f"{n} atoms, templates + proximity"


def route_mda_tuned(pdb, tag):
    u = mda.Universe(pdb)
    sel = u.select_atoms("protein")
    sel.guess_bonds(vdwradii={"H": 0.5, "S": 2.2})
    return plf.Molecule.from_mda(sel), f"{len(sel)} atoms, {len(sel.bonds)} bonds"


def route_mda_default(pdb, tag):
    u = mda.Universe(pdb)
    sel = u.select_atoms("protein")
    sel.guess_bonds()
    return plf.Molecule.from_mda(sel), f"{len(sel)} atoms, {len(sel.bonds)} bonds"


ROUTES = [("rdkit_templates", route_rdkit_templates),
          ("rdkit_proximity", route_rdkit_proximity),
          ("mda_tuned", route_mda_tuned),
          ("mda_default", route_mda_default)]

print("=" * 78)
print("PART 1 - loading the protein")
print("=" * 78)

winners = {}
for tag, pdb in PDBS.items():
    print(f"\n{tag}  ({pdb})")
    if not os.path.exists(pdb):
        print("   FILE MISSING - check the path")
        continue
    for rname, fn in ROUTES:
        try:
            mol, info = fn(pdb, tag)
            nres = len(mol.residues)
            print(f"   OK    {rname:<18} {info}, {nres} residues")
            winners.setdefault(tag, rname)
        except Exception as e:
            print(f"   fail  {rname:<18} {type(e).__name__}: {short(e)}")

print("\nProtein routes that worked:", winners if winners else "NONE")

# ------------------------------------------------------------ ligand route
print("\n" + "=" * 78)
print("PART 2 - loading one docked pose and fingerprinting it")
print("=" * 78)

TEST = [("AKR1B1", "CTRL1"), ("AKR1B1", "C07_AGLYC")]

print("\nobabel version:")
r = subprocess.run(["obabel", "-V"], capture_output=True, text=True)
print("  ", (r.stdout + r.stderr).strip()[:120])


def strip_nonpolar_h(mol):
    """Remove only the hydrogens on carbon, so the template matches an
    AutoDock pose, which keeps hydrogens on N and O and nothing else."""
    rw = Chem.RWMol(mol)
    drop = [a.GetIdx() for a in mol.GetAtoms()
            if a.GetAtomicNum() == 1
            and a.GetNeighbors()
            and a.GetNeighbors()[0].GetAtomicNum() == 6]
    for i in sorted(drop, reverse=True):
        rw.RemoveAtom(i)
    m = rw.GetMol()
    Chem.SanitizeMol(m)
    return m


for tgt, cid in TEST:
    print(f"\n--- {tgt} / {cid} ---")
    pose = f"results/poses/{tgt}_{cid}_42.pdbqt"
    sdf = f"{TMP}/{tgt}_{cid}.sdf"
    if not os.path.exists(pose):
        print("   pose file missing:", pose)
        continue

    # 2a. obabel conversion, with the error shown
    r = subprocess.run(["obabel", pose, "-O", sdf, "-f", "1", "-l", "1"],
                       capture_output=True, text=True)
    msg = (r.stdout + r.stderr).strip().replace("\n", " | ")
    size = os.path.getsize(sdf) if os.path.exists(sdf) else 0
    print(f"   obabel rc={r.returncode} out={size} bytes :: {msg[:160]}")
    if size == 0:
        print("   -> obabel produced nothing. This is the ligand bug.")
        continue

    # 2b. read it back
    try:
        raw = Chem.MolFromMolFile(sdf, removeHs=False, sanitize=False)
        print(f"   obabel SDF read: {raw.GetNumAtoms()} atoms" if raw
              else "   obabel SDF read: None")
    except Exception as e:
        print("   obabel SDF read failed:", short(e)); continue

    # 2c. restore bond orders from the verified structure
    tpl_path = f"ligands/{cid}.sdf"
    fixed = None
    try:
        tpl = Chem.MolFromMolFile(tpl_path, removeHs=False)
        tpl_p = strip_nonpolar_h(tpl)
        print(f"   template {cid}.sdf: {tpl.GetNumAtoms()} atoms, "
              f"{tpl_p.GetNumAtoms()} after dropping C-H")
        fixed = AllChem.AssignBondOrdersFromTemplate(tpl_p, raw)
        Chem.SanitizeMol(fixed)
        print(f"   bond orders restored from template: OK "
              f"({fixed.GetNumAtoms()} atoms)")
    except Exception as e:
        print("   template match failed:", type(e).__name__, short(e))

    # 2d. fingerprint, with and without the template fix
    for label, mol in (("template-fixed", fixed), ("obabel-only", raw)):
        if mol is None:
            continue
        if not winners.get(tgt):
            print("   no working protein route, cannot fingerprint")
            break
        rname = winners[tgt]
        try:
            prot, _ = dict(ROUTES)[rname](PDBS[tgt], tgt)
            lig = plf.Molecule.from_rdkit(mol)
            fp = plf.Fingerprint()
            fp.run_from_iterable([lig], prot, progress=False)
            df = fp.to_dataframe()
            cols = list(df.columns)
            print(f"   {label:<15} {len(cols)} interactions detected")
            for c in cols[:8]:
                print(f"        {c[1]}  {c[2]}")
            if len(cols) > 8:
                print(f"        ... and {len(cols)-8} more")
        except Exception as e:
            print(f"   {label:<15} FAILED {type(e).__name__}: {short(e)}")
            traceback.print_exc(limit=2)

print("\n" + "=" * 78)
print("Send me everything above and I will write the real script to match.")
print("=" * 78)
