"""
Builds 3D ligand files from compounds_FINAL.csv.

SMILES -> 3D coordinates (RDKit, ETKDGv3) -> energy minimised -> SDF
      -> PDBQT at pH 7.4 with Gasteiger charges (Open Babel)

Run from the Carthamus Project folder, in the dock environment:
    conda activate dock
    python scripts/make_ligands.py

Writes:  ligands/<ID>.sdf  and  ligands/<ID>.pdbqt
         ligands/_ligand_prep_log.csv   (what happened to each compound)
"""
import csv, os, subprocess, sys
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.Descriptors import MolWt, NumRotatableBonds
from rdkit import RDLogger
RDLogger.DisableLog('rdApp.*')

CSV_IN   = "compounds/compounds_FINAL.csv"
OUT_DIR  = "ligands"
SEED     = 42

os.makedirs(OUT_DIR, exist_ok=True)

def embed(mol):
    """Try progressively harder to get a 3D conformer. Returns method used."""
    ps = AllChem.ETKDGv3()
    ps.randomSeed = SEED
    if AllChem.EmbedMolecule(mol, ps) == 0:
        return "ETKDGv3"
    ps.useRandomCoords = True
    if AllChem.EmbedMolecule(mol, ps) == 0:
        return "ETKDGv3+randomCoords"
    if AllChem.EmbedMolecule(mol, randomSeed=SEED, useRandomCoords=True,
                             maxAttempts=2000) == 0:
        return "fallback"
    return None

def minimise(mol):
    try:
        if AllChem.MMFFHasAllMoleculeParams(mol):
            AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
            return "MMFF94"
    except Exception:
        pass
    try:
        AllChem.UFFOptimizeMolecule(mol, maxIters=2000)
        return "UFF"
    except Exception:
        return "none"

rows = list(csv.DictReader(open(CSV_IN, encoding="utf-8-sig")))
log, ok, failed = [], 0, 0

print(f"Reading {len(rows)} compounds from {CSV_IN}\n")

for r in rows:
    cid  = r["id"].strip()
    name = r["name"].strip()
    smi  = r.get("smiles", "").strip()

    rec = {"id": cid, "name": name, "priority": r.get("priority", ""),
           "mw": "", "rot_bonds": "", "embed": "", "minimise": "",
           "pdbqt": "", "status": ""}

    if not smi:
        rec["status"] = "SKIPPED - no SMILES"
        log.append(rec); failed += 1
        print(f"  SKIP  {cid:<12} no SMILES")
        continue

    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        rec["status"] = "FAILED - SMILES will not parse"
        log.append(rec); failed += 1
        print(f"  FAIL  {cid:<12} SMILES will not parse")
        continue

    rec["mw"] = f"{MolWt(mol):.1f}"
    rec["rot_bonds"] = NumRotatableBonds(mol)

    mol = Chem.AddHs(mol)
    method = embed(mol)
    if method is None:
        rec["status"] = "FAILED - could not generate 3D coordinates"
        log.append(rec); failed += 1
        print(f"  FAIL  {cid:<12} 3D embedding failed ({rec['rot_bonds']} rot bonds)")
        continue
    rec["embed"] = method
    rec["minimise"] = minimise(mol)

    sdf = os.path.join(OUT_DIR, f"{cid}.sdf")
    mol.SetProp("_Name", f"{cid} {name}")
    Chem.MolToMolFile(mol, sdf)

    pdbqt = os.path.join(OUT_DIR, f"{cid}.pdbqt")
    res = subprocess.run(
        ["obabel", sdf, "-O", pdbqt, "-p", "7.4", "--partialcharge", "gasteiger"],
        capture_output=True, text=True)

    if os.path.exists(pdbqt) and os.path.getsize(pdbqt) > 0:
        rec["pdbqt"] = "ok"
        rec["status"] = "OK"
        ok += 1
        flag = "  <-- high flexibility" if rec["rot_bonds"] > 10 else ""
        print(f"  OK    {cid:<12} MW {rec['mw']:>7}  {rec['rot_bonds']:>2} rot bonds  "
              f"{rec['embed']}{flag}")
    else:
        rec["status"] = "FAILED - obabel could not write PDBQT"
        failed += 1
        print(f"  FAIL  {cid:<12} obabel PDBQT conversion failed")
        if res.stderr.strip():
            print(f"        {res.stderr.strip()[:120]}")

    log.append(rec)

with open(os.path.join(OUT_DIR, "_ligand_prep_log.csv"), "w", newline="",
          encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(log[0].keys()))
    w.writeheader(); w.writerows(log)

print(f"\n{'='*64}")
print(f"  prepared : {ok}")
print(f"  failed   : {failed}")
print(f"  log      : {OUT_DIR}/_ligand_prep_log.csv")
print(f"{'='*64}")

high = [l for l in log if l["status"] == "OK" and l["rot_bonds"] and int(l["rot_bonds"]) > 10]
if high:
    print(f"\n{len(high)} compounds have more than 10 rotatable bonds.")
    print("Vina's scoring degrades with flexibility - the three-seed spread")
    print("in the docking run will show which of these are unreliable.\n")
    for l in sorted(high, key=lambda x: -int(x["rot_bonds"]))[:10]:
        print(f"    {l['id']:<12}{str(l['rot_bonds']):>3} rot bonds   {l['name'][:40]}")
