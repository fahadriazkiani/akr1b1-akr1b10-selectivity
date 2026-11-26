"""
Strips PDB header records (SEQRES, HELIX, SHEET, etc.) out of receptor PDBQT
files. Open Babel copies them across from the source PDB, but AutoDock Vina
only accepts coordinate records in a rigid receptor and refuses the file.

Overwrites the .pdbqt files in place. They can always be regenerated from the
.pdb files with obabel if needed.

Run from the Carthamus Project folder, in the dock environment:
    python scripts/clean_pdbqt.py
"""
import os, shutil

RECEPTORS = [
    "proteins/prepared/1us0.pdbqt",
    "proteins/prepared/1zua.pdbqt",
]

KEEP = ("ATOM", "HETATM", "ROOT", "ENDROOT", "BRANCH", "ENDBRANCH", "TORSDOF")

for path in RECEPTORS:
    if not os.path.exists(path):
        print(f"SKIP  {path} - not found")
        continue

    with open(path) as fh:
        lines = fh.readlines()

    kept = [l for l in lines if l.startswith(KEEP)]
    dropped = len(lines) - len(kept)

    if dropped == 0:
        print(f"OK    {path} - already clean ({len(kept)} coordinate lines)")
        continue

    shutil.copy(path, path + ".bak")

    with open(path, "w") as fh:
        fh.writelines(kept)

    tags = sorted({l.split()[0] for l in lines if not l.startswith(KEEP) and l.strip()})
    print(f"FIXED {path}")
    print(f"        removed {dropped} header lines: {', '.join(tags[:8])}")
    print(f"        kept    {len(kept)} coordinate lines")
    print(f"        backup  {os.path.basename(path)}.bak")
