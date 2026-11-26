"""
Merge a receptor and a docked pose into one PDB file, ready for ChimeraX.

RUN from the Carthamus Project folder:
    python scripts/make_complex.py

Writes into figures/complexes/ :
    AKR1B1_<compound>.pdb
    AKR1B10_<compound>.pdb

Why this exists. ChimeraX's matchmaker moves one model at a time, so if the
receptor and the ligand are opened as separate models, superimposing the two
enzymes moves the proteins but leaves the ligands behind. Merging each
receptor with its pose first means one model per complex, and matchmaker then
moves protein and ligand together. It also saves opening four files and
keeping track of which model number is which.

The ligand is written as HETATM, residue name LIG, chain Z, residue number
900, so `/Z` or `:LIG` selects it in ChimeraX and nothing collides with the
protein numbering.

NOTE ON RESIDUE NUMBERS. The two structures are offset by one. A position
that the analysis calls 113 is residue 113 in the 1US0 file but residue 114
in the 1ZUA file. This script prints the correct numbers for each enzyme
when it finishes - use those in ChimeraX, not the aligned numbers from the
figures.
"""
import os
import sys

RECEPTORS = {
    "AKR1B1":  ("proteins/prepared/1us0_prepared.pdb", 0),
    "AKR1B10": ("proteins/prepared/1zua_prepared.pdb", -1),
}
POSE_DIR = "results/_v4"
OUT = os.path.join("figures", "complexes")
SEED = 42

# change this list to render other compounds
COMPOUNDS = ["C07_AGLYC", "C07", "C06_C12_AGLYC", "CTRL1"]

POCKET = [113, 299, 300, 303]
CONSERVED = [20, 48, 79, 111]


def read_sdf_atoms(path):
    """Return [(element, x, y, z)] from the first molecule of an SDF."""
    lines = open(path).read().splitlines()
    if len(lines) < 4:
        raise ValueError(f"{path} is too short to be an SDF")
    counts = lines[3]
    try:                      # fixed-width V2000 counts line
        n_atoms = int(counts[0:3])
    except ValueError:
        n_atoms = int(counts.split()[0])
    atoms = []
    for line in lines[4:4 + n_atoms]:
        x, y, z = float(line[0:10]), float(line[10:20]), float(line[20:30])
        element = line[31:34].strip()
        atoms.append((element, x, y, z))
    if len(atoms) != n_atoms:
        raise ValueError(f"{path}: expected {n_atoms} atoms, read {len(atoms)}")
    return atoms


def merge(receptor_path, pose_path, out_path):
    kept = 0
    with open(out_path, "w") as out:
        for line in open(receptor_path):
            if line.startswith(("ATOM", "HETATM")):
                out.write(line)
                kept += 1
        out.write("TER\n")

        serial = kept + 2
        counter = {}
        for element, x, y, z in read_sdf_atoms(pose_path):
            counter[element] = counter.get(element, 0) + 1
            name = f"{element}{counter[element]}"[:4]
            out.write(
                f"HETATM{serial:>5} {name:<4} LIG Z 900    "
                f"{x:>8.3f}{y:>8.3f}{z:>8.3f}  1.00  0.00"
                f"{element:>12}\n")
            serial += 1
        out.write("END\n")
    return kept, serial - kept - 2


def main():
    os.makedirs(OUT, exist_ok=True)
    made = []
    for cid in COMPOUNDS:
        for tag, (receptor, _) in RECEPTORS.items():
            pose = f"{POSE_DIR}/{tag}_{cid}_{SEED}.sdf"
            if not os.path.exists(receptor):
                sys.exit(f"missing receptor: {receptor}")
            if not os.path.exists(pose):
                print(f"   skipped {tag} {cid}: no pose at {pose}")
                continue
            dst = os.path.join(OUT, f"{tag}_{cid}.pdb")
            n_prot, n_lig = merge(receptor, pose, dst)
            print(f"   {os.path.basename(dst):<34} "
                  f"{n_prot} receptor atoms + {n_lig} ligand atoms")
            made.append(dst)

    print(f"\n{len(made)} complexes written to {OUT}/")
    print("\nRESIDUE NUMBERS TO USE IN CHIMERAX")
    print("-" * 58)
    print(f"{'position in the paper':<24}{'1US0 file':>12}{'1ZUA file':>12}")
    for group, label in ((POCKET, "pocket"), (CONSERVED, "conserved")):
        for p in group:
            print(f"{label + ' ' + str(p):<24}{p:>12}{p + 1:>12}")
    print()
    print("AKR1B1  pocket:    " + ",".join(str(p) for p in POCKET))
    print("AKR1B10 pocket:    " + ",".join(str(p + 1) for p in POCKET))
    print("AKR1B1  conserved: " + ",".join(str(p) for p in CONSERVED))
    print("AKR1B10 conserved: " + ",".join(str(p + 1) for p in CONSERVED))


if __name__ == "__main__":
    main()
