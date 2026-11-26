"""
Docks every prepared ligand into both targets, three random seeds each.

57 ligands x 2 targets x 3 seeds = 342 runs.

Resumable: a run whose output file already holds a result is skipped, so you
can stop this with Ctrl-C and restart it later without losing work.

Run from the Carthamus Project folder, in the dock environment:
    conda activate dock
    python scripts/run_docking.py

Writes:  results/poses/<TARGET>_<ID>_<SEED>.pdbqt
         results/all_scores.csv
"""
import csv, os, re, subprocess, sys, time, glob

VINA  = r"C:\Users\fahad\Vina\vina.exe"
SEEDS = [42, 1337, 2024]
CONFIGS = {"AKR1B1": "scripts/conf_1us0.txt",
           "AKR1B10": "scripts/conf_1zua.txt"}

POSE_DIR = "results/poses"
os.makedirs(POSE_DIR, exist_ok=True)

def read_config(path):
    cfg = {}
    for line in open(path):
        line = line.split("#")[0].strip()
        if "=" in line:
            k, v = line.split("=", 1)
            cfg[k.strip()] = v.strip()
    return cfg

def top_affinity(pdbqt):
    """First VINA RESULT line = best-scoring mode. None if absent."""
    try:
        with open(pdbqt) as fh:
            for line in fh:
                if line.startswith("REMARK VINA RESULT"):
                    return float(line.split()[3])
    except (OSError, ValueError, IndexError):
        pass
    return None

ligands = sorted(glob.glob("ligands/*.pdbqt"))
ligands = [l for l in ligands if not os.path.basename(l).startswith("native_")]
if not ligands:
    sys.exit("No ligand PDBQT files found. Run make_ligands.py first.")

total = len(ligands) * len(CONFIGS) * len(SEEDS)
print(f"{len(ligands)} ligands x {len(CONFIGS)} targets x {len(SEEDS)} seeds = {total} runs\n")

rows, done, skipped, failed = [], 0, 0, 0
started = time.time()

for target, conf_path in CONFIGS.items():
    cfg = read_config(conf_path)
    print(f"\n{'='*70}\n  {target}   receptor {cfg['receptor']}\n{'='*70}")

    for lig in ligands:
        cid = os.path.splitext(os.path.basename(lig))[0]
        for seed in SEEDS:
            out = os.path.join(POSE_DIR, f"{target}_{cid}_{seed}.pdbqt")

            existing = top_affinity(out)
            if existing is not None:
                rows.append({"target": target, "compound": cid,
                             "seed": seed, "affinity": existing})
                skipped += 1
                done += 1
                continue

            t0 = time.time()
            proc = subprocess.run(
                [VINA, "--config", conf_path, "--ligand", lig,
                 "--seed", str(seed), "--out", out],
                capture_output=True, text=True)
            dt = time.time() - t0

            score = top_affinity(out)
            done += 1

            if score is None:
                failed += 1
                err = (proc.stderr or proc.stdout or "").strip().splitlines()
                msg = err[-1][:90] if err else "no output produced"
                print(f"  FAIL  {cid:<14} seed {seed:<5} {msg}")
                rows.append({"target": target, "compound": cid,
                             "seed": seed, "affinity": ""})
            else:
                elapsed = time.time() - started
                eta = (elapsed / done) * (total - done)
                print(f"  {cid:<14} seed {seed:<5} {score:>8.3f} kcal/mol "
                      f"({dt:5.1f}s)   {done}/{total}  ETA {eta/60:.0f} min")
                rows.append({"target": target, "compound": cid,
                             "seed": seed, "affinity": score})

with open("results/all_scores.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=["target", "compound", "seed", "affinity"])
    w.writeheader(); w.writerows(rows)

mins = (time.time() - started) / 60
print(f"\n{'='*70}")
print(f"  completed : {done - failed} of {total}")
print(f"  reused    : {skipped} (already done on a previous run)")
print(f"  failed    : {failed}")
print(f"  time      : {mins:.0f} min")
print(f"  scores    : results/all_scores.csv")
print(f"{'='*70}")
