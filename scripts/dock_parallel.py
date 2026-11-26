"""
Docks every prepared ligand into both targets, three random seeds each,
running several Vina processes concurrently.

Identical science to the serial version - same exhaustiveness, same seeds,
same boxes. Only the scheduling changes.

Resumable: runs that already have a result are skipped.

Run from the Carthamus Project folder, in the dock environment:
    conda activate dock
    python scripts/dock_parallel.py

Optional: python scripts/dock_parallel.py 6     (force 6 workers)

Finding Vina. The executable is looked for in this order: the VINA_PATH
environment variable, then whatever "vina" resolves to on PATH. Set the
variable if your copy lives somewhere else:

    Windows   set VINA_PATH=C:\\path\\to\\vina.exe
    Linux/mac export VINA_PATH=/path/to/vina
"""
import csv, os, sys, time, glob, threading, subprocess, shutil
from concurrent.futures import ThreadPoolExecutor, as_completed


def find_vina():
    explicit = os.environ.get("VINA_PATH")
    if explicit:
        if not os.path.exists(explicit):
            sys.exit(f"VINA_PATH is set to {explicit}, but nothing is there.")
        return explicit
    found = shutil.which("vina") or shutil.which("vina.exe")
    if found:
        return found
    sys.exit("AutoDock Vina was not found.\n"
             "Put it on your PATH, or set VINA_PATH to the executable:\n"
             "    Windows    set VINA_PATH=C:\\path\\to\\vina.exe\n"
             "    Linux/mac  export VINA_PATH=/path/to/vina")


VINA  = find_vina()
SEEDS = [42, 1337, 2024]
CONFIGS = {"AKR1B1": "scripts/conf_1us0.txt",
           "AKR1B10": "scripts/conf_1zua.txt"}
POSE_DIR = "results/poses"

CORES = os.cpu_count() or 4
WORKERS = int(sys.argv[1]) if len(sys.argv) > 1 else max(2, CORES // 2)
CPU_PER_RUN = max(1, CORES // WORKERS)

os.makedirs(POSE_DIR, exist_ok=True)

def top_affinity(pdbqt):
    try:
        with open(pdbqt) as fh:
            for line in fh:
                if line.startswith("REMARK VINA RESULT"):
                    return float(line.split()[3])
    except (OSError, ValueError, IndexError):
        pass
    return None

# slowest ligands first, so the tail of the run isn't one monster alone
rot = {}
try:
    for r in csv.DictReader(open("ligands/_ligand_prep_log.csv", encoding="utf-8-sig")):
        if r.get("rot_bonds"):
            rot[r["id"]] = int(r["rot_bonds"])
except OSError:
    pass

MAX_ROT_BONDS = 15   # above this, Vina's scoring is not reliable

ligands = [l for l in sorted(glob.glob("ligands/*.pdbqt"))
           if not os.path.basename(l).startswith("native_")]

excluded = [l for l in ligands
            if rot.get(os.path.splitext(os.path.basename(l))[0], 0) > MAX_ROT_BONDS]
ligands = [l for l in ligands if l not in excluded]
ligands.sort(key=lambda p: -rot.get(os.path.splitext(os.path.basename(p))[0], 0))

if excluded:
    print(f"EXCLUDED {len(excluded)} compounds with more than {MAX_ROT_BONDS} rotatable bonds")
    print("(ligand flexibility beyond this exceeds the reliable range of the")
    print(" Vina scoring function - state this as a criterion in the methods)")
    for e in excluded:
        cid = os.path.splitext(os.path.basename(e))[0]
        print(f"    {cid:<14}{rot.get(cid, 0):>3} rotatable bonds")
    print()

jobs = [(t, c, lig, s) for t, c in CONFIGS.items() for lig in ligands for s in SEEDS]
total = len(jobs)

lock = threading.Lock()
state = {"done": 0, "failed": 0, "skipped": 0}
rows = []
started = time.time()

print(f"{len(ligands)} ligands x {len(CONFIGS)} targets x {len(SEEDS)} seeds = {total} runs")
print(f"{CORES} cores detected -> {WORKERS} parallel Vina processes, {CPU_PER_RUN} cpu each")
print("Slowest ligands are scheduled first.\n")

def run(job):
    target, conf, lig, seed = job
    cid = os.path.splitext(os.path.basename(lig))[0]
    out = os.path.join(POSE_DIR, f"{target}_{cid}_{seed}.pdbqt")

    cached = top_affinity(out)
    if cached is not None:
        return target, cid, seed, cached, 0.0, True

    t0 = time.time()
    subprocess.run([VINA, "--config", conf, "--ligand", lig,
                    "--seed", str(seed), "--cpu", str(CPU_PER_RUN),
                    "--out", out],
                   capture_output=True, text=True)
    return target, cid, seed, top_affinity(out), time.time() - t0, False

with ThreadPoolExecutor(max_workers=WORKERS) as pool:
    futures = [pool.submit(run, j) for j in jobs]
    for fut in as_completed(futures):
        target, cid, seed, score, dt, cached = fut.result()
        with lock:
            state["done"] += 1
            if cached:
                state["skipped"] += 1
            elif score is None:
                state["failed"] += 1
            d = state["done"]
            rows.append({"target": target, "compound": cid,
                         "seed": seed, "affinity": "" if score is None else score})
            if cached:
                continue
            elapsed = time.time() - started
            eta = (elapsed / max(1, d - state["skipped"])) * (total - d)
            if score is None:
                print(f"  FAIL  {target:<8}{cid:<14} seed {seed:<5}  no result   {d}/{total}")
            else:
                print(f"  {target:<8}{cid:<14} seed {seed:<5}{score:>8.2f}  "
                      f"({dt:5.1f}s)  {d}/{total}  ETA {eta/60:.0f} min")

rows.sort(key=lambda r: (r["target"], r["compound"], r["seed"]))
with open("results/all_scores.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=["target", "compound", "seed", "affinity"])
    w.writeheader(); w.writerows(rows)

print(f"\n{'='*70}")
print(f"  completed : {state['done'] - state['failed']} of {total}")
print(f"  reused    : {state['skipped']} from earlier runs")
print(f"  failed    : {state['failed']}")
print(f"  time      : {(time.time()-started)/60:.0f} min")
print(f"  scores    : results/all_scores.csv")
print(f"{'='*70}")
