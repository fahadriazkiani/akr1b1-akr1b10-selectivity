"""
Turns the raw docking scores into the selectivity analysis.

Reads  : results/all_scores.csv
         compounds/compounds_FINAL.csv
         ligands/_ligand_prep_log.csv
Writes : results/selectivity.csv      one row per compound, the main result
         results/summary.txt          readable version

Selectivity = mean(AKR1B10) - mean(AKR1B1)
  positive  -> binds aldose reductase MORE tightly than the counter-target
  near zero -> cannot tell the two enzymes apart
  negative  -> prefers AKR1B10

Run from the Carthamus Project folder:
    conda activate dock
    python scripts/analyse.py
"""
import csv, os, glob
from collections import defaultdict
from statistics import mean, stdev

def top_affinity(path):
    """First VINA RESULT line in a pose file = best-scoring mode."""
    try:
        with open(path) as fh:
            for line in fh:
                if line.startswith("REMARK VINA RESULT"):
                    return float(line.split()[3])
    except (OSError, ValueError, IndexError):
        pass
    return None

# Read straight from the pose files - they are the primary data.
# This does not depend on all_scores.csv existing.
scores = defaultdict(list)
raw = []
for path in glob.glob("results/poses/*.pdbqt"):
    stem = os.path.splitext(os.path.basename(path))[0]
    try:
        target, rest = stem.split("_", 1)
        compound, seed = rest.rsplit("_", 1)
    except ValueError:
        continue
    aff = top_affinity(path)
    if aff is None:
        continue
    scores[(compound, target)].append(aff)
    raw.append({"target": target, "compound": compound, "seed": seed, "affinity": aff})

if not raw:
    raise SystemExit("No pose files found in results/poses/ - has the docking run?")

raw.sort(key=lambda r: (r["target"], r["compound"], r["seed"]))
with open("results/all_scores.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=["target", "compound", "seed", "affinity"])
    w.writeheader(); w.writerows(raw)
print(f"Read {len(raw)} docking runs from results/poses/")
print(f"Rebuilt results/all_scores.csv\n")

meta = {r["id"]: r for r in
        csv.DictReader(open("compounds/compounds_FINAL.csv", encoding="utf-8-sig"))}
rot = {}
try:
    for r in csv.DictReader(open("ligands/_ligand_prep_log.csv", encoding="utf-8-sig")):
        if r.get("rot_bonds"):
            rot[r["id"]] = int(r["rot_bonds"])
except OSError:
    pass

rows = []
for cid in sorted({c for c, _ in scores}):
    b1 = scores.get((cid, "AKR1B1"), [])
    b10 = scores.get((cid, "AKR1B10"), [])
    if not b1 or not b10:
        continue
    m1, m10 = mean(b1), mean(b10)
    s1 = stdev(b1) if len(b1) > 1 else 0.0
    s10 = stdev(b10) if len(b10) > 1 else 0.0
    worst_sd = max(s1, s10)
    rows.append({
        "id": cid,
        "name": meta.get(cid, {}).get("name", ""),
        "priority": meta.get(cid, {}).get("priority", ""),
        "rot_bonds": rot.get(cid, ""),
        "AKR1B1_mean": round(m1, 2),  "AKR1B1_sd": round(s1, 3),  "AKR1B1_n": len(b1),
        "AKR1B10_mean": round(m10, 2), "AKR1B10_sd": round(s10, 3), "AKR1B10_n": len(b10),
        "selectivity": round(m10 - m1, 2),
        "confidence": "LOW - seeds disagree" if worst_sd > 0.5 else
                      ("MEDIUM" if worst_sd > 0.2 else "HIGH"),
    })

rows.sort(key=lambda r: -r["selectivity"])

cols = list(rows[0].keys())
with open("results/selectivity.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=cols); w.writeheader(); w.writerows(rows)

ctrl = {r["id"]: r for r in rows if r["id"].startswith("CTRL")}

def block(title, subset, note=""):
    out = [f"\n{title}\n{'-'*len(title)}"]
    if note:
        out.append(note)
    out.append(f"{'ID':<16}{'AKR1B1':>9}{'AKR1B10':>10}{'SELECT':>9}{'CONF':>8}   NAME")
    for r in subset:
        out.append(f"{r['id']:<16}{r['AKR1B1_mean']:>9}{r['AKR1B10_mean']:>10}"
                   f"{r['selectivity']:>9}{r['confidence'][:6]:>8}   {r['name'][:38]}")
    return "\n".join(out)

lines = []
lines.append("CARTHAMUS OXYACANTHA - AKR1B1 / AKR1B10 SELECTIVITY")
lines.append("=" * 72)
lines.append(f"{len(rows)} compounds scored against both targets, 3 seeds each.")
lines.append("Affinities in kcal/mol; more negative = tighter predicted binding.")
lines.append("Selectivity = AKR1B10 minus AKR1B1; positive favours aldose reductase.")

if ctrl:
    lines.append(block("REFERENCE DRUGS", [r for r in rows if r["id"].startswith("CTRL")]))

spiro = [r for r in rows if r["id"].startswith("S0")]
if spiro:
    lines.append(block("SPIRO COMPOUNDS (the novelty)", spiro))

lines.append(block("TOP 10 BY SELECTIVITY FOR AKR1B1", rows[:10]))
lines.append(block("TOP 10 TIGHTEST BINDERS TO AKR1B1",
                   sorted(rows, key=lambda r: r["AKR1B1_mean"])[:10]))

low = [r for r in rows if r["confidence"].startswith("LOW")]
if low:
    lines.append(block("SEEDS DISAGREE - treat these as unreliable", low,
                       "Standard deviation above 0.5 kcal/mol across three runs."))

txt = "\n".join(lines) + "\n"
open("results/summary.txt", "w", encoding="utf-8").write(txt)
print(txt)
print(f"\nWritten: results/selectivity.csv  and  results/summary.txt")
