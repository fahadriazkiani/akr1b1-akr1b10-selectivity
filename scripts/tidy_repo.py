"""
Tidy the project for publication as a public repository.

RUN from the Carthamus Project folder:
    python scripts/tidy_repo.py

NOTHING IS DELETED. Superseded scripts are MOVED into scripts/superseded/,
which keeps the provenance of how the analysis developed while making it
obvious which scripts are the live pipeline. If you want any of them back,
move the file out again.

It also writes a .gitignore, because a few folders are large, duplicated or
regenerable and should not go into git.

Run with --dry-run first to see what it would do.
"""
import os
import shutil
import sys

SUPERSEDED = {
    "analyse.py":            "replaced by analyse2.py, which rebuilds the score "
                             "table from the pose files instead of trusting a CSV",
    "interactions.py":       "first attempt; failed on protein bond perception",
    "interactions_fixed.py": "second attempt; still hit the Windows multiprocessing loop",
    "interactions_v3.py":    "working single-seed version, superseded by the "
                             "three-seed consensus in interactions_v4.py",
    "diag_prolif.py":        "one-off diagnostic used to find out which protein "
                             "reader and ligand route worked",
    "verify_admet.py":       "superseded by verify_admet2.py",
    "run_docking.py":        "serial docking driver, superseded by dock_parallel.py",
}

GITIGNORE = """\
# Regenerable working files
results/_diag/
results/_poses_sdf/
results/_v3/
results/_v4/
figures/complexes/

# Saved web pages: the HTML itself is the record and is kept; the asset
# folders beside it are browser boilerplate and are large
admet/**/*_files/

# OS and editor noise
Thumbs.db
.DS_Store
__pycache__/
*.pyc
.ipynb_checkpoints/

# Conda/venv
env/
venv/
"""

NOTE = """\
# Superseded scripts

These are earlier versions, kept so the development of the analysis stays
visible. They are NOT part of the pipeline and several of them contain bugs
that were the reason for replacing them. Do not run them expecting results.

The live pipeline is listed in the repository README.

"""


def main():
    dry = "--dry-run" in sys.argv
    here = os.path.abspath(".")
    if not os.path.isdir("scripts"):
        sys.exit("Run this from the Carthamus Project folder "
                 f"(no scripts/ directory in {here})")

    dest = os.path.join("scripts", "superseded")
    moved, missing = [], []

    print("MOVING SUPERSEDED SCRIPTS" + ("  (dry run)" if dry else ""))
    print("-" * 70)
    for name, why in SUPERSEDED.items():
        src = os.path.join("scripts", name)
        if not os.path.exists(src):
            missing.append(name)
            continue
        dst = os.path.join(dest, name)
        if os.path.exists(dst):
            print(f"   {name:<24} already in superseded/, left alone")
            continue
        print(f"   {name:<24} -> superseded/")
        if not dry:
            os.makedirs(dest, exist_ok=True)
            shutil.move(src, dst)
        moved.append((name, why))

    if missing:
        print(f"\n   not present (fine): {', '.join(missing)}")

    if moved and not dry:
        with open(os.path.join(dest, "README.md"), "w", encoding="utf-8") as fh:
            fh.write(NOTE)
            for name, why in moved:
                fh.write(f"- **{name}** — {why}\n")
        print(f"\n   wrote {dest}/README.md explaining each one")

    gi = ".gitignore"
    if os.path.exists(gi):
        print(f"\n   {gi} already exists, left alone - check it covers:")
        for line in GITIGNORE.splitlines():
            if line and not line.startswith("#"):
                print(f"      {line}")
    else:
        print(f"\n   writing {gi}")
        if not dry:
            with open(gi, "w", encoding="utf-8") as fh:
                fh.write(GITIGNORE)

    print("\nSTILL TO DO BY HAND")
    print("-" * 70)
    print("   1. conda env export --no-builds > environment.yml")
    print("      then open it and delete the 'prefix:' line at the bottom,")
    print("      which contains your local path and is not portable")
    print("   2. Add a LICENSE file (MIT for the code)")
    print("   3. Check nothing private is in the repo before pushing:")
    print("      no API keys, no personal paths in committed files")


if __name__ == "__main__":
    main()
