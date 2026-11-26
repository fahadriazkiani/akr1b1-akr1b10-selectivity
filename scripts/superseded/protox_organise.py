"""
Organise the ProTox-3.0 PDFs and extract them into one table.

ProTox's PDF contains the prediction table and nothing else - no compound
name, no SMILES. So a downloaded file can only be identified by the order it
was downloaded in, which is fragile. This script fixes that permanently by
copying each PDF to a filename that states the compound, then parsing them.

RUN from the Carthamus Project folder:
    python scripts/protox_organise.py

It does two things:

STEP 1  Copies the PDFs whose identity is certain into
        admet/Protox 3.0/named/<COMPOUND_ID>.pdf
        Originals are left untouched, nothing is overwritten, and anything
        already present is skipped with a message.

STEP 2  Parses every PDF in named/ into admet/protox_summary.csv

How the certain ones were identified: downloads 1-9 and 14-16 were matched by
their aryl-hydrocarbon-receptor and estrogen-receptor predictions, which
separate flavonoids from non-flavonoids cleanly. That pattern fitted
compounds 1-9 and the three control drugs exactly. Download 10 turned out to
be a byte-identical duplicate of download 4. Downloads 11-13 could not be
told apart, because piperine binds the aryl hydrocarbon receptor like a
flavonoid does, so those three compounds must be re-run and saved directly
into named/ as C10_AGLYC.pdf, C19.pdf and D04.pdf.
"""
import os
import re
import csv
import glob
import shutil
import subprocess
import sys

FOLDER = os.path.join("admet", "Protox 3.0")
NAMED = os.path.join(FOLDER, "named")
OUT = os.path.join("admet", "protox_summary.csv")

# download number (1 = the file with no number in its name) -> compound id
CERTAIN = {
    1:  "C02",            # Cyanidin
    2:  "C07_AGLYC",      # Isorhamnetin
    3:  "C17",            # Morin
    4:  "C16",            # Luteolin
    5:  "C15",            # Coumarin
    6:  "C06_C12_AGLYC",  # Quercetin
    7:  "C03",            # 4-Hydroxybenzoic acid
    8:  "C18",            # Apigenin
    9:  "C09",            # 1-Caffeoylquinic acid
    14: "CTRL1",          # Epalrestat
    15: "CTRL2",          # Sorbinil
    16: "CTRL3",          # Tolrestat
}
NEEDED = ["C10_AGLYC", "C19", "D04"]   # re-run these and save into named/

# the endpoints worth putting in a table; ProTox reports many more
WANTED = [
    ("dili", "hepatotoxicity"), ("neuro", "neurotoxicity"),
    ("nephro", "nephrotoxicity"), ("respi", "respiratory_tox"),
    ("cardio", "cardiotoxicity"), ("carcino", "carcinogenicity"),
    ("immuno", "immunotoxicity"), ("mutagen", "mutagenicity"),
    ("cyto", "cytotoxicity"), ("clinical", "clinical_toxicity"),
    ("nr_ahr", "AhR"), ("nr_er", "ER_alpha"), ("nr_aromatase", "aromatase"),
    ("sr_p53", "p53"), ("sr_mmp", "mito_membrane_potential"),
]


def download_number(path):
    """'...chemicals (7).pdf' -> 8.  The unnumbered file is download 1."""
    m = re.search(r"\((\d+)\)\.pdf$", os.path.basename(path))
    return int(m.group(1)) + 1 if m else 1


def read_pdf(path):
    try:
        t = subprocess.run(["pdftotext", "-layout", path, "-"],
                           capture_output=True, text=True).stdout
    except FileNotFoundError:
        sys.exit("pdftotext is not installed.\n"
                 "Run:  conda install --override-channels -c conda-forge poppler -y")
    return {m[0]: (m[1], float(m[2]))
            for m in re.findall(r"(\w+)\s+(Active|Inactive)\s+([\d.]+)", t)}


def step1_copy():
    if not os.path.isdir(FOLDER):
        sys.exit(f"Folder not found: {FOLDER}")
    os.makedirs(NAMED, exist_ok=True)
    originals = [p for p in glob.glob(os.path.join(FOLDER, "*.pdf"))]
    by_num = {download_number(p): p for p in originals}

    print("STEP 1 - copying the PDFs whose identity is certain")
    print("-" * 70)
    for num, cid in sorted(CERTAIN.items()):
        src = by_num.get(num)
        dst = os.path.join(NAMED, f"{cid}.pdf")
        if src is None:
            print(f"   download {num:>2} missing, expected {cid}")
            continue
        if os.path.exists(dst):
            print(f"   {cid + '.pdf':<20} already there, left alone")
            continue
        shutil.copy2(src, dst)
        print(f"   {cid + '.pdf':<20} <- {os.path.basename(src)}")

    print("\n   These three must be re-run on ProTox and saved into")
    print(f"   {NAMED}")
    for cid in NEEDED:
        state = "FOUND" if os.path.exists(os.path.join(NAMED, f"{cid}.pdf")) else "still missing"
        print(f"      {cid + '.pdf':<20} {state}")
    print()


def step2_parse():
    print("STEP 2 - parsing")
    print("-" * 70)
    files = sorted(glob.glob(os.path.join(NAMED, "*.pdf")))
    if not files:
        print("   nothing in named/ yet")
        return

    sel = {}
    try:
        with open("admet/admet_reference.csv", encoding="utf-8-sig") as fh:
            for r in csv.DictReader(fh):
                sel[r["id"]] = (r["name"], r["selectivity"])
    except OSError:
        pass

    rows = []
    for f in files:
        cid = os.path.splitext(os.path.basename(f))[0]
        p = read_pdf(f)
        name, s = sel.get(cid, ("", ""))
        row = {"id": cid, "name": name, "selectivity": s,
               "n_endpoints": len(p)}
        for short, label in WANTED:
            v = p.get(short)
            row[label] = v[0] if v else ""
            row[label + "_prob"] = v[1] if v else ""
        rows.append(row)

    rows.sort(key=lambda r: -float(r["selectivity"] or -99))
    cols = ["id", "name", "selectivity", "n_endpoints"]
    for _, label in WANTED:
        cols += [label, label + "_prob"]
    with open(OUT, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)

    print(f"   {len(rows)} compounds parsed\n")
    print(f"{'ID':<16}{'SEL':>7}{'hepat':>7}{'neuro':>7}{'carcino':>9}"
          f"{'mutagen':>9}{'cardio':>8}{'n':>5}")
    for r in rows:
        s = r["selectivity"]
        print(f"{r['id']:<16}{(float(s) if s else 0):>+7.2f}"
              f"{r['hepatotoxicity'][:3]:>7}{r['neurotoxicity'][:3]:>7}"
              f"{r['carcinogenicity'][:3]:>9}{r['mutagenicity'][:3]:>9}"
              f"{r['cardiotoxicity'][:3]:>8}{r['n_endpoints']:>5}")
    print(f"\n   An endpoint count below 45 means ProTox could not compute some")
    print(f"   models for that molecule. Say so rather than treating the gaps")
    print(f"   as negatives.")
    print(f"\nWritten: {OUT}")


if __name__ == "__main__":
    step1_copy()
    step2_parse()
