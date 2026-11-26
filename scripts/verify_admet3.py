"""
Verify and parse every ADMET result collected so far.

RUN from the Carthamus Project folder:
    python scripts/verify_admet.py

This replaces scripts/protox_organise.py, which it absorbs.

It checks four tools against the 15-compound shortlist, says exactly what is
present and what is missing, parses everything machine-readable, and writes:

    admet/verification_report.txt   what is there, what is not
    admet/protox_summary.csv        ProTox endpoints per compound
    admet/stoptox_summary.csv       StopTox endpoints per compound
    admet/admet_master.csv          all four tools joined, one row per compound

Nothing is overwritten in place and no original file is moved or renamed.

Two honest limitations are built in:

Pred-hERG results were saved as screenshots, so this script can only confirm
that an image exists for each compound. The predictions themselves have to be
read by eye and typed into admet/predherg_manual.csv, which the script creates
as a blank template on first run and reads thereafter.

StopTox shows its applicability-domain flag as an icon, not as text, so the
parser captures the prediction and the confidence but not whether the compound
sits inside the model's domain. Check that by eye for any compound you quote.
"""
import os
import re
import csv
import sys
import glob
import subprocess

ADMET = "admet"
PROTOX_DIR = os.path.join(ADMET, "Protox 3.0")
STOPTOX_DIR = os.path.join(ADMET, "StopTox")
HERG_DIR = os.path.join(ADMET, "Pred-herg")
HERG_MANUAL = os.path.join(ADMET, "predherg_results.csv")

# the 15-compound shortlist, in the order it was generated
SHORTLIST = ["C02", "C07_AGLYC", "C17", "C16", "C15", "C06_C12_AGLYC", "C03",
             "C18", "C09", "C10_AGLYC", "C19", "D04", "CTRL1", "CTRL2", "CTRL3"]

# ProTox downloads whose identity was established from the receptor-activity
# fingerprint; see verification_report.txt for how. Download 1 is the file
# with no number in its name.
PROTOX_BY_DOWNLOAD = {1: "C02", 2: "C07_AGLYC", 3: "C17", 4: "C16", 5: "C15",
                      6: "C06_C12_AGLYC", 7: "C03", 8: "C18", 9: "C09",
                      14: "CTRL1", 15: "CTRL2", 16: "CTRL3"}
# files saved later under a readable name rather than a compound id
NAME_ALIAS = {"piperine": "C19", "β-sitosterol": "D04", "b-sitosterol": "D04",
              "beta-sitosterol": "D04", "sitosterol": "D04"}

PROTOX_WANTED = [("dili", "hepatotoxicity"), ("neuro", "neurotoxicity"),
                 ("nephro", "nephrotoxicity"), ("respi", "respiratory_tox"),
                 ("cardio", "cardiotoxicity"), ("carcino", "carcinogenicity"),
                 ("immuno", "immunotoxicity"), ("mutagen", "mutagenicity"),
                 ("cyto", "cytotoxicity"), ("clinical", "clinical_toxicity")]

STOPTOX_ENDPOINTS = ["Acute Inhalation Toxicity", "Acute Oral Toxicity",
                     "Acute Dermal Toxicity", "Eye Irritation and Corrosion",
                     "Skin Sensitization", "Skin Irritation and Corrosion"]

report = []


def say(s=""):
    report.append(s)
    print(s)


# ----------------------------------------------------------------- helpers
def load_reference():
    ref = {}
    path = os.path.join(ADMET, "admet_reference.csv")
    if not os.path.exists(path):
        sys.exit(f"Missing {path}. Run the earlier steps first.")
    with open(path, encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            ref[r["id"]] = r
    return ref


def strip_html(raw):
    raw = re.sub(r"data:image/[^\"')]+", "", raw)
    raw = re.sub(r"(?is)<script.*?</script>", " ", raw)
    raw = re.sub(r"(?is)<style.*?</style>", " ", raw)
    txt = re.sub(r"<[^>]+>", "\n", raw)
    txt = txt.replace("&nbsp;", " ").replace("&amp;", "&")
    return [l.strip() for l in txt.split("\n") if l.strip()]


# ----------------------------------------------------------------- ProTox
def protox_download_number(path):
    base = os.path.basename(path)
    if not base.startswith("ProTox"):
        return None          # a file the user named themselves
    m = re.search(r"\((\d+)\)\.pdf$", base)
    return int(m.group(1)) + 1 if m else 1


def find_protox_files():
    """compound id -> pdf path, by every route we trust."""
    found = {}
    if not os.path.isdir(PROTOX_DIR):
        return found
    paths = glob.glob(os.path.join(PROTOX_DIR, "**", "*.pdf"), recursive=True)
    # 1. a file already named after the compound, or an alias of one
    for p in paths:
        stem = os.path.splitext(os.path.basename(p))[0].strip()
        cid = stem if stem in SHORTLIST else NAME_ALIAS.get(stem.lower())
        if cid:
            found.setdefault(cid, p)
    # 2. the originals, by download order
    for p in paths:
        n = protox_download_number(p)
        if n and n in PROTOX_BY_DOWNLOAD:
            found.setdefault(PROTOX_BY_DOWNLOAD[n], p)
    return found


def pdf_text(path):
    """Return a PDF's text, decoded as UTF-8 whatever the console codepage is.

    subprocess's text=True decodes with the locale encoding, which on Windows
    is cp1252. ProTox reports contain characters outside it (THRalpha, beta,
    the >= sign), so the decode raised inside subprocess's reader thread,
    .stdout came back as None, and the caller got a TypeError instead of a
    readable error. Naming the encoding explicitly removes the dependence on
    which machine the script happens to run on.
    """
    try:
        r = subprocess.run(["pdftotext", "-layout", path, "-"],
                           capture_output=True, text=True,
                           encoding="utf-8", errors="replace")
    except FileNotFoundError:
        sys.exit("pdftotext is not installed. Run:\n"
                 "   conda install --override-channels -c conda-forge poppler -y")
    return r.stdout or ""


def read_protox(path):
    t = pdf_text(path)
    return {m[0]: (m[1], float(m[2]))
            for m in re.findall(r"(\w+)\s+(Active|Inactive)\s+([\d.]+)", t)}


# ----------------------------------------------------------------- StopTox
# StopTox reports are read from whichever form of the saved page is present.
# PDF is preferred: a printed page is self-contained, whereas a saved HTML
# page needs its _files/ asset folder beside it to display.
#
# Both forms are scanned the same way, by looking for a known verdict word
# rather than by counting lines after the endpoint title. The earlier,
# position-based version of this function silently captured the "Assay type"
# tooltip instead of the prediction for Acute Inhalation Toxicity, which is
# the first block on the page, and so reported that endpoint wrongly for
# every compound. Matching on the verdict vocabulary cannot make that mistake.
STOPTOX_VERDICTS = {"toxic", "non-toxic", "nontoxic", "sensitizer",
                    "non-sensitizer", "nonsensitizer", "positive", "negative",
                    "irritant", "non-irritant", "corrosive", "non-corrosive",
                    "inconclusive"}
STOPTOX_PCT = re.compile(r"^\d+(?:\.\d+)?\s*%$")


def find_stoptox_files():
    """compound id -> report path, preferring PDF over saved HTML."""
    found = {}
    if not os.path.isdir(STOPTOX_DIR):
        return found
    # PDFs first, so a later HTML of the same compound cannot displace one
    for pattern in ("*.pdf", "*.html"):
        for p in sorted(glob.glob(os.path.join(STOPTOX_DIR, pattern))):
            stem = os.path.splitext(os.path.basename(p))[0]
            cid = re.split(r"_?STopTox", stem)[0].strip().rstrip("_").strip()
            if cid in SHORTLIST:
                found.setdefault(cid, p)
            elif stem in SHORTLIST:
                found.setdefault(stem, p)
    return found


def _stoptox_scan(lines):
    """Pull (verdict, confidence) per endpoint from a flat list of lines.

    An endpoint name can appear more than once on the page - as a heading, a
    column label and again beside the result - so every occurrence is tried
    and the first one that yields both a verdict and a confidence wins. Taking
    only the first occurrence is what silently returned nothing, or the wrong
    cell, depending on the page format.
    """
    out = {}
    for ep in STOPTOX_ENDPOINTS:
        for start in [i for i, l in enumerate(lines) if l == ep]:
            verdict = conf = sign = None
            pending = ""
            for l in lines[start + 1:start + 30]:
                if l in STOPTOX_ENDPOINTS:
                    break          # ran into the next block; this one is empty

                # The confidence can appear before or after the verdict:
                # in a printed PDF a wrapped verdict straddles it.
                if conf is None and STOPTOX_PCT.match(l):
                    conf = l.replace(" ", "")
                    continue

                # Strip the "MORE INFO" label: in the PDF the tail of a
                # wrapped verdict is printed on that same row.
                s = re.sub(r"^\s*MORE\s+INFO\s*", "", l, flags=re.I).strip()
                # The AD marker sits on the verdict line in HTML but on the
                # "MORE INFO" line, AFTER the verdict, in the PDF - so keep
                # scanning for it rather than stopping once the verdict is in.
                m = re.search(r"\(([+-])\)", s)
                if m:
                    if sign is None:
                        sign = m.group(1)
                    s = re.sub(r"\([+-]\)", "", s).strip()
                if verdict is not None:
                    if conf and sign:
                        break
                    continue
                if not s:
                    continue

                # A narrow print column splits "Non-Sensitizer" into "Non-"
                # and "Sensitizer" on separate rows. A pending "Non-" must be
                # tried BEFORE the bare word, or the negation is dropped and
                # the verdict is reported as its own opposite.
                if pending and (pending + s).lower() in STOPTOX_VERDICTS:
                    verdict = pending + s
                elif s.lower() in STOPTOX_VERDICTS:
                    verdict = s
                elif re.fullmatch(r"non-?", s, flags=re.I):
                    pending = "Non-"
            if verdict and conf:
                out[ep] = (f"{verdict} ({sign})" if sign else verdict, conf)
                break
    return out


def read_stoptox(path):
    if path.lower().endswith(".pdf"):
        lines = [l.strip() for l in pdf_text(path).splitlines()]
    else:
        lines = strip_html(open(path, encoding="utf-8", errors="replace").read())
    return _stoptox_scan(lines)


# ----------------------------------------------------------------- Pred-hERG
HERG_BY_NUMBER = {i + 1: cid for i, cid in enumerate(SHORTLIST)}


def find_herg_files():
    """A file named after the compound always beats one named by position.

    The numbered screenshots came from a single sitting and one of them turned
    out to be a repeat of the previous compound, so a file the user has since
    named explicitly is the more trustworthy of the two.
    """
    found, clashes = {}, []
    if not os.path.isdir(HERG_DIR):
        return found, clashes
    paths = glob.glob(os.path.join(HERG_DIR, "*.png"))

    def stem_of(p):
        return os.path.splitext(os.path.basename(p))[0].strip()

    # pass one: explicit names and known aliases
    for p in paths:
        stem = stem_of(p)
        cid = stem if stem in SHORTLIST else NAME_ALIAS.get(stem.lower())
        if cid:
            found.setdefault(cid, p)
    # pass two: position in the worksheet, only where nothing named it already
    for p in paths:
        stem = stem_of(p)
        if not stem.isdigit():
            continue
        n = int(stem)
        if n not in HERG_BY_NUMBER:
            continue
        cid = HERG_BY_NUMBER[n]
        if cid in found and os.path.basename(found[cid]) != f"{stem}.png":
            clashes.append((cid, os.path.basename(found[cid]), f"{stem}.png"))
        else:
            found.setdefault(cid, p)
    return found, clashes


def herg_manual():
    """Read the typed-in Pred-hERG results, creating a blank template once."""
    if not os.path.exists(HERG_MANUAL):
        with open(HERG_MANUAL, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["id", "prediction", "confidence", "applicability_domain"])
            for cid in SHORTLIST:
                w.writerow([cid, "", "", ""])
        return {}, True
    data = {}
    with open(HERG_MANUAL, encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            if r.get("prediction", "").strip():
                data[r["id"]] = r
    return data, False


# ----------------------------------------------------------------- main
def main():
    ref = load_reference()

    say("ADMET VERIFICATION")
    say("=" * 92)
    say(f"Shortlist: {len(SHORTLIST)} compounds.")
    say("")

    # ---------------- SwissADME
    swiss = {}
    sp = os.path.join(ADMET, "swissadme_raw.csv")
    if os.path.exists(sp):
        with open(sp, encoding="utf-8-sig") as fh:
            swiss = {r["Molecule"].strip(): r for r in csv.DictReader(fh)}
    say(f"SwissADME      {len(swiss)} of 54 compounds")
    blank = [c for c, r in swiss.items() if not r.get("GI absorption")]
    if blank:
        say(f"               no absorption prediction for: {', '.join(blank)}")

    # ---------------- pkCSM
    pk = {}
    pp = os.path.join(ADMET, "pkCSM_compounds54.csv")
    if os.path.exists(pp):
        with open(pp, encoding="utf-8-sig") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                pk[r["SMILES"].strip()] = r
    pk_by_id = {cid: pk[ref[cid]["smiles"]] for cid in ref if ref[cid]["smiles"] in pk}
    say(f"pkCSM          {len(pk_by_id)} of 54 compounds")
    miss = [c for c in ref if c not in pk_by_id]
    if miss:
        say(f"               rejected by pkCSM: {', '.join(sorted(miss))}")

    # ---------------- ProTox
    ptx_files = find_protox_files()
    ptx = {cid: read_protox(p) for cid, p in ptx_files.items()}
    say(f"ProTox         {len(ptx)} of {len(SHORTLIST)} shortlist compounds")
    short = [c for c in ptx if len(ptx[c]) < 45]
    if short:
        say("               incomplete (ProTox could not run every model): "
            + ", ".join(f"{c} [{len(ptx[c])} of 45]" for c in short))

    # ---------------- StopTox
    stx_files = find_stoptox_files()
    stx = {cid: read_stoptox(p) for cid, p in stx_files.items()}
    say(f"StopTox        {len(stx)} of {len(SHORTLIST)} shortlist compounds")
    partial = [c for c in stx if len(stx[c]) < len(STOPTOX_ENDPOINTS)]
    if partial:
        say("               fewer than 6 endpoints parsed: " + ", ".join(partial))

    # ---------------- Pred-hERG
    herg_files, herg_clashes = find_herg_files()
    herg, created = herg_manual()
    say(f"Pred-hERG      {len(herg_files)} of {len(SHORTLIST)} images present, "
        f"{len(herg)} transcribed")
    if created:
        say(f"               created blank template {HERG_MANUAL}")
    for cid, kept, ignored in herg_clashes:
        say(f"               {cid}: using {kept}, ignoring {ignored} "
            f"(two images claim the same compound)")

    # ---------------- per compound
    say("")
    say("PER COMPOUND")
    say("-" * 92)
    say(f"{'ID':<16}{'SEL':>7}  {'Swiss':<7}{'pkCSM':<7}{'ProTox':<8}"
        f"{'StopTox':<9}{'hERG img':<10}{'hERG read':<10}  NAME")
    complete = 0
    for cid in SHORTLIST:
        r = ref.get(cid, {})
        s = float(r.get("selectivity", 0) or 0)
        marks = [("yes" if cid in swiss else "NO"),
                 ("yes" if cid in pk_by_id else "NO"),
                 ("yes" if cid in ptx else "NO"),
                 ("yes" if cid in stx else "NO"),
                 ("yes" if cid in herg_files else "NO"),
                 ("yes" if cid in herg else "-")]
        if all(m == "yes" for m in marks[:5]):
            complete += 1
        say(f"{cid:<16}{s:>+7.2f}  {marks[0]:<7}{marks[1]:<7}{marks[2]:<8}"
            f"{marks[3]:<9}{marks[4]:<10}{marks[5]:<10}  {r.get('name','')[:26]}")
    say("")
    say(f"{complete} of {len(SHORTLIST)} compounds have all four tools collected.")

    # ---------------- write the parsed tables
    if ptx:
        cols = ["id", "name", "selectivity", "n_endpoints"]
        for _, lab in PROTOX_WANTED:
            cols += [lab, lab + "_prob"]
        with open(os.path.join(ADMET, "protox_summary.csv"), "w", newline="",
                  encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=cols); w.writeheader()
            for cid in SHORTLIST:
                if cid not in ptx:
                    continue
                p = ptx[cid]
                row = {"id": cid, "name": ref.get(cid, {}).get("name", ""),
                       "selectivity": ref.get(cid, {}).get("selectivity", ""),
                       "n_endpoints": len(p)}
                for short_k, lab in PROTOX_WANTED:
                    v = p.get(short_k)
                    row[lab] = v[0] if v else ""
                    row[lab + "_prob"] = v[1] if v else ""
                w.writerow(row)

    if stx:
        cols = ["id", "name", "selectivity"]
        for ep in STOPTOX_ENDPOINTS:
            k = ep.lower().replace(" ", "_")
            cols += [k, k + "_conf"]
        with open(os.path.join(ADMET, "stoptox_summary.csv"), "w", newline="",
                  encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=cols); w.writeheader()
            for cid in SHORTLIST:
                if cid not in stx:
                    continue
                row = {"id": cid, "name": ref.get(cid, {}).get("name", ""),
                       "selectivity": ref.get(cid, {}).get("selectivity", "")}
                for ep in STOPTOX_ENDPOINTS:
                    k = ep.lower().replace(" ", "_")
                    v = stx[cid].get(ep, ("", ""))
                    row[k], row[k + "_conf"] = v[0], v[1]
                w.writerow(row)

        say("")
        say("StopTox - acute toxicity and irritation")
        say("-" * 92)
        say(f"{'ID':<16}{'oral':<16}{'dermal':<16}{'eye':<16}{'skin sens':<16}")
        for cid in SHORTLIST:
            if cid not in stx:
                continue
            g = lambda ep: (stx[cid].get(ep, ("-", ""))[0])[:14]
            say(f"{cid:<16}{g('Acute Oral Toxicity'):<16}"
                f"{g('Acute Dermal Toxicity'):<16}"
                f"{g('Eye Irritation and Corrosion'):<16}"
                f"{g('Skin Sensitization'):<16}")

    # ---------------- master table
    master = os.path.join(ADMET, "admet_master.csv")
    cols = ["id", "name", "selectivity", "n_pocket_residues",
            "swiss_lipinski_viol", "swiss_GI", "swiss_bioavailability",
            "swiss_PAINS", "pkcsm_AMES", "pkcsm_hERGI", "pkcsm_hERGII",
            "pkcsm_hepatotox", "pkcsm_LD50", "protox_hepatotox",
            "protox_mutagen", "protox_carcino", "protox_n_endpoints",
            "stoptox_oral", "stoptox_eye", "stoptox_skin_sens",
            "predherg", "predherg_confidence"]
    with open(master, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols); w.writeheader()
        for cid in SHORTLIST:
            r = ref.get(cid, {})
            sw = swiss.get(cid, {}); pc = pk_by_id.get(cid, {})
            pt = ptx.get(cid, {}); st = stx.get(cid, {}); hg = herg.get(cid, {})
            w.writerow({
                "id": cid, "name": r.get("name", ""),
                "selectivity": r.get("selectivity", ""),
                "n_pocket_residues": r.get("n_pocket_residues", ""),
                "swiss_lipinski_viol": sw.get("Lipinski #violations", ""),
                "swiss_GI": sw.get("GI absorption", ""),
                "swiss_bioavailability": sw.get("Bioavailability Score", ""),
                "swiss_PAINS": sw.get("PAINS #alerts", ""),
                "pkcsm_AMES": pc.get("AMES toxicity", ""),
                "pkcsm_hERGI": pc.get("hERG I inhibitor", ""),
                "pkcsm_hERGII": pc.get("hERG II inhibitor", ""),
                "pkcsm_hepatotox": pc.get("Hepatotoxicity", ""),
                "pkcsm_LD50": pc.get("Oral Rat Acute Toxicity (LD50)", ""),
                "protox_hepatotox": pt.get("dili", ("", ""))[0],
                "protox_mutagen": pt.get("mutagen", ("", ""))[0],
                "protox_carcino": pt.get("carcino", ("", ""))[0],
                "protox_n_endpoints": len(pt) if pt else "",
                "stoptox_oral": st.get("Acute Oral Toxicity", ("", ""))[0],
                "stoptox_eye": st.get("Eye Irritation and Corrosion", ("", ""))[0],
                "stoptox_skin_sens": st.get("Skin Sensitization", ("", ""))[0],
                "predherg": hg.get("prediction", ""),
                "predherg_confidence": hg.get("confidence", ""),
            })

    say("")
    say("STILL TO DO")
    say("-" * 92)
    todo = False
    for label, have in (("ProTox", ptx), ("StopTox", stx),
                        ("Pred-hERG image", herg_files)):
        gaps = [c for c in SHORTLIST if c not in have]
        if gaps:
            todo = True
            say(f"   {label:<18} missing for {', '.join(gaps)}")
    if not herg:
        todo = True
        say(f"   Pred-hERG        read each image and type the result into")
        say(f"                    {HERG_MANUAL}")
    if not todo:
        say("   nothing - every tool is collected and parsed.")

    with open(os.path.join(ADMET, "verification_report.txt"), "w",
              encoding="utf-8") as fh:
        fh.write("\n".join(report) + "\n")
    print("\nWritten: admet/verification_report.txt")
    print("         admet/protox_summary.csv")
    print("         admet/stoptox_summary.csv")
    print(f"         {master}")


if __name__ == "__main__":
    main()
