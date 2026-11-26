"""
Build the publication tables.

RUN from the Carthamus Project folder:
    python scripts/make_tables.py

Needs: results/selectivity.csv
       results/interactions_v4_AKR1B1.csv
       results/interactions_v4_AKR1B10.csv
       compounds/compounds_FINAL.csv
       admet/admet_master.csv

Writes into tables/ :

    table1_docking.csv      every docked compound, both enzymes, selectivity
    table2_admet.csv        the 15-compound shortlist across all four tools
    tables_preview.txt      both tables as plain text, to read before Excel

Open the CSVs in Excel to format them for the journal. They are written with
one row per compound and no merged cells, which is what a typesetter wants.

Two conventions, applied consistently:

Affinities are written as mean +/- standard deviation over three docking runs
with different random seeds. A standard deviation above 0.5 kcal/mol means the
three runs disagreed, and those rows are marked LOW so a reader can discount
them rather than having to notice it themselves.

Selectivity is AKR1B10 minus AKR1B1. It is positive when a compound is
predicted to prefer aldose reductase, which is the enzyme of interest. The
sign convention is stated in the table footnote because getting it backwards
is the easiest mistake a reader can make.
"""
import os
import csv
from collections import defaultdict

OUT = "tables"
POCKET_POS = {113, 299, 300, 303}


def read_csv(path, **kw):
    with open(path, encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh, **kw))


def load():
    sel = {r["id"]: r for r in read_csv("results/selectivity.csv")}

    pos = {"AKR1B1": defaultdict(set), "AKR1B10": defaultdict(set)}
    for tgt in pos:
        for r in read_csv(f"results/interactions_v4_{tgt}.csv"):
            if r["aligned_pos"]:
                pos[tgt][r["compound"]].add(int(r["aligned_pos"]))

    meta = {}
    try:
        for r in read_csv("compounds/compounds_FINAL.csv"):
            meta[r["id"]] = r
    except OSError:
        pass

    admet = {}
    try:
        admet = {r["id"]: r for r in read_csv("admet/admet_master.csv")}
    except OSError:
        pass

    # the applicability-domain note and the molecular weight live in their own
    # files, not in the master table, so pick them up here
    herg = {}
    try:
        herg = {r["id"]: r for r in read_csv("admet/predherg_results.csv")}
    except OSError:
        pass
    mw = {}
    try:
        with open("admet/swissadme_raw.csv", encoding="utf-8-sig") as fh:
            for r in csv.DictReader(fh):
                mw[r["Molecule"].strip()] = r.get("MW", "")
    except OSError:
        pass
    return sel, pos, meta, admet, herg, mw


def pm(mean, sd):
    """mean +/- sd, or a dash when the value is missing."""
    try:
        return f"{float(mean):.2f} ± {float(sd):.2f}"
    except (TypeError, ValueError):
        return "–"


def short_source(meta_row):
    """Turn a citation string into something that fits a table column."""
    if not meta_row:
        return ""
    s = (meta_row.get("source_paper") or "").strip()
    return s.split(";")[0].split(",")[0][:40]


def table1(sel, pos, meta):
    rows = []
    for cid in sorted(sel, key=lambda c: -float(sel[c]["selectivity"])):
        r = sel[cid]
        m = meta.get(cid, {})
        np_hit = len(pos["AKR1B1"][cid] & POCKET_POS)
        rows.append({
            "ID": cid,
            "Compound": (m.get("name") or r.get("name") or "").strip(),
            "Class": m.get("record_type", ""),
            "Plant part": m.get("plant_part", ""),
            "Source": short_source(m),
            "AKR1B1 (kcal/mol)": pm(r["AKR1B1_mean"], r["AKR1B1_sd"]),
            "AKR1B10 (kcal/mol)": pm(r["AKR1B10_mean"], r["AKR1B10_sd"]),
            "Selectivity (kcal/mol)": f"{float(r['selectivity']):+.2f}",
            "Seed agreement": r.get("confidence", ""),
            "Differing positions contacted (of 4)": np_hit,
            "Contacts in AKR1B1": len(pos["AKR1B1"][cid]),
            "Contacts in AKR1B10": len(pos["AKR1B10"][cid]),
        })
    return rows


def yn(v):
    v = (v or "").strip()
    return {"Yes": "yes", "No": "no", "": "–"}.get(v, v)


def table2(admet, sel, pos, herg, mw):
    rows = []
    order = [r for r in admet.values()]
    order.sort(key=lambda r: -float(r["selectivity"] or 0))
    for r in order:
        cid = r["id"]
        rows.append({
            "ID": cid,
            "Compound": r.get("name", ""),
            "Selectivity": f"{float(r['selectivity']):+.2f}" if r.get("selectivity") else "–",
            "Differing positions (of 4)": len(pos["AKR1B1"][cid] & POCKET_POS),
            "MW": (f"{float(mw[cid]):.1f}" if mw.get(cid) else "–"),
            "Lipinski violations": r.get("swiss_lipinski_viol", "") or "–",
            "Gut absorption": r.get("swiss_GI", "") or "not predicted",
            "Bioavailability score": r.get("swiss_bioavailability", "") or "–",
            "PAINS alerts": r.get("swiss_PAINS", "") or "–",
            "AMES (pkCSM)": yn(r.get("pkcsm_AMES")),
            "Hepatotoxicity (pkCSM)": yn(r.get("pkcsm_hepatotox")),
            "Hepatotoxicity (ProTox)": r.get("protox_hepatotox", "") or "–",
            "Mutagenicity (ProTox)": r.get("protox_mutagen", "") or "–",
            "Carcinogenicity (ProTox)": r.get("protox_carcino", "") or "–",
            "Acute oral (StopTox)": r.get("stoptox_oral", "") or "–",
            "Skin sensitiser (StopTox)": r.get("stoptox_skin_sens", "") or "–",
            "hERG (Pred-hERG)": r.get("predherg", "") or "–",
            "hERG applicability domain": (herg.get(cid, {})
                                          .get("applicability_domain", "") or "–"),
        })
    return rows


def write(rows, path):
    if not rows:
        return
    os.makedirs(OUT, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def preview(rows, cols, width=None):
    out = []
    widths = {c: max(len(c), max((len(str(r[c])) for r in rows), default=0))
              for c in cols}
    out.append("  ".join(c.ljust(widths[c]) for c in cols))
    out.append("  ".join("-" * widths[c] for c in cols))
    for r in rows:
        out.append("  ".join(str(r[c]).ljust(widths[c]) for c in cols))
    return "\n".join(out)


def main():
    sel, pos, meta, admet, herg, mw = load()
    os.makedirs(OUT, exist_ok=True)

    t1 = table1(sel, pos, meta)
    t2 = table2(admet, sel, pos, herg, mw) if admet else []
    write(t1, os.path.join(OUT, "table1_docking.csv"))
    write(t2, os.path.join(OUT, "table2_admet.csv"))

    lines = []
    lines.append("TABLE 1  Predicted binding affinities and selectivity")
    lines.append("=" * 112)
    lines.append(preview(t1, ["ID", "Compound", "AKR1B1 (kcal/mol)",
                              "AKR1B10 (kcal/mol)", "Selectivity (kcal/mol)",
                              "Seed agreement",
                              "Differing positions contacted (of 4)"]))
    lines.append("")
    lines.append("Affinities are mean +/- SD over three docking runs with different")
    lines.append("random seeds. Selectivity is AKR1B10 minus AKR1B1; a positive value")
    lines.append("means the compound is predicted to prefer aldose reductase (AKR1B1).")
    lines.append("Seed agreement LOW means the three runs differed by more than")
    lines.append("0.5 kcal/mol and the value should be treated as unreliable.")
    lines.append("The four differing positions are 113, 299, 300 and 303.")
    lines.append("")

    if t2:
        lines.append("")
        lines.append("TABLE 2  Predicted ADMET and toxicity, shortlist of 15")
        lines.append("=" * 112)
        lines.append(preview(t2, ["ID", "Compound", "Selectivity", "MW",
                                  "Lipinski violations", "Gut absorption",
                                  "PAINS alerts", "AMES (pkCSM)",
                                  "Hepatotoxicity (ProTox)",
                                  "Acute oral (StopTox)", "hERG (Pred-hERG)",
                                  "hERG applicability domain"]))
        lines.append("")
        lines.append("The three reference drugs are included so the predictions can be")
        lines.append("judged against compounds whose clinical behaviour is known.")
        lines.append("Tolrestat was withdrawn for liver injury and ProTox flags it;")
        lines.append("epalrestat is marketed and carries a PAINS alert; sorbinil is")
        lines.append("predicted AMES-positive. Alerts are reported, not used to rank.")
        lines.append("Where the applicability domain is below 5/5 the hERG call rests")
        lines.append("on fewer than all five sub-models and is correspondingly weaker.")
        lines.append("Cyanidin (C02) has no pkCSM row: the tool rejected the flavylium")
        lines.append("cation, which is also not the species present at pH 7.4.")

    text = "\n".join(lines)
    with open(os.path.join(OUT, "tables_preview.txt"), "w",
              encoding="utf-8") as fh:
        fh.write(text + "\n")
    print(text)
    print(f"\nWritten: {OUT}/table1_docking.csv  ({len(t1)} rows)")
    print(f"         {OUT}/table2_admet.csv     ({len(t2)} rows)")
    print(f"         {OUT}/tables_preview.txt")


if __name__ == "__main__":
    main()
