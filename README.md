# Does reaching the specificity pocket predict AKR1B1/AKR1B10 selectivity?

A comparative molecular docking study of *Carthamus oxyacantha* constituents
against human aldose reductase (AKR1B1) and its paralogue AKR1B10.

**Fahad Riaz** — ORCID [0009-0003-6214-8094](https://orcid.org/0009-0003-6214-8094)
**Fakhra Iqbal** — ORCID [0009-0007-4357-6797](https://orcid.org/0009-0007-4357-6797)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24625935.svg)](https://doi.org/10.5281/zenodo.24625935)

---

## The question

Aldose reductase (AKR1B1) converts glucose to sorbitol. In diabetes this
pathway runs hard, depletes NADPH and contributes to retinopathy, neuropathy
and nephropathy, which makes the enzyme a long-standing drug target.

The difficulty is its paralogue **AKR1B10**, which shares the same fold and
most of the same binding site. Inhibitors that hit both have historically
failed, and only one aldose reductase inhibitor — epalrestat — is in clinical
use anywhere.

The two enzymes differ at **four positions lining the binding site**:

| Position | AKR1B1 | AKR1B10 |
|---|---|---|
| 113 | Thr | Gln |
| 299 | Ala | Asn |
| 300 | Leu | Val |
| 303 | Cys | Ser |

This study asks one question, fixed before any result was looked at:

> **Does reaching those four positions predict selectivity for AKR1B1?**

## The answer

Across 54 docked compounds, the number of the four differing positions a
compound contacts correlates with its predicted selectivity:

**Spearman ρ = +0.627, p = 3.9 × 10⁻⁷, n = 54**

Two controls were applied to try to break that result:

| Test | Result | What it rules out |
|---|---|---|
| Null model: total contact count | ρ = +0.360 | That it's just "more contacts" |
| Pocket contact vs AKR1B1 affinity | ρ = −0.319 | — |
| Pocket contact vs AKR1B10 affinity | ρ = +0.058 (n.s.) | That it's just tighter binding |

Compounds reaching these positions bind AKR1B1 somewhat more tightly and
AKR1B10 **no better at all**, which is the behaviour expected of a specificity
determinant rather than of a generally better binder.

**What this does not show.** Docking produces a hypothesis about mechanism,
never a measurement of it. Establishing that these residues *cause*
selectivity would need site-directed mutagenesis or an enzyme inhibition
assay. Nothing here was validated experimentally.

## How it was validated

| Check | Result |
|---|---|
| Redocking the co-crystal ligand, AKR1B1 | RMSD 0.578 Å |
| Redocking the co-crystal ligand, AKR1B10 | RMSD 0.232 Å |
| Median spread across three random seeds | 0.014 kcal mol⁻¹ |
| Contacts kept only if seen in ≥2 of 3 runs | 15% / 10% discarded |
| Structural superposition of the two enzymes | 0.728 Å over 303 pairs |

Three reference drugs were carried through every analysis so that predictions
could be read against known clinical outcomes: **epalrestat** (marketed),
**sorbinil** (reached trials), **tolrestat** (withdrawn for liver injury).
They behave as their pharmacology predicts, and their ADMET predictions set
the interpretive limit — ProTox flags tolrestat's hepatotoxicity and no other
control's; epalrestat, an approved drug, carries a PAINS alert; sorbinil is
predicted mutagenic. Alerts are reported, never used to rank compounds.

## Reproducing the analysis

Everything after docking regenerates from the deposited poses in five
commands. Docking itself takes several hours; the rest takes minutes.

```bash
conda env create -f environment.yml
conda activate dock

python scripts/analyse2.py          # scores -> selectivity
python scripts/interactions_v4.py   # contact fingerprints, 3-seed consensus
python scripts/stats_pocket.py      # the statistics
python scripts/make_figures2.py     # Figures 1-3
python scripts/make_tables.py       # Tables 1-2
```

`stats_pocket.py` prints the headline numbers. They must match what is quoted
above; `make_figures2.py` prints its own copy of them as a cross-check that
the figures and the statistics come from the same data.

### Full pipeline, from the beginning

| Step | Command | Produces |
|---|---|---|
| 1 | *(manual)* | `compounds/compounds_FINAL.csv` — structures from the primary literature, every SMILES checked against its published molecular formula |
| 2 | `python scripts/make_ligands.py` | 3D conformers, `ligands/` |
| 3 | *(ChimeraX, see `proteins/protein_prep_record.txt`)* | prepared receptors |
| 4 | `python scripts/clean_pdbqt.py` | strips PDB header records AutoDock Vina rejects |
| 5 | `python scripts/dock_parallel.py` | 324 docking runs, `results/poses/` |
| 6 | `python scripts/analyse2.py` | `results/selectivity.csv` |
| 7 | `python scripts/interactions_v4.py` | `results/interactions_v4_*.csv` |
| 8 | `python scripts/stats_pocket.py` | `results/pocket_stats.txt` |
| 9 | *(web tools, see below)* | `admet/` raw outputs |
| 10 | `python scripts/merge_admet.py` | `admet/admet_merged.csv` |
| 11 | `python scripts/verify_admet3.py` | `admet/admet_master.csv` and a completeness report |
| 12 | `python scripts/make_figures2.py` | Figures 1–3 |
| 13 | `python scripts/make_complex.py` + ChimeraX | Figure 4 panels |
| 14 | `python scripts/make_fig4.py` | Figure 4, composed |
| 15 | `python scripts/make_tables.py` | Tables 1–2 |

## Repository layout

```
compounds/    compound library with provenance and SMILES verification status
ligands/      3D conformers (SDF) and docking inputs (PDBQT)
proteins/     prepared receptors + protein_prep_record.txt (the methods record)
scripts/      the pipeline; superseded versions are in scripts/superseded/
results/      docking scores, contact fingerprints, statistics
admet/        raw outputs from five prediction tools, and the merged tables
figures/      Figures 1-4, PNG at 300 dpi and PDF
tables/       Tables 1-2 as CSV
manuscript/   draft sections
```

## Methods in brief

**Targets.** AKR1B1 from PDB **1US0** (0.66 Å) and AKR1B10 from PDB **1ZUA**
(1.25 Å). The NADP cofactor was retained in both — it forms one wall of the
inhibitor site.

**Compounds.** 43 constituents reported from *C. oxyacantha* in three primary
phytochemistry papers, plus 14 aglycones generated for the glycosides so that
the effect of the sugar could be tested within matched pairs, plus 3 reference
drugs. Three compounds exceeding 15 rotatable bonds were excluded before
docking. **54 compounds docked.**

**Docking.** AutoDock Vina 1.2.7, exhaustiveness 32, 22 × 22 × 22 Å box
centred on each co-crystallised ligand, **three independent seeds**
(42, 1337, 2024).

**Contacts.** ProLIF 2.2.3. Bond orders were transferred onto each docked pose
from the verified ligand structure by heavy-atom substructure matching, so
that chemistry came from the source structure and geometry from the pose.
Residues are matched between enzymes **by aligned position, not by name** —
the four differing positions carry different residue names in the two enzymes,
and matching on names silently reports zero contacts in AKR1B10.

**ADMET.** SwissADME, pkCSM, ProTox-3.0, StopTox and Pred-hERG. Descriptive
only: no compound was ranked, selected or excluded on an ADMET result.

Each tool's raw output is deposited: ProTox and StopTox as one PDF per
compound, named for that compound, and SwissADME as one screenshot per
compound alongside the server's own CSV. `verify_admet3.py` parses those raw
files rather than any hand-entered table, and reports any compound for which a
tool is missing or incompletely parsed, so a gap is visible rather than silent.
Every StopTox value was parsed independently from both the saved HTML and the
printed PDF of the same report; all 15 compounds × 6 endpoints agreed.

## Known limitations

These are stated here rather than buried, because they bound what the study
can claim.

- **No experimental validation.** No enzyme assay, no mutagenesis.
- **No molecular dynamics.** Poses were not refined or stability-tested.
  Selectivity is a *difference* between two scores from one protocol, so
  systematic scoring error partly cancels, but this does not replace MD.
- **Docking scores correlate weakly with measured affinity**, and empirical
  scoring functions tend to favour larger, hydrogen-bond-rich ligands — which
  describes every compound at the top of this ranking. Absolute affinities
  should not be trusted; the selectivity differences are more defensible,
  being differences between two scores from the same function applied to two
  closely related proteins.
- **Hydroxyl hydrogens are not rotationally optimised** by Vina, so some
  hydrogen bonds may be missed.
- **The NADP cofactor is excluded from the contact analysis** although present
  during docking.
- **Cyanidin was submitted as the flavylium cation**, which predominates only
  below about pH 3 and is not the species present at the pH 7.4 at which the
  receptors were prepared. Three ADMET tools could not characterise it.
  Reported for completeness, excluded from the ADMET analysis.
- **Residue-level subdivision of the four positions is exploratory**, made
  after inspecting the data, and is reported as a hypothesis rather than a
  result.
- **ProTox-3.0 cannot separate luteolin (C16) from 6-hydroxykaempferol
  (C10_AGLYC).** It returned identical predictions across all 39 endpoints,
  including the same predicted LD50 of 3919 mg kg⁻¹, although it computed
  distinct descriptors for each (MW 286.24 vs 302.24; TPSA 111.13 vs 131.36;
  21 vs 22 heavy atoms). Both submissions were verified from the SMILES
  recorded in the reports themselves, so this is not a mix-up: the two
  compounds evidently reach the same nearest neighbours in the model's
  training set. Their ProTox values are not independent and should not be
  read as such. For contrast, ProTox separates luteolin from apigenin on 33
  of 39 endpoints and quercetin from morin on 31, so this is a specific blind
  spot rather than general insensitivity. No conclusion depends on it, since
  ADMET results are descriptive here and rank nothing.

## Software

AutoDock Vina 1.2.7 · RDKit 2026.09.2 · Open Babel 3.2.1 · UCSF ChimeraX 1.12
· ProLIF 2.2.3 · MDAnalysis 2.11.0 · SciPy · Python 3.11, conda-forge with
strict channel priority. All free and open source; the whole study ran on a
four-core laptop.

## Citing this work

```
Riaz, F., & Iqbal, F. (2026). Data and analysis code for: Does reaching
the specificity pocket predict AKR1B1/AKR1B10 selectivity? A comparative
docking study of Carthamus oxyacantha constituents. Zenodo.
https://doi.org/10.5281/zenodo.24625935
```

That DOI resolves to the latest version. To cite this exact release
(v1.0.0) rather than whichever is current, use
`https://doi.org/10.5281/zenodo.24625936`.

## Licence

Code: MIT. Data and figures: CC BY 4.0.

Crystal structures are from the RCSB Protein Data Bank. Compound structures
are from the cited primary literature. ADMET predictions were generated with
the respective public web servers; please cite those tools directly if you
use those outputs.
