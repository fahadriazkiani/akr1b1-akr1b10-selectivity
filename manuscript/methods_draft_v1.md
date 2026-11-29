# Methods — draft v1

**Fahad Riaz · 24 November 2026**

This is a draft for you to rewrite in your own voice, not finished text. Every
number here was taken from your own records — `protein_prep_record.txt`,
`versions.txt`, `compounds_FINAL.csv` and the scripts — not from memory.

Anything in **[SQUARE BRACKETS AND BOLD]** is something only you can supply, or
something you must check before submission. There are nine of them.

---

## 2. Materials and Methods

### 2.1 Compound library

Phytochemical constituents of *Carthamus oxyacantha* M.Bieb. were compiled
from three published phytochemical investigations of the species
**[FULL CITATIONS NEEDED — your records list them as: Baban 2024, *Plants*
13:42; Johansen 2011, *J. Nat. Prod.* 74:2454; Dilshad 2015, *Nat. Prod. Res.*
Fill in authors, titles, volume and page ranges]**. Compounds were taken from
the primary reports rather than from aggregating databases, so that each
structure could be traced to an isolation and characterisation record.

Forty-three parent compounds were collected: 27 from root material, 21 from
aerial or whole-plant material, and 6 from aerial material
**[CHECK: these sum to 54, not 43 — three compounds appear in more than one
source. State how you handled duplicates]**.

Because many plant phenolics and terpenoids occur as glycosides but are
absorbed and circulated as their aglycones, the corresponding aglycone was
generated for every glycoside in the set, giving a further 14 structures.
This paired design allows the effect of the sugar moiety to be assessed
directly, with each aglycone compared against its own parent rather than
against the set as a whole.

Three reference aldose reductase inhibitors were included as controls:
epalrestat, which is marketed in **[CHECK: Japan, India — confirm current
approval status]**; sorbinil, which reached clinical trials; and tolrestat,
which was withdrawn from clinical use. These were chosen because their
clinical fates differ, which allows the predictions to be calibrated against
known outcomes rather than interpreted in isolation.

SMILES strings were assembled from the structures given in the source
publications and verified by comparing the molecular formula implied by each
SMILES against the formula reported by the original authors. Of the 57
structures, **[CHECK AND STATE HONESTLY: 13 were confirmed against the
published formula, 6 against ChemDraw and RDKit, 2 drawn and verified by the
authors, 3 confirmed against PubChem entries, 14 generated as aglycones and
verified in RDKit, and 15 assembled from the published structure without
independent confirmation. One compound (J09) carries an uncertain
identification in the source literature and one (J11) has undetermined
absolute configuration, which the original authors state explicitly]**.
Stereocentres were set as reported; where the source did not determine
configuration, it was left undefined rather than assumed.

### 2.2 Protein structures and preparation

Crystal structures were obtained from the RCSB Protein Data Bank: human aldose
reductase AKR1B1 (PDB 1US0, X-ray, 0.66 Å, chain A) and human aldo-keto
reductase AKR1B10 (PDB 1ZUA, X-ray, 1.25 Å, R-free 0.156, chain X). 1US0 was
selected for its exceptional resolution and 1ZUA because it is the
tolrestat-bound AKR1B10 structure, which provides a co-crystallised ligand for
redocking validation in both targets.

Both structures were prepared identically in UCSF ChimeraX 1.12. Alternate
side-chain conformations were collapsed to the highest-occupancy state (474
affected atoms in 1US0, 228 in 1ZUA); crystallographic waters were deleted;
buffer citrate was removed from 1US0; and the co-crystallised inhibitor
(IDD594 in 1US0, tolrestat in 1ZUA) was extracted and saved separately for
redocking. Hydrogens were added with the ChimeraX `addh` command. Receptors
were converted to PDBQT with Open Babel 3.2.1 using the rigid-receptor flag.

**The NADP cofactor was retained in both receptors** (NDP in 1US0, NAP in
1ZUA; 73 atoms each, 48 heavy and 25 hydrogen). The nicotinamide ring forms
one wall of the inhibitor binding site in this enzyme family, and removing it
would leave an artificially open pocket.

### 2.3 Ligand preparation

Three-dimensional conformers were generated in RDKit 2026.09.2 using the
ETKDGv3 algorithm with a fixed random seed, then energy-minimised with the
MMFF94 force field, falling back to UFF where MMFF parameters were
unavailable. One structure required random-coordinate initialisation before
embedding succeeded. Ligands were converted to PDBQT with Open Babel 3.2.1,
protonated for pH 7.4 and assigned Gasteiger partial charges.

Three compounds were excluded before docking because they exceeded 15
rotatable bonds (40, 43 and 26 respectively), beyond which AutoDock Vina's
conformational search becomes unreliable **[CITE a source for the rotatable-
bond limit — the Vina papers and the docking best-practice literature discuss
this; do not cite from memory, find the reference]**. Fifty-four compounds
were therefore docked.

### 2.4 Molecular docking

Docking used AutoDock Vina 1.2.7. Search boxes were centred on the centre of
mass of the co-crystallised ligand in each structure — (16.30, −6.73, 14.21)
for 1US0 and (−24.45, 23.85, 11.14) for 1ZUA — and sized 22 × 22 × 22 Å, which
encloses the catalytic site and the adjacent specificity pocket in both
enzymes. Exhaustiveness was set to 32.

Every compound was docked against both targets in **three independent runs
with different random seeds (42, 1337 and 2024)**, giving 324 docking runs in
total. Reported affinities are the mean and standard deviation of the
top-ranked pose across the three runs. Runs disagreeing by more than
0.5 kcal mol⁻¹ are flagged in Table 1 and were treated as unreliable.

Selectivity was defined as the AKR1B10 affinity minus the AKR1B1 affinity, so
that a positive value indicates a compound predicted to prefer aldose
reductase.

### 2.5 Protocol validation

The co-crystallised ligand was extracted from each structure and redocked into
its own receptor under the production settings. Symmetry-corrected root-mean-
square deviation between the top-ranked pose and the crystallographic pose was
calculated with Open Babel's `obrms`, giving **0.578 Å for 1US0 and 0.232 Å for
1ZUA**, both well within the 2.0 Å threshold conventionally taken to indicate
successful pose reproduction **[CITE the 2.0 Å convention]**.

As a second check, the three reference drugs behaved as their pharmacology
predicts: epalrestat was both the tightest-binding and most AKR1B1-selective
control, while tolrestat — the co-crystallised ligand of the AKR1B10 structure
— was the only control predicted to prefer AKR1B10.

### 2.6 Interaction fingerprinting

Protein–ligand contacts were identified with ProLIF 2.2.3 and MDAnalysis
2.11.0. Receptors were read with RDKit's PDB parser using amino-acid templates
combined with proximity-based bonding; purely template-based perception left
hydrogens unassigned, and purely distance-based perception produced an
impossible hydrogen valence in 1ZUA. Protein atoms only were analysed, so
**contacts with the NADP cofactor are not included in the fingerprints**, even
though the cofactor was present throughout docking.

Docked poses carry no bond-order information. Rather than rely on perception
from coordinates, bond orders, aromaticity and formal charges were transferred
onto each pose from the corresponding verified ligand structure by heavy-atom
substructure matching, leaving all atomic coordinates unchanged. This succeeded
for all 324 poses; no pose required fallback to perceived bond orders.

Fingerprints were computed for each of the three seeds independently, and a
contact was retained only if it appeared in **at least two of the three runs**.
This discarded 15% of contacts in AKR1B1 and 10% in AKR1B10 as
run-specific.

### 2.7 The specificity pocket and statistical analysis

Binding-site residues were defined as those with any heavy atom within 5.0 Å
of the co-crystallised inhibitor (IDD594) in 1US0, giving 17 residues. Each
was compared with its counterpart in AKR1B10 by aligned position, 1ZUA
numbering running one higher than 1US0 throughout this region. Five of the 17
differ between the enzymes: Thr113→Gln (2.97 Å from the ligand), Ala299→Asn
(2.99 Å), Leu300→Val (3.29 Å), Cys303→Ser (3.93 Å) and Cys80→Pro (4.80 Å).

The four closest were taken as the specificity-pocket set, the gap between
3.93 Å and 4.80 Å providing the cutoff. **This residue set was fixed from the
sequence alignment before any docking result was examined.** Cys80 was not
discarded: it is carried through the analysis as a sensitivity test (Section
3.x), since a result that depended on where that line was drawn would be an
artefact of the cutoff rather than of the structure.

Residues were matched between enzymes by aligned position, not by name, since
the names differ at exactly these positions and name-based matching silently
reports zero contacts in AKR1B10.

The primary analysis was a Spearman rank correlation between the number of
these four positions a compound contacts in AKR1B1 and its predicted
selectivity, across all 54 compounds. Two controls were applied. First, a null
model correlating selectivity against the *total* number of residues contacted,
to test whether any relationship reflects contact count rather than contact
location. Second, correlations of pocket contact against raw affinity in each
enzyme separately, to test whether the relationship reflects selectivity or
merely tighter binding. Group comparisons used the Mann–Whitney U test. All
statistics were computed with SciPy **[STATE VERSION — check with
`conda list scipy`]**.

Correlations involving individual residues are reported separately and
identified as exploratory, because that subdivision was made after inspecting
the data.

### 2.8 ADMET and toxicity prediction

Physicochemical properties, drug-likeness and absorption were predicted with
SwissADME; pharmacokinetic and toxicity endpoints with pkCSM; organ toxicity
and Tox21 pathway activity with ProTox-3.0; acute systemic and local toxicity
with StopTox; and hERG channel inhibition with Pred-hERG
**[ADD URL AND ACCESS DATE FOR EACH, AND CITE THE TOOL PAPERS]**.

All 54 docked compounds were submitted to SwissADME and pkCSM; a shortlist of
the twelve most AKR1B1-selective compounds plus the three reference drugs was
submitted to the remaining three tools. **The three reference drugs were run
through every tool**, so that predictions could be read against known clinical
outcomes.

The raw output of every tool is deposited, one file per compound, and the
ProTox, StopTox, SwissADME and pkCSM records are parsed programmatically from
those files rather than from any hand-entered table, so that a missing or
incompletely parsed result is reported rather than passing unnoticed. Every
StopTox value was additionally extracted from both the saved HTML and the
printed PDF of the same report; the two agreed for all 15 compounds across all
six endpoints.

Pred-hERG returns its predictions as images rather than as downloadable data,
so those values were transcribed by hand and are the only results in the ADMET
set not parsed from a machine-readable record. They were therefore
**transcribed independently by two authors**, working from the source images
without reference to each other's records. The two transcriptions agreed on
all 15 compounds across pKi, pIC50, the applicability-domain status of each of
the five sub-models, and the final random-forest call.

Predictions were used descriptively. No compound was excluded, ranked or
selected on the basis of an ADMET result; the library was defined by the
plant's composition, not by predicted drug-likeness.

Two compounds could not be fully characterised. Cyanidin was rejected by pkCSM
and returned no absorption prediction from SwissADME, and fell entirely outside
the applicability domain of Pred-hERG; it was submitted as the flavylium
cation, which is the form reported in the source literature but is not the
species predominating at pH 7.4. β-Sitosterol returned a partial ProTox result.
Both are reported with these limitations stated rather than omitted.

### 2.9 Software and data availability

All work used free and open-source software on a standard laptop. Versions:
AutoDock Vina 1.2.7, RDKit 2026.09.2, Open Babel 3.2.1, UCSF ChimeraX 1.12,
ProLIF 2.2.3, MDAnalysis 2.11.0, Python 3.11, packages from conda-forge with
strict channel priority.

All analysis scripts, input structures, docking parameters, raw output poses
and the figure- and table-generating code are deposited at
**[ZENODO DOI — not yet created]**. The complete analysis regenerates from the
deposited raw poses with five commands, documented in the repository README.

---

## Notes for you, not for the paper

**What is strong here and should not be softened.** Three independent seeds
with the spread reported; redocking validation in both targets; three controls
with known and *differing* clinical outcomes; a hypothesis fixed before the
data was examined; a null model; a circularity control; a stated consensus
threshold; and complete version reporting. Most docking papers do two or three
of these. You have all of them, and the Methods should make that visible
without boasting — just state each one plainly and let a reader notice.

**The nine placeholders, in the order you should clear them.** Full citations
for the three phytochemistry papers; the duplicate-compound count; epalrestat's
current approval status; the honest SMILES-provenance sentence; a citation for
the rotatable-bond limit; a citation for the 2.0 Å RMSD convention; the SciPy
version; URLs, access dates and citations for the five ADMET tools; and the
Zenodo DOI.

**One thing I could not verify for you.** I tried to retrieve two recent papers
on docking methodology and reproducibility that would be worth reading before
you submit — a "ten quick tips" guide to reproducible docking (PMC12064015) and
a critical appraisal of docking methodology for natural products
(doi:10.3390/molecules31183228). Both were blocked, so **I have not read them
and cannot tell you what they say.** Open them yourself. If your protocol
already satisfies their recommendations, citing them in Methods is a cheap and
strong signal to a reviewer. If it does not, better to find out now.
