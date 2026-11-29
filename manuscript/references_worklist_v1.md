# Reference worklist — v1

> **Status key**
> `VERIFIED` — I checked the journal/volume/page or DOI against a source in
> this session.
> `CANDIDATE` — a reference supplied from elsewhere, or one I recognise, that
> looks right but that I have **not** confirmed. Check before using.
> `NEEDED` — no candidate yet.
> `SELF-CITE` — the tool's own website states how to cite it; that page is the
> authoritative source and takes thirty seconds to check.
>
> Nothing in this file should go into the manuscript until its row says
> VERIFIED or you have checked it yourself. A fabricated or garbled reference
> is one of the few errors that will get a manuscript desk-rejected outright.

---

## A. Claims cited in the text (14 markers)

| # | Marker | Candidate | Status |
|---|---|---|---|
| 1 | diabetic complications epidemiology | Brownlee M. (2001) *Nature* **414**(6865):813–820. doi:10.1038/414813a | CANDIDATE — well-known paper, I recognise it, not checked this session |
| 2 | polyol pathway mechanism | Chung SSM, Ho ECM, Lam KSL, Chung SK (2003) *J Am Soc Nephrol* **14**(8 Suppl 3):S233–S236 | CANDIDATE |
| 3 | tolrestat withdrawal | Costantino L. et al. (2001) *J Enzyme Inhib* **16**(4) — note spelling **Costantino**, not "Constantino"; page range missing | CANDIDATE — incomplete |
| 4 | sorbinil hypersensitivity | "In-Vitro Assessment of a Hypersensitivity Syndrome Associated with Sorbinil" — PMID 3083213. Title and PMID located; journal, year, volume and pages not confirmed | CANDIDATE |
| 5 | epalrestat approval status | "Epalrestat, an aldose reductase inhibitor, in diabetic neuropathy: An Indian perspective". *Ann Indian Acad Neurol* (2008). PMC2771994 | CANDIDATE — covers both the Japanese approval and Indian use |
| 6 | AKR1B10 function and tissue distribution | Endo S, Matsunaga T, Nishinaka T (2021) *Metabolites* **11**(6):332 | CANDIDATE |
| 7 | AKR1B10 in cancer | possibly the same Endo 2021 review; a dedicated oncology reference would be better | CANDIDATE / NEEDED |
| 8 | AKR superfamily structure | Gallego O. et al. (2007) *PNAS* **104**(52):20764–20769. doi:10.1073/pnas.0705659105 | **VERIFIED** (PMID 18087047) |
| 9 | specificity pocket AKR1B1 | Ruiz FX, Parés X, Farrés J (2021) *Metabolites* **11**(12):865 | CANDIDATE |
| 10 | flavonoid aldose reductase inhibition | Matsuda H, Morikawa T, Toguchida I, Yoshikawa M (2002) *Chem Pharm Bull* **50**(6):788–795 | CANDIDATE |
| 11 | *C. oxyacantha* ethnobotany | — searching turned up only unidentifiable Pakistan Journal of Botany items. **Better route:** the Dilshad 2015 and Baban 2024 papers will carry ethnobotanical background in their introductions; take a reference from there | **NEEDED** |
| 12 | docking scoring function limitations *(replaces the withdrawn "Vina scoring bias polyphenols" — claim reworded, see Section D)* | **Preferred:** "Molecular Docking of Natural Products: Critical Appraisal of Current Methodology and Practical Guidelines". *Molecules*, doi:10.3390/molecules31183228 (vol. 31, issue 18, art. 3228) — a natural-product-specific appraisal, which fits this paper better than a generic one. **Fallback:** Warren GL et al. (2006) "A Critical Assessment of Docking Programs and Scoring Functions", *J Med Chem* **49**:5912 | CANDIDATE — located by search; MDPI could not be fetched from here, so open it and confirm it actually supports the reworded claim before citing |
| 13 | flavonoid glycoside hydrolysis | "Interactions between dietary flavonoids and the gut microbiome: a comprehensive review", *Br J Nutr* (Cambridge, article S0007114521003627) | CANDIDATE — a review is the right form here, since the claim is general |
| 14 | Baban 2024; Johansen 2011; Dilshad 2015 | see Section B | mixed |

## B. The three source phytochemistry papers

| Paper | Detail | Status |
|---|---|---|
| Johansen KT, Wubshet SG, Nyberg NT, Jaroszewski JW (2011). From retrospective assessment to prospective decisions in natural product isolation: HPLC-SPE-NMR analysis of *Carthamus oxyacantha*. *J Nat Prod* **74**(11):2454–2461. doi:10.1021/np200780m | journal, volume and page confirmed against the ACS record; **author list not independently confirmed** | **VERIFIED (partial)** |
| Baban MM, Ahmad SA, Abu-Odeh AM, Baban M, Talib WH (2024). Anticancer, immunomodulatory, and phytochemical screening of *Carthamus oxyacantha* M. Bieb growing in the north of Iraq. *Plants* **13**(1):42. doi:10.3390/plants13010042 | journal, volume and article number confirmed; **author list not independently confirmed** | **VERIFIED (partial)** |
| Dilshad 2015, *Natural Product Research* 2015. **doi:10.1080/14786419.2015.1075524**, PMID **26285908** | **IDENTIFIED.** The paper reports two new sphingolipids (oxyacanthin A and B), 1-octacosanol, β-sitosterol, β-sitosterol 3-O-β-D-glucopyranoside and luteolin 7-O-β-glucopyranoside from *C. oxyacantha* — **exactly the six compounds D01–D06** attributed to this source in `compounds_FINAL.csv`. Author list, volume, issue and pages still needed; read them off page one of the PDF | **IDENTIFIED (partial)** |

**You have all three PDFs** in `papers_reference`. The citation is on page one of
each. Reading them off is faster and more reliable than any search, and it
resolves the Dilshad entry and both author lists at once.

## C. Software, servers and structures (not marked in the text, but required)

Every tool used must be cited. Each tool's website states its preferred
citation — that page is authoritative, so check there rather than trusting
this table.

| Tool | Citation | Status |
|---|---|---|
| AutoDock Vina 1.2.7 | Eberhardt J. et al. (2021) *J Chem Inf Model* — Vina 1.2.0 paper; **also cite** Trott O, Olson AJ (2010) *J Comput Chem* **31**:455–461 for the original | SELF-CITE — both are normally cited together |
| RDKit 2026.09.2 | rdkit.org — cite as software with version | SELF-CITE |
| Open Babel 3.2.1 | O'Boyle NM et al. (2011) *J Cheminform* **3**:33 | CANDIDATE |
| UCSF ChimeraX 1.12 | Meng EC et al., *Protein Sci* — ChimeraX citation page lists the current one | SELF-CITE |
| ProLIF 2.2.3 | Bouysset C, Fiorucci S (2021) *J Cheminform* | CANDIDATE |
| MDAnalysis 2.11.0 | two papers are normally cited together (Michaud-Agrawal et al.; Gowers et al.) | SELF-CITE |
| SciPy | Virtanen P. et al. (2020) *Nat Methods* **17**:261–272 | CANDIDATE |
| SwissADME | Daina A, Michielin O, Zoete V (2017) *Sci Rep* **7**:42717 | CANDIDATE |
| pkCSM | Pires DEV, Blundell TL, Ascher DB (2015) *J Med Chem* | CANDIDATE |
| ProTox-3.0 | Banerjee P. et al. (2024). ProTox 3.0: a webserver for the prediction of toxicity of chemicals. *Nucleic Acids Research*. doi:10.1093/nar/gkae303. PMID 38647086 | **VERIFIED** — this is the 3.0 paper, not an earlier release. Confirm the full author list before use |
| StopTox | Borba JVB, Alves VM, Braga RC, Korn DR, Overdahl K, Silva AC, Hall SUS, Overdahl E, Kleinstreuer N, Strickland J, Allen D, Andrade CH, Muratov EN, Tropsha A (2022). STopTox: An in Silico Alternative to Animal Testing for Acute Systemic and Topical Toxicity. *Environ Health Perspect* **130**(2). doi:10.1289/EHP9341 | **VERIFIED** — printed on the footer of every StopTox report in `admet/StopTox/` |
| Pred-hERG | Braga RC, Alves VM, Silva MFB, Muratov E, Fourches D, Lião LM, Tropsha A, Andrade CH (2015). Pred-hERG: A Novel web-Accessible Computational Tool for Predicting Cardiac Toxicity. *Molecular Informatics*. doi:10.1002/minf.201500040. PMID 27490970 | **VERIFIED** |
| **1US0** (AKR1B1) | Howard EI, Sanishvili R, Cachau RE, Mitschler A, Chevrier B, Barth P, Lamour V, Van Zandt M, Sibley E, Bon C, Moras D, Schneider TR, Joachimiak A, Podjarny A (2004). Ultrahigh resolution drug design I: Details of interactions in human aldose reductase–inhibitor complex at 0.66 Å. *Proteins* **55**:792 | **VERIFIED** — read from the RCSB entry's primary-citation panel. The same entry confirms the bound inhibitor is **LDT (IDD594)**, which is the ligand the 5.0 Å pocket definition in Methods §2.7 was computed against |
| **1ZUA** (AKR1B10) | Gallego O. et al. (2007) *PNAS* **104**(52):20764 | **VERIFIED** — this is the paper that reported 1ZUA |

> Note the convenience in that last row: Gallego 2007 serves as both the
> AKR1B10 structure citation and the AKR superfamily/AKR1B10 function
> reference, so it earns its place twice.

## D. A claim that must be reworded before it can be cited

The Discussion, the Limitations and the README all currently state that
**AutoDock Vina over-scores polyphenols**. I wrote that, and I cannot find a
source establishing a polyphenol-specific scoring bias. It should not stay in
that form.

Replace with something supportable:

> Empirical docking scores correlate only weakly with measured affinity, and
> tend to favour larger, hydrogen-bond-rich ligands — a description that fits
> the polyphenols at the top of this ranking. Their absolute affinities should
> not be trusted; the selectivity ranking is more defensible, being a
> difference between two scores from the same scoring function applied to two
> closely related proteins.

Three places to change: `discussion_draft_v1.md` (Sections 9.3 and 9.4) and
`README.md` (Known limitations).

One candidate worth checking, which would support a flavonoid-specific
statement if it says what its title suggests: an evaluation of flavonoid
binding prediction by AutoDock, AutoDock Vina and Surflex-Dock against
estrogen receptor alpha.

## E. Fastest route through what remains

1. **Open the three PDFs** in `papers_reference` and read off their citations.
   Resolves items 14, Dilshad, and both unconfirmed author lists. ~5 minutes.
2. **Click through to each tool's "how to cite" page** — Vina, ProLIF,
   ChimeraX, ProTox-3.0, Pred-hERG, SwissADME, pkCSM. Resolves most of
   Section C. ~15 minutes.
3. **RCSB entry for 1US0** → Literature panel. One click.
4. The four genuinely NEEDED content citations — sorbinil hypersensitivity,
   epalrestat approval status, *C. oxyacantha* ethnobotany, flavonoid
   glycoside hydrolysis — need a literature search each. These are the only
   ones that take real time.
5. Reword the Vina claim in three places.
