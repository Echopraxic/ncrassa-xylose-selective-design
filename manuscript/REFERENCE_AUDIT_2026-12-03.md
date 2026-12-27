# Reference audit, ME manuscript (2026-12-03)

Backup before edits: `manuscript/build_manuscript.js.bak_r4`.

## 1. Bibliographic metadata: all 29 entries checked against Crossref

Title, author list and order, initials, year, journal, volume and pages were compared programmatically
against the DOI record for every reference. **No discrepancies in authors, journal or pages.**
Two minor notes, neither wrong: Ahn et al. 2026 gives no volume (G3 16, jkag243); Seo et al. was first
published online in 2023, and "2024, 13, 259-268" is the print citation.
The two risks flagged last round are resolved: Heinisch et al. (1993) third author is Liesen, T., and
the full Lane et al. (2018) author list matches the article record.
In-text check: every citation resolves to a reference entry and every reference is cited.

## 2. Claim-level check of the references added last round

| Reference | Claim made | Result |
|---|---|---|
| Heinisch et al. 1993 | K. lactis Klpfk1 Klpfk2 double mutants grow on glucose when respiration is functional | **Supported** (abstract) |
| Heinisch et al. 1993 | S. cerevisiae pfk1 pfk2 double mutant is glucose-negative | **Supported** (abstract) |
| Jacoby et al. 1993 | Kltal1 in a Klpfk1 Klpfk2 background loses glucose growth; glucose runs via the PPP | **Supported** (abstract) |
| Diaz et al. 2019 | X2G accumulates intracellular sugar phosphates | **Supported** (G6P, F6P >20x wild type) |
| Lane et al. 2018 | Reduced glucose phosphorylation relieves repression, enabling glucose-xylose co-use | **Supported** |
| Sun and Glass 2011 | Delta-cre-1 grows slower and denser on glucose, sucrose, xylose | **Supported** (Results, first paragraph) |
| Colot et al. 2006 | Collection made on sugar media | **Partly**: sorbose regeneration agar, VM slants, but both **supplemented with yeast extract and histidine** |
| Heinisch 1986 | S. cerevisiae single deletions viable; double mutant cannot grow on glucose | **Not supported by the abstract.** Reference removed; claim re-cited to Heinisch 1993 |

## 3. Errors found and fixed (all mine, from last round)

1. Heinisch 1986 cited for a claim its abstract does not make. Removed.
2. The PFK paragraph said the model predicts a PFK-null strain "would not grow at all" on sugar. That
   contradicts the paper's own result (91% growth if the oxidative pathway carries 29x its flux).
   Reworded.
3. The sorbose/sucrose explanation for the missing PFK strain overlooked the yeast extract in the
   recovery media. Softened to "possible, not established"; Dunlap 2007 dropped from that sentence
   because it was never checked for it.
4. Introduction: "creA in aspergilli" and "do not make a strain selective" went beyond Sun and Glass.
   Reworded to what that paper supports.
5. Expression figures: "1 normalised count ... 1,377" were replicate values; the means are 0.8 and 1,375.

## 4. NCU09470 as "aldolase-like": the evidence does not support it

| Source | Finding |
|---|---|
| Li et al. 2026, Table S2 | Lists NCU09470 on the fructose-bisphosphate aldolase row (EC 4.1.2.13), but with no gene name and "/" in the A. niger and T. reesei columns, so no ortholog. **This is the only support.** |
| UniProt Q7SC11 | "Uncharacterized protein", 470 aa, annotation score 1/5, TrEMBL (unreviewed) |
| UniProt / InterPro | **No domain, family or Pfam match.** InterPro API returns no data for the accession |
| UniProt features | "Disordered" over residues 1-339 (72% of the protein) |
| Same databases, fba-1 (P53444) | 362 aa; IPR013785 (aldolase-type TIM barrel), IPR000771, IPR006411; PF01116 |
| Same databases, fba-2 (Q7RZ72) | 288 aa; IPR013785, IPR000771; PF01116 |
| KEGG ncr:NCU09470 | "hypothetical protein"; sequence is Gln/His/Ser-rich with a Gly-rich tail, no TIM-barrel signature |
| FungiDB b71 product update | NCU09470 not among the genes re-annotated with an aldolase product |
| Wu et al. 2020 | 0.8 counts on sucrose, 5.1 on xylose, max 19.3 over 255 samples (fba-1: 1,375 and 713) |
| Ahn et al. 2026 | Homokaryon available |

**Conclusion.** There is no independent evidence that NCU09470 is aldolase-like, and the domain data
argue against it. The defensible wording is "listed by Li et al. (2026) at the aldolase step", which
is what the manuscript now says, with the sequence evidence stated beside it. The Table S5 test is
retained as a deliberate worst case. "Putative aldolase" was removed.

## 5. Claim-level audit of the 23 pre-existing references (2026-12-04)

Sources: PubMed abstracts for all 29; full text for Galagan 2003 (Nature, open), Dunlap 2007 (PMC author
manuscript PMC3673015; the ScienceDirect page returned a CAPTCHA and was not bypassed), Wu 2020, Sun & Glass
2011 and Li 2026 (PMC); Ahn 2026 Data S1 (local CSVs). The G3 page for Ahn 2026 is behind a bot check, so
its full text was not read; abstract and Data S1 were used.

| Ref | Claim in the manuscript | Result |
|---|---|---|
| Galagan 2003 | N. crassa a long-standing genetic model | **Supported** (central organism in 20th-century genetics, biochemistry, molecular biology) |
| Galagan 2003 | efficient degrader of plant cell walls | **Only partly**: text says "a wide range of extracellular enzymes capable of digesting plant cell wall polymers". "Very efficient" is Wu 2020's abstract wording; both cited, so kept |
| Dunlap 2007 | community-built deletion collection | **Supported** (consortium project; strains archived at and distributed by FGSC). Chapter says nothing about sugar media, so it stays out of the PFK/sorbose sentence |
| Colot 2006 | high-throughput knockout method | Supported (abstract); media detail audited last round |
| Ahn 2026 | n = 729, sensitivity 0.38, specificity 0.92 | **Supported** (Data S1: 729 genes, 0.381, 0.924; 88 TP, 38 FP, 143 FN, 460 TN) |
| Ahn 2026 | "10,535 genes" with knockout availability | **Wrong as worded**: 10,535 is the number of identifiers in Data S1; 8,892 have an interpretable status. Fixed |
| Ahn / Data S1 | 11.5% of model genes without record; 665 non-essential: 69/22/9% | **Reproduced** from gene_master (824 model genes; 665 genes; 69.2/21.5/9.3%) |
| Carrillo 2020 | 1,168 mutants | Supported; 88 model genes in the matrix confirmed by Ahn Data S1 |
| Kim 2010 | host handling of glucose-xylose mixture "largely determines process performance" | **Overstated**: abstract says sequential consumption reduces efficacy. Reworded |
| Seo 2024 | xylose-selective strain useful for co-cultures | **Supported** (xylose specialist that consumes xylose over glucose in a coculture) |
| Lane 2018, Diaz 2019 | as audited last round | Supported |
| Sun & Glass 2011 | zinc-finger CCR repressor; Delta-cre-1 slower and denser on glucose, sucrose, xylose | **Supported** (full text) |
| Wu 2020 | CRE-1 regulates MFS transporter genes; 329 DAP-seq sites in 318 promoters; sucrose pre-growth 16 h then 4 h shift | **Supported** (full text) |
| Wu 2020 / Sun & Glass 2011 | glt-1 47x, hgt-1 3.6x, ght-1 3.7x in Delta-cre-1 | **Supported with attribution**: Wu reports earlier microarray (Sun & Glass) on minimal medium with sucrose; values are in Dataset S5 column "fold change Minimal Media" |
| Wu 2020 | 124 wild-type samples; means used for alpha | Computed from Dataset S1 (own calculation; not stated in the paper text) |
| Li 2026 | pathway/galactose claims | **Supported in outline** (oxidoreductive galactose pathway; xr, ard-1, xyd-1 named; XHR gene absent in N. crassa); mycelial mass in Table S4 per the Methods |
| Dreyfuss 2013 | curated GSMM | Supported (abstract: 836 metabolic genes; the SBML file has 837 entries, which the manuscript cites as such) |
| Huberman 2026 | pooled barcoded library in T. atroviride | **Supported** (83,311 insertions, 5,331 of 11,863 genes) |
| Covert 2001, Chandrasekaran 2010 | FBA ignores regulation | Supported (both integrate regulation into constraint-based models) |
| Orth, Burgard, Klamt, Hädicke, Mahadevan, Schellenberger, Segrè, Ebrahim, Reiter | method citations | Titles/abstracts match the use; no result-level claim is attached |
| Mckenna 2026 (own preprint) | sixteen pairs, ~30% xylose retention, ~20% on sugars | **Reproduced** from legacy_v1/knockout_screen.csv (16 pairs, preservation 0.296, block 0.80). SSRN page not re-opened |

## 6. NCU09470 (revised wording)

The manuscript no longer calls NCU09470 aldolase-like and makes no statement about its sequence, domains or
disorder. It now says only: Li et al. (2026) list it at the aldolase step (Table S2) and describe it in the
text as a predicted glycolytic gene with low expression; it is absent from the model and annotated as a
hypothetical protein; Wu expression is near zero; a homokaryon strain exists; and the Table S5 test is a
worst case that assumes it is a functional isozyme. Supplement, merge script and README labels changed to
"hypothetical additional aldolase isozyme".

## 7. The three supplied PDFs (2026-12-04)

The author supplied full PDFs of Covert 2001, Reiter 1987 and Ahn 2026, which were previously checked
only against their abstracts. All three were read.

| Reference | Result |
|---|---|
| Covert et al. 2001 | Bibliographic data correct (J. Theor. Biol. 213, 73-88). The claim "FBA ignores regulation" is **supported**: the paper's whole premise is that flux balance models omit regulation, and it adds Boolean regulatory constraints to supply it. Their Example 1 is a catabolite-repression diauxie with a 0.25 h protein synthesis/decay delay, directly analogous to our derepression lag τ |
| Reiter 1987 | Bibliographic data correct (Artif. Intell. 32, 57-95). The hitting-set/HS-tree method the Methods attribute to it is **as described**; it is cited for method provenance only, and no result-level claim is attached |
| Ahn et al. 2026 | **One error found and fixed**: the reference omitted the volume. The PDF masthead reads "G3, 2026, 16(11), jkag243", so the entry is now `G3 (Bethesda) 16, jkag243`. The earlier Crossref-based note that the record "gives no volume" is superseded by the PDF |
| Ahn et al. 2026 | **Second error found and fixed**: the §2.4 sentence attributed 10,535 gene identifiers to Data S1, which was my own row count of `gene_master`, not the paper's framing. Reworded to Ahn's own numbers, verified in Data S1: 8,892 genes with an interpretable status (7,239 homokaryon available, 1,653 heterokaryon only; 8,893 records, one invalid) |

Still not read in full: the ScienceDirect version of Dunlap 2007 (CAPTCHA; the PMC author manuscript
PMC3673015 was used instead) and the SSRN preprint page for Mckenna 2026 (its claim was instead
reproduced from the local `legacy_v1/knockout_screen.csv`).

## 8. Metabolic Engineering submission compliance (2026-12-04)

Checked against the official Guide for Authors
(https://www.sciencedirect.com/journal/metabolic-engineering/publish/guide-for-authors).
Backup before these edits: `manuscript/build_manuscript.js.bak_r6`.

Already compliant: abstract 248 words (limit 250); 5 highlights, longest 80 characters (limit 5 bullets
of 85); 6 keywords (limit 6); numbered sections with the IMRAD order; CRediT, competing-interest and
funding statements present; author-year citations with "et al." from three authors; reference list
alphabetical with LTWA-abbreviated journal names and DOIs.

Changed to comply:

1. **Body text 11 pt / 1.5 spacing → 12 pt / double.** The journal requires "point size 12, vertical
   spacing 24". `BODY` 22 → 24 half-points, `LINE` 360 → 480 twentieths. Heading sizes raised to 14 pt
   (H1) and 13 pt (H2) to stay above the body. Tables, captions, references and the footer set their own
   sizes and were not affected.
2. **American spelling throughout** (the journal requires American or British, not a combination).
   29 replacements: normalised, utilisation, minimisation, analysed, modelling, modelled, unmodelled,
   maximised, oxidised, favour, unfavourable, uncharacterised, behaviour, catabolise(d), artefact(s).
   All fell in body text; no reference title was altered. Note that "minimization of metabolic
   adjustment" is now also the spelling Segrè et al. (2002) used.
3. **Citation-group order made chronological** (the journal allows chronological or
   alphabetical-then-chronological, consistently). Three groups were out of order. The one at the
   method-citation sentence became (Burgard et al., 2003; Klamt and Gilles, 2004; Orth et al., 2010;
   Hädicke and Klamt, 2011). The Δ*cre-1* microarray citation was reworded to
   "(Sun and Glass, 2011, as reported in Wu et al., 2020, Dataset S5)", which both fixes the order and
   makes the attribution explicit. The data-source list was reordered Wu, Carrillo, Li, Ahn.
4. **Generative-AI declaration section added** immediately before the reference list, as the journal
   specifies, with the journal's own template wording marked for the author to complete or delete.
5. **Funding sentence** matched to the journal's verbatim wording (serial comma before "or").
6. **CRediT roles** changed to en dashes and "Writing – review and editing", as the guide lists them.

Outstanding for the author before submission: the repository DOI; the corresponding-author e-mail;
confirmation of the CRediT, competing-interest, funding and generative-AI statements; deposit of the
code and data (the journal applies research-data Option C, which **requires** a repository deposit and
a link at submission); highlights supplied as a separate file with "highlights" in the filename; and
figures supplied as separate files rather than embedded only.

## 9. Prose style decisions (2026-12-04, author-confirmed)

| Decision | Choice |
|---|---|
| Spelling | Full American, including in method names |
| Semicolons | Split only where both sides are independent clauses; list, parenthetical, citation, table-cell and keyword separators kept |
| Citation groups | Chronological |
| Intro "efficient degrader" claim | Reworded to what both sources support |

On the semicolons: 114 occurred in the source, of which 25 joined independent clauses and were split
into separate sentences. Two more were in section headings, where a sentence split is not available, and
became em dashes. One of the 25 was a semicolon followed by "and", which was wrong in any case. The rest
separate list items, parentheticals, grouped citations, table-cell fragments or keywords, where a period
would break the enumeration.
