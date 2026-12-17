# Structure-based annotation of the E. coli dark proteome

Foldseek search of AlphaFold models for the 90 "dark matter" proteins (no experimental
evidence of function, no Pfam domain, no family assignment, >=50 aa) against the PDB.

## Why this was worth doing

Only **1 of the 90** has ever had a structure solved (`ydcD`, PDB 8WJ5). Sequence-based
annotation has already failed on this set by construction — that is how they ended up in
it. Structure is the one orthogonal signal available.

## Pipeline

1. 89/90 AlphaFold v6 models downloaded (`xtpA`/P0DXX6 not in AFDB).
   Note: AFDB returns **403 without a User-Agent header**; the documented file URLs
   fail silently with a plain `curl`.
2. Mean pLDDT per model — confidence gate for interpreting hits.
3. Two Foldseek passes against PDB (4.2 GB database):
   - **strict:** `-s 9.5 -e 1e-3` — 14 queries hit
   - **permissive TM-align:** `--alignment-type 1 --tmscore-threshold 0.5` — 43 queries hit
4. Curation: flag designed/hallucinated PDB targets, circular hits (target also
   uncharacterized), and models too poor to interpret.

## Model quality

| mean pLDDT | n | interpretation |
|---|---|---|
| >=70 | 49 | confident, hits interpretable |
| 50–70 | 28 | partial/marginal |
| <50 | 12 | disordered or unmodellable — Foldseek output not meaningful |

Lowest: `mbiA` (27.7), `yddJ` (33.7), `yceQ` (34.9), `yqeK` (39.1), `yjgW` (39.7).
Several of these are probably not folded proteins at all.

Confident models are **58% helix-like / 20% strand-like** on average; 18 of 49 are
essentially all-alpha. That matters for interpretation — see caveats.

## Results

44 of 89 returned some structural match. After curation:

| call | n |
|---|---|
| **STRONG** (E<1e-3, coverage >=0.7) | 13 |
| strong but partial coverage | 1 |
| fold-generic / weak (TM only, no E-value support) | 16 |
| low-confidence model (pLDDT<70) | 11 |
| designed/hallucinated PDB target — artifact | 2 |
| circular (target also uncharacterized) | 1 |
| no hit | 45 |

### The 13 confident functional assignments

| gene | E-value | qcov | PDB | inferred function |
|---|---|---|---|---|
| `yhiI` | 1.1e-20 | 0.86 | 4TKO | RND efflux periplasmic adaptor (EmrA-like membrane fusion protein) |
| `ydcD` | 2.0e-19 | 0.81 | 8WJ5 | *self-hit* — structure solved, function never curated |
| `yggC` | 9.0e-19 | 0.83 | 3C8U | P-loop kinase, sugar/fructose transport-system kinase family |
| `yieE` | 5.9e-09 | 0.90 | 2C43 | 4'-phosphopantetheinyl transferase |
| `yegI` | 6.1e-08 | 0.45 | 6U2H | protein kinase fold (BRAF-like) — candidate pseudokinase |
| `ymjC` | 9.0e-08 | 0.88 | 3QVO | Rossmann-fold NAD(P)-binding oxidoreductase |
| `yjdC` | 6.5e-07 | 0.95 | 3G7R | TetR-family transcriptional regulator |
| `frwC` | 9.1e-06 | 0.93 | 8QSR | PTS EIIC sugar transporter |
| `yeeL` | 1.3e-05 | 0.91 | 3TOV | glycosyltransferase family 9 (heptosyltransferase, LPS core) |
| `yidF` | 1.9e-05 | 0.84 | 4K37 | radical SAM, anaerobic sulfatase-maturating enzyme family |
| `ykgH` | 1.2e-04 | 0.91 | 6RBG | polysaccharide co-polymerase (Wzz-like chain-length regulator) |
| `yhcE` | 1.2e-04 | 1.00 | 8EHT | chaperone–usher pilus subunit (donor-strand complementation) |
| `yciW` | 1.5e-04 | 0.92 | 5DJ4 | Sestrin2-like fold — candidate amino-acid binding/sensing |
| `ymfI` | 2.8e-04 | 0.72 | 2LLZ | GhoS-like toxin–antitoxin endoribonuclease |

`yidF` is the standout: radical SAM enzymes are mechanistically distinctive and the
anSME family installs formylglycine in sulfatases — a chemistry with no assigned E. coli
enzyme. `yegI` picking up a kinase fold at E=6e-08 is also notable; eukaryote-like
Ser/Thr kinases in E. coli are rare and under-studied.

## Caveats — read before trusting any row

- **TM-score alone is not evidence.** 16 hits had TM>=0.5 with no significant E-value.
  For the 18 all-alpha proteins in this set, TM-score matches to coiled coils and
  four-helix bundles are near-meaningless — any two helical bundles superimpose.
  `ydfC` "matching" cardiac troponin, `yigG` matching Toxoplasma ATP synthase, and
  `yafU` matching a yeast ribosomal subunit are all of this kind. They are in the
  output file flagged `fold_generic_weak`, not promoted here.
- **Two hits were to de novo designed proteins** (`ymfJ` → "four-helix bundle MODEL";
  `ymfR` → "Hallucinated C4 protein assembly"). The PDB contains designed structures;
  matching one tells you about geometry, not biology.
- **Circularity.** `yrhA`'s best match is *B. subtilis* YobK, itself uncharacterized.
  `ydcD` matches a structure of YdcD. Neither resolves anything. Worth noting that
  `ydcD` has a solved structure and still no curated function — the gap here is
  curation, not data.
- Fold assignment is a hypothesis about biochemistry, not about physiological role.
  A TetR fold tells you `yjdC` binds DNA; it does not tell you what it regulates.

## Convergent evidence: fold + genomic neighbourhood

Five of the 13 also sit between two experimentally characterized genes. Where the fold
and the neighbourhood point the same way, the hypothesis is worth acting on:

| gene | fold says | neighbours | verdict |
|---|---|---|---|
| `yggC` | sugar/P-loop kinase | `epd` (E4P dehydrogenase), `fumE` (fumarase E) | **convergent** — carbohydrate/central metabolism |
| `yhiI` | RND efflux periplasmic adaptor | `rbbA` (ABC ATPase), `yhiJ` | **convergent** — transport/efflux locus |
| `yjdC` | TetR-family regulator | `cadC` (transcriptional activator), `dsbD` | plausible — regulatory neighbourhood |
| `yieE` | 4'-phosphopantetheinyl transferase | `yidZ` (LTTR), `chrR` (quinone reductase) | neutral — no overlap |
| `yciW` | Sestrin2-like | `rnb` (RNase II), `fabI` (enoyl-ACP reductase) | neutral — no overlap |

`yggC` and `yhiI` are the two best-supported predictions in the whole set.

## Files

- `data/dark_set.tsv` — the 90 input proteins
- `data/plddt.tsv` — per-model mean pLDDT
- `data/foldseek_hits.tsv` — consolidated hits with `call` column (curation flag)
- `data/results_pdb.tsv`, `data/results_relaxed.tsv` — raw Foldseek output
- `af_models/` — 89 AlphaFold PDB models (9.5 MB)
- `scripts/foldseek_pipeline.sh` — end-to-end reproduction

`foldseek_db/` (4.2 GB) is not worth keeping; the script re-downloads it.

## Next

1. **Validate the 13.** Each is a testable prediction. `yidF` (radical SAM) and `yieE`
   (PPTase) have established assays and would be the fastest to confirm or kill.
2. **The 45 with no hit are the real dark matter.** Search AFDB50/AFDB-proteome rather
   than PDB — most bacterial folds have no crystal structure but do have models.
3. Cross the 13 against the operon-context hypotheses from the main analysis; where
   fold and neighbourhood agree, confidence goes up sharply.
4. Drop the 12 pLDDT<50 models from consideration until there is evidence they are
   expressed and folded.

---

# CORRECTION (post-hoc): the input set was wrong

The 90-protein input to this search was defined using **Pfam cross-references only**.
Rebuilding on the union of Pfam, InterPro, SUPFAM, Gene3D, PROSITE, PANTHER, CDD, SMART
and NCBIfam shows that **36 of the 90 already carried domain assignments elsewhere**.
The corrected dark set is **54 proteins** (`data/dark_set_v2.tsv`).

**11 of the 13 "confident assignments" above drop out of the dark set entirely:**

| gene | why it dropped | databases that already had it |
|---|---|---|
| `yegI` | → homology_inferred | InterPro, SUPFAM, Gene3D, PROSITE |
| `frwC` | → homology_inferred | InterPro, PROSITE, PANTHER, NCBIfam |
| `yjdC` | → domain_only | InterPro, SUPFAM, Gene3D, PROSITE, PANTHER, NCBIfam |
| `yggC` | → domain_only | InterPro, SUPFAM, Gene3D, PANTHER, NCBIfam |
| `yciW` | → domain_only | InterPro, SUPFAM, Gene3D, PANTHER |
| `ymjC` | → domain_only | InterPro, SUPFAM, Gene3D |
| `yieE` | → domain_only | InterPro, Gene3D, PANTHER |
| `yidF` | → domain_only | InterPro, Gene3D, PANTHER |
| `yhiI` | → domain_only | SUPFAM, Gene3D, PANTHER |
| `yeeL` | → domain_only | SUPFAM |
| `ymfI` | → domain_only | NCBIfam |

Only **`ykgH`** and **`yhcE`** were ever genuinely domain-free.

## Honest yield on the corrected set

| | n |
|---|---|
| clean dark proteins (>=50 aa, no domain in any DB) | 54 |
| **STRONG functional assignment** | **2** (`ykgH`, `yhcE`) |
| fold-generic / weak | 10 |
| low-confidence model (pLDDT<70) | 9 |
| designed-protein artifact | 2 |
| **no structural match at all** | **31** |

So structure-based annotation produced two confident hypotheses from 54 genuinely
uncharacterized, domain-free proteins — and both at modest E-values (1.2e-04). That is a
real result, but an order of magnitude smaller than the original "13 of 90" framing.

## The most interesting remaining group

31 clean dark proteins have **no PDB match of any kind**, and several are confidently
folded: `yfjH` (pLDDT 84), `renD` (83), `yffQ` (80), `ygeP` (78), `yfjW` (78), `yffR` (73),
`yabP` (70). Well-ordered structures that resemble nothing ever crystallized. These are
the right targets for an AFDB50 search — most bacterial folds have models but no crystal
structure.

---

# AFDB50 search (E7) — result: no new functional assignments

Run on the 31 clean dark proteins with no PDB match. `xtpA` (P0DXX6) has no AlphaFold
model, so **30 were searched**. Local AFDB50 was not possible (89 GB free), so this used the
Foldseek web server API against **AlphaFold/UniProt50 + AlphaFold/Swiss-Prot + CATH50**.
Reproduce with `scripts/afdb50_search.sh`; summary table in `data/afdb50_summary.tsv`.

## Headline: zero new functions

Not one of the 30 gained a defensible functional assignment. This is a negative result, and an
informative one — see "What it means" below.

| class | n | meaning |
|---|---|---|
| conserved family, contradictory annotation | 2 | `yfjH`, `yfjW` — deep family, no agreed function |
| narrow family | 2 | `yabP`, `ytfI` — 1–2 genera outside Enterobacteriaceae |
| enterobacterial only | 13 | homologues confined to *Escherichia*/*Salmonella*/etc. |
| singleton (pLDDT ≥60) | 3 | `yahM`, `ybbV`, `ygeI` — nothing outside own cluster |
| singleton (pLDDT <60) | 10 | likely not folded proteins |

## Two methodological cautions, both load-bearing

**1. Raw hit counts are worthless.** `arpB` returned **1,490 hits** — and *zero* at E<1e-3.
The best non-self hit was E=0.017, scattered across a fungus, a nematode, a spider and a
wasp. Every count in this section is after an E<1e-3 cut. An earlier draft of the curation
script reported the raw counts and made the result look ~50× better than it is.

**2. "Singleton" does not mean "no homologues".** AFDB50 is clustered at 50% identity, so a
protein's close orthologues are collapsed into its *own* cluster representative — which is
the query, excluded as a self-hit. "0 significant hits" therefore means *no homologue outside
its own 50%-identity cluster*, which is a much weaker claim than "unique in nature". Do not
report these as orphan genes.

**3. Near-identical hits carry no information.** The first curation pass flagged `yabP`
(99% identity to "Non-LEE-encoded type III effector"), `ygeP` (96% to "GH15-like domain"),
`ytfI` (88% to "Galectin domain") as informative. All three are the *same gene* in a close
relative, carrying an automated annotation transferred from somewhere else. They were
re-cut at <40% identity, after which all three have no annotated remote homologue.

## The two conserved families

### `yfjW` (b2642, 567 aa, pLDDT 77.6, predicted TM) — strongest remaining target
21 significant hits, **14 genera outside Enterobacteriaceae**, spanning three proteobacterial
classes: *Rhizobium*, *Mesorhizobium*, *Bosea*, *Bradyrhizobium*, *Phenylobacterium*,
*Asticcacaulis* (α); *Halomonas*, *Vibrio*, *Stenotrophomonas*, *Guyparkeria*, *Xenorhabdus*,
*Pantoea* (γ); *Pandoraea*, *Glaciimonas* (β). Alignments are **full-length** (qcov 0.95–1.00)
at **12–16% identity**, E to 2.3e-32. This is whole-protein conservation of a membrane
protein across ~1 Gyr of divergence, with no curated function anywhere in the family.

The annotations *within* the family contradict each other — "ResB-like domain-containing
protein" (×3), "ABC transporter permease" (×2), "AsmA family protein" (×1), "Transmembrane
protein" (×2), rest uncharacterized. Three mutually exclusive labels from automated pipelines
means the family is poorly defined, not that it is any of those things.

**I checked and rejected the AsmA reading.** AsmA-family proteins in *E. coli* (AsmA, YhdP,
TamB, YdbH) are the repeating β-groove lipid transporters that bridge the inner and outer
membrane. `yfjW` is AsmA-sized (567 vs 617 aa) and a predicted IM protein, so the single
"AsmA family protein" hit is tempting — but **`yfjW` does not hit AsmA, YhdP, TamB or YdbH
themselves**, which are all in AFDB50. A genuine family member would. The AsmA label is one
16%-identity hit sitting next to an "ABC transporter permease" label of equal strength.
Recording this explicitly because it is exactly the kind of hit the earlier Pfam-only pass
would have promoted to a STRONG call.

What is defensible: **`yfjW` heads a widely distributed, full-length-conserved, polytopic
inner-membrane protein family with no assigned function.** No prior experimental work exists
(EcoliWiki lists it as predicted IM protein, function unknown; all GO terms IEA).

### `yfjH` (b2623, 318 aa, pLDDT 84.1)
35 significant hits, 17 genera outside Enterobacteriaceae. Top annotated remote hit is
"Phage antitermination protein Q" (E=1.1e-06, 18% identity, qcov 0.90), with "DNA-binding
protein" and "transcriptional regulator" also present. `yfjH` sits in the CP4-57 cryptic
prophage, so a phage transcriptional-regulator role is contextually plausible — but 18%
identity to a Q-like protein is a fold-level resemblance among small DNA-binding proteins,
which is weak evidence. Hypothesis, not assignment.

## What it means: the dark matter is cryptic prophage

The 30 proteins are not scattered across the chromosome. Sorted by locus tag they fall into
a handful of tight neighbourhoods:

| region | genes |
|---|---|
| b0295–b0327 (CP4-6) | `ykgL`, `yahH`, `yahL`, `yahM` |
| b2445–b2449 (CPZ-55) | `yffN`, `yffP`, `yffQ`, `yffR` |
| b2623–b2642 (CP4-57) | `yfjH`, `yfjW` |
| b2849–b2862 (CP4-44) | `yqeK`, `ygeF`, `ygeI`, `ygeP` |
| b0542 (DLP12), b1420 (`mokB`), b4274 (KpLE2) | `renD`, `mokB`, `yjgW` |

CPZ-55 membership is independently confirmed: `yffR`'s only significant hit is annotated
"CPZ-55 prophage" in *Klebsiella*.

This explains the negative result rather than excusing it. Thirteen proteins whose homologues
stop at the edge of Enterobacteriaceae, sitting inside cryptic prophages, are **mobile-element
genes with narrow phylogenetic range**. They have no annotated homologue because they have
few homologues at all — not because the PDB is incomplete. More structural search will not
help them; AFDB50 was the right test and it came back negative.

The corollary matters for the project: *E. coli*'s remaining structural dark matter is
substantially **horizontally acquired phage cargo**, not undiscovered core metabolism. That is
a defensible answer to "what's left?" — and it is a less exciting answer than the one the
project started out looking for.
