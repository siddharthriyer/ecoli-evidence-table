# The 13: what's known, and what to do next

Three independent evidence streams were layered on the 13 Foldseek assignments:

1. **Fold** — Foldseek/AlphaFold vs PDB (see `FOLDSEEK.md`)
2. **Functional association** — STRING v12 top partners (species 511145)
3. **Phenotype** — RB-TnSeq fitness, *E. coli* BW25113, 183 conditions
   (Fitness Browser, Price et al. 2018)

Summary table: `data/fitness_string_summary.tsv`.

**Important non-independence caveat:** STRING scores incorporate genomic context
(neighbourhood, co-occurrence), which partly overlaps with the operon analysis in
`README.md`. STRING agreement is *not* fully independent confirmation of a
neighbourhood-based hypothesis. RB-TnSeq phenotype is genuinely independent of both.

---

## Tier 1 — three-way convergent (act on these)

### `yeeL` (b4497) — LPS heptosyltransferase
- **Fold:** glycosyltransferase family 9, E=1.3e-05, qcov 0.91
- **Phenotype:** soft-agar motility **−2.8 (t=−7.1)**, replicated −2.5 (t=−5.2)

The strongest and most significant phenotype in the entire set. GT9 enzymes build the
LPS inner core; LPS core truncation is a classic cause of soft-agar motility defects.
Fold and phenotype agree without needing STRING at all.

### `ykgH` (b0310) — Wzz-like polysaccharide co-polymerase
- **Fold:** PCP/Wzz chain-length regulator, E=1.2e-04, qcov 0.91
- **Phenotype:** motility **−3.2 (t=−6.0)**, replicated across four motility runs;
  D-cycloserine −1.1 (t=−4.6); glycolic acid −1.3 (t=−3.2)
- **STRING:** `rclC`, `rclB` (reactive chlorine resistance), `yedD`

Largest effect size in the set. Wzz proteins set O-antigen chain length; both O-antigen
and motility are surface phenotypes, and D-cycloserine sensitivity points at envelope
stress. `yeeL` and `ykgH` arriving at the same phenotype from two different
surface-polysaccharide folds is the most coherent result here.

### `yieE` (b3712) — 4'-phosphopantetheinyl transferase
- **Fold:** PPTase superfamily, E=5.9e-09, qcov 0.90
- **STRING:** `chrR` 0.961, **`entF` 0.809** (enterobactin NRPS), `fabI`/`fabD`/`fabF`/`fabB`
- **Phenotype:** putrescine as N source **−1.0 (t=−6.6)**, replicated (t=−5.1);
  α-ketoglutarate and malate as C source ≈ −0.6

The cleanest mechanistic story. A PPTase transfers phosphopantetheine onto carrier
domains — and `yieE`'s STRING partners are exactly its expected clients: an NRPS (`entF`)
and the fatty-acid synthase machinery (ACP-dependent `fab` genes). E. coli's known
PPTases are AcpS (ACP) and EntD (EntF PCP domain); `yieE` is the long-noted third
ACPS-homologous ORF ("o195") that was never assigned an activity.

Literature check: no experimental characterization found. NCBI's GO term
(holo-ACP synthase) is IBA — inferred from ancestry, not measured. EcoliWiki lists it
as a conserved hypothetical with no knockout phenotype.

---

## Tier 2 — strong association, weak or off-target phenotype

### `yciW` (b1287) — sulfur metabolism
STRING partners are the **entire cysteine/sulfate assimilation regulon**: `cysJ`, `cysN`,
`cysD`, `cysI`, `cysP`, `cysA` (all >0.86). Fold call was Sestrin2-like; Sestrin2 is
structurally related to alkylhydroperoxide reductase, so "sulfur redox" is consistent
from both directions. Phenotype: glycine as N source −1.0 (t=−3.4), otherwise noisy.

### `yidF` (b3674) — sulfatase maturation
STRING partners `ydeM` (0.976), `aslB` (0.959), `aslA` (0.664) — `aslA` is an
arylsulfatase and `aslB`/`ydeM` are its radical-SAM maturases. The anSME fold call is
confirmed by company kept. No strong fitness phenotype, which is expected: sulfatase
maturation is conditional and E. coli sulfatase activity is cryptic under standard media.

### `yhiI` (b3487) — efflux adaptor
STRING partners are all ABC transporters (`rbbA` 0.986, `yhhJ` 0.982, `macB`, `ybhS/F/R`).
Phenotype is a broad, weak negative across unrelated drugs (cisplatin, fusidic acid,
tetracycline, carbenicillin, benzoate, copper) — the classic signature of a redundant
efflux component. Note `rbbA` is an ABC ATPase, so `yhiI` is likely the membrane-fusion
protein of an **ABC**-type system, not RND as the EmrA hit suggested.

### `yegI` (b2070) — Ser/Thr kinase module
STRING: `yegK`, `yegJ`, `yegL` (all >0.86). `yegK` is a PPM-family phosphatase — a
kinase/phosphatase pair in one operon is a textbook signalling module. Phenotype flat
under all 183 conditions, which is what you expect from a signalling gene with no
stimulus present.

---

## Tier 3 — fold only, or unusable

- `yggC`, `yhcE` — fold assignment stands, no corroborating phenotype.
- `frwC` — PTS fold confirmed by STRING (`frwB`, `frwD`, `fruK`), but the only phenotype
  is spectinomycin sensitivity, which is almost certainly unrelated.
- `yjdC` — TetR fold; **positive** fitness on mannitol/acetate/glycolate (t≈+3.3).
  Deleting a repressor giving a growth advantage is consistent with the fold, but weakly.
  Note STRING mis-annotates b4135 as tRNA-Phe; UniProt and the Fitness Browser agree it
  is `yjdC`. Do not trust STRING for this locus.
- `ymfI` — e14 prophage; large |fitness| but |t| < 2.5 throughout. Low insertion
  coverage. **Uninterpretable, not negative.**
- `ymjC` — no fitness data at all (no mapped insertions).

---

# Proposed computational experiments

Ordered by information gained per unit effort.

### E1. Cofitness mining across the full RB-TnSeq compendium *(cheapest, do first)*
The Fitness Browser computes cofitness — correlation of fitness profiles across all
conditions. Genes in the same pathway correlate. `yieE` already shows max cofit 0.63.
**Do:** pull the top-20 cofit partners for all 13; test whether `yeeL`/`ykgH` cofit with
known LPS/O-antigen genes (`rfa*`, `wza*`, `wzz*`), and whether `yieE` cofits with `entF`,
`acpS` or `fab*`. Cofitness is independent of both sequence and genomic context, so
agreement here is real corroboration.
**Predicts:** `yeeL` ↔ `rfaF`/`rfaC`; `ykgH` ↔ `wzzB`/`wzzE`; `yieE` ↔ `entD`/`entF`.

### E2. Phylogenetic profiling
Build presence/absence vectors for the 13 across ~5,000 bacterial genomes; correlate
against all other gene families. Co-inheritance is strong evidence of shared pathway and
is fully orthogonal to everything used so far.
**Predicts:** `yidF` co-occurs with sulfatase genes (`aslA`-like) and nothing else;
`yieE` co-occurs with NRPS/PKS carrier-protein genes.
**Tooling:** AnnoTree or a local OrthoFinder run on representative genomes.

### E3. Metabolomics re-analysis — targeted, not untargeted
Two concrete, pre-registered predictions worth checking against existing datasets:
- **`yieE` / putrescine.** The phenotype is the strongest and most specific in the set,
  and it is *not* explained by the PPTase fold. Either `yieE` is needed for a
  carrier-protein-dependent step in putrescine catabolism, or the phenotype is polar on
  the neighbouring gene. **Check first:** is there a transcriptional unit effect?
  Then look for accumulation of γ-aminobutyraldehyde / GABA intermediates in a `ΔyieE`
  strain on putrescine.
- **`yciW` / sulfur.** If it sits in the cys regulon, a `ΔyciW` strain should show altered
  O-acetylserine, sulfite or glutathione pools. Public E. coli single-gene-deletion
  metabolomics (e.g. Fuhrer/Sauer compendia) may already contain `ΔyciW` — **check before
  proposing any bench work.**

### E4. Holo-ACP mass-spec test for `yieE` *(the decisive one)*
PPTase activity has an unambiguous readout: apo→holo ACP is a +340 Da shift, resolvable
by intact-protein LC-MS. Compare ACP and EntF carrier-domain modification state in
wild-type vs `ΔyieE` vs `ΔentD ΔyieE`. This either assigns the enzyme or kills the
hypothesis outright. Published proteomics with intact-mass data may allow a first pass
computationally.

### E5. LPS/O-antigen structural prediction for `yeeL` and `ykgH`
Both predict surface-polysaccharide roles with large motility phenotypes. Check existing
LPS-profiling datasets (silver-stained gel or MS-based core/O-antigen surveys of the Keio
collection) for `ΔyeeL` / `ΔykgH`. If core truncation is already documented, these two
are effectively solved.

### E6. Operon-polarity control *(do this before trusting any of the above)*
RB-TnSeq insertions can be polar. For each of the 13, check whether the phenotype is
better explained by the downstream gene. The Fitness Browser's per-strain fitness view
shows whether insertions across the gene body behave consistently — if only
3'-end insertions give the phenotype, suspect polarity. **This is the single most likely
way the Tier 1 conclusions are wrong.**

---

## Honest assessment

- `yeeL` and `ykgH` are the best-supported: large, replicated, mechanistically coherent
  phenotypes matching the fold. Subject to E6.
- `yieE` has the cleanest mechanistic hypothesis and a strong phenotype that the
  hypothesis does not explain. That tension is the most interesting thing in this set.
- Tier 2 rests on STRING, which is partly genomic context — not independent of the
  earlier operon analysis. Treat as hypothesis-generating only.
- None of this is experimental validation. These are predictions with converging
  circumstantial support.

## Sources

- RB-TnSeq fitness: [Fitness Browser](https://fit.genomics.lbl.gov/), Price et al. 2018,
  *Nature* 557:503. Data accessed for *Escherichia* sp. BW25113 (orgId `Keio`), 183 experiments.
- Functional association: STRING v12, species 511145.
- `yieE` literature: [NCBI Gene 948226](https://www.ncbi.nlm.nih.gov/gene/948226),
  [EcoliWiki](https://ecoliwiki.org/colipedia/index.php/yieE:On_One_Page) — no experimental
  characterization; GO term is IBA.

---

# REVISION after tier rebuild + prior-work check

The 13 were defined from a Pfam-only dark set. On the corrected tiering (all domain
databases), **11 of the 13 are not dark matter at all** — see `FOLDSEEK.md` correction
and `PRIOR_WORK.md`. Combined with the literature check, the priority list changes:

**Dropped entirely**
- `yegI` — already published (FEBS Lett 2020); `yegK` renamed PphC.
- `ymfI` — my GhoS call was wrong; GhoS is YjdK, not an e14 gene.
- `yidF` — published *negative* result: anSME deletions do not impair Cys-type sulfatase
  maturation. Do not run E3/E5 on it.

**Deprioritized** (prediction already in InterPro/SUPFAM/Gene3D, so nothing was added)
- `yhiI`, `yeeL`, `yggC`, `yjdC`, `ymjC`, `frwC`, `yciW` (the last also partly published).

**Still worth doing**

| rank | gene | why |
|---|---|---|
| 1 | `ykgH` | only novel structural call; no domain in any DB; no literature; largest phenotype in the set (motility −3.2, t=−6.0; D-cycloserine −1.1, t=−4.6) |
| 2 | `yieE` | annotation exists but is IBA-only with no biochemistry; putrescine phenotype (t=−6.6) is strong, apparently unpublished, and **not explained** by the PPTase hypothesis |
| 3 | `yhcE` | second genuinely domain-free protein with a confident call (pilus subunit), though both E-value and phenotype are weak |

**Experiments still valid as written:** E1 (cofitness), E2 (phylogenetic profiling),
E6 (operon-polarity control). E6 remains the most likely way `ykgH` turns out to be an
artifact and should run first.

**New, higher-priority experiment**

### E7. AFDB50 search for the 31 no-hit dark proteins
31 of the 54 clean dark proteins match nothing in the PDB, and several are confidently
folded (`yfjH` 84, `renD` 83, `yffQ` 80, `ygeP` 78, `yfjW` 78). The PDB covers only
crystallized folds; AFDB50 covers predicted ones across all of UniProt. This is now the
highest-yield remaining move — it is where the undiscovered biology actually is, whereas
the PDB search mostly recovered annotations that already existed.

---

# REVISION 2 — after the AFDB50 search (E7 complete)

**E7 is done and returned nothing.** No functional assignment survived curation for any of
the 30 searched proteins. See the AFDB50 section of `FOLDSEEK.md`. The headline reason is
now clear and it changes what is worth doing next.

## What E7 established

The remaining structural dark matter of *E. coli* K-12 is **cryptic prophage cargo**. Of the
30 proteins, 13 have homologues confined to Enterobacteriaceae and 13 have none outside their
own 50%-identity cluster, and they sit in tight locus-tag blocks corresponding to CP4-6,
CPZ-55, CP4-57, CP4-44, DLP12 and KpLE2. These proteins are unannotated because they are
narrowly distributed mobile-element genes, not because structural databases are incomplete.

**Consequence: further homology search is not worth running.** AFDB50 is the most complete
structure resource available. CATH50 and Swiss-Prot were searched alongside it. ESMAtlas30 or
BFVD would add metagenomic and viral folds, and BFVD in particular would be a reasonable last
look for the prophage proteins — but the prior is now poor, and a third negative search costs
more than it informs. I would stop searching.

## Revised priority

**1. `yfjW` (b2642) — now the single best target in the set.**
Full-length conservation across 14 genera in three proteobacterial classes, confidently
folded, polytopic inner membrane, zero prior experimental work, no agreed annotation anywhere
in its family. It is the one protein here that is clearly *not* narrow phage cargo — a
conserved membrane protein family nobody has touched. Worth doing:
  - Topology prediction + the obvious genetics: envelope-stress reporters (σE, Cpx, Rcs) in
    Δ*yfjW*, OM permeability (SDS/EDTA, vancomycin, bile salts), since its contradictory
    annotations all point at the envelope.
  - Co-occurrence profiling across the ~14 genera that carry it — what else is present only
    when `yfjW` is present? This is the highest-information cheap experiment, and unlike the
    *E. coli*-only analyses it has real phylogenetic signal to work with.
  - Explicitly **not** an AsmA/lipid-transport assay on current evidence. That reading was
    tested and rejected (no hit to AsmA/YhdP/TamB/YdbH).

**2. E6, operon-polarity control — still outstanding, still the main threat.**
Unchanged and now the oldest unaddressed item. `ykgH` remains the only novel STRONG call from
the entire project and its motility phenotype (−3.2, t=−6.0) has never been checked for
polarity on the downstream gene. Everything resting on `ykgH` rests on this.

**3. E2, phylogenetic profiling — rescope it.**
Originally proposed for the whole dark set. After E7 that is pointless for the 13
enterobacterial-only and 13 singleton proteins: profiling needs phylogenetic range, and they
have none. Rescope to `yfjW` and `yfjH` only, where there is range to profile. This is also
the one remaining experiment that genuinely justifies a compute cluster.

## Dropped

- **E7 extensions** (ESMAtlas30, further structural databases) — negative prior, see above.
- **E2 across the full dark set** — no phylogenetic signal to work with for most of it.
- **Anything downstream of the 10 low-pLDDT singletons** (`arpB`, `mbiA`, `yddJ`, `yqeK`,
  `yffP`, `ykgL`, `ychS`, `gfcA`, `cysX`, `yffN`). No fold, no homologues, no annotation. The
  honest conclusion is that several are probably not real proteins, and the right experiment
  is proteomic detection, not more computation.
