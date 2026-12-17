# Prior-work check on the 13

Done **before** running any further analysis, to find out how much of this is rediscovery.
Answer: a good deal of it. Two of the 13 are already characterized, several more already
carry the annotation my Foldseek pass "found", and one of my calls is simply wrong.

Method: targeted literature search per gene (EcoliWiki, NCBI Gene, PubMed/Europe PMC,
UniProt domain cross-references). A systematic Europe PMC sweep of all 13 was attempted
and **abandoned** — the API timed out repeatedly, returning usable data for only 2 genes
before being stopped. Raw hit counts were misleading anyway: `yggC` has 26 "hits", but the
top ones are genome-scale gene lists that mention it in passing, not studies of it.
So: targeted search, not exhaustive. Absence of evidence here is weaker than presence.

---

## Already characterized — my prediction was right and someone got there first

### `yegI` — **published**
Predicted: protein kinase fold (BRAF-like), paired with the PPM phosphatase `yegK`.
Reality: *"Escherichia coli YegI is a novel Ser/Thr kinase lacking conserved motifs"*
(FEBS Letters, 2020) — an integral-membrane Ser/Thr kinase, staurosporine-sensitive,
autophosphorylates better with Mn²⁺ than Mg²⁺, with two helix-hairpin-helix DNA-binding
motifs in its C-terminal domain. `yegK` was separately characterized as a PP2C-like
phosphatase and **renamed PphC**; it dephosphorylates autophosphorylated YegI.

Both the fold call and the kinase/phosphatase-pair inference were correct, and both were
already in the literature. This is a clean positive control for the pipeline, not a finding.

### `yciW` — **partly published**
Predicted from STRING: sits in the cysteine/sulfate regulon.
Reality: a 2014 study (PMID 25103863) identified `yciW` as a novel L-cysteine regulon
member, likely CysB-regulated. Overexpression confers L-cysteine tolerance; deletion
*increases* L-cysteine production. A patent describes an MG1655 Δ*yciW* strain.
The regulatory link is established; the molecular activity still is not.

---

## My call was wrong

### `ymfI` — **not GhoS-related**
I matched it to the GhoS NMR structure (2LLZ) and inferred a type V TA antitoxin role.
GhoS is the former **YjdK** — a chromosomal gene, not e14 prophage. Published e14
annotation lists `ymfI` (b1143, 113 aa) with **no assigned function**, and the TA
annotation in that region belongs to `ymfT` (b1146), a different gene.

The structural match may still be real, but there is no published connection, and the
fitness data for `ymfI` was already uninterpretable (|t| < 2.5 throughout). Drop it.

Note the near-collision: `yjdC` (my gene) and `yjdK`/GhoS are unrelated despite similar names.

---

## Already annotated — my "discovery" was recoverable from existing databases

This is the important methodological finding. **My dark-set tiering used only Pfam
cross-references.** Checking InterPro, SUPFAM and Gene3D:

| gene | Pfam | other domain evidence | my Foldseek call |
|---|---|---|---|
| `yhiI` | none | SUPFAM **SSF111369** (HlyD-like secretion protein), Gene3D 2.40.30.170 | efflux adaptor — **already implied** |
| `yeeL` | none | SUPFAM **SSF53756** (UDP-glycosyltransferase) | GT9 — **already implied** |
| `yieE` | none | InterPro IPR037143/IPR050559, Gene3D 3.90.470.20 (PPTase) | PPTase — **already implied** |
| `ykgH` | none | **none** | Wzz-like — genuinely novel |

Across the whole 90-protein dark set: **28 of 90 have InterPro/SUPFAM/Gene3D evidence
that a Pfam-only filter missed.** Only 62 are domain-free by every measure.

The dark set is therefore over-inclusive, and the Foldseek pass partly rediscovered
structural-family annotations that already existed in non-Pfam databases. The fix is to
rebuild the tiers on InterPro ∪ Pfam ∪ SUPFAM ∪ Gene3D rather than Pfam alone.

---

## Still genuinely open

### `ykgH` — the best remaining candidate
No Pfam, no InterPro, no SUPFAM, no Gene3D. No experimental study found; EcoliWiki has
only "predicted inner membrane protein, function unknown". Yet it has the **largest
phenotype in the set** — motility −3.2 (t = −6.0), replicated, plus D-cycloserine −1.1
(t = −4.6). The Wzz-like fold call is not recoverable from any existing annotation.
This is the one place the structural pass added something that was not already known.

### `yieE` — annotation exists, experiment does not
The PPTase family assignment is in InterPro and NCBI, but NCBI's GO term is **IBA**
(inferred from ancestry), EcoliWiki lists no knockout phenotype, and no biochemical
characterization was found. The putrescine phenotype (−1.0, t = −6.6) appears to be
unpublished and is not explained by the PPTase hypothesis. Still the most interesting
open question here.

### `yidF` — a published **negative** result
A 2020 study tested `aslB`, `ydeM` and `yidF` — all anSME-family — and found their
deletions **do not** impair Cys-type sulfatase maturation in E. coli, concluding there is
a separate oxygen-dependent system. So the family assignment is confirmed and the obvious
function is excluded. Do not run E3/E5 on `yidF` expecting sulfatase maturation.

### `yhiI` — predicted, with one published phenotype
HlyD/MFP family annotation pre-exists. EcoliWiki notes **overexpression causes abnormal
biofilm architecture**. No study tests efflux activity or identifies a substrate.

### `yjdC`, `yggC`, `frwC`, `yhcE`, `ymjC`
Predicted annotations only (TetR repressor; PanK-family P-loop kinase; PTS EIIC; pilus
subunit; Rossmann oxidoreductase). No experimental characterization found for any.
`yggC`'s GO terms are IEP and include implausible entries such as DNA-binding
transcription factor activity — treat that record as unreliable.

---

## Revised scorecard

| | n | genes |
|---|---|---|
| Already experimentally characterized | 2 | `yegI`, `yciW` (partial) |
| My call wrong | 1 | `ymfI` |
| Annotation already existed outside Pfam | 3 | `yhiI`, `yeeL`, `yieE` |
| Published negative result | 1 | `yidF` |
| Predicted-only, consistent with my call | 5 | `yjdC`, `yggC`, `frwC`, `yhcE`, `ymjC` |
| **Novel structural call, no prior annotation** | **1** | **`ykgH`** |

The pipeline works — `yegI` proves it recovers real biology — but as a *discovery* engine
on this set it yielded one genuinely new structural hypothesis, not thirteen.

## What this changes

1. **Rebuild the dark set** on all domain databases, not Pfam alone. The current 90 should
   be ~62.
2. **`ykgH` first**, not `yeeL`. It is the only one where the structure added information
   no database already had, and it has the largest phenotype.
3. **Drop `ymfI`** and deprioritize `yidF` (published negative).
4. The `yieE` putrescine phenotype remains the most interesting unexplained observation —
   and prior work does not account for it.

## Sources

- `yegI`: [FEBS Letters 2020 / biorxiv preprint](https://www.biorxiv.org/content/10.1101/819920.full.pdf);
  `yegK`→PphC: [biorxiv 303594](https://www.biorxiv.org/content/10.1101/303594.full.pdf)
- `yciW`: [PMID 25103863](https://pubmed.ncbi.nlm.nih.gov/25103863)
- `yidF` negative result: [HAL/INRAE](https://hal.inrae.fr/hal-02659709)
- `ymfI` / e14 annotation and GhoS identity: [GhoT/GhoS, Nat Chem Biol 2012](https://www.che.psu.edu/faculty/wood/group/publications/pdf/GhoTGhoSnoveltype5systemNature%20Chemical%20Biology%202012.pdf)
- `yhiI`, `yeeL`, `ykgH`, `yjdC`, `yggC`: EcoliWiki and NCBI Gene records
- Domain cross-references: UniProt REST (`xref_interpro`, `xref_supfam`, `xref_gene3d`)
