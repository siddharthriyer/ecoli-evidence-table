# E. coli genes lacking experimental evidence of function

Reproduces and updates the "y-ome" analysis (Ghatak et al. 2019, NAR) against current
annotation releases, then starts a computational characterization of the unknown set.

## Headline numbers

| Set | Count | % of 4,403 |
|---|---|---|
| Protein-coding genes (UniProt UP000000625, K-12 MG1655) | 4,403 | 100% |
| **No experimental evidence of function** | **1,292** | **29.3%** |
| — function inferred from homology only | 382 | 8.7% |
| — domain/family hit, no function assigned | 797 | 18.1% |
| — no domain, no family | 8 | 0.2% |
| — nothing at all ("total unknown") | 105 | 2.4% |

Tiers below the headline were **rebuilt** on the union of Pfam, InterPro, SUPFAM, Gene3D,
PROSITE, PANTHER, CDD, SMART and NCBIfam. An earlier Pfam-only version over-counted the
domain-free set by ~30% (154 -> 113). The 1,292 headline is GO-evidence-based and did not
change. See `PRIOR_WORK.md` for how that error was caught.

For comparison: Ghatak 2019 reported 34.6% (1,600/4,623); EcoCyc 2024 (Moore et al.,
gkae857) reports 15.5% (738) after adding a "Partially characterized" tier that absorbed
about half the original y-ome.

## Full evidence ladder

![Evidence ladder for the E. coli K-12 proteome](figures/evidence_sankey.svg)

*Rebuild with `python3 -I scripts/make_sankey.py`; counts are read from
`data/evidence_ladder.tsv`, so the figure cannot drift from the data. Each end node
carries a worked example; those facts are checked against Pfam/InterPro (domain IDs and
descriptions), UniProt (length, signal peptide) and the EcoCyc GAF (evidence codes), not
written from memory.*

`yaaX` shows what a tier-2B assignment is worth. It is annotated as carrying Pfam PF10697
at residues 25–80, directly after a signal peptide at 1–23. That domain is itself described
by Pfam as uncharacterised — 100–150 aa, Enterobacterales only, usually signal-peptide-bearing
— and was renamed from DUF2502 to "YpeC-like", after another uncharacterised *E. coli*
protein. The hit gives a size range, a lineage and a location. It gives no activity.
484 genes sit on assignments of this kind.


Every protein-coding gene placed in exactly one bucket. Built by `scripts/evidence_ladder.py`;
per-gene assignments in `data/evidence_ladder.tsv`.

| | level | n | % | med aa | <100 aa | TM | catalytic |
|---|---|---|---|---|---|---|---|
| **1A** | Function + process, direct experiment | 2,175 | 49.4% | 315 | 5% | 20% | 56% |
| **1B** | Molecular function, direct experiment | 490 | 11.1% | 269 | 7% | 10% | 49% |
| **1C** | Process only, direct experiment | 448 | 10.2% | 229 | 20% | 27% | 13% |
| **1D** | High-throughput evidence only | 0 | 0.0% | — | — | — | — |
| | *subtotal: any experimental evidence* | *3,113* | *70.7%* | | | | |
| **2A** | Homology-inferred function | 380 | 8.6% | 277 | 13% | 32% | 11% |
| **2B** | Domain/family hit only | 797 | 18.1% | 188 | 24% | 27% | 1% |
| **3A** | No domain, no family | 8 | 0.2% | 47 | 100% | 0% | 0% |
| **3B** | Nothing at all | 105 | 2.4% | 47 | 70% | 10% | 0% |
| | *subtotal: no experimental evidence* | *1,290* | *29.3%* | | | | |
| | **TOTAL** | **4,403** | **100%** | | | | |

Two different headline numbers fall out, and both are defensible:

- **29.3% (1,290)** lack experimental evidence of function — the y-ome reproduction, levels 2A–3B.
- **39.5% (1,738)** lack an experimentally established *molecular function* — everything
  except 1A and 1B. Level 1C counts as "characterized" because a biological role was
  demonstrated, but what those 448 proteins actually do biochemically is unproven.

**Level 1C splits in two**, and the figure shows the split. The evidence route into 1C is
overwhelmingly *delete it and watch*: IMP (mutant phenotype) 214, IEP (expression pattern) 61,
IDA 44, IGI (genetic interaction) 28. That establishes the process, not the chemistry — which is
why 1C is 27% transmembrane and only 13% catalytic, the inverse of the tiers above it. Of the 448:

- **342 carry a descriptive protein name** (`xapB`, xanthosine permease — deleting it blocks
  xanthosine uptake, but transport by the protein was never assayed). The activity is usually
  inferred from a characterised homolog, which is a real inference carrying a non-experimental
  code, not a demonstration.
- **106 do not** (`yjaA` — a knockout phenotype, and a protein still called
  "Uncharacterized protein YjaA"). Something was shown to happen; nobody knows what the protein is.

The split uses the same vague-name test applied to tier 2B (DUF/UPF/uncharacterised/hypothetical),
so the two are consistent.

The catalytic column is the clearest signal in the table: 56% → 49% → 13% → 12% → 1% → 0%
down the ladder. Enzymes are concentrated almost entirely in the directly-characterized tiers,
because enzymes have assays.

Level **1D is empty, by construction**: the GAF uses high-throughput codes 259 times and all
259 are aspect C (cellular component), which the F/P filter excludes. The HTP/HDA/HEP/HGI/HMP
codes in the evidence set were therefore inert — no gene in this proteome is "characterized"
on screen data alone.

The structural dark set sits almost entirely at the bottom: 51 of the 54 are level 3B,
3 are level 3A.

## Method

- **Universe:** UniProt reference proteome `UP000000625` (K-12 MG1655), 4,403 entries.
- **Evidence:** GO annotations from `current.geneontology.org/annotations/ecocyc.gaf`.
  A gene counts as experimentally characterized if it has >=1 GO annotation in aspect
  **F** (molecular function) or **P** (biological process) with an experimental evidence
  code: `EXP, IDA, IMP, IGI, IEP, IPI, HTP, HDA, HEP, HGI, HMP`.
- **Join:** on EcoCyc stable object IDs via UniProt's BioCyc cross-reference, with gene
  symbol as fallback. Symbol-only matching missed 49 genes, because the GAF stores
  protein aliases (`PBP1Balpha`) rather than gene symbols (`mrcB`) for many entries.

### Why not UniProt "Protein existence"

UniProt PE1 ("Evidence at protein level") means the protein was *detected*, usually by
mass spec, not that its function is known. 481 of the 1,292 unknowns (36%) are PE1:
expressed, detected, confirmed real — and still functionally untested. PE tiers are the
wrong instrument for this question.

## Computational findings so far

**Unknowns are smaller, more membrane-bound, almost never enzymes.**

| | n | median len | <100aa | transmembrane | catalytic activity |
|---|---|---|---|---|---|
| Experimentally characterized | 3,111 | 298 aa | 7.6% | 19.8% | 48.7% |
| No experimental evidence | 1,292 | 201 aa | 24.8% | 26.7% | 4.0% |
| "Dark matter" (no domain/family, all DBs) | 113 | 47 aa | 71.7% | 8.8% | 0.0% |

The 4.0% vs 48.7% catalytic gap is the clearest signal: the characterized proteome is
roughly half enzymes, and the unknown fraction is essentially enzyme-free. Whatever these
genes do, it is mostly not classical catalysis — consistent with regulation, transport,
stress response, and protein–protein interaction.

**The dark matter is largely the small proteome.** Of the 113 genes with no domain in any
database and no family assignment, 59 are under 50 aa, most carrying late locus tags
(b4700–b4850) — recently added short ORFs found by ribosome profiling. The shortest
entries (8–18 aa) should be treated as provisional annotations, not confirmed proteins.
That leaves **54 substantial dark proteins** (>=50 aa) — `data/dark_set_v2.tsv`.

**Guilt by association.** 374 unknown genes sit between two experimentally characterized
neighbours in the genome, with consecutive locus tags — candidate operon co-membership
and the cheapest source of testable hypotheses. See `data/operon_context_hypotheses.tsv`.

## The F plasmid

The F episome is not part of the reference proteome — MG1655 was cured of F — so none of
its genes appear anywhere in the 4,403. They are built as a separate set and counted apart.
This is where `yuaF`, `yubD`, `traA` and the rest of the `yua*`/`yub*` namespace live; the
chromosomal y-gene prefixes run `ya`–`yt` plus `yz` and never reach `yu`.

105 proteins, from the 105 CDS features of **AP001918** (the complete F sequence), joined to
UniProt by EMBL protein ID. Two UniProt entries — `finO` and `repA1` — have no CDS called on
this record: `finO` is interrupted by IS3 and `repA1` by the gamma-delta (Tn*1000*) insertion,
so NCBI annotates only the gene span. Both are kept, with the span and the reason recorded.
`finO` runs across the origin.

| level | what it means | n | % | median aa |
|---|---|---:|---:|---:|
| 1A | Function + process, direct experiment | 1 | 1.0% | 72 |
| 1B | Molecular function, direct experiment | 2 | 1.9% | 1756 |
| 1C | Process only, direct experiment | 2 | 1.9% | 717 |
| 1D | High-throughput evidence only | 0 | 0.0% | — |
| 2A | Homology-inferred function | 46 | 43.8% | 227 |
| 2B | Domain/family hit only | 34 | 32.4% | 145 |
| 3A | No domain, no family | 1 | 1.0% | 362 |
| 3B | Nothing at all | 19 | 18.1% | 104 |
| | **experimental evidence** | **5** | **4.8%** | |
| | **no experimental evidence** | **100** | **95.2%** | |

**Do not read that 95.2% as biology.** The chromosomal ladder takes its experimental GO codes
from the EcoCyc GAF, and EcoCyc curates MG1655, which carries no F. The plasmid is therefore
scored from UniProt-GOA — the same evidence codes and the same two aspects, but a different
curator with far less *E. coli* depth. `traA`, the F pilin, has been studied since the 1970s
and still lands in 2A, because UniProt-GOA holds no experimental GO term for it. The number
measures curation depth, not understanding. The five proteins that do clear the bar are
`ccdA`, `ccdB`, `traB`, `traD` and `traI`.

Built by `python3 -I scripts/build_fplasmid.py`, which also writes the sequences and the
locus map used by the table's neighbourhood view.

## Working up one gene from the bottom of the ladder: yabQ

Level 3A holds eight genes — no domain in any of the nine databases, no family,
nothing but a free-text note. `yabQ` (b0057, P39221, 52 aa) was picked from the four
whose note is a placeholder rather than a stated role. What it turned out to be:

**yabQ is the back half of a gene. The front half is yabP, the gene next to it.**

- `yabP` (b0056, 216 aa) and `yabQ` (b0057, 52 aa) are adjacent, same strand, and
  overlap by 4 nt: yabQ's GTG start sits inside yabP's TGA stop (`GTGA`).
- `yabP` residues 1–193 align at **100% identity** to residues 1–193 of a 261-aa
  *E. coli* protein; `yabQ` aligns at **98%** to that same protein's residues 222–261.
  Its last 23 residues (194–216) match nothing — they are an out-of-frame tail.
- Gene order either side is identical in both: `pdxA surA lptD djlA | here | rluA
  rapA polB araD araA`. In strains where this locus is one gene it is annotated
  **espY1**, a type III secretion effector, or "pentapeptide repeat-containing protein".
- Aligning the MG1655 locus (58,474–59,279) against an intact one gives 94.4%
  nucleotide identity and a **single-base deletion at chromosome position 59,053**,
  at the end of codon 193.
- Put that one base back and the locus reads as a continuous 268-aa ORF with no
  internal stop, ending in yabQ's exact 52 residues.

So yabP and yabQ are one frameshifted gene. The frameshift falls just before a
15-nt tandem repeat array — a pentapeptide repeat, **Pfam PF00805** in intact
relatives such as Q8XA11 (*E. coli* O157:H7, EspY). That array is why neither
fragment has a domain: the split leaves too little of the repeat in either piece
for any of the nine databases to call it.

This is not a K-12 curiosity. The identical 52-aa yabQ is annotated in **33,862
distinct assemblies**; the split form is the common one in *E. coli*, and intact
~260-aa versions sit in a minority of strains. K-12 has no functional T3SS, so
nothing here is under selection to stay intact.

The one experimental statement attached to yabQ — UniProt's "identified as a
multicopy suppressor of the slow growth phenotype of an rsgA (yjeQ) deletion
mutant", citing Campbell & Brown 2008 (PMID 18223068) — could not be checked.
PMC serves that article behind a bot challenge and Europe PMC has no full text
for it; a Europe PMC query confirms only that the string `yabQ` occurs somewhere
in the indexed text. The abstract names Era and IF2 as the suppressors, not yabQ.
Treat the claim as uninspected.

Reproduce the whole thing from the public records:
`python3 -I scripts/yabq_frameshift.py` (fetches both loci, aligns them, finds the
deletion, restores it). `python3 -I scripts/yddk_frameshift.py` does the same for yddK/yddJ. `scripts/sw_align.py` is the dependency-free
Smith-Waterman used for the protein alignments.

### Scanning for more of them

If yabP/yabQ is one gene written as two, how many others are? `split_orf_pairs.py`
narrows the proteome to pairs with that arrangement — adjacent, same strand, close
enough to be one gene:

| | n |
|---|---:|
| adjacent same-strand pairs, gap −120 to +100 nt, not characterised on both sides | 790 |
| of those, no experimental evidence on either side | 304 |
| of those, in the same reading frame | 194 |
| of those, carrying a UniProt truncation or pseudogene note | 91 |
| shortlisted and tested | 360 |

The first version of this filter required the two halves to be in different frames and
required no experimental evidence on either side. Both conditions were wrong, and both
were caught by running known splits through as controls. `ygeO`/`ygeN` is split by an
IS2H insertion that leaves the halves in the same frame, and a premature stop splits a
gene without shifting frame at all; 194 of the 790 pairs are same-frame. `yjjP`/`yjjB`
is a split ThrE-family transporter that is one protein in other organisms, and both
halves are 1C, so the evidence filter discarded it. Frame is now ranked on rather than
required, and a pair is dropped only when it is characterised on *both* sides.

The arrangement decides nothing on its own — a 4 bp `ATGA` overlap is normal between
genuinely separate genes in an operon. `split_orf_scan.py` runs the test that settled
yabQ: find a full-length relative, then ask whether both pieces map to non-overlapping
parts of it in the right order.

**20 of the 360 pass.** Of the rest, 133 have a relative of the right length but the
pieces do not tile it — they overlap the same region, or sit in the wrong order — and
207 have no relative long enough to be the unsplit gene. Operon neighbours like
`fliQ`/`fliR`, `ddpB`/`ddpA`, `ynfG`/`ynfH` and `flgC`/`flgD` are rejected as they
should be.

**Ten of the twenty hits are IS3-family transposases**: `insC1`–`insC6` with
`insD1`–`insD6`, and `insE2`–`insE5` with `insF2`–`insF5`. These are correct detections
of a frameshift that is not damage. IS2 and IS3 elements encode their transposase as
two overlapping reading frames and make the active enzyme by a programmed −1
ribosomal frameshift, so the single-ORF relatives the scan matches them to are the
fused transposase. They pass the test because the mechanism is real, not because the
genes are broken. They are also the reason the scan is worth trusting on the rest: a
test that could not find these would not find anything.

One hit is an artifact. `mdtG`+`msyB` matches a 725 aa protein from *Acrobeloides
nanus*, a nematode — two unrelated *E. coli* proteins, an MFS transporter and an acidic
protein, both at 98–100% identity to one animal-assembly entry, covering 67% of it.
That is bacterial sequence in a eukaryotic assembly, not a split gene.

The nine that remain:

| pair | aa | tier | intact relative | identity | span | gap between the aligned ends |
|---|---|---|---|---:|---:|---:|
| `yabP`+`yabQ` | 216+52 | 3B/3A | UPI000DF1C812, 263 aa | 88%/63% | 100% | 4 aa |
| `ypjC`+`ypjB` | 160+263 | 2B/2B | Q3YYK2_SHISS, 492 aa | 79%/86% | 100% | 73 aa |
| `yddK`+`yddJ` | 318+111 | 2B/3B | A7ZLR3_ECO24, 443 aa | 99%/99% | 100% | 15 aa |
| `yfaD`+`ypaA` | 299+61 | 2A/2B | UPI0006BD4C49, 346 aa | 54%/43% | 100% | 27 aa |
| `yjbL`+`yjbM` | 84+235 | 3B/2B | A7ZUR9_ECO24, 340 aa | 83%/88% | 100% | 9 aa |
| `yccF`+`yccS` | 148+717 | 2B/2B | UPI00052D8B44, 792 aa | 87%/73% | 100% | 1 aa |
| `yheT`+`yheU` | 340+72 | 2B/2B | A0A0H3IDV7_PECPM, 417 aa | 69%/74% | 97% | 16 aa |
| `nrfE`+`nrfF` | 552+127 | 2A/2A | UPI002577BF53, 787 aa | 72%/78% | 97% | 33 aa |
| `glvC`+`glvB` | 368+161 | 2A/2A | A7ZTN6_ECO24, 625 aa | 100%/100% | 86% | 9 aa |

Five carry a UniProt note that was written without reference to the neighbour, and in
two cases the two notes are the two ends of the same statement:

- `yddK` — "Missing about 125 C-terminal residues compared to orthologs."
- `yddJ` — "Could be the product of a pseudogene, it is missing about 320 N-terminal residues compared to orthologs."
- `ypjC` — "Missing about 300 C-terminal amino acids compared to orthologs."
- `ypaA` — "Could be the product of a pseudogene."
- `glvC` — "Is shorter than orthologs at the C-terminus by about 170 amino acids."

318 + 125 = 443 and 111 + 320 = 431, against a relative of 443. Neither record names
the other gene.

`nrfE`/`nrfF` and `glvC`/`glvB` are most likely ancestral splits rather than breakage:
the *nrf* operon works in K-12, and the two subunits correspond to one CcmF-like heme
lyase elsewhere. The test cannot tell a gene split in *E. coli* from a pair fused in
the relative, which is the same caution that applies to `yheT`/`yheU`.

### yddK + yddJ

`yddk_frameshift.py` runs the DNA test on the strongest new candidate, in the same
form as the yabQ script. b1471 (`yddK`, 318 aa) and b1470 (`yddJ`, 111 aa) sit head to
tail on the minus strand between `narU` and `yddL`, 38 nt apart; `yddJ` is already
flagged a pseudogene in the K-12 annotation. *E. coli* E24377A carries the locus as one
443 aa leucine-rich repeat protein.

```
MG1655 U00096.3:1544384-1545714 (-)  1331 nt
intact CP000800.1:1647821-1649152 (-)  1332 nt
Nucleotide identity across the locus: 1327/1332 (99.6%)
  one indel: 1 nt deleted in MG1655 at chromosome 1,544,763
That is codon 318 of yddK, which is 318 codons long.
Put that 1 nt back and the locus reads as one ORF of 443 aa with no internal stop.
yddJ's annotated 111 residues are the tail of that ORF: yes
```

One base, at `yddK`'s last codon, and the restored frame matches the intact protein
residue for residue.

Three limits on the result. The scan tested 360 of the 790 candidate pairs, ranked, not
all of them. The test needs an intact relative to exist, so a gene split in every
sequenced relative is invisible to it. And it only sees a split whose halves are both
annotated as genes: `ilvX`/`ilvG`, `ygeO`/`ygeN` and `yjjP`/`yjjB` all failed as controls
for that reason, either because the missing half was never called as a gene or because
the fused relative is too distant to share a UniRef50 cluster.

Three bugs the yabP/yabQ control caught, worth stating because each produced a
clean-looking run of nothing:

- the first version scored yabQ against *E. coli's own yabP* — UniRef lists members by
  UniProt ID (`YABP_ECOLI`) and the exclusion was by accession (`P39220`)
- UniRef's member listing carries sequences for UniProtKB members only, which in yabP's
  cluster is 1 of 105; every UniParc relative silently disappeared
- rate-limited requests were cached as empty results, which is indistinguishable from
  a real negative, and a cluster is served 500 members at a time with only the first
  page read, so in large clusters the longest relative could be missed entirely

yabP/yabQ is first in the shortlist for that reason: it has to pass before the rest of
the run means anything.

## Interactive table

Every per-gene result from this project is merged into one browsable table:

**<https://siddharthriyer.github.io/ecoli-evidence-table/>**

All 4,403 chromosomal genes, searchable and filterable by evidence tier, by what is actually
known, and by whether a structural search was run. A replicon switch beside the search box
brings in the 105 F plasmid proteins, on their own or alongside the chromosome; the default
view is the chromosome, so every count on the page matches the analysis above unless you
change it. Each gene opens a panel with its domains, GO
evidence codes, family assignment, Foldseek/AFDB50 results, and:

- **genome location** — start, end, strand and span on NC_000913.3
- **a neighbourhood map** — the four loci either side drawn to scale, forward strand above
  the axis and reverse below, coloured by knowledge verdict so a gene's context is visible
  at a glance; tRNA, rRNA, ncRNA and pseudogene neighbours are drawn in grey rather than
  skipped, and any protein-coding neighbour can be clicked to open it
- **the predicted structure** — the AlphaFold DB model fetched live and drawn with 3Dmol.js,
  coloured by per-residue confidence (pLDDT); the mean pLDDT shown is computed from the
  model's own B-factor column, not stored
- **the protein sequence**, numbered in blocks, with a copy-as-FASTA button

A "What the tiers mean" panel above the table defines all eight evidence levels, with counts
taken from the loaded data.

Coordinates cover 4,385 of the 4,403 chromosomal genes and all 105 on the plasmid; the other 18 (IS-element copies and a few genes
whose UniProt locus name has no current RefSeq equivalent) show "no current RefSeq locus"
rather than a guess. Sequences load on the first gene opened, not at page load.
Built from `docs/index.html` + `docs/genes.json` and served by GitHub Pages from
`/docs`; regenerate the data with `python3 -I scripts/build_table_data.py`.

## Files

- `data/ecoli_genes_annotated.tsv` — all 4,403 genes with evidence counts, tier, and
  `domain_dbs` (which databases hit); `tier_pfam_only` preserves the superseded tiering
- `data/dark_set_v2.tsv` — the corrected 54-protein dark set
- `data/ecoli_no_experimental_evidence.tsv` — the 1,292-gene list
- `data/operon_context_hypotheses.tsv` — 374 unknowns flanked by characterized genes
- `data/evidence_ladder.tsv` — every gene with its evidence level (1A–3B)
- `data/afdb50_summary.tsv` — AFDB50/Swiss-Prot/CATH50 search of the 30 no-PDB-hit proteins,
  with per-gene family breadth and call
- `afdb50/*.m8` — raw hits (gene, db, target, identity, coverage, E, taxon); not committed
- `data/genome_coords.tsv` — start, end, strand and biotype for all 4,651 loci of
  NC_000913.3, from the RefSeq annotation (GCF_000005845.2, ASM584v2), keyed by b-number
- `data/proteome.fasta` — the 4,403 sequences of UniProt reference proteome UP000000625
- `data/fplasmid_genes.tsv` — the 105 F plasmid proteins with the same columns plus their
  AP001918 coordinates, EMBL protein ID, and whether a CDS is called for them
- `data/fplasmid_coords.tsv` — all 111 F loci, ncRNAs and disrupted genes included
- `data/fplasmid.fasta` — the 105 F plasmid sequences
- `data/split_orf_pairs.json` — the shortlisted adjacent pairs, with the ranking numbers
- `data/split_orf_candidates.tsv` — the scan result, one row per pair tested
- `scripts/` — `build_list.py` (initial join), `rebuild.py` (stable-ID join, authoritative),
  `charac.py` (physicochemical profile), `neighbors.py` (operon context),
  `retier.py` (nine-database tiering), `foldseek_pipeline.sh` (PDB search),
  `afdb50_search.sh` + `afdb50_curate.py` (AFDB50 search), `evidence_ladder.py` (this table),
  `lit_crosscheck.py` (join against Tantoso et al. literature scores),
  `make_sankey.py` (figures/evidence_sankey.svg),
  `build_coords.py` (RefSeq GFF → genome coordinates),
  `build_fplasmid.py` (GenBank + UniProt → the F plasmid set, same ladder),
  `yabq_frameshift.py` and `yddk_frameshift.py` + `nt_align.py` (the two frameshifts,
  reproducible from the public records), `sw_align.py` (protein alignment),
  `split_orf_pairs.py` + `split_orf_scan.py` (the search for other split genes),
  `build_table_data.py` (merges everything into docs/*.json for the table)

Scripts expect `uniprot_ecoli_k12.tsv`, `ecoli.fasta`, `xref.tsv` and `ecocyc.gaf` in the
same directory; the `curl` commands that produce them are in this README's git history
or can be re-derived from the field lists at the top of each script.

## How wrong is the headline? (join audit)

Two genes were found mislabelled because EcoCyc's symbol differs from UniProt's — `cheA`
(filed as `CheA(L)`) and `dnaX` (`DnaX-tau`), neither carrying a BioCyc cross-reference, so
neither the stable-ID nor the exact-symbol join reached them. A normalised-symbol fallback
now catches both. Headline moved 1,292 -> **1,290** (29.3%, unchanged at 1 d.p.).

**That class of error is now closed.** Audited from the other direction: of **3,118 EcoCyc
objects carrying experimental F/P evidence, 3,117 reach a gene** by one of the three joins.
The single orphan is `MONOMER0-4539` ("IF2-beta'"), an alternative translational form of
IF-2; `infB` is already level 1A. No further genes are mis-tiered by name mismatches.

**A different error is much larger and is not fixable here.** The tiering asks "does GO hold
an experimental annotation in aspect F or P?", which is a proxy for "has this been
experimentally characterized". The proxy fails wherever GO curation lags the literature, and
it fails in one direction only — genes are pushed *into* the unknown set, never out.

Confirmed examples sitting in the 1,290 right now:

| gene | status in the literature |
|---|---|
| `flu` (Antigen 43) | crystal structure, autoaggregation and biofilm assays, ~50,000 copies/cell measured |
| `bglF` | β-glucoside PTS transporter; the *bgl* operon is a classic model of cryptic gene activation |
| `eptA` | phosphoethanolamine transferase; lipid A modification and polymyxin resistance |
| `lsrA` | autoinducer-2 import ATP-binding protein, *lsr* operon |
| `bcsB`/`bcsC`/`bcsG` | cellulose synthase machinery |

**399 of the 1,290** carry a confident, non-hedged UniProt protein name — named outright
rather than "putative"/"probable"/"uncharacterized". That is the pool of curation-lag
candidates. Not all are errors; many are named purely from family membership and have
genuinely never been studied in *E. coli*. But it bounds the problem:

> **The true uncharacterized fraction is between ~20% and 29.3%.**
> 29.3% is an upper bound, because this error only ever pushes genes the wrong way.

This also reconciles the remaining gap with EcoCyc 2024's 15.5%: EcoCyc's curators work from
their own richer internal evidence rather than the GO annotation file, so cases like `flu`
and `bglF` are resolved there and not here. The three published numbers (34.6%, 29.3%, 15.5%)
are measuring progressively more generous definitions of "characterized", not disagreeing
about the biology.

## Cross-check against literature coverage (Tantoso et al. 2023)

[Tantoso et al., *Biol Direct* 18:7](https://doi.org/10.1186/s13062-023-00362-0) mapped PubMed
onto the K-12 genome and scored every gene by "full publication equivalents" (FPE). They found
**at least 145 genes (137 protein-coding) with no dedicated article**. That number is larger
than our 47, and the two are measuring different things — so they are worth joining.
Reproduce with `scripts/lit_crosscheck.py` against their Supplementary File 1.

**Their literature score falls monotonically down our evidence ladder**, which neither method
was built to produce — they mined text, we mined annotation, and neither used the other's data:

| our level | n | median FPE | absent from their file |
|---|---|---|---|
| 1A function + process (expt) | 2,175 | 21.4 | 0.0% |
| 1B molecular function (expt) | 490 | 7.3 | 0.0% |
| 1C process only (expt) | 448 | 2.7 | 0.2% |
| 2A homology-inferred | 380 | 2.8 | 7.6% |
| 2B domain/family only | 797 | 0.7 | 9.3% |
| 3A no domain, no family | 8 | 2.1 | 12.5% |
| 3B nothing at all | 105 | 0.2 | **20.0%** |

"Absent" means the gene got no automated literature mapping at all — the pool their 176
manual checks were drawn from. **127 of our 4,403 genes are absent, and 125 of them (98%) sit
in our no-experimental-evidence set.** Two independent methods, same genes.

**Why 137 and 47 differ, and why both are right.** They are different kinds of ignorance:

- **137 = nobody has looked.** No dedicated paper. Many of these have a perfectly good domain
  assignment — they are simply unstudied.
- **47 = nobody has found anything.** No annotation of any kind, in any of nine databases,
  after filtering for size and ORF reality. Most *have* been looked at.

Only **10 of our 47** are also absent from their literature file (`arpB`, `b0309`, `renD`,
`yafU`, `ybbV`, `yddJ`, `ygeF`, `ygeN`, `ygeP`, `yjgW`). The other 37 carry real literature —
`mokB` FPE 3.0, `ymfR` 2.1, `yffP` 1.9 — mentions in genome-wide studies, never a dedicated
one. **Literature coverage and functional annotation are only partly coupled: a gene can be
written about repeatedly and still have no known function.**

*Caveat: gene sets differ (our 4,403 UniProt protein-coding vs their 4,273), so "absent" is a
close proxy for their zero-FPE set, not an exact reproduction of it.*

## Caveats

- GO experimental codes are a proxy. A gene can be well studied yet lack a curated
  experimental GO term, and `IPI` (physical interaction) is weaker evidence of function
  than `IDA`/`IMP`.
- The 29.3% figure depends on the universe. Pseudogenes and phantom genes are excluded
  here by UniProt's own curation; Ghatak counted 220 of them separately.
- Micro-ORF annotations below ~30 aa are unstable between releases.

## Next steps

1. ~~Foldseek vs PDB~~ — done, see `FOLDSEEK.md`. Yield on the corrected 54-protein set:
   **2 confident calls** (`ykgH`, `yhcE`), 31 with no hit at all.
2. ~~Search AFDB50 for the 31 no-hit proteins~~ — done, **negative**. No functional
   assignment survived curation for any of the 30 searchable proteins (`xtpA` has no
   AlphaFold model). See the AFDB50 section of `FOLDSEEK.md`.
3. **Stop searching structure databases.** AFDB50 is the most complete resource available and
   it came back empty; the reason is biological, not technical (see below).
4. `yfjW` (b2642) is now the best target in the set — a conserved, confidently folded,
   polytopic inner-membrane protein family spanning 14 genera with no assigned function
   anywhere and no prior experimental work.
5. **E6, operon-polarity control** — still outstanding, still the main threat to `ykgH`.
6. Score the operon-context hypotheses by actual operon calls rather than locus-tag
   adjacency.

## What the dark matter turned out to be

The AFDB50 search answered the project's original question, just not in the direction it was
pointed. Of the 30 proteins searched, 13 have homologues confined to Enterobacteriaceae and
13 have none outside their own 50%-identity cluster. Sorted by locus tag they fall into tight
blocks corresponding to the cryptic prophages **CP4-6, CPZ-55, CP4-57, CP4-44, DLP12 and
KpLE2**.

So *E. coli*'s remaining structural dark matter is largely **horizontally acquired phage
cargo**: narrowly distributed mobile-element genes that are unannotated because they have few
homologues, not because structural databases are incomplete. More structural search cannot
help them.

That is a real answer to "what's left in the y-ome?", and it is a deflationary one. The
enzymes were found because enzymes have assays; what remained was never a reservoir of
undiscovered core metabolism.

**Status of this claim: suggestive, not tested.** It rests on locus-tag clustering across 30
proteins, eyeballed. Prophage-region enrichment has *not* been tested against genome
background, and no p-value supports it. The decisive experiment is cheap and has not been run:
define the nine cryptic prophage intervals of K-12, then test enrichment for the 113 and for
the full 1,290. Compare [*Priestia megaterium*](https://pmc.ncbi.nlm.nih.gov/articles/PMC13224479/),
where prophage CDSs were 39.8% unknown-function against 23.5% elsewhere — that is the shape of
the number this would produce, measured properly, in a different organism.

Note also that "prophage cargo" does not mean functionless. [Wang et al. 2010](https://www.che.psu.edu/faculty/wood/group/publications/pdf/delta_9prophage_nat_comm2010.pdf)
deleted all nine cryptic prophages (166 kbp) from K-12 and found they contribute to quinolone
and beta-lactam resistance and to osmotic, oxidative and acid stress tolerance. Conditional
stress functions are exactly what standard lab conditions miss.
