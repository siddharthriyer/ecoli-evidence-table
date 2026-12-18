#!/usr/bin/env python3
"""Score the F plasmid proteome on the same evidence ladder as the chromosome.

The F episome is not part of UP000000625 (MG1655 is F-minus), so these 105
proteins never enter the chromosomal counts. They are built here as a separate,
flagged set.

One source differs and it matters: the chromosomal ladder reads experimental GO
codes from the EcoCyc GAF, which covers MG1655 only. EcoCyc has no F plasmid, so
F genes are scored from UniProt-GOA evidence codes instead. Same codes, same
aspects, different curator. Do not pool the two sets.
"""
import csv, json, re, sys, collections

D = "/private/tmp/claude-501/s/435587083624/scratchpad/fplasmid/"
GB = "/private/tmp/claude-501/s/435587083624/scratchpad/fplasmid_dl/AP001918.gb"
P = "/Users/abacus/Documents/Personal/ecoli-unknown-function/"
EMBL_ACC = "AP001918"

LOW = {"EXP", "IDA", "IMP", "IGI", "IEP", "IPI"}
HIGH = {"HTP", "HDA", "HEP", "HGI", "HMP"}
EXP = LOW | HIGH
DBS = ["Pfam", "InterPro", "SUPFAM", "Gene3D", "PROSITE",
       "PANTHER", "CDD", "SMART", "NCBIfam"]

# ---------------------------------------------------------------- GenBank ---
def parse_genbank(path):
    """Return (by_protein_id, loci). Coordinates are 1-based inclusive."""
    txt = open(path).read()
    feats, cur = [], None
    for line in txt.splitlines():
        if line.startswith("ORIGIN"):
            break
        m = re.match(r"^     (\S+)\s+(\S.*)$", line)
        if m:
            if cur:
                feats.append(cur)
            cur = {"type": m.group(1), "loc": m.group(2), "q": {}, "_k": None}
            continue
        if cur is None:
            continue
        if line.startswith(" " * 21):
            body = line[21:]
            q = re.match(r'^/(\w+)=?"?(.*?)"?$', body)
            if body.startswith("/") and q:
                cur["_k"] = q.group(1)
                cur["q"][q.group(1)] = q.group(2)
            elif cur["_k"]:
                cur["q"][cur["_k"]] += " " + body.strip().rstrip('"')
    if cur:
        feats.append(cur)

    def span(loc):
        """(start, end, strand). A feature written order(a..L, 1..b) wraps the
        circular origin, so start > end; the drawing code must expect that."""
        strand = "-" if loc.startswith("complement") else "+"
        segs = re.findall(r"<?(\d+)\.\.>?(\d+)", loc)
        if not segs:
            n = re.findall(r"\d+", loc)
            return (int(n[0]), int(n[0]), strand) if n else None
        if len(segs) > 1 and int(segs[0][0]) > int(segs[-1][1]):
            return (int(segs[0][0]), int(segs[-1][1]), strand)   # wraps origin
        lo = min(int(a) for a, _ in segs)
        hi = max(int(b) for _, b in segs)
        return (lo, hi, strand)

    by_pid, by_gene, loci, broke = {}, {}, [], {}
    for f in feats:
        s = span(f["loc"])
        if not s:
            continue
        if f["type"] == "CDS" and "protein_id" in f["q"]:
            by_pid[f["q"]["protein_id"]] = (f["q"].get("gene", ""), *s)
        if f["type"] in ("gene", "ncRNA"):
            g = f["q"].get("gene", "")
            kind = "ncRNA" if f["type"] == "ncRNA" else "protein_coding"
            if f["type"] == "gene" and g:
                by_gene[g] = (g, *s)
            loci.append((g, *s, kind))
        if f["type"] == "misc_feature" and f["q"].get("gene"):
            # NCBI records what broke a reading frame in the feature note
            m = re.search(r"(?:interrupted|inactivated) by ([^;\"]+)",
                          f["q"].get("note", ""))
            if m:
                broke[f["q"]["gene"]] = re.sub(r"\s+", " ", m.group(1)).strip()
    # a gene feature that encloses an ncRNA feature is the same locus: drop the
    # protein_coding duplicate so the neighbourhood map does not draw it twice
    rna = {(a, b) for _, a, b, _, k in loci if k == "ncRNA"}
    loci = [l for l in loci if l[4] == "ncRNA" or (l[1], l[2]) not in rna]
    return by_pid, by_gene, broke, sorted(loci, key=lambda l: l[1])


by_pid, by_gene, broke, loci = parse_genbank(GB)
print(f"GenBank {EMBL_ACC}: {len(by_pid)} CDS, {len(loci)} loci")

# ---------------------------------------------------------------- UniProt ---
entries = json.load(open(D + "fplasmid.json"))["results"]
print(f"UniProt: {len(entries)} entries")

rows = []
for e in entries:
    acc = e["primaryAccession"]
    genes = e.get("genes", [])
    prim = next((g["geneName"]["value"] for g in genes if g.get("geneName")), "")
    oln = next((s["value"] for g in genes for s in g.get("orderedLocusNames", [])), "")

    pd_ = e.get("proteinDescription", {})
    rec = pd_.get("recommendedName") or (pd_.get("submissionNames") or [{}])[0]
    name = (rec.get("fullName") or {}).get("value", "")
    ecs = [x["value"] for x in (rec.get("ecNumbers") or [])]
    if ecs:
        name += " (EC " + ") (EC ".join(ecs) + ")"

    comments = e.get("comments", [])
    has_func_text = any(c["commentType"] == "FUNCTION" for c in comments)
    sim = next((t["value"] for c in comments if c["commentType"] == "SIMILARITY"
                for t in c.get("texts", [])), "")
    catalytic = any(c["commentType"] == "CATALYTIC ACTIVITY" for c in comments)
    tm = any(f["type"] == "Transmembrane" for f in e.get("features", []))

    xr = collections.defaultdict(list)
    for x in e.get("uniProtKBCrossReferences", []):
        xr[x["database"]].append(x)

    pfam = ";".join(x["id"] for x in xr.get("Pfam", []))
    dbs_hit = [d for d in DBS if xr.get(d)]

    # GO: aspect comes from the GoTerm prefix, code from GoEvidenceType
    ev, n_go = set(), 0
    for x in xr.get("GO", []):
        n_go += 1
        p = {q["key"]: q["value"] for q in x.get("properties", [])}
        aspect = (p.get("GoTerm", "") or ":")[0]
        code = p.get("GoEvidenceType", "").split(":")[0]
        if code in EXP and aspect in ("F", "P"):
            ev.add((aspect, code))

    # EMBL protein_id on the F plasmid record -> genome coordinates
    pid = next((q["value"] for x in xr.get("EMBL", []) if x["id"] == EMBL_ACC
                for q in x.get("properties", []) if q["key"] == "ProteinId"), "")
    # Two F proteins — finO and repA1 — are present in the DNA but carry no CDS
    # feature: both are interrupted by the gamma-delta (Tn1000) insertion, so
    # NCBI annotates only the gene span. Fall back to that span and flag it.
    hit = by_pid.get(pid) or by_gene.get(prim)
    intact = pid in by_pid
    broken_by = "" if intact else broke.get(prim, "")
    gb_gene, start, end, strand = hit if hit else ("", 0, 0, "")

    rows.append(dict(
        acc=acc, gene=prim or oln or acc, b=oln, name=name,
        # UniProt JSON writes this as "4: Predicted"; the chromosomal table
        # carries the bare phrase, so strip the rank to keep the two the same
        pe=e.get("proteinExistence", "").split(": ", 1)[-1],
        length=e["sequence"]["length"],
        has_func_text=has_func_text, similarity=sim, pfam=pfam,
        tm=tm, catalytic=catalytic,
        n_exp=len(ev), n_go=n_go,
        exp_codes=",".join(sorted({c for _, c in ev})),
        domain_dbs=",".join(dbs_hit), n_domain_db=len(dbs_hit),
        pid=pid, broken_by=broken_by, ev=ev, gb_gene=gb_gene, start=start, end=end, strand=strand,
        intact=intact,
        seq=e["sequence"]["value"],
    ))

missing = [r["acc"] for r in rows if not r["start"]]
if missing:
    print(f"WARNING: no coordinates for {len(missing)}: {missing}")
broken = [r["gene"] for r in rows if not r["intact"]]
print("no CDS feature on this F record: "
      + ", ".join(f"{r['gene']} ({r['broken_by'] or 'reason not stated'})"
                   for r in rows if not r["intact"]))

# ------------------------------------------------------------------ tiers ---
def tier(r):
    if r["n_exp"]:
        return "0_experimental"
    has_dom = r["n_domain_db"] > 0
    has_fam = bool(r["similarity"])
    if not has_dom and not has_fam and not r["has_func_text"]:
        return "4_total_unknown"
    if not has_dom and not has_fam:
        return "3_no_domain_no_family"
    if not r["has_func_text"]:
        return "2_domain_only"
    return "1_homology_inferred"


def level(r):
    ev = r["ev"]
    if ev:
        F_low = any(a == "F" and c in LOW for a, c in ev)
        P_low = any(a == "P" and c in LOW for a, c in ev)
        if F_low and P_low:
            return "1A"
        if F_low:
            return "1B"
        if P_low:
            return "1C"
        if not any(c in LOW for a, c in ev):
            return "1D"
        return "1C"
    return {"1_homology_inferred": "2A", "2_domain_only": "2B",
            "3_no_domain_no_family": "3A", "4_total_unknown": "3B"}[r["tier"]]


LAB = {
    "1A": "Function + process, direct experiment",
    "1B": "Molecular function, direct experiment",
    "1C": "Process only, direct experiment",
    "1D": "High-throughput evidence only",
    "2A": "Homology-inferred function",
    "2B": "Domain/family hit only",
    "3A": "No domain, no family",
    "3B": "Nothing at all",
}
ORDER = ["1A", "1B", "1C", "1D", "2A", "2B", "3A", "3B"]

for r in rows:
    r["tier"] = tier(r)
    r["evidence_level"] = level(r)

cnt = collections.Counter(r["evidence_level"] for r in rows)
N = len(rows)
print(f"\n{'':4} {'level':42}{'n':>5}{'%':>8}")
print("-" * 60)
for k in ORDER:
    print(f"{k:4} {LAB[k]:42}{cnt[k]:5}{100*cnt[k]/N:7.1f}%")
exp_n = sum(cnt[k] for k in ("1A", "1B", "1C", "1D"))
print("-" * 60)
print(f"{'':4} {'experimental evidence':42}{exp_n:5}{100*exp_n/N:7.1f}%")
print(f"{'':4} {'no experimental evidence':42}{N-exp_n:5}{100*(N-exp_n)/N:7.1f}%")
print(f"{'':4} {'TOTAL F plasmid proteins':42}{N:5}")

# ------------------------------------------------------------------ write ---
COLS = ["acc", "gene", "b", "name", "pe", "length", "has_func_text",
        "similarity", "pfam", "tm", "catalytic", "n_exp", "n_go", "exp_codes",
        "tier", "domain_dbs", "n_domain_db", "evidence_level", "level_label",
        "gb_gene", "pid", "start", "end", "strand", "intact", "broken_by"]
with open(P + "data/fplasmid_genes.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t", extrasaction="ignore")
    w.writeheader()
    for r in sorted(rows, key=lambda r: r["start"]):
        r["level_label"] = LAB[r["evidence_level"]]
        w.writerow(r)

with open(P + "data/fplasmid_coords.tsv", "w", newline="") as fh:
    fh.write("name\tstart\tend\tstrand\tkind\n")
    cds_spans = {(a, b) for _, a, b, _ in by_pid.values()}
    for name, s, e2, st, kind in loci:
        if kind == "protein_coding" and (s, e2) not in cds_spans:
            kind = "disrupted"
        fh.write(f"{name}\t{s}\t{e2}\t{st}\t{kind}\n")

with open(P + "data/fplasmid.fasta", "w") as fh:
    for r in sorted(rows, key=lambda r: r["start"]):
        fh.write(f">sp|{r['acc']}|{r['gene']} {r['name']}\n")
        for i in range(0, len(r["seq"]), 60):
            fh.write(r["seq"][i:i + 60] + "\n")

print("\nwrote data/fplasmid_genes.tsv, data/fplasmid_coords.tsv, data/fplasmid.fasta")
