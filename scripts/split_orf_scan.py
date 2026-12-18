#!/usr/bin/env python3
"""Look for more genes like yabP/yabQ: one protein annotated as two.

The test is the one that settled yabQ. For a pair of adjacent same-strand genes
in different reading frames, find a full-length relative and ask whether the two
pieces map to non-overlapping parts of it, in the right order. Operon
neighbours do not; the halves of a split gene do.

Candidates come from scripts/split_orf_pairs.py. Needs network (UniProt REST).

Run from the project root:  python3 -I scripts/split_orf_scan.py
Writes data/split_orf_candidates.tsv.
"""
import json, os, sys, time, urllib.error, urllib.request, urllib.parse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sw_align import smith_waterman                      # noqa: E402

CAND = "data/split_orf_pairs.json"
OUT = "data/split_orf_candidates.tsv"
SEQS = json.load(open("docs/seqs.json"))
CACHE = {}

MIN_ID = 0.35        # identity over the aligned stretch
MIN_COV = 0.55       # fraction of the fragment that aligns
MAX_T = 1400         # skip targets longer than this, to bound the run
PAUSE = 0.4          # UniProt rate-limits; this run is not in a hurry
MAX_PAGES = 12       # 6,000 cluster members is enough to find the longest


LINK = [""]                                          # the last response's Link header


def get(url):
    """A failed fetch returns None and is never cached as an empty answer."""
    for attempt in range(5):
        try:
            time.sleep(PAUSE)
            with urllib.request.urlopen(url, timeout=90) as fh:
                LINK[0] = fh.headers.get("Link", "")
                return json.load(fh)
        except urllib.error.HTTPError as e:
            if e.code == 429:
                wait = int(e.headers.get("Retry-After") or 0) or 5 * (attempt + 1)
                print(f"    rate-limited, waiting {wait}s", file=sys.stderr)
                time.sleep(wait)
                continue
            print(f"    ! HTTP {e.code}", file=sys.stderr)
            return None
        except Exception as e:                           # noqa: BLE001
            if attempt == 4:
                print(f"    ! {e}", file=sys.stderr)
                return None
            time.sleep(3 * (attempt + 1))
    return None


def cluster_members(acc):
    """Members of the protein's UniRef50 cluster. Most are UniParc entries and
    the listing carries no sequence for those, so sequences are fetched on
    demand by fetch_seq()."""
    if acc in CACHE:
        return CACHE[acc]
    q = urllib.parse.quote(f"uniprot_id:{acc}")
    d = get(f"https://rest.uniprot.org/uniref/search?query={q}"
            f"&fields=id&format=json&size=10")
    cid = next((r["id"] for r in (d or {}).get("results", [])
                if r["id"].startswith("UniRef50_")), None)
    if not cid:
        return []                                        # do not cache a failure
    # a big cluster is served 500 at a time; the longest relative - the one
    # that matters here - can sit on any page, so follow them all
    url, out, pages = f"https://rest.uniprot.org/uniref/{cid}/members?size=500", [], 0
    while url and pages < MAX_PAGES:
        d = get(url)
        if d is None:
            return [] if not out else out
        out += [dict(id=m["memberId"], n=int(m["sequenceLength"]),
                     name=m.get("proteinName", ""),
                     accs=set(m.get("accessions") or []),
                     seq=(m.get("sequence") or {}).get("value", ""))
                for m in d.get("results", [])]
        pages += 1
        url = next((x.split(";")[0].strip(" <>") for x in LINK[0].split(",")
                    if 'rel="next"' in x), "")
    CACHE[acc] = out
    return out


SEQ_CACHE = {}


def text(url):
    for attempt in range(5):
        try:
            time.sleep(PAUSE)
            with urllib.request.urlopen(url, timeout=90) as fh:
                return fh.read().decode()
        except urllib.error.HTTPError as e:
            if e.code == 429:
                time.sleep(int(e.headers.get("Retry-After") or 0) or 5 * (attempt + 1))
                continue
            return None
        except Exception:                                # noqa: BLE001
            time.sleep(3 * (attempt + 1))
    return None


def fetch_seq(m):
    """The member's sequence: UniParc entries live at a different endpoint."""
    if m["seq"]:
        return m["seq"]
    if m["id"] in SEQ_CACHE:
        return SEQ_CACHE[m["id"]]
    if m["id"].startswith("UPI"):
        url = f"https://rest.uniprot.org/uniparc/{m['id']}.fasta"
    elif m["accs"]:
        url = f"https://rest.uniprot.org/uniprotkb/{sorted(m['accs'])[0]}.fasta"
    else:
        return ""
    t = text(url) or ""
    seq = "".join(l.strip() for l in t.split("\n")[1:])
    SEQ_CACHE[m["id"]] = seq
    return seq


def hit(q, t):
    """(identity, coverage, target start, target end) for the best local hit."""
    s, _, _, ts, te, A, M, _ = smith_waterman(q, t)
    n = len(A) or 1
    ident = sum(1 for c in M if c not in " +") / n
    cov = sum(1 for c in A if c != "-") / len(q)
    return ident, cov, ts, te, s


def test_pair(c):
    whole = c["lenA"] + c["lenB"]
    qa, qb = SEQS.get(c["accA"]), SEQS.get(c["accB"])
    if not qa or not qb:
        return None
    best = None
    for src in (c["accA"], c["accB"]):
        mine = {c["accA"], c["accB"]}
        members = [m for m in cluster_members(src)
                   if 0.75 * whole <= m["n"] <= 1.6 * whole and m["n"] <= MAX_T
                   and not (m["accs"] & mine)]           # never score against itself
        members.sort(key=lambda m: -m["n"])
        for m in members[:3]:
            mid, mlen, mname = m["id"], m["n"], m["name"]
            mseq = fetch_seq(m)
            if not mseq or mseq in (qa, qb):
                continue
            ia, ca, sa, ea, _ = hit(qa, mseq)
            ib, cb, sb, eb, _ = hit(qb, mseq)
            ok = (ia >= MIN_ID and ib >= MIN_ID and ca >= MIN_COV
                  and cb >= MIN_COV and ea < sb)
            cover = (eb - sa + 1) / mlen
            cand = dict(target=mid, tlen=mlen, tname=mname,
                        idA=ia, covA=ca, rngA=f"{sa}-{ea}",
                        idB=ib, covB=cb, rngB=f"{sb}-{eb}",
                        span=cover, split=ok)
            if ok and (best is None or not best["split"] or cover > best["span"]):
                best = cand
            elif best is None:
                best = cand
        if best and best["split"]:
            break
    return best


cands = json.load(open(CAND))
print(f"testing {len(cands)} pairs against full-length relatives\n")
rows, confirmed = [], 0
for i, c in enumerate(cands, 1):
    r = test_pair(c)
    tag = "-"
    if r:
        tag = "SPLIT" if r["split"] else "no"
        confirmed += bool(r["split"])
    print(f"[{i:>3}/{len(cands)}] {c['gA']+'+'+c['gB']:20} {tag:5}", end="")
    if r:
        print(f" {r['target']:22} {r['tlen']:>4}aa  "
              f"A {r['rngA']:>9} {100*r['idA']:>3.0f}%/{100*r['covA']:>3.0f}%  "
              f"B {r['rngB']:>9} {100*r['idB']:>3.0f}%/{100*r['covB']:>3.0f}%"
              f"  {r['tname'][:34]}")
    else:
        print("  no relative of the right length")
    rows.append({**c, **(r or {})})

with open(OUT, "w") as fh:
    cols = ["gA", "accA", "lenA", "lvA", "gB", "accB", "lenB", "lvB", "gap",
            "frame", "U", "into_A", "split", "target", "tlen", "tname",
            "idA", "covA", "rngA", "idB", "covB", "rngB", "span", "note"]
    fh.write("\t".join(cols) + "\n")
    for r in rows:
        fh.write("\t".join(str(r.get(k, "")).replace("\t", " ") for k in cols) + "\n")
print(f"\n{confirmed} of {len(cands)} pairs map to one protein -> {OUT}")
