#!/usr/bin/env python3
"""Every indel each caller reported in the 18 libraries of the caller comparison, in rCRS notation.

Sources (same MARK final alignments, primers hard-clipped):
  MARK         MARK v1.6.2 review call set (<lib>_trimmed_annotated_all.vcf: freebayes, QUAL > 20, depth >= 10): the indels listed in the sample report
  bcftools     calls/bcftools (rerun with indel calling on, run_indel_callers.sh)
  LoFreq       calls/lofreq (rerun with --call-indels), kept at allele fraction >= 5% (MARK's heteroplasmy minimum)
  HaplotypeCaller, Mutect2 (PASS), DeepVariant (PASS), Clair3 v2 (merge_output, PASS): caller comparison runs
  Mutserve: does not call indels.
Each indel is trimmed to its inserted/deleted bases and moved to the 3' end of its repeat (rCRS/forensic placement:
an extra C in 303-315 is 315.1C), then named: insertions <pos>.1X (<pos>.1C-<pos>.4C for four Cs), deletions
<pos>del or <a>-<b>del. Writes tables/indel_calls.csv (one row per caller x library x indel, with the allele
fraction where the caller gives one).
In the three C-tract regions (rCRS 303-315, 16180-16193, 568-573) callers write the same sequence in different ways
(MARK's caller splits one allele into a substitution and an insertion at the same position), so there each allele -
after joining a substitution and an insertion that one caller reports at the same position, and an insertion or
deletion with substitutions elsewhere in the tract when their fractions show that at least half of the reads carry
both (sum of the two fractions at least 1.5) - is applied to the rCRS
tract and named from the resulting sequence: 303-315 as C(n)TC(m) -> 309.xC/315.xC, 568-573 as C(n) -> 573.xC,
16180-16193 by its runs (e.g. A2C5TC4); a tract that comes out unchanged is not an indel.
"""
import glob, gzip, os, re
import pandas as pd
I = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
C = "/path/to/caller_comparison"
R = "/path/to/MARK_run"
L = "".join(l.strip() for l in open(f"{C}/ref/linearized_mtdna.fasta") if not l.startswith(">")).upper()
base = lambda p: L[p - 1]                                     # 1-based linear
rc = lambda lin: (lin + 8284) % 16569 or 16569
LIBS = {"1_2800M_S5": ("2800M", "Illumina"), "8_NIST_C_S7": ("NIST C", "Illumina"), "9_NIST_B_S4": ("NIST B", "Illumina"),
        **{f"DNA007-R{i}_S{s}": ("DNA 007", "Illumina") for i, s in ((1, 3), (2, 5), (3, 4))},
        **{f"minion2_sup2026_barcode0{i}": (s, "Nanopore") for i, s in
           [(1, "NIST C"), (2, "NIST C"), (3, "NIST C"), (4, "2800M"), (5, "2800M"), (6, "2800M"), (7, "NIST B"), (8, "NIST B"), (9, "NIST B")]},
        **{f"MTC_SUP2026_barcode{i}": ("DNA 007", "Nanopore") for i in (19, 20, 21)}}

def label(pos, ref, alt):
    """rCRS name of one VCF allele if it is a pure insertion or deletion, else None"""
    i = 0
    while i < min(len(ref), len(alt)) and ref[i] == alt[i]: i += 1
    j = 0
    while j < min(len(ref), len(alt)) - i and ref[-1 - j] == alt[-1 - j]: j += 1
    r, a = ref[i:len(ref) - j], alt[i:len(alt) - j]
    p = pos + i - 1                                          # last unchanged base before the event
    if r and not a:                                          # deletion of L[p+1 .. p+len]
        d = r
        while p + len(d) + 1 <= len(L) and base(p + len(d) + 1) == d[0]: d = d[1:] + d[0]; p += 1
        a0, b0 = rc(p + 1), rc(p + len(d))
        return f"{a0}del" if len(d) == 1 else f"{a0}–{b0}del"
    if a and not r:                                          # insertion after p
        s = a
        while p + 1 <= len(L) and base(p + 1) == s[0]: s = s[1:] + s[0]; p += 1
        q = rc(p)
        return f"{q}.1{s}" if len(s) == 1 else (f"{q}.1{s[0]}–{q}.{len(s)}{s[-1]}" if len(set(s)) == 1 else f"{q}.1{s}")
    return None

WIN = {"HV2": (8588, 8600), "573": (8853, 8858), "HV1": (16180 - 8284, 16193 - 8284)}   # linear, inclusive
def win_of(pos, ref):
    for k, (a, b) in WIN.items():
        if a - 1 <= pos <= b and pos + len(ref) - 1 >= a - 1: return k
def rle(s):
    out, i = [], 0
    while i < len(s):
        j = i
        while j < len(s) and s[j] == s[i]: j += 1
        out.append(s[i] + (str(j - i) if j - i > 1 else "")); i = j
    return "".join(out)
def name_tract(k, seq):
    ref = L[WIN[k][0] - 1:WIN[k][1]]
    if seq == ref: return None
    if k == "HV2":
        m = re.fullmatch(r"(C*)T(C*)", seq)
        if not m: return f"303–315 {rle(seq)}"
        n1, n2, out = len(m.group(1)), len(m.group(2)), []
        out += [f"309.1C–309.{n1-7}C" if n1 > 8 else "309.1C"] if n1 > 7 else ([f"{303+n1}–309del" if n1 < 6 else "309del"] if n1 < 7 else [])
        out += [f"315.1C–315.{n2-5}C" if n2 > 6 else "315.1C"] if n2 > 5 else ([f"{311+n2}–315del" if n2 < 4 else "315del"] if n2 < 5 else [])
        return " ".join(out)
    if k == "573":
        m = re.fullmatch(r"C+", seq)
        if not m: return f"568–573 {rle(seq)}"
        n = len(seq); return (f"573.1C–573.{n-6}C" if n > 7 else "573.1C") if n > 6 else (f"{568+n}–573del" if n < 5 else "573del")
    return f"16180–16193 {rle(seq)}"
def apply(k, edits):
    """the tract sequence after the edits (position, REF, ALT), which do not overlap"""
    a, b = WIN[k]; lo = min([a] + [p for p, _, _ in edits]); hi = max([b] + [p + len(r) - 1 for p, r, _ in edits])
    seq = L[lo - 1:hi]
    for pos, ref, alt in sorted(edits, reverse=True):
        o = pos - lo; seq = seq[:o] + alt + seq[o + len(ref):]
    # cut the flanks back off (they are unchanged)
    left, right = a - lo, hi - b
    return seq[left:len(seq) - right if right else None]

def af_of(info, fmt, k):
    """allele fraction of the k-th ALT where the record gives one"""
    for key in ("AF", "VAF", "HET_AF"):
        if key in fmt and fmt[key] not in (".", ""):
            v = fmt[key].split(","); return float(v[k]) if k < len(v) else None
    if "AD" in fmt and fmt["AD"] != ".":
        ad = [int(x) for x in fmt["AD"].split(",") if x != "."]
        return ad[k + 1] / sum(ad) if sum(ad) and k + 1 < len(ad) else None
    if "AO" in info and "DP" in info:
        return int(info["AO"].split(",")[k]) / max(int(info["DP"]), 1)
    if "AF" in info: return float(info["AF"].split(",")[k])
    return None

def read(path, caller, lib, pass_only):
    op = gzip.open if path.endswith(".gz") else open
    out = []
    for l in op(path, "rt"):
        if l.startswith("#"): continue
        c = l.rstrip("\n").split("\t")
        if pass_only and c[6] not in ("PASS", "."): continue
        info = dict(x.split("=", 1) if "=" in x else (x, "") for x in c[7].split(";"))
        fmt = dict(zip(c[8].split(":"), c[9].split(":"))) if len(c) > 9 else {}
        for k, alt in enumerate(c[4].split(",")):
            if alt in ("*", "<NON_REF>", "."): continue
            w = win_of(int(c[1]), c[3])
            if w:
                out.append(dict(caller=caller, library=lib, sample=LIBS[lib][0], platform=LIBS[lib][1], _w=w,
                                _pos=int(c[1]), _ref=c[3], _alt=alt, af=af_of(info, fmt, k)))
                continue
            lab = label(int(c[1]), c[3], alt)
            if lab: out.append(dict(caller=caller, library=lib, sample=LIBS[lib][0], platform=LIBS[lib][1],
                                    indel=lab, rcrs=int(re.match(r"\d+", lab).group()), af=af_of(info, fmt, k)))
    return tracts(out)

def tracts(recs):
    """join the parts of an allele that a caller writes as several records, then name tract alleles"""
    keep, w = [r for r in recs if "_w" not in r], [r for r in recs if "_w" in r]
    used = set()
    subs = [r for r in w if len(r["_ref"]) == len(r["_alt"])]
    for i, r in enumerate(w):
        if i in used: continue
        ref, alt = r["_ref"], r["_alt"]
        if len(ref) == 1 and len(alt) == 1:                  # substitution: look for an insertion at the same base
            for j, q in enumerate(w):
                if j != i and j not in used and q["_pos"] == r["_pos"] and len(q["_ref"]) == 1 and len(q["_alt"]) > 1:
                    alt = alt + q["_alt"][1:]; used.add(j); break
        used.add(i)
        if len(ref) == len(alt): continue                    # a substitution alone is not an indel
        edits = [(r["_pos"], ref, alt)]
        edits += [(q["_pos"], q["_ref"], q["_alt"]) for q in subs                       # at least half of the reads carry both
                  if q["_w"] == r["_w"] and (r["af"] or 0) + (q["af"] or 0) - 1 >= 0.5
                  and (q["_pos"] + len(q["_ref"]) <= r["_pos"] or q["_pos"] >= r["_pos"] + len(ref))]
        lab = name_tract(r["_w"], apply(r["_w"], edits))
        if lab:
            keep.append(dict(caller=r["caller"], library=r["library"], sample=r["sample"], platform=r["platform"],
                             indel=lab, rcrs=rc(WIN[r["_w"]][1]), af=r["af"]))
    return keep

rows = []
for lib in LIBS:
    mk = glob.glob(f"{R}/*/*/{lib}/{lib}_trimmed_annotated_all.vcf")
    rows += read(mk[0], "MARK", lib, False)
    rows += read(f"{I}/calls/bcftools/{lib}.vcf.gz", "bcftools", lib, False)
    rows += [r for r in read(f"{I}/calls/lofreq/{lib}.vcf.gz", "LoFreq", lib, True) if (r["af"] or 0) >= 0.05]
    rows += read(f"{C}/calls/full/gatk_hc/{lib}.vcf.gz", "HaplotypeCaller", lib, True)
    rows += read(f"{C}/calls/full/mutect2/{lib}.filtered.vcf.gz", "Mutect2", lib, True)
    rows += read(f"{C}/calls/full/deepvariant/{lib}.raw.vcf.gz", "DeepVariant", lib, True)
    rows += read(f"{C}/calls/full/clair3_v2/out_{lib}/merge_output.vcf.gz", "Clair3", lib, True)
d = pd.DataFrame(rows)
d = d.groupby(["caller", "library", "sample", "platform", "indel", "rcrs"], as_index=False).af.sum(min_count=1)
d.to_csv(f"{I}/tables/indel_calls.csv", index=False)
print(len(d), "calls")
