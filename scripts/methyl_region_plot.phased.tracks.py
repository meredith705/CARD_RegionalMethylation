#!/usr/bin/env python3
"""
methyl_region_plot.py - CpG methylation over reference OR non-reference (insertion)
regions, compared across samples, straight from modBAMs (MM/ML tags).

Every region is drawn on one locus axis made of three segments:

    left_flank | body | right_flank

  REF region  chr:start-end   body = the reference interval (x = ref_pos - start + 1)
  INS region  chr:anchor+len  body = the inserted sequence, which has NO reference
                              coordinates; it is read straight out of the reads:
                                 x <= 0        reference flank left of the insertion
                                 1 .. L        offset inside the inserted sequence
                                 L+1 ..        reference flank right of the insertion

Extraction runs in three layers:
  1. reference CpGs   - modified-base calls on aligned read bases -> ref_pos via CIGAR
  2. flanks           - the same, on each side of an insertion anchor, per allele
  3. insertion body   - calls on read bases inside the CIGAR 'I' span (optionally on
                        soft-clipped bases next to the anchor) -> offset in insertion

CpG sites are defined from the READ sequence (C followed by G; a call on the G of a
CpG is folded onto its C), so insertion CpGs work and no reference FASTA is needed.

Reads at an insertion locus are labelled INS (carry the insertion), REF (span the
anchor with no insertion) or UNK (partial / different-size insertion; tables only).

Inputs
  --bam NAME=PATH ...   indexed modBAMs (NAME optional), or --bam-list TSV (sample<TAB>bam)
  --regions FILE        BED-like TSV or VCF (see below); and/or
  --tracks NAME=PATH    BED / GTF / GFF3 annotation tracks under the profile (genes, CpG islands, ...)
  --split-haplotypes    group reads per sample by the BAM HP tag (H1 / H2 / unphased); PS recorded
  --region chr1:1000-2000   (1-based, inclusive)       --ins chr1:5000:320  (VCF POS, SVLEN)

Region TSV columns (header optional, '#' comments ok):
  chrom  start  [end]  [name]  [type]  [svlen]
  type = REF or INS (default INS if svlen>0 else REF).  Coordinates are BED-style
  0-based; for INS rows `start` is the 0-based reference base just BEFORE the
  insertion (= VCF POS - 1).  VCF input: SVTYPE=INS records (SVLEN or ALT length).

Outputs (in --outdir, prefix --prefix)
  calls.tsv.gz      one row per CpG call (region, sample, read, allele, segment, x, ref_pos, ...)
  reads.tsv.gz      one row per read overlapping each region (allele counts per sample)
  read_stats.tsv    per read x segment methylation
  summary.tsv       region x sample x allele x segment: reads, calls, % methylated, per-read median/IQR
  per_site.tsv      reference-anchored CpGs: n_calls / % methylated per sample & allele
  <region>.png/pdf  profile + coverage + per-read distributions (+ _reads heatmap)
"""
import argparse
import gzip
import os
import re
import sys
from dataclasses import dataclass, field

import numpy as np
import pandas as pd
import pysam
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

SEGMENTS = ["left_flank", "body", "right_flank"]
# categorical order: validated default palette, assigned in fixed order
PALETTE = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
INK, INK2, GRID, SHADE = "#191919", "#666666", "#e6e6e6", "#f0f0f0"
MIN_FRAG = 10  # smallest 'I' op considered part of a (possibly fragmented) insertion


# --------------------------------------------------------------------------- regions
@dataclass
class Region:
    name: str
    chrom: str
    kind: str      # "REF" | "INS"
    start: int     # REF: 0-based start; INS: 0-based anchor (ref base just before insertion)
    end: int       # REF: 0-based exclusive end; INS: anchor + 1
    svlen: int = 0  # INS only, 0 = unknown

    def label(self):
        if self.kind == "REF":
            return f"{self.chrom}:{self.start + 1:,}-{self.end:,}"
        return f"{self.chrom}:{self.start + 1:,} INS" + (f" {self.svlen} bp" if self.svlen else "")


def _safe(s):
    return re.sub(r"[^A-Za-z0-9_.+-]+", "_", s)


def parse_region_string(s):
    m = re.match(r"^([^:]+):([\d,]+)-([\d,]+)$", s.strip())
    if not m:
        sys.exit(f"bad --region '{s}' (want chr:start-end, 1-based inclusive)")
    st, en = int(m[2].replace(",", "")), int(m[3].replace(",", ""))
    return Region(f"{m[1]}_{st}_{en}", m[1], "REF", st - 1, en)


def parse_ins_string(s):
    p = s.strip().split(":")
    if len(p) not in (2, 3):
        sys.exit(f"bad --ins '{s}' (want chr:POS[:SVLEN], POS = 1-based base before insertion)")
    pos = int(p[1].replace(",", ""))
    ln = int(p[2]) if len(p) == 3 else 0
    return Region(f"{p[0]}_{pos}_INS" + (f"_{ln}" if ln else ""), p[0], "INS", pos - 1, pos, ln)


def _open(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def load_vcf(path):
    regs, skipped = [], 0
    with _open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            chrom, pos, vid, ref, alt = f[0], int(f[1]), f[2], f[3], f[4].split(",")[0]
            info = dict(kv.split("=", 1) if "=" in kv else (kv, True) for kv in f[7].split(";")) if len(f) > 7 else {}
            svtype = info.get("SVTYPE")
            symbolic = alt.startswith("<")
            if svtype == "INS" or (not symbolic and svtype is None and len(alt) > len(ref)):
                try:
                    ln = abs(int(str(info["SVLEN"]).split(",")[0])) if "SVLEN" in info else 0
                except ValueError:
                    ln = 0
                if not ln and not symbolic:
                    ln = len(alt) - len(ref)
                name = vid if vid not in (".", "") else f"{chrom}_{pos}_INS_{ln}"
                regs.append(Region(name, chrom, "INS", pos - 1, pos, ln))
            else:
                skipped += 1
    if skipped:
        print(f"[regions] {path}: skipped {skipped} non-insertion VCF records", file=sys.stderr)
    return regs


def load_table(path):
    alias = {"chrom": "chrom", "chr": "chrom", "contig": "chrom", "#chrom": "chrom",
             "start": "start", "pos": "start", "position": "start", "end": "end",
             "name": "name", "id": "name", "type": "type", "kind": "type", "svtype": "type",
             "svlen": "svlen", "len": "svlen", "length": "svlen"}
    cols = ["chrom", "start", "end", "name", "type", "svlen"]
    out, first = [], True
    with _open(path) as fh:
        for l in fh:
            l = l.rstrip("\n")
            if not l.strip():
                continue
            f = l.split("\t") if "\t" in l else l.split()
            is_header = len(f) < 2 or not re.fullmatch(r"\d+", f[1].replace(",", ""))
            if first and is_header:                      # header line (with or without '#')
                cols = [alias.get(c.lower(), c.lower()) for c in f]
                first = False
                continue
            first = False
            if l.startswith("#"):
                continue
            out.append(dict(zip(cols, f)))
    regs = []
    for d in out:
        chrom, start = d["chrom"], int(d["start"].replace(",", ""))
        end = int(d["end"]) if d.get("end", "") not in ("", ".", None) else start + 1
        svlen = int(float(d["svlen"])) if d.get("svlen", "") not in ("", ".", None) else 0
        svlen = abs(svlen)
        typ = (d.get("type") or "").upper()
        typ = "INS" if typ.startswith("INS") else ("REF" if typ in ("REF", "REGION", "BED") else ("INS" if svlen > 0 else "REF"))
        name = d.get("name") if d.get("name") not in (None, "", ".") else None
        if typ == "INS":
            regs.append(Region(name or f"{chrom}_{start + 1}_INS" + (f"_{svlen}" if svlen else ""),
                               chrom, "INS", start, start + 1, svlen))
        else:
            if end <= start:
                sys.exit(f"{path}: region {chrom}:{start} has end <= start")
            regs.append(Region(name or f"{chrom}_{start + 1}_{end}", chrom, "REF", start, end))
    return regs


def load_regions(args):
    regs = []
    for p in args.regions or []:
        regs += load_vcf(p) if re.search(r"\.vcf(\.gz)?$", p, re.I) else load_table(p)
    regs += [parse_region_string(s) for s in args.region or []]
    regs += [parse_ins_string(s) for s in args.ins or []]
    if not regs:
        sys.exit("no regions given (--regions / --region / --ins)")
    seen = {}
    for r in regs:  # unique, filesystem-safe names
        r.name = _safe(r.name)
        seen[r.name] = seen.get(r.name, 0) + 1
        if seen[r.name] > 1:
            r.name += f"_{seen[r.name]}"
    return regs


def load_bams(args):
    bams = []
    for tok in args.bam or []:
        name, path = tok.split("=", 1) if "=" in tok else (None, tok)
        bams.append((name or re.sub(r"\.(cram|bam)$", "", os.path.basename(path)), path))
    if args.bam_list:
        with open(args.bam_list) as fh:
            for l in fh:
                f = l.rstrip("\n").split("\t")
                if len(f) >= 2 and not l.startswith("#") and f[0].lower() != "sample":
                    bams.append((f[0], f[1]))
    if not bams:
        sys.exit("no BAMs given (--bam / --bam-list)")
    names = [b[0] for b in bams]
    if len(set(names)) != len(names):
        sys.exit("duplicate sample names: " + ", ".join(names))
    return bams


# ------------------------------------------------------------------- read extraction
@dataclass
class ReadRec:
    sample: str
    name: str
    allele: str                 # INS | REF | UNK
    rstrand: str
    mapq: int
    left_anchor: int = -1       # ref anchor left of body (own anchor for INS reads)
    right_anchor: int = -1
    q0: int = 0                 # insertion span in query coords [q0, q1)
    q1: int = 0
    span_len: int = 0
    ins_bases: int = 0          # sum of I-op lengths in span (for size check)
    clip: str = ""              # '' | 'L' | 'R' : insertion read through soft clip
    clip_len: int = 0
    q_junc: int = 0
    sites: list = field(default_factory=list)   # (q, ref_pos, op, strand, prob)
    hp: int = 0                 # haplotype from --phase-tag (0 = unphased)
    ps: int = -1                # phase set from --ps-tag (-1 = none)


def cigar_arrays(read):
    n = read.query_length
    ref_of_q = np.full(n, -1, dtype=np.int64)
    op_of_q = np.zeros(n, dtype=np.int8)   # 0 aligned, 1 insertion, 4 soft clip
    ins_ops = []                           # (q_start, length, anchor_ref)
    q, r = 0, read.reference_start
    for op, l in read.cigartuples:
        if op in (0, 7, 8):
            ref_of_q[q:q + l] = np.arange(r, r + l)
            q += l
            r += l
        elif op == 1:
            op_of_q[q:q + l] = 1
            ins_ops.append((q, l, r - 1))
            q += l
        elif op == 4:
            op_of_q[q:q + l] = 4
            q += l
        elif op in (2, 3):
            r += l
    return ref_of_q, op_of_q, ins_ops


def cpg_calls(read, mod_code):
    """[(site_q, strand, prob)] with site_q = query index of the CpG's C (stored orientation)."""
    seq = read.query_sequence
    n = len(seq)
    want = {mod_code, {"m": "27551", "h": "76792"}.get(mod_code, mod_code)}
    out = []
    for (_base, _strand, code), calls in read.modified_bases.items():
        if str(code) not in want:
            continue
        for q, qual in calls:
            if qual < 0:
                continue
            b = seq[q]
            if b == "C" and q + 1 < n and seq[q + 1] == "G":
                out.append((q, "+", (qual + 0.5) / 256.0))
            elif b == "G" and q > 0 and seq[q - 1] == "C":
                out.append((q - 1, "-", (qual + 0.5) / 256.0))
    return out


def classify_ins_read(read, region, ref_of_q, op_of_q, ins_ops, args, rec):
    P0, L = region.start, region.svlen
    cand = [o for o in ins_ops if abs(o[2] - P0) <= args.pos_tol and o[1] >= MIN_FRAG]
    total = sum(o[1] for o in cand)
    if cand and total >= args.min_ins_len:
        if L and abs(total - L) > args.size_tol * L:
            rec.allele = "UNK"          # an insertion, but not this one
            return
        rec.allele = "INS"
        rec.q0, rec.q1 = cand[0][0], cand[-1][0] + cand[-1][1]
        rec.span_len, rec.ins_bases = rec.q1 - rec.q0, total
        rec.left_anchor, rec.right_anchor = cand[0][2], cand[-1][2]
        return
    if args.use_softclips:
        ct = read.cigartuples
        clip_min = max(args.min_ins_len, 0.5 * L if L else 0)
        if ct[-1][0] == 4 and ct[-1][1] >= clip_min and abs(read.reference_end - 1 - P0) <= args.pos_tol:
            rec.allele, rec.clip, rec.clip_len = "INS", "R", ct[-1][1]
            rec.q_junc = read.query_length - ct[-1][1] - 1
            rec.left_anchor = rec.right_anchor = read.reference_end - 1
            return
        if ct[0][0] == 4 and ct[0][1] >= clip_min and abs(read.reference_start - (P0 + 1)) <= args.pos_tol:
            rec.allele, rec.clip, rec.clip_len = "INS", "L", ct[0][1]
            rec.q_junc = ct[0][1]
            rec.left_anchor = rec.right_anchor = read.reference_start - 1
            return
    spans = read.reference_start <= P0 - args.pos_tol and read.reference_end > P0 + args.pos_tol
    rec.allele = "REF" if spans else "UNK"
    rec.left_anchor = rec.right_anchor = P0


def extract_region(region, handles, args, stats):
    """Phase 1: fetch reads, classify allele, keep candidate CpG sites."""
    flank = args.flank
    if region.kind == "REF":
        lo, hi = region.start - flank, region.end + flank
    else:
        lo, hi = region.start - flank - args.pos_tol, region.start + 1 + flank + args.pos_tol
    lo = max(lo, 0)
    recs = []
    for sample, af in handles.items():
        if region.chrom not in af.references:
            print(f"[warn] {sample}: contig {region.chrom} not in BAM; skipped", file=sys.stderr)
            continue
        for read in af.fetch(region.chrom, lo, hi):
            if read.is_unmapped or read.is_qcfail or read.is_duplicate or read.cigartuples is None:
                continue
            if (read.is_secondary or read.is_supplementary) and not args.include_secondary:
                continue
            if read.mapping_quality < args.min_mapq or not read.query_sequence:
                continue
            stats[sample]["reads"] += 1
            rec = ReadRec(sample, read.query_name, "REF", "-" if read.is_reverse else "+", read.mapping_quality)
            if read.has_tag(args.phase_tag):
                try:
                    rec.hp = int(read.get_tag(args.phase_tag))
                except (TypeError, ValueError):
                    rec.hp = 0
                if rec.hp > 0 and read.has_tag(args.ps_tag):
                    try:
                        rec.ps = int(read.get_tag(args.ps_tag))
                    except (TypeError, ValueError):
                        pass
            if rec.hp == 0 and args.drop_unphased:
                continue
            ref_of_q, op_of_q, ins_ops = cigar_arrays(read)
            if region.kind == "INS":
                classify_ins_read(read, region, ref_of_q, op_of_q, ins_ops, args, rec)
            sites = cpg_calls(read, args.mod_code)
            if not read.has_tag("MM") and not read.has_tag("Mm"):
                stats[sample]["no_mm"] += 1
            for q, st, prob in sites:
                r, op = int(ref_of_q[q]), int(op_of_q[q])
                in_span = rec.q1 > rec.q0 and rec.q0 <= q < rec.q1
                if in_span or (op == 0 and lo <= r < hi) or (rec.clip and op == 4):
                    rec.sites.append((q, r, op, st, prob))
            recs.append(rec)
    return recs


def infer_L(region, recs):
    if region.kind == "REF":
        return region.end - region.start
    if region.svlen:
        return region.svlen
    spans = [r.span_len for r in recs if r.allele == "INS" and r.span_len]
    if spans:
        return int(np.median(spans))
    clips = [r.clip_len for r in recs if r.allele == "INS" and r.clip]
    return int(max(clips)) if clips else 100   # no INS reads at all: arbitrary axis length


def place_sites(rec, region, L, args):
    """Phase 2: map each kept site onto the locus axis."""
    rows = []
    P0, flank = region.start, args.flank
    for q, r, op, st, prob in rec.sites:
        ref_pos = r
        if region.kind == "REF":
            if op != 0:
                continue
            x = r - region.start + 1
            seg = "left_flank" if r < region.start else ("body" if r < region.end else "right_flank")
        elif rec.q1 > rec.q0 and rec.q0 <= q < rec.q1:
            o = q - rec.q0 + 1
            x = o * L / rec.span_len if args.ins_axis == "scaled" else float(o)
            seg, ref_pos = "body", -1
        elif rec.clip and op == 4:
            x = float(q - rec.q_junc) if rec.clip == "R" else float(L - (rec.q_junc - q) + 1)
            seg = "left_flank" if x <= 0 else ("body" if x <= L else "right_flank")
            ref_pos = -1
        elif op == 0:
            if r <= rec.left_anchor:
                x, seg = float(r - rec.left_anchor), "left_flank"
            elif r > rec.right_anchor:
                x, seg = float(L + r - rec.right_anchor), "right_flank"
            else:
                continue
        else:
            continue
        B = L
        if x <= -flank or x > B + flank:
            continue
        rows.append((region.name, rec.sample, rec.name, rec.rstrand, rec.allele, seg, x,
                     ref_pos if ref_pos >= 0 else np.nan, st if args.strand_mode == "separate" else ".",
                     prob, int(prob >= args.mod_threshold), rec.hp, group_label(rec.sample, rec.hp, args)))
    return rows


def group_label(sample, hp, args):
    if not args.split_haplotypes:
        return sample
    return f"{sample} H{hp}" if hp > 0 else f"{sample} unphased"


def _mix(hex_, t, target):
    """move a colour a fraction t of the way to `target` (0 = black, 255 = white)"""
    rgb = [int(hex_[i:i + 2], 16) for i in (1, 3, 5)]
    return "#%02x%02x%02x" % tuple(int(round(c + (target - c) * t)) for c in rgb)


def group_color(g, args):
    """hue = sample; haplotype = lightness: H1 base, H2 dark shade, unphased pale tint"""
    si, hp = args.group_meta.get(g, (len(args.group_meta), None))
    base = PALETTE[si % len(PALETTE)]
    if hp is None or hp == 1:
        return base
    return _mix(base, 0.55, 255) if hp == 0 else _mix(base, 0.55, 0)


def group_marker(g, args):
    hp = args.group_meta.get(g, (0, None))[1]
    return {None: "o", 1: "o", 2: "s", 0: "^"}.get(hp, "D")


CALL_COLS = ["region", "sample", "read", "read_strand", "allele", "segment", "x", "ref_pos",
             "cpg_strand", "prob", "meth", "hp", "group"]


# -------------------------------------------------------------------------- summaries
def read_stats(calls, min_cpgs):
    if calls.empty:
        return pd.DataFrame(columns=["region", "group", "sample", "hp", "read", "allele", "segment", "n_cpg", "n_meth", "frac", "ok"])
    g = (calls.groupby(["region", "group", "sample", "hp", "read", "allele", "segment"], observed=True)
         .agg(n_cpg=("meth", "size"), n_meth=("meth", "sum")).reset_index())
    g["frac"] = g.n_meth / g.n_cpg
    g["ok"] = g.n_cpg >= min_cpgs
    return g


def summarize(calls, rstats, reads):
    keys = ["region", "group", "sample", "hp", "allele", "segment"]
    if calls.empty:
        return pd.DataFrame()
    pooled = calls.groupby(keys, observed=True).agg(n_calls=("meth", "size"), n_meth=("meth", "sum"),
                                                    n_reads=("read", "nunique")).reset_index()
    pooled["pct_meth"] = 100 * pooled.n_meth / pooled.n_calls
    ok = rstats[rstats.ok]
    pr = ok.groupby(keys, observed=True).frac.agg(
        reads_ok="size", median_read_pct=lambda s: 100 * s.median(),
        q25_read_pct=lambda s: 100 * s.quantile(.25), q75_read_pct=lambda s: 100 * s.quantile(.75)).reset_index()
    out = pooled.merge(pr, on=keys, how="left")
    return out.drop(columns=["n_meth"])


def per_site(calls):
    c = calls[calls.ref_pos.notna()]
    if c.empty:
        return pd.DataFrame()
    g = (c.groupby(["region", "group", "sample", "hp", "allele", "ref_pos", "cpg_strand"], observed=True)
         .agg(n_calls=("meth", "size"), n_meth=("meth", "sum")).reset_index())
    g["pct_meth"] = 100 * g.n_meth / g.n_calls
    g["ref_pos"] = g.ref_pos.astype(int) + 1   # report 1-based
    return g


# ------------------------------------------------------------------------------ tracks
@dataclass
class Feat:
    key: str
    start: int           # 0-based, half-open span
    end: int
    name: str = ""
    strand: str = "."
    blocks: list = field(default_factory=list)   # exons / BED12 blocks (absolute coords)
    thick: tuple = None                          # CDS / thick span


def chrom_key(c):
    return c[3:] if c.lower().startswith("chr") else c     # chr1 == 1


def _hit(windows, key, s, e):
    return any(e > lo and s < hi for lo, hi in windows.get(key, ()))


def region_window(region, flank):
    if region.kind == "REF":
        return region.start - flank, region.end + flank
    return region.start - flank, region.start + 1 + flank


def load_bed(path, windows):
    feats = []
    with _open(path) as fh:
        for l in fh:
            if not l.strip() or l.startswith(("#", "track", "browser")):
                continue
            f = l.rstrip("\n").split("\t") if "\t" in l else l.split()
            try:
                s_, e_ = int(f[1]), int(f[2])
            except (ValueError, IndexError):
                continue
            key = chrom_key(f[0])
            if not _hit(windows, key, s_, e_):
                continue
            name = f[3] if len(f) > 3 and f[3] != "." else ""
            strand = f[5] if len(f) > 5 and f[5] in ("+", "-") else "."
            blocks, thick = [], None
            if len(f) >= 12:
                try:
                    sizes = [int(x) for x in f[10].strip(",").split(",")]
                    starts = [int(x) for x in f[11].strip(",").split(",")]
                    blocks = [(s_ + a, s_ + a + b) for a, b in zip(starts, sizes)]
                    ts, te = int(f[6]), int(f[7])
                    thick = (ts, te) if te > ts else None
                except ValueError:
                    blocks = []
            feats.append(Feat(key, s_, e_, name, strand, blocks, thick))
    return feats


def _attrs(txt):
    return {m[1]: m[2] for m in re.finditer(r'\s*([^=;\s]+)\s*[= ]\s*"?([^";]*)"?\s*(?:;|$)', txt)}


def _merge(iv):
    out = []
    for a, b in sorted(iv):
        if out and a <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], b))
        else:
            out.append((a, b))
    return out


TX_TYPES = {"transcript", "mrna", "ncrna", "lnc_rna", "mirna", "rrna", "trna", "snrna", "snorna", "pseudogenic_transcript"}


def load_gff(path, windows, collapse):
    """GTF/GFF3 -> one Feat per transcript (exons as blocks, CDS as thick), or per gene with --collapse-genes."""
    tx, genes = {}, []
    with _open(path) as fh:
        for l in fh:
            if l.startswith("#") or not l.strip():
                continue
            f = l.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            ft, key = f[2], chrom_key(f[0])
            ftl = ft.lower()
            if ftl not in ("exon", "cds", "gene") and ftl not in TX_TYPES:
                continue
            s0, e0, a = int(f[3]) - 1, int(f[4]), _attrs(f[8])
            nm = a.get("gene_name") or a.get("Name") or a.get("gene") or ""
            if ftl == "gene":
                genes.append(Feat(key, s0, e0, nm or a.get("gene_id") or a.get("ID", ""), f[6] if f[6] in "+-" else "."))
                continue
            tid = a.get("transcript_id") or (a.get("ID") if ftl in TX_TYPES else a.get("Parent", "").split(",")[0])
            if not tid:
                continue
            t = tx.setdefault(tid, dict(key=key, strand=f[6] if f[6] in ("+", "-") else ".", ex=[], cds=[], name="",
                                        gene=""))
            t["name"] = t["name"] or nm
            t["gene"] = t["gene"] or a.get("gene_id") or (a.get("Parent", "") if ftl in TX_TYPES else "")
            if ftl == "exon":
                t["ex"].append((s0, e0))
            elif ftl == "cds":
                t["cds"].append((s0, e0))
    feats = []
    for tid, t in tx.items():
        ex = _merge(t["ex"] or t["cds"])
        if not ex:
            continue
        thick = (min(a for a, _ in t["cds"]), max(b for _, b in t["cds"])) if t["cds"] else None
        feats.append((t["gene"] or tid, Feat(t["key"], ex[0][0], ex[-1][1], t["name"] or tid, t["strand"], ex, thick)))
    if collapse:
        by = {}
        for g, f in feats:
            by.setdefault(g, []).append(f)
        merged = []
        for g, fl in by.items():
            ex = _merge([b for f in fl for b in f.blocks])
            th = [f.thick for f in fl if f.thick]
            merged.append(Feat(fl[0].key, ex[0][0], ex[-1][1], fl[0].name, fl[0].strand, ex,
                               (min(a for a, _ in th), max(b for _, b in th)) if th else None))
        feats = [(None, f) for f in merged]
    out = [f for _, f in feats if _hit(windows, f.key, f.start, f.end)]
    if not out:   # gene-only annotation files
        out = [g for g in genes if _hit(windows, g.key, g.start, g.end)]
    return out


def load_tracks(args, regions):
    windows = {}
    for r in regions:
        lo, hi = region_window(r, args.flank)
        windows.setdefault(chrom_key(r.chrom), []).append((lo, hi))
    tracks = []
    for tok in args.tracks or []:
        name, path = tok.split("=", 1) if "=" in tok else (None, tok)
        stem = re.sub(r"\.(gz|bed|gtf|gff3?|narrowPeak)$", "", os.path.basename(path), flags=re.I)
        stem = re.sub(r"\.(bed|gtf|gff3?)$", "", stem, flags=re.I)
        feats = (load_gff(path, windows, args.collapse_genes) if re.search(r"\.(gtf|gff3?)(\.gz)?$", path, re.I)
                 else load_bed(path, windows))
        print(f"[track] {name or stem}: {len(feats)} features near the regions", file=sys.stderr)
        tracks.append((name or stem, feats))
    return tracks


def make_xf(region, L):
    """genomic boundary coordinate -> locus-axis x (the insertion is a gap of width L at the anchor)"""
    if region.kind == "REF":
        return lambda p: p - region.start
    b = region.start + 1
    return lambda p: (p - b) if p <= b else L + (p - b)


def layout_track(feats, xf, xlo, xhi, args):
    span = xhi - xlo
    items = sorted(((xf(f.start), xf(f.end), f) for f in feats if xf(f.end) >= xlo and xf(f.start) <= xhi),
                   key=lambda t: t[0])
    lane_end, placed, dropped = [], [], 0
    for x0, x1, f in items:
        right = max(x1, max(x0, xlo) + len(f.name) * span / 110.0) + span * 0.01
        for k, e in enumerate(lane_end):
            if x0 > e:
                lane_end[k] = right
                break
        else:
            k = len(lane_end)
            lane_end.append(right)
        if k >= args.max_lanes:
            dropped += 1
            continue
        placed.append((k, x0, x1, f))
    return placed, max(1, min(len(lane_end), args.max_lanes)), dropped


def draw_track(ax, placed, nl, dropped, name, xf, xlo, xhi, color):
    span = xhi - xlo
    for k, x0, x1, f in placed:
        y = -k
        ax.plot([x0, x1], [y, y], color=color, lw=1.0, zorder=2, solid_capstyle="butt")
        if f.strand in ("+", "-") and x1 - x0 > span / 25:
            xs = np.arange(max(x0, xlo) + span / 60, min(x1, xhi), span / 40)
            ax.plot(xs, np.full(len(xs), y), ls="none", marker=">" if f.strand == "+" else "<", ms=2.6,
                    color=color, zorder=2.5)
        blocks = f.blocks or [(f.start, f.end)]
        for bs_, be_ in blocks:
            ax.add_patch(Rectangle((xf(bs_), y - .16), xf(be_) - xf(bs_), .32, color=color, lw=0, zorder=3))
            if f.thick:
                ts, te = max(bs_, f.thick[0]), min(be_, f.thick[1])
                if te > ts:
                    ax.add_patch(Rectangle((xf(ts), y - .3), xf(te) - xf(ts), .6, color=color, lw=0, zorder=3))
        if f.name:
            ax.text(max(x0, xlo) + span * .003, y + .36, f.name, fontsize=6.5, ha="left", va="bottom", color=INK2)
    if dropped:
        ax.text(xhi, -(nl - 1) - .55, f"+{dropped} more (see --max-lanes)", ha="right", va="center", fontsize=6.5,
                color=INK2)
    if not placed:
        ax.text((xlo + xhi) / 2, 0, "no features", ha="center", va="center", fontsize=7, color="#999999")
    ax.set_ylim(-(nl - 1) - .75, 1.05)
    ax.set_yticks([])
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    ax.spines["bottom"].set_color("#999999")
    ax.tick_params(colors=INK2, labelsize=8)
    ax.set_ylabel(name, rotation=0, ha="right", va="center", fontsize=8, color=INK, labelpad=6)


# ------------------------------------------------------------------------------ plots
def wilson(k, n, z=1.96):
    n = np.asarray(n, float)
    k = np.asarray(k, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        p = k / n
        d = 1 + z * z / n
        c = (p + z * z / (2 * n)) / d
        h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return 100 * p, 100 * (c - h), 100 * (c + h)


def make_edges(B, flank, bin_size):
    nl = max(1, int(round(flank / bin_size)))
    nb = max(1, int(round(B / bin_size)))
    return {"left_flank": np.linspace(-flank, 0, nl + 1),
            "body": np.linspace(0, B, nb + 1),
            "right_flank": np.linspace(B, B + flank, nl + 1)}


def bin_calls(df, edges):
    """add global bin id; returns df with column 'bin' and global edge array"""
    off, ids = 0, np.full(len(df), -1)
    for seg in SEGMENTS:
        e = edges[seg]
        m = (df.segment == seg).values
        ids[m] = off + np.clip(np.digitize(df.x.values[m], e) - 1, 0, len(e) - 2)
        off += len(e) - 1
    alle = np.concatenate([edges["left_flank"], edges["body"][1:], edges["right_flank"][1:]])
    return df.assign(bin=ids), alle


def style_axis(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#999999")
    ax.tick_params(colors=INK2, labelsize=8)
    ax.grid(axis="y", color=GRID, lw=.6)
    ax.set_axisbelow(True)


def plot_region(region, L, calls, rstats, args, outbase, tracks=()):
    B = L
    flank = args.flank
    total = B + 2 * flank
    bs = args.bin_size or int(np.clip(round(total / 60 / 10) * 10, 10, 200))
    edges = make_edges(B, flank, bs)
    plot_calls = calls[calls.allele.isin(["INS", "REF"])]
    present = set(calls["group"])
    allsamples = [g for g in args.group_order if g in present] + sorted(present - set(args.group_order))
    cmap = {g: group_color(g, args) for g in allsamples}
    is_ins = region.kind == "INS"

    xf = make_xf(region, L)
    xlo, xhi = -flank, B + flank
    laid = [(nm,) + layout_track(fe, xf, xlo, xhi, args) for nm, fe in tracks]
    t_heights = [0.5 * nl + 0.3 for _, _, nl, _ in laid]
    fig = plt.figure(figsize=(12.5, 9 + 1.1 * sum(t_heights)), facecolor="white")
    outer = GridSpec(2, 3, height_ratios=[4.2 + sum(t_heights), 3.0], hspace=0.26, wspace=0.12,
                     width_ratios=[flank, max(B, 1), flank] if args.proportional_facets else [1, 1, 1])
    gs_top = outer[0, :].subgridspec(2 + len(laid), 1, height_ratios=[3.2, 1.0] + t_heights, hspace=0.22)
    ax = fig.add_subplot(gs_top[0])
    axd = fig.add_subplot(gs_top[1], sharex=ax)
    axt = [fig.add_subplot(gs_top[2 + i], sharex=ax) for i in range(len(laid))]

    binned, ge = bin_calls(plot_calls, edges) if not plot_calls.empty else (plot_calls.assign(bin=[]), None)
    ctr = None
    if ge is not None:
        ctr = (ge[:-1] + ge[1:]) / 2
    n_series = binned.groupby(["group", "allele"], observed=True).ngroups if len(binned) else 0
    for (s, a), d in binned.groupby(["group", "allele"], observed=True):
        agg = d.groupby("bin").agg(n=("meth", "size"), k=("meth", "sum"))
        p, lo, hi = wilson(agg.k.values, agg.n.values)
        ok = agg.n.values >= args.min_bin_calls
        xs = ctr[agg.index.values]
        full = np.full(len(ctr), np.nan)
        pl, ll, hl, nl_ = full.copy(), full.copy(), full.copy(), full.copy()
        idx = agg.index.values
        pl[idx[ok]], ll[idx[ok]], hl[idx[ok]] = p[ok], lo[ok], hi[ok]
        nl_[idx] = agg.n.values
        ls = "-" if (a == "INS" or not is_ins) else (0, (4, 2))
        ax.fill_between(ctr, ll, hl, color=cmap[s], alpha=.14 if n_series <= 4 else .06, lw=0)
        ax.plot(ctr, pl, color=cmap[s], ls=ls, lw=2, marker=group_marker(s, args), ms=4, mec="white", mew=.6)
        axd.plot(ctr, nl_, color=cmap[s], ls=ls, lw=1.4)
    for a_ in (ax, axd):
        a_.axvspan(0, B, color=SHADE, zorder=0)
    ax.set_ylim(-2, 102)
    ax.set_ylabel("% CpG calls methylated", color=INK2, fontsize=9)
    ax.set_title(f"{region.name}   {region.label()}" + (f"   (insertion axis length {L} bp)" if is_ins else ""),
                 loc="left", fontsize=11, color=INK, fontweight="bold")
    ax.text((0 + B) / 2, 100, "insertion (non-reference)" if is_ins else "region", ha="center", va="top",
            fontsize=8.5, color=INK2)
    axd.set_ylabel("calls / bin", color=INK2, fontsize=9)
    (axt[-1] if axt else axd).set_xlabel("position on locus axis (bp): "
                   + ("0 = insertion anchor, 1..L = inserted sequence" if is_ins else "1 = region start"),
                   fontsize=8.5, color=INK2)
    axd.set_ylim(bottom=0)
    plt.setp(ax.get_xticklabels(), visible=False)
    ax.set_xlim(-flank, B + flank)
    style_axis(ax)
    style_axis(axd)
    for i, (a_t, (nm, placed, nl, dropped)) in enumerate(zip(axt, laid)):
        a_t.axvspan(0, B, color=SHADE, zorder=0)
        draw_track(a_t, placed, nl, dropped, nm, xf, xlo, xhi, "#444444" if i % 2 == 0 else "#7d7d7d")
        if i < len(axt) - 1:
            plt.setp(a_t.get_xticklabels(), visible=False)
    if axt:
        plt.setp(axd.get_xticklabels(), visible=False)

    # per-read distributions
    ok = rstats[(rstats.ok) & rstats.allele.isin(["INS", "REF"])]
    seg_title = {"left_flank": f"left flank ({flank} bp)", "right_flank": f"right flank ({flank} bp)",
                 "body": f"insertion ({L} bp)" if is_ins else f"region ({L} bp)"}
    rng = np.random.default_rng(1)
    axes_d = []
    for j, seg in enumerate(SEGMENTS):
        a_ = fig.add_subplot(outer[1, j], sharey=axes_d[0] if axes_d else None)
        axes_d.append(a_)
        alleles = ["INS", "REF"] if is_ins else ["REF"]
        if seg == "body" and is_ins:
            alleles = ["INS"]
        w = 0.32 if len(alleles) == 2 else 0.5
        for i, s in enumerate(allsamples):
            for k, al in enumerate(alleles):
                v = 100 * ok[(ok["group"] == s) & (ok.allele == al) & (ok.segment == seg)].frac.values
                if not len(v):
                    continue
                pos = i + (0 if len(alleles) == 1 else (-.19 if k == 0 else .19))
                filled = al == "INS" or not is_ins
                bp = a_.boxplot([v], positions=[pos], widths=w, patch_artist=True, showfliers=False,
                                medianprops=dict(color=INK, lw=1.6), whiskerprops=dict(color=cmap[s], lw=1.2),
                                capprops=dict(color=cmap[s], lw=1.2), boxprops=dict(edgecolor=cmap[s], lw=1.5))
                bp["boxes"][0].set_facecolor(cmap[s] if filled else "white")
                bp["boxes"][0].set_alpha(.5 if filled else 1)
                a_.scatter(pos + rng.uniform(-w / 2.6, w / 2.6, len(v)), v, s=9, color=cmap[s], alpha=.7,
                           lw=0, zorder=3)
                a_.text(pos, 101.5 + 5.5 * k, f"n={len(v)}", ha="center", va="bottom", fontsize=6.5, color=INK2)
        a_.set_xticks(range(len(allsamples)))
        a_.set_xticklabels(allsamples, rotation=30, ha="right")
        a_.set_xlim(-.6, len(allsamples) - .4)
        a_.set_title(seg_title[seg], fontsize=9, color=INK, loc="left")
        a_.set_ylim(-2, 112)
        a_.set_yticks([0, 25, 50, 75, 100])
        style_axis(a_)
        if j:
            plt.setp(a_.get_yticklabels(), visible=False)
    axes_d[0].set_ylabel(f"per-read % methylated (reads with >= {args.min_cpgs_per_read} CpGs)",
                         color=INK2, fontsize=9)

    handles = [Line2D([0], [0], color=cmap[s], lw=2.5, marker=group_marker(s, args), ms=5, mec="white", label=s)
               for s in allsamples]
    if is_ins:
        handles += [Line2D([0], [0], color=INK2, lw=2, label="INS reads (solid / filled)"),
                    Line2D([0], [0], color=INK2, lw=2, ls=(0, (4, 2)), label="REF reads (dashed / open)")]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.005, 1.0), frameon=False, fontsize=8.5,
              labelcolor=INK)
    # allele read counts
    if is_ins:
        cnt = calls.drop_duplicates(["group", "read"]).groupby(["group", "allele"]).size().unstack(fill_value=0)
        txt = "reads with CpG calls\n" + "\n".join(
            f"{s}: INS {cnt.loc[s].get('INS', 0)} / REF {cnt.loc[s].get('REF', 0)}" for s in allsamples if s in cnt.index)
        axd.text(1.005, 1.0, txt, transform=axd.transAxes, fontsize=8, color=INK2, va="top")
    for ext in args.formats:
        fig.savefig(f"{outbase}.{ext}", dpi=args.dpi, bbox_inches="tight")
    plt.close(fig)


def plot_heatmap(region, L, calls, args, outbase):
    flank = args.flank
    total = L + 2 * flank
    bs = args.bin_size or int(np.clip(round(total / 60 / 10) * 10, 10, 200))
    edges = make_edges(L, flank, bs)
    d = calls[calls.allele.isin(["INS", "REF"])]
    if d.empty:
        return
    d, ge = bin_calls(d, edges)
    nb = len(ge) - 1
    present = set(d["group"])
    samples = [g for g in args.group_order if g in present] + sorted(present - set(args.group_order))
    rng = np.random.default_rng(1)
    mats, heights = [], []
    for s in samples:
        ds = d[d["group"] == s]
        tot = ds.groupby("read").meth.agg(["size", "mean"])
        keep = tot[tot["size"] >= args.min_cpgs_per_read].index
        ds = ds[ds.read.isin(keep)]
        if ds.empty:
            mats.append(None)
            heights.append(1)
            continue
        al = ds.groupby("read").allele.first()
        order = pd.DataFrame({"allele": al, "m": tot.loc[al.index, "mean"]})
        order["a"] = (order.allele != "INS").astype(int)
        order = order.sort_values(["a", "m"], ascending=[True, False])
        if len(order) > args.max_heatmap_reads:
            order = order.iloc[np.sort(rng.choice(len(order), args.max_heatmap_reads, replace=False))]
        cell = ds[ds.read.isin(order.index)].groupby(["read", "bin"]).meth.mean().unstack()
        cell = cell.reindex(index=order.index, columns=range(nb))
        mats.append((cell.values, order.allele.values))
        heights.append(len(order))
    fig = plt.figure(figsize=(11, 1.6 + 0.02 * sum(heights) + 1.0 * len(samples)), facecolor="white")
    gs = GridSpec(len(samples), 3, height_ratios=heights, width_ratios=[0.012, 1, 0.02], wspace=0.02, hspace=0.25)
    cm = plt.get_cmap("viridis").copy()
    cm.set_bad("#f2f2f2")
    im = None
    for i, s in enumerate(samples):
        a = fig.add_subplot(gs[i, 1])
        ac = fig.add_subplot(gs[i, 0])
        if mats[i] is not None:
            M, al = mats[i]
            im = a.pcolormesh(ge, np.arange(M.shape[0] + 1), np.ma.masked_invalid(M), cmap=cm, vmin=0, vmax=1)
            a.invert_yaxis()
            ac.imshow((al == "INS").astype(float)[:, None], cmap=matplotlib.colors.ListedColormap(["#999999", "#191919"]),
                      aspect="auto", vmin=0, vmax=1)
        a.axvline(0, color="white", lw=1.2)
        a.axvline(L, color="white", lw=1.2)
        a.set_yticks([])
        ac.set_xticks([])
        ac.set_yticks([])
        a.set_ylabel(s, rotation=0, ha="left", va="center", labelpad=8, fontsize=9, color=INK)
        a.yaxis.set_label_position("right")
        for sp in a.spines.values():
            sp.set_visible(False)
        a.tick_params(labelsize=8, colors=INK2)
        if i < len(samples) - 1:
            a.set_xticklabels([])
    a.set_xlabel("position on locus axis (bp)", fontsize=8.5, color=INK2)
    if im is not None:
        cax = fig.add_axes([0.93, 0.25, 0.012, 0.5])
        cb = fig.colorbar(im, cax=cax)
        cb.set_label("fraction methylated (per read, per bin)", fontsize=8, color=INK2)
        cb.ax.tick_params(labelsize=8, colors=INK2)
    fig.suptitle(f"{region.name}   {region.label()}   reads (left bar: dark = INS allele, grey = REF)",
                 x=0.07, ha="left", fontsize=10, color=INK, fontweight="bold")
    for ext in args.formats:
        fig.savefig(f"{outbase}_reads.{ext}", dpi=args.dpi, bbox_inches="tight")
    plt.close(fig)


# ------------------------------------------------------------------------------- main
def build_parser():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    g = p.add_argument_group("input")
    g.add_argument("--bam", nargs="+", help="NAME=PATH (or PATH) for each indexed modBAM/CRAM")
    g.add_argument("--bam-list", help="TSV: sample<TAB>bam")
    g.add_argument("--regions", nargs="+", help="region TSV/BED and/or insertion VCF file(s)")
    g.add_argument("--region", nargs="+", help="chr:start-end (1-based inclusive) reference region(s)")
    g.add_argument("--ins", nargs="+", help="chr:POS[:SVLEN] insertion(s); POS = 1-based base before insertion")
    g = p.add_argument_group("calls")
    g.add_argument("--mod-code", default="m", help="modification code: m (5mC, default) or h")
    g.add_argument("--mod-threshold", type=float, default=0.5, help="prob >= threshold = methylated")
    g.add_argument("--strand-mode", choices=["merge", "separate"], default="merge",
                   help="merge: CpG strands pooled onto the C position (default)")
    g.add_argument("--min-mapq", type=int, default=20)
    g.add_argument("--include-secondary", action="store_true", help="also use secondary/supplementary records")
    g = p.add_argument_group("regions / insertions")
    g.add_argument("--flank", type=int, default=500, help="bp of reference shown on each side")
    g.add_argument("--pos-tol", type=int, default=50, help="insertion may sit this far from the given anchor (bp)")
    g.add_argument("--size-tol", type=float, default=0.3, help="allowed |size-SVLEN|/SVLEN for an INS read")
    g.add_argument("--min-ins-len", type=int, default=30)
    g.add_argument("--use-softclips", action="store_true",
                   help="treat a long soft clip at the anchor as insertion sequence (split-aligned large INS)")
    g.add_argument("--ins-axis", choices=["scaled", "offset"], default="scaled",
                   help="scaled: rescale each read's insertion to SVLEN (default); offset: raw base offset")
    g = p.add_argument_group("plotting / output")
    g.add_argument("--outdir", default="methyl_out")
    g.add_argument("--prefix", default="methyl")
    g.add_argument("--bin-size", type=int, default=0, help="profile bin (bp); 0 = auto")
    g.add_argument("--min-bin-calls", type=int, default=5)
    g.add_argument("--min-cpgs-per-read", type=int, default=3)
    g.add_argument("--read-heatmap", action="store_true", help="also write per-read heatmaps")
    g.add_argument("--max-heatmap-reads", type=int, default=150)
    g.add_argument("--proportional-facets", action="store_true", help="facet widths proportional to segment length")
    g.add_argument("--formats", nargs="+", default=["png", "pdf"])
    g.add_argument("--dpi", type=int, default=200)
    g.add_argument("--no-plots", action="store_true")
    g = p.add_argument_group("annotation tracks")
    g.add_argument("--tracks", nargs="+", help="NAME=PATH (or PATH): BED/BED12 (e.g. CpG islands) or GTF/GFF3 "
                   "(genes); .gz ok; drawn under the profile in the order given")
    g.add_argument("--collapse-genes", action="store_true", help="GTF/GFF: one merged model per gene, not per transcript")
    g.add_argument("--max-lanes", type=int, default=6, help="max stacked rows per track")
    g = p.add_argument_group("haplotypes")
    g.add_argument("--split-haplotypes", action="store_true",
                   help="split every sample into haplotype groups (H1/H2/unphased) in tables and plots")
    g.add_argument("--phase-tag", default="HP", help="BAM haplotype tag (WhatsHap/LongPhase/HiPhase: HP)")
    g.add_argument("--ps-tag", default="PS", help="BAM phase-set tag")
    g.add_argument("--drop-unphased", action="store_true", help="ignore reads without a haplotype tag")
    return p


def main(argv=None):
    args = build_parser().parse_args(argv)
    regions = load_regions(args)
    bams = load_bams(args)
    args.sample_order = [b[0] for b in bams]
    args.group_order = ([group_label(s, h, args) for s in args.sample_order for h in (1, 2, 0)]
                        if args.split_haplotypes else list(args.sample_order))
    args.group_meta = {}
    for si, smp in enumerate(args.sample_order):
        for h in ((1, 2, 0) if args.split_haplotypes else (None,)):
            args.group_meta[group_label(smp, h or 0, args)] = (si, h)
    if len(args.sample_order) > len(PALETTE):
        print(f"[warn] {len(args.sample_order)} samples > {len(PALETTE)} validated colours; colours repeat",
              file=sys.stderr)
    os.makedirs(args.outdir, exist_ok=True)
    handles = {}
    for name, path in bams:
        handles[name] = pysam.AlignmentFile(path, require_index=True)
    stats = {s: {"reads": 0, "no_mm": 0} for s in handles}
    tracks = load_tracks(args, regions)
    all_calls, all_reads = [], []
    for region in regions:
        recs = extract_region(region, handles, args, stats)
        L = max(1, infer_L(region, recs))
        rows = [r for rec in recs for r in place_sites(rec, region, L, args)]
        calls = pd.DataFrame(rows, columns=CALL_COLS)
        reads = pd.DataFrame([(region.name, r.sample, r.name, r.allele, r.rstrand, r.mapq, r.span_len or r.clip_len,
                               len(r.sites)) for r in recs],
                             columns=["region", "sample", "read", "allele", "read_strand", "mapq", "ins_len", "n_sites"])
        reads["hp"] = [r.hp for r in recs]
        reads["ps"] = [r.ps for r in recs]
        reads["group"] = [group_label(r.sample, r.hp, args) for r in recs]
        multi = reads[reads.hp > 0].groupby("sample").ps.nunique()
        for smp, n in multi[multi > 1].items():
            print(f"[warn] {region.name}/{smp}: reads span {n} phase sets (PS); HP 1/2 may not be the same "
                  "haplotype across them - see reads.tsv.gz 'ps'", file=sys.stderr)
        all_calls.append(calls)
        all_reads.append(reads)
        rs = read_stats(calls, args.min_cpgs_per_read)
        c = reads.groupby(["sample", "allele"]).size().unstack(fill_value=0)
        print(f"[{region.name}] {region.label()}  L={L}  {len(calls)} calls; reads per sample "
              + "; ".join(f"{s} " + "/".join(f"{a}={c.loc[s].get(a, 0)}" for a in ('INS', 'REF', 'UNK')) if s in c.index
                          else f"{s} none" for s in handles), file=sys.stderr)
        if not args.no_plots and not calls.empty:
            base = os.path.join(args.outdir, f"{args.prefix}.{region.name}")
            lo_, hi_ = region_window(region, args.flank)
            rtracks = [(nm, [f for f in fe if f.key == chrom_key(region.chrom) and f.end > lo_ and f.start < hi_])
                       for nm, fe in tracks]
            plot_region(region, L, calls, rs, args, base, rtracks)
            if args.read_heatmap:
                plot_heatmap(region, L, calls, args, base)
        elif calls.empty:
            print(f"[warn] {region.name}: no CpG calls found (no MM/ML tags, no CpGs, or no reads)", file=sys.stderr)
    for s, st in stats.items():
        if st["reads"] and st["no_mm"] == st["reads"]:
            print(f"[warn] {s}: none of {st['reads']} reads carry MM/ML tags - is this a modBAM?", file=sys.stderr)
    calls = pd.concat(all_calls, ignore_index=True)
    reads = pd.concat(all_reads, ignore_index=True)
    rstats = read_stats(calls, args.min_cpgs_per_read)
    out = lambda n: os.path.join(args.outdir, f"{args.prefix}.{n}")
    calls.to_csv(out("calls.tsv.gz"), sep="\t", index=False, float_format="%.4f")
    reads.to_csv(out("reads.tsv.gz"), sep="\t", index=False)
    rstats.to_csv(out("read_stats.tsv"), sep="\t", index=False, float_format="%.4f")
    summarize(calls, rstats, reads).to_csv(out("summary.tsv"), sep="\t", index=False, float_format="%.2f")
    per_site(calls).to_csv(out("per_site.tsv"), sep="\t", index=False, float_format="%.2f")
    print(f"done -> {args.outdir}/", file=sys.stderr)


if __name__ == "__main__":
    main()