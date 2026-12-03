#!/usr/bin/env python3
"""gcheck: check that genome input files agree with each other.

Give it every file of an analysis; it works out which is which:

    gcheck genome.fa genes.gtf peaks.bed calls.vcf.gz sample.bam

Every file is checked against the reference genome FASTA for: chromosome
names (chr1 vs 1, NC_000001.11 with --alias), chromosome lengths and order,
sequence content (VCF REF alleles, BAM @SQ M5 checksums), coordinates past
the chromosome end, 0- vs 1-based mistakes, duplicate and missing IDs,
transcripts split across chromosomes, malformed or corrupted lines, plain
gzip where bgzip is needed, stale indexes, and transcript IDs between a GTF
and a transcriptome FASTA.

Exit code: 0 all PASS, 1 any ERROR, 2 bad usage.
"""
import argparse
import gzip
import hashlib
import json
import os
import re
import shutil
import struct
import subprocess
import sys
import zlib
from collections import Counter

__version__ = "0.4.2"
MAX_SHOWN = 5

KINDS = {
    "fasta": (".fa", ".fasta", ".fna", ".fas", ".faa", ".ffn", ".fai"),
    "gtf": (".gtf",),
    "gff": (".gff", ".gff3"),
    "bed": (".bed", ".narrowpeak", ".broadpeak", ".bedgraph", ".bdg"),
    "vcf": (".vcf",),
    "bcf": (".bcf",),
    "bam": (".bam",),
    "cram": (".cram",),
    "sam": (".sam",),
}
# files that sit next to inputs and are fine to ignore when a whole folder is passed
SIDECARS = (".tbi", ".csi", ".bai", ".crai", ".amb", ".ann", ".bwt", ".pac", ".sa", ".dict", ".gzi", ".md5")
INDEXES = {"bam": (".bai", ".csi"), "cram": (".crai",), "vcf": (".tbi", ".csi"), "bcf": (".csi",),
           "gtf": (".tbi", ".csi"), "gff": (".tbi", ".csi"), "bed": (".tbi", ".csi")}
BUILDS_TSV = os.path.join(os.path.dirname(os.path.abspath(__file__)), "builds.tsv")
MODEL_CAP = 5000  # transcripts sampled per file for the splice-site/codon test
STARTS, STOPS = ("ATG", "GTG", "TTG"), ("TAA", "TAG", "TGA")
COMP = str.maketrans("ACGTN", "TGCAN")
PARENT = re.compile(r"(?:^|;)\s*Parent=([^;,]+)")
GFF_ID = re.compile(r"(?:^|;)\s*ID=([^;,]+)")
# alt haplotypes, fix/novel patches, unplaced/unlocalised scaffolds, decoys: often absent from analysis-set FASTAs
MINOR_CONTIG = re.compile(r"_alt$|_fix$|_random$|^chrUn|^Un_|_hap\d|decoy|^HLA-|^(GL|KI|KN|KQ|KV|KZ|ML|MU|JH)\d+", re.I)
BGZF_EOF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
GENE_ID = re.compile(r'(?:^|;)\s*gene_id\s+(?:"([^"]*)"|([^;\s]*))')
TX_ID = re.compile(r'(?:^|;)\s*transcript_id\s+(?:"([^"]*)"|([^;\s]*))')


def kind_of(path):
    p = path.lower()
    for z in (".gz", ".bgz", ".bgzf"):
        if p.endswith(z):
            p = p[: -len(z)]
    for kind, exts in KINDS.items():
        if p.endswith(exts):
            return kind
    return None


def gz_type(path):
    """None for uncompressed, 'bgzf' for bgzip, 'gzip' for plain gzip (judged by content)."""
    with open(path, "rb") as f:
        h = f.read(18)
    if h[:2] != b"\x1f\x8b":
        return None
    return "bgzf" if len(h) >= 14 and h[3] & 4 and h[12:14] == b"BC" else "gzip"


def opener(path):
    # newline="" keeps line numbers identical to sed/awk (a lone \r is not a line break)
    if gz_type(path):
        return gzip.open(path, "rt", errors="replace", newline="")
    return open(path, errors="replace", newline="")


def text_lines(rep, src, f):
    """Numbered lines; stops with one ERROR at the first binary/corrupted line or a cut-off .gz."""
    i = 0
    try:
        for i, line in enumerate(f, 1):
            if "\x00" in line or "�" in line:
                rep.add("ERROR", src, f"file is corrupted or binary from line {i} on (truncated download? "
                                      "uncompressed .gz?); stopped reading")
                return
            yield i, line
    except (EOFError, OSError, zlib.error) as e:
        rep.add("ERROR", src, f"compressed data ends or breaks after line {i} (truncated download?): {e}")


def attr(regex, text):
    m = regex.search(text)
    return None if m is None else (m.group(1) if m.group(1) is not None else m.group(2))


def revcomp(s):
    return s.translate(COMP)[::-1]


def load_builds():
    """{build: {"sizes": {ucsc_name: length}, "alias": {any_name: ucsc_name}, "lens": set}} from bundled UCSC tables."""
    builds = {}
    with open(BUILDS_TSV) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            b, n, ln, al = line.rstrip("\n").split("\t")
            d = builds.setdefault(b, {"sizes": {}, "alias": {}, "lens": set()})
            d["sizes"][n] = int(ln)
            d["lens"].add(int(ln))
            for a in [n] + [x for x in al.split(",") if x]:
                d["alias"][a] = n
    return builds


def identify_build(builds, lengths):
    """Known build whose lengths match >= 90% of the sequences >= 1 Mb (names ignored); None if unclear."""
    big = [l for l in lengths.values() if l and l >= 1000000]
    if not big or not builds:
        return None
    best = max(builds, key=lambda b: sum(l in builds[b]["lens"] for l in big))
    return best if sum(l in builds[best]["lens"] for l in big) >= 0.9 * len(big) else None


def norm(name):
    """Name with style differences removed: chr1/Chr1/1 -> 1, chrM/MT -> M."""
    n = re.sub(r"^chr", "", name, flags=re.I)
    return "M" if n.upper() in ("M", "MT") else n


def strip_version(tx):
    return re.sub(r"\.\d+$", "", tx.split("|")[0])


def int_or_none(s):
    try:
        return int(s)
    except ValueError:
        return None


class Report:
    def __init__(self):
        self.issues, self.errors, self.bad_files = [], 0, set()
        self.ref, self.genome, self.alias = {}, None, {}
        self.builds, self.ref_build, self.ucsc_to_ref = {}, None, {}
        self.stats = {}  # per-file measurements, shown with --json

    def set_reference(self, genome):
        self.genome, self.ref = genome, genome.lengths if genome else {}
        try:
            self.builds = load_builds()
        except OSError:
            self.builds = {}  # tables missing (e.g. run from a bare copy): name/length checks still work
        self.ref_build = identify_build(self.builds, self.ref)
        if self.ref_build:
            alias = self.builds[self.ref_build]["alias"]
            self.ucsc_to_ref = {alias[n]: n for n in self.ref if n in alias}

    def add(self, level, src, msg, examples=()):
        examples = [str(e) for e in examples]
        self.issues.append({"level": level, "file": src.split(" (")[0], "where": src, "message": msg,
                            "count": len(examples), "examples": examples[:MAX_SHOWN]})
        self.errors += level == "ERROR"
        self.bad_files.add(src.split(" (")[0])

    def text(self):
        for it in self.issues:
            msg = it["message"]
            if it["examples"]:
                more = f" (+{it['count'] - MAX_SHOWN} more)" if it["count"] > MAX_SHOWN else ""
                msg += ": " + ", ".join(it["examples"]) + more
            yield f"{it['level']:5} {it['where']}: {msg}"


# ---------- reference genome ----------

class Genome:
    """Sequence names and lengths in FASTA order, plus random access to bases when possible."""
    MAX_IN_MEMORY = 300 * 2 ** 20  # compressed FASTAs up to this size are loaded for base checks

    def __init__(self, path, rep=None):
        self.path, self.lengths, self.index, self.seqs, self._fh = path, {}, {}, None, None
        self._rep, self._src = rep, os.path.basename(path)
        if path.endswith(".fai"):
            self._read_fai(path, offsets=False)
            return
        gz, fai = gz_type(path), path + ".fai"
        fai_ok = os.path.exists(fai)
        if fai_ok and os.path.getmtime(fai) < os.path.getmtime(path):
            self._warn("WARN", ".fai is older than the FASTA; ignored it and read the FASTA")
            fai_ok = False
        if gz:
            # .fai offsets point into the uncompressed text, so compressed files are read whole instead
            if os.path.getsize(path) <= self.MAX_IN_MEMORY or not fai_ok:
                self._scan(load=os.path.getsize(path) <= self.MAX_IN_MEMORY)
            else:
                self._read_fai(fai, offsets=False)
        elif fai_ok:
            self._read_fai(fai, offsets=True)
        else:
            self._scan(load=False)
        self._check_alphabet()

    def _check_alphabet(self):
        """A protein FASTA passed as the genome: letters outside the nucleotide IUPAC codes."""
        first = next(iter(self.lengths), None)
        sample = self.fetch(first, 0, 10000) if first is not None and self.can_fetch else None
        if sample:
            odd = sum(ch not in "ACGTUNRYSWKMBDHV-*" for ch in sample.upper())
            if odd > len(sample) * 0.1:
                self._warn("ERROR", f"looks like a protein FASTA, not a nucleotide genome "
                                    f"({odd} of the first {len(sample)} letters are not nucleotide codes)")

    def _warn(self, level, msg, examples=()):
        if self._rep:
            self._rep.add(level, self._src, msg, examples)

    def _read_fai(self, fai, offsets):
        with open(fai) as f:
            for line in f:
                c = line.rstrip("\r\n").split("\t")
                if len(c) >= 2 and c[1].isdigit():
                    self.lengths[c[0]] = int(c[1])
                    if offsets and len(c) >= 5 and all(x.isdigit() for x in c[2:5]):
                        self.index[c[0]] = (int(c[2]), int(c[3]), int(c[4]))

    def _scan(self, load):
        """Read the FASTA once: lengths, a faidx-style index (uncompressed only), sanity checks."""
        gz = gz_type(self.path)
        seqs = {} if load else None
        dups, bad_chars, cur, off = [], [], None, 0
        with (gzip.open if gz else open)(self.path, "rb") as f:
            for raw in self._guard_eof(f):
                if raw[:1] == b">":
                    self._close(cur, gz)
                    name = raw[1:].split()[0].decode(errors="replace") if raw[1:].strip() else ""
                    if name in self.lengths:
                        dups.append(name)
                    self.lengths[name] = 0
                    cur = {"name": name, "off": off + len(raw), "lb": None, "lw": None, "short": False, "ok": True}
                    if load:
                        seqs[name] = []
                elif cur is not None:
                    s = raw.rstrip(b"\r\n")
                    n = len(s)
                    if n:
                        if cur["lb"] is None:
                            cur["lb"], cur["lw"] = n, len(raw)
                        elif cur["short"] or n > cur["lb"] or (n == cur["lb"] and len(raw) != cur["lw"]):
                            cur["ok"] = False  # uneven line lengths: samtools faidx would refuse too
                        elif n < cur["lb"]:
                            cur["short"] = True
                        t = s.translate(None, b"*-.")  # stop and gap symbols are legal
                        if t and not t.isalpha():
                            bad_chars.append(cur["name"])
                        self.lengths[cur["name"]] += n
                        if load:
                            seqs[cur["name"]].append(s)
                    else:
                        cur["short"] = True  # blank line inside a sequence
                elif raw.strip():
                    self._warn("ERROR", "text before the first '>' header (not a FASTA file?)")
                    return
                off += len(raw)
        self._close(cur, gz)
        if load:
            self.seqs = {k: b"".join(v).decode(errors="replace") for k, v in seqs.items()}
        if dups:
            self._warn("ERROR", f"{len(dups)} duplicate sequence names (indexers will fail)", dups)
        empty = [n for n, l in self.lengths.items() if l == 0]
        if empty:
            self._warn("WARN", f"{len(empty)} empty sequences", empty)
        if "" in self.lengths:
            self._warn("ERROR", "a '>' header line has no name")
        if bad_chars:
            self._warn("ERROR", "sequence lines contain characters that are not letters (spaces, digits?)",
                       sorted(set(bad_chars)))
        uneven = [n for n in self.lengths if n not in self.index] if not gz else []
        if uneven:
            self._warn("WARN", "uneven line lengths; samtools faidx will refuse to index", uneven)

    def _guard_eof(self, f):
        try:
            yield from f
        except (EOFError, OSError, zlib.error) as e:
            self._warn("ERROR", f"compressed data ends early (truncated download?); later sequences missing: {e}")

    def _close(self, cur, gz):
        if cur and cur["ok"] and not gz:
            self.index[cur["name"]] = (cur["off"], cur["lb"] or 0, cur["lw"] or 0)

    @property
    def can_fetch(self):
        return self.seqs is not None or bool(self.index)

    def fetch(self, name, start, end):
        """Bases [start, end) 0-based, or None when not available."""
        if self.seqs is not None:
            s = self.seqs.get(name)
            return None if s is None else s[start:end]
        ix = self.index.get(name)
        if not ix or not ix[1]:
            return None
        off, lb, lw = ix
        end = min(end, self.lengths[name])
        if start >= end:
            return ""
        if self._fh is None:
            self._fh = open(self.path, "rb")
        pos = lambda x: off + (x // lb) * lw + x % lb
        self._fh.seek(pos(start))
        return self._fh.read(pos(end - 1) - pos(start) + 1).replace(b"\n", b"").replace(b"\r", b"").decode(errors="replace")

    def close(self):
        if self._fh:
            self._fh.close()
            self._fh = None

    def md5(self, name):
        s = self.fetch(name, 0, self.lengths.get(name, 0))
        return None if s is None else hashlib.md5(s.upper().encode()).hexdigest()


# ---------- shared checks ----------

def check_names(rep, src, names, lengths=None):
    """Names missing from the reference, split into: a rename fixes it (--alias, bundled UCSC alias
    tables for the FASTA's build, chr/MT style, or a unique same-length sequence), the name belongs
    to a different known build, or the name is unknown."""
    ref = rep.ref
    missing = [n for n in names if n not in ref]
    if not missing:
        return
    by_norm = {norm(r): r for r in ref}
    ref_alias = rep.builds[rep.ref_build]["alias"] if rep.ref_build else {}
    renames, other_build, absent, minor = [], [], [], []
    for n in missing:
        target = (next((a for a in sorted(rep.alias.get(n, ())) if a in ref), None)
                  or rep.ucsc_to_ref.get(ref_alias.get(n)) or by_norm.get(norm(n)))
        if not target and lengths and lengths.get(n):
            same = [r for r, l in ref.items() if l == lengths[n]]
            target = same[0] if len(same) == 1 else None
        if target:
            renames.append(f"{n}->{target}")
            continue
        builds = [b for b, d in rep.builds.items() if b != rep.ref_build and n in d["alias"]]
        if MINOR_CONTIG.search(n):
            minor.append(n)  # a contig analysis-set FASTAs often leave out: tools skip features on it
        elif rep.ref_build and builds and n not in ref_alias:  # a name of this build is just missing, not foreign
            other_build.append(f"{n} ({builds[0]})")
        else:
            absent.append(n)
    if renames:
        rep.add("ERROR", src, f"{len(renames)} chromosome names differ from the FASTA (rename)", renames)
    if other_build:
        rep.add("ERROR", src, f"{len(other_build)} chromosome names belong to another genome build, the FASTA is "
                              f"{rep.ref_build}: renaming will not fix this", other_build)
    if minor:
        rep.add("WARN", src, f"{len(minor)} alt/patch/unplaced contigs are not in the FASTA; features on them "
                             "will be ignored by most tools", minor)
    if absent:
        hint = " (none match: wrong reference, or try --alias)" if len(absent) == len(names) else ""
        rep.add("ERROR", src, f"{len(absent)} chromosomes not in the FASTA{hint}", absent)


def check_lengths(rep, src, declared):
    bad = [f"{n} {l}!={rep.ref[n]}" for n, l in declared.items() if n in rep.ref and l and l != rep.ref[n]]
    if bad:
        file_build = identify_build(rep.builds, declared)
        which = f" (file is {file_build}, FASTA is {rep.ref_build})" if file_build and rep.ref_build else ""
        rep.add("ERROR", src, f"chromosome lengths differ from the FASTA: different genome build{which}", bad)


def check_order(rep, src, names):
    common = set(names) & set(rep.ref)
    if [n for n in names if n in common] != [n for n in rep.ref if n in common]:
        rep.add("WARN", src, "chromosome order differs from the FASTA (GATK/Picard require the same order)")


def report_common(rep, src, chroms, past_end, malformed, lengths=None):
    check_names(rep, src, sorted(chroms), lengths)
    if past_end:
        rep.add("ERROR", src, f"{len(past_end)} features end past the chromosome end (wrong build?)", past_end)
    if malformed:
        rep.add("ERROR", src, f"{len(malformed)} malformed lines", malformed)


def check_file_level(rep, path, kind):
    """Compression and index problems that tools hit before reading a single record."""
    src = os.path.basename(path)
    gz = gz_type(path)
    if gz == "bgzf" or kind in ("bam", "bcf"):
        with open(path, "rb") as f:
            f.seek(max(0, os.path.getsize(path) - len(BGZF_EOF)))
            if f.read() != BGZF_EOF:
                rep.add("ERROR", src, "no BGZF end-of-file marker: the file is truncated (incomplete copy or "
                                      "download, or the writing program crashed)")
    if kind in ("vcf", "gtf", "gff", "bed", "fasta") and gz == "gzip":
        rep.add("WARN", src, "compressed with plain gzip, not bgzip: tabix/samtools faidx cannot index it "
                             "(fix: zcat FILE | bgzip > FILE.gz)")
    for ext in INDEXES.get(kind, ()):
        for idx in {path + ext, os.path.splitext(path)[0] + ext}:
            if os.path.exists(idx) and os.path.getmtime(idx) < os.path.getmtime(path):
                rep.add("WARN", src, f"index {os.path.basename(idx)} is older than the file; re-index it")


# ---------- sequence checks for annotations (no sequence of their own) ----------

def add_model(models, key, chrom, strand, part, start0, end0):
    """Collect exon/CDS parts per transcript (0-based half-open), sampling at most MODEL_CAP transcripts."""
    if key and (key in models or len(models) < MODEL_CAP):
        m = models.setdefault(key, (chrom, strand, [], []))
        if m[0] == chrom and m[1] == strand:
            m[2 if part == "exon" else 3].append((start0, end0))


def check_models(rep, src, models):
    """Gene models against the genome: introns should read GT..AG and CDSs start ATG/GTG/TTG and end in a stop.
    A correct annotation scores ~90-99%, a wrong build or assembly ~5-20%. Signals tied to feature
    start coordinates and to end coordinates are scored separately at shifts -1/0/+1, which pinpoints
    0- vs 1-based mistakes on either side."""
    g = rep.genome
    if not models or not g:
        return
    if not g.can_fetch:
        rep.add("WARN", src, "splice-site/codon check skipped: the FASTA is a large compressed file or has uneven "
                             "lines (use an uncompressed FASTA with a .fai)")
        return
    tests = []  # (side, chrom, positions, k, accepted): side "s" depends on starts, "e" on ends
    for chrom, strand, exons, cds in models:
        if chrom not in rep.ref or strand not in ("+", "-"):
            continue
        ex = sorted(exons)
        for (_, e1), (s2, _) in zip(ex, ex[1:]):
            if s2 - e1 < 20:
                continue  # too short to be a real intron
            plus = strand == "+"
            tests.append(("e", chrom, (e1,), 2, ("GT", "GC") if plus else ("CT",)))
            tests.append(("s", chrom, (s2 - 2,), 2, ("AG",) if plus else ("AC", "GC")))
        if cds:
            s, e = min(c[0] for c in cds), max(c[1] for c in cds)
            if e - s < 6:
                continue
            if strand == "+":  # stop codon may be inside or just after the CDS (GTF excludes it, GFF3 includes it)
                tests += [("s", chrom, (s,), 3, STARTS), ("e", chrom, (e - 3, e), 3, STOPS)]
            else:
                tests += [("e", chrom, (e - 3,), 3, tuple(map(revcomp, STARTS))),
                          ("s", chrom, (s, s - 3), 3, tuple(map(revcomp, STOPS)))]
    rates = {}
    for side in "se":
        for shift in (-1, 0, 1):
            ok = n = 0
            for t_side, chrom, poss, k, acc in tests:
                if t_side != side:
                    continue
                seqs = [g.fetch(chrom, p + shift, p + shift + k) for p in poss if p + shift >= 0]
                seqs = [x.upper() for x in seqs if x and len(x) == k and "N" not in x.upper()]
                if seqs:
                    n += 1
                    ok += any(x in acc for x in seqs)
            rates[side, shift] = (ok / n if n else 0.0, n)
    usable = [s for s in "se" if rates[s, 0][1] >= 20]
    if not usable:
        return
    name = {"s": "start", "e": "end"}
    rep.stats.setdefault(src, {})["gene_model_match"] = {
        f"feature_{name[s]}s": {"rate": round(rates[s, 0][0], 3), "tested": rates[s, 0][1]} for s in usable}
    detail = ", ".join(f"{rates[s, 0][0]:.0%} of {rates[s, 0][1]} at feature {name[s]}s" for s in usable)
    shifted = {}
    for s in usable:
        best = max((-1, 0, 1), key=lambda sh: rates[s, sh][0])
        if best and rates[s, best][0] >= 0.6 and rates[s, best][0] - rates[s, 0][0] >= 0.3:
            shifted[s] = best
    if shifted:
        parts = [f"{name[s]} coordinates are 1 too {'low' if sh == 1 else 'high'} "
                 f"({rates[s, sh][0]:.0%} match after shifting)" for s, sh in shifted.items()]
        rep.add("ERROR", src, "splice sites/codons only line up after shifting: " + "; ".join(parts)
                + " (0-based vs 1-based mix-up)")
    elif max(rates[s, 0][0] for s in usable) < 0.3:
        rep.add("ERROR", src, f"gene models do not match the genome sequence (canonical splice sites/codons: "
                              f"{detail}; expected ~90-99%): wrong genome build or assembly?")
    elif min(rates[s, 0][0] for s in usable) < 0.7:
        rep.add("WARN", src, f"few canonical splice sites/codons ({detail}; expected ~90-99%): "
                             "partly wrong build, or unusual annotation?")


def check_gaps(rep, src, intervals):
    """Intervals that lie entirely in assembly gaps (all N): no read or gene can be there in the right build."""
    g = rep.genome
    if not intervals or not g or not g.can_fetch:
        return
    gaps, n = [], 0
    for chrom, s, e in intervals:
        seq = g.fetch(chrom, s, e)
        if seq:
            n += 1
            if not seq.upper().strip("N"):
                gaps.append(f"{chrom}:{s}-{e}")
    # right build: ~0 (nothing maps in N); wrong build: ~0.5%; > 50% means a gap/blacklist track itself
    if len(gaps) >= 5 and 0.002 * n <= len(gaps) <= 0.5 * n:
        rep.add("WARN", src, f"{len(gaps)} of {n} intervals lie entirely in assembly gaps (all N): "
                             "wrong genome build?", gaps)


# ---------- per-format checks ----------

def check_features(rep, path, gff3):
    """GTF or GFF3: 1-based closed coordinates, 9 tab-separated columns."""
    src, ref = os.path.basename(path), rep.ref
    chroms, past_end, zero_start, bad_order, malformed, bad_strand, bad_phase = set(), [], [], [], [], [], []
    no_gene, no_gene_lines, no_tx, empty_id, feats = Counter(), [], [], [], Counter()
    ids = {"gene": Counter(), "transcript": Counter()}
    tx_where, split_tx, tx_with_exon = {}, set(), set()
    models = {}
    with opener(path) as f:
        for i, line in text_lines(rep, src, f):
            if gff3 and line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            c = line.rstrip("\r\n").split("\t")
            start, end = (int_or_none(c[3]), int_or_none(c[4])) if len(c) >= 9 else (None, None)
            if start is None or end is None:
                malformed.append(f"line {i}")
                continue
            chrom, feat = c[0], c[2]
            chroms.add(chrom)
            feats[feat] += 1
            if start < 1:
                zero_start.append(f"line {i}")
            if start > end:
                bad_order.append(f"line {i}")
            if chrom in ref and end > ref[chrom]:
                past_end.append(f"{chrom}:{end}")
            if c[6] not in ("+", "-", ".", "?"):
                bad_strand.append(f"line {i} '{c[6]}'")
            if c[7] not in ("0", "1", "2", "."):
                bad_phase.append(f"line {i} '{c[7]}'")
            if feat in ("exon", "CDS") and chrom in ref:
                if gff3:  # exons/CDS hang off their transcript via Parent; bare prokaryote CDSs only have ID
                    m = PARENT.search(c[8]) or GFF_ID.search(c[8])
                    key = m.group(1) if m else None
                else:
                    key = attr(TX_ID, c[8])
                add_model(models, key, chrom, c[6], feat, start - 1, end)
            if gff3:  # GFF3 IDs legally repeat across lines of one feature, so no ID checks
                continue
            gid, tid = attr(GENE_ID, c[8]), attr(TX_ID, c[8])
            if gid is None:
                no_gene[feat] += 1
                no_gene_lines.append(f"line {i}")
            if feat == "exon" and tid is None:
                no_tx.append(f"line {i}")
            if gid == "" or (tid == "" and feat != "gene"):
                empty_id.append(f"line {i}")
            if tid:
                if tx_where.setdefault(tid, (chrom, c[6])) != (chrom, c[6]):
                    split_tx.add(tid)
                if feat == "exon":
                    tx_with_exon.add(tid)
            fid = gid if feat == "gene" else tid if feat == "transcript" else None
            if fid:
                ids[feat][fid] += 1
    report_common(rep, src, chroms, past_end, malformed)
    check_models(rep, src, models.values())
    if zero_start:
        rep.add("ERROR", src, "start < 1; GTF/GFF are 1-based (0-based coordinates pasted in?)", zero_start)
    if bad_order:
        rep.add("ERROR", src, "start > end", bad_order)
    if bad_strand:
        rep.add("ERROR", src, "strand (column 7) must be +, -, . or ?", bad_strand)
    if bad_phase:
        rep.add("ERROR", src, "phase/frame (column 8) must be 0, 1, 2 or .", bad_phase)
    if no_gene:
        kinds = ", ".join(f"{n} {k}" for k, n in no_gene.most_common())
        rep.add("ERROR", src, f"rows without gene_id ({kinds}); GTF requires it on every row, "
                              f"featureCounts fails on them", no_gene_lines)
    if not gff3 and feats and "exon" not in feats:
        rep.add("WARN", src, f"no 'exon' rows (has {', '.join(k for k, _ in feats.most_common(4))}); STAR and "
                             "featureCounts use exon rows by default")
    elif not gff3 and set(tx_where) - tx_with_exon:
        no_exon = sorted(set(tx_where) - tx_with_exon)
        rep.add("WARN", src, f"{len(no_exon)} of {len(tx_where)} transcripts have no exon rows; STAR and "
                             "featureCounts -t exon will give them zero counts", no_exon)
    if no_tx:
        rep.add("ERROR", src, f"{len(no_tx)} exon rows without transcript_id (STAR/salmon need it)", no_tx)
    if empty_id:
        rep.add("ERROR", src, f"{len(empty_id)} rows with an empty gene_id or transcript_id \"\"", empty_id)
    if split_tx:
        rep.add("ERROR", src, f"{len(split_tx)} transcript_ids used on more than one chromosome or strand",
                sorted(split_tx))
    for feat, cnt in ids.items():
        dups = [k for k, v in cnt.items() if v > 1]
        if dups:
            rep.add("ERROR", src, f"{len(dups)} {feat}_id values used on more than one '{feat}' row", dups)
    return set(tx_where)


def add_bed12(models, i, chrom, start, c):
    """BED12 gene model: blocks are exons, thickStart..thickEnd is the CDS."""
    try:
        sizes = [int(x) for x in c[10].split(",") if x]
        offsets = [int(x) for x in c[11].split(",") if x]
        thick = (int(c[6]), int(c[7]))
    except ValueError:
        return
    for size, off in zip(sizes, offsets):
        add_model(models, i, chrom, c[5], "exon", start + off, start + off + size)
    if thick[1] > thick[0]:
        add_model(models, i, chrom, c[5], "CDS", thick[0], thick[1])


def check_bed(rep, path):
    src, ref = os.path.basename(path), rep.ref
    has_strand = not path.lower().replace(".gz", "").endswith((".bedgraph", ".bdg"))
    chroms, past_end, one_based, neg, bad_order, malformed, bad_strand = set(), [], [], [], [], [], []
    whole_but_first, models, intervals = [], {}, []
    strand_used = False  # BED-like tables (e.g. UCSC simpleRepeat) put other data in column 6
    with opener(path) as f:
        for i, line in text_lines(rep, src, f):
            if line.startswith(("#", "track", "browser")) or not line.strip():
                continue
            c = line.rstrip("\r\n").split("\t")
            if len(c) < 3:
                c = line.split()  # some BED files are space-separated
            start, end = (int_or_none(c[1]), int_or_none(c[2])) if len(c) >= 3 else (None, None)
            if start is None or end is None:
                if i == 1:
                    continue  # untagged column-header line
                malformed.append(f"line {i}")
                continue
            chrom = c[0]
            chroms.add(chrom)
            if start < 0:
                neg.append(f"line {i}")
            if start > end:
                bad_order.append(f"line {i}")
            if has_strand and len(c) >= 6:
                if c[5] in ("+", "-"):
                    strand_used = True
                elif c[5] != ".":
                    bad_strand.append(f"line {i} '{c[5]}'")
            if chrom in ref and end > ref[chrom]:
                # end exactly one past the length is the classic 1-based off-by-one
                (one_based if end == ref[chrom] + 1 else past_end).append(f"{chrom}:{end}")
            elif chrom in ref and start == 1 and end == ref[chrom]:
                whole_but_first.append(f"line {i} {chrom}:1-{end}")
            if chrom in ref and 0 <= start < end <= ref[chrom]:
                if end - start <= 100000 and len(intervals) < 20000:
                    intervals.append((chrom, start, end))
                if len(c) >= 12 and c[5] in ("+", "-"):
                    add_bed12(models, i, chrom, start, c)
    report_common(rep, src, chroms, past_end, malformed)
    check_models(rep, src, models.values())
    check_gaps(rep, src, intervals)
    if one_based:
        rep.add("ERROR", src, "end = chromosome length + 1; looks 1-based, BED is 0-based half-open", one_based)
    if whole_but_first:
        rep.add("WARN", src, "a whole-chromosome record starts at 1, not 0: converted from GFF/GTF/VCF "
                             "without start-1? (BED is 0-based)", whole_but_first)
    if neg:
        rep.add("ERROR", src, "negative start", neg)
    if bad_order:
        rep.add("ERROR", src, "start > end", bad_order)
    if bad_strand and strand_used:
        rep.add("ERROR", src, "strand (column 6) must be +, - or .", bad_strand)


def bases_match(a, b):
    """Same length and equal at every A/C/G/T position (N and other IUPAC codes match anything)."""
    return len(a) == len(b) and all(x == y or x not in "ACGT" or y not in "ACGT" for x, y in zip(a, b))


def check_vcf_lines(rep, src, lines):
    ref, genome = rep.ref, rep.genome
    header, chroms, past_end, zero_pos, malformed = {}, set(), [], [], []
    ids = Counter()
    checked, mismatched = 0, []
    can_fetch = genome is not None and genome.can_fetch
    for i, line in text_lines(rep, src, lines):
        if line.startswith("##contig"):
            m = re.search(r"ID=([^,>]+)", line)
            ln = re.search(r"length=(\d+)", line)
            if m:
                header[m.group(1)] = int(ln.group(1)) if ln else None
            continue
        if line.startswith("#") or not line.strip():
            continue
        c = line.rstrip("\r\n").split("\t", 5)
        pos = int_or_none(c[1]) if len(c) >= 5 else None
        if pos is None:
            malformed.append(f"line {i}")
            continue
        chrom, vid, ref_allele = c[0], c[2], c[3].upper()
        chroms.add(chrom)
        if pos < 1:
            zero_pos.append(f"line {i}")
        elif chrom in ref and pos > ref[chrom]:
            past_end.append(f"{chrom}:{pos}")
        elif can_fetch and chrom in ref and ref_allele.isalpha():
            fa = genome.fetch(chrom, pos - 1, pos - 1 + len(ref_allele))
            if fa is not None:
                checked += 1
                if not bases_match(ref_allele, fa.upper()):
                    mismatched.append(f"{chrom}:{pos} REF={ref_allele[:10]} FASTA={fa.upper()[:10]}")
        if vid != ".":
            for v in vid.split(";"):
                ids[v] += 1
    hsrc = src + " (##contig header)"
    check_names(rep, hsrc, list(header), header)
    check_lengths(rep, hsrc, header)
    check_order(rep, hsrc, list(header))
    report_common(rep, src, chroms, past_end, malformed, header)
    if zero_pos:
        rep.add("ERROR", src, "POS < 1; VCF is 1-based", zero_pos)
    if mismatched:
        rep.add("ERROR", src, f"{len(mismatched)} of {checked} REF alleles ({100 * len(mismatched) / checked:.1f}%) "
                              "differ from the FASTA (wrong build or shifted positions?)", mismatched)
    if chroms and not can_fetch:
        rep.add("WARN", src, "REF alleles not compared: the FASTA is a large compressed file or has uneven "
                             "lines (use an uncompressed FASTA with a .fai)")
    dups = [k for k, v in ids.items() if v > 1]
    if dups:
        rep.add("WARN", src, f"{len(dups)} variant IDs used more than once", dups)


def check_vcf(rep, path):
    with opener(path) as f:
        check_vcf_lines(rep, os.path.basename(path), f)


_TOOL_OK = {}


def tool_problem(name):
    """None if the tool runs; otherwise why not (missing, or installed but broken, e.g. a missing library)."""
    if name not in _TOOL_OK:
        if not shutil.which(name):
            _TOOL_OK[name] = f"needs '{name}' on PATH"
        else:
            try:
                r = subprocess.run([name, "--version"], capture_output=True, text=True, errors="replace", timeout=60)
                _TOOL_OK[name] = None if r.returncode == 0 else \
                    f"'{name}' on PATH does not run ({(r.stderr.strip().splitlines() or ['exit %d' % r.returncode])[0][:150]})"
            except (OSError, subprocess.TimeoutExpired) as e:
                _TOOL_OK[name] = f"'{name}' on PATH does not run ({e})"
    return _TOOL_OK[name]


def run_tool(rep, src, cmd):
    """Run an optional external tool; None (with a WARN) if it is missing, broken or fails."""
    problem = tool_problem(cmd[0])
    if problem:
        rep.add("WARN", src, f"{problem}; skipped")
        return None
    r = subprocess.run(cmd, capture_output=True, text=True, errors="replace")
    if r.returncode:
        rep.add("ERROR", src, f"{cmd[0]} could not read it: {r.stderr.strip()[:200]}")
        return None
    return r.stdout


def check_bcf(rep, path):
    """Records are decoded by bcftools and streamed through the VCF checks (no full copy in memory)."""
    src = os.path.basename(path)
    problem = tool_problem("bcftools")
    if problem:
        rep.add("WARN", src, f"{problem}; skipped")
        return
    with subprocess.Popen(["bcftools", "view", path], stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                          text=True, errors="replace") as p:
        check_vcf_lines(rep, src, p.stdout)
        err = p.stderr.read()
    if p.returncode:
        rep.add("ERROR", src, f"bcftools could not read it: {err.strip()[:200]}")


def bam_header(path):
    """(header text, {name: length}) from a BAM; pure Python (BGZF is gzip)."""
    with gzip.open(path, "rb") as f:
        if f.read(4) != b"BAM\x01":
            raise ValueError("not a BAM file (bad magic)")
        (l_text,) = struct.unpack("<i", f.read(4))
        text = f.read(l_text).rstrip(b"\0").decode(errors="replace")
        (n_ref,) = struct.unpack("<i", f.read(4))
        refs = {}
        for _ in range(n_ref):
            (l_name,) = struct.unpack("<i", f.read(4))
            name = f.read(l_name).rstrip(b"\0").decode()
            (refs[name],) = struct.unpack("<i", f.read(4))
        return text, refs


def sq_tags(text):
    """{SN: {tag: value}} from @SQ header lines, in order."""
    sq = {}
    for line in text.splitlines():
        if line.startswith("@SQ"):
            tags = dict(t.split(":", 1) for t in line.split("\t")[1:] if ":" in t)
            if "SN" in tags:
                sq[tags["SN"]] = tags
    return sq


def check_alignments(rep, path, kind):
    src = os.path.basename(path)
    try:
        if kind == "bam":
            text, lengths = bam_header(path)
        else:
            if kind == "sam":
                with opener(path) as f:
                    text = "".join(iter(lambda: _header_line(f), ""))
            else:
                text = run_tool(rep, src, ["samtools", "view", "-H", path])
                if text is None:
                    return
            lengths = {n: int_or_none(t.get("LN", "")) or 0 for n, t in sq_tags(text).items()}
    except (OSError, ValueError, struct.error, EOFError) as e:
        rep.add("ERROR", src, f"could not read the header: {e}")
        return
    if not lengths:
        rep.add("WARN", src, "no reference sequences in the header (unaligned file?)")
        return
    hsrc = src + " (@SQ header)"
    check_names(rep, hsrc, list(lengths), lengths)
    check_lengths(rep, hsrc, lengths)
    check_order(rep, hsrc, list(lengths))
    genome, bad = rep.genome, []
    for name, tags in sq_tags(text).items():
        if "M5" in tags and name in rep.ref and genome and genome.can_fetch:
            m = genome.md5(name)
            if m and m != tags["M5"].lower():
                bad.append(name)
    if bad:
        rep.add("ERROR", hsrc, "same names but different sequence content (M5 checksum differs)", bad)


def _header_line(f):
    line = f.readline()
    return line if line.startswith("@") else ""


def check_transcripts(rep, path, gtf_tx):
    src = os.path.basename(path)
    fa = set(Genome(path).lengths)
    if not gtf_tx:
        rep.add("WARN", src, "no GTF with transcript_id given; transcript check skipped")
        return
    only_fa, only_gtf = fa - gtf_tx, gtf_tx - fa
    if only_fa and {strip_version(x) for x in fa} & {strip_version(x) for x in gtf_tx}:
        rep.add("ERROR", src, "transcript IDs match the GTF only after removing version or '|' suffixes",
                sorted(only_fa))
    elif only_fa:
        rep.add("ERROR", src, f"{len(only_fa)} transcripts not in the GTF", sorted(only_fa))
    elif only_gtf:
        rep.add("WARN", src, f"{len(only_gtf)} GTF transcripts missing from this FASTA", sorted(only_gtf))


# ---------- driver ----------

def read_alias(path):
    """Each line lists equivalent names (UCSC chromAlias.txt, NCBI-style tables, or a 2-column map)."""
    alias = {}
    with opener(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            names = [n for n in re.split(r"[\t,]", line.rstrip("\r\n")) if n and n != "na"]
            for n in names:
                alias.setdefault(n, set()).update(names)
    return alias


def expand(paths):
    """Files as given, plus recognised files inside any folders given."""
    out = []
    for p in paths:
        if os.path.isdir(p):
            for root, _, names in os.walk(p):
                out += [os.path.join(root, n) for n in sorted(names)
                        if kind_of(n) and not n.lower().endswith(".fai")]
        else:
            out.append(p)
    return out


def gtf_transcript_ids(paths):
    tx = set()
    for g in paths:
        with opener(g) as f:
            for line in f:
                t = attr(TX_ID, line.split("\t", 8)[-1]) if line.count("\t") >= 8 else None
                if t:
                    tx.add(t)
    return tx


def looks_like_transcriptome(path, gtf_tx):
    names = set(Genome(path).lengths)
    stripped = {strip_version(t) for t in gtf_tx}
    hits = sum(n in gtf_tx or strip_version(n) in stripped for n in names)
    return bool(names) and hits > len(names) / 2


def main(argv=None):
    p = argparse.ArgumentParser(prog="gcheck", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("files", nargs="*", help="any mix of FASTA, GTF, GFF, BED, VCF, BCF, BAM, CRAM, SAM, or folders")
    p.add_argument("--fasta", help="the reference genome, when more than one FASTA is given")
    p.add_argument("--transcripts", help="transcriptome FASTA to match against GTF transcript_ids")
    p.add_argument("--alias", help="chromosome alias table, e.g. UCSC chromAlias.txt (maps NC_000001.11 to chr1)")
    p.add_argument("--json", action="store_true", help="machine-readable output")
    p.add_argument("-q", "--quiet", action="store_true", help="print only problems")
    p.add_argument("-V", "--version", action="version", version=f"gcheck {__version__}")
    a = p.parse_args(argv)

    files = {k: [] for k in KINDS}
    for f in expand(a.files):
        if not os.path.isfile(f):
            p.error(f"no such file: {f}")
        k = kind_of(f)
        if k is None:
            if f.lower().endswith(SIDECARS):
                continue
            p.error(f"unknown file type: {f} (expected one of "
                    f"{', '.join(sorted(set(x for v in KINDS.values() for x in v)))}, optionally .gz)")
        files[k].append(f)
    for extra in (a.fasta, a.transcripts, a.alias):
        if extra and not os.path.isfile(extra):
            p.error(f"no such file: {extra}")

    rep = Report()
    if a.alias:
        rep.alias = read_alias(a.alias)
    fastas = [f for f in files["fasta"] if f not in (a.fasta, a.transcripts)]
    transcripts = [a.transcripts] if a.transcripts else []
    if a.fasta:
        genome = a.fasta
        transcripts += fastas  # with the genome named, any other FASTA is a transcriptome
    else:
        if files["gtf"] and len(fastas) > 1:
            try:
                tx = gtf_transcript_ids(files["gtf"])
                transcripts += [f for f in fastas if tx and looks_like_transcriptome(f, tx)]
            except (OSError, EOFError, zlib.error):
                pass  # unreadable files are reported by the main checks below
            fastas = [f for f in fastas if f not in transcripts]
        if len(fastas) != 1:
            p.error("give exactly one reference genome FASTA (or pick one with --fasta); found: "
                    + (", ".join(fastas) or "none"))
        genome = fastas[0]

    def guarded(path, fn, *args):
        try:
            return fn(*args)
        except Exception as e:  # one unreadable file must not stop the run; the type name keeps bugs visible
            rep.add("ERROR", os.path.basename(path), f"could not be read: {type(e).__name__}: {e}")

    rep.set_reference(guarded(genome, Genome, genome, rep))
    if not rep.ref:
        rep.add("ERROR", os.path.basename(genome), "no sequences found")
    guarded(genome, check_file_level, rep, genome, "fasta")
    tx = set()
    for k, fs in files.items():
        for f in fs:
            if k != "fasta":
                guarded(f, check_file_level, rep, f, k)
    for f in files["gtf"]:
        tx |= guarded(f, check_features, rep, f, False) or set()
    for f in files["gff"]:
        guarded(f, check_features, rep, f, True)
    for f in files["bed"]:
        guarded(f, check_bed, rep, f)
    for f in files["vcf"]:
        guarded(f, check_vcf, rep, f)
    for f in files["bcf"]:
        guarded(f, check_bcf, rep, f)
    for k in ("bam", "sam", "cram"):
        for f in files[k]:
            guarded(f, check_alignments, rep, f, k)
    for f in transcripts:
        guarded(f, check_transcripts, rep, f, tx)

    if rep.genome:
        rep.genome.close()
    checked = [genome] + [f for k, v in files.items() if k != "fasta" for f in v] + transcripts
    status = {os.path.basename(f): ("FAIL" if any(i["file"] == os.path.basename(f) and i["level"] == "ERROR"
                                                  for i in rep.issues) else "PASS") for f in checked}
    if a.json:
        print(json.dumps({"result": "FAIL" if rep.errors else "PASS", "errors": rep.errors,
                          "reference": os.path.basename(genome), "sequences": len(rep.ref), "build": rep.ref_build,
                          "files": status, "stats": rep.stats, "issues": rep.issues}, indent=2))
    else:
        for line in rep.text():
            print(line)
        if not a.quiet:
            for f in checked:
                if os.path.basename(f) not in rep.bad_files:
                    print(f"PASS  {os.path.basename(f)}")
            print(f"\n{len(checked)} files, {rep.errors} errors -> {'FAIL' if rep.errors else 'PASS'}"
                  f" (reference: {os.path.basename(genome)}, {len(rep.ref)} sequences"
                  f"{', build ' + rep.ref_build if rep.ref_build else ''})")
    return 1 if rep.errors else 0


def cli():
    try:
        sys.exit(main())
    except KeyboardInterrupt:
        sys.exit(130)
    except BrokenPipeError:
        sys.exit(0)


if __name__ == "__main__":
    cli()
