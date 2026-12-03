"""Run: python3 -m unittest test_gcheck -v"""
import contextlib
import gzip
import hashlib
import io
import json
import os
import shutil
import subprocess
import tempfile
import time
import unittest

import gcheck

SEQ1 = "ACGT" * 25                      # chr "1", 100 bp
SEQ2 = "C" * 50                         # chr "2", 50 bp
GENOME = f">1 desc\n{SEQ1[:60]}\n{SEQ1[60:]}\n>2\n{SEQ2}\n"  # multi-line, exercises the offset math
VCF_HEAD = "##fileformat=VCFv4.2\n##contig=<ID=1,length=100>\n##contig=<ID=2,length=50>\n#CHROM\tPOS\tID\tREF\tALT\n"


class Base(unittest.TestCase):
    """Fixture helpers only; no tests here, so subclasses don't re-run other classes' tests."""

    def setUp(self):
        self.d = tempfile.mkdtemp()
        self.fa = self.w("ref.fa", GENOME)

    def tearDown(self):
        shutil.rmtree(self.d)

    def w(self, name, text, gz=False):
        path = os.path.join(self.d, name)
        with (gzip.open(path, "wt") if gz else open(path, "w", newline="")) as f:
            f.write(text)
        return path

    def run_gcheck(self, *args):
        out = io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
            try:
                code = gcheck.main([*args])
            except SystemExit as e:  # argparse usage errors
                code = e.code
        return code, out.getvalue()

    def check(self, *files):
        return self.run_gcheck(self.fa, *files)


class T(Base):

    # ---- passing input ----
    def test_clean_files_pass(self):
        gtf = self.w("a.gtf", '1\tx\ttranscript\t1\t100\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n'
                              '1\tx\texon\t1\t100\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n')
        bed = self.w("a.bed", "1\t0\t100\tx\t0\t+\n2\t10\t50\n")
        vcf = self.w("a.vcf", VCF_HEAD + "1\t1\trs1\tA\tG\n1\t61\t.\tA\tT\n1\t60\t.\tTA\tT\n2\t50\t.\tC\tG\n")
        code, out = self.check(gtf, bed, vcf)
        self.assertEqual(code, 0, out)
        self.assertEqual(out.count("PASS  "), 4, out)

    def test_crlf_and_bed_header_line_pass(self):
        code, out = self.check(self.w("a.bed", "chrom\tstart\tend\r\n1\t0\t10\r\n"))
        self.assertEqual(code, 0, out)

    def test_crlf_fasta_ref_check(self):
        self.fa = self.w("ref.fa", GENOME.replace("\n", "\r\n"))
        code, out = self.check(self.w("a.vcf", VCF_HEAD + "1\t61\t.\tA\tT\n1\t100\t.\tT\tA\n"))
        self.assertEqual(code, 0, out)

    # ---- names, builds, order ----
    def test_chr_prefix_suggests_rename(self):
        code, out = self.check(self.w("a.bed", "chr1\t0\t10\nchrX\t0\t10\n"))
        self.assertEqual(code, 1)
        self.assertIn("chr1->1", out)
        self.assertIn("not in the FASTA: chrX", out)

    def test_mito_alias(self):
        self.fa = self.w("ref.fa", ">MT\nAAAA\n")
        code, out = self.check(self.w("a.bed", "chrM\t0\t4\n"))
        self.assertIn("chrM->MT", out)

    def test_alias_file(self):
        alias = self.w("alias.txt", "# ucsc\tensembl\trefseq\n1\tchr1\tNC_000001.11\n")
        code, out = self.check(self.w("a.bed", "NC_000001.11\t0\t10\n"), "--alias", alias)
        self.assertIn("NC_000001.11->1", out)

    def test_vcf_header_length_mismatch_and_zero_pos(self):
        code, out = self.check(self.w("a.vcf", "##contig=<ID=1,length=999>\n#CHROM\tPOS\tID\tREF\tALT\n1\t0\t.\tA\tG\n"))
        self.assertIn("lengths differ", out)
        self.assertIn("VCF is 1-based", out)

    def test_contig_order_warning(self):
        vcf = self.w("a.vcf", "##contig=<ID=2,length=50>\n##contig=<ID=1,length=100>\n#CHROM\tPOS\tID\tREF\tALT\n")
        code, out = self.check(vcf)
        self.assertEqual(code, 0, out)
        self.assertIn("order differs", out)

    # ---- sequence content ----
    def test_vcf_ref_mismatch(self):
        vcf = self.w("a.vcf", VCF_HEAD + "1\t1\t.\tA\tG\n1\t2\t.\tA\tG\n1\t3\t.\tN\tG\n")
        code, out = self.check(vcf)
        self.assertEqual(code, 1)
        self.assertIn("1 of 3 REF alleles", out)
        self.assertIn("1:2 REF=A FASTA=C", out)

    def test_vcf_off_by_one_positions_caught(self):
        # every variant shifted by +1: the REF bases no longer line up
        rows = "".join(f"1\t{p + 1}\t.\t{SEQ1[p - 1]}\tN\n" for p in range(1, 41))
        code, out = self.check(self.w("a.vcf", VCF_HEAD + rows))
        self.assertIn("40 of 40 REF alleles", out)

    def test_ref_check_on_gzipped_fasta(self):
        self.fa = self.w("ref.fa.gz", GENOME, gz=True)
        code, out = self.check(self.w("a.vcf", VCF_HEAD + "1\t2\t.\tA\tG\n"))
        self.assertIn("REF=A FASTA=C", out)

    def test_sam_m5_checksum(self):
        good = hashlib.md5(SEQ1.encode()).hexdigest()
        sam = self.w("a.sam", f"@SQ\tSN:1\tLN:100\tM5:{good}\n@SQ\tSN:2\tLN:50\tM5:{'0' * 32}\n")
        code, out = self.check(sam)
        self.assertIn("M5 checksum differs): 2", out)
        self.assertNotIn(": 1,", out)

    # ---- coordinates ----
    def test_bed_one_based_end(self):
        code, out = self.check(self.w("a.bed", "1\t1\t101\n"))
        self.assertIn("looks 1-based", out)

    def test_bed_bad_strand(self):
        code, out = self.check(self.w("a.bed", "1\t0\t10\tn\t0\t+\n1\t0\t10\tn\t0\tplus\n"))
        self.assertIn("column 6", out)

    def test_bed_like_table_column6_not_strand(self):
        # UCSC simpleRepeat-style: column 6 is a number, never a strand
        code, out = self.check(self.w("a.bed", "1\t5\t20\ttrf\t2\t162.5\t2\n"))
        self.assertEqual(code, 0, out)

    def test_gtf_without_exon_rows_warns(self):
        code, out = self.check(self.w("a.gtf", '1\tx\tCDS\t1\t9\t.\t+\t0\tgene_id "g"; transcript_id "t";\n'))
        self.assertIn("no 'exon' rows", out)

    def test_gtf_some_transcripts_without_exons(self):
        gtf = self.w("a.gtf", '1\tx\texon\t1\t9\t.\t+\t.\tgene_id "g"; transcript_id "t1";\n'
                              '1\tx\tCDS\t1\t9\t.\t+\t0\tgene_id "g2"; transcript_id "t2";\n')
        code, out = self.check(gtf)
        self.assertIn("1 of 2 transcripts have no exon rows", out)
        self.assertTrue(out.rstrip().split("\n")[0].endswith("zero counts: t2"), out)

    def test_gtf_zero_start_past_end_and_dup(self):
        gtf = self.w("a.gtf",
                     '1\tx\tgene\t0\t10\t.\t+\t.\tgene_id "g1";\n'
                     '2\tx\tgene\t5\t60\t.\t+\t.\tgene_id "g1";\n')
        code, out = self.check(gtf)
        self.assertIn("1-based", out)
        self.assertIn("(wrong build?): 2:60", out)
        self.assertIn("gene_id values used on more than one", out)

    # ---- GTF content ----
    def test_gtf_id_problems(self):
        gtf = self.w("a.gtf",
                     '1\tx\texon\t1\t10\t.\t+\t.\tgene_id "g1";\n'                          # no transcript_id
                     '1\tx\texon\t1\t10\t.\t+\t.\ttranscript_id "t1";\n'                     # no gene_id
                     '1\tx\texon\t1\t10\t.\t+\t.\tgene_id ""; transcript_id "t2";\n'         # empty
                     '1\tx\texon\t1\t10\t.\t+\t.\tgene_id "g3"; transcript_id "t3";\n'
                     '2\tx\texon\t1\t10\t.\t+\t.\tgene_id "g3"; transcript_id "t3";\n'       # split
                     '1\tx\texon\t1\t10\t.\tx\t7\tgene_id "g4"; transcript_id "t4";\n')      # strand, phase
        code, out = self.check(gtf)
        for msg in ("exon rows without transcript_id", "rows without gene_id (1 exon)", "empty gene_id",
                    "more than one chromosome or strand: t3", "column 7", "column 8"):
            self.assertIn(msg, out)

    def test_gtf_unquoted_ids_and_havana_prefix(self):
        gtf = self.w("a.gtf", '1\tx\texon\t1\t10\t.\t+\t.\thavana_gene_id "h"; gene_id g1; transcript_id t1\n')
        code, out = self.check(gtf)
        self.assertEqual(code, 0, out)

    def test_gff3_repeated_id_is_fine(self):
        gff = self.w("a.gff3", "##gff-version 3\n1\tx\tCDS\t1\t10\t.\t+\t0\tID=c1\n1\tx\tCDS\t20\t30\t.\t+\t0\tID=c1\n"
                                "##FASTA\n>junk\nACGT\n")
        code, out = self.check(gff)
        self.assertEqual(code, 0, out)

    # ---- FASTA itself ----
    def test_duplicate_fasta_names(self):
        self.fa = self.w("ref.fa", ">1\nAA\n>1\nCC\n")
        code, out = self.check()
        self.assertIn("duplicate sequence names", out)

    def test_fasta_bad_chars_and_uneven_lines(self):
        self.fa = self.w("ref.fa", ">1\nACGT\nAC GT\n>2\nAC\nACGT\n")
        code, out = self.check()
        self.assertIn("not letters", out)
        self.assertIn("uneven line lengths", out)

    def test_protein_fasta_as_genome(self):
        self.fa = self.w("ref.fa", ">p1\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ\n")
        code, out = self.check()
        self.assertIn("protein FASTA", out)

    def test_iupac_nucleotides_not_protein(self):
        self.fa = self.w("ref.fa", ">1\nACGTNNNNRYKMSWBDHVacgtn\n")
        code, out = self.check()
        self.assertNotIn("protein", out)

    def test_not_a_fasta(self):
        self.fa = self.w("ref.fa", "hello\n>1\nA\n")
        code, out = self.check()
        self.assertIn("before the first '>'", out)

    def test_stale_fai_ignored(self):
        self.w("ref.fa.fai", "1\t999\t3\t60\t61\n")
        os.utime(self.fa, (time.time() + 10, time.time() + 10))
        code, out = self.check(self.w("a.bed", "1\t0\t100\n"))
        self.assertIn(".fai is older", out)
        self.assertNotIn("ERROR", out)

    # ---- compression and indexes ----
    def test_plain_gzip_warning(self):
        code, out = self.check(self.w("a.vcf.gz", VCF_HEAD, gz=True))
        self.assertIn("plain gzip", out)

    @unittest.skipUnless(shutil.which("bgzip"), "bgzip not installed")
    def test_bgzip_no_warning_and_stale_index(self):
        vcf = self.w("a.vcf", VCF_HEAD + "1\t1\t.\tA\tG\n")
        subprocess.run(["bgzip", "-f", vcf], check=True)
        tbi = self.w("a.vcf.gz.tbi", "")
        os.utime(tbi, (time.time() - 100, time.time() - 100))
        code, out = self.check(vcf + ".gz")
        self.assertNotIn("plain gzip", out)
        self.assertIn("older than the file", out)

    # ---- robustness: report, never crash ----
    def test_malformed_lines_reported(self):
        code, out = self.check(self.w("a.bed", "1\t0\t10\n1\tx\ty\n"), self.w("a.gtf", "1\tonly\tthree\n"))
        self.assertEqual(code, 1)
        self.assertEqual(out.count("malformed lines"), 2, out)

    def test_corrupted_file_one_clear_error(self):
        path = os.path.join(self.d, "a.gtf")
        with open(path, "wb") as f:
            f.write(b'1\tx\tgene\t1\t10\t.\t+\t.\tgene_id "g";\n\x8b\x00\xff junk\nmore junk\n')
        code, out = self.check(path)
        self.assertIn("corrupted or binary from line 2", out)
        self.assertNotIn("malformed", out)

    def test_truncated_gz_vcf_no_crash(self):
        full = self.w("full.vcf.gz", VCF_HEAD + "1\t1\t.\tA\tG\n" * 2000, gz=True)
        with open(full, "rb") as f:
            data = f.read()
        cut = self.w("a.vcf", "")
        os.remove(cut)
        with open(cut + ".gz", "wb") as f:
            f.write(data[: len(data) // 2])
        code, out = self.check(cut + ".gz")
        self.assertEqual(code, 1)
        self.assertIn("truncated download", out)
        self.assertNotIn("Traceback", out)

    def test_truncated_gz_fasta_no_crash(self):
        full = self.w("big.fa.gz", ">1\n" + "ACGT" * 50000 + "\n", gz=True)
        with open(full, "rb") as f:
            data = f.read()
        with open(full, "wb") as f:
            f.write(data[: len(data) // 2])
        code, out = self.run_gcheck(full)
        self.assertIn("ends early", out)

    @unittest.skipUnless(shutil.which("samtools"), "samtools not installed (only used to build the fixture)")
    def test_truncated_bam_missing_eof(self):
        sam = self.w("a.sam", "@SQ\tSN:1\tLN:100\n" + "".join(f"r{i}\t0\t1\t{i % 90 + 1}\t60\t4M\t*\t0\t0\tACGT\tIIII\n" for i in range(3000)))
        bam = os.path.join(self.d, "a.bam")
        subprocess.run(["samtools", "view", "-b", "-o", bam, sam], check=True, stderr=subprocess.DEVNULL)
        self.assertEqual(self.check(bam)[0], 0)
        with open(bam, "rb") as f:
            data = f.read()
        with open(bam, "wb") as f:
            f.write(data[:-28])
        code, out = self.check(bam)
        self.assertIn("no BGZF end-of-file marker", out)

    def test_bed_whole_chrom_starting_at_1(self):
        code, out = self.check(self.w("a.bed", "1\t1\t100\n"))
        self.assertIn("starts at 1, not 0", out)

    def test_empty_files(self):
        code, out = self.check(self.w("a.bed", ""), self.w("a.vcf", ""), self.w("a.gtf", ""))
        self.assertEqual(code, 0, out)

    def test_usage_errors(self):
        self.assertEqual(self.run_gcheck(self.w("x.txt", "hi"))[0], 2)
        self.assertEqual(self.run_gcheck(self.fa, "/no/such.bed")[0], 2)
        self.assertEqual(self.run_gcheck(self.w("a.bed", "1\t0\t1\n"))[0], 2)  # no FASTA

    def test_folder_input_skips_sidecars(self):
        self.w("a.bed", "1\t0\t10\n")
        self.w("x.vcf.gz.tbi", "")
        code, out = self.run_gcheck(self.d)
        self.assertEqual(code, 0, out)

    def test_json_output(self):
        code, out = self.check(self.w("a.bed", "chr1\t0\t10\n"), "--json")
        try:
            data = json.loads(out)
        except ValueError:
            self.fail("not JSON: " + repr(out[:400]))
        self.assertEqual(data["result"], "FAIL")
        self.assertEqual(data["files"]["a.bed"], "FAIL")
        self.assertEqual(data["issues"][0]["examples"], ["chr1->1"])

    # ---- transcripts ----
    def test_transcriptome_autodetected_version_suffix(self):
        gtf = self.w("a.gtf", '1\tx\texon\t1\t10\t.\t+\t.\tgene_id "g"; transcript_id "ENST1";\n')
        tx = self.w("tx.fa", ">ENST1.2\nACGT\n")
        code, out = self.check(gtf, tx)
        self.assertIn("after removing version", out)
        self.assertIn("reference: ref.fa", out)

    def test_two_fastas_without_gtf_is_usage_error(self):
        code, out = self.check(self.w("other.fa", ">x\nA\n"))
        self.assertEqual(code, 2)

    # ---- alignments ----
    def test_sam_header(self):
        sam = self.w("a.sam", "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100\n@SQ\tSN:2\tLN:51\nr1\t4\t*\t0\t0\t*\t*\t0\t0\tA\tI\n")
        code, out = self.check(sam)
        self.assertIn("chr1->1", out)
        self.assertIn("2 51!=50", out)

    @unittest.skipUnless(shutil.which("samtools"), "samtools not installed (only used to build the fixture)")
    def test_bam_header_pure_python(self):
        sam = self.w("a.sam", "@SQ\tSN:chr1\tLN:100\n@SQ\tSN:2\tLN:51\n")
        bam = os.path.join(self.d, "a.bam")
        subprocess.run(["samtools", "view", "-b", "-o", bam, sam], check=True, stderr=subprocess.DEVNULL)
        self.assertEqual(gcheck.bam_header(bam)[1], {"chr1": 100, "2": 51})
        code, out = self.check(bam)
        self.assertIn("chr1->1", out)

    def test_broken_external_tool_is_a_warning_not_a_file_error(self):
        broken = os.path.join(self.d, "bin")
        os.mkdir(broken)
        tool = os.path.join(broken, "bcftools")
        with open(tool, "w") as f:
            f.write("#!/bin/sh\necho 'error while loading shared libraries: libcrypto.so.1.0.0' >&2\nexit 127\n")
        os.chmod(tool, 0o755)
        old, os.environ["PATH"] = os.environ["PATH"], broken + os.pathsep + os.environ["PATH"]
        gcheck._TOOL_OK.clear()
        try:
            code, out = self.check(self.w("a.bcf", "x"))
        finally:
            os.environ["PATH"] = old
            gcheck._TOOL_OK.clear()
        self.assertIn("does not run (error while loading shared libraries", out)
        self.assertNotIn("could not read it", out)

    def test_corrupt_bam_reported(self):
        code, out = self.check(self.w("bad.bam", "not a bam"))
        self.assertIn("could not read the header", out)


def gene_genome(n=25, seed=1):
    """Random genome with n two-exon genes (alternating strands) carrying real splice sites and codons.
    Returns (sequence, [(strand, exon1, exon2)] with 0-based half-open exons; CDS spans both exons)."""
    import random
    rnd = random.Random(seed)
    seq = [rnd.choice("ACGT") for _ in range(n * 250 + 50)]
    genes = []
    for i in range(n):
        b = 25 + i * 250
        ex1, ex2 = (b, b + 50), (b + 150, b + 200)
        if i % 2 == 0:
            plants = {b: "ATG", b + 50: "GT", b + 148: "AG", b + 197: "TAA"}
            strand = "+"
        else:
            plants = {b: "TTA", b + 50: "CT", b + 148: "AC", b + 197: "CAT"}
            strand = "-"
        for p, s in plants.items():
            seq[p:p + len(s)] = s
        genes.append((strand, ex1, ex2))
    return "".join(seq), genes


def gene_gtf(genes, chrom="g", ds=0, de=0):
    rows = []
    for k, (strand, *exons) in enumerate(genes):
        for s, e in exons:
            for feat in ("exon", "CDS"):
                rows.append(f'{chrom}\tt\t{feat}\t{s + 1 + ds}\t{e + de}\t.\t{strand}\t.\tgene_id "g{k}"; transcript_id "t{k}";\n')
    return "".join(rows)


def gene_bed12(genes, chrom="g", ds=0):
    rows = []
    for k, (strand, (s1, e1), (s2, e2)) in enumerate(genes):
        # ds shifts every coordinate (blocks and thick span), like a converter that skipped start-1 throughout
        rows.append(f"{chrom}\t{s1 + ds}\t{e2 + ds}\tt{k}\t0\t{strand}\t{s1 + ds}\t{e2 + ds}\t0\t2\t{e1 - s1},{e2 - s2},\t0,{s2 - s1},\n")
    return "".join(rows)


class GeneModels(Base):
    def setUp(self):
        super().setUp()
        self.seq, self.genes = gene_genome()
        self.fa = self.w("g.fa", ">g\n" + "\n".join(self.seq[i:i + 60] for i in range(0, len(self.seq), 60)) + "\n")

    def test_correct_gtf_and_bed12_pass(self):
        code, out = self.check(self.w("a.gtf", gene_gtf(self.genes)), self.w("a.bed", gene_bed12(self.genes)))
        self.assertEqual(code, 0, out)
        data = json.loads(self.check(self.w("b.gtf", gene_gtf(self.genes)), "--json")[1])
        self.assertEqual(data["stats"]["b.gtf"]["gene_model_match"]["feature_starts"]["rate"], 1.0)

    def test_gtf_zero_based_starts(self):
        code, out = self.check(self.w("a.gtf", gene_gtf(self.genes, ds=-1)))
        self.assertIn("start coordinates are 1 too low", out)
        self.assertNotIn("end coordinates", out)

    def test_gtf_ends_one_too_high(self):
        code, out = self.check(self.w("a.gtf", gene_gtf(self.genes, de=1)))
        self.assertIn("end coordinates are 1 too high", out)

    def test_bed12_forgot_start_minus_one(self):
        code, out = self.check(self.w("a.bed", gene_bed12(self.genes, ds=1)))
        self.assertIn("start coordinates are 1 too high", out)

    def test_annotation_from_other_assembly(self):
        other, _ = gene_genome(seed=2)  # same layout, different sequence, signals planted at the same spots
        other = "".join(ch if i % 250 not in range(20, 230) else "ACGT"[i % 4] for i, ch in enumerate(other))
        self.fa = self.w("g.fa", ">g\n" + other + "\n")
        code, out = self.check(self.w("a.gtf", gene_gtf(self.genes)))
        self.assertIn("gene models do not match the genome sequence", out)

    def test_too_few_models_no_verdict(self):
        code, out = self.check(self.w("a.gtf", gene_gtf(self.genes[:3], ds=-1)))
        self.assertNotIn("splice", out)


class Gaps(Base):
    def test_wrong_build_peaks_in_gaps_warn_and_gap_track_quiet(self):
        self.fa = self.w("ref.fa", ">1\n" + "ACGT" * 2500 + "N" * 10000 + "ACGT" * 2500 + "\n")
        peaks = [f"1\t{s}\t{s + 50}\n" for s in range(0, 10000, 100)] + [f"1\t{s}\t{s + 50}\n" for s in range(10000, 10500, 100)]
        code, out = self.check(self.w("p.bed", "".join(peaks)))
        self.assertIn("5 of 105 intervals lie entirely in assembly gaps", out)
        code, out = self.check(self.w("gaps.bed", "1\t10000\t20000\n1\t10000\t15000\n1\t15000\t20000\n1\t11000\t12000\n1\t12000\t13000\n"))
        self.assertNotIn("assembly gaps", out)


class Builds(Base):
    def setUp(self):
        super().setUp()
        self.fa = self.w("hg38.fa.fai", "chr1\t248956422\t6\t60\t61\nchr2\t242193529\t253105758\t60\t61\n")

    def test_build_identified(self):
        code, out = self.check()
        self.assertIn("build hg38/GRCh38", out)

    def test_refseq_name_renamed_without_alias_file(self):
        code, out = self.check(self.w("a.bed", "NC_000001.11\t0\t10\n"))
        self.assertIn("NC_000001.11->chr1", out)

    def test_other_build_accession(self):
        code, out = self.check(self.w("a.bed", "NC_000001.10\t0\t10\n"))
        self.assertIn("belong to another genome build", out)
        self.assertIn("NC_000001.10 (hg19/GRCh37)", out)

    def test_vcf_header_names_build(self):
        code, out = self.check(self.w("a.vcf", "##contig=<ID=chr1,length=249250621>\n#CHROM\tPOS\tID\tREF\tALT\n"))
        self.assertIn("file is hg19/GRCh37, FASTA is hg38/GRCh38", out)

    def test_missing_patch_contigs_are_warnings(self):
        code, out = self.check(self.w("a.bed", "chr1\t0\t10\nchr10_KN196480v1_fix\t0\t10\nchrUn_KI270302v1\t0\t5\n"))
        self.assertEqual(code, 0, out)
        self.assertIn("2 alt/patch/unplaced contigs", out)

    def test_missing_primary_chromosome_is_error(self):
        code, out = self.check(self.w("a.bed", "chr7\t0\t10\n"))
        self.assertEqual(code, 1, out)

    def test_same_build_name_missing_from_partial_fasta_is_not_other_build(self):
        code, out = self.check(self.w("a.bed", "chr5\t0\t10\n"))  # chr5 is hg38 too, just not in this FASTA
        self.assertIn("chromosomes not in the FASTA", out)
        self.assertTrue(out.split("\n")[0].endswith(": chr5"), out)
        self.assertNotIn("another genome build", out)

    def test_unknown_organism_has_no_build(self):
        self.fa = self.w("ref.fa", GENOME)
        code, out = self.check()
        self.assertNotIn("build", out)


class SameLength(Base):
    def test_header_contig_renamed_by_length(self):
        code, out = self.check(self.w("a.sam", "@SQ\tSN:Chromosome\tLN:50\n"))
        self.assertIn("Chromosome->2", out)


@unittest.skipIf(gcheck.tool_problem("bcftools"), "no working bcftools")
class Bcf(Base):
    def test_bcf_records_checked(self):
        head = VCF_HEAD.replace("REF\tALT", "REF\tALT\tQUAL\tFILTER\tINFO")
        vcf = self.w("a.vcf", head + "1\t2\t.\tA\tG\t.\t.\t.\n")
        bcf = os.path.join(self.d, "a.bcf")
        subprocess.run(["bcftools", "view", "-Ob", "-o", bcf, vcf], check=True, stderr=subprocess.DEVNULL)
        code, out = self.check(bcf)
        self.assertIn("1 of 1 REF alleles", out)


if __name__ == "__main__":
    unittest.main()
