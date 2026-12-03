# gcheck

[![PyPI](https://img.shields.io/pypi/v/gcheck)](https://pypi.org/project/gcheck/)
[![tests](https://github.com/twanapip/gcheck/actions/workflows/tests.yml/badge.svg)](https://github.com/twanapip/gcheck/actions/workflows/tests.yml)
[![Python 3.9+](https://img.shields.io/badge/python-3.9%2B-blue)](https://pypi.org/project/gcheck/)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](https://github.com/twanapip/gcheck/blob/main/LICENSE)

**Find out in seconds whether your genomics input files actually belong together, before a pipeline spends hours on them.**

A genome, its gene annotation, your reads and your variant calls must all come from the same genome version and use the same chromosome names and coordinates. When they don't, most tools still run, and give wrong or empty results without warning. gcheck compares every file against the genome and tells you plainly what doesn't match.

```
$ gcheck hg38.fa test.hg19.bed
ERROR test.hg19.bed: 16 features end past the chromosome end (wrong build?): chr1:249153315, chr4:190884359, chr8:145750559, chr8:145743210, chr9:139221779 (+11 more)
ERROR test.hg19.bed: gene models do not match the genome sequence (canonical splice sites/codons: 8% of 9717 at feature starts, 9% of 9718 at feature ends; expected ~90-99%): wrong genome build or assembly?
PASS  hg38.fa

2 files, 2 errors -> FAIL (reference: hg38.fa, 455 sequences, build hg38/GRCh38)
```

Here gcheck noticed that gene positions made for the older human genome (hg19) were being used with the newer one (hg38).

## Install

Needs only Python 3.9 or newer. Nothing else.

```bash
pip install gcheck            # or: pipx install gcheck
```

With conda (the Bioconda package is [under review](https://github.com/bioconda/bioconda-recipes/pull/72725); use pip until it is approved):

```bash
conda install -c conda-forge -c bioconda gcheck
```

## Usage

Give it your genome FASTA plus any other files of the analysis, in any order. It recognises each file type by its name, and you can also give whole folders:

```bash
gcheck genome.fa genes.gtf calls.vcf.gz sample.bam peaks.bed
gcheck genome.fa results/
```

Each line of the result is one of:

- **ERROR**: this will break your analysis or quietly make it wrong. Fix it first.
- **WARN**: worth a look, but often harmless.
- **PASS**: no problem found.

The last line gives the overall verdict, and the genome version if gcheck recognised it.

### Real examples

These outputs are copied from real runs.

Everything matches (a *M. tuberculosis* genome, its annotation and two variant files):

```
$ gcheck H37Rv.fasta H37Rv.gff iso01.vcf.gz iso02.vcf.gz
PASS  H37Rv.fasta
PASS  H37Rv.gff
PASS  iso01.vcf.gz
PASS  iso02.vcf.gz

4 files, 0 errors -> PASS (reference: H37Rv.fasta, 1 sequences)
```

Gene positions all shifted by one base (a common mistake when converting between file formats):

```
$ gcheck -q hg38.fa gencode.gtf
ERROR gencode.gtf: splice sites/codons only line up after shifting: start coordinates are 1 too low (99% match after shifting) (0-based vs 1-based mix-up)
```

A read file that was cut off while copying:

```
$ gcheck -q H37Rv.fasta iso01.sorted.bam
ERROR iso01.sorted.bam: no BGZF end-of-file marker: the file is truncated (incomplete copy or download, or the writing program crashed)
```

### Options

| Option | Use it when |
|---|---|
| `-q`, `--quiet` | you only want to see problems |
| `--json` | another program or pipeline reads the result |
| `--fasta FILE` | you give several FASTA files and want to say which one is the genome |
| `--transcripts FILE` | you also use a transcript FASTA (for salmon, kallisto or RSEM) and want it checked against the annotation |
| `--alias FILE` | your organism names its chromosomes in several ways (for example `NC_…` numbers) that gcheck doesn't know; give a table listing which names mean the same chromosome |
| `-V`, `--version` | show the version |

### Common checks

```bash
gcheck genome.fa genes.gtf transcripts.fa      # RNA-seq: genome, annotation and transcripts
gcheck ref.fa bams/ vcfs/                      # variant calling: were the reads and variants made with this genome?
gcheck hg38.fa peaks.bed                       # ChIP-seq / ATAC-seq: are the peaks on the right genome version?
```

### Stopping a pipeline early

gcheck exits with `0` when everything passes, `1` when it finds errors and `2` when it is used wrongly, so a pipeline can stop before wasting hours:

```bash
gcheck -q ref.fa genes.gtf sample.bam || { echo "input files do not match; stopping"; exit 1; }
```

Snakemake:

```python
rule check_inputs:
    input: "ref.fa", "genes.gtf", "calls.vcf.gz"
    output: "qc/gcheck.json"
    shell: "gcheck --json {input} > {output}"
```

Nextflow:

```groovy
process GCHECK {
    input:
    path inputs

    script:
    "gcheck -q ${inputs}"
}
```

`--json` output (values from a real run, shown compactly). `stats` gives the measurements behind the verdict, such as how well the annotation matches the genome sequence:

```json
{
  "result": "PASS",
  "errors": 0,
  "reference": "H37Rv.fasta",
  "sequences": 1,
  "build": null,
  "files": {"H37Rv.fasta": "PASS", "H37Rv.gff": "PASS"},
  "stats": {"H37Rv.gff": {"gene_model_match": {
      "feature_starts": {"rate": 0.999, "tested": 3906},
      "feature_ends": {"rate": 0.999, "tested": 3906}}}},
  "issues": []
}
```

### Tip: index big genomes once

```bash
samtools faidx genome.fa
```

This makes the sequence checks take seconds even for a human genome. Without an index, a large genome compressed with ordinary gzip cannot be searched quickly, so gcheck skips those checks and tells you.

## What it checks

Every file is compared with the genome FASTA.

**Is it the same genome?**

| Check | Files |
|---|---|
| Every chromosome name exists in the genome. When only the naming style differs (`chr1` vs `1`, `chrM` vs `MT`, or official numbers like `NC_000001.11`), gcheck tells you the matching name | all |
| Names that belong to a *different* genome version are reported as such, because renaming would not fix them | all |
| Small extra pieces of the genome (patches, alternative versions, unplaced pieces) that your genome file leaves out: only a warning, since most tools skip them | all |
| Recognises common genome versions (human hg38, hg19, T2T; mouse mm39, mm10) from chromosome lengths, and names both versions when they differ | FASTA, VCF, BAM |
| Chromosome lengths in file headers match the genome | VCF, BAM, SAM, CRAM |
| Chromosomes are listed in the same order as in the genome (GATK and Picard require this): warning | VCF, BAM, SAM, CRAM |
| **The DNA letters in your variant file match the genome** at every position; this catches a wrong genome version and shifted positions | VCF, BCF |
| **The genome sequence is the one your reads were mapped to**, using the fingerprints stored in the file header | BAM, SAM, CRAM |
| **The gene annotation fits the DNA sequence**: real genes start with a start codon (ATG, or GTG/TTG in bacteria), end with a stop codon, and their introns start with GT and end with AG. A matching annotation scores 98–100%, one made for another genome version or strain scores 3–9% | GTF, GFF, BED (gene models) |
| Peaks or regions that fall entirely in unknown parts of the genome (runs of N), which happens with the wrong genome version: warning | BED |
| Features that run past the end of a chromosome | GTF, GFF, BED, VCF |

**Are the positions counted correctly?**

Some formats count the first base as 0 and others as 1, and mixing them up shifts everything by one base.

| Check | Files |
|---|---|
| Gene starts and ends are re-checked shifted by one base either way, so gcheck can say exactly "start coordinates are 1 too low" | GTF, GFF, BED (gene models) |
| Positions that cannot exist in that format, such as a start of 0 in a format that counts from 1 | GTF, GFF, VCF, BED |
| Starts after ends, and negative positions | GTF, GFF, BED |

**Is the content complete?**

| Check | Files |
|---|---|
| Rows missing a gene or transcript ID, or with an empty ID | GTF |
| Transcripts with no exon rows: STAR and featureCounts will count them as zero (warning) | GTF |
| One transcript ID used on two chromosomes or strands, and duplicated genes or transcripts | GTF |
| Strand and reading-frame columns contain valid values | GTF, GFF, BED |
| Duplicate or empty sequence names, stray characters, uneven line lengths, a protein file given as the genome, an out-of-date index | FASTA |
| Transcript names match the annotation, including version endings (`ENST1` vs `ENST1.2`) | transcript FASTA |
| The same variant ID used twice (warning) | VCF |

**Is the file intact?**

| Check | Files |
|---|---|
| Files cut off during a download or copy | BAM, BCF, any `.gz` file |
| Damaged or binary content inside a text file, and broken lines | all text files |
| Compressed with ordinary gzip where an index needs bgzip (warning) | VCF, GTF, GFF, BED, FASTA |
| An index file older than the file it belongs to (warning) | BAM, CRAM, VCF, BCF, GTF, GFF, BED |

Index files (`.bai`, `.tbi`, `.fai`, …) are skipped when you give a folder. When several FASTA files and an annotation are given, gcheck works out which one holds transcripts; otherwise choose the genome with `--fasta`. A file that cannot be read at all is reported as an error, and the other files are still checked.

BAM and SAM files need nothing extra. CRAM files need `samtools` and BCF files need `bcftools`; if those are missing or don't work, gcheck skips those files and says why.

## How it was tested

- 62 automatic tests, run on every change on Python 3.9 to 3.13 (Linux) and on macOS.
- Real projects: *M. tuberculosis* (genome, annotation, 20 read files, 40 variant files), *P. aeruginosa* PAO1 and PA14 (genomes, annotations, transcripts, 6 read files), human hg38 and hg19 genes, the UCSC human gene annotation (all chromosomes) and part of GENCODE v45, rice, and a 10x Genomics example reference.
- Damaged copies of real files, to make sure each mistake is caught: shifted positions, renamed chromosomes, cut-off files, Windows line endings, positions counted from 0 instead of 1, genes from one bacterial strain placed on another, older human genes on the newer genome and the reverse, a single changed DNA letter, and a broken `bcftools`.
- 200,000 human variants with 1,000 deliberate errors: exactly those 1,000 were reported, in 1.6 seconds.
- Its verdict on cut-off read files matched `samtools quickcheck` on all 26 real files tested.

## Limits

- The DNA check needs gene models (exons or coding regions). Simple peak or region files contain no genes, so for them a wrong genome version is only caught when regions fall in unknown parts of the genome or run past a chromosome end.
- It needs at least 20 splice sites or start/stop codons in a file to give a verdict, and looks at the first 5,000 transcripts.
- The DNA checks need a genome file that can be searched quickly: uncompressed, or compressed and under 300 MB. Otherwise they are skipped with a warning.
- Built-in chromosome-name tables cover human (hg38, hg19, T2T) and mouse (mm39, mm10). For other organisms, use `--alias` when names differ.
- Speed: a full human gene annotation takes about 20 seconds. A compressed 3 GB genome without an index takes about 85 seconds; index it once with `samtools faidx` to make this instant.
- GFF3 files may legally repeat IDs, so duplicate IDs are not checked there.

## Citation

If gcheck helps your work, please cite it. GitHub shows a ready-made reference under **"Cite this repository"** on the right of this page.

## Contributing

Bug reports and ideas are welcome: [open an issue](https://github.com/twanapip/gcheck/issues). See [CONTRIBUTING.md](https://github.com/twanapip/gcheck/blob/main/CONTRIBUTING.md).

The chromosome-name tables in `gcheck/builds.tsv` come from the UCSC Genome Browser (`chrom.sizes` and `chromAlias.txt` for each genome version).
