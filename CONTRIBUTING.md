# Contributing to gcheck

Thank you for helping make gcheck better.

## Reporting a problem

[Open an issue](https://github.com/twanapip/gcheck/issues/new/choose) and include:

- the output of `gcheck --version`
- the command you ran and its full output
- which kinds of files were involved (for example "hg38 FASTA + GENCODE GTF"), and where they came from if public

Please don't attach private or patient data. A few lines of a file are usually enough to show the problem.

A false alarm (gcheck reports an error on files that are fine) is just as important to report as a missed problem.

## Suggesting a check

Describe the mistake you want caught, how it shows up in real files, and which tools fail because of it.

## Working on the code

```bash
git clone https://github.com/twanapip/gcheck.git
cd gcheck
pip install -e .
python -m unittest -v test_gcheck
```

Guidelines:

- gcheck has no dependencies beyond Python 3.9+. Please keep it that way.
- Every new check needs a test in `test_gcheck.py`, ideally one that fails without your change.
- A check must be right on real data: please say which real files you tried it on, and how often it raised false alarms.
- Keep messages plain: say what is wrong and, when possible, how to fix it.

Then open a pull request. The automatic tests must pass on all Python versions.

## Code of conduct

Please follow the [code of conduct](CODE_OF_CONDUCT.md).
