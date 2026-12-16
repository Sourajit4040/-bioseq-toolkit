# BioSeq Toolkit

A dependency-free educational Python toolkit for DNA FASTA analysis. It supports GC percentage (excluding N), reverse complement, coding-strand transcription, standard-code translation and complete ATG-to-stop ORF discovery on both strands.

## Quick start

Requires Python 3.10+. From the project directory:

```sh
python -m pip install -e .
bioseq example.fasta --min-aa 1
python -m unittest discover -s tests -v
```

The CLI emits one JSON object per FASTA record. ORF coordinates are zero-based, half-open and refer to the original input sequence, including the stop codon. Proteins exclude the stop. Translation drops incomplete terminal codons. Only A/C/G/T/N are supported. ORF prediction is a simple educational heuristic, not gene annotation; alternative start codons, alternative genetic codes and splicing are not modeled.

## Contributing

Report reproducible bugs with example sequences and expected output. Include tests for proposed fixes. Disclose AI-assisted changes, and independently verify biological and computational claims. The project is licensed under MIT. See CONTRIBUTING.md.

## New in 0.2.0

```python
from bioseq.alignment import align
from bioseq.protein import analyze_protein
from bioseq.phylogeny import upgma
print(align("ACG", "AG"))
print(align("TTACGT", "GGACGA", local=True))
print(analyze_protein("ACDE"))
print(upgma({"a":"AAAA","b":"AAAT","c":"TTTT"}))
```

Alignment uses linear gap costs and literal character matches, not substitution matrices. UPGMA uses p-distance on equally long, gap-free ACGT alignments and assumes a molecular clock. Protein mass is approximate average mass of an unmodified linear peptide.

## Browser interface

Open docs/index.html locally, or configure GitHub Pages to deploy from main /docs after merging. Analysis runs locally in the browser. The browser currently supports DNA summary, translation and pairwise alignment, not protein or tree analysis.

## Distribution

Run `python -m pip install build twine`, `python -m build`, and `python -m twine check dist/*`. Publication requires a PyPI account, an available distribution name and authentication. No package has been published yet.
