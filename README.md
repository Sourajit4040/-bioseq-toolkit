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

Report reproducible bugs with example sequences and expected output. Include tests for proposed fixes. Disclose AI-assisted changes, and independently verify biological and computational claims. Before redistribution or external code contributions, the owner should choose an appropriate source-code license.
