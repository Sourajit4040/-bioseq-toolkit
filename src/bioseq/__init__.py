"""Educational nucleotide sequence utilities using the standard genetic code."""
from collections.abc import Iterable, Iterator
from dataclasses import dataclass

_BASES = 'TCAG'
_AA = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
_CODE = dict(zip((a+b+c for a in _BASES for b in _BASES for c in _BASES), _AA))


def normalize(sequence: str) -> str:
    """Remove whitespace, uppercase DNA, and reject unsupported symbols."""
    dna = ''.join(sequence.split()).upper()
    invalid = set(dna) - set('ACGTN')
    if invalid:
        raise ValueError(f'Unsupported DNA symbols: {sorted(invalid)}')
    return dna


def read_fasta(lines: Iterable[str]) -> Iterator[tuple[str, str]]:
    """Yield full FASTA headers and validated DNA sequences."""
    header = None
    parts = []
    for line in lines:
        line = line.strip()
        if not line:
            continue
        if line.startswith('>'):
            if header is not None:
                yield header, normalize(''.join(parts))
            header, parts = line[1:].strip(), []
            if not header:
                raise ValueError('Empty FASTA header')
        elif header is None:
            raise ValueError('Sequence before FASTA header')
        else:
            parts.append(line)
    if header is not None:
        yield header, normalize(''.join(parts))


def gc_content(sequence: str) -> float:
    """GC percentage among known bases; raise if none are present."""
    dna = normalize(sequence)
    known = len(dna) - dna.count('N')
    if not known:
        raise ValueError('GC content undefined without known bases')
    return 100 * (dna.count('G') + dna.count('C')) / known


def reverse_complement(sequence: str) -> str:
    return normalize(sequence).translate(str.maketrans('ACGTN', 'TGCAN'))[::-1]


def transcribe(sequence: str) -> str:
    """Convert coding-strand DNA into RNA."""
    return normalize(sequence).replace('T', 'U')


def translate(sequence: str, frame: int = 0) -> str:
    """Translate complete codons; unknown codons become X and stops become *."""
    if frame not in (0, 1, 2):
        raise ValueError('Frame must be 0, 1 or 2')
    dna = normalize(sequence)
    return ''.join(_CODE.get(dna[i:i+3], 'X') for i in range(frame, len(dna)-2, 3))


@dataclass(frozen=True)
class ORF:
    start: int
    end: int
    strand: str
    protein: str


def find_orfs(sequence: str, min_aa: int = 1) -> list[ORF]:
    """Find complete ATG-to-stop ORFs on both strands, including nested starts.

    Coordinates are zero-based, half-open on input DNA and include the stop.
    Protein excludes the stop. Ambiguous codons terminate candidate ORFs.
    """
    if min_aa < 1:
        raise ValueError('min_aa must be positive')
    dna = normalize(sequence)
    result = []
    for strand, oriented in (('+', dna), ('-', reverse_complement(dna))):
        for frame in range(3):
            starts = []
            for i in range(frame, len(oriented)-2, 3):
                codon = oriented[i:i+3]
                if 'N' in codon:
                    starts.clear()
                elif codon == 'ATG':
                    starts.append(i)
                elif codon in ('TAA', 'TAG', 'TGA'):
                    for start in starts:
                        if (i-start)//3 >= min_aa:
                            a, b = (start, i+3) if strand == '+' else (len(dna)-i-3, len(dna)-start)
                            result.append(ORF(a,b,strand,translate(oriented[start:i])))
                    starts.clear()
    return sorted(result, key=lambda o: (o.start, o.end, o.strand))
