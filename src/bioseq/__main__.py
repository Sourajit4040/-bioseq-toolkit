import argparse
import json
from dataclasses import asdict
from . import read_fasta, gc_content, reverse_complement, transcribe, translate, find_orfs


def main():
    parser = argparse.ArgumentParser(description='Analyze DNA FASTA records')
    parser.add_argument('fasta')
    parser.add_argument('--min-aa', type=int, default=1)
    args = parser.parse_args()
    if args.min_aa < 1:
        parser.error('--min-aa must be positive')
    try:
        with open(args.fasta, encoding='utf-8') as handle:
            for name, dna in read_fasta(handle):
                print(json.dumps({'name': name, 'length': len(dna),
                    'gc_percent': gc_content(dna) if set(dna) & set('ACGT') else None,
                    'reverse_complement': reverse_complement(dna), 'rna': transcribe(dna),
                    'translation_frame_0': translate(dna),
                    'orfs': [asdict(o) for o in find_orfs(dna, args.min_aa)]}))
    except (OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == '__main__':
    main()
