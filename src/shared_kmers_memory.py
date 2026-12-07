#!/usr/bin/env python3
"""Intersect canonical k-mer sets across individual copy FASTAs, without KMC.

By default, retains only canonical k-mers that occur strictly once within each
copy FASTA (excluding within-copy tandem or inverted repeats). Pass
--allow-within-copy-duplicates to restore legacy presence-only intersection.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import resource
import time


COMPLEMENT = str.maketrans('ACGT', 'TGCA')


def read_copy(path):
    records, parts, header = [], [], None
    with path.open() as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if header is not None:
                    records.append(''.join(parts).upper())
                header, parts = line[1:], []
                if not header:
                    raise ValueError('Empty header: ' + str(path))
            else:
                if header is None:
                    raise ValueError('Sequence before header: ' + str(path))
                parts.append(line)
    if header is not None:
        records.append(''.join(parts).upper())
    if len(records) != 1 or not records[0]:
        raise ValueError('Expected exactly one nonempty copy per FASTA: ' + str(path))
    return records[0]


def kmers(seq, k):
    """Return (unique_kmers, repeated_kmers, skipped_windows) for one copy."""
    seen, repeated, skipped = set(), set(), 0
    for i in range(len(seq) - k + 1):
        word = seq[i:i + k]
        if set(word) - set('ACGT'):
            skipped += 1
        else:
            canonical = min(word, word.translate(COMPLEMENT)[::-1])
            if canonical in seen:
                repeated.add(canonical)
            else:
                seen.add(canonical)
    return seen, repeated, skipped


def run(args):
    start = time.perf_counter()
    paths = sorted(Path(args.input_dir).glob(args.pattern))
    if not paths or args.k < 1:
        raise ValueError('No input FASTAs or invalid k')
    out = Path(args.out_dir)
    if out.exists():
        raise ValueError('Output directory already exists')
    strict_unique = not args.allow_within_copy_duplicates
    shared, presence_shared, stats, provenance = None, None, [], []
    # All inputs are validated even if the running intersection becomes empty.
    for path in paths:
        seq = read_copy(path)
        if len(seq) < args.k:
            raise ValueError('Copy shorter than k: ' + str(path))
        unique_set, repeated_set, skipped = kmers(seq, args.k)
        single_set = unique_set - repeated_set
        presence_shared = unique_set if presence_shared is None else presence_shared.intersection(unique_set)
        current = single_set if strict_unique else unique_set
        shared = current if shared is None else shared.intersection(current)
        stats.append((
            path.name,
            len(seq),
            len(unique_set),
            len(repeated_set),
            len(single_set),
            skipped,
            len(shared),
        ))
        provenance.append(dict(path=str(path.resolve()), sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
    compute_seconds = time.perf_counter() - start
    out.mkdir(parents=True)
    prefix = args.target_id + '_shared.k' + str(args.k)
    with (out / (prefix + '.tsv')).open('w') as tsv, (out / (prefix + '.fa')).open('w') as fasta:
        for i, word in enumerate(sorted(shared), 1):
            tsv.write(word + '\t1\n')
            fasta.write('>{}_k{}\n{}\n'.format(args.target_id, i, word))
    with (out / 'per_copy.tsv').open('w') as h:
        w = csv.writer(h, delimiter='\t', lineterminator='\n')
        w.writerow([
            'copy_fasta',
            'length',
            'unique_kmers',
            'within_copy_repeated_kmers',
            'single_occurrence_kmers',
            'ambiguous_windows_skipped',
            'running_intersection',
        ])
        w.writerows(stats)
    policy = (
        'strictly once per copy (within-copy duplicates excluded); count column set to 1'
        if strict_unique
        else 'presence only (within-copy duplicates allowed); count column set to 1'
    )
    report = dict(
        target_id=args.target_id,
        k=args.k,
        copy_count=len(paths),
        within_copy_uniqueness_filter=strict_unique,
        shared_kmers=len(shared),
        presence_shared_kmers=len(presence_shared),
        within_copy_duplicates_excluded=(len(presence_shared) - len(shared)) if strict_unique else 0,
        input_bytes=sum(p.stat().st_size for p in paths),
        compute_seconds=compute_seconds,
        inputs=provenance,
        output_count_policy=policy,
    )
    report['total_seconds'] = time.perf_counter() - start
    report['peak_rss_kib_linux'] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    (out / 'report.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({k: v for k, v in report.items() if k != 'inputs'}, indent=2))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input-dir', required=True)
    p.add_argument('--pattern', default='*.fasta', help='Nonrecursive glob; one record/copy per file')
    p.add_argument('--out-dir', required=True)
    p.add_argument('--target-id', required=True)
    p.add_argument('-k', type=int, default=31)
    p.add_argument(
        '--allow-within-copy-duplicates',
        action='store_true',
        help='Retain k-mers occurring >=2 times within a copy (legacy presence-only mode)',
    )
    run(p.parse_args())
