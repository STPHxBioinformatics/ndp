#!/usr/bin/env python3
"""Validate NDP outputs and record/compare compact regression snapshots."""
import argparse
import csv
import hashlib
import json
import math
import re
import sys
from pathlib import Path

RANKS = {'tax_id', 'species', 'genus', 'family', 'order', 'class', 'phylum',
         'superkingdom', 'clade', 'subspecies', 'species subgroup', 'species group'}
ABUNDANCE = 'abundance'
COUNTS = 'estimated counts'


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest_file(path):
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def digest_records(records):
    # Sort individual hashes, preserving duplicate records but ignoring order.
    return hashlib.sha256(b''.join(sorted(records))).hexdigest()


def fastq_snapshot(path):
    hashes = []
    with path.open('rb') as handle:
        while True:
            header = handle.readline()
            if not header:
                break
            seq, plus, qual = [handle.readline().rstrip(b'\r\n') for _ in range(3)]
            require(header.startswith(b'@') and plus.startswith(b'+') and seq
                    and len(seq) == len(qual), f'Malformed FASTQ: {path}')
            record = b'\n'.join([header.rstrip(b'\r\n'), seq, qual])
            hashes.append(hashlib.sha256(record).digest())
    return {'reads': len(hashes), 'sha256': digest_records(hashes)}


def bed_snapshot(path):
    hashes = []
    with path.open('rb') as handle:
        for line in handle:
            line = line.rstrip(b'\r\n')
            if line:
                hashes.append(hashlib.sha256(line).digest())
    return {'rows': len(hashes), 'sha256': digest_records(hashes)}


def read_tsv(path, numeric):
    with path.open(newline='', encoding='utf-8') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        columns = reader.fieldnames or []
        require('tax_id' in columns and set(numeric) <= set(columns), f'Missing columns: {path}')
        require(len(columns) == len(set(columns)), f'Duplicate columns: {path}')
        rows = {}
        for row in reader:
            require(None not in row and None not in row.values(), f'Malformed TSV row: {path}')
            tax = row.pop('tax_id')
            require(tax and tax not in rows, f'Missing or duplicate tax_id {tax}: {path}')
            for col in numeric:
                value = row[col]
                # Emu's outer join leaves absent taxa/sample combinations blank.
                row[col] = float(value) if value != '' else None
                require(row[col] is None or (math.isfinite(row[col]) and row[col] >= 0),
                        f'Invalid numeric value for {tax}/{col}: {path}')
            rows[tax] = row
    require(bool(rows), f'Empty table: {path}')
    return {'columns': sorted(columns), 'rows': rows}


def close(a, b):
    return math.isclose(a, b, rel_tol=1e-5, abs_tol=1e-10)


def compare(actual, expected, label='results'):
    if isinstance(expected, dict):
        require(isinstance(actual, dict), f'Type differs at {label}')
        require(actual.keys() == expected.keys(),
                f'Keys differ at {label}: missing={sorted(expected.keys()-actual.keys())}, extra={sorted(actual.keys()-expected.keys())}')
        for key in expected:
            compare(actual[key], expected[key], f'{label}/{key}')
    elif isinstance(expected, float):
        require(isinstance(actual, (float, int)) and close(actual, expected),
                f'Value differs at {label}: expected {expected}, got {actual}')
    else:
        require(actual == expected, f'Value differs at {label}: expected {expected}, got {actual}')


def verify_merge(table, samples, metric, path):
    columns = set(table['columns']) - RANKS
    require(columns == set(samples), f'Incorrect sample columns in {path}: {columns} != {set(samples)}')
    taxa = set().union(*(set(t['rows']) for t in samples.values()))
    require(set(table['rows']) == taxa, f'Incorrect taxon set in {path}')
    for sample, source in samples.items():
        for tax, merged in table['rows'].items():
            original = source['rows'].get(tax)
            expected = original[metric] if original else 0.0
            observed = merged[sample]
            require(expected is not None and close(observed if observed is not None else 0.0, expected),
                    f'Merged value mismatch: {path}, {sample}, {tax}: {observed} != {expected}')


def snapshot(out, fixtures, threshold, kind, require_threshold=False):
    result = {'inputs': {}, 'sequence_outputs': {}, 'tables': {}}
    for path in sorted(fixtures.glob('*.fastq')):
        result['inputs'][path.name] = digest_file(path)
    require(bool(result['inputs']), 'No fixture FASTQs')
    for folder, glob, reader in [
            ('01_filtered_reads', '*.fastq', fastq_snapshot),
            ('02_bed_files', '*.bed*', bed_snapshot),
            ('03_split_bed_files', '*.bed', bed_snapshot),
            ('04_final_fastqs', '*.fastq', fastq_snapshot)]:
        paths = sorted((out / folder).glob(glob))
        require(bool(paths), f'No expected files in {out / folder}')
        for path in paths:
            result['sequence_outputs'][str(path.relative_to(out))] = reader(path)
    final = sorted((out / '04_final_fastqs').glob('*.fastq'))
    require(all(result['sequence_outputs'][str(p.relative_to(out))]['reads'] > 0 for p in final),
            'Empty final FASTQ: use fixtures with successful demultiplexing')
    merged_path = out / '07_emu-combined-tax_id.tsv'
    counts_path = out / '07_emu-combined-tax_id-counts.tsv'
    if kind == 'skip':
        for path in [out / '05_emu_abundance', out / '06_abundance_tables', merged_path, counts_path]:
            require(not path.exists(), f'Unexpected output for --skip_emu: {path}')
        return result
    require(len(final) >= 2, 'Use fixtures yielding at least two samples to test merging')
    all_source = list((out / '05_emu_abundance').rglob('*_rel-abundance*.tsv'))
    selected = list((out / '06_abundance_tables').glob('*.tsv'))
    require(len(selected) == len(final), 'Number of collected tables differs from final FASTQs (possible ignored Emu failure)')
    samples = {}
    expected_names = set()
    for fastq in final:
        sample = fastq.stem
        standard = [p for p in all_source if p.name == f'{sample}_rel-abundance.tsv']
        candidates = [p for p in all_source if p.name.startswith(f'{sample}_rel-abundance-threshold-')]
        require(len(standard) == 1, f'Missing or duplicate Emu standard table for {sample}')
        if candidates:
            require(len(candidates) == 1, f'Multiple threshold files for {sample}')
            match = re.search(r'_rel-abundance-threshold-([0-9.eE+-]+)\.tsv$', candidates[0].name)
            require(match is not None and float(match.group(1)) == threshold, f'Wrong threshold for {sample}')
            source = candidates[0]
        else:
            # Emu uses its standard table when its internal cutoff is stricter.
            source = standard[0]
            print(f'  NOTE {sample}: standard Emu table (no threshold-specific file)')
        expected_names.add(source.name)
        collected = out / '06_abundance_tables' / source.name
        require(collected.is_file() and digest_file(collected) == digest_file(source),
                f'Incorrect or missing collected table: {collected}')
        metrics = [ABUNDANCE, COUNTS] if kind == 'full' else [ABUNDANCE]
        table = read_tsv(collected, metrics)
        require((COUNTS in table['columns']) == (kind == 'full'), f'Incorrect counts option in {collected}')
        require(all(row[metric] is not None for row in table['rows'].values() for metric in metrics),
                f'Missing numeric entries in {collected}')
        for raw in [standard[0]] + candidates:
            result['tables'][str(raw.relative_to(out))] = read_tsv(raw, metrics)
        samples[sample] = table
        result['tables'][str(collected.relative_to(out))] = table
    require({p.name for p in selected} == expected_names, 'Unexpected collected table names')
    if require_threshold:
        require(any('_rel-abundance-threshold-' in name for name in expected_names),
                'Custom threshold test did not exercise threshold-specific selection. Use a deeper 2bc fixture with a lower internal Emu cutoff.')
    merged = read_tsv(merged_path, samples.keys())
    verify_merge(merged, samples, ABUNDANCE, merged_path)
    result['tables'][merged_path.name] = merged
    if kind == 'full':
        counts = read_tsv(counts_path, samples.keys())
        verify_merge(counts, samples, COUNTS, counts_path)
        result['tables'][counts_path.name] = counts
    else:
        require(not counts_path.exists(), 'Merged counts table should not exist')
    return result


def verify_trace(path, kind, cached):
    with path.open(newline='', encoding='utf-8') as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    expected = {'filtering', 'bed', 'split_bed', 'generate_fastq'}
    if kind != 'skip':
        expected |= {'emu', 'collect_abundance_tables', 'merge_abundance_tables'}
    observed = {row['name'].split(' (')[0] for row in rows}
    require(observed == expected, f'Unexpected processes in {path}: {observed}')
    allowed = {'CACHED'} if cached else {'COMPLETED'}
    for row in rows:
        require(row['status'] in allowed, f"Task {row['name']} has status {row['status']}, expected {allowed}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('out', type=Path)
    parser.add_argument('fixtures', type=Path)
    parser.add_argument('reference', type=Path)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument('--record', action='store_true')
    action.add_argument('--check', action='store_true')
    parser.add_argument('--threshold', type=float, required=True)
    parser.add_argument('--kind', choices=['full', 'skip', 'no-counts'], required=True)
    parser.add_argument('--trace', type=Path, required=True)
    parser.add_argument('--cached', action='store_true')
    parser.add_argument('--require-threshold-table', action='store_true')
    args = parser.parse_args()
    verify_trace(args.trace, args.kind, args.cached)
    actual = snapshot(args.out, args.fixtures, args.threshold, args.kind, args.require_threshold_table)
    if args.record:
        with args.reference.open('x', encoding='utf-8') as handle:
            json.dump(actual, handle, indent=2, sort_keys=True, allow_nan=False)
            handle.write('\n')
    else:
        compare(actual, json.loads(args.reference.read_text(encoding='utf-8')))
    print(f'  Validated {args.out.name}: {len(actual["sequence_outputs"])} sequence/BED files, {len(actual["tables"])} tables')


if __name__ == '__main__':
    try:
        main()
    except (ValueError, OSError, KeyError, TypeError) as error:
        print(f'FAIL: {error}', file=sys.stderr)
        sys.exit(1)
