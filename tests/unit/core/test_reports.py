# Unit tests for viral_ngs.reports

import argparse
import csv
import os

import pysam

import viral_ngs.core.file
from viral_ngs import reports

# Small aligned BAM: one 8,471 bp reference, a few hundred reads and one unmapped read.
IN_BAM = os.path.join(viral_ngs.core.file.get_test_input_path(), 'TestPerSample', 'in.oneunmapped.bam')


def _run_plot_coverage(tmp_path, *extra_args):
    out_plot = str(tmp_path / 'coverage.png')
    out_summary = str(tmp_path / 'coverage.tsv')
    parser = reports.parser_plot_coverage(argparse.ArgumentParser())
    args = parser.parse_args([IN_BAM, out_plot, '--outSummary', out_summary, *extra_args])
    args.func_main(args)
    assert os.path.getsize(out_plot) > 0
    with open(out_summary) as inf:
        return list(csv.reader(inf, delimiter='\t'))


def _expected_depths_with_duplicates(bam_path):
    '''Per-position depth the way `bedtools genomecov -d` counts it: every mapped
    alignment counts at its aligned reference bases, duplicates included. Deleted
    bases are not counted (this BAM has a read with a 1 bp deletion).'''
    with pysam.AlignmentFile(bam_path, 'rb') as bam:
        depths = {name: [0] * length for name, length in zip(bam.references, bam.lengths)}
        for read in bam:
            if read.is_unmapped:
                continue
            for start, end in read.get_blocks():
                for pos in range(start, end):
                    depths[read.reference_name][pos] += 1
    return depths


def test_plot_coverage_counts_duplicates_at_every_position(tmp_path):
    rows = _run_plot_coverage(tmp_path)
    expected = _expected_depths_with_duplicates(IN_BAM)

    assert [r[0] for r in rows] == [name for name, d in expected.items() for _ in d]
    assert [int(r[1]) for r in rows] == [pos for d in expected.values() for pos in range(1, len(d) + 1)]
    assert [int(r[2]) for r in rows] == [depth for d in expected.values() for depth in d]
    assert sum(int(r[2]) for r in rows) > 0


def test_plot_coverage_only_non_duplicates_reports_every_position(tmp_path):
    rows = _run_plot_coverage(tmp_path, '--plotOnlyNonDuplicates')
    with pysam.AlignmentFile(IN_BAM, 'rb') as bam:
        total_length = sum(bam.lengths)
    assert len(rows) == total_length
    assert sum(int(r[2]) for r in rows) > 0
