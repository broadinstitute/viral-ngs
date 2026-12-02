# Integration tests for kallisto
import argparse
import csv
import gzip
import io
import os
import platform
import subprocess
from pathlib import Path

import anndata
import numpy as np
import pytest

from viral_ngs import metagenomics
from viral_ngs.classify import kallisto
from viral_ngs.core import file as util_file
from viral_ngs.core import picard
# Skip all tests on ARM platforms - kallisto is x86-only in this build configuration
IS_ARM = platform.machine() in ('arm64', 'aarch64')
pytestmark = pytest.mark.skipif(IS_ARM, reason="kallisto requires x86-only bioconda packages (not available on ARM)")


@pytest.fixture(scope='module')
def kallisto_inputs():
    base = os.path.join(util_file.get_test_input_path(), 'TestKallisto')
    fastq = os.path.join(base, 'SRR12340077.2.sample.fastq.gz')
    index = os.path.join(base, 'palmdb.corona.idx')
    t2g = os.path.join(base, 'palmdb_clustered_t2g.txt')
    ref_fasta = os.path.join(base, 'palmdb_rdrp_seqs.corona.fa')
    for path in (fastq, index, t2g, ref_fasta):
        if not os.path.exists(path):
            pytest.skip(f"Required kallisto test input missing: {path}")
    return {'fastq': fastq, 'index': index, 't2g': t2g, 'ref_fasta': ref_fasta}


@pytest.fixture(scope='module')
def kallisto_bam(tmp_path_factory, kallisto_inputs):
    workdir = tmp_path_factory.mktemp('kallisto_input_bam')
    bam_path = Path(workdir) / 'input.bam'
    try:
        picard_tool = picard.FastqToSamTool()
        picard_tool.execute(kallisto_inputs['fastq'], None, 'kallisto_sample', str(bam_path))
    except Exception as exc:
        pytest.skip(f"Unable to create BAM for kallisto tests: {exc}")
    return str(bam_path)


@pytest.fixture(scope='module')
def kallisto_count_result(tmp_path_factory, kallisto_inputs, kallisto_bam):
    workdir = tmp_path_factory.mktemp('kallisto_count')
    out_dir = Path(workdir) / 'counts'
    out_dir.mkdir()
    argv = [
        '--index', kallisto_inputs['index'],
        '--t2g', kallisto_inputs['t2g'],
        '--kmer_len', '31',
        '--technology', 'bulk',
        '--out_dir', str(out_dir),
        '--sample-id', 'count-sample',
        '--threads', '4',
        kallisto_bam,
    ]
    _run_metagenomics(metagenomics.parser_kallisto, argv, cwd=str(workdir))
    h5ad_file = out_dir / 'adata.h5ad'
    counts_tsv = out_dir / 'counts.tsv'
    assert h5ad_file.exists(), f"No top-level h5ad produced at {h5ad_file}"
    assert counts_tsv.exists(), f"No counts TSV produced at {counts_tsv}"
    return {
        'workdir': Path(workdir),
        'out_dir': out_dir,
        'h5ad': h5ad_file,
        'counts_tsv': counts_tsv,
    }


@pytest.fixture(scope='module')
def kallisto_ref_result(tmp_path_factory, kallisto_inputs):
    workdir = tmp_path_factory.mktemp('kallisto_ref')
    out_dir = Path(workdir) / 'ref'
    out_dir.mkdir()
    idx_path = out_dir / 'index.idx'
    fasta_path = Path(kallisto_inputs['ref_fasta'])
    argv = [
        '--index', str(idx_path),
        '--workflow', 'custom',
        '--kmer_len', '31',
        '--protein',
        '--threads', '2',
        str(fasta_path),
    ]
    _run_metagenomics(metagenomics.parser_kallisto_build, argv, cwd=str(workdir))
    assert idx_path.exists(), f"Index not created at {idx_path}"
    return {'workdir': Path(workdir), 'index': idx_path}


def _run_metagenomics(parser_fn, argv, cwd=None):
    parser = parser_fn(argparse.ArgumentParser())
    args = parser.parse_args(argv)
    prev_cwd = os.getcwd()
    try:
        if cwd:
            os.chdir(cwd)
        args.func_main(args)
    finally:
        if cwd:
            os.chdir(prev_cwd)


def test_kallisto_help_reports_usage():
    parser = metagenomics.parser_kallisto(argparse.ArgumentParser())
    help_str = parser.format_help()
    assert '--index' in help_str
    assert '--t2g' in help_str
    assert 'kallisto_out' in help_str


def test_kallisto_count_produces_h5ad_and_counts_tsv(kallisto_count_result):
    adata = anndata.read_h5ad(str(kallisto_count_result['h5ad']))
    assert adata.shape[0] > 0
    assert float(adata.X.sum()) >= 0
    with open(kallisto_count_result['counts_tsv']) as inf:
        rows = list(csv.DictReader(inf, delimiter='\t'))
    assert rows
    assert set(rows[0]) == {'sample_id', 'db_hit_id', 'count'}
    assert {row['sample_id'] for row in rows} == {'count-sample'}
    assert sum(int(row['count']) for row in rows) == int(adata.X.sum())


def test_kallisto_count_output_feeds_top_taxa_report(kallisto_count_result):
    out_report = kallisto_count_result['workdir'] / 'top_taxa.tsv'

    _run_metagenomics(
        metagenomics.parser_kallisto_top_taxa,
        [str(kallisto_count_result['counts_tsv']), str(out_report)],
        cwd=str(kallisto_count_result['workdir']),
    )

    counts_by_hit = {}
    with open(kallisto_count_result['counts_tsv']) as inf:
        for row in csv.DictReader(inf, delimiter='\t'):
            counts_by_hit[row['db_hit_id']] = counts_by_hit.get(row['db_hit_id'], 0) + int(row['count'])

    with open(out_report) as inf:
        report_rows = list(csv.DictReader(inf, delimiter='\t'))

    assert report_rows
    assert set(report_rows[0]) == {
        'focal_taxon_name',
        'focal_taxon_count',
        'palmdb_id',
        'hit_id',
        'hit_lowest_taxa_name',
        'hit_reads',
        'pct_of_focal',
    }
    assert {
        row['palmdb_id']: int(row['hit_reads'])
        for row in report_rows
    } == counts_by_hit
    assert {row['focal_taxon_count'] for row in report_rows} == {str(sum(counts_by_hit.values()))}
    assert all(float(row['pct_of_focal']) >= 0.0 for row in report_rows)


def _kb_extract_reference(fastq, index, t2g, targets, work_dir, protein, sample_id, taxonomy_map, taxonomy_level):
    work_dir = Path(work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)
    cmd = ['kb', 'extract', '-i', index, '-g', t2g, '-ts', *targets, '-t', '2', '-o', str(work_dir)]
    if protein:
        cmd.append('--aa')
    cmd.append(fastq)
    subprocess.run(
        cmd,
        check=True,
        capture_output=True,
        text=True,
        env=dict(os.environ, PANDAS_FUTURE_INFER_STRING='0'),
    )

    tax_map = kallisto.Kallisto._load_id_to_tax_map(taxonomy_map, taxonomy_level)
    read_hits_buf = io.StringIO()
    summary_buf = io.StringIO()
    read_hits_writer = csv.writer(read_hits_buf, delimiter='\t', lineterminator='\n')
    summary_writer = csv.writer(summary_buf, delimiter='\t', lineterminator='\n')
    read_hits_writer.writerow(kallisto.Kallisto.READ_HITS_HEADER)
    summary_writer.writerow(kallisto.Kallisto.SUMMARY_HEADER)

    for target in sorted(targets):
        target_dir = os.path.join(str(work_dir), target)
        if not os.path.isdir(target_dir):
            continue
        taxonomy_lineage, taxonomy_name = kallisto.Kallisto._taxonomy_for_hit(
            target, tax_map, taxonomy_map is not None
        )
        for root, dirs, filenames in os.walk(target_dir):
            dirs[:] = sorted(dirs)
            for filename in sorted(filenames):
                if filename.lower().endswith('.fastq.gz'):
                    fastq_path = os.path.join(root, filename)
                    for read_id, sequence_length in kallisto.Kallisto._iter_fastq_records(fastq_path):
                        read_hits_writer.writerow((read_id, target))
                        summary_writer.writerow(
                            (sample_id, read_id, target, taxonomy_lineage, taxonomy_name, sequence_length)
                        )

    return summary_buf.getvalue(), read_hits_buf.getvalue()


@pytest.mark.parametrize('input_kind', ['fastq', 'bam'])
@pytest.mark.parametrize('protein', [False, True])
def test_summary_and_extract_match_kb_extract(tmp_path, kallisto_inputs, kallisto_bam, input_kind, protein):
    reads = kallisto_inputs['fastq'] if input_kind == 'fastq' else kallisto_bam
    taxonomy_map = tmp_path / 'taxonomy.csv'
    taxonomy_map.write_text(
        'palmDB_ID,palmDB_ID,tax_level_1,tax_level_2,strand\n'
        'u100031,u100031,Viruses,Coronaviridae,+\n'
    )

    count_dir = tmp_path / 'count'
    summary_dir = tmp_path / 'summary'
    extract_dir = tmp_path / 'extract'

    count_argv = [
        '--index', kallisto_inputs['index'],
        '--t2g', kallisto_inputs['t2g'],
        '--technology', 'bulk',
        '--parity', 'single',
        '--sample-id', 'parity-sample',
        '--threads', '2',
        '--out_dir', str(count_dir),
    ]
    if protein:
        count_argv.append('--protein')
    count_argv.append(reads)
    _run_metagenomics(metagenomics.parser_kallisto, count_argv, cwd=str(tmp_path))

    shared_argv = [
        '--bus', str(count_dir / 'output.bus'),
        '--ecmap', str(count_dir / 'matrix.ec'),
        '--txnames', str(count_dir / 'transcripts.txt'),
        '--read-order', str(count_dir / 'read_order.json'),
        '--h5ad', str(count_dir / 'adata.h5ad'),
        '--t2g', kallisto_inputs['t2g'],
        '--threshold', '1',
    ]
    _run_metagenomics(
        metagenomics.parser_kallisto_read_summary,
        shared_argv + [
            '--out_dir', str(summary_dir),
            '--sample-id', 'parity-sample',
            '--id-to-tax-map', str(taxonomy_map),
            '--taxonomy-level', 'deepest',
            reads,
        ],
        cwd=str(tmp_path),
    )
    _run_metagenomics(
        metagenomics.parser_kallisto_extract,
        shared_argv + ['--out_dir', str(extract_dir), reads],
        cwd=str(tmp_path),
    )

    targets = kallisto.Kallisto().extract_hit_ids_from_h5ad(str(count_dir / 'adata.h5ad'), threshold=1)
    if not targets:
        assert (summary_dir / 'summary.tsv').read_text() == (
            'SAMPLE_ID\tREAD_ID\tDB_ID\tTAXONOMY_LINEAGE\tTAXONOMY_NAME\tSEQUENCE_LENGTH\n'
        )
        assert (summary_dir / 'read_hits.tsv').read_text() == 'read_id\tdb_hit_id\n'
        assert os.listdir(extract_dir) == []
        assert not protein
        return

    kb_dir = tmp_path / 'kb'
    if input_kind == 'fastq':
        ref_summary, ref_read_hits = _kb_extract_reference(
            kallisto_inputs['fastq'],
            kallisto_inputs['index'],
            kallisto_inputs['t2g'],
            targets,
            kb_dir,
            protein,
            'parity-sample',
            str(taxonomy_map),
            'deepest',
        )
    else:
        with kallisto.Kallisto()._count_fastq(kallisto_bam) as fq:
            ref_summary, ref_read_hits = _kb_extract_reference(
                fq,
                kallisto_inputs['index'],
                kallisto_inputs['t2g'],
                targets,
                kb_dir,
                protein,
                'parity-sample',
                str(taxonomy_map),
                'deepest',
            )

    assert (summary_dir / 'summary.tsv').read_text() == ref_summary
    assert (summary_dir / 'read_hits.tsv').read_text() == ref_read_hits
    assert sorted(os.listdir(extract_dir)) == sorted(targets)
    for target in targets:
        with gzip.open(extract_dir / target / '1.fastq.gz', 'rb') as inf:
            got_bytes = inf.read()
        kb_fastq = kb_dir / target / '1.fastq.gz'
        if kb_fastq.exists():
            with gzip.open(kb_fastq, 'rb') as inf:
                want_bytes = inf.read()
        else:
            want_bytes = b''
        assert got_bytes == want_bytes

    if protein:
        assert len((summary_dir / 'summary.tsv').read_text().splitlines()) > 1


def test_count_with_read_numbers_matches_plain_kb_count(tmp_path, kallisto_inputs):
    new_dir = tmp_path / 'new'
    ref_dir = tmp_path / 'ref'
    _run_metagenomics(
        metagenomics.parser_kallisto,
        [
            '--index', kallisto_inputs['index'],
            '--t2g', kallisto_inputs['t2g'],
            '--technology', 'bulk',
            '--parity', 'single',
            '--protein',
            '--threads', '2',
            '--out_dir', str(new_dir),
            kallisto_inputs['fastq'],
        ],
        cwd=str(tmp_path),
    )
    subprocess.run(
        [
            'kb', 'count',
            '-i', kallisto_inputs['index'],
            '-g', kallisto_inputs['t2g'],
            '-x', 'bulk',
            '--parity', 'single',
            '-t', '2',
            '--h5ad',
            '--aa',
            '-o', str(ref_dir),
            kallisto_inputs['fastq'],
        ],
        check=True,
        capture_output=True,
        text=True,
    )

    ref_h5ads = list((ref_dir / 'counts_unfiltered').glob('*.h5ad'))
    assert len(ref_h5ads) == 1
    ref_ad = anndata.read_h5ad(str(ref_h5ads[0]))
    new_ad = anndata.read_h5ad(str(new_dir / 'adata.h5ad'))
    assert list(new_ad.var_names) == list(ref_ad.var_names)
    new_x = new_ad.X.toarray() if hasattr(new_ad.X, 'toarray') else new_ad.X
    ref_x = ref_ad.X.toarray() if hasattr(ref_ad.X, 'toarray') else ref_ad.X
    assert np.array_equal(new_x, ref_x)


def test_read_summary_rejects_mismatched_reads(tmp_path, kallisto_inputs, kallisto_bam):
    count_dir = tmp_path / 'count'
    _run_metagenomics(
        metagenomics.parser_kallisto,
        [
            '--index', kallisto_inputs['index'],
            '--t2g', kallisto_inputs['t2g'],
            '--technology', 'bulk',
            '--parity', 'single',
            '--protein',
            '--threads', '2',
            '--out_dir', str(count_dir),
            kallisto_inputs['fastq'],
        ],
        cwd=str(tmp_path),
    )
    with pytest.raises(ValueError, match='differ from the reads the count step aligned'):
        _run_metagenomics(
            metagenomics.parser_kallisto_read_summary,
            [
                '--bus', str(count_dir / 'output.bus'),
                '--ecmap', str(count_dir / 'matrix.ec'),
                '--txnames', str(count_dir / 'transcripts.txt'),
                '--read-order', str(count_dir / 'read_order.json'),
                '--h5ad', str(count_dir / 'adata.h5ad'),
                '--t2g', kallisto_inputs['t2g'],
                '--out_dir', str(tmp_path / 'summary'),
                kallisto_bam,
            ],
            cwd=str(tmp_path),
        )


def test_kallisto_ref_builds_index(kallisto_ref_result):
    assert kallisto_ref_result['index'].stat().st_size > 0
