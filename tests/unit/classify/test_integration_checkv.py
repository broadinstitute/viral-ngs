"""CheckV installation checks and opt-in real database integration tests."""
import gzip
import os
import pathlib
import shutil
import subprocess
import sys

import pytest


pytestmark = pytest.mark.skipif(not shutil.which('checkv'), reason='CheckV executable is not installed')


@pytest.mark.parametrize('arguments', [
    ['--version'], ['--help'], ['end_to_end', '--help'],
])
def test_checkv_cli_is_runnable(arguments):
    result = subprocess.run(['checkv'] + arguments, capture_output=True, text=True, check=True)
    assert 'checkv' in (result.stdout + result.stderr).lower()


@pytest.mark.parametrize('command', [['diamond', 'version'], ['hmmsearch', '-h']])
def test_checkv_external_dependencies_are_executable(command):
    subprocess.run(command, capture_output=True, text=True, check=True)


def test_checkv_compiled_python_dependencies_import():
    subprocess.run(
        [sys.executable, '-c', 'import kcounter, pyrodigal_gv'],
        capture_output=True, text=True, check=True,
    )


requires_real_db = pytest.mark.skipif(
    not os.environ.get('VIRAL_NGS_CHECKV_DB'), reason='Set VIRAL_NGS_CHECKV_DB to a prepared DB v1.5',
)

# Expected values for TestCheckV/host_flanked.fna with DB v1.5 and DIAMOND
# 2.0.4. Under DIAMOND 2.2.x, CheckV 1.1.1 mis-groups interleaved hits and
# reports 96.97% alone or 98.86% in this test's mixed input. CheckV's packaged
# ground truth (100.0%, top hit CheckV-034352) reflects that interleaving.
HOST_FLANKED_EXPECTED = {
    'quality_summary.tsv': {
        'contig_length': '7028', 'provirus': 'Yes', 'proviral_length': '4899',
        'gene_count': '10', 'viral_genes': '6', 'host_genes': '1',
        'checkv_quality': 'High-quality', 'miuvig_quality': 'High-quality',
        'completeness': '96.83', 'completeness_method': 'AAI-based (high-confidence)',
        'contamination': '30.29', 'kmer_freq': '1.0',
    },
    'completeness.tsv': {
        'aai_confidence': 'high', 'aai_top_hit': 'CheckV-027556',
    },
    'contamination.tsv': {
        'region_types': 'viral,host', 'region_coords_bp': '1-4899,4900-7028',
    },
}


def _rows(path):
    import csv
    with open(path) as handle:
        return {row['contig_id']: row for row in csv.DictReader(handle, delimiter='\t')}


def _differing_fields(a, b):
    """Fields that differ beyond floating-point noise; a missing row only matches another."""
    import math
    if a is None or b is None:
        return {} if a is b else {'row': (a, b)}
    differing = {}
    for key in a.keys() | b.keys():
        x, y = a.get(key), b.get(key)
        if x == y:
            continue
        try:
            if math.isclose(float(x), float(y), rel_tol=1e-9):
                continue
        except (TypeError, ValueError):
            pass
        differing[key] = (x, y)
    return differing


@pytest.fixture(scope='module')
def real_mixed_run(tmp_path_factory):
    """One real CheckV run over an RNA virus, a segment, a host-flanked contig and a no-gene contig."""
    from Bio import SeqIO

    import viral_ngs.classify.checkv as checkv
    import viral_ngs.core.file as util_file

    base = pathlib.Path(util_file.get_test_input_path())
    sources = [
        base / 'ebola.fasta', base / 'TestOrderAndOrient/ref.influenza.fasta',
        base / 'TestCheckV/host_flanked.fna', base / 'TestCheckV/no_genes.fna',
    ]
    records = [next(SeqIO.parse(path, 'fasta')) for path in sources]
    records[1].id += '|provirus_1_2341'
    records[1].description = records[1].id
    work = tmp_path_factory.mktemp('checkv_real_mixed')
    fasta = work / 'viral_contigs.fna'
    SeqIO.write(records, fasta, 'fasta')
    output = work / 'results'
    checkv.CheckV().end_to_end(fasta, os.environ['VIRAL_NGS_CHECKV_DB'], output, num_threads=1)
    return records, output


@pytest.mark.slow
@requires_real_db
def test_checkv_real_database_preserves_genomad_ids_and_matches_empty_schemas(real_mixed_run):
    from Bio import SeqIO

    from tests.unit.classify.test_checkv import HEADERS

    records, output = real_mixed_run
    for filename, expected in HEADERS.items():
        with (output / filename).open() as handle:
            assert handle.readline() == expected
    rows = _rows(output / 'quality_summary.tsv')
    assert set(rows) == {record.id for record in records}
    assert {row['checkv_quality'] for row in rows.values()} <= {
        'Complete', 'High-quality', 'Medium-quality', 'Low-quality', 'Not-determined',
    }
    proviruses = list(SeqIO.parse(output / 'proviruses.fna', 'fasta'))
    assert any(record.id.startswith('UHGV-0000346_') for record in proviruses)


@pytest.mark.slow
@requires_real_db
def test_checkv_real_host_flanked_contig_matches_expected_values(real_mixed_run):
    _, output = real_mixed_run
    for filename, expected in HOST_FLANKED_EXPECTED.items():
        actual = _rows(output / filename)['UHGV-0000346']
        assert {key: actual[key] for key in expected} == expected, filename


@pytest.mark.slow
@requires_real_db
def test_checkv_real_results_do_not_depend_on_other_contigs(real_mixed_run, tmp_path):
    # CheckV 1.1.1 assumes each contig's DIAMOND hits are contiguous; DIAMOND
    # 2.2.x interleaves them, which makes this contig's results change here.
    import viral_ngs.classify.checkv as checkv
    import viral_ngs.core.file as util_file

    _, mixed_output = real_mixed_run
    fasta = pathlib.Path(util_file.get_test_input_path()) / 'TestCheckV/host_flanked.fna'
    output = tmp_path / 'results'
    checkv.CheckV().end_to_end(fasta, os.environ['VIRAL_NGS_CHECKV_DB'], output, num_threads=1, remove_tmp=True)
    for filename in ('quality_summary.tsv', 'completeness.tsv', 'contamination.tsv', 'complete_genomes.tsv'):
        alone = _rows(output / filename).get('UHGV-0000346')
        mixed = _rows(mixed_output / filename).get('UHGV-0000346')
        assert _differing_fields(alone, mixed) == {}, filename


@pytest.mark.slow
@requires_real_db
def test_checkv_real_no_gene_input_matches_checkv_semantics(real_mixed_run, tmp_path):
    # Alone, a contig with no predicted genes makes CheckV 1.1.1 fail. The
    # wrapper must report exactly what CheckV reports for it in mixed input.
    import viral_ngs.classify.checkv as checkv
    import viral_ngs.core.file as util_file
    from tests.unit.classify.test_checkv import HEADERS

    _, mixed_output = real_mixed_run
    fasta = pathlib.Path(util_file.get_test_input_path()) / 'TestCheckV/no_genes.fna'
    output = tmp_path / 'results'
    checkv.CheckV().end_to_end(fasta, os.environ['VIRAL_NGS_CHECKV_DB'], output, num_threads=1, remove_tmp=True)
    for filename, header in HEADERS.items():
        assert (output / filename).read_text().splitlines()[0] + '\n' == header
        expected = _rows(mixed_output / filename).get('no_genes_contig')
        assert _rows(output / filename).get('no_genes_contig') == expected, filename
    assert _rows(output / 'quality_summary.tsv')['no_genes_contig']['checkv_quality'] == 'Not-determined'
    assert (output / 'viruses.fna').read_text() == fasta.read_text()
    assert (output / 'proviruses.fna').read_bytes() == b''
    assert not (output / 'tmp').exists()


@pytest.mark.slow
@requires_real_db
def test_checkv_real_cli_handles_gzip_and_shell_unsafe_paths(tmp_path):
    from Bio import SeqIO

    import viral_ngs.core.file as util_file

    unusual = tmp_path / 'paths (batch);$sample'
    unusual.mkdir()
    database = unusual / 'database'
    database.symlink_to(os.environ['VIRAL_NGS_CHECKV_DB'], target_is_directory=True)
    fasta = unusual / 'contigs.fna.gz'
    source = pathlib.Path(util_file.get_test_input_path()) / 'TestCheckV/host_flanked.fna'
    with gzip.open(fasta, 'wt') as handle:
        handle.write(source.read_text())
    output = unusual / 'results'
    quality = unusual / 'exports' / 'quality.tsv'
    viruses = unusual / 'exports' / 'viruses.fna'
    proviruses = unusual / 'exports' / 'proviruses.fna'
    subprocess.run([
        sys.executable, '-m', 'viral_ngs.metagenomics', 'checkv',
        *(str(path.relative_to(tmp_path)) for path in (fasta, database, output)),
        '--threads', '1',
        '--removeTmp', '--restart', '--quiet',
        '--outQualitySummary', str(quality), '--outVirusesFasta', str(viruses),
        '--outProvirusesFasta', str(proviruses),
    ], cwd=tmp_path, check=True)
    for exported, filename in ((quality, 'quality_summary.tsv'), (viruses, 'viruses.fna'),
                               (proviruses, 'proviruses.fna')):
        assert exported.read_bytes() == (output / filename).read_bytes()
    assert not (output / 'tmp').exists()
    assert any(record.id.startswith('UHGV-0000346_') for record in SeqIO.parse(proviruses, 'fasta'))
