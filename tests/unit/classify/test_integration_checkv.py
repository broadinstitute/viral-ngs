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


@pytest.mark.slow
@pytest.mark.skipif(not os.environ.get('VIRAL_NGS_CHECKV_DB'), reason='Set VIRAL_NGS_CHECKV_DB to a prepared DB v1.5')
def test_checkv_real_database_preserves_genomad_ids_and_matches_empty_schemas(tmp_path):
    import csv
    from Bio import SeqIO

    import viral_ngs.classify.checkv as checkv
    import viral_ngs.core.file as util_file
    from tests.unit.classify.test_checkv import HEADERS

    base = pathlib.Path(util_file.get_test_input_path())
    sources = [
        base / 'ebola.fasta', base / 'TestOrderAndOrient/ref.influenza.fasta',
        base / 'TestCheckV/host_flanked.fna',
    ]
    records = [next(SeqIO.parse(path, 'fasta')) for path in sources]
    records[1].id += '|provirus_1_2341'
    records[1].description = records[1].id
    fasta = tmp_path / 'viral_contigs.fna'
    SeqIO.write(records, fasta, 'fasta')
    output = tmp_path / 'results'
    checkv.CheckV().end_to_end(fasta, os.environ['VIRAL_NGS_CHECKV_DB'], output, num_threads=1)
    for filename, expected in HEADERS.items():
        with (output / filename).open() as handle:
            assert handle.readline() == expected
    with (output / 'quality_summary.tsv').open() as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    assert {row['contig_id'] for row in rows} == {record.id for record in records}
    assert {row['checkv_quality'] for row in rows} <= {
        'Complete', 'High-quality', 'Medium-quality', 'Low-quality', 'Not-determined',
    }
    host_flanked = next(row for row in rows if row['contig_id'] == 'UHGV-0000346')
    assert host_flanked['provirus'] == 'Yes'
    assert 0 < int(host_flanked['proviral_length']) < len(records[2])
    proviruses = list(SeqIO.parse(output / 'proviruses.fna', 'fasta'))
    assert any(record.id.startswith('UHGV-0000346_') for record in proviruses)


@pytest.mark.slow
@pytest.mark.skipif(not os.environ.get('VIRAL_NGS_CHECKV_DB'), reason='Set VIRAL_NGS_CHECKV_DB to a prepared DB v1.5')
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
