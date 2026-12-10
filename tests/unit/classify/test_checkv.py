"""Behavioral contracts for the CheckV wrapper and metagenomics CLI."""
import argparse
import gzip
import importlib
import os
import pathlib
import subprocess
from unittest.mock import patch

import pytest

import viral_ngs.core as core
import viral_ngs.core.file as util_file
from viral_ngs import metagenomics


# CheckV 1.1.1 release fixture headers, verified against a real DB v1.5 run.
HEADERS = {
    'quality_summary.tsv': (
        'contig_id\tcontig_length\tprovirus\tproviral_length\tgene_count\t'
        'viral_genes\thost_genes\tcheckv_quality\tmiuvig_quality\tcompleteness\t'
        'completeness_method\tcontamination\tkmer_freq\twarnings\n'
    ),
    'contamination.tsv': (
        'contig_id\tcontig_length\ttotal_genes\tviral_genes\thost_genes\tprovirus\t'
        'proviral_length\thost_length\tregion_types\tregion_lengths\tregion_coords_bp\t'
        'region_coords_genes\tregion_viral_genes\tregion_host_genes\n'
    ),
    'completeness.tsv': (
        'contig_id\tcontig_length\tviral_length\taai_expected_length\taai_completeness\t'
        'aai_confidence\taai_error\taai_num_hits\taai_top_hit\taai_id\taai_af\t'
        'hmm_completeness_lower\thmm_completeness_upper\thmm_num_hits\tkmer_freq\n'
    ),
    'complete_genomes.tsv': (
        'contig_id\tcontig_length\tkmer_freq\tprediction_type\tconfidence_level\t'
        'confidence_reason\trepeat_length\trepeat_count\trepeat_n_freq\t'
        'repeat_mode_base_freq\trepeat_seq\n'
    ),
}
OUTPUTS = tuple(HEADERS) + ('viruses.fna', 'proviruses.fna')
DB_FILES = (
    'genome_db/checkv_reps.dmnd',
    'genome_db/checkv_reps.tsv',
    'genome_db/checkv_error.tsv',
    'hmm_db/checkv_hmms.tsv',
    'hmm_db/genome_lengths.tsv',
    'hmm_db/checkv_hmms/000.hmm',
)


@pytest.fixture
def tool(tmp_path, monkeypatch):
    # Import inside the fixture so the initial red run still collects CLI tests.
    checkv = importlib.import_module('viral_ngs.classify.checkv')
    # The repository's autouse TMPDIR includes parametrization brackets. Keep
    # positive tests shell-safe; a separate test covers an unsafe TMPDIR.
    monkeypatch.setattr('tempfile.tempdir', str(tmp_path))
    return checkv.CheckV(install_methods=[core.PrexistingUnixCommand('/bin/true')])


@pytest.fixture
def inputs(tmp_path):
    fasta = tmp_path / 'contigs.fna'
    fasta.write_text('>NODE_1|provirus_10_109 description\n' + 'ACGT' * 25 + '\n')
    database = tmp_path / 'database'
    for relative in DB_FILES:
        path = database / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text('database fixture\n')
    return fasta, database, tmp_path / 'results'


@pytest.fixture
def upstream():
    """Simulate successful output creation, while inspecting live path aliases."""
    calls = []

    def run(argv, **kwargs):
        cwd = pathlib.Path(kwargs.get('cwd', os.getcwd()))
        fasta = (cwd / argv[2]).resolve()
        output = (cwd / argv[3]).resolve()
        database = (cwd / argv[argv.index('-d') + 1]).resolve()
        calls.append((argv, fasta, output, database, cwd))
        output.mkdir(parents=True, exist_ok=True)
        for filename in OUTPUTS:
            (output / filename).write_text(HEADERS.get(filename, '>viral_contig\nACGT\n'))

    with patch('subprocess.check_call', side_effect=run) as mocked:
        mocked.calls = calls
        yield mocked


def test_command_is_registered():
    assert 'checkv' in dict(metagenomics.__commands__)


def test_end_to_end_passes_explicit_database_and_resources(tool, inputs, upstream):
    fasta, database, output = inputs
    tool.end_to_end(fasta, database, output, num_threads=1)
    upstream.assert_called_once()
    argv, actual_input, actual_output, actual_db, cwd = upstream.calls[0]
    assert argv[:2] == ['/bin/true', 'end_to_end']
    assert actual_input == fasta
    assert actual_output == output
    assert actual_db == database
    assert argv[argv.index('-t') + 1] == '1'
    assert not cwd.exists(), 'temporary aliases must be cleaned up'


@pytest.mark.parametrize('trimming,flag', [
    ('default', None),
    ('conservative', '--conservative-trimming'),
    ('aggressive', '--aggressive-trimming'),
])
def test_trimming_modes_are_mutually_exclusive(tool, inputs, upstream, trimming, flag):
    tool.end_to_end(*inputs, trimming=trimming)
    argv = upstream.call_args.args[0]
    actual = set(argv) & {'--conservative-trimming', '--aggressive-trimming'}
    assert actual == ({flag} if flag else set())


def test_runtime_flags(tool, inputs, upstream):
    tool.end_to_end(*inputs, remove_tmp=True, restart=True, quiet=True)
    argv = upstream.call_args.args[0]
    assert {'--remove_tmp', '--restart', '--quiet'} <= set(argv)


@pytest.mark.parametrize('threads,expected', [(None, 8), (0, 1), (1000, 8)])
def test_threads_follow_repository_sanitization(tool, inputs, upstream, threads, expected):
    with patch('viral_ngs.core.misc.sanitize_thread_count', return_value=expected) as sanitize:
        tool.end_to_end(*inputs, num_threads=threads)
    sanitize.assert_called_once_with(threads)
    argv = upstream.call_args.args[0]
    assert argv[argv.index('-t') + 1] == str(expected)


@pytest.mark.parametrize('content', ['', '\n \t\n' * 1000, '>no_sequence\n'])
@pytest.mark.parametrize('compressed', [False, True], ids=['plain', 'gzip'])
def test_empty_fasta_writes_complete_output_contract(tool, inputs, content, compressed):
    fasta, database, output = inputs
    if compressed:
        fasta = fasta.with_suffix('.fna.gz')
        with gzip.open(fasta, 'wt') as handle:
            handle.write(content)
    else:
        fasta.write_text(content)
    with patch('subprocess.check_call') as run, \
            patch.object(tool, 'install_and_get_path', side_effect=AssertionError('must not need CheckV')):
        tool.end_to_end(fasta, database, output)
    run.assert_not_called()
    for filename, header in HEADERS.items():
        assert (output / filename).read_text() == header
    assert (output / 'viruses.fna').read_bytes() == b''
    assert (output / 'proviruses.fna').read_bytes() == b''


def test_empty_input_does_not_require_database_index(tool, inputs):
    fasta, database, output = inputs
    fasta.write_text('')
    (database / 'genome_db/checkv_reps.dmnd').unlink()
    with patch('subprocess.check_call') as run:
        tool.end_to_end(fasta, database, output)
    run.assert_not_called()
    assert (output / 'quality_summary.tsv').read_text() == HEADERS['quality_summary.tsv']


@pytest.mark.parametrize('empty', [False, True])
def test_optional_output_paths_are_written(tool, inputs, upstream, tmp_path, empty):
    fasta, database, output = inputs
    if empty:
        fasta.write_text('')
    destinations = {
        'out_quality_summary': tmp_path / 'exports' / 'quality.tsv',
        'out_viruses_fasta': tmp_path / 'exports' / 'viruses.fna',
        'out_proviruses_fasta': tmp_path / 'exports' / 'proviruses.fna',
    }
    tool.end_to_end(fasta, database, output, **destinations)
    for argument, filename in zip(destinations, ('quality_summary.tsv', 'viruses.fna', 'proviruses.fna')):
        assert destinations[argument].read_bytes() == (output / filename).read_bytes()


def test_export_to_original_path_is_a_noop(tool, inputs, upstream):
    tool.end_to_end(*inputs, out_quality_summary=inputs[2] / 'quality_summary.tsv')
    assert (inputs[2] / 'quality_summary.tsv').read_text() == HEADERS['quality_summary.tsv']


@pytest.mark.parametrize('relative', DB_FILES)
def test_missing_database_component_is_rejected_without_mutation(tool, inputs, relative):
    fasta, database, output = inputs
    (database / relative).unlink()
    with patch('subprocess.check_call') as run, pytest.raises(ValueError, match='[Dd]atabase'):
        tool.end_to_end(fasta, database, output)
    run.assert_not_called()
    assert not (database / relative).exists()


def test_missing_diamond_index_has_preparation_instructions(tool, inputs):
    fasta, database, output = inputs
    (database / 'genome_db/checkv_reps.dmnd').unlink()
    with pytest.raises(ValueError, match='diamond makedb'):
        tool.end_to_end(fasta, database, output)


def test_database_directory_must_exist(tool, inputs):
    with pytest.raises(ValueError, match='[Dd]atabase'):
        tool.end_to_end(inputs[0], inputs[1] / 'missing', inputs[2])


def test_input_file_must_exist(tool, inputs):
    with pytest.raises(FileNotFoundError):
        tool.end_to_end(inputs[0].with_name('missing.fna'), inputs[1], inputs[2])


@pytest.mark.parametrize('content', [
    'this is not FASTA\n',
    '>same\nACGT\n>same second description\nACGT\n',
    '>\nACGT\n',
])
def test_malformed_or_duplicate_fasta_is_rejected(tool, inputs, content):
    inputs[0].write_text(content)
    with patch('subprocess.check_call') as run, pytest.raises(ValueError, match='FASTA|[Dd]uplicate'):
        tool.end_to_end(*inputs)
    run.assert_not_called()


def test_invalid_trimming_is_rejected_before_running(tool, inputs):
    with patch('subprocess.check_call') as run, pytest.raises(ValueError, match='trimming'):
        tool.end_to_end(*inputs, trimming='unsupported')
    run.assert_not_called()


def test_external_failure_does_not_produce_exports(tool, inputs, tmp_path):
    export = tmp_path / 'quality.tsv'
    with patch('subprocess.check_call', side_effect=subprocess.CalledProcessError(2, ['checkv'])), \
            pytest.raises(subprocess.CalledProcessError):
        tool.end_to_end(*inputs, out_quality_summary=export)
    assert not export.exists()


def test_zero_exit_without_outputs_is_not_success(tool, inputs):
    # CheckV 1.1.1 has some validation paths that call sys.exit() without a code.
    with patch('subprocess.check_call'), pytest.raises(RuntimeError, match='output'):
        tool.end_to_end(*inputs)


def test_zero_exit_does_not_export_previous_results(tool, inputs, tmp_path):
    output = inputs[2]
    output.mkdir()
    for filename in OUTPUTS:
        (output / filename).write_text('previous result\n')
    export = tmp_path / 'export.tsv'
    with patch('subprocess.check_call'), pytest.raises(RuntimeError, match='output'):
        tool.end_to_end(*inputs, out_quality_summary=export)
    assert not export.exists()


def test_previous_outputs_are_removed_before_checkv_runs(tool, inputs):
    # Freshness must not depend on filesystem timestamp resolution.
    output = inputs[2]
    output.mkdir()
    for filename in OUTPUTS:
        (output / filename).write_text('previous result\n')
    (output / 'tmp').mkdir()

    def run(argv, **kwargs):
        assert [f for f in OUTPUTS if (output / f).exists()] == []
        assert (output / 'tmp').is_dir(), 'intermediates are kept so CheckV can resume'
        for filename in OUTPUTS:
            (output / filename).write_text(HEADERS.get(filename, ''))

    with patch('subprocess.check_call', side_effect=run):
        tool.end_to_end(*inputs)
    assert (output / 'quality_summary.tsv').read_text() == HEADERS['quality_summary.tsv']


def _fail_after_gene_calling(proteins_text, reached_hmmsearch=True):
    """Simulate CheckV 1.1.1 failing in its contamination module's hmmsearch step."""
    def run(argv, **kwargs):
        tmp = pathlib.Path(kwargs['cwd']) / argv[3] / 'tmp'
        tmp.mkdir(parents=True, exist_ok=True)
        (tmp / 'proteins.faa').write_text(proteins_text)
        if reached_hmmsearch:
            (tmp / 'hmmsearch').mkdir(exist_ok=True)
        raise subprocess.CalledProcessError(1, argv)
    return run


@pytest.mark.parametrize('restart', [False, True])
def test_no_predicted_genes_resumes_checkv_with_empty_searches(tool, inputs, upstream, restart):
    calls = []
    complete = upstream.side_effect
    fail = _fail_after_gene_calling('')

    def run(argv, **kwargs):
        calls.append(list(argv))
        if len(calls) == 1:
            fail(argv, **kwargs)
        tmp = inputs[2] / 'tmp'
        for name in ('hmmsearch.txt', 'hmmsearch_checkpoint', 'diamond.tsv', 'diamond_checkpoint'):
            assert (tmp / name).read_bytes() == b'', name
        complete(argv, **kwargs)

    upstream.side_effect = run
    tool.end_to_end(*inputs, restart=restart, remove_tmp=True, out_quality_summary=inputs[2] / 'qs.tsv')
    assert len(calls) == 2
    assert ('--restart' in calls[0]) == restart
    assert '--restart' not in calls[1], 'restarting would discard the empty search checkpoints'
    assert calls[1] == [arg for arg in calls[0] if arg != '--restart']
    assert (inputs[2] / 'qs.tsv').read_text() == HEADERS['quality_summary.tsv']


@pytest.mark.parametrize('proteins_text,reached_hmmsearch', [
    ('>NODE_1_1 # 1 # 99 # 1 # partial=00\nMKV*\n', True),
    ('', False),
], ids=['genes-predicted', 'failed-during-gene-calling'])
def test_other_checkv_failures_are_propagated(tool, inputs, proteins_text, reached_hmmsearch):
    run = _fail_after_gene_calling(proteins_text, reached_hmmsearch)
    with patch('subprocess.check_call', side_effect=run) as check_call, \
            pytest.raises(subprocess.CalledProcessError):
        tool.end_to_end(*inputs)
    check_call.assert_called_once()
    assert not (inputs[2] / 'tmp' / 'hmmsearch_checkpoint').exists()


def test_unexpected_database_hmm_filename_is_rejected(tool, inputs):
    (inputs[1] / 'hmm_db/checkv_hmms/split with spaces.hmm').touch()
    with patch('subprocess.check_call') as run, pytest.raises(ValueError, match='Database HMM'):
        tool.end_to_end(*inputs)
    run.assert_not_called()


def test_paths_with_spaces_and_shell_metacharacters_are_safe(tool, inputs, upstream, tmp_path):
    fasta, database, output = inputs
    unsafe = tmp_path / 'paths (batch);$sample'
    unsafe.mkdir()
    new_input = unsafe / fasta.name
    new_db = unsafe / database.name
    fasta.rename(new_input)
    database.rename(new_db)
    tool.end_to_end(new_input, new_db, unsafe / output.name)
    argv, actual_input, actual_output, actual_db, _ = upstream.calls[0]
    assert actual_input == new_input
    assert actual_output == unsafe / output.name
    assert actual_db == new_db
    assert all(not any(c in arg for c in ' ;$()') for arg in argv)


def test_unsafe_temporary_directory_is_rejected_before_running(tool, inputs, tmp_path, monkeypatch):
    unsafe = tmp_path / 'unsafe tmp;echo'
    unsafe.mkdir()
    monkeypatch.setattr('tempfile.tempdir', str(unsafe))
    with patch('subprocess.check_call') as run, pytest.raises(ValueError, match='temporary directory'):
        tool.end_to_end(*inputs)
    run.assert_not_called()


def test_shell_safe_temporary_directory_punctuation_is_accepted(tool, inputs, upstream, tmp_path, monkeypatch):
    # shlex.quote leaves these characters unquoted, so they are safe in CheckV's shell commands.
    safe = tmp_path / 'scratch+v1@site=a:b,c%d'
    safe.mkdir()
    monkeypatch.setattr('tempfile.tempdir', str(safe))
    tool.end_to_end(*inputs)
    upstream.assert_called_once()
    assert str(upstream.calls[0][4]).startswith(str(safe.resolve()))


def test_database_contents_are_unchanged(tool, inputs, upstream):
    database = inputs[1]
    before = {p.relative_to(database): p.read_bytes() for p in database.rglob('*') if p.is_file()}
    tool.end_to_end(*inputs)
    after = {p.relative_to(database): p.read_bytes() for p in database.rglob('*') if p.is_file()}
    assert after == before


@pytest.mark.parametrize('version_text,expected', [
    ('CheckV, version 1.1.1\n', '1.1.1'),
    ('', 'unknown'),
])
def test_version_parsing(tool, version_text, expected):
    with patch('subprocess.run') as run:
        run.return_value.stdout = version_text
        run.return_value.stderr = ''
        assert tool.version() == expected


def test_version_returns_unknown_when_executable_fails(tool):
    with patch('subprocess.run', side_effect=subprocess.CalledProcessError(1, ['checkv'])):
        assert tool.version() == 'unknown'


@pytest.mark.parametrize('trimming', ['default', 'conservative', 'aggressive'])
def test_parser_dispatches_all_options(inputs, tmp_path, trimming):
    destinations = [tmp_path / name for name in ('quality.tsv', 'virus.fna', 'provirus.fna')]
    parser = metagenomics.parser_checkv(argparse.ArgumentParser())
    argv = [str(p) for p in inputs] + [
        '--outQualitySummary', str(destinations[0]),
        '--outVirusesFasta', str(destinations[1]),
        '--outProvirusesFasta', str(destinations[2]),
        '--trimming', trimming, '--removeTmp', '--restart', '--quiet', '--threads', '4',
    ]
    with patch('viral_ngs.metagenomics.checkv.CheckV') as checkv:
        args = parser.parse_args(argv)
        args.func_main(args)
    checkv.return_value.end_to_end.assert_called_once_with(
        *(str(p) for p in inputs), num_threads=4, trimming=trimming,
        remove_tmp=True, restart=True, quiet=True,
        out_quality_summary=str(destinations[0]),
        out_viruses_fasta=str(destinations[1]),
        out_proviruses_fasta=str(destinations[2]),
    )


def test_parser_rejects_unknown_trimming(inputs):
    parser = metagenomics.parser_checkv(argparse.ArgumentParser())
    with pytest.raises(SystemExit):
        parser.parse_args([str(p) for p in inputs] + ['--trimming', 'both'])


def test_parser_empty_pipeline_input_creates_stable_outputs(inputs, tmp_path):
    # Model geNomad's no-virus FASTA as the next CLI command's input (#1149
    # tracks making geNomad itself emit this file on empty assembly input).
    fasta, database, output = inputs
    fasta.write_text('')
    export = tmp_path / 'checkv_quality.tsv'
    parser = metagenomics.parser_checkv(argparse.ArgumentParser())
    with patch('subprocess.check_call') as run:
        args = parser.parse_args([str(p) for p in inputs] + ['--outQualitySummary', str(export)])
        args.func_main(args)
    run.assert_not_called()
    assert export.read_text() == HEADERS['quality_summary.tsv']


def test_real_reference_fixture_ids_can_reach_checkv(tool, inputs, upstream):
    # Real sequence inputs are reused rather than duplicating large references.
    from Bio import SeqIO

    base = pathlib.Path(util_file.get_test_input_path())
    sources = [base / 'ebola.fasta', base / 'TestOrderAndOrient/ref.influenza.fasta']
    records = [next(SeqIO.parse(path, 'fasta')) for path in sources]
    SeqIO.write(records, inputs[0], 'fasta')
    tool.end_to_end(*inputs)
    assert upstream.calls[0][1] == inputs[0]
