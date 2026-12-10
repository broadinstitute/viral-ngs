# Unit tests for Genomad
import argparse
import datetime
import gzip
import hashlib
import json
import os
from unittest.mock import patch

import pytest

from viral_ngs.classify import genomad
from viral_ngs.core import file as util_file
from viral_ngs.core import misc as util_misc


# Transcribed by hand from geNomad 1.13.0 (genomad/modules/summary.py). Spelled
# out here rather than imported from the wrapper so that a typo in the wrapper's
# own constants is a test failure rather than a tautology.
EXPECTED_VIRUS_SUMMARY_HEADER = [
    'seq_name', 'length', 'topology', 'coordinates', 'n_genes', 'genetic_code',
    'virus_score', 'fdr', 'n_hallmarks', 'marker_enrichment', 'taxonomy',
]
EXPECTED_PLASMID_SUMMARY_HEADER = [
    'seq_name', 'length', 'topology', 'n_genes', 'genetic_code', 'plasmid_score',
    'fdr', 'n_hallmarks', 'marker_enrichment', 'conjugation_genes', 'amr_genes',
]
EXPECTED_GENES_HEADER = [
    'gene', 'start', 'end', 'length', 'strand', 'gc_content', 'genetic_code',
    'rbs_motif', 'marker', 'evalue', 'bitscore', 'uscg', 'plasmid_hallmark',
    'virus_hallmark', 'taxid', 'taxname', 'annotation_conjscan', 'annotation_amr',
    'annotation_accessions', 'annotation_description',
]

# geNomad end-to-end defaults, in the key order used by
# genomad/utils.py::write_execution_info.
EXPECTED_DEFAULT_PARAMETERS = {
    'min_score': 0.7,
    'max_fdr': 0.1,
    'min_number_genes': 1,
    'min_plasmid_hallmarks': 0,
    'min_plasmid_hallmarks_short_seqs': 1,
    'min_virus_hallmarks': 0,
    'min_virus_hallmarks_short_seqs': 1,
    'min_plasmid_marker_enrichment': 0.1,
    'min_virus_marker_enrichment': 0.0,
    'max_uscg': 4,
}

# geNomad's set_preset_values(), re-keyed by parameter name. Note that geNomad
# passes these positionally in a *different* order than the JSON key order above
# (the marker-enrichment and hallmark groups are swapped), which is exactly the
# mix-up these expectations are here to catch.
EXPECTED_PRESET_PARAMETERS = {
    'conservative': {
        'min_score': 0.8,
        'max_fdr': 0.05,
        'min_number_genes': 1,
        'min_plasmid_hallmarks': 1,
        'min_plasmid_hallmarks_short_seqs': 1,
        'min_virus_hallmarks': 1,
        'min_virus_hallmarks_short_seqs': 1,
        'min_plasmid_marker_enrichment': 1.5,
        'min_virus_marker_enrichment': 1.5,
        'max_uscg': 2,
    },
    'relaxed': {
        'min_score': 0,
        'max_fdr': 1,
        'min_number_genes': 0,
        'min_plasmid_hallmarks': 0,
        'min_plasmid_hallmarks_short_seqs': 0,
        'min_virus_hallmarks': 0,
        'min_virus_hallmarks_short_seqs': 0,
        'min_plasmid_marker_enrichment': -100,
        'min_virus_marker_enrichment': -100,
        'max_uscg': 100,
    },
}

EXPECTED_EMPTY_TSVS = ('_virus_summary.tsv', '_plasmid_summary.tsv',
                       '_virus_genes.tsv', '_plasmid_genes.tsv')
EXPECTED_EMPTY_SEQUENCE_FILES = ('_virus.fna', '_plasmid.fna',
                                 '_virus_proteins.faa', '_plasmid_proteins.faa')


def read_tsv_header(path):
    '''Return the first line of a TSV split on tabs, asserting it is the only line.'''
    with open(path, 'rt') as inf:
        lines = inf.read().splitlines()
    assert len(lines) == 1, f'{path} should be header-only, got {len(lines)} lines'
    return lines[0].split('\t')


@pytest.fixture
def genomad_tool():
    with patch('viral_ngs.classify.genomad.shutil.which', return_value='/usr/bin/genomad'):
        yield genomad.Genomad()


@pytest.fixture
def empty_fasta(tmp_path):
    '''A real zero-byte FASTA. Kept in tmp_path, never under tests/input.'''
    path = tmp_path / 'empty_sample.fasta'
    path.write_text('')
    return str(path)


@pytest.fixture
def genomad_inputs(tmp_path):
    base = os.path.join(util_file.get_test_input_path(), 'TestGenomad')
    paths = {
        'fasta': os.path.join(base, 'small.fasta'),
        'db_path': base,  # Use the TestGenomad dir itself as a stand-in for a db directory
        'out_dir': str(tmp_path / 'genomad_output'),
    }
    return paths


def test_end_to_end_invokes_genomad_with_correct_arguments(genomad_tool, genomad_inputs):
    with patch('viral_ngs.classify.genomad.subprocess.check_call', autospec=True) as mock_check_call, \
         patch('viral_ngs.classify.genomad.os.path.isdir', return_value=True), \
         patch('viral_ngs.classify.genomad.file.mkdir_p'):

        genomad_tool.end_to_end(genomad_inputs['fasta'], genomad_inputs['db_path'], genomad_inputs['out_dir'], num_threads=8)

        mock_check_call.assert_called_once()
        args = mock_check_call.call_args[0][0]

        assert args[0] == 'genomad'
        assert args[1] == 'end-to-end'
        assert genomad_inputs['fasta'] in args
        assert genomad_inputs['db_path'] in args
        assert genomad_inputs['out_dir'] in args

        # Verify correct argument order: fasta before out_dir, out_dir before db_path
        assert args.index(genomad_inputs['fasta']) < args.index(genomad_inputs['out_dir']) < args.index(genomad_inputs['db_path'])

        # Verify threads
        assert util_misc.list_contains(['--threads', str(util_misc.sanitize_thread_count(8))], args)


def test_end_to_end_invokes_genomad_with_workflow_options(genomad_tool, genomad_inputs):
    with patch('viral_ngs.classify.genomad.subprocess.check_call', autospec=True) as mock_check_call, \
         patch('viral_ngs.classify.genomad.os.path.isdir', return_value=True), \
         patch('viral_ngs.classify.genomad.file.mkdir_p'):

        genomad_tool.end_to_end(
            genomad_inputs['fasta'],
            genomad_inputs['db_path'],
            genomad_inputs['out_dir'],
            cleanup=True,
            restart=True,
            enable_score_calibration=True,
            composition='virome',
            min_score=0.8,
            max_fdr=0.05,
            min_number_genes=2,
            max_uscg=3,
            splits=4,
        )

        args = mock_check_call.call_args[0][0]
        assert '--cleanup' in args
        assert '--restart' in args
        assert '--enable-score-calibration' in args
        assert util_misc.list_contains(['--composition', 'virome'], args)
        assert util_misc.list_contains(['--min-score', '0.8'], args)
        assert util_misc.list_contains(['--max-fdr', '0.05'], args)
        assert util_misc.list_contains(['--min-number-genes', '2'], args)
        assert util_misc.list_contains(['--max-uscg', '3'], args)
        assert util_misc.list_contains(['--splits', '4'], args)


def test_end_to_end_invokes_genomad_with_filter_preset(genomad_tool, genomad_inputs):
    with patch('viral_ngs.classify.genomad.subprocess.check_call', autospec=True) as mock_check_call, \
         patch('viral_ngs.classify.genomad.os.path.isdir', return_value=True), \
         patch('viral_ngs.classify.genomad.file.mkdir_p'):

        genomad_tool.end_to_end(
            genomad_inputs['fasta'],
            genomad_inputs['db_path'],
            genomad_inputs['out_dir'],
            filter_preset='conservative',
        )

        args = mock_check_call.call_args[0][0]
        assert '--conservative' in args
        assert '--relaxed' not in args


def test_end_to_end_rejects_filter_preset_with_explicit_filters(genomad_tool, genomad_inputs):
    with patch('viral_ngs.classify.genomad.os.path.isdir', return_value=True):
        with pytest.raises(ValueError, match="filter_preset cannot be combined"):
            genomad_tool.end_to_end(
                genomad_inputs['fasta'],
                genomad_inputs['db_path'],
                genomad_inputs['out_dir'],
                filter_preset='relaxed',
                min_score=0.5,
            )


def test_end_to_end_creates_output_directory(genomad_tool, genomad_inputs):
    with patch('viral_ngs.classify.genomad.subprocess.check_call', autospec=True), \
         patch('viral_ngs.classify.genomad.os.path.isdir', return_value=True), \
         patch('viral_ngs.classify.genomad.file.mkdir_p') as mock_mkdir:

        genomad_tool.end_to_end(genomad_inputs['fasta'], genomad_inputs['db_path'], genomad_inputs['out_dir'])

        mock_mkdir.assert_called_with(genomad_inputs['out_dir'])


def test_end_to_end_raises_on_invalid_database_path(genomad_tool, genomad_inputs):
    with patch('viral_ngs.classify.genomad.os.path.isdir', return_value=False):
        with pytest.raises(ValueError, match="Database path"):
            genomad_tool.end_to_end(genomad_inputs['fasta'], '/nonexistent/db', genomad_inputs['out_dir'])


def test_end_to_end_raises_on_missing_fasta(genomad_tool, genomad_inputs):
    with patch('viral_ngs.classify.genomad.os.path.isfile', return_value=False), \
         patch('viral_ngs.classify.genomad.os.path.isdir', return_value=True):
        with pytest.raises(FileNotFoundError):
            genomad_tool.end_to_end('/nonexistent/input.fasta', genomad_inputs['db_path'], genomad_inputs['out_dir'])


def test_end_to_end_skips_subprocess_on_empty_fasta(genomad_tool, genomad_inputs, empty_fasta):
    """geNomad is not invoked on empty input, but the full layout is still written.

    Uses a real empty file and a real output directory: the point of the empty
    path is now the files it leaves behind, so mocking mkdir_p/getsize would
    hide the behavior under test.
    """
    out_dir = genomad_inputs['out_dir']

    with patch('viral_ngs.classify.genomad.subprocess.check_call', autospec=True) as mock_check_call, \
         patch('viral_ngs.classify.genomad.os.path.isdir', return_value=True):

        genomad_tool.end_to_end(empty_fasta, genomad_inputs['db_path'], out_dir)

        mock_check_call.assert_not_called()

    summary_dir = os.path.join(out_dir, 'empty_sample_summary')
    assert os.path.isdir(summary_dir)
    for suffix in EXPECTED_EMPTY_TSVS + EXPECTED_EMPTY_SEQUENCE_FILES + ('_summary.json',):
        expected = os.path.join(summary_dir, 'empty_sample' + suffix)
        assert os.path.isfile(expected), f'missing {expected}'


def test_end_to_end_skips_subprocess_on_whitespace_only_fasta(
        genomad_tool, genomad_inputs, tmp_path):
    """Exercise the second branch of _is_fasta_empty.

    The size-0 path is covered above. This covers the file-with-content-but-
    no-actual-data path: file size > 0 but <= 1024 bytes and content strips
    to empty (e.g., a FASTA containing only blank lines and whitespace).
    Uses a real tmp file rather than mocks so the open_or_gzopen + strip()
    branch is actually exercised end-to-end.
    """
    whitespace_fasta = tmp_path / 'whitespace_only.fasta'
    whitespace_fasta.write_text('\n   \n\t\n   \n')

    with patch('viral_ngs.classify.genomad.subprocess.check_call', autospec=True) as mock_check_call, \
         patch('viral_ngs.classify.genomad.os.path.isdir', return_value=True):

        genomad_tool.end_to_end(
            str(whitespace_fasta),
            genomad_inputs['db_path'],
            genomad_inputs['out_dir'],
        )

        mock_check_call.assert_not_called()

    assert os.path.isfile(os.path.join(genomad_inputs['out_dir'],
                                       'whitespace_only_summary',
                                       'whitespace_only_virus_summary.tsv'))


@pytest.mark.parametrize('filename,gzipped,expected_prefix', [
    ('sample.fasta', False, 'sample'),
    ('sample.fasta.gz', True, 'sample'),
    ('my.sample.fasta', False, 'my.sample'),
    # geNomad's utils.is_compressed sniffs magic bytes, not the file name, so a
    # gzipped file named .fasta still gets a second extension stripped.
    ('my.sample.fasta', True, 'my'),
])
def test_summary_paths_derives_genomad_prefix(genomad_tool, tmp_path, filename, gzipped,
                                              expected_prefix):
    in_fasta = tmp_path / filename
    if gzipped:
        with gzip.open(str(in_fasta), 'wt') as outf:
            outf.write('>seq1\nACGT\n')
    else:
        in_fasta.write_text('>seq1\nACGT\n')

    out_dir = str(tmp_path / 'out')
    paths = genomad_tool.summary_paths(str(in_fasta), out_dir)

    assert paths['summary_dir'] == os.path.join(out_dir, expected_prefix + '_summary')
    assert paths['virus_summary'] == os.path.join(
        paths['summary_dir'], expected_prefix + '_virus_summary.tsv')
    assert paths['plasmid_proteins'] == os.path.join(
        paths['summary_dir'], expected_prefix + '_plasmid_proteins.faa')
    assert paths['summary_json'] == os.path.join(
        paths['summary_dir'], expected_prefix + '_summary.json')


def test_end_to_end_empty_input_writes_header_only_summaries(genomad_tool, genomad_inputs,
                                                             empty_fasta):
    with patch('viral_ngs.classify.genomad.subprocess.check_call', autospec=True), \
         patch('viral_ngs.classify.genomad.os.path.isdir', return_value=True):
        genomad_tool.end_to_end(empty_fasta, genomad_inputs['db_path'],
                                genomad_inputs['out_dir'])

    paths = genomad_tool.summary_paths(empty_fasta, genomad_inputs['out_dir'])
    assert read_tsv_header(paths['virus_summary']) == EXPECTED_VIRUS_SUMMARY_HEADER
    assert read_tsv_header(paths['plasmid_summary']) == EXPECTED_PLASMID_SUMMARY_HEADER
    assert read_tsv_header(paths['virus_genes']) == EXPECTED_GENES_HEADER
    assert read_tsv_header(paths['plasmid_genes']) == EXPECTED_GENES_HEADER


def test_end_to_end_empty_input_writes_zero_byte_sequence_files(genomad_tool, genomad_inputs,
                                                                empty_fasta):
    with patch('viral_ngs.classify.genomad.subprocess.check_call', autospec=True), \
         patch('viral_ngs.classify.genomad.os.path.isdir', return_value=True):
        genomad_tool.end_to_end(empty_fasta, genomad_inputs['db_path'],
                                genomad_inputs['out_dir'])

    paths = genomad_tool.summary_paths(empty_fasta, genomad_inputs['out_dir'])
    for key in ('virus_fasta', 'plasmid_fasta', 'virus_proteins', 'plasmid_proteins'):
        assert os.path.getsize(paths[key]) == 0, f'{key} should be zero-length'


def test_end_to_end_empty_input_writes_summary_json(genomad_tool, genomad_inputs, empty_fasta):
    with patch('viral_ngs.classify.genomad.subprocess.check_call', autospec=True), \
         patch('viral_ngs.classify.genomad.os.path.isdir', return_value=True):
        genomad_tool.end_to_end(empty_fasta, genomad_inputs['db_path'],
                                genomad_inputs['out_dir'])

    paths = genomad_tool.summary_paths(empty_fasta, genomad_inputs['out_dir'])
    with open(paths['summary_json'], 'rt') as inf:
        raw = inf.read()
    assert raw.endswith('\n')
    info = json.loads(raw)

    assert list(info.keys()) == ['module', 'input', 'input_md5', 'start_time', 'parameters']
    assert info['module'] == 'summary'
    # the basename *with* its extension, not the derived prefix
    assert info['input'] == 'empty_sample.fasta'
    with open(empty_fasta, 'rb') as inf:
        assert info['input_md5'] == hashlib.md5(inf.read()).hexdigest()
    # never assert the literal timestamp: the test host's timezone is not ours
    start_time = datetime.datetime.fromisoformat(info['start_time'])
    assert start_time.tzinfo is not None
    assert info['parameters'] == EXPECTED_DEFAULT_PARAMETERS
    assert list(info['parameters'].keys()) == list(EXPECTED_DEFAULT_PARAMETERS.keys())


@pytest.mark.parametrize('preset', ['conservative', 'relaxed'])
def test_end_to_end_empty_input_summary_json_applies_filter_preset(
        genomad_tool, genomad_inputs, empty_fasta, preset):
    """The synthesized JSON must echo preset-resolved values, as geNomad's does."""
    with patch('viral_ngs.classify.genomad.subprocess.check_call', autospec=True), \
         patch('viral_ngs.classify.genomad.os.path.isdir', return_value=True):
        genomad_tool.end_to_end(empty_fasta, genomad_inputs['db_path'],
                                genomad_inputs['out_dir'], filter_preset=preset)

    paths = genomad_tool.summary_paths(empty_fasta, genomad_inputs['out_dir'])
    with open(paths['summary_json'], 'rt') as inf:
        info = json.load(inf)

    assert info['parameters'] == EXPECTED_PRESET_PARAMETERS[preset]


def test_end_to_end_empty_input_summary_json_applies_explicit_filters(
        genomad_tool, genomad_inputs, empty_fasta):
    with patch('viral_ngs.classify.genomad.subprocess.check_call', autospec=True), \
         patch('viral_ngs.classify.genomad.os.path.isdir', return_value=True):
        genomad_tool.end_to_end(empty_fasta, genomad_inputs['db_path'],
                                genomad_inputs['out_dir'],
                                min_score=0.95, max_uscg=0,
                                min_virus_marker_enrichment=-3.5)

    paths = genomad_tool.summary_paths(empty_fasta, genomad_inputs['out_dir'])
    with open(paths['summary_json'], 'rt') as inf:
        info = json.load(inf)

    expected = dict(EXPECTED_DEFAULT_PARAMETERS)
    # 0 and negative values are legitimate explicit settings, not "unset"
    expected.update(min_score=0.95, max_uscg=0, min_virus_marker_enrichment=-3.5)
    assert info['parameters'] == expected


def test_version_parses_genomad_output(genomad_tool):
    with patch('viral_ngs.classify.genomad.subprocess.run', autospec=True) as mock_run:
        mock_run.return_value.stdout = 'geNomad, version 1.11.2\n'
        mock_run.return_value.stderr = ''

        version = genomad_tool.version()

        assert version == '1.11.2'


def test_main_genomad_single_file(genomad_inputs):
    """Verify main_genomad delegates one FASTA to the geNomad wrapper."""
    from viral_ngs import metagenomics

    with patch('viral_ngs.metagenomics.genomad.Genomad') as mock_genomad:
        metagenomics.main_genomad(
            genomad_inputs['fasta'],
            genomad_inputs['db_path'],
            genomad_inputs['out_dir'],
            cleanup=True,
            restart=True,
            filter_preset='conservative',
            enable_score_calibration=True,
            composition='metagenome',
            splits=4,
            threads=4,
        )

        mock_genomad.assert_called_once_with()
        mock_genomad.return_value.end_to_end.assert_called_once_with(
            genomad_inputs['fasta'],
            genomad_inputs['db_path'],
            genomad_inputs['out_dir'],
            num_threads=4,
            cleanup=True,
            restart=True,
            filter_preset='conservative',
            enable_score_calibration=True,
            composition='metagenome',
            min_score=None,
            max_fdr=None,
            min_number_genes=None,
            max_uscg=None,
            splits=4,
        )


def test_genomad_parser_invokes_tool(genomad_inputs):
    """Drive the metagenomics CLI parser end-to-end and verify dispatch.

    Unlike test_main_genomad_single_file (which calls main_genomad
    directly), this exercises the parser -> args.func_main -> wrapper
    path, so it locks in CLI argument names, order, and types. Catches
    regressions where parser_genomad and main_genomad drift apart.
    """
    from viral_ngs import metagenomics

    with patch('viral_ngs.metagenomics.genomad.Genomad') as mock_genomad:
        argv = [
            genomad_inputs['fasta'],
            genomad_inputs['db_path'],
            genomad_inputs['out_dir'],
            '--threads', '4',
            '--cleanup',
            '--restart',
            '--enableScoreCalibration',
            '--composition', 'virome',
            '--minScore', '0.8',
            '--maxFdr', '0.05',
            '--minNumberGenes', '2',
            '--maxUscg', '3',
            '--splits', '4',
        ]
        parser = metagenomics.parser_genomad(argparse.ArgumentParser())
        args = parser.parse_args(argv)
        args.func_main(args)

        mock_genomad.assert_called_once_with()
        mock_genomad.return_value.end_to_end.assert_called_once_with(
            genomad_inputs['fasta'],
            genomad_inputs['db_path'],
            genomad_inputs['out_dir'],
            num_threads=4,
            cleanup=True,
            restart=True,
            filter_preset=None,
            enable_score_calibration=True,
            composition='virome',
            min_score=0.8,
            max_fdr=0.05,
            min_number_genes=2,
            max_uscg=3,
            splits=4,
        )
