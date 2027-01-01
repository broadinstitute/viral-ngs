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

# geNomad end-to-end defaults, in the key order of parameter_dict in
# genomad/modules/summary.py::main, which is what write_execution_info writes.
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


# The four compression signatures geNomad's utils.is_compressed recognizes,
# written here as raw magic bytes so the test does not depend on a compressor
# being importable, and does not restate the wrapper's own constant.
COMPRESSION_MAGIC_BY_NAME = {
    'gzip': b'\x1f\x8b\x08\x00\x00\x00\x00\x00',
    'bzip2': b'\x42\x5a\x68\x39\x31\x41\x59\x26',
    'xz': b'\xfd\x37\x7a\x58\x5a\x00\x00\x04',
    'zstd': b'\x28\xb5\x2f\xfd\x00\x58\x00\x00',
}


@pytest.mark.parametrize('filename,compression,expected_prefix', [
    ('sample.fasta', None, 'sample'),
    ('sample.fasta.gz', 'gzip', 'sample'),
    ('my.sample.fasta', None, 'my.sample'),
    # geNomad's utils.is_compressed sniffs magic bytes, not the file name, so a
    # compressed file named .fasta still gets a second extension stripped --
    # for every format it knows, not just gzip.
    ('my.sample.fasta', 'gzip', 'my'),
    ('my.sample.fasta', 'bzip2', 'my'),
    ('my.sample.fasta', 'xz', 'my'),
    ('my.sample.fasta', 'zstd', 'my'),
])
def test_summary_paths_derives_genomad_prefix(genomad_tool, tmp_path, filename, compression,
                                              expected_prefix):
    in_fasta = tmp_path / filename
    if compression:
        in_fasta.write_bytes(COMPRESSION_MAGIC_BY_NAME[compression] + b'payload')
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
            disable_find_proviruses=False,
            disable_nn_classification=False,
            lenient_taxonomy=False,
            full_ictv_lineage=False,
            sensitivity=None,
            skip_integrase_identification=False,
            skip_trna_identification=False,
            force_auto=False,
            min_plasmid_marker_enrichment=None,
            min_virus_marker_enrichment=None,
            min_plasmid_hallmarks=None,
            min_plasmid_hallmarks_short_seqs=None,
            min_virus_hallmarks=None,
            min_virus_hallmarks_short_seqs=None,
            out_virus_summary=None,
            out_plasmid_summary=None,
            out_virus_genes=None,
            out_plasmid_genes=None,
            out_virus_fasta=None,
            out_plasmid_fasta=None,
            out_virus_proteins=None,
            out_plasmid_proteins=None,
            out_summary_json=None,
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
            '--outVirusSummary', '/tmp/virus_summary.tsv',
            '--outPlasmidSummary', '/tmp/plasmid_summary.tsv',
            '--outVirusGenes', '/tmp/virus_genes.tsv',
            '--outPlasmidGenes', '/tmp/plasmid_genes.tsv',
            '--outVirusFasta', '/tmp/virus.fna',
            '--outPlasmidFasta', '/tmp/plasmid.fna',
            '--outVirusProteins', '/tmp/virus_proteins.faa',
            '--outPlasmidProteins', '/tmp/plasmid_proteins.faa',
            '--outSummaryJson', '/tmp/summary.json',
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
            disable_find_proviruses=False,
            disable_nn_classification=False,
            lenient_taxonomy=False,
            full_ictv_lineage=False,
            sensitivity=None,
            skip_integrase_identification=False,
            skip_trna_identification=False,
            force_auto=False,
            min_plasmid_marker_enrichment=None,
            min_virus_marker_enrichment=None,
            min_plasmid_hallmarks=None,
            min_plasmid_hallmarks_short_seqs=None,
            min_virus_hallmarks=None,
            min_virus_hallmarks_short_seqs=None,
            out_virus_summary='/tmp/virus_summary.tsv',
            out_plasmid_summary='/tmp/plasmid_summary.tsv',
            out_virus_genes='/tmp/virus_genes.tsv',
            out_plasmid_genes='/tmp/plasmid_genes.tsv',
            out_virus_fasta='/tmp/virus.fna',
            out_plasmid_fasta='/tmp/plasmid.fna',
            out_virus_proteins='/tmp/virus_proteins.faa',
            out_plasmid_proteins='/tmp/plasmid_proteins.faa',
            out_summary_json='/tmp/summary.json',
        )


# Wrapper/CLI output-path keyword -> the logical name of the file it copies.
OUT_KWARG_TO_PATH_KEY = {
    'out_virus_summary': 'virus_summary',
    'out_plasmid_summary': 'plasmid_summary',
    'out_virus_genes': 'virus_genes',
    'out_plasmid_genes': 'plasmid_genes',
    'out_virus_fasta': 'virus_fasta',
    'out_plasmid_fasta': 'plasmid_fasta',
    'out_virus_proteins': 'virus_proteins',
    'out_plasmid_proteins': 'plasmid_proteins',
    'out_summary_json': 'summary_json',
}


def out_path_kwargs(dest_dir):
    '''Map every output-path keyword to a distinct destination under dest_dir.'''
    return {kwarg: os.path.join(dest_dir, key + '.out')
            for kwarg, key in OUT_KWARG_TO_PATH_KEY.items()}


# The layout geNomad 1.13.0 writes for an input named small.fasta, spelled out
# rather than taken from summary_paths(), so that a test using it would catch
# the wrapper drifting away from geNomad's own names.
SMALL_FASTA_SUMMARY_DIR = 'small_summary'
SMALL_FASTA_OUTPUTS = {
    'virus_summary': 'small_virus_summary.tsv',
    'plasmid_summary': 'small_plasmid_summary.tsv',
    'virus_genes': 'small_virus_genes.tsv',
    'plasmid_genes': 'small_plasmid_genes.tsv',
    'virus_fasta': 'small_virus.fna',
    'plasmid_fasta': 'small_plasmid.fna',
    'virus_proteins': 'small_virus_proteins.faa',
    'plasmid_proteins': 'small_plasmid_proteins.faa',
    'summary_json': 'small_summary.json',
}


def fake_genomad_run(out_dir):
    '''Return a check_call side effect that writes geNomad's layout with sentinels.

    Builds the layout from hardcoded file names rather than from the wrapper's
    own summary_paths(), so a test that round-trips through it is actually
    checking the wrapper against geNomad's naming, not against itself.
    '''
    summary_dir = os.path.join(out_dir, SMALL_FASTA_SUMMARY_DIR)

    def _side_effect(*args, **kwargs):
        util_file.mkdir_p(summary_dir)
        for key, filename in SMALL_FASTA_OUTPUTS.items():
            with open(os.path.join(summary_dir, filename), 'wt') as outf:
                outf.write('sentinel for %s\n' % key)

    return _side_effect


def test_end_to_end_copies_requested_outputs_on_empty_input(genomad_tool, genomad_inputs,
                                                            empty_fasta, tmp_path):
    # a destination directory that does not exist yet, as a WDL task would give
    dest_dir = str(tmp_path / 'staged' / 'outputs')
    requested = out_path_kwargs(dest_dir)

    with patch('viral_ngs.classify.genomad.subprocess.check_call', autospec=True), \
         patch('viral_ngs.classify.genomad.os.path.isdir', return_value=True):
        genomad_tool.end_to_end(empty_fasta, genomad_inputs['db_path'],
                                genomad_inputs['out_dir'], **requested)

    paths = genomad_tool.summary_paths(empty_fasta, genomad_inputs['out_dir'])
    for kwarg, key in OUT_KWARG_TO_PATH_KEY.items():
        dest = requested[kwarg]
        assert os.path.isfile(dest), f'{kwarg} was not copied'
        with open(dest, 'rb') as got, open(paths[key], 'rb') as want:
            assert got.read() == want.read()


def test_end_to_end_copies_requested_outputs_after_run(genomad_tool, genomad_inputs, tmp_path):
    in_fasta = genomad_inputs['fasta']
    out_dir = genomad_inputs['out_dir']
    requested = out_path_kwargs(str(tmp_path / 'staged'))

    with patch('viral_ngs.classify.genomad.subprocess.check_call', autospec=True) as mock_check_call, \
         patch('viral_ngs.classify.genomad.os.path.isdir', return_value=True):
        mock_check_call.side_effect = fake_genomad_run(out_dir)
        genomad_tool.end_to_end(in_fasta, genomad_inputs['db_path'], out_dir, **requested)

        mock_check_call.assert_called_once()

    for kwarg, key in OUT_KWARG_TO_PATH_KEY.items():
        with open(requested[kwarg], 'rt') as inf:
            assert inf.read() == 'sentinel for %s\n' % key


def test_end_to_end_raises_when_requested_output_missing(genomad_tool, genomad_inputs, tmp_path):
    """A prefix mismatch must fail loudly rather than leave the caller a gap."""
    with patch('viral_ngs.classify.genomad.subprocess.check_call', autospec=True), \
         patch('viral_ngs.classify.genomad.os.path.isdir', return_value=True):
        with pytest.raises(FileNotFoundError, match='virus_summary'):
            genomad_tool.end_to_end(
                genomad_inputs['fasta'],
                genomad_inputs['db_path'],
                genomad_inputs['out_dir'],
                out_virus_summary=str(tmp_path / 'staged' / 'virus_summary.tsv'),
            )


def test_end_to_end_copy_destination_inside_out_dir_is_noop(genomad_tool, genomad_inputs,
                                                            empty_fasta):
    """Pointing an output path at the canonical file must not raise SameFileError."""
    paths = genomad_tool.summary_paths(empty_fasta, genomad_inputs['out_dir'])

    with patch('viral_ngs.classify.genomad.subprocess.check_call', autospec=True), \
         patch('viral_ngs.classify.genomad.os.path.isdir', return_value=True):
        genomad_tool.end_to_end(empty_fasta, genomad_inputs['db_path'],
                                genomad_inputs['out_dir'],
                                out_virus_summary=paths['virus_summary'])

    assert read_tsv_header(paths['virus_summary']) == EXPECTED_VIRUS_SUMMARY_HEADER


def test_end_to_end_without_out_paths_writes_only_the_summary_dir(genomad_tool, genomad_inputs,
                                                                  empty_fasta):
    out_dir = genomad_inputs['out_dir']

    with patch('viral_ngs.classify.genomad.subprocess.check_call', autospec=True), \
         patch('viral_ngs.classify.genomad.os.path.isdir', return_value=True):
        genomad_tool.end_to_end(empty_fasta, genomad_inputs['db_path'], out_dir)

    assert sorted(os.listdir(out_dir)) == ['empty_sample_summary']


# geNomad end-to-end options that take no value.
NEW_FLAG_OPTIONS = {
    'disable_find_proviruses': '--disable-find-proviruses',
    'disable_nn_classification': '--disable-nn-classification',
    'lenient_taxonomy': '--lenient-taxonomy',
    'full_ictv_lineage': '--full-ictv-lineage',
    'skip_integrase_identification': '--skip-integrase-identification',
    'skip_trna_identification': '--skip-trna-identification',
    'force_auto': '--force-auto',
}

# geNomad end-to-end options that take a value: kwarg -> (flag, value).
NEW_VALUE_OPTIONS = {
    'sensitivity': ('--sensitivity', 6.5),
    'min_plasmid_marker_enrichment': ('--min-plasmid-marker-enrichment', 1.25),
    'min_virus_marker_enrichment': ('--min-virus-marker-enrichment', 2.5),
    'min_plasmid_hallmarks': ('--min-plasmid-hallmarks', 3),
    'min_plasmid_hallmarks_short_seqs': ('--min-plasmid-hallmarks-short-seqs', 4),
    'min_virus_hallmarks': ('--min-virus-hallmarks', 5),
    'min_virus_hallmarks_short_seqs': ('--min-virus-hallmarks-short-seqs', 6),
}

# The six summary filters that geNomad refuses to combine with a preset and that
# the wrapper did not previously guard. --sensitivity is deliberately not here.
NEW_PRESET_CONFLICTING_FILTERS = [
    'min_plasmid_marker_enrichment',
    'min_virus_marker_enrichment',
    'min_plasmid_hallmarks',
    'min_plasmid_hallmarks_short_seqs',
    'min_virus_hallmarks',
    'min_virus_hallmarks_short_seqs',
]


def test_end_to_end_passes_new_options_to_genomad(genomad_tool, genomad_inputs):
    kwargs = {name: True for name in NEW_FLAG_OPTIONS}
    kwargs.update({name: value for name, (_, value) in NEW_VALUE_OPTIONS.items()})

    with patch('viral_ngs.classify.genomad.subprocess.check_call', autospec=True) as mock_check_call, \
         patch('viral_ngs.classify.genomad.os.path.isdir', return_value=True), \
         patch('viral_ngs.classify.genomad.file.mkdir_p'):

        genomad_tool.end_to_end(genomad_inputs['fasta'], genomad_inputs['db_path'],
                                genomad_inputs['out_dir'], **kwargs)

        args = mock_check_call.call_args[0][0]

    for flag in NEW_FLAG_OPTIONS.values():
        assert flag in args, f'{flag} missing from {args}'
    for flag, value in NEW_VALUE_OPTIONS.values():
        assert util_misc.list_contains([flag, str(value)], args), f'{flag} missing from {args}'


def test_end_to_end_omits_new_options_when_unset(genomad_tool, genomad_inputs):
    with patch('viral_ngs.classify.genomad.subprocess.check_call', autospec=True) as mock_check_call, \
         patch('viral_ngs.classify.genomad.os.path.isdir', return_value=True), \
         patch('viral_ngs.classify.genomad.file.mkdir_p'):

        genomad_tool.end_to_end(genomad_inputs['fasta'], genomad_inputs['db_path'],
                                genomad_inputs['out_dir'])

        args = mock_check_call.call_args[0][0]

    for flag in list(NEW_FLAG_OPTIONS.values()) + [f for f, _ in NEW_VALUE_OPTIONS.values()]:
        assert flag not in args


@pytest.mark.parametrize('filter_name', NEW_PRESET_CONFLICTING_FILTERS)
def test_end_to_end_rejects_filter_preset_with_new_filters(genomad_tool, genomad_inputs,
                                                           filter_name):
    with patch('viral_ngs.classify.genomad.os.path.isdir', return_value=True):
        with pytest.raises(ValueError, match="filter_preset cannot be combined"):
            genomad_tool.end_to_end(
                genomad_inputs['fasta'],
                genomad_inputs['db_path'],
                genomad_inputs['out_dir'],
                filter_preset='conservative',
                **{filter_name: 1},
            )


def test_end_to_end_allows_sensitivity_with_filter_preset(genomad_tool, genomad_inputs):
    """--sensitivity is an annotation knob, not a summary filter, so it is allowed."""
    with patch('viral_ngs.classify.genomad.subprocess.check_call', autospec=True) as mock_check_call, \
         patch('viral_ngs.classify.genomad.os.path.isdir', return_value=True), \
         patch('viral_ngs.classify.genomad.file.mkdir_p'):

        genomad_tool.end_to_end(genomad_inputs['fasta'], genomad_inputs['db_path'],
                                genomad_inputs['out_dir'],
                                filter_preset='relaxed', sensitivity=7.0)

        args = mock_check_call.call_args[0][0]

    assert '--relaxed' in args
    assert util_misc.list_contains(['--sensitivity', '7.0'], args)


@pytest.mark.parametrize('enrichment_kwarg', ['min_plasmid_marker_enrichment',
                                              'min_virus_marker_enrichment'])
def test_end_to_end_accepts_negative_marker_enrichment(genomad_tool, genomad_inputs,
                                                       enrichment_kwarg):
    """geNomad's own --relaxed preset uses -100, so negatives must be legal."""
    with patch('viral_ngs.classify.genomad.subprocess.check_call', autospec=True) as mock_check_call, \
         patch('viral_ngs.classify.genomad.os.path.isdir', return_value=True), \
         patch('viral_ngs.classify.genomad.file.mkdir_p'):

        genomad_tool.end_to_end(genomad_inputs['fasta'], genomad_inputs['db_path'],
                                genomad_inputs['out_dir'], **{enrichment_kwarg: -100})

        args = mock_check_call.call_args[0][0]

    assert '-100' in args


@pytest.mark.parametrize('hallmark_kwarg', ['min_plasmid_hallmarks',
                                            'min_plasmid_hallmarks_short_seqs',
                                            'min_virus_hallmarks',
                                            'min_virus_hallmarks_short_seqs'])
def test_end_to_end_rejects_negative_hallmarks(genomad_tool, genomad_inputs, hallmark_kwarg):
    with patch('viral_ngs.classify.genomad.os.path.isdir', return_value=True):
        with pytest.raises(ValueError, match="non-negative"):
            genomad_tool.end_to_end(genomad_inputs['fasta'], genomad_inputs['db_path'],
                                    genomad_inputs['out_dir'], **{hallmark_kwarg: -1})


def test_end_to_end_rejects_negative_sensitivity(genomad_tool, genomad_inputs):
    with patch('viral_ngs.classify.genomad.os.path.isdir', return_value=True):
        with pytest.raises(ValueError, match="sensitivity"):
            genomad_tool.end_to_end(genomad_inputs['fasta'], genomad_inputs['db_path'],
                                    genomad_inputs['out_dir'], sensitivity=-0.5)


def test_end_to_end_empty_input_summary_json_records_new_filters(genomad_tool, genomad_inputs,
                                                                 empty_fasta):
    with patch('viral_ngs.classify.genomad.subprocess.check_call', autospec=True), \
         patch('viral_ngs.classify.genomad.os.path.isdir', return_value=True):
        genomad_tool.end_to_end(empty_fasta, genomad_inputs['db_path'],
                                genomad_inputs['out_dir'],
                                # default is 1, so an explicit 0 here is
                                # distinguishable from "not set"
                                min_plasmid_hallmarks_short_seqs=0,
                                min_virus_hallmarks_short_seqs=9,
                                min_plasmid_marker_enrichment=-2.0)

    paths = genomad_tool.summary_paths(empty_fasta, genomad_inputs['out_dir'])
    with open(paths['summary_json'], 'rt') as inf:
        info = json.load(inf)

    expected = dict(EXPECTED_DEFAULT_PARAMETERS)
    expected.update(min_plasmid_hallmarks_short_seqs=0, min_virus_hallmarks_short_seqs=9,
                    min_plasmid_marker_enrichment=-2.0)
    assert info['parameters'] == expected


def test_end_to_end_passes_explicit_zero_filters_to_genomad(genomad_tool, genomad_inputs):
    """An explicit 0 is a real setting, not 'unset', on the non-empty path too."""
    with patch('viral_ngs.classify.genomad.subprocess.check_call', autospec=True) as mock_check_call, \
         patch('viral_ngs.classify.genomad.os.path.isdir', return_value=True), \
         patch('viral_ngs.classify.genomad.file.mkdir_p'):

        genomad_tool.end_to_end(genomad_inputs['fasta'], genomad_inputs['db_path'],
                                genomad_inputs['out_dir'],
                                min_score=0, min_virus_hallmarks=0,
                                min_virus_marker_enrichment=0.0, splits=0)

        args = mock_check_call.call_args[0][0]

    assert util_misc.list_contains(['--min-score', '0'], args)
    assert util_misc.list_contains(['--min-virus-hallmarks', '0'], args)
    assert util_misc.list_contains(['--min-virus-marker-enrichment', '0.0'], args)
    assert util_misc.list_contains(['--splits', '0'], args)


def test_end_to_end_copies_to_a_symlinked_destination(genomad_tool, genomad_inputs,
                                                      empty_fasta, tmp_path):
    """A destination that aliases the source must be left alone, not raise.

    os.path.abspath does not resolve symlinks, so this is the case that reaches
    shutil.copyfile and would fail with SameFileError.
    """
    paths = genomad_tool.summary_paths(empty_fasta, genomad_inputs['out_dir'])
    alias_dir = tmp_path / 'alias'
    alias_dir.mkdir()
    alias = alias_dir / 'virus_summary.tsv'

    with patch('viral_ngs.classify.genomad.subprocess.check_call', autospec=True), \
         patch('viral_ngs.classify.genomad.os.path.isdir', return_value=True):
        # write the layout first, then point a symlink at the canonical file
        genomad_tool.end_to_end(empty_fasta, genomad_inputs['db_path'],
                                genomad_inputs['out_dir'])
        alias.symlink_to(paths['virus_summary'])

        genomad_tool.end_to_end(empty_fasta, genomad_inputs['db_path'],
                                genomad_inputs['out_dir'],
                                out_virus_summary=str(alias))

    assert read_tsv_header(paths['virus_summary']) == EXPECTED_VIRUS_SUMMARY_HEADER


@pytest.mark.parametrize('suffix', ['', '.gz', '.bz2', '.xz', '.zst'])
def test_end_to_end_detects_empty_input_in_every_compressed_form(
        genomad_tool, genomad_inputs, tmp_path, suffix):
    """A negative control is still a negative control once it is compressed.

    The prefix drops the compression extension, so all five land in the same
    sample_summary/ directory.
    """
    in_fasta = tmp_path / ('sample.fasta' + suffix)
    with util_file.open_or_gzopen(str(in_fasta), 'wt') as outf:
        outf.write('')

    out_dir = str(tmp_path / ('out' + suffix))

    with patch('viral_ngs.classify.genomad.subprocess.check_call', autospec=True) as mock_check_call, \
         patch('viral_ngs.classify.genomad.os.path.isdir', return_value=True):

        genomad_tool.end_to_end(str(in_fasta), genomad_inputs['db_path'], out_dir)

        mock_check_call.assert_not_called()

    summary_dir = os.path.join(out_dir, 'sample_summary')
    assert read_tsv_header(os.path.join(summary_dir, 'sample_virus_summary.tsv')) == \
        EXPECTED_VIRUS_SUMMARY_HEADER


def test_end_to_end_handles_a_compressed_fasta_not_named_as_compressed(
        genomad_tool, genomad_inputs, tmp_path):
    """A small gzipped FASTA named .fasta must not crash the emptiness check.

    open_or_gzopen picks its decompressor from the file name, so this file
    arrives as undecodable bytes. It is not an empty FASTA, and geNomad, which
    sniffs content, can read it.
    """
    in_fasta = tmp_path / 'misnamed.fasta'
    with gzip.open(str(in_fasta), 'wt') as outf:
        outf.write('>seq1\nACGTACGTACGT\n')

    with patch('viral_ngs.classify.genomad.subprocess.check_call', autospec=True) as mock_check_call, \
         patch('viral_ngs.classify.genomad.os.path.isdir', return_value=True), \
         patch('viral_ngs.classify.genomad.file.mkdir_p'):

        genomad_tool.end_to_end(str(in_fasta), genomad_inputs['db_path'],
                                genomad_inputs['out_dir'])

        mock_check_call.assert_called_once()


def test_genomad_parser_passes_new_options(genomad_inputs):
    """Round-trip every new option through argparse, both spellings included."""
    from viral_ngs import metagenomics

    with patch('viral_ngs.metagenomics.genomad.Genomad') as mock_genomad:
        argv = [
            genomad_inputs['fasta'],
            genomad_inputs['db_path'],
            genomad_inputs['out_dir'],
            '--disableFindProviruses',
            '--disable-nn-classification',
            '--lenientTaxonomy',
            '--full-ictv-lineage',
            '--skipIntegraseIdentification',
            '--skip-trna-identification',
            '--forceAuto',
            '--sensitivity', '6.5',
            '--minPlasmidMarkerEnrichment', '1.25',
            '--min-virus-marker-enrichment', '2.5',
            '--minPlasmidHallmarks', '3',
            '--min-plasmid-hallmarks-short-seqs', '4',
            '--minVirusHallmarks', '5',
            '--min-virus-hallmarks-short-seqs', '6',
        ]
        parser = metagenomics.parser_genomad(argparse.ArgumentParser())
        args = parser.parse_args(argv)
        args.func_main(args)

        kwargs = mock_genomad.return_value.end_to_end.call_args[1]

    for name in NEW_FLAG_OPTIONS:
        assert kwargs[name] is True, f'{name} did not reach the wrapper'
    for name, (_, value) in NEW_VALUE_OPTIONS.items():
        assert kwargs[name] == value, f'{name} did not reach the wrapper'


@pytest.mark.parametrize('spelling', ['--filterPreset', '--filter-preset'])
@pytest.mark.parametrize('preset', ['conservative', 'relaxed'])
def test_genomad_parser_accepts_filter_preset(genomad_inputs, spelling, preset):
    from viral_ngs import metagenomics

    with patch('viral_ngs.metagenomics.genomad.Genomad') as mock_genomad:
        parser = metagenomics.parser_genomad(argparse.ArgumentParser())
        args = parser.parse_args([
            genomad_inputs['fasta'],
            genomad_inputs['db_path'],
            genomad_inputs['out_dir'],
            spelling, preset,
        ])
        args.func_main(args)

        kwargs = mock_genomad.return_value.end_to_end.call_args[1]

    assert kwargs['filter_preset'] == preset
