# Unit tests for kallisto
import csv
import gzip
import hashlib
import io
import json
import os
import subprocess
from unittest.mock import MagicMock, patch
import anndata
import numpy as np
import pytest
import scipy.sparse

from viral_ngs.classify import kallisto
from viral_ngs.core import file as util_file
from viral_ngs.core import misc as util_misc


@pytest.fixture
def kallisto_tool():
    with patch('viral_ngs.classify.kallisto.shutil.which', return_value='/usr/bin/kb'):
        yield kallisto.Kallisto()


@pytest.fixture
def kallisto_inputs():
    base = os.path.join(util_file.get_test_input_path(), 'TestKallisto')
    paths = {
        'fastq': os.path.join(base, 'SRR12340077.2.sample.fastq.gz'),
        'bam': os.path.join(util_file.get_test_input_path(), 'G5012.3.testreads.bam'),
        'index': os.path.join(base, 'palmdb.corona.idx'),
        't2g': os.path.join(base, 'palmdb_clustered_t2g.txt'),
    }
    for p in paths.values():
        assert os.path.exists(p), f'Missing expected kallisto test input: {p}'
    return paths


def test_build_invokes_ref_with_expected_arguments(kallisto_tool, kallisto_inputs):
    with patch('viral_ngs.classify.kallisto.subprocess.Popen', autospec=True) as mock_popen:
        mock_process = mock_popen.return_value
        mock_process.communicate.return_value = ('', '')
        mock_process.returncode = 0

        kallisto_tool.build(kallisto_inputs['fastq'], kallisto_inputs['index'], workflow='custom', kmer_len=27, protein=True, num_threads=9)

        args = mock_popen.call_args[0][0]
        assert ['kb', 'ref'] == args[:2]
        assert util_misc.list_contains(['-i', kallisto_inputs['index']], args)
        assert util_misc.list_contains(['-k', '27'], args)
        assert util_misc.list_contains(['--workflow', 'custom'], args)
        assert '--aa' in args
        expected_threads = str(util_misc.sanitize_thread_count(9))
        assert util_misc.list_contains(['-t', expected_threads], args)
        assert args[-1] == kallisto_inputs['fastq']


def test_version_parses_kb_python_version_from_micromamba_json(kallisto_tool):
    package_json = (
        '[\n'
        '  {\n'
        '    "name": "kb-python",\n'
        '    "version": "0.30.2",\n'
        '    "dist_name": "kb-python-0.30.2-pyh106432d_0"\n'
        '  }\n'
        ']\n'
    )

    with patch(
        'viral_ngs.classify.kallisto.subprocess.run',
        return_value=subprocess.CompletedProcess(
            ['micromamba', 'list', 'kb-python', '--json'],
            0,
            stdout=package_json,
            stderr='',
        ),
    ) as mock_run:
        assert kallisto_tool.version() == '0.30.2'

    mock_run.assert_called_once_with(
        ['micromamba', 'list', 'kb-python', '--json'],
        capture_output=True,
        text=True,
        check=True,
    )


def test_version_returns_unknown_when_micromamba_fails(kallisto_tool):
    with patch(
        'viral_ngs.classify.kallisto.subprocess.run',
        side_effect=subprocess.CalledProcessError(1, ['micromamba', 'list', 'kb-python', '--json']),
    ):
        assert kallisto_tool.version() == 'unknown'


def test_execute_raises_when_kb_writes_traceback_with_zero_return_code(kallisto_tool):
    with patch('viral_ngs.classify.kallisto.subprocess.Popen', autospec=True) as mock_popen:
        mock_process = mock_popen.return_value
        mock_process.communicate.return_value = ('', 'Traceback (most recent call last)\nboom\n')
        mock_process.returncode = 0

        with pytest.raises(subprocess.CalledProcessError) as exc_info:
            kallisto_tool.execute('kb count', None)

    assert exc_info.value.returncode == 1


def test_classify_runs_count_single_end_from_bam(kallisto_tool, kallisto_inputs):
    """Test classify with BAM input - should convert to FASTQ via Picard"""
    mkstemp_vals = ['single.1.fastq', 'single.2.fastq', 'single.s.fastq']
    size_map = {
        'single.2.fastq': 1,
        'single.s.fastq': 10,
    }

    with patch('viral_ngs.classify.kallisto.file.mkstempfname', side_effect=mkstemp_vals), \
         patch('viral_ngs.classify.kallisto.os.unlink'), \
         patch('viral_ngs.classify.kallisto.picard.SamToFastqTool', autospec=True) as picard_cls, \
         patch('viral_ngs.classify.kallisto.picard.PicardTools.dict_to_picard_opts', return_value='clip-opts'), \
         patch('viral_ngs.classify.kallisto.samtools.SamtoolsTool', autospec=True) as samtools_cls, \
         patch('viral_ngs.classify.kallisto.subprocess.Popen', autospec=True) as mock_popen, \
         patch('viral_ngs.classify.kallisto.os.path.getsize', side_effect=lambda path: size_map.get(path, 1000)), \
         patch.object(kallisto_tool, '_finalize_count_outputs') as finalize_outputs, \
         patch.object(kallisto_tool, '_write_read_order') as write_order, \
         patch.object(kallisto_tool, '_sha256_file', return_value='digest'):

        picard_cls.illumina_clipping_attribute = 'XT'
        picard = picard_cls.return_value
        picard.jvmMemDefault = '4G'
        picard.execute.return_value = None

        samtools = samtools_cls.return_value
        samtools.isEmpty.return_value = False

        mock_process = mock_popen.return_value
        mock_process.communicate.return_value = ('', '')
        mock_process.returncode = 0

        kallisto_tool.classify(kallisto_inputs['bam'], kallisto_inputs['index'], 'out_dir', kallisto_inputs['t2g'], num_threads=3, loom=True)

        args = mock_popen.call_args[0][0]
        assert ['kb', 'count'] == args[:2]
        assert args[-1] == 'single.s.fastq'
        assert util_misc.list_contains(['--parity', 'single'], args)
        assert '--loom' in args
        assert '--h5ad' in args
        assert '--num' in args
        expected_threads = str(util_misc.sanitize_thread_count(3))
        assert util_misc.list_contains(['-t', expected_threads], args)
        finalize_outputs.assert_called_once_with('out_dir', 'G5012.3.testreads')
        write_order.assert_called_once_with(
            'out_dir',
            read_numbers=True,
            parity='single',
            technology='bulk',
            reads_bytes=10,
            reads_sha256='digest',
        )
        picard.execute.assert_called_once_with(
            kallisto_inputs['bam'],
            'single.1.fastq',
            'single.2.fastq',
            outFastq0='single.s.fastq',
            picardOptions='clip-opts',
            JVMmemory='4G',
        )


def test_classify_runs_count_with_fastq_input(kallisto_tool, kallisto_inputs):
    """Test classify with FASTQ input - should skip Picard and use file directly"""
    with patch('viral_ngs.classify.kallisto.os.path.exists', return_value=True), \
         patch('viral_ngs.classify.kallisto.subprocess.Popen', autospec=True) as mock_popen, \
         patch('viral_ngs.classify.kallisto.samtools.SamtoolsTool', autospec=True) as samtools_cls, \
         patch.object(kallisto_tool, '_finalize_count_outputs') as finalize_outputs, \
         patch.object(kallisto_tool, '_write_read_order') as write_order, \
         patch.object(kallisto_tool, '_sha256_file', return_value='digest'):

        samtools = samtools_cls.return_value
        samtools.isEmpty.return_value = False

        mock_process = mock_popen.return_value
        mock_process.communicate.return_value = ('', '')
        mock_process.returncode = 0

        kallisto_tool.classify(kallisto_inputs['fastq'], kallisto_inputs['index'], 'out_dir', kallisto_inputs['t2g'], num_threads=3)

        args = mock_popen.call_args[0][0]
        assert ['kb', 'count'] == args[:2]
        assert args[-1] == kallisto_inputs['fastq']
        assert util_misc.list_contains(['--parity', 'single'], args)
        assert '--h5ad' in args
        assert '--num' in args
        expected_threads = str(util_misc.sanitize_thread_count(3))
        assert util_misc.list_contains(['-t', expected_threads], args)
        finalize_outputs.assert_called_once_with('out_dir', 'SRR12340077.2.sample')
        write_order.assert_called_once_with(
            'out_dir',
            read_numbers=True,
            parity='single',
            technology='bulk',
            reads_bytes=os.path.getsize(kallisto_inputs['fastq']),
            reads_sha256='digest',
        )


def test_classify_omits_read_numbers_for_paired_parity(kallisto_tool, kallisto_inputs):
    with patch('viral_ngs.classify.kallisto.os.path.exists', return_value=True), \
         patch('viral_ngs.classify.kallisto.subprocess.Popen', autospec=True) as mock_popen, \
         patch('viral_ngs.classify.kallisto.samtools.SamtoolsTool', autospec=True) as samtools_cls, \
         patch.object(kallisto_tool, '_finalize_count_outputs') as finalize_outputs, \
         patch.object(kallisto_tool, '_write_read_order') as write_order, \
         patch.object(kallisto_tool, '_sha256_file', return_value='digest'):

        samtools = samtools_cls.return_value
        samtools.isEmpty.return_value = False

        mock_process = mock_popen.return_value
        mock_process.communicate.return_value = ('', '')
        mock_process.returncode = 0

        kallisto_tool.classify(
            kallisto_inputs['fastq'],
            kallisto_inputs['index'],
            'out_dir',
            kallisto_inputs['t2g'],
            parity='paired',
            num_threads=3,
        )

        args = mock_popen.call_args[0][0]
        assert ['kb', 'count'] == args[:2]
        assert '--num' not in args
        finalize_outputs.assert_called_once_with('out_dir', 'SRR12340077.2.sample')
        write_order.assert_called_once_with(
            'out_dir',
            read_numbers=False,
            parity='paired',
            technology='bulk',
            reads_bytes=os.path.getsize(kallisto_inputs['fastq']),
            reads_sha256='digest',
        )

@pytest.mark.parametrize('missing_name', ['missing.bam', 'missing.fastq'])
def test_classify_raises_when_input_is_missing(kallisto_tool, kallisto_inputs, tmp_path, missing_name):
    missing_input = tmp_path / missing_name

    with pytest.raises(FileNotFoundError, match=missing_name):
        kallisto_tool.classify(str(missing_input), kallisto_inputs['index'], str(tmp_path / 'out'), kallisto_inputs['t2g'])


def test_classify_returns_early_when_bam_is_empty(kallisto_tool, kallisto_inputs, tmp_path):
    mkstemp_vals = ['ignored.1.fastq', 'ignored.2.fastq', 'ignored.s.fastq']
    out_dir = str(tmp_path / 'empty-kallisto-out')

    with patch('viral_ngs.classify.kallisto.file.mkstempfname', side_effect=mkstemp_vals), \
         patch('viral_ngs.classify.kallisto.os.unlink'), \
         patch('viral_ngs.classify.kallisto.samtools.SamtoolsTool', autospec=True) as samtools_cls:

        samtools = samtools_cls.return_value
        samtools.isEmpty.return_value = True

        kallisto_tool.classify(kallisto_inputs['bam'], kallisto_inputs['index'], out_dir, kallisto_inputs['t2g'])

    h5ad_path = os.path.join(out_dir, 'adata.h5ad')
    counts_tsv = os.path.join(out_dir, 'counts.tsv')
    assert os.path.exists(h5ad_path)
    assert os.path.exists(counts_tsv)

    adata = anndata.read_h5ad(h5ad_path)
    assert adata.shape == (1, 0)
    assert adata.obs_names.tolist() == ['G5012.3.testreads']
    assert adata.obs['sample'].tolist() == ['G5012.3.testreads']
    assert adata.obs['batch_name'].tolist() == ['G5012.3.testreads']

    with open(counts_tsv) as inf:
        assert inf.read() == 'sample_id\tdb_hit_id\tcount\n'

    for name in ('output.bus', 'matrix.ec', 'transcripts.txt'):
        path = os.path.join(out_dir, name)
        assert os.path.exists(path)
        assert os.path.getsize(path) == 0
    with open(os.path.join(out_dir, 'read_order.json')) as inf:
        assert json.load(inf) == {
            'empty': True,
            'parity': 'single',
            'read_numbers': False,
            'reads_bytes': 0,
            'reads_sha256': '',
            'technology': 'bulk',
        }

def test_write_empty_count_outputs_creates_h5ad_and_header_only_counts(kallisto_tool, tmp_path):
    kallisto_tool._write_empty_count_outputs(str(tmp_path), 'empty-sample')

    h5ad_path = tmp_path / 'adata.h5ad'
    counts_tsv = tmp_path / 'counts.tsv'

    assert h5ad_path.exists()
    assert counts_tsv.exists()

    adata = anndata.read_h5ad(h5ad_path)
    assert adata.shape == (1, 0)
    assert adata.obs_names.tolist() == ['empty-sample']
    assert adata.obs['sample'].tolist() == ['empty-sample']
    assert adata.obs['batch_name'].tolist() == ['empty-sample']

    with open(counts_tsv) as inf:
        assert inf.read() == 'sample_id\tdb_hit_id\tcount\n'

def read_tsv(path):
    with open(path) as inf:
        return list(csv.DictReader(inf, delimiter='\t'))


def test_sample_name_from_input_strips_known_suffixes():
    assert kallisto.Kallisto._sample_name_from_input('/path/sample.fastq.gz') == 'sample'
    assert kallisto.Kallisto._sample_name_from_input('/path/sample.fq.gz') == 'sample'
    assert kallisto.Kallisto._sample_name_from_input('/path/sample.fastq') == 'sample'
    assert kallisto.Kallisto._sample_name_from_input('/path/sample.fq') == 'sample'
    assert kallisto.Kallisto._sample_name_from_input('/path/sample.bam') == 'sample'
    assert kallisto.Kallisto._sample_name_from_input('/path/sample.txt') == 'sample'


@pytest.mark.parametrize('matrix', [
    np.array([[1, 0, 2], [0, 3, 0]]),
    scipy.sparse.csr_matrix([[1, 0, 2], [0, 3, 0]]),
])
def test_write_counts_tsv_from_h5ad_writes_long_form_counts(kallisto_tool, tmp_path, matrix):
    h5ad_path = tmp_path / 'adata.h5ad'
    out_tsv = tmp_path / 'counts.tsv'
    adata = anndata.AnnData(matrix)
    adata.obs_names = ['barcode1', 'barcode2']
    adata.obs['sample'] = ['sample1', 'sample2']
    adata.var_names = ['hit1', 'hit2', 'hit3']
    adata.write_h5ad(h5ad_path)

    kallisto_tool.write_counts_tsv_from_h5ad(str(h5ad_path), str(out_tsv))

    assert read_tsv(out_tsv) == [
        {'sample_id': 'sample1', 'db_hit_id': 'hit1', 'count': '1'},
        {'sample_id': 'sample1', 'db_hit_id': 'hit3', 'count': '2'},
        {'sample_id': 'sample2', 'db_hit_id': 'hit2', 'count': '3'},
    ]


def test_write_counts_tsv_from_empty_h5ad_writes_header_only(kallisto_tool, tmp_path):
    h5ad_path = tmp_path / 'empty.h5ad'
    out_tsv = tmp_path / 'counts.tsv'
    adata = anndata.AnnData(np.zeros((0, 2)))
    adata.var_names = ['hit1', 'hit2']
    adata.write_h5ad(h5ad_path)

    kallisto_tool.write_counts_tsv_from_h5ad(str(h5ad_path), str(out_tsv))

    with open(out_tsv) as inf:
        assert inf.read() == 'sample_id\tdb_hit_id\tcount\n'


def test_write_counts_tsv_from_h5ad_rejects_fractional_counts(kallisto_tool, tmp_path):
    h5ad_path = tmp_path / 'counts.h5ad'
    out_tsv = tmp_path / 'counts.tsv'
    adata = anndata.AnnData(np.array([[1.5]]))
    adata.obs_names = ['sample1']
    adata.var_names = ['hit1']
    adata.write_h5ad(h5ad_path)

    with pytest.raises(ValueError, match='Non-integer kallisto count'):
        kallisto_tool.write_counts_tsv_from_h5ad(str(h5ad_path), str(out_tsv))


def test_extract_hit_ids_from_h5ad_rejects_multi_sample_h5ad(kallisto_tool, tmp_path):
    h5ad_path = tmp_path / 'multi_sample.h5ad'
    adata = anndata.AnnData(np.array([[1, 0], [0, 2]]))
    adata.obs_names = ['sample1', 'sample2']
    adata.var_names = ['hit1', 'hit2']
    adata.write_h5ad(h5ad_path)

    with pytest.raises(ValueError, match='Expected single-sample h5ad'):
        kallisto_tool.extract_hit_ids_from_h5ad(str(h5ad_path))


def test_write_top_taxa_report_from_counts_tsv_filters_and_ranks_focal_taxon(kallisto_tool, tmp_path):
    counts_tsv = tmp_path / 'counts.tsv'
    counts_tsv.write_text(
        'sample_id\tdb_hit_id\tcount\n'
        'sampleA\thit1\t3\n'
        'sampleA\thit2\t2\n'
        'sampleA\thit3\t5\n'
        'sampleB\thit1\t1\n'
        'sampleB\thit4\t0\n'
    )
    taxonomy_map = tmp_path / 'taxonomy.csv'
    taxonomy_map.write_text(
        'palmDB_ID,palmDB_ID,tax_level_1,tax_level_2,tax_level_3,strand\n'
        'hit1,hit1,Viruses,.,Coronaviridae,+\n'
        'hit2,hit2,Viruses,Filoviridae,.,+\n'
        'hit3,hit3,Bacteria,Firmicutes,.,+\n'
    )
    out_report = tmp_path / 'top_taxa.tsv'

    kallisto_tool.write_top_taxa_report_from_counts_tsv(
        str(counts_tsv),
        str(out_report),
        id_to_tax_map=str(taxonomy_map),
        target_taxon='Viruses',
    )

    assert read_tsv(out_report) == [
        {
            'focal_taxon_name': 'Viruses',
            'focal_taxon_count': '6',
            'palmdb_id': 'hit1',
            'hit_id': 'Coronaviridae',
            'hit_lowest_taxa_name': 'Coronaviridae',
            'hit_reads': '4',
            'pct_of_focal': '66.66666666666667',
        },
        {
            'focal_taxon_name': 'Viruses',
            'focal_taxon_count': '6',
            'palmdb_id': 'hit2',
            'hit_id': 'Filoviridae',
            'hit_lowest_taxa_name': 'Filoviridae',
            'hit_reads': '2',
            'pct_of_focal': '33.333333333333336',
        },
    ]


def test_write_top_taxa_report_from_headerless_taxonomy_map_ignores_trailing_strand(kallisto_tool, tmp_path):
    counts_tsv = tmp_path / 'counts.tsv'
    counts_tsv.write_text('sample_id\tdb_hit_id\tcount\nsampleA\tu104347\t429\n')
    taxonomy_map = tmp_path / 'taxonomy.csv'
    taxonomy_map.write_text(
        'u104347,Viruses,u1,Pisuviricota,Pisoniviricetes,Nidovirales,'
        'Coronaviridae,Betacoronavirus,'
        'Severe acute respiratory syndrome-related coronavirus,-ssRNA\n'
    )
    out_report = tmp_path / 'top_taxa.tsv'

    kallisto_tool.write_top_taxa_report_from_counts_tsv(
        str(counts_tsv),
        str(out_report),
        id_to_tax_map=str(taxonomy_map),
        target_taxon='Viruses',
    )

    assert read_tsv(out_report) == [
        {
            'focal_taxon_name': 'Viruses',
            'focal_taxon_count': '429',
            'palmdb_id': 'u104347',
            'hit_id': 'Severe acute respiratory syndrome-related coronavirus',
            'hit_lowest_taxa_name': 'Severe acute respiratory syndrome-related coronavirus',
            'hit_reads': '429',
            'pct_of_focal': '100.0',
        },
    ]


def test_load_id_to_tax_map_includes_first_headerless_row(kallisto_tool, tmp_path):
    taxonomy_map = tmp_path / 'taxonomy.csv'
    taxonomy_map.write_text(
        'u1,Viruses,u1,Pisuviricota,Pisoniviricetes,Nidovirales,'
        'Coronaviridae,Betacoronavirus,'
        'Severe acute respiratory syndrome-related coronavirus,+ssRNA\n'
    )

    assert kallisto_tool._load_id_to_tax_map(str(taxonomy_map), taxonomy_level='deepest') == {
        'u1': (
            'Viruses;u1;Pisuviricota;Pisoniviricetes;Nidovirales;Coronaviridae;'
            'Betacoronavirus;Severe acute respiratory syndrome-related coronavirus',
            'Severe acute respiratory syndrome-related coronavirus',
        )
    }


def test_write_top_taxa_report_from_counts_tsv_without_taxonomy_reports_all_hits(kallisto_tool, tmp_path):
    counts_tsv = tmp_path / 'counts.tsv'
    counts_tsv.write_text(
        'sample_id\tdb_hit_id\tcount\n'
        'sampleA\thit2\t2\n'
        'sampleA\thit1\t3\n'
    )
    out_report = tmp_path / 'top_taxa.tsv'

    kallisto_tool.write_top_taxa_report_from_counts_tsv(str(counts_tsv), str(out_report))

    assert read_tsv(out_report) == [
        {
            'focal_taxon_name': 'Viruses',
            'focal_taxon_count': '5',
            'palmdb_id': 'hit1',
            'hit_id': 'hit1',
            'hit_lowest_taxa_name': 'hit1',
            'hit_reads': '3',
            'pct_of_focal': '60.0',
        },
        {
            'focal_taxon_name': 'Viruses',
            'focal_taxon_count': '5',
            'palmdb_id': 'hit2',
            'hit_id': 'hit2',
            'hit_lowest_taxa_name': 'hit2',
            'hit_reads': '2',
            'pct_of_focal': '40.0',
        },
    ]


def test_write_top_taxa_report_from_counts_tsv_writes_zero_row_for_no_focal_hits(kallisto_tool, tmp_path):
    counts_tsv = tmp_path / 'counts.tsv'
    counts_tsv.write_text('sample_id\tdb_hit_id\tcount\nsampleA\thit1\t3\n')
    taxonomy_map = tmp_path / 'taxonomy.tsv'
    taxonomy_map.write_text('id\ttax_level_1\ttax_level_2\nhit1\tBacteria\tFirmicutes\n')
    out_report = tmp_path / 'top_taxa.tsv'

    kallisto_tool.write_top_taxa_report_from_counts_tsv(
        str(counts_tsv),
        str(out_report),
        id_to_tax_map=str(taxonomy_map),
        target_taxon='Viruses',
    )

    assert read_tsv(out_report) == [
        {
            'focal_taxon_name': 'Viruses',
            'focal_taxon_count': '0',
            'palmdb_id': '',
            'hit_id': '',
            'hit_lowest_taxa_name': '',
            'hit_reads': '0',
            'pct_of_focal': '0.0',
        },
    ]


def test_write_top_taxa_report_from_counts_tsv_validates_counts_schema(kallisto_tool, tmp_path):
    counts_tsv = tmp_path / 'bad_counts.tsv'
    counts_tsv.write_text('sample_id\tdb_hit_id\nsampleA\thit1\n')

    with pytest.raises(ValueError, match='missing required columns'):
        kallisto_tool.write_top_taxa_report_from_counts_tsv(str(counts_tsv), str(tmp_path / 'top_taxa.tsv'))


def test_write_top_taxa_report_from_counts_tsv_rejects_invalid_count(kallisto_tool, tmp_path):
    counts_tsv = tmp_path / 'bad_counts.tsv'
    counts_tsv.write_text('sample_id\tdb_hit_id\tcount\nsampleA\thit1\t1.5\n')

    with pytest.raises(ValueError, match='Non-integer count'):
        kallisto_tool.write_top_taxa_report_from_counts_tsv(str(counts_tsv), str(tmp_path / 'top_taxa.tsv'))


def test_write_read_order_writes_json(tmp_path, kallisto_tool):
    kallisto_tool._write_read_order(
        str(tmp_path),
        read_numbers=True,
        parity='single',
        technology='bulk',
        reads_bytes=42,
        reads_sha256='ab',
    )
    with open(tmp_path / 'read_order.json') as inf:
        assert json.load(inf) == {
            'empty': False,
            'parity': 'single',
            'read_numbers': True,
            'reads_bytes': 42,
            'reads_sha256': 'ab',
            'technology': 'bulk',
        }


def test_sha256_file_matches_hashlib(tmp_path):
    data = b'ACGT0123456789\n' * 100000
    sample = tmp_path / 'sample.fastq'
    sample.write_bytes(data)
    assert kallisto.Kallisto._sha256_file(str(sample)) == hashlib.sha256(data).hexdigest()


def test_single_target_ecs_keeps_only_single_targeted_ecs(tmp_path):
    txnames = tmp_path / 'transcripts.txt'
    txnames.write_text('tA1\ntA2\ntB1\ntX\n')
    t2g = tmp_path / 't2g.txt'
    t2g.write_text('tA1\tgA\ntA2\tgA\ntB1\tgB\n')
    ecmap = tmp_path / 'matrix.ec'
    ecmap.write_text('0\t0\n1\t0,1\n2\t0,2\n3\t2\n4\t3\n5\t1,3\n')

    assert kallisto.Kallisto._single_target_ecs(
        str(ecmap), str(txnames), str(t2g), {'gA'}
    ) == {0: 'gA', 1: 'gA', 5: 'gA'}


def test_read_numbers_by_target_parses_bustools_text():
    def make_proc(lines, returncode=0):
        proc = MagicMock()
        proc.stdout = io.StringIO(''.join(lines))
        proc.wait.return_value = returncode
        proc.returncode = returncode
        return proc

    with patch.object(kallisto.Kallisto, '_bustools_path', return_value='/usr/bin/bustools'):
        with patch(
            'viral_ngs.classify.kallisto.subprocess.Popen',
            return_value=make_proc([
                'AAAA\tTTTT\t1\t1\t7\n',
                'AAAA\tTTTT\t5\t1\t2\n',
                'AAAA\tTTTT\t9\t1\t4\n',
            ]),
        ) as mock_popen:
            result = kallisto.Kallisto._read_numbers_by_target('output.bus', {1: 'gA', 5: 'gA'})
        assert result == {'gA': [2, 7]}
        assert mock_popen.call_args[0][0] == ['/usr/bin/bustools', 'text', '-f', '-p', 'output.bus']

        with patch(
            'viral_ngs.classify.kallisto.subprocess.Popen',
            return_value=make_proc([
                'AAAA\tTTTT\t1\t1\t7\n',
                'AAAA\tTTTT\t5\t1\t7\n',
            ]),
        ):
            with pytest.raises(ValueError, match='Read number 7 appears in more than one record'):
                kallisto.Kallisto._read_numbers_by_target('output.bus', {1: 'gA', 5: 'gA'})

        with patch(
            'viral_ngs.classify.kallisto.subprocess.Popen',
            return_value=make_proc([], returncode=1),
        ):
            with pytest.raises(subprocess.CalledProcessError):
                kallisto.Kallisto._read_numbers_by_target('output.bus', {1: 'gA'})


def test_write_summary_tsvs_orders_by_target_then_read_number(tmp_path, kallisto_tool):
    fastq = tmp_path / 'reads.fastq'
    fastq.write_text(
        '@r0 comment\nACGT\n+\n!!!!\n'
        '@r1/1\nACGTA\n+\n!!!!!\n'
        '@r2\tc2\nACGTAC\n+\n!!!!!!\n'
        '@r3\nACG\n+\n!!!\n'
        '@r4 extra info\nACGTACG\n+\n!!!!!!!\n'
        '@r5\nAC\n+\n!!\n'
    )
    taxonomy_map = tmp_path / 'taxonomy.csv'
    taxonomy_map.write_text(
        'palmDB_ID,palmDB_ID,tax_level_1,tax_level_2,strand\n'
        'u1,u1,Viruses,Coronaviridae,+\n'
    )
    out_dir = tmp_path / 'out'

    kallisto_tool._write_summary_tsvs(
        str(out_dir),
        str(fastq),
        {'u2': [1, 4], 'u1': [3]},
        sample_name='sampleA',
        id_to_tax_map=str(taxonomy_map),
        taxonomy_level='deepest',
    )

    assert (out_dir / 'read_hits.tsv').read_text() == (
        'read_id\tdb_hit_id\n'
        'r3\tu1\n'
        'r1/1\tu2\n'
        'r4\tu2\n'
    )
    assert (out_dir / 'summary.tsv').read_text() == (
        'SAMPLE_ID\tREAD_ID\tDB_ID\tTAXONOMY_LINEAGE\tTAXONOMY_NAME\tSEQUENCE_LENGTH\n'
        'sampleA\tr3\tu1\tViruses;Coronaviridae\tCoronaviridae\t3\n'
        'sampleA\tr1/1\tu2\tUnclassified RdRP\tUnclassified RdRP\t5\n'
        'sampleA\tr4\tu2\tUnclassified RdRP\tUnclassified RdRP\t7\n'
    )


def test_write_summary_tsvs_raises_when_fastq_is_short(tmp_path, kallisto_tool):
    fastq = tmp_path / 'short.fastq'
    fastq.write_text(
        '@r0\nACGT\n+\n!!!!\n'
        '@r1\nACGT\n+\n!!!!\n'
        '@r2\nACGT\n+\n!!!!\n'
    )
    with pytest.raises(ValueError, match='references read number 10'):
        kallisto_tool._write_summary_tsvs(str(tmp_path / 'out'), str(fastq), {'u1': [10]}, sample_name='s')


def test_write_target_fastqs_writes_kseq_formatted_records(tmp_path, kallisto_tool):
    fastq = tmp_path / 'reads.fastq'
    fastq.write_text(
        '@r0 comment\nACGT\n+\n!!!!\n'
        '@r1/1\nACGTA\n+\n!!!!!\n'
        '@r2\tc2\nACGTAC\n+\n######\n'
        '@r3\nACG\n+\n$$$\n'
        '@r4 extra info\nACGTACG\n+\n%%%%%%%\n'
        '@r5\nAC\n+\n&&\n'
    )
    out_dir = tmp_path / 'extract'

    kallisto_tool._write_target_fastqs(
        str(out_dir),
        str(fastq),
        targets=['u1', 'u2', 'u3'],
        read_numbers_by_target={'u2': [2, 0], 'u1': [3]},
    )

    with gzip.open(out_dir / 'u1' / '1.fastq.gz', 'rb') as inf:
        assert inf.read().decode() == '@r3\nACG\n+\n$$$\n'
    with gzip.open(out_dir / 'u2' / '1.fastq.gz', 'rb') as inf:
        assert inf.read().decode() == '@r0 comment\nACGT\n+\n!!!!\n@r2 c2\nACGTAC\n+\n######\n'
    assert (out_dir / 'u3' / '1.fastq.gz').exists()
    with gzip.open(out_dir / 'u3' / '1.fastq.gz', 'rb') as inf:
        assert inf.read().decode() == ''


def test_read_summary_without_targets_writes_headers_only(tmp_path, kallisto_tool):
    reads = tmp_path / 'reads.bam'
    reads.write_bytes(b'placeholder')
    h5ad = tmp_path / 'adata.h5ad'
    adata = anndata.AnnData(np.zeros((1, 2), dtype=np.int64))
    adata.obs_names = ['s']
    adata.var_names = ['u1', 'u2']
    adata.write_h5ad(h5ad)
    read_order = tmp_path / 'read_order.json'
    read_order.write_text(json.dumps({
        'empty': False,
        'parity': 'single',
        'read_numbers': True,
        'reads_bytes': 11,
        'reads_sha256': 'abc',
        'technology': 'bulk',
    }))
    out_dir = tmp_path / 'summary'

    with patch.object(kallisto_tool, '_count_fastq', side_effect=AssertionError('should not convert')):
        kallisto_tool.read_summary(
            str(reads),
            str(tmp_path / 'output.bus'),
            str(tmp_path / 'matrix.ec'),
            str(tmp_path / 'transcripts.txt'),
            str(read_order),
            str(h5ad),
            str(tmp_path / 't2g.txt'),
            str(out_dir),
        )

    assert (out_dir / 'read_hits.tsv').read_text() == 'read_id\tdb_hit_id\n'
    assert (out_dir / 'summary.tsv').read_text() == (
        'SAMPLE_ID\tREAD_ID\tDB_ID\tTAXONOMY_LINEAGE\tTAXONOMY_NAME\tSEQUENCE_LENGTH\n'
    )


def test_extract_with_targets_but_no_assigned_reads_writes_empty_files(tmp_path, kallisto_tool):
    reads = tmp_path / 'reads.bam'
    reads.write_bytes(b'placeholder')
    h5ad = tmp_path / 'adata.h5ad'
    adata = anndata.AnnData(np.array([[2]], dtype=np.int64))
    adata.obs_names = ['s']
    adata.var_names = ['u1']
    adata.write_h5ad(h5ad)
    read_order = tmp_path / 'read_order.json'
    read_order.write_text(json.dumps({
        'empty': False,
        'parity': 'single',
        'read_numbers': True,
        'reads_bytes': 11,
        'reads_sha256': 'abc',
        'technology': 'bulk',
    }))
    out_dir = tmp_path / 'extract'

    with patch.object(kallisto_tool, '_single_target_ecs', return_value={0: 'u1'}), \
         patch.object(kallisto_tool, '_read_numbers_by_target', return_value={}), \
         patch.object(kallisto_tool, '_count_fastq', side_effect=AssertionError('should not convert')):
        kallisto_tool.extract(
            str(reads),
            str(tmp_path / 'output.bus'),
            str(tmp_path / 'matrix.ec'),
            str(tmp_path / 'transcripts.txt'),
            str(read_order),
            str(h5ad),
            str(tmp_path / 't2g.txt'),
            str(out_dir),
        )

    extracted = out_dir / 'u1' / '1.fastq.gz'
    assert extracted.exists()
    with gzip.open(extracted, 'rb') as inf:
        assert inf.read().decode() == ''


def test_assigned_reads_rejects_count_run_without_read_numbers(tmp_path, kallisto_tool):
    reads = tmp_path / 'reads.fastq'
    reads.write_text('@r0\nACGT\n+\n!!!!\n')
    h5ad = tmp_path / 'adata.h5ad'
    adata = anndata.AnnData(np.array([[1]], dtype=np.int64))
    adata.obs_names = ['s']
    adata.var_names = ['u1']
    adata.write_h5ad(h5ad)
    read_order = tmp_path / 'read_order.json'
    read_order.write_text(json.dumps({
        'empty': False,
        'parity': 'paired',
        'read_numbers': False,
        'reads_bytes': reads.stat().st_size,
        'reads_sha256': hashlib.sha256(reads.read_bytes()).hexdigest(),
        'technology': 'bulk',
    }))

    with pytest.raises(ValueError, match='read numbers were not recorded'):
        with kallisto_tool._assigned_reads(
            str(reads),
            str(tmp_path / 'output.bus'),
            str(tmp_path / 'matrix.ec'),
            str(tmp_path / 'transcripts.txt'),
            str(read_order),
            str(h5ad),
            str(tmp_path / 't2g.txt'),
            threshold=1,
        ):
            pass


def test_assigned_reads_rejects_same_size_different_reads(tmp_path, kallisto_tool):
    reads = tmp_path / 'reads.fastq'
    reads.write_text('@r0\nACGT\n+\n!!!!\n')
    other = b'@r0\nTGCA\n+\n!!!!\n'
    assert len(other) == reads.stat().st_size
    h5ad = tmp_path / 'adata.h5ad'
    adata = anndata.AnnData(np.array([[1]], dtype=np.int64))
    adata.obs_names = ['s']
    adata.var_names = ['u1']
    adata.write_h5ad(h5ad)
    read_order = tmp_path / 'read_order.json'
    read_order.write_text(json.dumps({
        'empty': False,
        'parity': 'single',
        'read_numbers': True,
        'reads_bytes': reads.stat().st_size,
        'reads_sha256': hashlib.sha256(other).hexdigest(),
        'technology': 'bulk',
    }))

    with patch.object(kallisto_tool, '_single_target_ecs', return_value={0: 'u1'}), \
         patch.object(kallisto_tool, '_read_numbers_by_target', return_value={'u1': [0]}):
        with pytest.raises(ValueError, match='differ from the reads the count step aligned'):
            with kallisto_tool._assigned_reads(
                str(reads),
                str(tmp_path / 'output.bus'),
                str(tmp_path / 'matrix.ec'),
                str(tmp_path / 'transcripts.txt'),
                str(read_order),
                str(h5ad),
                str(tmp_path / 't2g.txt'),
                threshold=1,
            ):
                pass


def test_iter_fastq_records_rejects_malformed_fastq(tmp_path):
    malformed = tmp_path / 'bad.fastq'
    malformed.write_text('not-a-header\nACGT\n+\n!!!!\n')

    with pytest.raises(ValueError, match='Expected FASTQ header'):
        list(kallisto.Kallisto._iter_fastq_records(str(malformed)))

    truncated = tmp_path / 'truncated.fastq'
    truncated.write_text('@read\nACGT\n+\n')

    with pytest.raises(ValueError, match='Unexpected end of FASTQ record'):
        list(kallisto.Kallisto._iter_fastq_records(str(truncated)))
