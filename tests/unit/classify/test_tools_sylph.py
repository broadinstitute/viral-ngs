# Unit tests for the sylph wrapper and its metagenomics.py commands
import argparse
import io
import json
import subprocess
import os
import shutil
import textwrap
from unittest.mock import patch

import pytest

from viral_ngs import metagenomics
from viral_ngs.classify import sylph
from viral_ngs.core import file as util_file
from viral_ngs.core import misc as util_misc


PROFILE_ROWS = [
    # Zaire: high ANI, good containment
    ['sample1', 'refs.fa', '100.0000', '92.0000', '99.50', '0.238',
     '99.40-103.57', '0.238', '0.13-0.45', '1', '1.146', '48/135', '96.72', '0',
     'NC_002549.1 Zaire ebolavirus isolate Ebola virus'],
    # Sudan: lower ANI, weaker containment
    ['sample1', 'refs.fa', '50.0000', '8.0000', '93.10', '0.050',
     'NA-NA', 'LOW', 'NA-NA', '1', '1.000', '9/145', '90.01', '0',
     'NC_006432.1 Sudan ebolavirus isolate Sudan virus'],
    ['sample2', 'refs.fa', '100.0000', '3.0000', '97.00', '0.120',
     'NA-NA', '0.120', 'NA-NA', '1', '1.010', '20/135', '95.00', '0',
     'NC_002549.1 Zaire ebolavirus isolate Ebola virus'],
]


def _write_profile(path, rows=PROFILE_ROWS, header=None):
    header = header or sylph.SYLPH_PROFILE_HEADER
    with open(path, 'wt') as outf:
        outf.write('\t'.join(header) + '\n')
        for row in rows:
            outf.write('\t'.join(row) + '\n')
    return path


@pytest.fixture
def sylph_tool():
    with patch('viral_ngs.classify.sylph.shutil.which', return_value='/usr/bin/sylph'):
        yield sylph.Sylph()


@pytest.fixture
def sylph_inputs():
    base = os.path.join(util_file.get_test_input_path(), 'TestMetagenomicsSimple')
    db_dir = os.path.join(base, 'db')
    return {
        'bam': os.path.join(base, 'test-reads.bam'),
        'tax_dir': os.path.join(db_dir, 'taxonomy'),
        'seqid_map': os.path.join(db_dir, 'library', 'krakenuniq.map'),
        'refs': [
            os.path.join(db_dir, 'library', 'Viruses', 'Zaire_ebolavirus',
                         'GCF_000848505.1_ViralProj14703_genomic.fna'),
            os.path.join(db_dir, 'library', 'Viruses', 'Sudan_ebolavirus',
                         'GCF_000855585.1_ViralProj15012_genomic.fna'),
        ],
    }


# --------------------------------------------------------------- headers

def test_query_header_is_profile_header_without_abundances():
    assert 'Taxonomic_abundance' not in sylph.SYLPH_QUERY_HEADER
    assert 'Sequence_abundance' not in sylph.SYLPH_QUERY_HEADER
    assert 'kmers_reassigned' not in sylph.SYLPH_QUERY_HEADER
    assert sylph.SYLPH_QUERY_HEADER[0] == 'Sample_file'
    assert sylph.SYLPH_QUERY_HEADER[-1] == 'Contig_name'


def test_write_header_only(tmp_path):
    out = str(tmp_path / 'empty.tsv')
    sylph.write_header_only(out)
    with open(out) as inf:
        assert inf.read() == '\t'.join(sylph.SYLPH_PROFILE_HEADER) + '\n'


# ---------------------------------------------------------------- sketch

def test_sketch_genomes_builds_expected_command(sylph_tool, sylph_inputs, tmp_path):
    db_base = str(tmp_path / 'ebola')

    def fake_check_call(cmd, **kwargs):
        open(db_base + '.syldb', 'wt').close()

    with patch('viral_ngs.classify.sylph.subprocess.check_call',
               side_effect=fake_check_call) as mock_check_call:
        db_path = sylph_tool.sketch_genomes(
            sylph_inputs['refs'], db_base, c=100, k=31, num_threads=9)

    args = mock_check_call.call_args[0][0]
    assert args[:2] == ['sylph', 'sketch']
    assert util_misc.list_contains(['-g'] + sylph_inputs['refs'], args)
    assert util_misc.list_contains(['-o', db_base], args)
    assert util_misc.list_contains(['-c', '100'], args)
    assert util_misc.list_contains(['-k', '31'], args)
    assert '-i' in args
    assert util_misc.list_contains(['-t', str(util_misc.sanitize_thread_count(9))], args)
    assert db_path == db_base + '.syldb'


def test_sketch_genomes_without_individual_records(sylph_tool, sylph_inputs, tmp_path):
    db_base = str(tmp_path / 'ebola')
    with patch('viral_ngs.classify.sylph.subprocess.check_call',
               side_effect=lambda cmd, **kw: open(db_base + '.syldb', 'wt').close()) as mock:
        sylph_tool.sketch_genomes(sylph_inputs['refs'], db_base + '.syldb',
                                  individual_records=False)
    assert '-i' not in mock.call_args[0][0]


def test_sketch_genomes_requires_exactly_one_reference_input(sylph_tool, tmp_path,
                                                             sylph_inputs):
    with pytest.raises(ValueError, match='exactly one'):
        sylph_tool.sketch_genomes([], str(tmp_path / 'db'))
    with pytest.raises(ValueError, match='exactly one'):
        sylph_tool.sketch_genomes(sylph_inputs['refs'], str(tmp_path / 'db'),
                                  ref_list=str(tmp_path / 'list.txt'))


def test_sketch_genomes_from_ref_list(sylph_tool, sylph_inputs, tmp_path):
    '''A file of paths keeps a huge reference set off the command line.'''
    ref_list = str(tmp_path / 'refs.txt')
    with open(ref_list, 'wt') as outf:
        outf.write('\n'.join(sylph_inputs['refs']) + '\n')
    db_base = str(tmp_path / 'ebola')

    with patch('viral_ngs.classify.sylph.subprocess.check_call',
               side_effect=lambda cmd, **kw: open(db_base + '.syldb', 'wt').close()) as mock:
        sylph_tool.sketch_genomes(out_db=db_base, ref_list=ref_list, c=100)

    args = mock.call_args[0][0]
    assert util_misc.list_contains(['--gl', ref_list], args)
    assert '-g' not in args


def test_sketch_genomes_rejects_missing_ref_list(sylph_tool, tmp_path):
    with pytest.raises(FileNotFoundError):
        sylph_tool.sketch_genomes(out_db=str(tmp_path / 'db'),
                                  ref_list=str(tmp_path / 'nope.txt'))


def _patch_bam_to_fastq(sizes):
    '''Patch picard/samtools so _sketch_one_bam sees fastqs of the given sizes.'''
    return (
        patch('viral_ngs.classify.sylph.picard.SamToFastqTool', autospec=True),
        patch('viral_ngs.classify.sylph.picard.PicardTools.dict_to_picard_opts',
              return_value='clip-opts'),
        patch('viral_ngs.classify.sylph.samtools.SamtoolsTool', autospec=True),
        patch('viral_ngs.classify.sylph.os.path.getsize',
              side_effect=lambda path: sizes.get(os.path.basename(path), 1000)),
    )


def test_sketch_reads_paired(sylph_tool, sylph_inputs, tmp_path):
    out_dir = str(tmp_path / 'sketches')
    picard_p, opts_p, samtools_p, getsize_p = _patch_bam_to_fastq({})
    with picard_p, opts_p, samtools_p as samtools_cls, getsize_p, \
            patch('viral_ngs.classify.sylph.subprocess.check_call') as mock_check_call, \
            patch('viral_ngs.classify.sylph.os.path.isfile', return_value=True):
        samtools_cls.return_value.isEmpty.return_value = False
        sketches = sylph_tool.sketch_reads(
            [sylph_inputs['bam']], out_dir, sample_names=['mysample'], c=100, num_threads=4)

    args = mock_check_call.call_args[0][0]
    assert args[:2] == ['sylph', 'sketch']
    assert util_misc.list_contains(['-d', out_dir], args)
    assert util_misc.list_contains(['-S', 'mysample'], args)
    assert '-1' in args and '-2' in args
    assert '-r' not in args
    assert sketches == [os.path.join(out_dir, 'mysample.paired.sylsp')]


def test_sketch_reads_single_end(sylph_tool, sylph_inputs, tmp_path):
    out_dir = str(tmp_path / 'sketches')
    # singleton fastq larger than read2 fastq => single-end mode
    sizes = {}

    def getsize(path):
        if path.endswith('.2.fastq'):
            return 0
        if path.endswith('.s.fastq'):
            return 5000
        return 1000

    with patch('viral_ngs.classify.sylph.picard.SamToFastqTool', autospec=True), \
            patch('viral_ngs.classify.sylph.picard.PicardTools.dict_to_picard_opts',
                  return_value='clip-opts'), \
            patch('viral_ngs.classify.sylph.samtools.SamtoolsTool', autospec=True) as samtools_cls, \
            patch('viral_ngs.classify.sylph.os.path.getsize', side_effect=getsize), \
            patch('viral_ngs.classify.sylph.subprocess.check_call') as mock_check_call, \
            patch('viral_ngs.classify.sylph.os.path.isfile', return_value=True):
        samtools_cls.return_value.isEmpty.return_value = False
        sketches = sylph_tool.sketch_reads([sylph_inputs['bam']], out_dir,
                                           sample_names=['single'])

    args = mock_check_call.call_args[0][0]
    assert '-r' in args
    assert '-1' not in args and '-2' not in args
    assert sketches == [os.path.join(out_dir, 'single.sylsp')]


def test_sketch_reads_skips_empty_bam(sylph_tool, sylph_inputs, tmp_path):
    with patch('viral_ngs.classify.sylph.samtools.SamtoolsTool', autospec=True) as samtools_cls, \
            patch('viral_ngs.classify.sylph.subprocess.check_call') as mock_check_call:
        samtools_cls.return_value.isEmpty.return_value = True
        sketches = sylph_tool.sketch_reads([sylph_inputs['bam']], str(tmp_path))

    assert sketches == [None]
    mock_check_call.assert_not_called()


def test_sketch_reads_rejects_mismatched_sample_names(sylph_tool, sylph_inputs, tmp_path):
    with pytest.raises(ValueError, match='sample names'):
        sylph_tool.sketch_reads([sylph_inputs['bam']], str(tmp_path),
                                sample_names=['a', 'b'])


def test_sketch_reads_rejects_duplicate_sample_names(sylph_tool, sylph_inputs, tmp_path):
    '''Two sketches with one name would overwrite each other in out_dir.'''
    with patch('viral_ngs.classify.sylph.subprocess.check_call') as mock_check_call:
        with pytest.raises(ValueError, match='Duplicate sylph sample name'):
            sylph_tool.sketch_reads([sylph_inputs['bam'], sylph_inputs['bam']],
                                    str(tmp_path), sample_names=['s1', 's1'])
    mock_check_call.assert_not_called()


def test_sketch_reads_rejects_colliding_basenames(sylph_tool, sylph_inputs, tmp_path):
    '''Derived names collide when inputs differ only by directory.'''
    run_a = tmp_path / 'runA'
    run_b = tmp_path / 'runB'
    run_a.mkdir()
    run_b.mkdir()
    bams = []
    for run in (run_a, run_b):
        bam = run / 's1.bam'
        shutil.copyfile(sylph_inputs['bam'], str(bam))
        bams.append(str(bam))

    with pytest.raises(ValueError, match='Duplicate sylph sample name'):
        sylph_tool.sketch_reads(bams, str(tmp_path / 'sketches'))


def test_profile_bams_rejects_duplicate_sample_names(sylph_tool, sylph_inputs, tmp_path):
    '''Otherwise one of the requested --outReports is never written.'''
    db = str(tmp_path / 'db.syldb')
    open(db, 'wt').close()
    with patch.object(sylph_tool, '_sketch_one_bam') as mock_sketch, \
            patch.object(sylph_tool, '_contain') as mock_contain:
        with pytest.raises(ValueError, match='Duplicate sylph sample name'):
            sylph_tool.profile_bams(
                [db], [sylph_inputs['bam'], sylph_inputs['bam']],
                [str(tmp_path / 'a.tsv'), str(tmp_path / 'b.tsv')],
                sample_names=['s1', 's1'])
    mock_sketch.assert_not_called()
    mock_contain.assert_not_called()
    assert not os.path.exists(str(tmp_path / 'a.tsv'))


def test_default_sample_name_strips_bam_extension():
    assert sylph._sample_name_for_bam('/x/y/sample1.bam') == 'sample1'
    assert sylph._sample_name_for_bam('/x/y/sample1.cleaned.bam') == 'sample1.cleaned'


# ------------------------------------------------------- sketch parameters

INSPECT_SAMPLE_YAML = textwrap.dedent('''\
    - file_name: reads.1.fastq
      c: 100
      k: 31
      sample_name: mysample
      paired: true
    ''')


def _patch_sketch_params(sylph_tool, params_by_path):
    '''Make Sylph.sketch_params return (name, c, k) keyed by inspected path.'''

    def fake_sketch_params(paths):
        if isinstance(paths, str):
            paths = [paths]
        return [params_by_path[path] for path in paths]

    return patch.object(sylph_tool, 'sketch_params', side_effect=fake_sketch_params)


def test_validate_sketch_params_rejects_sparser_database(sylph_tool):
    with _patch_sketch_params(sylph_tool, {'db.syldb': ('db.syldb', 200, 31),
                                           's.sylsp': ('mysample', 100, 31)}):
        with pytest.raises(ValueError, match=r'sparser'):
            sylph_tool.validate_sketch_params(['db.syldb'], ['s.sylsp'])


def test_validate_sketch_params_accepts_denser_database(sylph_tool):
    with _patch_sketch_params(sylph_tool, {'db.syldb': ('db.syldb', 50, 31),
                                           's.sylsp': ('mysample', 100, 31)}):
        sylph_tool.validate_sketch_params(['db.syldb'], ['s.sylsp'])


def test_validate_sketch_params_rejects_k_mismatch(sylph_tool):
    with _patch_sketch_params(sylph_tool, {'db.syldb': ('db.syldb', 100, 21),
                                           's.sylsp': ('mysample', 100, 31)}):
        with pytest.raises(ValueError, match='same k'):
            sylph_tool.validate_sketch_params(['db.syldb'], ['s.sylsp'])


def test_validate_sketch_params_checks_two_stage_databases(sylph_tool):
    '''sylph inspect does read a .syl2db, so the check applies to it too.'''
    with _patch_sketch_params(sylph_tool, {'db.syl2db': ('db.syl2db', 200, 31),
                                           's.sylsp': ('mysample', 100, 31)}):
        with pytest.raises(ValueError, match=r'sparser'):
            sylph_tool.validate_sketch_params(['db.syl2db'], ['s.sylsp'])


# -------------------------------------------------------- profile / query

def test_profile_builds_expected_command(sylph_tool, tmp_path):
    out = str(tmp_path / 'profile.tsv')
    db = str(tmp_path / 'db.syldb')
    sketch = str(tmp_path / 's.sylsp')
    open(db, 'wt').close()
    open(sketch, 'wt').close()

    def fake_check_call(cmd, **kwargs):
        _write_profile(out, rows=[])

    with patch.object(sylph_tool, 'validate_sketch_params'), \
            patch('viral_ngs.classify.sylph.subprocess.check_call',
                  side_effect=fake_check_call) as mock_check_call:
        sylph_tool.profile(db, [sketch], out, min_ani=90, min_number_kmers=5,
                           min_contain=7, min_count_correct=2,
                           estimate_unknown=True, read_seq_id=99.5,
                           estimate_read_counts=True, num_threads=3)

    args = mock_check_call.call_args[0][0]
    assert args[:2] == ['sylph', 'profile']
    assert util_misc.list_contains(['-d', db], args)
    assert util_misc.list_contains(['-o', out], args)
    assert util_misc.list_contains(['-m', '90'], args)
    assert util_misc.list_contains(['-M', '5'], args)
    assert util_misc.list_contains(['--min-contain', '7'], args)
    assert util_misc.list_contains(['--min-count-correct', '2'], args)
    assert util_misc.list_contains(['-I', '99.5'], args)
    assert '-u' in args
    assert '--estimate-read-counts' in args
    assert args[-1] == sketch


def test_query_uses_query_subcommand(sylph_tool, tmp_path):
    out = str(tmp_path / 'query.tsv')
    db = str(tmp_path / 'db.syldb')
    sketch = str(tmp_path / 's.sylsp')
    open(db, 'wt').close()
    open(sketch, 'wt').close()

    with patch.object(sylph_tool, 'validate_sketch_params'), \
            patch('viral_ngs.classify.sylph.subprocess.check_call',
                  side_effect=lambda cmd, **kw: _write_profile(
                      out, rows=[], header=sylph.SYLPH_QUERY_HEADER)) as mock_check_call:
        sylph_tool.query([db], [sketch], out)
    assert mock_check_call.call_args[0][0][:2] == ['sylph', 'query']


def test_profile_with_no_samples_writes_header_only(sylph_tool, tmp_path):
    out = str(tmp_path / 'profile.tsv')
    db = str(tmp_path / 'db.syldb')
    open(db, 'wt').close()

    with patch('viral_ngs.classify.sylph.subprocess.check_call') as mock_check_call:
        sylph_tool.profile([db], [None], out)

    mock_check_call.assert_not_called()
    with open(out) as inf:
        assert inf.read() == '\t'.join(sylph.SYLPH_PROFILE_HEADER) + '\n'


def test_profile_requires_a_database(sylph_tool, tmp_path):
    with pytest.raises(ValueError, match='database is required'):
        sylph_tool.profile([], ['s.sylsp'], str(tmp_path / 'o.tsv'))


def test_profile_bams_splits_per_sample(sylph_tool, sylph_inputs, tmp_path):
    db = str(tmp_path / 'db.syldb')
    open(db, 'wt').close()
    out1 = str(tmp_path / 'r1.tsv')
    out2 = str(tmp_path / 'r2.tsv')

    def fake_sketch(in_bam, out_dir, sample_name, **kwargs):
        return os.path.join(out_dir, sample_name + '.paired.sylsp')

    def fake_contain(subcommand, dbs, samples, output, **kwargs):
        _write_profile(output)
        return output

    with patch.object(sylph_tool, '_sketch_one_bam', side_effect=fake_sketch), \
            patch.object(sylph_tool, '_contain', side_effect=fake_contain) as mock_contain:
        sylph_tool.profile_bams([db], [sylph_inputs['bam'], sylph_inputs['bam']],
                                [out1, out2], sample_names=['sample1', 'sample2'])

    # one profile call for both samples
    assert mock_contain.call_count == 1
    rows1 = sylph.Sylph.parse_profile(out1)
    rows2 = sylph.Sylph.parse_profile(out2)
    assert len(rows1) == 2 and all(r['Sample_file'] == 'sample1' for r in rows1)
    assert len(rows2) == 1 and rows2[0]['Sample_file'] == 'sample2'


def test_profile_bams_rejects_mismatched_output_count(sylph_tool, sylph_inputs, tmp_path):
    with pytest.raises(ValueError, match='output reports'):
        sylph_tool.profile_bams(['db.syldb'], [sylph_inputs['bam']], [])


def test_split_by_sample_writes_header_only_for_missing_sample(tmp_path):
    combined = _write_profile(str(tmp_path / 'combined.tsv'))
    outs = {'sample1': str(tmp_path / 'a.tsv'),
            'sample2': str(tmp_path / 'b.tsv'),
            'sample3': str(tmp_path / 'c.tsv')}
    sylph.Sylph.split_by_sample(combined, outs)
    with open(outs['sample3']) as inf:
        assert inf.read() == '\t'.join(sylph.SYLPH_PROFILE_HEADER) + '\n'


def test_split_by_sample_rejects_unexpected_sample(tmp_path):
    combined = _write_profile(str(tmp_path / 'combined.tsv'))
    with pytest.raises(ValueError, match='unexpected sample'):
        sylph.Sylph.split_by_sample(combined, {'sample1': str(tmp_path / 'a.tsv')})


# ------------------------------------------------------------------ parse

def test_parse_profile_reads_rows(tmp_path):
    rows = sylph.Sylph.parse_profile(_write_profile(str(tmp_path / 'p.tsv')))
    assert len(rows) == 3
    assert rows[0]['Containment_ind'] == '48/135'
    assert rows[0]['Adjusted_ANI'] == '99.50'


def test_parse_profile_accepts_true_cov(tmp_path):
    header = [sylph.COVERAGE_COLUMN_UNKNOWN if col == sylph.COVERAGE_COLUMN else col
              for col in sylph.SYLPH_PROFILE_HEADER]
    rows = sylph.Sylph.parse_profile(_write_profile(str(tmp_path / 'p.tsv'), header=header))
    assert sylph.Sylph._coverage(rows[0]) == '0.238'


def test_parse_profile_rejects_foreign_columns(tmp_path):
    path = str(tmp_path / 'p.tsv')
    with open(path, 'wt') as outf:
        outf.write('Sample_file\tGenome_file\tsomething_else\n')
    with pytest.raises(ValueError, match='unexpected column'):
        sylph.Sylph.parse_profile(path)


def test_parse_profile_rejects_missing_columns(tmp_path):
    path = str(tmp_path / 'p.tsv')
    with open(path, 'wt') as outf:
        outf.write('Sample_file\tGenome_file\n')
    with pytest.raises(ValueError, match='missing required'):
        sylph.Sylph.parse_profile(path)


def test_parse_profile_rejects_empty_file(tmp_path):
    path = str(tmp_path / 'p.tsv')
    open(path, 'wt').close()
    with pytest.raises(ValueError, match='empty'):
        sylph.Sylph.parse_profile(path)


def test_containment_rejects_malformed_value():
    with pytest.raises(ValueError, match='Containment_ind'):
        sylph.Sylph._containment({'Containment_ind': 'lots'})


# ---------------------------------------------------------------- kreport

def test_to_kreport_produces_kraken_style_report(sylph_inputs, tmp_path):
    profile = _write_profile(str(tmp_path / 'p.tsv'), rows=PROFILE_ROWS[:2])
    out = str(tmp_path / 'report.txt')
    sylph.Sylph.to_kreport(profile, sylph_inputs['tax_dir'],
                           sylph_inputs['seqid_map'], out)

    with open(out) as inf:
        lines = [line.rstrip('\n').split('\t') for line in inf if line.strip()]
    assert lines, 'report should not be empty'
    for row in lines:
        assert len(row) == 6
    taxids = {row[4] for row in lines}
    # Zaire ebolavirus (186538) and Sudan ebolavirus (186540) per krakenuniq.map
    assert '186538' in taxids
    assert '186540' in taxids


def test_to_kreport_of_empty_profile_is_unclassified(sylph_inputs, tmp_path):
    profile = _write_profile(str(tmp_path / 'p.tsv'), rows=[])
    out = str(tmp_path / 'report.txt')
    sylph.Sylph.to_kreport(profile, sylph_inputs['tax_dir'],
                           sylph_inputs['seqid_map'], out)
    with open(out) as inf:
        assert inf.read().strip().split('\t') == ['100.00', '0', '0', 'U', '0', 'unclassified']


def test_profile_to_taxa_hits_counts_unmapped_as_unclassified(tmp_path):
    rows = [list(PROFILE_ROWS[0])]
    rows[0][-1] = 'NOT_IN_MAP.1 some virus'
    profile = _write_profile(str(tmp_path / 'p.tsv'), rows=rows)
    hits = sylph.Sylph.profile_to_taxa_hits(profile, {})
    assert hits == {0: 92}


def test_profile_to_taxa_hits_counts_at_least_one_per_hit(tmp_path):
    rows = [list(PROFILE_ROWS[0])]
    rows[0][3] = '0.0001'
    profile = _write_profile(str(tmp_path / 'p.tsv'), rows=rows)
    hits = sylph.Sylph.profile_to_taxa_hits(profile, {'NC_002549.1': 186538})
    assert hits == {186538: 1}


def test_load_seqid_taxid_map_rejects_malformed_lines(tmp_path):
    path = str(tmp_path / 'map.tsv')
    with open(path, 'wt') as outf:
        outf.write('NC_002549.1\n')
    with pytest.raises(ValueError, match='Malformed'):
        sylph.Sylph.load_seqid_taxid_map(path)

    with open(path, 'wt') as outf:
        outf.write('NC_002549.1\tnot_a_taxid\n')
    with pytest.raises(ValueError, match='Non-integer'):
        sylph.Sylph.load_seqid_taxid_map(path)


# --------------------------------------------------------------- top hits

def test_top_hits_filters_and_ranks(tmp_path):
    profile = _write_profile(str(tmp_path / 'p.tsv'))
    out = str(tmp_path / 'top.tsv')
    sylph.Sylph.top_hits(profile, out, min_ani=95)

    with open(out) as inf:
        lines = [line.rstrip('\n').split('\t') for line in inf]
    assert lines[0] == sylph.SYLPH_TOP_HITS_HEADER
    rows = lines[1:]
    # the Sudan row (ANI 93.10) is filtered out
    assert len(rows) == 2
    by_header = [dict(zip(sylph.SYLPH_TOP_HITS_HEADER, row)) for row in rows]
    assert [r['sample'] for r in by_header] == ['sample1', 'sample2']
    assert by_header[0]['seq_id'] == 'NC_002549.1'
    assert by_header[0]['containment_kmers'] == '48'
    assert by_header[0]['containment_total'] == '135'
    assert by_header[0]['containment_frac'] == '0.3556'


def test_top_hits_sorts_by_ani_then_coverage(tmp_path):
    rows = [
        ['s', 'refs.fa', '1', '1', '97.00', '0.100', 'NA-NA', '0.1', 'NA-NA', '1',
         '1.0', '10/135', '95.0', '0', 'LOW_COV.1 x'],
        ['s', 'refs.fa', '1', '1', '99.00', '0.100', 'NA-NA', '0.1', 'NA-NA', '1',
         '1.0', '10/135', '95.0', '0', 'HIGH_ANI.1 x'],
        ['s', 'refs.fa', '1', '1', '97.00', '0.900', 'NA-NA', '0.1', 'NA-NA', '1',
         '1.0', '10/135', '95.0', '0', 'HIGH_COV.1 x'],
    ]
    out = str(tmp_path / 'top.tsv')
    sylph.Sylph.top_hits(_write_profile(str(tmp_path / 'p.tsv'), rows=rows), out)
    with open(out) as inf:
        got = [line.split('\t')[3] for line in inf.read().splitlines()[1:]]
    assert got == ['HIGH_ANI.1', 'HIGH_COV.1', 'LOW_COV.1']


def test_top_hits_filters_on_containment_and_coverage(tmp_path):
    profile = _write_profile(str(tmp_path / 'p.tsv'))
    out = str(tmp_path / 'top.tsv')
    sylph.Sylph.top_hits(profile, out, min_containment=0.3)
    with open(out) as inf:
        rows = inf.read().splitlines()[1:]
    assert len(rows) == 1  # only 48/135 = 0.356 passes

    sylph.Sylph.top_hits(profile, out, min_eff_cov=0.2)
    with open(out) as inf:
        rows = inf.read().splitlines()[1:]
    assert len(rows) == 1  # only Eff_cov 0.238 passes


def test_top_hits_top_n_is_per_sample(tmp_path):
    profile = _write_profile(str(tmp_path / 'p.tsv'))
    out = str(tmp_path / 'top.tsv')
    sylph.Sylph.top_hits(profile, out, top_n=1)
    with open(out) as inf:
        rows = [line.split('\t') for line in inf.read().splitlines()[1:]]
    assert [row[0] for row in rows] == ['sample1', 'sample2']


def test_top_hits_empty_result_is_header_only(tmp_path):
    profile = _write_profile(str(tmp_path / 'p.tsv'))
    out = str(tmp_path / 'top.tsv')
    sylph.Sylph.top_hits(profile, out, min_ani=100.0)
    with open(out) as inf:
        assert inf.read() == '\t'.join(sylph.SYLPH_TOP_HITS_HEADER) + '\n'


def test_top_hits_adds_taxonomy_columns(sylph_inputs, tmp_path):
    profile = _write_profile(str(tmp_path / 'p.tsv'), rows=PROFILE_ROWS[:1])
    out = str(tmp_path / 'top.tsv')
    sylph.Sylph.top_hits(profile, out, seqid_taxid_map=sylph_inputs['seqid_map'],
                         tax_dir=sylph_inputs['tax_dir'])
    with open(out) as inf:
        row = dict(zip(sylph.SYLPH_TOP_HITS_HEADER,
                       inf.read().splitlines()[1].split('\t')))
    assert row['taxid'] == '186538'
    assert 'ebolavirus' in row['tax_name'].lower()


# -------------------------------------------------------------- sylph-tax

def test_taxprof_builds_expected_command(tmp_path, sylph_tool):
    tax_dir = str(tmp_path / 'taxfiles')
    os.makedirs(tax_dir)
    profile = _write_profile(str(tmp_path / 'p.tsv'))
    with patch('viral_ngs.classify.sylph.subprocess.check_call') as mock_check_call:
        sylph_tool.taxprof([profile], str(tmp_path / 'out_'), ['IMGVR_4.1'],
                           taxonomy_dir=tax_dir, annotate_virus_hosts=True)

    args, kwargs = mock_check_call.call_args
    cmd_args = args[0]
    assert cmd_args[:2] == ['sylph-tax', 'taxprof']
    assert util_misc.list_contains(['-t', 'IMGVR_4.1'], cmd_args)
    assert util_misc.list_contains(['-o', str(tmp_path / 'out_')], cmd_args)
    assert '-a' in cmd_args
    assert cmd_args[-1] == profile
    assert 'SYLPH_TAXONOMY_CONFIG' in kwargs['env']


def test_taxprof_requires_metadata(sylph_tool, tmp_path):
    with pytest.raises(ValueError, match='taxonomy_metadata'):
        sylph_tool.taxprof(['p.tsv'], str(tmp_path / 'out_'), [])


def test_taxprof_rejects_missing_taxonomy_dir(sylph_tool, tmp_path):
    with pytest.raises(FileNotFoundError):
        sylph_tool.taxprof(['p.tsv'], str(tmp_path / 'out_'), ['IMGVR_4.1'],
                           taxonomy_dir=str(tmp_path / 'nope'))


def test_taxprof_requires_metadata_location_for_prebuilt_taxonomies(sylph_tool, tmp_path):
    '''A pre-built name without its downloaded metadata cannot work.'''
    with patch('viral_ngs.classify.sylph.subprocess.check_call') as mock_check_call:
        with pytest.raises(ValueError, match='pre-built taxonomy names'):
            sylph_tool.taxprof(['p.tsv'], str(tmp_path / 'out_'), ['IMGVR_4.1'])
    mock_check_call.assert_not_called()


def test_taxprof_allows_custom_metadata_without_a_config(sylph_tool, tmp_path):
    '''A custom metadata TSV path needs no sylph-tax config at all.'''
    metadata = str(tmp_path / 'custom.tsv')
    open(metadata, 'wt').close()
    with patch('viral_ngs.classify.sylph.subprocess.check_call') as mock_check_call:
        sylph_tool.taxprof(['p.tsv'], str(tmp_path / 'out_'), [metadata])
    assert 'SYLPH_TAXONOMY_CONFIG' not in mock_check_call.call_args[1]['env']


def test_taxprof_passes_an_existing_config_through(sylph_tool, tmp_path):
    config = str(tmp_path / 'config.json')
    with open(config, 'wt') as outf:
        outf.write('{"version": "1.9.2", "taxonomy_dir": "/elsewhere"}')
    with patch('viral_ngs.classify.sylph.subprocess.check_call') as mock_check_call:
        sylph_tool.taxprof(['p.tsv'], str(tmp_path / 'out_'), ['IMGVR_4.1'],
                           taxonomy_config=config)
    assert mock_check_call.call_args[1]['env']['SYLPH_TAXONOMY_CONFIG'] == config


def test_taxprof_rejects_both_config_forms(sylph_tool, tmp_path):
    config = str(tmp_path / 'config.json')
    open(config, 'wt').close()
    with pytest.raises(ValueError, match='at most one'):
        sylph_tool.taxprof(['p.tsv'], str(tmp_path / 'out_'), ['IMGVR_4.1'],
                           taxonomy_dir=str(tmp_path), taxonomy_config=config)


# ----------------------------------------------------- CLI parser round-trips

def test_parser_sylph_round_trip(sylph_inputs):
    parser = metagenomics.parser_sylph(argparse.ArgumentParser())
    args = parser.parse_args([
        'db.syldb', '--inBams', sylph_inputs['bam'], '--outReports', 'out.tsv',
        '--sampleNames', 'mysample', '--c', '100', '--k', '31',
        '--min_ani', '90', '--min_number_kmers', '5', '--min_contain', '7',
        '--estimate_unknown', '--read_seq_id', '99.5', '--estimate_read_counts',
        '--threads', '2',
    ])
    assert args.db == ['db.syldb']
    assert args.inBams == [sylph_inputs['bam']]
    assert args.outReports == ['out.tsv']
    assert args.c == 100 and args.k == 31
    assert args.min_ani == 90 and args.estimate_read_counts is True

    with patch('viral_ngs.classify.sylph.Sylph.profile_bams', autospec=True) as mock_profile:
        args.func_main(args)
    assert mock_profile.call_count == 1
    assert mock_profile.call_args[1]['subcommand'] == 'profile'


def test_parser_sylph_query_round_trip(sylph_inputs):
    parser = metagenomics.parser_sylph_query(argparse.ArgumentParser())
    args = parser.parse_args(['db.syldb', '--inBams', sylph_inputs['bam'],
                              '--outReports', 'out.tsv'])
    with patch('viral_ngs.classify.sylph.Sylph.profile_bams', autospec=True) as mock_profile:
        args.func_main(args)
    assert mock_profile.call_args[1]['subcommand'] == 'query'


def test_parser_sylph_build_round_trip(sylph_inputs):
    parser = metagenomics.parser_sylph_build(argparse.ArgumentParser())
    args = parser.parse_args(['out_db', *sylph_inputs['refs'], '--c', '100',
                              '--no_individual_records', '--threads', '2'])
    assert args.ref_fastas == sylph_inputs['refs']
    with patch('viral_ngs.classify.sylph.Sylph.sketch_genomes', autospec=True) as mock_build:
        args.func_main(args)
    assert mock_build.call_args[1]['individual_records'] is False


def test_parser_sylph_sketch_round_trip(sylph_inputs, tmp_path):
    parser = metagenomics.parser_sylph_sketch(argparse.ArgumentParser())
    args = parser.parse_args([str(tmp_path), sylph_inputs['bam'],
                              '--sampleNames', 'mysample', '--c', '100'])
    with patch('viral_ngs.classify.sylph.Sylph.sketch_reads', autospec=True,
               return_value=[None]) as mock_sketch:
        args.func_main(args)
    assert mock_sketch.call_args[1]['sample_names'] == ['mysample']


def test_parser_sylph_tax_round_trip(tmp_path):
    parser = metagenomics.parser_sylph_tax(argparse.ArgumentParser())
    args = parser.parse_args([str(tmp_path / 'out_'), 'p.tsv',
                              '--taxonomy_metadata', 'IMGVR_4.1',
                              '--taxonomy_dir', str(tmp_path)])
    with patch('viral_ngs.classify.sylph.Sylph.taxprof', autospec=True) as mock_taxprof:
        args.func_main(args)
    assert mock_taxprof.call_args[0][3] == ['IMGVR_4.1']


def test_parser_sylph_kreport_round_trip(sylph_inputs, tmp_path):
    profile = _write_profile(str(tmp_path / 'p.tsv'), rows=PROFILE_ROWS[:1])
    out = str(tmp_path / 'report.txt')
    parser = metagenomics.parser_sylph_kreport(argparse.ArgumentParser())
    args = parser.parse_args([profile, sylph_inputs['tax_dir'],
                              sylph_inputs['seqid_map'], out])
    args.func_main(args)
    assert os.path.getsize(out) > 0


def test_parser_sylph_top_hits_round_trip(tmp_path):
    profile = _write_profile(str(tmp_path / 'p.tsv'))
    out = str(tmp_path / 'top.tsv')
    parser = metagenomics.parser_sylph_top_hits(argparse.ArgumentParser())
    args = parser.parse_args([out, profile, '--min_ani', '95', '--top_n', '1'])
    args.func_main(args)
    with open(out) as inf:
        assert len(inf.read().splitlines()) == 3  # header + 1 per sample


def test_sylph_top_hits_tax_dir_requires_map(tmp_path):
    with pytest.raises(ValueError, match='requires --seqid_taxid_map'):
        metagenomics.main_sylph_top_hits(str(tmp_path / 'o.tsv'), ['p.tsv'],
                                         tax_dir=str(tmp_path))


def test_sylph_commands_are_registered():
    names = {name for name, _ in metagenomics.__commands__}
    assert {'sylph', 'sylph_query', 'sylph_build', 'sylph_convert_db',
            'sylph_sketch', 'sylph_tax', 'sylph_kreport',
            'sylph_top_hits'}.issubset(names)


# ------------------------------------------- empty-output header under -u

def test_header_only_uses_true_cov_with_estimate_unknown(tmp_path):
    out = str(tmp_path / 'empty.tsv')
    sylph.write_header_only(out, estimate_unknown=True)
    with open(out) as inf:
        header = inf.read().rstrip('\n').split('\t')
    assert sylph.COVERAGE_COLUMN_UNKNOWN in header
    assert sylph.COVERAGE_COLUMN not in header


def test_profile_with_no_samples_matches_schema_the_run_would_write(sylph_tool, tmp_path):
    # An all-empty run must not emit a different schema than a run with hits.
    db = str(tmp_path / 'db.syldb')
    open(db, 'wt').close()
    out = str(tmp_path / 'profile.tsv')

    sylph_tool.profile([db], [None], out, estimate_read_counts=True)
    with open(out) as inf:
        header = inf.read().rstrip('\n').split('\t')
    assert sylph.COVERAGE_COLUMN_UNKNOWN in header

    sylph_tool.profile([db], [None], out, estimate_unknown=True)
    with open(out) as inf:
        assert sylph.COVERAGE_COLUMN_UNKNOWN in inf.read().split('\t')


# ------------------------------------------------- sketch parameter reading

INSPECT_DB_YAML_WITH_GENOMES = textwrap.dedent('''\
    - database_file: big.syldb
      c: 100
      k: 31
      min_spacing_parameter: 30
      genome_files:
      - file_name: refs.fa
        genome_kmers_num: 149
        first_contig_name: NC_014373.1 Bundibugyo ebolavirus
        genome_size: 18940
      - file_name: refs.fa
        genome_kmers_num: 151
        first_contig_name: NC_004161.1 Reston ebolavirus
        genome_size: 18891
    ''')


def test_sketch_params_skips_the_genome_inventory(sylph_tool):
    # Only the top-level scalars are read, never the per-genome list: `sylph
    # inspect` on a large database lists every genome it holds, which must not
    # be parsed into memory just to read c and k.
    with patch('viral_ngs.classify.sylph.subprocess.Popen', autospec=True) as mock_popen:
        proc = mock_popen.return_value
        proc.stdout = io.StringIO(INSPECT_DB_YAML_WITH_GENOMES)
        proc.wait.return_value = 0
        params = sylph_tool.sketch_params(['big.syldb'])

    assert params == [('big.syldb', 100, 31)]


def test_sketch_params_reads_sample_sketches(sylph_tool):
    with patch('viral_ngs.classify.sylph.subprocess.Popen', autospec=True) as mock_popen:
        proc = mock_popen.return_value
        proc.stdout = io.StringIO(INSPECT_SAMPLE_YAML)
        proc.wait.return_value = 0
        params = sylph_tool.sketch_params(['s.sylsp'])

    assert params == [('mysample', 100, 31)]


def test_sketch_params_raises_on_failure(sylph_tool):
    with patch('viral_ngs.classify.sylph.subprocess.Popen', autospec=True) as mock_popen:
        proc = mock_popen.return_value
        proc.stdout = io.StringIO('')
        proc.wait.return_value = 1
        with pytest.raises(subprocess.CalledProcessError):
            sylph_tool.sketch_params(['weird.syl2db'])


def test_validate_skips_check_when_database_cannot_be_inspected(sylph_tool):
    # An uninspectable database format must not block profiling outright.
    def fake_params(paths):
        if any(str(p).endswith('.syl2db') for p in paths):
            raise subprocess.CalledProcessError(1, 'sylph inspect')
        return [('s.sylsp', 100, 31)]

    with patch.object(sylph_tool, 'sketch_params', side_effect=fake_params):
        sylph_tool.validate_sketch_params(['db.syl2db'], ['s.sylsp'])


# ------------------------------------------------------ kreport robustness

def test_to_kreport_folds_taxids_missing_from_the_taxonomy(sylph_inputs, tmp_path):
    # A taxid absent from nodes.dmp must not deflate everyone else's percentage.
    profile = _write_profile(str(tmp_path / 'p.tsv'), rows=PROFILE_ROWS[:2])
    out = str(tmp_path / 'report.txt')
    seqid_map = str(tmp_path / 'map.tsv')
    with open(seqid_map, 'wt') as outf:
        outf.write('NC_002549.1\t186538\n')
        outf.write('NC_006432.1\t999999999\n')

    sylph.Sylph.to_kreport(profile, sylph_inputs['tax_dir'], seqid_map, out)

    with open(out) as inf:
        rows = [line.rstrip('\n').split('\t') for line in inf if line.strip()]
    by_taxid = {row[4]: row for row in rows}
    assert '999999999' not in by_taxid
    # the unknown taxid is reported as unclassified, so the counts still add up
    assert '0' in by_taxid
    assert int(by_taxid['1'][1]) + int(by_taxid['0'][1]) == 92 + 8


def test_split_by_sample_preserves_quotes_in_contig_names(tmp_path):
    # csv quoting must not rewrite a reference name that contains a quote.
    rows = [list(PROFILE_ROWS[0])]
    rows[0][-1] = 'NC_002549.1 Zaire "quoted" isolate'
    combined = _write_profile(str(tmp_path / 'combined.tsv'), rows=rows)
    out = str(tmp_path / 'sample1.tsv')
    sylph.Sylph.split_by_sample(combined, {'sample1': out})
    with open(out) as inf:
        assert 'Zaire "quoted" isolate' in inf.read()


def test_taxprof_writes_a_config_sylph_tax_can_load(sylph_tool, tmp_path):
    '''sylph-tax reads config['version'] unconditionally and rejects the file
    without it, so the running sylph-tax's version must be recorded.'''
    tax_dir = str(tmp_path / 'tax "dir"')
    os.makedirs(tax_dir)
    captured = {}

    def fake_check_call(cmd, **kwargs):
        with open(kwargs['env']['SYLPH_TAXONOMY_CONFIG']) as inf:
            captured['config'] = json.load(inf)

    with patch('viral_ngs.classify.sylph.subprocess.check_call',
               side_effect=fake_check_call), \
            patch.object(sylph_tool, 'tax_version', return_value='1.9.2'):
        sylph_tool.taxprof(['p.tsv'], str(tmp_path / 'out_'), ['IMGVR_4.1'],
                           taxonomy_dir=tax_dir)
    assert captured['config'] == {'taxonomy_dir': tax_dir, 'version': '1.9.2'}


# ----------------------------------------------- sketch manifest and ref_list

def test_sylph_sketch_writes_a_manifest(sylph_inputs, tmp_path):
    # The manifest is how a workflow learns the runtime-dependent sketch names.
    manifest = str(tmp_path / 'sketches.tsv')
    sketch_path = str(tmp_path / 'sk' / 'sample1.paired.sylsp')
    parser = metagenomics.parser_sylph_sketch(argparse.ArgumentParser())
    args = parser.parse_args([str(tmp_path / 'sk'), sylph_inputs['bam'],
                              '--sampleNames', 'sample1',
                              '--outSketchPaths', manifest])
    with patch('viral_ngs.classify.sylph.Sylph.sketch_reads', autospec=True,
               return_value=[sketch_path]):
        args.func_main(args)
    with open(manifest) as inf:
        assert inf.read() == 'sample1\t%s\n' % sketch_path


def test_sylph_sketch_manifest_records_empty_bams(sylph_inputs, tmp_path):
    manifest = str(tmp_path / 'sketches.tsv')
    parser = metagenomics.parser_sylph_sketch(argparse.ArgumentParser())
    args = parser.parse_args([str(tmp_path / 'sk'), sylph_inputs['bam'],
                              '--outSketchPaths', manifest])
    with patch('viral_ngs.classify.sylph.Sylph.sketch_reads', autospec=True,
               return_value=[None]):
        args.func_main(args)
    with open(manifest) as inf:
        assert inf.read() == 'test-reads\t\n'


def test_parser_sylph_build_accepts_ref_list(tmp_path):
    ref_list = str(tmp_path / 'refs.txt')
    open(ref_list, 'wt').close()
    parser = metagenomics.parser_sylph_build(argparse.ArgumentParser())
    args = parser.parse_args([str(tmp_path / 'db'), '--ref_list', ref_list])
    with patch('viral_ngs.classify.sylph.Sylph.sketch_genomes', autospec=True) as mock_build:
        args.func_main(args)
    assert mock_build.call_args[1]['ref_list'] == ref_list
    assert mock_build.call_args[1]['ref_fastas'] is None


def test_query_header_keeps_eff_cov_with_estimate_unknown(tmp_path):
    """Verified against sylph 1.1.0: query accepts -u but does not rename the column."""
    out = str(tmp_path / 'empty.tsv')
    sylph.write_header_only(out, subcommand='query', estimate_unknown=True)
    with open(out) as inf:
        header = inf.read().rstrip('\n').split('\t')
    assert header == sylph.SYLPH_QUERY_HEADER
    assert sylph.COVERAGE_COLUMN in header


def test_convert_db_two_screen_builds_expected_command(sylph_tool, tmp_path):
    in_db = str(tmp_path / 'db.syldb')
    open(in_db, 'wt').close()
    out_base = str(tmp_path / 'two')

    with patch('viral_ngs.classify.sylph.subprocess.check_call',
               side_effect=lambda cmd, **kw: open(out_base + '.syl2db', 'wt').close()) as mock:
        out = sylph_tool.convert_db_two_screen(in_db, out_base + '.syl2db')

    args = mock.call_args[0][0]
    assert args[:2] == ['sylph', 'convert-db-two-screen']
    assert util_misc.list_contains(['-o', out_base], args)
    assert args[-1] == in_db
    assert out == out_base + '.syl2db'


def test_parser_sylph_convert_db_round_trip(tmp_path):
    parser = metagenomics.parser_sylph_convert_db(argparse.ArgumentParser())
    args = parser.parse_args([str(tmp_path / 'db.syldb'), str(tmp_path / 'two')])
    with patch('viral_ngs.classify.sylph.Sylph.convert_db_two_screen',
               autospec=True) as mock_convert:
        args.func_main(args)
    assert mock_convert.call_count == 1


# ------------------------------------------ pre-made sketch sample names

def _sketch_params_patch(sylph_tool, recorded_by_path):
    def fake(paths):
        if isinstance(paths, str):
            paths = [paths]
        return [(recorded_by_path[p], 100, 31) for p in paths]
    return patch.object(sylph_tool, 'sketch_params', side_effect=fake)


def test_sketch_input_keeps_its_recorded_sample_name(sylph_tool, tmp_path):
    # Sample_file for a .sylsp comes from the -S baked in at sketch time.
    sketch = str(tmp_path / 'odd-name.paired.sylsp')
    open(sketch, 'wt').close()
    with _sketch_params_patch(sylph_tool, {sketch: 'recorded_name'}):
        assert sylph_tool._resolve_sample_names([sketch]) == ['recorded_name']


def test_conflicting_sample_name_for_a_sketch_is_rejected(sylph_tool, tmp_path):
    # Otherwise the split looks for rows under a name sylph never wrote and
    # fails after all the profiling work is done, with no output written.
    sketch = str(tmp_path / 'sample1.paired.sylsp')
    open(sketch, 'wt').close()
    with _sketch_params_patch(sylph_tool, {sketch: 'sample1'}):
        with pytest.raises(ValueError, match='was sketched as sample'):
            sylph_tool._resolve_sample_names([sketch], ['mysample'])


def test_matching_sample_name_for_a_sketch_is_accepted(sylph_tool, tmp_path):
    sketch = str(tmp_path / 'sample1.paired.sylsp')
    open(sketch, 'wt').close()
    with _sketch_params_patch(sylph_tool, {sketch: 'sample1'}):
        assert sylph_tool._resolve_sample_names([sketch], ['sample1']) == ['sample1']


def test_bam_sample_names_are_ours_to_choose(sylph_tool, sylph_inputs):
    with patch.object(sylph_tool, 'sketch_params') as mock_params:
        assert sylph_tool._resolve_sample_names(
            [sylph_inputs['bam']], ['whatever']) == ['whatever']
    mock_params.assert_not_called()


def test_unreadable_sketch_falls_back_to_the_filename(sylph_tool, tmp_path):
    sketch = str(tmp_path / 'sample1.paired.sylsp')
    open(sketch, 'wt').close()

    def boom(paths):
        raise subprocess.CalledProcessError(1, 'sylph inspect')

    with patch.object(sylph_tool, 'sketch_params', side_effect=boom):
        assert sylph_tool._resolve_sample_names([sketch]) == ['sample1']


def test_default_sample_names_for_both_input_kinds():
    assert sylph.default_sample_names(
        ['/x/s1.bam', '/x/s2.paired.sylsp', '/x/s3.sylsp']) == ['s1', 's2', 's3']


# -------------------------------------------------- csv fidelity, round 2

def test_top_hits_preserves_quotes_in_contig_names(tmp_path):
    # csv would escape the quote even under QUOTE_NONE.
    rows = [list(PROFILE_ROWS[0])]
    rows[0][-1] = 'NC_002549.1 Zaire "quoted" isolate'
    profile = _write_profile(str(tmp_path / 'p.tsv'), rows=rows)
    out = str(tmp_path / 'top.tsv')
    sylph.Sylph.top_hits(profile, out)
    with open(out) as inf:
        contents = inf.read()
    assert 'Zaire "quoted" isolate' in contents
    assert '\\"' not in contents


def test_parse_profile_preserves_a_leading_quote(tmp_path):
    # The default csv dialect strips it, which changes _seq_id()'s first token
    # and so the seqid-to-taxid lookup.
    rows = [list(PROFILE_ROWS[0])]
    rows[0][-1] = '"NC_002549.1" Zaire isolate'
    profile = _write_profile(str(tmp_path / 'p.tsv'), rows=rows)
    parsed = sylph.Sylph.parse_profile(profile)
    assert parsed[0]['Contig_name'] == '"NC_002549.1" Zaire isolate'


# -------------------------------------------- parameter-check escape hatch

def test_skip_param_check_bypasses_inspect(sylph_tool, tmp_path):
    db = str(tmp_path / 'db.syldb')
    sketch = str(tmp_path / 's.sylsp')
    open(db, 'wt').close()
    open(sketch, 'wt').close()
    out = str(tmp_path / 'profile.tsv')

    with patch.object(sylph_tool, 'validate_sketch_params') as mock_validate, \
            patch('viral_ngs.classify.sylph.subprocess.check_call',
                  side_effect=lambda cmd, **kw: _write_profile(out, rows=[])):
        sylph_tool.profile([db], [sketch], out, validate_params=False)
    mock_validate.assert_not_called()


def test_missing_sketch_file_is_named(sylph_tool, tmp_path):
    db = str(tmp_path / 'db.syldb')
    open(db, 'wt').close()
    with pytest.raises(FileNotFoundError, match='gone.sylsp'):
        sylph_tool.profile([db], [str(tmp_path / 'gone.sylsp')],
                           str(tmp_path / 'o.tsv'))


def test_validate_skips_check_when_a_sketch_cannot_be_inspected(sylph_tool):
    # The sample side must degrade the same way the database side does.
    def fake_params(paths):
        if any(str(p).endswith('.sylsp') for p in paths):
            raise subprocess.CalledProcessError(1, 'sylph inspect')
        return [('db.syldb', 100, 31)]

    with patch.object(sylph_tool, 'sketch_params', side_effect=fake_params):
        sylph_tool.validate_sketch_params(['db.syldb'], ['s.sylsp'])


# -------------------------------------------------------- sylph-tax guards

def test_taxprof_refuses_to_write_a_config_without_a_version(sylph_tool, tmp_path):
    # sylph-tax rejects a config with no version field, so writing one would
    # fail with a message pointing at the config instead of the real cause.
    tax_dir = str(tmp_path / 'tax')
    os.makedirs(tax_dir)
    with patch.object(sylph_tool, 'tax_version', return_value=None), \
            patch('viral_ngs.classify.sylph.subprocess.check_call') as mock_check_call:
        with pytest.raises(RuntimeError, match='version'):
            sylph_tool.taxprof(['p.tsv'], str(tmp_path / 'out_'), ['IMGVR_4.1'],
                               taxonomy_dir=tax_dir)
    mock_check_call.assert_not_called()


def test_taxprof_names_a_missing_custom_metadata_file(sylph_tool, tmp_path):
    # A mistyped path should not be reported as a pre-built taxonomy name.
    with pytest.raises(FileNotFoundError, match='custom.tsv'):
        sylph_tool.taxprof(['p.tsv'], str(tmp_path / 'out_'),
                           [str(tmp_path / 'custom.tsv')])


# --------------------------------------------------- CLI surface additions

def test_parser_sylph_exposes_read_sketching_knobs(sylph_inputs):
    parser = metagenomics.parser_sylph(argparse.ArgumentParser())
    args = parser.parse_args([
        'db.syldb', '--inBams', sylph_inputs['bam'], '--outReports', 'out.tsv',
        '--fpr', '0.001', '--no_dedup', '--skip_param_check',
        '--min_number_kmers', '7.5',
    ])
    assert args.fpr == 0.001 and args.no_dedup is True
    assert args.skip_param_check is True
    assert args.min_number_kmers == 7.5

    with patch('viral_ngs.classify.sylph.Sylph.profile_bams', autospec=True) as mock_profile:
        args.func_main(args)
    kwargs = mock_profile.call_args[1]
    assert kwargs['fpr'] == 0.001
    assert kwargs['no_dedup'] is True
    assert kwargs['validate_params'] is False


def test_parser_sylph_convert_db_passes_threads(tmp_path):
    in_db = str(tmp_path / 'db.syldb')
    open(in_db, 'wt').close()
    parser = metagenomics.parser_sylph_convert_db(argparse.ArgumentParser())
    args = parser.parse_args([in_db, str(tmp_path / 'two'), '--threads', '3'])
    with patch('viral_ngs.classify.sylph.Sylph.convert_db_two_screen',
               autospec=True) as mock_convert:
        args.func_main(args)
    assert mock_convert.call_args[1]['num_threads'] == 3


def test_sylph_build_without_references_is_a_usage_error(tmp_path):
    parser = metagenomics.parser_sylph_build(argparse.ArgumentParser())
    args = parser.parse_args([str(tmp_path / 'db')])
    with pytest.raises(ValueError, match='--ref_list'):
        args.func_main(args)


def test_top_hits_creates_its_output_directory(tmp_path):
    profile = _write_profile(str(tmp_path / 'p.tsv'))
    out = str(tmp_path / 'nested' / 'dir' / 'top.tsv')
    sylph.Sylph.top_hits(profile, out)
    assert os.path.isfile(out)


def test_kreport_creates_its_output_directory(sylph_inputs, tmp_path):
    profile = _write_profile(str(tmp_path / 'p.tsv'), rows=PROFILE_ROWS[:1])
    out = str(tmp_path / 'nested' / 'report.txt')
    sylph.Sylph.to_kreport(profile, sylph_inputs['tax_dir'],
                           sylph_inputs['seqid_map'], out)
    assert os.path.isfile(out)
