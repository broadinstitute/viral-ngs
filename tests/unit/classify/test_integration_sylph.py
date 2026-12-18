# Integration tests for sylph: these run the real executable
import argparse
import glob
import os
import shutil

import pytest

from viral_ngs import metagenomics
from viral_ngs.classify import sylph
from viral_ngs.core import file as util_file
from viral_ngs.core import picard


pytestmark = pytest.mark.skipif(
    not shutil.which('sylph'), reason='sylph is not installed')


@pytest.fixture(scope='module')
def sylph_tool():
    tool = sylph.Sylph()
    tool.install()
    return tool


@pytest.fixture(scope='module')
def metagenomics_simple():
    base = os.path.join(util_file.get_test_input_path(), 'TestMetagenomicsSimple')
    db_dir = os.path.join(base, 'db')
    return {
        'bam': os.path.join(base, 'test-reads.bam'),
        'fastq1': os.path.join(base, 'zaire_ebola.1.fastq'),
        'tax_dir': os.path.join(db_dir, 'taxonomy'),
        'seqid_map': os.path.join(db_dir, 'library', 'krakenuniq.map'),
        'refs': sorted(glob.glob(os.path.join(
            db_dir, 'library', 'Viruses', '*', '*_genomic.fna'))),
    }


@pytest.fixture(scope='module')
def single_end_bam(tmpdir_module, metagenomics_simple):
    '''An unpaired BAM, so sylph's -r path is exercised as well as -1/-2.'''
    out_bam = os.path.join(tmpdir_module, 'zaire_single_end.bam')
    picard.FastqToSamTool().execute(
        metagenomics_simple['fastq1'], None, 'single_end', out_bam)
    return out_bam


@pytest.fixture(scope='module')
def empty_bam(tmpdir_module, metagenomics_simple):
    '''A BAM with a header and no reads.'''
    empty_fastq = os.path.join(tmpdir_module, 'empty.fastq')
    open(empty_fastq, 'wt').close()
    out_bam = os.path.join(tmpdir_module, 'empty.bam')
    picard.FastqToSamTool().execute(empty_fastq, None, 'empty', out_bam)
    return out_bam


@pytest.fixture(scope='module')
def ebola_db(tmpdir_module, metagenomics_simple):
    '''Build a sylph database from the five ebolavirus references.'''
    out_db = os.path.join(tmpdir_module, 'ebola')
    parser = metagenomics.parser_sylph_build(argparse.ArgumentParser())
    args = parser.parse_args([out_db, *metagenomics_simple['refs'],
                              '--c', '100', '--threads', '2'])
    args.func_main(args)
    db_path = out_db + '.syldb'
    assert os.path.isfile(db_path)
    return db_path


@pytest.fixture(scope='module')
def unrelated_db(tmpdir_module):
    '''A database of a random sequence, for the no-hit case.'''
    fasta = os.path.join(tmpdir_module, 'unrelated.fasta')
    import random
    rand = random.Random(1)
    with open(fasta, 'wt') as outf:
        outf.write('>unrelated_sequence\n')
        outf.write(''.join(rand.choice('ACGT') for _ in range(30000)) + '\n')
    out_db = os.path.join(tmpdir_module, 'unrelated')
    sylph.Sylph().sketch_genomes([fasta], out_db, c=100, num_threads=2)
    return out_db + '.syldb'


def test_sketch_genomes_reports_expected_parameters(sylph_tool, ebola_db,
                                                    metagenomics_simple):
    params = sylph_tool.sketch_params([ebola_db])
    assert params
    for _, c, k in params:
        assert c == 100
        assert k == 31
    entries = sylph_tool.inspect([ebola_db])
    genomes = entries[0]['genome_files']
    assert len(genomes) == len(metagenomics_simple['refs'])


@pytest.fixture(scope='module')
def multi_record_fasta(tmpdir_module, metagenomics_simple):
    '''All five references concatenated into one multi-record FASTA.'''
    out_fasta = os.path.join(tmpdir_module, 'all_refs.fasta')
    with open(out_fasta, 'wt') as outf:
        for ref in metagenomics_simple['refs']:
            with open(ref) as inf:
                shutil.copyfileobj(inf, outf)
    return out_fasta


def test_individual_records_is_what_separates_genomes(sylph_tool, multi_record_fasta,
                                                      metagenomics_simple, tmp_path):
    '''A multi-record FASTA is one genome without -i and five with it.

    This is the case the viral default exists for: the per-reference test
    FASTAs hold one record each, so they cannot tell the two modes apart.
    '''
    with_i = sylph_tool.sketch_genomes([multi_record_fasta],
                                       str(tmp_path / 'with_i'), c=100, num_threads=2)
    without_i = sylph_tool.sketch_genomes([multi_record_fasta],
                                          str(tmp_path / 'without_i'), c=100,
                                          individual_records=False, num_threads=2)

    assert len(sylph_tool.inspect([with_i])[0]['genome_files']) == \
        len(metagenomics_simple['refs'])
    assert len(sylph_tool.inspect([without_i])[0]['genome_files']) == 1


def test_sketch_sample_name_cannot_be_overridden(ebola_db, metagenomics_simple, tmp_path):
    '''A conflicting --sampleNames for a .sylsp fails before any profiling.'''
    sketch_dir = str(tmp_path / 'sketches')
    sketches = sylph.Sylph().sketch_reads(
        [metagenomics_simple['bam']], sketch_dir, sample_names=['sample1'],
        c=100, num_threads=2)

    out_report = str(tmp_path / 'out.tsv')
    parser = metagenomics.parser_sylph(argparse.ArgumentParser())
    args = parser.parse_args([ebola_db, '--inBams', sketches[0],
                              '--outReports', out_report,
                              '--sampleNames', 'a_different_name'])
    with pytest.raises(ValueError, match='was sketched as sample'):
        args.func_main(args)
    assert not os.path.exists(out_report)


def test_skip_param_check_still_profiles(ebola_db, metagenomics_simple, tmp_path):
    out_report = str(tmp_path / 'skipped.tsv')
    parser = metagenomics.parser_sylph(argparse.ArgumentParser())
    args = parser.parse_args([ebola_db, '--inBams', metagenomics_simple['bam'],
                              '--outReports', out_report, '--sampleNames', 'sample1',
                              '--c', '100', '--min_ani', '90',
                              '--skip_param_check', '--threads', '2'])
    args.func_main(args)
    assert sylph.Sylph.parse_profile(out_report)


def test_profile_paired_bam_finds_zaire(ebola_db, metagenomics_simple, tmp_path):
    out_report = str(tmp_path / 'sample1.profile.tsv')
    parser = metagenomics.parser_sylph(argparse.ArgumentParser())
    args = parser.parse_args([
        ebola_db, '--inBams', metagenomics_simple['bam'],
        '--outReports', out_report, '--sampleNames', 'sample1',
        '--c', '100', '--min_ani', '90', '--threads', '2',
    ])
    args.func_main(args)

    rows = sylph.Sylph.parse_profile(out_report)
    assert rows, 'expected at least one hit against the ebola database'
    assert all(row['Sample_file'] == 'sample1' for row in rows)
    assert any(row['Contig_name'].startswith('NC_002549.1') for row in rows)
    found, total = sylph.Sylph._containment(rows[0])
    assert 0 < found <= total


def test_profile_single_end_bam(ebola_db, single_end_bam, tmp_path):
    '''A single-end BAM takes sylph's -r path, not -1/-2.'''
    out_report = str(tmp_path / 'single.profile.tsv')
    sylph.Sylph().profile_bams(
        [ebola_db], [single_end_bam], [out_report],
        sample_names=['single'], read_c=100, min_ani=90, num_threads=2)
    rows = sylph.Sylph.parse_profile(out_report)
    assert rows
    assert all(row['Sample_file'] == 'single' for row in rows)


def test_profile_multiple_samples_in_one_call(ebola_db, metagenomics_simple,
                                              single_end_bam, tmp_path):
    out1 = str(tmp_path / 'a.tsv')
    out2 = str(tmp_path / 'b.tsv')
    sylph.Sylph().profile_bams(
        [ebola_db],
        [metagenomics_simple['bam'], single_end_bam],
        [out1, out2], sample_names=['a', 'b'], read_c=100, min_ani=90,
        num_threads=2)
    for out, sample in ((out1, 'a'), (out2, 'b')):
        rows = sylph.Sylph.parse_profile(out)
        assert rows
        assert all(row['Sample_file'] == sample for row in rows)


def test_sketch_then_profile_across_tasks(ebola_db, metagenomics_simple, tmp_path):
    '''sylph_sketch writes .sylsp files that sylph can then profile.'''
    sketch_dir = str(tmp_path / 'sketches')
    parser = metagenomics.parser_sylph_sketch(argparse.ArgumentParser())
    args = parser.parse_args([sketch_dir, metagenomics_simple['bam'],
                              '--sampleNames', 'sample1', '--c', '100'])
    args.func_main(args)
    sketches = glob.glob(os.path.join(sketch_dir, '*.sylsp'))
    assert sketches == [os.path.join(sketch_dir, 'sample1.paired.sylsp')]

    out_report = str(tmp_path / 'from_sketch.tsv')
    parser = metagenomics.parser_sylph(argparse.ArgumentParser())
    args = parser.parse_args([ebola_db, '--inBams', sketches[0],
                              '--outReports', out_report,
                              '--min_ani', '90', '--threads', '2'])
    args.func_main(args)
    assert sylph.Sylph.parse_profile(out_report)


def test_query_reports_hits_without_abundances(ebola_db, metagenomics_simple, tmp_path):
    out_report = str(tmp_path / 'query.tsv')
    parser = metagenomics.parser_sylph_query(argparse.ArgumentParser())
    args = parser.parse_args([ebola_db, '--inBams', metagenomics_simple['bam'],
                              '--outReports', out_report, '--sampleNames', 'sample1',
                              '--min_ani', '90', '--threads', '2'])
    args.func_main(args)

    with open(out_report) as inf:
        header = inf.readline().rstrip('\n').split('\t')
    assert header == sylph.SYLPH_QUERY_HEADER
    assert sylph.Sylph.parse_profile(out_report)


def test_no_hits_gives_header_only_profile(unrelated_db, metagenomics_simple, tmp_path):
    out_report = str(tmp_path / 'nohit.tsv')
    sylph.Sylph().profile_bams(
        [unrelated_db], [metagenomics_simple['bam']], [out_report],
        sample_names=['sample1'], read_c=100, num_threads=2)
    with open(out_report) as inf:
        contents = inf.read()
    assert contents == '\t'.join(sylph.SYLPH_PROFILE_HEADER) + '\n'
    assert sylph.Sylph.parse_profile(out_report) == []


def test_sparser_database_than_reads_is_rejected(metagenomics_simple, tmpdir_module,
                                                 tmp_path):
    '''sylph only logs an error and emits nothing; the wrapper must fail instead.'''
    tool = sylph.Sylph()
    sparse_db = tool.sketch_genomes(
        metagenomics_simple['refs'], os.path.join(str(tmp_path), 'sparse'),
        c=200, num_threads=2)
    sketch_dir = str(tmp_path / 'sketches')
    sketches = tool.sketch_reads([metagenomics_simple['bam']], sketch_dir,
                                 sample_names=['sample1'], c=100, num_threads=2)
    with pytest.raises(ValueError, match='sparser'):
        tool.profile([sparse_db], sketches, str(tmp_path / 'out.tsv'))


def test_profile_to_kreport_to_krona(ebola_db, metagenomics_simple, tmp_path):
    '''profile -> sylph_kreport -> krona --inputType kraken2 chains end to end.'''
    profile_tsv = str(tmp_path / 'profile.tsv')
    sylph.Sylph().profile_bams(
        [ebola_db], [metagenomics_simple['bam']], [profile_tsv],
        sample_names=['sample1'], read_c=100, min_ani=90,
        estimate_read_counts=True, read_seq_id=99.5, num_threads=2)

    report = str(tmp_path / 'report.txt')
    parser = metagenomics.parser_sylph_kreport(argparse.ArgumentParser())
    args = parser.parse_args([profile_tsv, metagenomics_simple['tax_dir'],
                              metagenomics_simple['seqid_map'], report])
    args.func_main(args)

    with open(report) as inf:
        rows = [line.rstrip('\n').split('\t') for line in inf if line.strip()]
    assert rows
    assert all(len(row) == 6 for row in rows)
    assert any(row[4] == '186538' for row in rows)  # Zaire ebolavirus

    if shutil.which('ktImportTaxonomy'):
        out_html = str(tmp_path / 'krona.html')
        krona_db = os.path.join(metagenomics_simple['tax_dir'], 'krona')
        if os.path.isdir(krona_db):
            metagenomics.main_krona([report], krona_db, out_html,
                                    inputType='kraken2')
            assert os.path.getsize(out_html) > 0


def test_top_hits_table_from_real_profile(ebola_db, metagenomics_simple, tmp_path):
    profile_tsv = str(tmp_path / 'profile.tsv')
    sylph.Sylph().profile_bams(
        [ebola_db], [metagenomics_simple['bam']], [profile_tsv],
        sample_names=['sample1'], read_c=100, min_ani=90, num_threads=2)

    out = str(tmp_path / 'top_hits.tsv')
    parser = metagenomics.parser_sylph_top_hits(argparse.ArgumentParser())
    args = parser.parse_args([out, profile_tsv, '--top_n', '1',
                              '--seqid_taxid_map', metagenomics_simple['seqid_map'],
                              '--tax_dir', metagenomics_simple['tax_dir']])
    args.func_main(args)

    with open(out) as inf:
        lines = inf.read().splitlines()
    assert lines[0].split('\t') == sylph.SYLPH_TOP_HITS_HEADER
    assert len(lines) == 2
    row = dict(zip(sylph.SYLPH_TOP_HITS_HEADER, lines[1].split('\t')))
    assert row['seq_id'] == 'NC_002549.1'
    assert row['taxid'] == '186538'
    assert float(row['containment_frac']) > 0


def test_empty_bam_gives_header_only_profile(ebola_db, empty_bam, tmp_path):
    '''An input BAM with no reads produces a header-only TSV, not a crash.'''
    out_report = str(tmp_path / 'empty.profile.tsv')
    sylph.Sylph().profile_bams([ebola_db], [empty_bam], [out_report],
                               sample_names=['empty'], read_c=100, num_threads=2)
    with open(out_report) as inf:
        assert inf.read() == '\t'.join(sylph.SYLPH_PROFILE_HEADER) + '\n'


def test_two_stage_database_round_trip(ebola_db, metagenomics_simple, tmp_path):
    """sylph_convert_db makes the .syl2db that --screen_ani applies to."""
    two_stage = str(tmp_path / 'two')
    parser = metagenomics.parser_sylph_convert_db(argparse.ArgumentParser())
    args = parser.parse_args([ebola_db, two_stage])
    args.func_main(args)
    assert os.path.isfile(two_stage + '.syl2db')

    # the database/read parameter check reads a .syl2db too
    params = sylph.Sylph().sketch_params([two_stage + '.syl2db'])
    assert params and params[0][1] == 100 and params[0][2] == 31

    out_report = str(tmp_path / 'two.tsv')
    parser = metagenomics.parser_sylph(argparse.ArgumentParser())
    args = parser.parse_args([two_stage + '.syl2db', '--inBams',
                              metagenomics_simple['bam'], '--outReports', out_report,
                              '--sampleNames', 'sample1', '--c', '100',
                              '--min_ani', '90', '--screen_ani', '85', '--threads', '2'])
    args.func_main(args)
    assert sylph.Sylph.parse_profile(out_report)


def test_duplicate_sample_names_are_rejected(ebola_db, metagenomics_simple, tmp_path):
    """Colliding basenames would overwrite one sketch and skip one report."""
    bams = []
    for run in ('runA', 'runB'):
        run_dir = tmp_path / run
        run_dir.mkdir()
        bam = str(run_dir / 's1.bam')
        shutil.copyfile(metagenomics_simple['bam'], bam)
        bams.append(bam)

    out1 = str(tmp_path / 'a.tsv')
    out2 = str(tmp_path / 'b.tsv')
    parser = metagenomics.parser_sylph(argparse.ArgumentParser())
    args = parser.parse_args([ebola_db, '--inBams', *bams,
                              '--outReports', out1, out2, '--c', '100'])
    with pytest.raises(ValueError, match='Duplicate sylph sample name'):
        args.func_main(args)
    assert not os.path.exists(out1)
    assert not os.path.exists(out2)


def test_sketch_manifest_feeds_profile(ebola_db, metagenomics_simple, tmp_path):
    """The manifest removes the need to predict sylph's sketch file names."""
    sketch_dir = str(tmp_path / 'sketches')
    manifest = str(tmp_path / 'sketches.tsv')
    parser = metagenomics.parser_sylph_sketch(argparse.ArgumentParser())
    args = parser.parse_args([sketch_dir, metagenomics_simple['bam'],
                              '--sampleNames', 'sample1', '--c', '100',
                              '--outSketchPaths', manifest])
    args.func_main(args)

    with open(manifest) as inf:
        rows = [line.rstrip('\n').split('\t') for line in inf if line.strip()]
    assert len(rows) == 1
    sample, sketch_path = rows[0]
    assert sample == 'sample1'
    assert os.path.isfile(sketch_path)

    out_report = str(tmp_path / 'from_manifest.tsv')
    parser = metagenomics.parser_sylph(argparse.ArgumentParser())
    args = parser.parse_args([ebola_db, '--inBams', sketch_path,
                              '--outReports', out_report, '--min_ani', '90'])
    args.func_main(args)
    assert sylph.Sylph.parse_profile(out_report)


def test_build_from_ref_list(metagenomics_simple, tmp_path):
    """A file of paths keeps a large reference set off the command line."""
    ref_list = str(tmp_path / 'refs.txt')
    with open(ref_list, 'wt') as outf:
        outf.write('\n'.join(metagenomics_simple['refs']) + '\n')
    out_db = str(tmp_path / 'fromlist')

    parser = metagenomics.parser_sylph_build(argparse.ArgumentParser())
    args = parser.parse_args([out_db, '--ref_list', ref_list, '--c', '100',
                              '--threads', '2'])
    args.func_main(args)

    db_path = out_db + '.syldb'
    assert os.path.isfile(db_path)
    entries = sylph.Sylph().inspect([db_path])
    assert len(entries[0]['genome_files']) == len(metagenomics_simple['refs'])
