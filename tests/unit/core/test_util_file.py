# Unit tests for viral_ngs.core.file.py

__author__ = "ilya@broadinstitute.org"

import os, sys, os.path
import builtins
import shutil
import filecmp
import subprocess
import tarfile
import tempfile
import viral_ngs.core
from tests import TestCaseWithTmp
import pytest
from unittest.mock import patch

if sys.version_info >= (3, 10, 12):
    '''
    Set the default extraction filter at class instance level for the tarfile
    module, to avoid needing to specify it every time we extract a tarball.
    The extraction filter avoids extracting "unsafe" items from tarballs, and
    is available in Python 3.10.12+. This sets the default to "tar_filter".
    For other filter types and general info on the tarfile module, see:
      https://docs.python.org/3.12/library/tarfile.html#tarfile.tar_filter
      https://docs.python.org/3.12/library/tarfile.html#extraction-filters
    '''
    tarfile.TarFile.extraction_filter = staticmethod(tarfile.tar_filter) if hasattr(tarfile, 'data_filter') else (lambda member, path: member)

def testTempFiles():
    '''Test creation of tempfiles using context managers, as well as dump_file/slurp_file routines'''
    tmp_fns = []
    sfx='tmp-file-test'
    with viral_ngs.core.file.tempfname(sfx) as my_tmp_fn:
        tmp_dir_listing = os.listdir( os.path.dirname( my_tmp_fn ) )
        assert os.path.basename( my_tmp_fn ) in tmp_dir_listing

        with viral_ngs.core.file.tempfnames((sfx+'-A',sfx+'-B')) as my_tmp_fns:

            assert len(my_tmp_fns)==2
            for fn in my_tmp_fns:
                assert os.path.dirname(fn) == os.path.dirname(my_tmp_fn)
                assert os.path.basename(fn) not in tmp_dir_listing

            for fn in my_tmp_fns:

                assert sfx in fn
                assert os.path.isfile(fn)
                assert os.path.getsize(fn)==0
                assert os.access(fn, os.R_OK | os.W_OK)

                fileValue='my\ntest\ndata\n' + fn + '\n'
                viral_ngs.core.file.dump_file( fname=fn, value=fileValue )
                assert os.path.isfile(fn)
                assert os.path.getsize(fn) == len(fileValue)
                assert viral_ngs.core.file.slurp_file(fn) == fileValue

                viral_ngs.core.file.make_empty(fn)
                assert os.path.getsize(fn)==0

                tmp_fns.append(fn)

        assert os.path.isfile(my_tmp_fn) and not os.path.isfile(my_tmp_fns[0]) and not os.path.isfile(my_tmp_fns[1])

        largeString = 'A' * (2*1024*1024)
        viral_ngs.core.file.dump_file(fname=my_tmp_fn, value=largeString)
        with pytest.raises(RuntimeError):
            viral_ngs.core.file.slurp_file(my_tmp_fn, maxSizeMb=1)

    assert not os.path.isfile(my_tmp_fn)

def test_check_paths(tmpdir):
    '''Test the viral_ngs.core.file.check_paths()'''
    from os.path import join
    from viral_ngs.core.file import check_paths
    inDir = viral_ngs.core.file.get_test_input_path()
    def test_f(f):
        return join(inDir, f)
    check_paths(read=test_f('empty.bam'))
    check_paths(read=[test_f('empty.bam')])
    with pytest.raises(Exception):
        check_paths(read=test_f('non_existent_file'))
    with pytest.raises(Exception):
        check_paths(write='/non/writable/dir/file.txt')
    writable_dir = str(tmpdir)
    check_paths(write=(join(writable_dir, 'mydata1.txt'),
                       join(writable_dir, 'mydata2.txt')))
    with pytest.raises(Exception):
        check_paths(write=writable_dir)

    viral_ngs.core.file.make_empty(join(writable_dir, 'myempty.dat'))
    check_paths(read_and_write=join(writable_dir, 'myempty.dat'))

def test_uncompressed_file_type():
    """Test viral_ngs.core.file.uncompressed_file_type()"""
    uft = viral_ngs.core.file.uncompressed_file_type
    assert uft('test.fasta.gz') == '.fasta'
    assert uft('test.fasta.bz2') == '.fasta'
    assert uft('test.fasta') == '.fasta'
    assert uft('test.fasta.xz') == '.fasta'
    assert uft('test.fa.zst') == '.fa'
    assert uft('test.txt.lz4') == '.txt'
    assert uft('test.gz') == ''
    assert uft('test.xz') == ''

    assert uft('/tmp/test.fasta.gz') == '.fasta'
    assert uft('/test/dir/test.fasta.bz2') == '.fasta'
    assert uft('/a/b/c/test.fasta.xz') == '.fasta'
    assert uft('/a/b/c/test.fasta') == '.fasta'
    assert uft('/a/test.gz') == ''

def test_string_to_file_name():
    """Test viral_ngs.core.file.string_to_file_name()"""

    unichr = getattr(builtins, 'unichr', chr)

    test_fnames = (
        'simple', 'simple.dat', 'a/b', '/a', '/a/b', '/a/b/', 'a\\b', 
        'a^b&c|d" e::f!g;*?`test`', '(somecmd -f --flag < input > output) && ls',
        'long' * 8000, 'oddchars\\xAA\\o037',
        ''.join(map(chr, range(128))) * 20,
        ''.join(map(unichr, range(1000))),
        )

    with viral_ngs.core.file.tmp_dir() as tmp_d:
        for test_fname in test_fnames:
            t_path = os.path.join(tmp_d, viral_ngs.core.file.string_to_file_name(test_fname, tmp_d))
            viral_ngs.core.file.make_empty(t_path)
            assert os.path.isfile(t_path) and os.path.getsize(t_path) == 0


@pytest.fixture(scope='module', params=['', '.bz2', '.gz', '.lz4', '.zst'])
def compressed_input_file(request):
    return os.path.join(viral_ngs.core.file.get_test_input_path(), 'ebola.fasta' + request.param)

@pytest.fixture(scope='module')
def expected_plaintext():
    return os.path.join(viral_ngs.core.file.get_test_input_path(), 'ebola.fasta')

def test_decompress_shutil_copyfileobj(request, expected_plaintext, compressed_input_file):
    out = viral_ngs.core.file.mkstempfname(os.path.basename(compressed_input_file)+'.fa')
    with viral_ngs.core.file.open_or_gzopen(compressed_input_file, 'rt') as inf, open(out, 'wt') as outf:
        shutil.copyfileobj(inf, outf)
    assert filecmp.cmp(out, expected_plaintext, shallow=False)

def test_decompress_line_by_line(request, expected_plaintext, compressed_input_file):
    out = viral_ngs.core.file.mkstempfname(os.path.basename(compressed_input_file)+'.fa')
    with viral_ngs.core.file.open_or_gzopen(compressed_input_file, 'rt', newline=None) as inf, open(out, 'wt') as outf:
        for line in inf:
            outf.write(line)
    assert filecmp.cmp(out, expected_plaintext, shallow=False)


def test_open_or_gzopen_round_trips_xz_text(tmp_path):
    """xz was the one format open_or_gzopen did not recognize.

    Without this branch an .xz file fell through to a plain text open() and
    raised UnicodeDecodeError on read, even though the name said xz.
    """
    output = os.path.join(str(tmp_path), 'output.tsv.xz')
    value = 'col1\tcol2\nvalue1\tvalue2\n'

    with viral_ngs.core.file.open_or_gzopen(output, 'wt') as outf:
        outf.write(value)

    # really xz-compressed, not plain text with an .xz name
    with open(output, 'rb') as inf:
        assert inf.read(6) == b'\xfd\x37\x7a\x58\x5a\x00'

    with viral_ngs.core.file.open_or_gzopen(output, 'rt') as inf:
        assert inf.read() == value


def test_open_or_gzopen_reads_empty_xz(tmp_path):
    """An empty xz stream must read back as empty, not raise."""
    output = os.path.join(str(tmp_path), 'empty.fasta.xz')

    with viral_ngs.core.file.open_or_gzopen(output, 'wt') as outf:
        pass

    with viral_ngs.core.file.open_or_gzopen(output, 'rt') as inf:
        assert inf.read() == ''


def test_open_or_gzopen_writes_zst_text(tmp_path):
    output = os.path.join(str(tmp_path), 'output.tsv.zst')
    value = 'col1\tcol2\nvalue1\tvalue2\n'

    with viral_ngs.core.file.open_or_gzopen(output, 'wt') as outf:
        outf.write(value)

    with viral_ngs.core.file.open_or_gzopen(output, 'rt') as inf:
        assert inf.read() == value


class TestExtractTarball(TestCaseWithTmp):
    def setUp(self):
        super(TestExtractTarball, self).setUp()
        self.input_dir = os.path.join(viral_ngs.core.file.get_test_input_path(), 'TestTarballMerger')
        self.input_mixed_files = list(os.path.join(self.input_dir, "mixed-compressed-input", fn)
                for fn in sorted(os.listdir(os.path.join(self.input_dir, "mixed-compressed-input"))))
        self.expected_outputs = list(os.path.join(self.input_dir, "raw-input", fn)
                for fn in sorted(os.listdir(os.path.join(self.input_dir, "raw-input"))))

    def test_simple_extract(self):
        for tarfile, expected in zip(self.input_mixed_files, self.expected_outputs):
            temp_dir = tempfile.mkdtemp()
            viral_ngs.core.file.extract_tarball(tarfile, out_dir=temp_dir)
            out_files = os.listdir(temp_dir)
            self.assertEqual(len(out_files), 1)
            self.assertEqualContents(os.path.join(temp_dir, out_files[0]), expected)

class TestTarballMerger(TestCaseWithTmp):
    def setUp(self):
        super(TestTarballMerger, self).setUp()
        self.input_dir = viral_ngs.core.file.get_test_input_path(self)
        self.raw_files = ["file{}".format(x) for x in range(1,5)]
        self.input_tgz_files = list(os.path.join(self.input_dir, "compressed-input", fn)
                for fn in sorted(os.listdir(os.path.join(self.input_dir, "compressed-input"))))
        self.input_mixed_files = list(os.path.join(self.input_dir, "mixed-compressed-input", fn)
                for fn in sorted(os.listdir(os.path.join(self.input_dir, "mixed-compressed-input"))))

    def test_simple_merge(self):
        """
            Simple repack test
        """
        temp_dir = tempfile.gettempdir()
        out_tarball_file = os.path.join(temp_dir,"out.tar.gz")

        viral_ngs.core.file.repack_tarballs(out_tarball_file,
                                  self.input_mixed_files
                                  )

        tb = tarfile.open(out_tarball_file)
        tb.extractall(path=temp_dir)

        for i in range(len(self.raw_files)):
            inf = os.path.join(self.input_dir,"raw-input",self.raw_files[i])
            outf = os.path.join(temp_dir,self.raw_files[i])

            self.assertEqualContents(inf, outf)

    def test_merge_with_extract(self):
        """
            Test streaming repack with intermediate extraction to disk
        """
        temp_dir = tempfile.gettempdir()
        out_tarball_file = os.path.join(temp_dir,"out.tar.gz")
        out_extracted_path = os.path.join(temp_dir,"extracted")

        viral_ngs.core.file.repack_tarballs(out_tarball_file,
                                  self.input_mixed_files,
                                  extract_to_disk_path=out_extracted_path
                                  )

        tb = tarfile.open(out_tarball_file)
        tb.extractall(path=temp_dir)

        # inspect merged
        for i in range(len(self.raw_files)):
            inf = os.path.join(self.input_dir,"raw-input",self.raw_files[i])
            outf = os.path.join(temp_dir,self.raw_files[i])

            self.assertEqualContents(inf, outf)

        # inspect extracted
        for i in range(len(self.raw_files)):
            inf = os.path.join(self.input_dir,"raw-input",self.raw_files[i])
            outf = os.path.join(out_extracted_path,self.raw_files[i])

            self.assertEqualContents(inf, outf)

    def test_merge_with_extract_repack_from_disk(self):
        """
            Test with repack from disk source after extraction
        """
        temp_dir = tempfile.gettempdir()
        out_tarball_file = os.path.join(temp_dir,"out.tar.gz")
        out_extracted_path = os.path.join(temp_dir,"extracted")

        viral_ngs.core.file.repack_tarballs(out_tarball_file,
                                  self.input_mixed_files,
                                  extract_to_disk_path=out_extracted_path,
                                  avoid_disk_roundtrip=False
                                  )

        tb = tarfile.open(out_tarball_file)
        tb.extractall(path=temp_dir)

        # inspect merged
        for i in range(len(self.raw_files)):
            inf = os.path.join(self.input_dir,"raw-input",self.raw_files[i])
            outf = os.path.join(temp_dir,self.raw_files[i])

            self.assertEqualContents(inf, outf)

        # inspect extracted
        for i in range(len(self.raw_files)):
            inf = os.path.join(self.input_dir,"raw-input",self.raw_files[i])
            outf = os.path.join(out_extracted_path,self.raw_files[i])

            self.assertEqualContents(inf, outf)

    def test_piped_in_merge(self):
        """
            Test with streamed input
        """
        temp_dir = tempfile.gettempdir()
        out_tarball_file = os.path.join(temp_dir,"out.tar.gz")

        ps = subprocess.Popen("cat {files}".format(files=' '.join(self.input_tgz_files)).split(), stdout=subprocess.PIPE)
        with patch('sys.stdin', ps.stdout):
            viral_ngs.core.file.repack_tarballs(out_tarball_file,
                                      ["-"],
                                      pipe_hint_in="gz")
        ps.wait()

        tb = tarfile.open(out_tarball_file)
        tb.extractall(path=temp_dir)

        for i in range(len(self.raw_files)):
            inf = os.path.join(self.input_dir,"raw-input",self.raw_files[i])
            outf = os.path.join(temp_dir,self.raw_files[i])

            self.assertEqualContents(inf, outf)

    @pytest.fixture(autouse=True)
    def capsys(self, capsys):
        self.capsys = capsys

    def test_piped_out_merge(self):
        """
            Test with streamed output
        """
        temp_dir = tempfile.gettempdir()
        out_tarball_file = os.path.join(temp_dir,"out.tar.gz")

        with open(out_tarball_file, "wb", 0) as outf:
            # temporarily disable pytest's capture of sys.stdout
            with self.capsys.disabled():
                with patch('sys.stdout', outf):
                    viral_ngs.core.file.repack_tarballs("-",
                                              self.input_mixed_files,
                                              pipe_hint_out="gz")

        tb = tarfile.open(out_tarball_file)
        tb.extractall(path=temp_dir)

        for i in range(len(self.raw_files)):
            inf = os.path.join(self.input_dir,"raw-input",self.raw_files[i])
            outf = os.path.join(temp_dir,self.raw_files[i])

            self.assertEqualContents(inf, outf)

    def test_merge_piped_in_and_out(self):
        """
            Test with streamed input and output
        """
        temp_dir = tempfile.gettempdir()

        out_tarball_file = os.path.join(temp_dir,"out.tar.gz")

        ps = subprocess.Popen("cat {files}".format(files=' '.join(self.input_tgz_files)).split(), stdout=subprocess.PIPE)
        with patch('sys.stdin', ps.stdout):
            with open(out_tarball_file, "wb", 0) as outf:
                # temporarily disable pytest's capture of sys.stdout
                with self.capsys.disabled():
                    with patch('sys.stdout', outf):
                        viral_ngs.core.file.repack_tarballs( "-",
                                                 ["-"],
                                                 pipe_hint_out="gz",
                                                 pipe_hint_in="gz")
        ps.wait()

        tb = tarfile.open(out_tarball_file)
        tb.extractall(path=temp_dir)

        for i in range(len(self.raw_files)):
            inf = os.path.join(self.input_dir,"raw-input",self.raw_files[i])
            outf = os.path.join(temp_dir,self.raw_files[i])

            self.assertEqualContents(inf, outf)


# ---------------------------------------------------------------------------
# Temp names must never contain 'xms'/'xmx' (issue #1130): BBMap's shell
# wrappers treat any argument containing either (case-insensitive, anywhere)
# as a JVM heap flag. These tests are deterministic: they use fixed
# prefixes/suffixes, and where the random part of a name matters, they script
# tempfile's name generator rather than relying on real random names.
# ---------------------------------------------------------------------------

def _has_forbidden(s):
    s = s.lower()
    return 'xms' in s or 'xmx' in s


FORBIDDEN_AFFIXES = [
    dict(prefix='sampleXMS_'),
    dict(suffix='_xmx.bam'),
    dict(prefix='aXmSb', suffix='.XmX'),
]


@pytest.mark.parametrize('s, expected', [
    ('', ''),
    ('tmp', 'tmp'),
    ('.bam', '.bam'),
    ('xms', 'x_s'),
    ('XMX', 'X_X'),
    ('xmxms', 'x_x_s'),
    ('sample-XmS-01_', 'sample-X_S-01_'),
    ('İxms', 'İx_s'),
])
def test_sanitize_tmp_affix(s, expected):
    assert viral_ngs.core.file._sanitize_tmp_affix(s) == expected


@pytest.mark.parametrize('affixes', FORBIDDEN_AFFIXES)
def test_mkstempfname_sanitizes_affixes(affixes):
    fn = viral_ngs.core.file.mkstempfname(**affixes)
    assert os.path.isfile(fn)
    assert not _has_forbidden(os.path.basename(fn))


@pytest.mark.parametrize('affixes', FORBIDDEN_AFFIXES)
def test_tempfname_sanitizes_affixes(affixes):
    with viral_ngs.core.file.tempfname(**affixes) as fn:
        assert os.path.isfile(fn)
        assert not _has_forbidden(os.path.basename(fn))


def test_tempfnames_sanitizes_suffixes():
    with viral_ngs.core.file.tempfnames(('.xms', '_XMX.bam'), prefix='pXmS') as fns:
        for fn in fns:
            assert os.path.isfile(fn)
            assert not _has_forbidden(os.path.basename(fn))


@pytest.mark.parametrize('affixes', FORBIDDEN_AFFIXES)
def test_mkdtemp_sanitizes_affixes(affixes):
    d = viral_ngs.core.file.mkdtemp(**affixes)
    assert os.path.isdir(d)
    assert not _has_forbidden(os.path.basename(d))


@pytest.mark.parametrize('affixes', FORBIDDEN_AFFIXES)
def test_tmp_dir_sanitizes_affixes(affixes):
    with viral_ngs.core.file.tmp_dir(**affixes) as d:
        assert os.path.isdir(d)
        assert not _has_forbidden(os.path.basename(d))


def test_set_tmp_dir_sanitizes_name():
    d = viral_ngs.core.file.set_tmp_dir('cmdXMS')
    try:
        assert os.path.isdir(d)
        assert not _has_forbidden(os.path.basename(d))
    finally:
        viral_ngs.core.file.destroy_tmp_dir(d)


@pytest.fixture
def scripted_tmp_names(monkeypatch):
    '''Make tempfile's "random" name generator yield the given names, in order.'''
    def _script(names):
        it = iter(names)
        monkeypatch.setattr(tempfile, '_get_candidate_names', lambda: it)
    return _script


SKIPPED_NAMES = ['abxmsdef', 'ABXMXdef']


def test_mkstempfname_skips_forbidden_random_part(scripted_tmp_names, tmpdir_function):
    scripted_tmp_names(SKIPPED_NAMES + ['abcdefgh'])
    fn = viral_ngs.core.file.mkstempfname(suffix='.txt', prefix='pre_', directory=tmpdir_function)
    assert os.path.basename(fn) == 'pre_abcdefgh.txt'
    assert sorted(os.listdir(tmpdir_function)) == ['pre_abcdefgh.txt']


def test_mkdtemp_skips_forbidden_random_part(scripted_tmp_names, tmpdir_function):
    scripted_tmp_names(SKIPPED_NAMES + ['abcdefgh'])
    d = viral_ngs.core.file.mkdtemp(suffix='.d', prefix='pre_', dir=tmpdir_function)
    assert os.path.basename(d) == 'pre_abcdefgh.d'
    assert sorted(os.listdir(tmpdir_function)) == ['pre_abcdefgh.d']


def test_tmp_dir_skips_forbidden_random_part(scripted_tmp_names, tmpdir_function):
    scripted_tmp_names(SKIPPED_NAMES + ['abcdefgh'])
    with viral_ngs.core.file.tmp_dir(prefix='pre_', dir=tmpdir_function) as d:
        assert os.path.basename(d) == 'pre_abcdefgh'
        assert sorted(os.listdir(tmpdir_function)) == ['pre_abcdefgh']


def test_tmp_dir_sanitizes_prefix_at_name_limit(scripted_tmp_names, tmpdir_function):
    candidate = 'abcdefgh'
    scripted_tmp_names([candidate])
    name_max = os.pathconf(tmpdir_function, 'PC_NAME_MAX')
    prefix = 'xms'.ljust(name_max - len(candidate), 'a')
    with viral_ngs.core.file.tmp_dir(prefix=prefix, dir=tmpdir_function) as d:
        basename = os.path.basename(d)
        assert len(os.fsencode(basename)) == name_max
        assert not _has_forbidden(basename)


def test_mkstempfname_accepts_byte_affixes(scripted_tmp_names, tmpdir_function):
    scripted_tmp_names(['abcdefgh'])
    fn = viral_ngs.core.file.mkstempfname(prefix=b'XmS_', suffix=b'.xmx', directory=os.fsencode(tmpdir_function))
    assert os.path.isfile(fn)
    assert os.path.basename(fn) == b'X_S_abcdefgh.x_x'


def test_mkdtemp_accepts_byte_directory(scripted_tmp_names, tmpdir_function):
    scripted_tmp_names(SKIPPED_NAMES + ['abcdefgh'])
    parent = os.fsencode(tmpdir_function)
    d = viral_ngs.core.file.mkdtemp(dir=parent)
    assert os.path.isdir(d)
    assert os.path.basename(d) == b'tmpabcdefgh'
    assert os.listdir(parent) == [b'tmpabcdefgh']


def test_forbidden_junction_of_prefix_and_random_part(scripted_tmp_names, tmpdir_function):
    # prefix ending in 'x' + random part starting with 'ms' -> 'xms' at the seam
    scripted_tmp_names(['msabcdef', 'abcdefgh'])
    fn = viral_ngs.core.file.mkstempfname(prefix='pre_x', directory=tmpdir_function)
    assert os.path.basename(fn) == 'pre_xabcdefgh'
    assert sorted(os.listdir(tmpdir_function)) == ['pre_xabcdefgh']


def test_mkstempfname_gives_up_and_cleans_up(scripted_tmp_names, tmpdir_function):
    scripted_tmp_names('xms%05d' % i for i in range(100000))
    with pytest.raises(FileExistsError):
        viral_ngs.core.file.mkstempfname(directory=tmpdir_function)
    assert os.listdir(tmpdir_function) == []


def test_mkdtemp_gives_up_and_cleans_up(scripted_tmp_names, tmpdir_function):
    scripted_tmp_names('xmx%05d' % i for i in range(100000))
    with pytest.raises(FileExistsError):
        viral_ngs.core.file.mkdtemp(dir=tmpdir_function)
    assert os.listdir(tmpdir_function) == []
