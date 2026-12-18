'''
    SYLPH - ultrafast taxonomic profiling and containment ANI from reads
    https://github.com/bluenote-1577/sylph

    sylph estimates the containment of a reference genome's FracMinHash
    sketch in a set of reads, then corrects ANI for low coverage with a
    zero-inflated Poisson model of k-mer multiplicity. It is the read-level
    sibling of what `assemble.skani` does on assemblies.
'''

import collections
import csv
import json
import logging
import os
import os.path
import shutil
import subprocess

import yaml

import viral_ngs.core as core
import viral_ngs.core.file as util_file
import viral_ngs.core.misc as util_misc
import viral_ngs.core.picard as picard
import viral_ngs.core.samtools as samtools
from . import taxonomy

TOOL_NAME = 'sylph'
TAX_TOOL_NAME = 'sylph-tax'

log = logging.getLogger(__name__)

# Output header of `sylph profile`, in order (sylph 1.1.0).
SYLPH_PROFILE_HEADER = [
    'Sample_file',
    'Genome_file',
    'Taxonomic_abundance',
    'Sequence_abundance',
    'Adjusted_ANI',
    'Eff_cov',
    'ANI_5-95_percentile',
    'Eff_lambda',
    'Lambda_5-95_percentile',
    'Median_cov',
    'Mean_cov_geq1',
    'Containment_ind',
    'Naive_ANI',
    'kmers_reassigned',
    'Contig_name',
]

# Output header of `sylph query`: no abundances and no k-mer reassignment.
SYLPH_QUERY_HEADER = [col for col in SYLPH_PROFILE_HEADER if col not in (
    'Taxonomic_abundance', 'Sequence_abundance', 'kmers_reassigned')]

# `sylph profile -u` renames Eff_cov to True_cov; everything else is unchanged.
COVERAGE_COLUMN = 'Eff_cov'
COVERAGE_COLUMN_UNKNOWN = 'True_cov'

# viral-ngs summary table emitted by top_hits()
SYLPH_TOP_HITS_HEADER = [
    'sample',
    'genome_file',
    'contig_name',
    'seq_id',
    'adjusted_ani',
    'naive_ani',
    'containment_kmers',
    'containment_total',
    'containment_frac',
    'eff_cov',
    'taxonomic_abundance',
    'sequence_abundance',
    'taxid',
    'tax_name',
]

# Defaults for viral references and viral read sketches, from sylph's own
# cookbook (prokaryotic genomes use -c 200). Tuning for our data is #1166.
DEFAULT_C = 100
DEFAULT_K = 31


def _header_for(subcommand, estimate_unknown=False):
    '''The header sylph writes for this subcommand and these options.

    `sylph profile -u` (which --estimate-read-counts implies) renames Eff_cov
    to True_cov, so an empty result must use the same header the same run
    would have written had there been hits. `sylph query` keeps Eff_cov even
    with -u.
    '''
    if subcommand == 'query':
        # verified against sylph 1.1.0: query accepts -u but keeps the Eff_cov
        # column name, so only profile's header changes
        return SYLPH_QUERY_HEADER
    header = SYLPH_PROFILE_HEADER
    if estimate_unknown:
        header = [COVERAGE_COLUMN_UNKNOWN if col == COVERAGE_COLUMN else col
                  for col in header]
    return header


def write_header_only(output, subcommand='profile', estimate_unknown=False):
    '''Write a header-only sylph output TSV (the empty-result contract).'''
    with open(output, 'wt') as outf:
        outf.write('\t'.join(_header_for(subcommand, estimate_unknown)) + '\n')


def _sample_name_for_bam(in_bam):
    name = os.path.basename(in_bam)
    for suffix in ('.bam', '.cram', '.sam'):
        if name.endswith(suffix):
            return name[:-len(suffix)]
    return name


def default_sample_names(paths):
    '''Default sample names for BAM or .sylsp inputs: the basename, trimmed.'''
    names = []
    for path in paths:
        if str(path).endswith('.sylsp'):
            base = os.path.basename(str(path))[:-len('.sylsp')]
            names.append(base.removesuffix('.paired'))
        else:
            names.append(_sample_name_for_bam(path))
    return names


def _check_sample_names_unique(sample_names, inputs):
    '''Fail fast on duplicate sample names.

    Sample names are sylph's `-S` values and the keys the per-sample split and
    the sketch filenames use, so duplicates would silently overwrite one
    sample's sketch with another's and leave one requested output unwritten.
    Inputs from different directories with the same basename are the usual way
    to hit this.
    '''
    duplicates = sorted({name for name in sample_names
                         if sample_names.count(name) > 1})
    if duplicates:
        collisions = '; '.join(
            '%s <- %s' % (name, ', '.join(
                str(path) for path, got in zip(inputs, sample_names) if got == name))
            for name in duplicates)
        raise ValueError(
            f'Duplicate sylph sample name(s) {duplicates}: {collisions}. '
            'Sample names must be unique, since they name both the sketch '
            'files and the per-sample output rows; pass distinct '
            '--sampleNames when input basenames collide.'
        )


class Sylph(core.Tool):

    def __init__(self, install_methods=None):
        if not install_methods:
            install_methods = [
                core.PrexistingUnixCommand(
                    shutil.which(TOOL_NAME),
                    require_executability=False,
                )
            ]
        super().__init__(install_methods=install_methods)

    def version(self):
        try:
            result = subprocess.run(
                [TOOL_NAME, '--version'],
                capture_output=True,
                text=True,
                check=True,
            )
        except (subprocess.CalledProcessError, FileNotFoundError, OSError):
            return 'unknown'
        out = (result.stdout or result.stderr).strip()
        # "sylph 1.1.0"
        return out.split()[-1] if out else 'unknown'

    @staticmethod
    def _options_to_args(options):
        args = []
        for key, value in (options or {}).items():
            if value is None:
                args.append(key)
            elif isinstance(value, (list, tuple)):
                args.append(key)
                args.extend(str(item) for item in value)
            else:
                args.extend([key, str(value)])
        return args

    def execute(self, subcommand, args=None, options=None, tool=TOOL_NAME):
        '''Run a sylph (or sylph-tax) subcommand.

        Args:
          subcommand: e.g. 'sketch', 'profile', 'query', 'inspect'
          args: positional arguments
          options: dict of flag -> value; None value means a bare flag, and a
              list value is passed as one flag followed by all of its values
              (sylph's multi-value flags, e.g. -g, -1, -2, -r, -S).

        Every sylph subcommand this wrapper runs writes its own output file
        with -o, so stdout is never redirected here.
        '''
        cmd = [tool, subcommand]
        cmd.extend(self._options_to_args(options))
        cmd.extend(str(a) for a in (args or []))

        log.debug('Calling %s: %s', tool, ' '.join(cmd))
        subprocess.check_call(cmd)

    # ---------------------------------------------------------------- sketch

    def sketch_genomes(self, ref_fastas=None, out_db=None, c=DEFAULT_C,
                       k=DEFAULT_K, individual_records=True, min_spacing=None,
                       ref_list=None, num_threads=None):
        '''Sketch reference FASTAs into a .syldb database.

        Args:
          ref_fastas: one path or a list of FASTA paths
          ref_list: a file listing FASTA paths, one per line (sylph --gl).
              Mutually exclusive with ref_fastas, and the way to build a
              database from more references than a command line can hold.
          out_db: output database path; '.syldb' is appended by sylph and may
              be given or omitted here
          individual_records: sketch every FASTA record as its own genome
              (-i). This is how a multi-record viral reference FASTA must be
              sketched; sylph otherwise treats one file as one genome.

        Returns the path of the database file written.
        '''
        if isinstance(ref_fastas, str):
            ref_fastas = [ref_fastas]
        if bool(ref_fastas) == bool(ref_list):
            raise ValueError('Specify exactly one of ref_fastas or ref_list')
        if not out_db:
            raise ValueError('An output database path is required')
        for fasta in (ref_fastas or []):
            if not os.path.isfile(fasta):
                raise FileNotFoundError(fasta)
        if ref_list and not os.path.isfile(ref_list):
            raise FileNotFoundError(ref_list)

        db_base = out_db[:-len('.syldb')] if out_db.endswith('.syldb') else out_db
        out_dir = os.path.dirname(db_base)
        if out_dir:
            util_file.mkdir_p(out_dir)

        options = {
            '-o': db_base,
            '-c': c,
            '-k': k,
            '-t': util_misc.sanitize_thread_count(num_threads),
        }
        if ref_fastas:
            options['-g'] = list(ref_fastas)
        else:
            options['--gl'] = ref_list
        if individual_records:
            options['-i'] = None
        if min_spacing is not None:
            options['--min-spacing'] = min_spacing

        self.execute('sketch', options=options)

        db_path = db_base + '.syldb'
        if not os.path.isfile(db_path):
            raise RuntimeError(
                f'sylph sketch did not produce {db_path}. sylph writes no database when '
                'its input holds no sequence records, so check that the reference '
                'FASTA(s) are non-empty and valid FASTA.')
        return db_path

    def sketch_reads(self, in_bams, out_dir, sample_names=None, c=DEFAULT_C,
                     k=DEFAULT_K, fpr=None, no_dedup=False, num_threads=None):
        '''Sketch reads from unaligned BAMs into .sylsp sample sketches.

        Each BAM is sketched in its own sylph call so that paired and
        unpaired BAMs can be mixed: sylph takes -1/-2 for paired reads and
        -r for single-end reads, and its read deduplication differs between
        the two. The BAM may come from any stage of cleanup, raw included.

        Returns a list of sketch paths, parallel to in_bams, with None where
        a BAM held no reads (sylph writes no sketch for empty input).
        '''
        if isinstance(in_bams, str):
            in_bams = [in_bams]
        if sample_names is None:
            sample_names = [_sample_name_for_bam(bam) for bam in in_bams]
        elif len(sample_names) != len(in_bams):
            raise ValueError(
                f'Got {len(in_bams)} input BAMs but {len(sample_names)} sample names')
        _check_sample_names_unique(sample_names, in_bams)

        util_file.mkdir_p(out_dir)
        sketches = []
        for in_bam, sample_name in zip(in_bams, sample_names):
            sketches.append(self._sketch_one_bam(
                in_bam, out_dir, sample_name, c=c, k=k, fpr=fpr,
                no_dedup=no_dedup, num_threads=num_threads))
        return sketches

    def _sketch_one_bam(self, in_bam, out_dir, sample_name, c=DEFAULT_C,
                        k=DEFAULT_K, fpr=None, no_dedup=False,
                        num_threads=None):
        if not os.path.isfile(in_bam):
            raise FileNotFoundError(in_bam)
        if samtools.SamtoolsTool().isEmpty(in_bam):
            log.warning('Input BAM %s is empty, writing no sylph sketch', in_bam)
            return None

        tmp_fastq1 = util_file.mkstempfname('.1.fastq')
        tmp_fastq2 = util_file.mkstempfname('.2.fastq')
        tmp_fastq0 = util_file.mkstempfname('.s.fastq')
        try:
            picard_tool = picard.SamToFastqTool()
            picard_opts = {
                'CLIPPING_ATTRIBUTE': picard.SamToFastqTool.illumina_clipping_attribute,
                'CLIPPING_ACTION': 'X',
            }
            picard_tool.execute(
                in_bam,
                tmp_fastq1,
                tmp_fastq2,
                outFastq0=tmp_fastq0,
                picardOptions=picard.PicardTools.dict_to_picard_opts(picard_opts),
                JVMmemory=picard_tool.jvmMemDefault,
            )

            options = {
                '-d': out_dir,
                '-S': [sample_name],
                '-c': c,
                '-k': k,
                '-t': util_misc.sanitize_thread_count(num_threads),
            }
            if fpr is not None:
                options['--fpr'] = fpr
            if no_dedup:
                options['--no-dedup'] = None

            if os.path.getsize(tmp_fastq2) < os.path.getsize(tmp_fastq0):
                log.warning('running in single-end read mode')
                options['-r'] = [tmp_fastq0]
                expected = os.path.join(out_dir, sample_name + '.sylsp')
            else:
                options['-1'] = [tmp_fastq1]
                options['-2'] = [tmp_fastq2]
                expected = os.path.join(out_dir, sample_name + '.paired.sylsp')

            self.execute('sketch', options=options)
        finally:
            for path in (tmp_fastq1, tmp_fastq2, tmp_fastq0):
                if os.path.exists(path):
                    os.unlink(path)

        if not os.path.isfile(expected):
            raise RuntimeError(
                f'sylph sketch did not produce {expected} for {in_bam}')
        return expected

    def convert_db_two_screen(self, in_db, out_db, num_threads=None):
        '''Convert a .syldb into a two-stage .syl2db with `convert-db-two-screen`.

        A two-stage database screens with a sparse first pass, which is what
        `--screen_ani` tunes. sylph's cookbook recommends keeping small viral
        genomes in a plain .syldb instead, since the screen's sparse rate is
        adjusted for them anyway.

        Returns the path of the database file written.
        '''
        if not os.path.isfile(in_db):
            raise FileNotFoundError(in_db)
        db_base = out_db[:-len('.syl2db')] if out_db.endswith('.syl2db') else out_db
        out_dir = os.path.dirname(db_base)
        if out_dir:
            util_file.mkdir_p(out_dir)

        self.execute('convert-db-two-screen', args=[in_db], options={
            '-o': db_base,
            '-t': util_misc.sanitize_thread_count(num_threads),
        })

        db_path = db_base + '.syl2db'
        if not os.path.isfile(db_path):
            raise RuntimeError(f'sylph convert-db-two-screen did not produce {db_path}')
        return db_path

    # ------------------------------------------------------- sketch metadata

    def inspect(self, paths):
        '''Return `sylph inspect` metadata for sketch files, parsed from YAML.'''
        if isinstance(paths, str):
            paths = [paths]
        out_yaml = util_file.mkstempfname('.yaml')
        try:
            self.execute('inspect', args=list(paths), options={'-o': out_yaml})
            with open(out_yaml, 'rt') as inf:
                return yaml.safe_load(inf) or []
        finally:
            if os.path.exists(out_yaml):
                os.unlink(out_yaml)

    def sketch_params(self, paths):
        '''Return [(path_or_sample, c, k)] for the given sketch files.

        A .syldb entry reports the database's own c/k; a .sylsp entry reports
        the sample sketch's c/k.

        `sylph inspect` on a database also lists every genome it holds, which
        for a large database (IMG/VR 4.1 is ~2.9M vOTUs) is far too much to
        hold in memory for the sake of two numbers. Its output is therefore
        streamed and only each entry's top-level scalars are kept; nested
        blocks such as `genome_files:` are skipped without being parsed.

        This bounds the memory, not the time: inspect still loads the whole
        database and serializes every genome in it, so a run that validates
        before profiling loads a large database twice. Callers that cannot
        afford that can skip the check (`validate_params=False`).
        '''
        if isinstance(paths, str):
            paths = [paths]

        params = []
        entry = None

        def _flush():
            if entry is not None:
                name = entry.get('database_file') or entry.get('sample_name') \
                    or entry.get('file_name')
                params.append((name, entry.get('c'), entry.get('k')))

        cmd = [TOOL_NAME, 'inspect'] + [str(p) for p in paths]
        log.debug('Calling %s: %s', TOOL_NAME, ' '.join(cmd))
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True)
        try:
            for raw_line in proc.stdout:
                line = raw_line.rstrip('\n')
                if line.startswith('- '):
                    # start of a new top-level entry
                    _flush()
                    entry = {}
                    content = line[2:]
                elif (line.startswith('  ') and not line.startswith('   ')
                        and not line.lstrip().startswith('- ')):
                    # a scalar of the current entry
                    content = line[2:]
                else:
                    # a nested block's contents (genome_files entries); skip
                    continue
                if entry is None:
                    continue
                key, sep, value = content.partition(':')
                value = value.strip()
                if not sep or not value:
                    # a nested block header such as "genome_files:"
                    continue
                try:
                    entry[key.strip()] = int(value)
                except ValueError:
                    entry[key.strip()] = value.strip('"\'')
        finally:
            proc.stdout.close()
            returncode = proc.wait()
        if returncode != 0:
            raise subprocess.CalledProcessError(returncode, cmd)
        _flush()
        return params

    def validate_sketch_params(self, db_paths, sample_paths):
        '''Fail before profiling when database and read sketches cannot be compared.

        sylph requires the genome subsampling rate to be no sparser than the
        read rate (that is, genome -c <= read -c, since a larger -c means
        sparser sampling) and the same k on both sides. It only logs an error
        and emits an empty table otherwise, which is indistinguishable from a
        clean no-hit result, so check first and fail loudly.
        '''
        db_paths = [p for p in db_paths if str(p).endswith(('.syldb', '.syl2db'))]
        sample_paths = [p for p in sample_paths if str(p).endswith('.sylsp')]
        if not db_paths or not sample_paths:
            return

        try:
            db_params = self.sketch_params(db_paths)
            sample_params = self.sketch_params(sample_paths)
        except subprocess.CalledProcessError:
            # e.g. a sketch format `sylph inspect` will not read; leave the
            # check to sylph rather than refusing to run at all
            log.warning(
                'Could not read sketch parameters from %s; skipping the '
                'database/read -c and -k check', db_paths + sample_paths)
            return

        for db_name, db_c, db_k in db_params:
            for sample_name, sample_c, sample_k in sample_params:
                if db_c is not None and sample_c is not None and db_c > sample_c:
                    raise ValueError(
                        f'Database {db_name} was sketched at -c {db_c}, sparser than '
                        f'sample {sample_name} at -c {sample_c}. sylph requires the '
                        'genome subsampling rate to be <= the read rate; re-sketch '
                        'the database at a -c no larger than the reads.'
                    )
                if db_k is not None and sample_k is not None and db_k != sample_k:
                    raise ValueError(
                        f'Database {db_name} was sketched with -k {db_k} but sample '
                        f'{sample_name} with -k {sample_k}; sylph requires the same k.'
                    )

    # --------------------------------------------------------- profile/query

    def profile(self, dbs, samples, output, **kwargs):
        '''Run `sylph profile`: abundances plus k-mer reassignment.'''
        return self._contain('profile', dbs, samples, output, **kwargs)

    def query(self, dbs, samples, output, **kwargs):
        '''Run `sylph query`: containment ANI for every hit, no reassignment.'''
        return self._contain('query', dbs, samples, output, **kwargs)

    def _contain(self, subcommand, dbs, samples, output, min_ani=None,
                 min_number_kmers=None, min_contain=None,
                 min_count_correct=None, estimate_unknown=False,
                 read_seq_id=None, estimate_read_counts=False,
                 screen_ani=None, validate_params=True, num_threads=None):
        if isinstance(dbs, str):
            dbs = [dbs]
        if isinstance(samples, str):
            samples = [samples]
        dbs = [db for db in dbs if db]
        samples = [s for s in samples if s]
        if not dbs:
            raise ValueError('At least one sylph database is required')
        for path in dbs:
            if not os.path.isfile(path):
                raise FileNotFoundError(path)

        # -u, which --estimate-read-counts implies, renames Eff_cov to True_cov
        unknown_header = estimate_unknown or estimate_read_counts

        if not samples:
            log.warning('No sample sketches to %s, writing header-only output', subcommand)
            write_header_only(output, subcommand, estimate_unknown=unknown_header)
            return output

        for path in samples:
            if str(path).endswith('.sylsp') and not os.path.isfile(path):
                raise FileNotFoundError(path)

        if validate_params:
            self.validate_sketch_params(dbs, samples)
        else:
            log.warning(
                'Skipping the database/read -c and -k check; sylph writes an empty '
                'table rather than failing when they are incompatible')

        options = {
            '-d': list(dbs),
            '-o': output,
            '-t': util_misc.sanitize_thread_count(num_threads),
        }
        if min_ani is not None:
            options['-m'] = min_ani
        if min_number_kmers is not None:
            options['-M'] = min_number_kmers
        if min_contain is not None:
            options['--min-contain'] = min_contain
        if min_count_correct is not None:
            options['--min-count-correct'] = min_count_correct
        if estimate_unknown:
            options['-u'] = None
        if read_seq_id is not None:
            options['-I'] = read_seq_id
        if estimate_read_counts:
            # implies -u in sylph
            options['--estimate-read-counts'] = None
        if screen_ani is not None:
            options['--screen-ani'] = screen_ani

        self.execute(subcommand, args=list(samples), options=options)

        if not os.path.isfile(output) or os.path.getsize(output) == 0:
            # sylph writes a header even with no hits; be defensive anyway
            write_header_only(output, subcommand, estimate_unknown=unknown_header)
        return output

    def _resolve_sample_names(self, inputs, sample_names=None):
        '''Sample names to split the combined table by, one per input.

        A pre-made .sylsp carries the sample name it was sketched with, and
        that is what sylph writes in Sample_file; nothing passed here can
        change it. So a sketch's recorded name always wins, and an explicit
        name that disagrees with it is an error rather than a split that finds
        rows for a sample nobody asked about. BAM inputs are sketched in this
        call, so their names are ours to choose.
        '''
        defaults = default_sample_names(inputs)
        resolved = list(sample_names) if sample_names else list(defaults)

        for i, path in enumerate(inputs):
            if not str(path).endswith('.sylsp'):
                continue
            try:
                params = self.sketch_params([path])
            except subprocess.CalledProcessError:
                log.warning(
                    'Could not read the sample name recorded in %s; using %s',
                    path, resolved[i])
                continue
            recorded = params[0][0] if params else None
            if not recorded:
                continue
            if sample_names and resolved[i] != recorded:
                raise ValueError(
                    f'{path} was sketched as sample {recorded!r}, which is the name '
                    f'sylph writes in its Sample_file column, but {resolved[i]!r} was '
                    'requested. A sketch cannot be renamed after the fact: drop the '
                    'name for this input, pass the recorded one, or re-run '
                    'sylph_sketch with the name you want.'
                )
            resolved[i] = recorded
        return resolved

    def profile_bams(self, dbs, in_bams, out_reports, sample_names=None,
                     read_c=DEFAULT_C, k=DEFAULT_K, fpr=None, no_dedup=False,
                     subcommand='profile', num_threads=None, **kwargs):
        '''Sketch BAMs and profile them against dbs, one report per input.

        `sylph profile` takes many sample sketches against one database in a
        single call, which amortizes database loading, so all samples are run
        together and the combined table is then split per sample.

        in_bams entries may also be pre-made .sylsp sketches, e.g. from
        sketch_reads() in an earlier workflow task.
        '''
        if isinstance(in_bams, str):
            in_bams = [in_bams]
        if isinstance(out_reports, str):
            out_reports = [out_reports]
        if len(out_reports) != len(in_bams):
            raise ValueError(
                f'Got {len(in_bams)} inputs but {len(out_reports)} output reports')
        if sample_names is not None and len(sample_names) != len(in_bams):
            raise ValueError(
                f'Got {len(in_bams)} inputs but {len(sample_names)} sample names')

        sample_names = self._resolve_sample_names(in_bams, sample_names)
        _check_sample_names_unique(sample_names, in_bams)

        for out_report in out_reports:
            out_report_dir = os.path.dirname(out_report)
            if out_report_dir:
                util_file.mkdir_p(out_report_dir)

        with util_file.tmp_dir(prefix='sylph_sketch_') as tmp_sketch_dir:
            sketches = []
            for path, sample_name in zip(in_bams, sample_names):
                if path.endswith('.sylsp'):
                    sketches.append(path)
                else:
                    sketches.append(self._sketch_one_bam(
                        path, tmp_sketch_dir, sample_name, c=read_c, k=k,
                        fpr=fpr, no_dedup=no_dedup, num_threads=num_threads))

            combined = util_file.mkstempfname('.sylph.tsv')
            try:
                self._contain(subcommand, dbs, sketches, combined,
                              num_threads=num_threads, **kwargs)
                self.split_by_sample(combined, dict(zip(sample_names, out_reports)),
                                     subcommand=subcommand)
            finally:
                if os.path.exists(combined):
                    os.unlink(combined)
        return out_reports

    # ------------------------------------------------------- parse and split

    @staticmethod
    def parse_profile(path):
        '''Parse a sylph profile/query TSV into a list of dicts.

        Validates the header: every column must be one sylph writes, and the
        key columns must be present. Accepts True_cov in place of Eff_cov,
        which is what `sylph profile -u` emits.
        '''
        known = set(SYLPH_PROFILE_HEADER) | {COVERAGE_COLUMN_UNKNOWN}
        required = {'Sample_file', 'Genome_file', 'Adjusted_ANI', 'Containment_ind'}

        with util_file.open_or_gzopen(str(path), 'rt') as inf:
            # QUOTE_NONE: a reference name may contain a double quote, and the
            # default dialect would silently strip it and change _seq_id()
            reader = csv.DictReader(inf, delimiter='\t', quoting=csv.QUOTE_NONE)
            if reader.fieldnames is None:
                raise ValueError(f'{path} is empty; expected at least a sylph header')
            unknown = [col for col in reader.fieldnames if col not in known]
            if unknown:
                raise ValueError(
                    f'{path} is not sylph output: unexpected column(s) {unknown}')
            missing = required.difference(reader.fieldnames)
            if missing:
                raise ValueError(
                    f'{path} is missing required sylph column(s) {sorted(missing)}')
            return [dict(row) for row in reader]

    @staticmethod
    def split_by_sample(combined_tsv, out_paths_by_sample, subcommand='profile'):
        '''Split one multi-sample sylph table into per-sample TSVs.

        Samples with no rows, including samples whose BAM was empty, get a
        header-only TSV rather than a zero-byte file.
        '''
        rows_by_sample = collections.defaultdict(list)
        with util_file.open_or_gzopen(str(combined_tsv), 'rt') as inf:
            header_line = inf.readline().rstrip('\n')
            header = header_line.split('\t') if header_line else _header_for(subcommand)
            sample_col = header.index('Sample_file')
            for line in inf:
                line = line.rstrip('\n')
                if not line:
                    continue
                rows_by_sample[line.split('\t')[sample_col]].append(line)

        unexpected = set(rows_by_sample).difference(out_paths_by_sample)
        if unexpected:
            raise ValueError(
                f'sylph output has rows for unexpected sample(s) {sorted(unexpected)}; '
                f'expected {sorted(out_paths_by_sample)}')

        for sample, out_path in out_paths_by_sample.items():
            with open(out_path, 'wt') as outf:
                outf.write('\t'.join(header) + '\n')
                for line in rows_by_sample.get(sample, []):
                    outf.write(line + '\n')
        return out_paths_by_sample

    @staticmethod
    def _containment(row):
        '''Return (kmers_found, kmers_total) from a Containment_ind cell.'''
        value = (row.get('Containment_ind') or '').strip()
        try:
            found, total = value.split('/')
            return int(found), int(total)
        except ValueError:
            raise ValueError(
                f'Malformed sylph Containment_ind value {value!r}; expected "found/total"')

    @staticmethod
    def _seq_id(row):
        '''Reference sequence id: the first token of Contig_name.

        With a database built with -i, Contig_name identifies the reference
        record; Genome_file names the FASTA that held it.
        '''
        contig_name = (row.get('Contig_name') or '').strip()
        if contig_name:
            return contig_name.split()[0]
        return os.path.basename(row.get('Genome_file') or '')

    @staticmethod
    def _coverage(row):
        value = row.get(COVERAGE_COLUMN)
        if value is None:
            value = row.get(COVERAGE_COLUMN_UNKNOWN)
        return value

    # --------------------------------------------------------------- kreport

    @classmethod
    def load_seqid_taxid_map(cls, path):
        '''Load a seqid<TAB>taxid map, as used by kraken2/centrifuger databases.'''
        mapping = {}
        with util_file.open_or_gzopen(str(path), 'rt') as inf:
            for line_no, line in enumerate(inf, start=1):
                line = line.strip()
                if not line or line.startswith('#'):
                    continue
                fields = line.split('\t')
                if len(fields) < 2:
                    raise ValueError(
                        f'Malformed seqid-to-taxid map at {path}:{line_no}: '
                        'expected "seqid<TAB>taxid"')
                try:
                    mapping[fields[0]] = int(fields[1])
                except ValueError:
                    raise ValueError(
                        f'Non-integer taxid at {path}:{line_no}: {fields[1]!r}')
        return mapping

    @classmethod
    def profile_to_taxa_hits(cls, profile_tsv, seqid_taxid_map):
        '''Counter of synthesized per-taxon counts from a sylph profile.

        sylph reports abundance and coverage, not read counts, so counts here
        are derived from Sequence_abundance: an actual read count only when
        the profile was produced with --estimate_read_counts, and otherwise a
        relative abundance percentage used as a stand-in weight. Each reported
        hit counts at least 1. See classify/DESIGN.md.
        '''
        mapping = cls.load_seqid_taxid_map(seqid_taxid_map) \
            if isinstance(seqid_taxid_map, str) else seqid_taxid_map
        hits = collections.Counter()
        for row in cls.parse_profile(profile_tsv):
            seq_id = cls._seq_id(row)
            tax_id = mapping.get(seq_id)
            if tax_id is None:
                log.warning(
                    'sylph hit %s is not in the seqid-to-taxid map; '
                    'counting it as unclassified', seq_id)
                tax_id = 0
            try:
                abundance = float(row.get('Sequence_abundance') or 0)
            except ValueError:
                abundance = 0.0
            hits[tax_id] += max(1, int(round(abundance)))
        return hits

    @classmethod
    def to_kreport(cls, profile_tsv, tax_dir, seqid_taxid_map, output):
        '''Convert a sylph profile to a kraken2-style hierarchical report.

        The report feeds `metagenomics.py krona --inputType kraken2` and
        `taxlevel_summary` like any other classifier's kraken-style report.
        It is not input for `report_merge`, which expects kraken's per-read
        rows (query ID and taxid in columns 2 and 3), not a report.
        '''
        hits = cls.profile_to_taxa_hits(profile_tsv, seqid_taxid_map)
        db = taxonomy.TaxonomyDb(tax_dir=tax_dir, load_nodes=True, load_names=True)

        # A taxid absent from this nodes.dmp is never visited by the DFS, but
        # would still count toward its denominator, silently deflating every
        # reported percentage. Fold those into unclassified instead.
        unknown = {tax_id for tax_id in hits
                   if tax_id not in (0, -1) and tax_id not in db.parents}
        for tax_id in unknown:
            log.warning(
                'taxid %s is not in the taxonomy at %s; counting it as unclassified',
                tax_id, tax_dir)
            hits[0] += hits.pop(tax_id)

        # Render the whole report before touching the output file, so a
        # failure part way through cannot leave a zero-byte report behind.
        lines = list(db.kraken_dfs_report(hits))
        out_dir = os.path.dirname(output)
        if out_dir:
            util_file.mkdir_p(out_dir)
        with open(output, 'wt') as outf:
            for line in lines:
                print(line, file=outf)
        return output

    # -------------------------------------------------------------- top hits

    @classmethod
    def top_hits(cls, profile_tsvs, output, min_ani=None, min_containment=None,
                 min_eff_cov=None, top_n=None, seqid_taxid_map=None,
                 tax_dir=None):
        '''Rank sylph hits into a viral-ngs candidate-reference table.

        Ranked by Adjusted_ANI then effective coverage, descending, per
        sample. The ranking and the cutoffs are provisional placeholders;
        see #1166.
        '''
        if isinstance(profile_tsvs, str):
            profile_tsvs = [profile_tsvs]

        mapping = cls.load_seqid_taxid_map(seqid_taxid_map) if seqid_taxid_map else {}
        names = {}
        if tax_dir:
            names = taxonomy.TaxonomyDb(tax_dir=tax_dir, load_names=True).names

        def _float(value):
            try:
                return float(value)
            except (TypeError, ValueError):
                return None

        rows_by_sample = collections.defaultdict(list)
        for profile_tsv in profile_tsvs:
            for row in cls.parse_profile(profile_tsv):
                found, total = cls._containment(row)
                frac = found / total if total else 0.0
                ani = _float(row.get('Adjusted_ANI'))
                cov = _float(cls._coverage(row))
                if min_ani is not None and (ani is None or ani < min_ani):
                    continue
                if min_containment is not None and frac < min_containment:
                    continue
                if min_eff_cov is not None and (cov is None or cov < min_eff_cov):
                    continue
                seq_id = cls._seq_id(row)
                tax_id = mapping.get(seq_id)
                rows_by_sample[row['Sample_file']].append({
                    'sample': row['Sample_file'],
                    'genome_file': row.get('Genome_file', ''),
                    'contig_name': row.get('Contig_name', ''),
                    'seq_id': seq_id,
                    'adjusted_ani': row.get('Adjusted_ANI', ''),
                    'naive_ani': row.get('Naive_ANI', ''),
                    'containment_kmers': found,
                    'containment_total': total,
                    'containment_frac': f'{frac:.4f}',
                    'eff_cov': cls._coverage(row) or '',
                    'taxonomic_abundance': row.get('Taxonomic_abundance', ''),
                    'sequence_abundance': row.get('Sequence_abundance', ''),
                    'taxid': '' if tax_id is None else tax_id,
                    'tax_name': names.get(tax_id, '') if tax_id is not None else '',
                    '_ani': -1.0 if ani is None else ani,
                    '_cov': -1.0 if cov is None else cov,
                })

        out_dir = os.path.dirname(output)
        if out_dir:
            util_file.mkdir_p(out_dir)
        with open(output, 'wt') as outf:
            # written by hand rather than through csv, which escapes a double
            # quote in a reference name even with QUOTE_NONE
            outf.write('\t'.join(SYLPH_TOP_HITS_HEADER) + '\n')
            for sample in sorted(rows_by_sample):
                ranked = sorted(rows_by_sample[sample],
                                key=lambda r: (r['_ani'], r['_cov']), reverse=True)
                if top_n:
                    ranked = ranked[:top_n]
                for row in ranked:
                    outf.write('\t'.join(
                        str(row[col]) for col in SYLPH_TOP_HITS_HEADER) + '\n')
        return output

    # -------------------------------------------------------------- taxonomy

    def tax_version(self):
        '''Version of the sylph-tax package, as its config file records it.'''
        try:
            result = subprocess.run([TAX_TOOL_NAME, '--version'],
                                    capture_output=True, text=True, check=True)
        except (subprocess.CalledProcessError, FileNotFoundError, OSError):
            return None
        out = (result.stdout or result.stderr).strip()
        return out.split()[-1] if out else None

    def taxprof(self, profile_tsvs, out_prefix, taxonomy_metadata,
                taxonomy_dir=None, taxonomy_config=None,
                annotate_virus_hosts=False, pavian=False):
        '''Annotate sylph profiles with taxonomy via `sylph-tax taxprof`.

        taxonomy_metadata entries are either sylph-tax identifiers for its
        pre-built databases (e.g. IMGVR_4.1) or paths to custom metadata TSVs.
        An identifier needs the metadata files that `sylph-tax download`
        fetches, which sylph-tax locates through a config file named by
        SYLPH_TAXONOMY_CONFIG. Give either:

          taxonomy_dir: the directory download wrote its metadata to. A config
              naming it is written for this run only. sylph-tax validates the
              config's `version` field against its own, so the running
              sylph-tax's version is recorded rather than a fixed one.
          taxonomy_config: an existing config.json to pass through unchanged.

        Nothing is downloaded at runtime. Custom metadata TSV paths need
        neither. Outputs are `<out_prefix><Sample_file>.sylphmpa`.
        '''
        if isinstance(profile_tsvs, str):
            profile_tsvs = [profile_tsvs]
        if isinstance(taxonomy_metadata, str):
            taxonomy_metadata = [taxonomy_metadata]
        if not taxonomy_metadata:
            raise ValueError('At least one --taxonomy_metadata value is required')
        if taxonomy_dir and taxonomy_config:
            raise ValueError(
                'Specify at most one of taxonomy_dir or taxonomy_config')

        missing_paths = [name for name in taxonomy_metadata
                         if not os.path.exists(name)
                         and (os.sep in str(name) or str(name).endswith(('.tsv', '.tsv.gz')))]
        if missing_paths:
            raise FileNotFoundError(
                f'Custom taxonomy metadata file(s) not found: {missing_paths}')

        prebuilt = [name for name in taxonomy_metadata if not os.path.exists(name)]
        if prebuilt and not (taxonomy_dir or taxonomy_config):
            raise ValueError(
                f'Taxonomy metadata {prebuilt} are sylph-tax pre-built taxonomy names, '
                'which need the metadata files that `sylph-tax download` fetches. '
                'Pass --taxonomy_dir (where they were downloaded) or --taxonomy_config '
                '(the config.json download wrote), or give paths to custom metadata '
                'TSVs instead.'
            )
        if taxonomy_dir and not os.path.isdir(taxonomy_dir):
            raise FileNotFoundError(taxonomy_dir)
        if taxonomy_config and not os.path.isfile(taxonomy_config):
            raise FileNotFoundError(taxonomy_config)

        out_dir = os.path.dirname(out_prefix)
        if out_dir:
            util_file.mkdir_p(out_dir)

        options = {
            '-t': list(taxonomy_metadata),
            '-o': out_prefix,
            '--overwrite': None,
        }
        if annotate_virus_hosts:
            options['-a'] = None
        if pavian:
            options['--pavian'] = None

        cmd = [TAX_TOOL_NAME, 'taxprof']
        cmd.extend(self._options_to_args(options))
        cmd.extend(str(p) for p in profile_tsvs)

        env = dict(os.environ)
        tmp_config = None
        try:
            if taxonomy_dir:
                tmp_config = util_file.mkstempfname('.sylph-tax-config.json')
                config = {'taxonomy_dir': os.path.abspath(taxonomy_dir)}
                version = self.tax_version()
                if not version:
                    # sylph-tax reads config['version'] unconditionally and
                    # refuses a file without it, so a config written now would
                    # fail with a message pointing at the config rather than at
                    # the tool that could not report its version
                    raise RuntimeError(
                        f'Could not determine the {TAX_TOOL_NAME} version, which its '
                        'config file must record. Check that it runs: '
                        f'`{TAX_TOOL_NAME} --version`. Alternatively pass '
                        '--taxonomy_config with a config it wrote itself.')
                config['version'] = version
                with open(tmp_config, 'wt') as outf:
                    json.dump(config, outf)
                env['SYLPH_TAXONOMY_CONFIG'] = tmp_config
            elif taxonomy_config:
                env['SYLPH_TAXONOMY_CONFIG'] = taxonomy_config

            log.debug('Calling %s: %s', TAX_TOOL_NAME, ' '.join(cmd))
            subprocess.check_call(cmd, env=env)
        finally:
            if tmp_config and os.path.exists(tmp_config):
                os.unlink(tmp_config)
        return out_prefix
