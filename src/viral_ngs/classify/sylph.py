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


def _header_for(subcommand):
    return SYLPH_QUERY_HEADER if subcommand == 'query' else SYLPH_PROFILE_HEADER


def write_header_only(output, subcommand='profile'):
    '''Write a header-only sylph output TSV (the empty-result contract).'''
    with open(output, 'wt') as outf:
        outf.write('\t'.join(_header_for(subcommand)) + '\n')


def _sample_name_for_bam(in_bam):
    name = os.path.basename(in_bam)
    for suffix in ('.bam', '.cram', '.sam'):
        if name.endswith(suffix):
            return name[:-len(suffix)]
    return name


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

    def execute(self, subcommand, args=None, options=None, output=None,
                tool=TOOL_NAME):
        '''Run a sylph (or sylph-tax) subcommand.

        Args:
          subcommand: e.g. 'sketch', 'profile', 'query', 'inspect'
          args: positional arguments
          options: dict of flag -> value; None value means a bare flag, and a
              list value is passed as one flag followed by all of its values
              (sylph's multi-value flags, e.g. -g, -1, -2, -r, -S).
          output: redirect stdout to this file
        '''
        cmd = [tool, subcommand]
        cmd.extend(self._options_to_args(options))
        cmd.extend(str(a) for a in (args or []))

        log.debug('Calling %s: %s', tool, ' '.join(cmd))
        if output:
            with open(output, 'wt') as outf:
                subprocess.check_call(cmd, stdout=outf)
        else:
            subprocess.check_call(cmd)

    # ---------------------------------------------------------------- sketch

    def sketch_genomes(self, ref_fastas, out_db, c=DEFAULT_C, k=DEFAULT_K,
                       individual_records=True, min_spacing=None,
                       num_threads=None):
        '''Sketch reference FASTAs into a .syldb database.

        Args:
          ref_fastas: one path or a list of FASTA paths
          out_db: output database path; '.syldb' is appended by sylph and may
              be given or omitted here
          individual_records: sketch every FASTA record as its own genome
              (-i). This is how a multi-record viral reference FASTA must be
              sketched; sylph otherwise treats one file as one genome.

        Returns the path of the database file written.
        '''
        if isinstance(ref_fastas, str):
            ref_fastas = [ref_fastas]
        if not ref_fastas:
            raise ValueError('At least one reference FASTA is required')
        for fasta in ref_fastas:
            if not os.path.isfile(fasta):
                raise FileNotFoundError(fasta)

        db_base = out_db[:-len('.syldb')] if out_db.endswith('.syldb') else out_db
        out_dir = os.path.dirname(db_base)
        if out_dir:
            util_file.mkdir_p(out_dir)

        options = {
            '-g': list(ref_fastas),
            '-o': db_base,
            '-c': c,
            '-k': k,
            '-t': util_misc.sanitize_thread_count(num_threads),
        }
        if individual_records:
            options['-i'] = None
        if min_spacing is not None:
            options['--min-spacing'] = min_spacing

        self.execute('sketch', options=options)

        db_path = db_base + '.syldb'
        if not os.path.isfile(db_path):
            raise RuntimeError(f'sylph sketch did not produce {db_path}')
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
        '''
        params = []
        for entry in self.inspect(paths):
            name = entry.get('database_file') or entry.get('sample_name') \
                or entry.get('file_name')
            params.append((name, entry.get('c'), entry.get('k')))
        return params

    def validate_sketch_params(self, db_paths, sample_paths):
        '''Fail before profiling when database and read sketches cannot be compared.

        sylph requires the genome subsampling rate to be at least as dense as
        the read rate (genome -c >= read -c) and the same k on both sides. It
        only logs an error and emits an empty table otherwise, so check first
        and fail loudly.
        '''
        db_paths = [p for p in db_paths if str(p).endswith(('.syldb', '.syl2db'))]
        sample_paths = [p for p in sample_paths if str(p).endswith('.sylsp')]
        if not db_paths or not sample_paths:
            return

        db_params = self.sketch_params(db_paths)
        sample_params = self.sketch_params(sample_paths)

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
                 screen_ani=None, num_threads=None):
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

        if not samples:
            log.warning('No sample sketches to %s, writing header-only output', subcommand)
            write_header_only(output, subcommand)
            return output

        self.validate_sketch_params(dbs, samples)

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
            write_header_only(output, subcommand)
        return output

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
        if len(out_reports) != len(in_bams):
            raise ValueError(
                f'Got {len(in_bams)} inputs but {len(out_reports)} output reports')
        if sample_names is None:
            sample_names = [
                _sample_name_for_bam(path) if not path.endswith('.sylsp')
                else os.path.basename(path)[:-len('.sylsp')].removesuffix('.paired')
                for path in in_bams
            ]
        elif len(sample_names) != len(in_bams):
            raise ValueError(
                f'Got {len(in_bams)} inputs but {len(sample_names)} sample names')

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
            reader = csv.DictReader(inf, delimiter='\t')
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
            reader = csv.reader(inf, delimiter='\t')
            header = next(reader, None) or _header_for(subcommand)
            sample_col = header.index('Sample_file')
            for row in reader:
                if row:
                    rows_by_sample[row[sample_col]].append(row)

        unexpected = set(rows_by_sample).difference(out_paths_by_sample)
        if unexpected:
            raise ValueError(
                f'sylph output has rows for unexpected sample(s) {sorted(unexpected)}; '
                f'expected {sorted(out_paths_by_sample)}')

        for sample, out_path in out_paths_by_sample.items():
            with open(out_path, 'wt') as outf:
                writer = csv.writer(outf, delimiter='\t', lineterminator='\n')
                writer.writerow(header)
                writer.writerows(rows_by_sample.get(sample, []))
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

        The report feeds `metagenomics.py krona --inputType kraken2`,
        `report_merge` and `taxlevel_summary` like any other classifier's.
        '''
        hits = cls.profile_to_taxa_hits(profile_tsv, seqid_taxid_map)
        db = taxonomy.TaxonomyDb(tax_dir=tax_dir, load_nodes=True, load_names=True)
        with open(output, 'wt') as outf:
            for line in db.kraken_dfs_report(hits):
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

        with open(output, 'wt') as outf:
            writer = csv.DictWriter(
                outf, fieldnames=SYLPH_TOP_HITS_HEADER,
                delimiter='\t', lineterminator='\n', extrasaction='ignore')
            writer.writeheader()
            for sample in sorted(rows_by_sample):
                ranked = sorted(rows_by_sample[sample],
                                key=lambda r: (r['_ani'], r['_cov']), reverse=True)
                if top_n:
                    ranked = ranked[:top_n]
                writer.writerows(ranked)
        return output

    # -------------------------------------------------------------- taxonomy

    def taxprof(self, profile_tsvs, out_prefix, taxonomy_metadata,
                taxonomy_dir=None, annotate_virus_hosts=False, pavian=False):
        '''Annotate sylph profiles with taxonomy via `sylph-tax taxprof`.

        taxonomy_metadata entries are either sylph-tax identifiers for its
        pre-built databases (e.g. IMGVR_4.1) or paths to custom metadata TSVs.
        taxonomy_dir is the directory a `sylph-tax download` wrote; it is an
        external input here and is never downloaded at runtime. Outputs are
        written as `<out_prefix><Sample_file>.sylphmpa`.
        '''
        if isinstance(profile_tsvs, str):
            profile_tsvs = [profile_tsvs]
        if isinstance(taxonomy_metadata, str):
            taxonomy_metadata = [taxonomy_metadata]
        if not taxonomy_metadata:
            raise ValueError('At least one --taxonomy_metadata value is required')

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
        if taxonomy_dir:
            if not os.path.isdir(taxonomy_dir):
                raise FileNotFoundError(taxonomy_dir)
            config = util_file.mkstempfname('.sylph-tax-config.json')
            with open(config, 'wt') as outf:
                outf.write('{"taxonomy_dir": "%s"}' % taxonomy_dir)
            env['SYLPH_TAXONOMY_CONFIG'] = config
        else:
            config = None

        try:
            log.debug('Calling %s: %s', TAX_TOOL_NAME, ' '.join(cmd))
            subprocess.check_call(cmd, env=env)
        finally:
            if config and os.path.exists(config):
                os.unlink(config)
        return out_prefix
