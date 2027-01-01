'''geNomad viral and plasmid identification tool'''
import csv
import datetime
import hashlib
import json
import logging
import os
import os.path
import shutil
import subprocess

from viral_ngs import core
from viral_ngs.core import file
from viral_ngs.core import misc
from builtins import super

log = logging.getLogger(__name__)

# Everything below is transcribed from geNomad 1.13.0, and re-verified unchanged
# in 1.15.1 -- the column headers from
# genomad/modules/summary.py, the parameter defaults and presets from
# genomad/cli.py, and the JSON shape from genomad/utils.py::write_execution_info.
# We reproduce them so that an empty input still yields geNomad's normal output
# layout (see _write_empty_outputs). Upstream writes the headers as fixed string
# literals: neither score calibration nor --lenient-taxonomy/--full-ictv-lineage
# changes a column. Re-verify all of this whenever the genomad version pinned in
# docker/requirements/classify.txt changes.
GENOMAD_OUTPUT_CONTRACT_VERSION = '1.15.1'

GENOMAD_VIRUS_SUMMARY_HEADER = (
    'seq_name', 'length', 'topology', 'coordinates', 'n_genes', 'genetic_code',
    'virus_score', 'fdr', 'n_hallmarks', 'marker_enrichment', 'taxonomy',
)
GENOMAD_PLASMID_SUMMARY_HEADER = (
    'seq_name', 'length', 'topology', 'n_genes', 'genetic_code', 'plasmid_score',
    'fdr', 'n_hallmarks', 'marker_enrichment', 'conjugation_genes', 'amr_genes',
)
# geNomad writes the same header to the virus and plasmid gene tables.
GENOMAD_GENES_HEADER = (
    'gene', 'start', 'end', 'length', 'strand', 'gc_content', 'genetic_code',
    'rbs_motif', 'marker', 'evalue', 'bitscore', 'uscg', 'plasmid_hallmark',
    'virus_hallmark', 'taxid', 'taxname', 'annotation_conjscan', 'annotation_amr',
    'annotation_accessions', 'annotation_description',
)

# The key order here is that of parameter_dict in summary.py::main, which is what
# write_execution_info serializes. It is NOT the positional order geNomad's
# set_preset_values() uses -- there the marker-enrichment and hallmark groups are
# swapped -- which is why the presets below are keyed by name too.
GENOMAD_SUMMARY_DEFAULTS = {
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
GENOMAD_FILTER_PRESETS = {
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

# Magic bytes for the four compression formats geNomad's utils.is_compressed
# detects: gzip, bzip2, xz and zstd. It sniffs content rather than the file name,
# and so do we, because the output prefix depends on the answer. The helpers in
# core/file.py all dispatch on the file name instead, so none of them answers
# this question.
#
# Kept here rather than in core/file.py for now, because this is geNomad's list
# rather than ours: core.file.open_or_gzopen also handles lz4, which geNomad does
# not, and matching it by adding lz4 here would silently give an .lz4 input the
# wrong prefix, since geNomad would treat it as uncompressed and keep the second
# extension. If a second caller ever needs content-based detection, this is worth
# promoting to core/file.py -- just keep the format list a parameter of the
# caller's expectations, not a single shared default.
GENOMAD_COMPRESSION_MAGIC = (
    b'\x1f\x8b',                  # gzip
    b'\x42\x5a\x68',              # bzip2
    b'\xfd\x37\x7a\x58\x5a\x00\x00',  # xz
    b'\x28\xb5\x2f\xfd',          # zstd
)

class Genomad(core.Tool):

    SUMMARY_DIR_SUFFIX = '_summary'

    # Logical name -> file name suffix, within <out_dir>/<prefix>_summary/.
    SUMMARY_FILE_SUFFIXES = {
        'summary_json': '_summary.json',
        'virus_summary': '_virus_summary.tsv',
        'plasmid_summary': '_plasmid_summary.tsv',
        'virus_genes': '_virus_genes.tsv',
        'plasmid_genes': '_plasmid_genes.tsv',
        'virus_fasta': '_virus.fna',
        'plasmid_fasta': '_plasmid.fna',
        'virus_proteins': '_virus_proteins.faa',
        'plasmid_proteins': '_plasmid_proteins.faa',
    }

    def __init__(self, install_methods=None):
        if not install_methods:
            install_methods = []
            install_methods.append(core.PrexistingUnixCommand(shutil.which('genomad'), require_executability=False))
        super(Genomad, self).__init__(install_methods=install_methods)

    def version(self):
        '''Parse version from genomad --version output'''
        try:
            result = subprocess.run(['genomad', '--version'], capture_output=True, text=True, check=True)
            version_line = result.stdout.strip() or result.stderr.strip()
            # geNomad outputs "geNomad, version X.Y.Z"
            if version_line:
                parts = version_line.split()
                if len(parts) >= 1:
                    # Return the last part, stripping any trailing comma
                    return parts[-1].rstrip(',')
            return 'unknown'
        except (subprocess.CalledProcessError, FileNotFoundError, IndexError):
            return 'unknown'

    def execute(self, command, args=None, options=None):
        '''Run a genomad command.

        Args:
          command: Command to run (e.g., 'genomad').
          args: List of positional args.
          options: Dict of keyword options.
        '''
        options = options or {}
        args = args or []

        cmd = [command]
        cmd.extend(args)

        for key, value in options.items():
            if value is None:
                cmd.append(key)
            else:
                cmd.extend([key, str(value)])

        log.debug('Calling %s: %s', command, ' '.join(cmd))

        subprocess.check_call(cmd)

    def _is_fasta_empty(self, fasta_file):
        '''Check if FASTA file is empty.

        Args:
          fasta_file: Path to FASTA file.

        Returns:
          True if file is empty; False otherwise.
        '''
        file_size = os.path.getsize(fasta_file)
        if file_size == 0:
            return True

        # For small files, check content. open_or_gzopen picks its decompressor
        # from the file name, so a compressed file that does not advertise it in
        # its name arrives here as undecodable bytes; that is not an empty FASTA,
        # and geNomad, which sniffs the content, can still read it.
        if file_size <= 1024:
            try:
                with file.open_or_gzopen(fasta_file, 'rt') as f:
                    content = f.read()
            except UnicodeDecodeError:
                return False
            if content.strip() == '':
                return True

        # For files >1024 bytes, assume non-empty for performance
        return False

    @staticmethod
    def _is_compressed(path):
        '''Detect compression the way geNomad does, by magic bytes not file name.'''
        with open(path, 'rb') as inf:
            head = inf.read(8)
        return any(head.startswith(magic) for magic in GENOMAD_COMPRESSION_MAGIC)

    @classmethod
    def _output_prefix(cls, in_fasta):
        '''Reproduce the output prefix geNomad derives from an input file name.

        geNomad takes the stem of the input path, then strips one further
        extension when the file is actually compressed, so both sample.fasta
        and sample.fasta.gz yield "sample".
        '''
        prefix = os.path.splitext(os.path.basename(in_fasta))[0]
        if cls._is_compressed(in_fasta):
            prefix = prefix.rsplit('.', 1)[0]
        return prefix

    def summary_paths(self, in_fasta, out_dir):
        '''Return the paths geNomad will write for this input, by logical name.

        Args:
          in_fasta: Input FASTA file the run is based on.
          out_dir: Output directory passed to geNomad.

        Returns:
          Dict with a 'summary_dir' key plus one key per entry in
          SUMMARY_FILE_SUFFIXES. Public so callers can locate outputs without
          reimplementing geNomad's prefix rule.
        '''
        prefix = self._output_prefix(in_fasta)
        summary_dir = os.path.join(out_dir, prefix + self.SUMMARY_DIR_SUFFIX)
        paths = {'summary_dir': summary_dir}
        for key, suffix in self.SUMMARY_FILE_SUFFIXES.items():
            paths[key] = os.path.join(summary_dir, prefix + suffix)
        return paths

    @staticmethod
    def _effective_summary_parameters(filter_preset=None, **filters):
        '''Resolve the summary filter parameters geNomad would have recorded.

        Defaults, then the preset if one was given, then any explicit values.
        Comparisons are against None throughout: 0, 0.0 and negative numbers are
        all legitimate explicit settings.
        '''
        parameters = dict(GENOMAD_SUMMARY_DEFAULTS)
        if filter_preset is not None:
            parameters.update(GENOMAD_FILTER_PRESETS[filter_preset])
        for key in GENOMAD_SUMMARY_DEFAULTS:
            value = filters.get(key)
            if value is not None:
                parameters[key] = value
        return parameters

    def _write_empty_outputs(self, in_fasta, out_dir, parameters):
        '''Write geNomad's normal summary layout for an input with no sequences.

        geNomad itself cannot be run on empty input, but downstream workflows
        still declare its outputs, so we synthesize them: header-only tables,
        zero-length sequence files, and the execution-info JSON.
        '''
        paths = self.summary_paths(in_fasta, out_dir)
        file.mkdir_p(paths['summary_dir'])

        for key, header in (('virus_summary', GENOMAD_VIRUS_SUMMARY_HEADER),
                            ('plasmid_summary', GENOMAD_PLASMID_SUMMARY_HEADER),
                            ('virus_genes', GENOMAD_GENES_HEADER),
                            ('plasmid_genes', GENOMAD_GENES_HEADER)):
            with open(paths[key], 'wt') as outf:
                csv.writer(outf, delimiter='\t', lineterminator='\n').writerow(header)

        for key in ('virus_fasta', 'plasmid_fasta', 'virus_proteins', 'plasmid_proteins'):
            file.make_empty(paths[key])

        self._write_summary_json(in_fasta, paths['summary_json'], parameters)

    @staticmethod
    def _write_summary_json(in_fasta, json_path, parameters):
        '''Write the execution-info JSON in geNomad's write_execution_info shape.

        Deliberately carries no marker of its own: a consumer reading this file
        should not have to care whether geNomad or we wrote it.
        '''
        digest = hashlib.md5()
        with open(in_fasta, 'rb') as inf:
            for chunk in iter(lambda: inf.read(1024 * 1024), b''):
                digest.update(chunk)

        execution_info = {
            'module': 'summary',
            'input': os.path.basename(in_fasta),
            'input_md5': digest.hexdigest(),
            'start_time': datetime.datetime.now(datetime.timezone.utc).astimezone().isoformat(),
            'parameters': parameters,
        }
        with open(json_path, 'wt') as outf:
            outf.write(json.dumps(execution_info, indent=4) + '\n')

    def _copy_requested_outputs(self, paths, requested):
        '''Copy summary files to the caller-chosen paths they asked for.

        Args:
          paths: The summary_paths() dict for this run.
          requested: Dict of logical output name to destination path, where a
            destination of None means the caller did not ask for that file.

        Raises:
          FileNotFoundError: If a requested file was not produced.
        '''
        for key, dest in requested.items():
            if dest is None:
                continue
            src = paths[key]
            if not os.path.isfile(src):
                raise FileNotFoundError(
                    f"geNomad did not produce the expected {key} output at {src}, "
                    f"so it cannot be copied to {dest}")
            src_abs = os.path.abspath(src)
            dest_abs = os.path.abspath(dest)
            # Leave the file alone when the destination is the source. abspath
            # alone would miss a symlink, a hard link or a symlinked parent
            # directory, and copyfile raises SameFileError on all of those.
            if src_abs == dest_abs:
                continue
            if os.path.exists(dest_abs) and os.path.samefile(src_abs, dest_abs):
                continue
            dest_dir = os.path.dirname(dest_abs)
            if dest_dir:
                file.mkdir_p(dest_dir)
            shutil.copyfile(src_abs, dest_abs)

    def end_to_end(self, in_fasta, db_path, out_dir, num_threads=None,
                   cleanup=False, restart=False, filter_preset=None,
                   enable_score_calibration=False, composition=None,
                   min_score=None, max_fdr=None, min_number_genes=None,
                   max_uscg=None, splits=None,
                   disable_find_proviruses=False, disable_nn_classification=False,
                   lenient_taxonomy=False, full_ictv_lineage=False,
                   sensitivity=None, skip_integrase_identification=False,
                   skip_trna_identification=False, force_auto=False,
                   min_plasmid_marker_enrichment=None, min_virus_marker_enrichment=None,
                   min_plasmid_hallmarks=None, min_plasmid_hallmarks_short_seqs=None,
                   min_virus_hallmarks=None, min_virus_hallmarks_short_seqs=None,
                   out_virus_summary=None, out_plasmid_summary=None,
                   out_virus_genes=None, out_plasmid_genes=None,
                   out_virus_fasta=None, out_plasmid_fasta=None,
                   out_virus_proteins=None, out_plasmid_proteins=None,
                   out_summary_json=None):
        '''Run geNomad end-to-end pipeline on input FASTA.

        Args:
          in_fasta: Input FASTA file with sequences to classify.
          db_path: Path to geNomad database directory.
          out_dir: Output directory for geNomad results.
          num_threads: Number of threads to use (optional).
          cleanup: Delete intermediate files after execution.
          restart: Overwrite existing intermediate files.
          filter_preset: Summary filtering preset; one of conservative or relaxed.
          enable_score_calibration: Execute score calibration module.
          composition: Sample composition for score calibration.
          min_score: Minimum score to flag a sequence as virus or plasmid.
          max_fdr: Maximum accepted false discovery rate.
          min_number_genes: Minimum number of genes required for classification.
          max_uscg: Maximum allowed universal single copy genes.
          splits: Split data for MMseqs2 marker search to reduce memory usage.
          disable_find_proviruses: Skip the find-proviruses module.
          disable_nn_classification: Skip the neural network classification modules.
          lenient_taxonomy: Classify viruses below the family rank.
          full_ictv_lineage: Report the full ICTV lineage of each virus.
          sensitivity: MMseqs2 marker search sensitivity.
          skip_integrase_identification: Do not extend provirus boundaries using integrases.
          skip_trna_identification: Do not extend provirus boundaries using tRNAs.
          force_auto: Force automatic composition estimation regardless of sample size.
          min_plasmid_marker_enrichment: Minimum plasmid marker enrichment score.
          min_virus_marker_enrichment: Minimum virus marker enrichment score.
          min_plasmid_hallmarks: Minimum number of plasmid hallmarks.
          min_plasmid_hallmarks_short_seqs: Minimum plasmid hallmarks below 2,500 bp.
          min_virus_hallmarks: Minimum number of virus hallmarks.
          min_virus_hallmarks_short_seqs: Minimum virus hallmarks below 2,500 bp.
          out_virus_summary: Copy the virus summary table here (optional).
          out_plasmid_summary: Copy the plasmid summary table here (optional).
          out_virus_genes: Copy the virus gene table here (optional).
          out_plasmid_genes: Copy the plasmid gene table here (optional).
          out_virus_fasta: Copy the virus nucleotide FASTA here (optional).
          out_plasmid_fasta: Copy the plasmid nucleotide FASTA here (optional).
          out_virus_proteins: Copy the virus protein FASTA here (optional).
          out_plasmid_proteins: Copy the plasmid protein FASTA here (optional).
          out_summary_json: Copy the summary execution-info JSON here (optional).

        Raises:
          FileNotFoundError: If input FASTA does not exist.
          ValueError: If database path does not exist or is not a directory.
        '''
        # Validate inputs first
        if not in_fasta or not os.path.isfile(in_fasta):
            raise FileNotFoundError(in_fasta)
        if not os.path.isdir(db_path):
            raise ValueError(f"Database path does not exist or is not a directory: {db_path}")
        if filter_preset is not None:
            filter_preset = filter_preset.lower()
        if composition is not None:
            composition = composition.lower()
        self._validate_end_to_end_options(
            filter_preset=filter_preset,
            composition=composition,
            min_score=min_score,
            max_fdr=max_fdr,
            min_number_genes=min_number_genes,
            max_uscg=max_uscg,
            splits=splits,
            sensitivity=sensitivity,
            min_plasmid_marker_enrichment=min_plasmid_marker_enrichment,
            min_virus_marker_enrichment=min_virus_marker_enrichment,
            min_plasmid_hallmarks=min_plasmid_hallmarks,
            min_plasmid_hallmarks_short_seqs=min_plasmid_hallmarks_short_seqs,
            min_virus_hallmarks=min_virus_hallmarks,
            min_virus_hallmarks_short_seqs=min_virus_hallmarks_short_seqs,
        )

        # Create output directory
        file.mkdir_p(out_dir)

        # Check for empty input FASTA. geNomad cannot run on one, but downstream
        # workflows still declare its outputs, so write the layout ourselves.
        if self._is_fasta_empty(in_fasta):
            log.warning("Input FASTA is empty, skipping geNomad and writing empty outputs")
            self._write_empty_outputs(
                in_fasta,
                out_dir,
                self._effective_summary_parameters(
                    filter_preset=filter_preset,
                    min_score=min_score,
                    max_fdr=max_fdr,
                    min_number_genes=min_number_genes,
                    max_uscg=max_uscg,
                    min_plasmid_marker_enrichment=min_plasmid_marker_enrichment,
                    min_virus_marker_enrichment=min_virus_marker_enrichment,
                    min_plasmid_hallmarks=min_plasmid_hallmarks,
                    min_plasmid_hallmarks_short_seqs=min_plasmid_hallmarks_short_seqs,
                    min_virus_hallmarks=min_virus_hallmarks,
                    min_virus_hallmarks_short_seqs=min_virus_hallmarks_short_seqs,
                ),
            )
        else:
            # Build options
            opts = {}
            if num_threads is not None:
                opts['--threads'] = misc.sanitize_thread_count(num_threads)
            if cleanup:
                opts['--cleanup'] = None
            if restart:
                opts['--restart'] = None
            if filter_preset == 'conservative':
                opts['--conservative'] = None
            elif filter_preset == 'relaxed':
                opts['--relaxed'] = None
            if enable_score_calibration:
                opts['--enable-score-calibration'] = None
            if composition is not None:
                opts['--composition'] = composition
            if min_score is not None:
                opts['--min-score'] = min_score
            if max_fdr is not None:
                opts['--max-fdr'] = max_fdr
            if min_number_genes is not None:
                opts['--min-number-genes'] = min_number_genes
            if max_uscg is not None:
                opts['--max-uscg'] = max_uscg
            if splits is not None:
                opts['--splits'] = splits
            if disable_find_proviruses:
                opts['--disable-find-proviruses'] = None
            if disable_nn_classification:
                opts['--disable-nn-classification'] = None
            if lenient_taxonomy:
                opts['--lenient-taxonomy'] = None
            if full_ictv_lineage:
                opts['--full-ictv-lineage'] = None
            if sensitivity is not None:
                opts['--sensitivity'] = sensitivity
            if skip_integrase_identification:
                opts['--skip-integrase-identification'] = None
            if skip_trna_identification:
                opts['--skip-trna-identification'] = None
            if force_auto:
                opts['--force-auto'] = None
            if min_plasmid_marker_enrichment is not None:
                opts['--min-plasmid-marker-enrichment'] = min_plasmid_marker_enrichment
            if min_virus_marker_enrichment is not None:
                opts['--min-virus-marker-enrichment'] = min_virus_marker_enrichment
            if min_plasmid_hallmarks is not None:
                opts['--min-plasmid-hallmarks'] = min_plasmid_hallmarks
            if min_plasmid_hallmarks_short_seqs is not None:
                opts['--min-plasmid-hallmarks-short-seqs'] = min_plasmid_hallmarks_short_seqs
            if min_virus_hallmarks is not None:
                opts['--min-virus-hallmarks'] = min_virus_hallmarks
            if min_virus_hallmarks_short_seqs is not None:
                opts['--min-virus-hallmarks-short-seqs'] = min_virus_hallmarks_short_seqs

            # Execute geNomad with correct argument order: end-to-end INPUT OUTPUT DATABASE
            self.execute('genomad', ['end-to-end', in_fasta, out_dir, db_path], options=opts)

        # One copy step for both branches, so an empty sample and a real one
        # leave the caller exactly the same set of files.
        self._copy_requested_outputs(
            self.summary_paths(in_fasta, out_dir),
            {
                'virus_summary': out_virus_summary,
                'plasmid_summary': out_plasmid_summary,
                'virus_genes': out_virus_genes,
                'plasmid_genes': out_plasmid_genes,
                'virus_fasta': out_virus_fasta,
                'plasmid_fasta': out_plasmid_fasta,
                'virus_proteins': out_virus_proteins,
                'plasmid_proteins': out_plasmid_proteins,
                'summary_json': out_summary_json,
            },
        )

    def _validate_end_to_end_options(self, filter_preset=None, composition=None,
                                     min_score=None, max_fdr=None,
                                     min_number_genes=None, max_uscg=None,
                                     splits=None, sensitivity=None,
                                     min_plasmid_marker_enrichment=None,
                                     min_virus_marker_enrichment=None,
                                     min_plasmid_hallmarks=None,
                                     min_plasmid_hallmarks_short_seqs=None,
                                     min_virus_hallmarks=None,
                                     min_virus_hallmarks_short_seqs=None):
        valid_presets = (None, 'conservative', 'relaxed')
        if filter_preset not in valid_presets:
            raise ValueError("filter_preset must be one of: conservative, relaxed")

        # All ten summary filters geNomad itself refuses to combine with a
        # preset. Catching them here keeps the error ours rather than a geNomad
        # exit code partway through a long run.
        explicit_filters = {
            'min_score': min_score,
            'max_fdr': max_fdr,
            'min_number_genes': min_number_genes,
            'max_uscg': max_uscg,
            'min_plasmid_marker_enrichment': min_plasmid_marker_enrichment,
            'min_virus_marker_enrichment': min_virus_marker_enrichment,
            'min_plasmid_hallmarks': min_plasmid_hallmarks,
            'min_plasmid_hallmarks_short_seqs': min_plasmid_hallmarks_short_seqs,
            'min_virus_hallmarks': min_virus_hallmarks,
            'min_virus_hallmarks_short_seqs': min_virus_hallmarks_short_seqs,
        }
        if filter_preset and any(value is not None for value in explicit_filters.values()):
            raise ValueError(
                "filter_preset cannot be combined with explicit filtering options"
            )

        valid_compositions = (None, 'auto', 'metagenome', 'virome')
        if composition not in valid_compositions:
            raise ValueError("composition must be one of: auto, metagenome, virome")
        if min_score is not None and not 0 <= min_score <= 1:
            raise ValueError("min_score must be between 0 and 1")
        if max_fdr is not None and not 0 <= max_fdr <= 1:
            raise ValueError("max_fdr must be between 0 and 1")
        if min_number_genes is not None and min_number_genes < 0:
            raise ValueError("min_number_genes must be non-negative")
        if max_uscg is not None and max_uscg < 0:
            raise ValueError("max_uscg must be non-negative")
        if splits is not None and splits < 0:
            raise ValueError("splits must be non-negative")
        if sensitivity is not None and sensitivity < 0:
            raise ValueError("sensitivity must be non-negative")
        hallmark_counts = {
            'min_plasmid_hallmarks': min_plasmid_hallmarks,
            'min_plasmid_hallmarks_short_seqs': min_plasmid_hallmarks_short_seqs,
            'min_virus_hallmarks': min_virus_hallmarks,
            'min_virus_hallmarks_short_seqs': min_virus_hallmarks_short_seqs,
        }
        for name, value in hallmark_counts.items():
            if value is not None and value < 0:
                raise ValueError(f"{name} must be non-negative")
        # The marker enrichment scores are deliberately unbounded below:
        # geNomad's own --relaxed preset sets them to -100.
