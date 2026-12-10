"""CheckV viral-contig completeness and microbial-host contamination QC."""
import logging
import os
import re
import shlex
import shutil
import subprocess

import viral_ngs.core as core
import viral_ngs.core.file as util_file
import viral_ngs.core.misc as util_misc

log = logging.getLogger(__name__)

# Headers verified from CheckV 1.1.1 / DB v1.5 output, not the README's older
# example schemas. The opt-in integration test checks them.
EMPTY_TSV_HEADERS = {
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
FASTA_OUTPUTS = ('viruses.fna', 'proviruses.fna')


class CheckV(core.Tool):

    def __init__(self, install_methods=None):
        if install_methods is None:
            install_methods = [core.PrexistingUnixCommand(shutil.which('checkv') or 'checkv')]
        super().__init__(install_methods=install_methods)

    def version(self):
        try:
            result = subprocess.run(
                [self.install_and_get_path(), '--version'],
                capture_output=True, text=True, check=True,
            )
        except (OSError, NameError, subprocess.CalledProcessError):
            return 'unknown'
        match = re.search(r'\bversion\s+(\S+)', result.stdout or result.stderr)
        return match.group(1) if match else 'unknown'

    @staticmethod
    def _has_sequences(in_fasta):
        """Validate FASTA structure and IDs, including compressed empty input."""
        identifiers = set()
        has_sequence = False
        with util_file.open_or_gzopen(in_fasta, 'rt') as handle:
            for line in handle:
                line = line.strip()
                if not line:
                    continue
                if line.startswith('>'):
                    fields = line[1:].split()
                    if not fields:
                        raise ValueError('FASTA header must have a sequence identifier')
                    identifier = fields[0]
                    if identifier in identifiers:
                        raise ValueError(f'Duplicate FASTA sequence identifier: {identifier}')
                    identifiers.add(identifier)
                elif not identifiers:
                    raise ValueError('FASTA sequence must follow a header starting with >')
                else:
                    has_sequence = True
        return has_sequence

    @staticmethod
    def _validate_database(db_path):
        required_files = (
            'genome_db/checkv_reps.dmnd', 'genome_db/checkv_reps.tsv',
            'genome_db/checkv_error.tsv', 'hmm_db/checkv_hmms.tsv',
            'hmm_db/genome_lengths.tsv',
        )
        for relative in required_files:
            if not os.path.isfile(os.path.join(db_path, relative)):
                message = f'Database component is missing: {relative} in {db_path}'
                if relative.endswith('.dmnd'):
                    message += (
                        '. Prepare the database using the same container image: '
                        'diamond makedb --in <database>/genome_db/checkv_reps.faa '
                        '--db <database>/genome_db/checkv_reps'
                    )
                raise ValueError(message)
        hmm_dir = os.path.join(db_path, 'hmm_db', 'checkv_hmms')
        hmm_files = os.listdir(hmm_dir) if os.path.isdir(hmm_dir) else []
        if not hmm_files:
            raise ValueError(f'Database HMM directory is missing or empty: {hmm_dir}')
        # CheckV uses the directory entries to construct shell commands.
        for filename in hmm_files:
            if (re.fullmatch(r'[A-Za-z0-9_-]+\.hmm', filename) is None
                    or not os.path.isfile(os.path.join(hmm_dir, filename))):
                raise ValueError(f'Database HMM directory has an unexpected entry: {filename!r}')

    @staticmethod
    def _no_genes_predicted(out_dir):
        """Whether CheckV completed gene calling, found no genes, and then failed."""
        tmp = os.path.join(out_dir, 'tmp')
        proteins = os.path.join(tmp, 'proteins.faa')
        # CheckV 1.1.1 creates tmp/hmmsearch only after gene calling finishes.
        if not (os.path.isfile(proteins) and os.path.isdir(os.path.join(tmp, 'hmmsearch'))):
            return False
        with open(proteins) as handle:
            return not any(line.startswith('>') for line in handle)

    def end_to_end(self, in_fasta, db_path, out_dir, num_threads=None,
                   trimming='default', remove_tmp=False, restart=False, quiet=False,
                   out_quality_summary=None, out_viruses_fasta=None,
                   out_proviruses_fasta=None):
        """Run CheckV with an explicit, pre-indexed database; never modify it.

        Empty input produces four header-only TSVs and two empty FASTAs without
        invoking CheckV or requiring a database index. Input in which no genes
        are predicted gets CheckV's own Not-determined rows. Previous top-level
        outputs are deleted before each run. Optional output paths are copies of
        the corresponding top-level CheckV outputs in every case.
        """
        in_fasta, db_path, out_dir = map(os.path.abspath, (in_fasta, db_path, out_dir))
        if not os.path.isfile(in_fasta):
            raise FileNotFoundError(in_fasta)
        if not os.path.isdir(db_path):
            raise ValueError(f'Database path does not exist or is not a directory: {db_path}')
        if trimming not in ('default', 'conservative', 'aggressive'):
            raise ValueError('trimming must be one of: default, conservative, aggressive')

        has_sequences = self._has_sequences(in_fasta)
        if has_sequences:
            self._validate_database(db_path)
        util_file.mkdir_p(out_dir)

        if not has_sequences:
            log.warning('Input FASTA has no sequences, skipping CheckV')
            for filename, header in EMPTY_TSV_HEADERS.items():
                with open(os.path.join(out_dir, filename), 'wt') as handle:
                    handle.write(header)
            for filename in FASTA_OUTPUTS:
                with open(os.path.join(out_dir, filename), 'wt'):
                    pass
        else:
            # Some upstream validation failures exit zero, so only outputs written
            # by this run may satisfy the checks below. Each CheckV stage rewrites
            # its output before a later stage reads it, so resuming is unaffected.
            for filename in tuple(EMPTY_TSV_HEADERS) + FASTA_OUTPUTS:
                path = os.path.join(out_dir, filename)
                if os.path.lexists(path):
                    os.unlink(path)
            # CheckV 1.1.1 interpolates paths into internal shell commands.
            # Safe aliases keep arbitrary caller paths out of those commands.
            with util_file.tmp_dir(prefix='checkv-') as working_dir:
                working_dir = os.path.realpath(working_dir)
                if shlex.quote(working_dir) != working_dir:
                    raise ValueError(
                        'CheckV requires a shell-safe temporary directory; '
                        'choose --tmp_dir without spaces or shell metacharacters'
                    )
                for alias, target in (
                        ('input.fna', in_fasta), ('database', db_path), ('output', out_dir)):
                    os.symlink(target, os.path.join(working_dir, alias))
                argv = [
                    self.install_and_get_path(), 'end_to_end', 'input.fna', 'output',
                    '-d', 'database', '-t', str(util_misc.sanitize_thread_count(num_threads)),
                ]
                if trimming != 'default':
                    argv.append(f'--{trimming}-trimming')
                if remove_tmp:
                    argv.append('--remove_tmp')
                if restart:
                    argv.append('--restart')
                if quiet:
                    argv.append('--quiet')
                log.debug('Running CheckV: %s', argv)
                try:
                    subprocess.check_call(argv, cwd=working_dir)
                except subprocess.CalledProcessError:
                    if not self._no_genes_predicted(out_dir):
                        raise
                    # CheckV 1.1.1 runs hmmsearch on the empty protein file and
                    # fails. Empty search results and checkpoints let it finish
                    # and write its own per-contig rows, as for mixed input.
                    log.warning('No genes were predicted in any input sequence; '
                                'resuming CheckV with empty gene search results')
                    tmp = os.path.join(out_dir, 'tmp')
                    for filename in ('hmmsearch.txt', 'hmmsearch_checkpoint',
                                     'diamond.tsv', 'diamond_checkpoint'):
                        with open(os.path.join(tmp, filename), 'wt'):
                            pass
                    subprocess.check_call([arg for arg in argv if arg != '--restart'], cwd=working_dir)

        for filename in tuple(EMPTY_TSV_HEADERS) + FASTA_OUTPUTS:
            if not os.path.isfile(os.path.join(out_dir, filename)):
                raise RuntimeError(f'CheckV did not produce expected output: {filename}')
        for filename, destination in (
                ('quality_summary.tsv', out_quality_summary),
                ('viruses.fna', out_viruses_fasta),
                ('proviruses.fna', out_proviruses_fasta)):
            if destination is not None:
                source = os.path.join(out_dir, filename)
                destination = os.path.abspath(destination)
                if os.path.realpath(source) != os.path.realpath(destination):
                    util_file.mkdir_p(os.path.dirname(destination))
                    shutil.copyfile(source, destination)
