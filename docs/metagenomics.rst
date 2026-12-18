metagenomics.py - utilities for metagenomic analyses
====================================================

Viral contig quality assessment with CheckV
-------------------------------------------

The classify and mega images include CheckV for estimating the completeness
of viral contigs, detecting terminal repeats, and identifying microbial host
regions around integrated proviruses. CheckV assumes its input is viral;
use geNomad for identification first.

For example, with prepared databases::

    metagenomics genomad contigs.fasta genomad_db genomad_results --threads 8
    metagenomics checkv \
        genomad_results/contigs_summary/contigs_virus.fna \
        checkv-db-v1.5 checkv_results \
        --outQualitySummary quality.tsv \
        --outVirusesFasta viruses.fna \
        --outProvirusesFasta proviruses.fna \
        --threads 8

The optional output arguments copy CheckV's fixed-name files to paths chosen
by the caller, so workflow tasks do not need to depend on its directory layout.
All original results remain in ``checkv_results``:

* ``quality_summary.tsv``: per-contig quality, completeness, contamination,
  and warnings. Quality tiers are Complete, High-quality, Medium-quality,
  Low-quality, and Not-determined.
* ``contamination.tsv``, ``completeness.tsv``, and ``complete_genomes.tsv``:
  detailed module results.
* ``viruses.fna``: input sequences without identified host regions. This is
  **not** a completeness or quality filter.
* ``proviruses.fna``: viral regions extracted from host-contaminated contigs.

CheckV's summary ``contig_id`` is the first whitespace-delimited FASTA header
token. It preserves geNomad's ``|provirus_<start>_<end>`` suffix, allowing a
join to geNomad's ``seq_name`` without stripping that suffix. CheckV's own
trimmed provirus FASTA names append a region number such as ``_1`` and put
coordinates in the header description; those names are not unchanged summary
IDs. If geNomad already trimmed host flanks, CheckV cannot rediscover those
flanks or use them as evidence for a complete provirus.

Empty input, including gzip-compressed empty FASTA, produces four header-only
TSVs and two zero-byte FASTAs. The optional output copies are created too.
The database directory must exist, but an empty input does not require its
index or a runnable CheckV executable. The wrapper rejects malformed FASTA
structure and duplicate sequence IDs instead of accepting an unsuccessful
upstream validation as a successful run. Stable geNomad output paths and its
own empty-output behavior are tracked separately in GitHub issue #1149.

If no genes are predicted in any input sequence, as with very short contigs,
CheckV 1.1.1 itself fails. The wrapper then resumes CheckV with empty gene
search results, so every contig gets the same Not-determined row ("no viral
genes detected") that CheckV reports for such contigs in mixed input, and the
contigs are written to ``viruses.fna``.

Database preparation and compatibility
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The database is supplied separately, not included in the image. Prepare its
DIAMOND index with the **same image used for analysis**. The wrapper validates
the prepared database and never downloads, rebuilds, or modifies it, making
read-only shared database mounts possible.

Pre-indexed database tarballs for these images will be published under
``gs://pathogen-public-dbs/checkv/``, with the DIAMOND version used for the
index in each file name. One tarball serves both ``linux/amd64`` and
``linux/arm64``: an index built on either architecture gives the same search
results. Building the index yourself takes about half a minute on one thread.

To download the current database and build its index, run inside that image::

    checkv download_database /databases

To prepare a specific archived version, also inside the analysis image::

    curl -fLO https://portal.nersc.gov/CheckV/checkv-db-v1.5.tar.gz
    tar -xzf checkv-db-v1.5.tar.gz
    diamond makedb \
        --in checkv-db-v1.5/genome_db/checkv_reps.faa \
        --db checkv-db-v1.5/genome_db/checkv_reps \
        --threads 2

Database archives from v1.2 onward do not include the DIAMOND index. An index
built by a newer DIAMOND release may not be readable by an older release;
rebuild it explicitly if the image's DIAMOND version changes. Keep database
preparation paths shell-safe because CheckV's own downloader constructs shell
commands internally.

The images pair CheckV 1.1.1 with DIAMOND 2.0.4. CheckV groups each contig's
DIAMOND hits on the assumption that they are contiguous in DIAMOND's output,
which holds for DIAMOND 2.0.x. DIAMOND 2.2.x interleaves hits from different
contigs, so CheckV then computes AAI from subsets of a contig's genes, and the
contig's completeness estimate depends on the other contigs in the same run:
one test contig scores 96.97% alone but 98.86% or 100.0% in larger inputs.
CheckV's bioconda recipe caps DIAMOND at 2.1.8
(`bioconda-recipes PR #66219 <https://github.com/bioconda/bioconda-recipes/pull/66219>`_),
which with current dependencies resolves to 2.0.4 on both supported
architectures; the images keep that cap explicit. The ``test/ground_truth``
files packaged with CheckV 1.1.1 were produced with interleaved DIAMOND output,
so results from DIAMOND 2.0.4 legitimately differ from them. Before changing
this pairing, confirm with a real database that a contig's results do not
change with the rest of the input.

The wrapper uses temporary path aliases so input, output, and database paths
may contain spaces or shell metacharacters without entering CheckV's internal
shell commands. The temporary directory itself must have a shell-safe path;
use ``--tmp_dir`` to select one if necessary. ``--removeTmp`` removes CheckV's
intermediates after success; ``--restart`` recomputes them instead of resuming.
Each run deletes any previous top-level results in the output directory before
starting CheckV, so a failed run never leaves old results looking current.
Reuse an output directory only with the same input unless restarting.

Interpretation caveats
~~~~~~~~~~~~~~~~~~~~~~

* Host-contamination detection targets **microbial** host regions around
  integrated proviruses. It does not detect eukaryotic-host contamination in
  eukaryotic-virus contigs.
* Completeness is estimated **per contig**, not across a segmented or
  multipartite genome. A complete influenza, arenavirus, or bunyavirus segment
  can receive a low completeness estimate.
* A novel virus without a reliable AAI match may receive an HMM-based
  **lower-bound** estimate or Not-determined, rather than a trustworthy point
  estimate. Absence of an estimate is not evidence of absence of a virus.
* Quality tiers describe completeness, not absence of contamination. Review
  the contamination and warnings fields separately.

In a development container with the local package installed, opt-in
real-database tests can be run with::

    VIRAL_NGS_CHECKV_DB=/databases/checkv-db-v1.5 \
        pytest --runslow tests/unit/classify/test_integration_checkv.py

These tests check real output schemas and geNomad-style identifiers using an
RNA-virus genome, an influenza segment, a host-flanked viral contig, and a
contig with no predicted genes. The host-flanked contig must give its expected
DIAMOND 2.0.4 completeness, quality tier, and host-region values, and the same
results alone as in mixed input; the no-gene contig, run alone, must match
CheckV's output for it in mixed input. They do not require the segment to
receive a Complete quality call.

Read-level containment profiling with sylph
-------------------------------------------

The classify and mega images include `sylph
<https://github.com/bluenote-1577/sylph>`_, which estimates the containment of
a reference genome's k-mer sketch in a sample's reads and corrects ANI for low
coverage. It screens reads like kraken2 or centrifuger, and doubles as a
read-level analogue of the skani reference-selection path, which needs an
assembly.

Build a database from reference FASTAs, then profile one or more BAMs::

    metagenomics sylph_build viral_refs viral_refs.fasta --c 100 --threads 8
    metagenomics sylph viral_refs.syldb \
        --inBams sample1.bam sample2.bam \
        --outReports sample1.sylph.tsv sample2.sylph.tsv \
        --sampleNames sample1 sample2 \
        --c 100 --min_ani 90 --threads 8

Each record of a multi-record reference FASTA is sketched as its own genome by
default (sylph's ``-i``); pass ``--no_individual_records`` to treat one file as
one genome. For a reference set too large to pass on one command line, list the
paths in a file and use ``--ref_list`` instead of positional arguments.

**The database subsampling rate must be no larger than the read rate**, and
``-k`` must match on both sides; the wrapper checks both and fails with a clear
message, because sylph itself only logs an error and writes an empty table.

Sample names must be unique. They name both the sketch files and the rows of
the combined profile, so two inputs whose basenames collide (``runA/s1.bam``
and ``runB/s1.bam``) are rejected rather than one silently overwriting the
other; pass distinct ``--sampleNames`` in that case.

Sketching can be split from profiling across workflow tasks. sylph names a
sketch ``<sample>.paired.sylsp`` or ``<sample>.sylsp`` depending on whether the
BAM was paired, so ask for a manifest rather than predicting the name::

    metagenomics sylph_sketch sketches/ sample1.bam --sampleNames sample1 \
        --c 100 --outSketchPaths sketches.tsv
    metagenomics sylph viral_refs.syldb \
        --inBams $(cut -f2 sketches.tsv) \
        --outReports sample1.sylph.tsv

The manifest has one ``sample<TAB>sketch_path`` line per input, with an empty
path where a BAM held no reads and sylph therefore wrote no sketch.

A sketch keeps the sample name it was made with: that name is what sylph
writes in ``Sample_file``, so ``--sampleNames`` cannot rename a ``.sylsp``
input, and a conflicting name is rejected rather than silently ignored.

The ``-c``/``-k`` compatibility check runs ``sylph inspect`` on the database,
which loads it an extra time. On a very large database pass
``--skip_param_check`` to skip it, accepting that an incompatible pair then
produces an empty table instead of an error.

``metagenomics sylph_query`` runs ``sylph query`` instead: containment ANI for
every hit, without profile's k-mer reassignment or abundance estimates. It
accepts ``--estimate_unknown`` and ``--estimate_read_counts``, but ``query``
emits no abundance columns, so those only affect its coverage estimate.

``metagenomics sylph_convert_db`` converts a ``.syldb`` into a two-stage
``.syl2db``, whose sparse first-stage screen is what ``--screen_ani`` tunes.
sylph's cookbook recommends keeping small viral genomes in a plain ``.syldb``
instead.

Downstream reporting and summaries
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``sylph_kreport`` converts a profile into a kraken2-style hierarchical report,
so sylph results flow through the shared reporting path::

    metagenomics sylph viral_refs.syldb --inBams sample1.bam \
        --outReports sample1.sylph.tsv --estimate_read_counts --read_seq_id 99.5
    metagenomics sylph_kreport sample1.sylph.tsv taxonomy/ seqid2taxid.map \
        sample1.kreport.txt
    metagenomics krona sample1.kreport.txt krona_db sample1.html --inputType kraken2

The report is also accepted by ``taxlevel_summary``, but **not** by
``report_merge``, which expects kraken's per-read rows rather than a report.
The seqid-to-taxid map is a two-column ``seqid<TAB>taxid`` file, the same
format as a kraken2 ``krakenuniq.map``, keyed on the first token of sylph's
``Contig_name``. sylph reports abundance and coverage rather than read counts,
so the report's counts are **synthesized** from ``Sequence_abundance``; they
approximate reads only when the profile was run with
``--estimate_read_counts``. See ``src/viral_ngs/classify/DESIGN.md`` for that
approximation and its caveats.

``sylph_top_hits`` ranks hits into a candidate-reference table with ANI,
containment, effective coverage and abundance, optionally annotated with
taxids and names::

    metagenomics sylph_top_hits top_hits.tsv sample1.sylph.tsv \
        --min_ani 90 --top_n 5 \
        --seqid_taxid_map seqid2taxid.map --tax_dir taxonomy/

``sylph_tax`` wraps ``sylph-tax taxprof`` for sylph's own pre-built taxonomies
(GTDB, IMG/VR 4.1), writing MetaPhlAn-style ``.sylphmpa`` files::

    sylph-tax download --download-to /databases/sylph-tax/
    metagenomics sylph_tax annotated_ sample1.sylph.tsv \
        --taxonomy_metadata IMGVR_4.1 --taxonomy_dir /databases/sylph-tax/

The metadata directory is an external input and is never downloaded at
runtime. sylph-tax finds it through a config file, which this command writes
for the run; pass ``--taxonomy_config`` instead to reuse the config that
``sylph-tax download`` already wrote. Paths to custom metadata TSVs can be
given to ``--taxonomy_metadata`` directly and need neither option.

Interpretation caveats
~~~~~~~~~~~~~~~~~~~~~~~

* **Amplicon data breaks the coverage model.** sylph assumes random shotgun
  sampling, so ``Eff_cov`` and the abundances are not trustworthy for
  tiled-amplicon protocols. Containment and ``Naive_ANI`` remain meaningful.
* **k=31 limits divergence tolerance.** Containment degrades quickly below
  roughly 90-95% ANI, so a divergent RNA virus may hit weakly or not at all.
  sylph does not replace the skani-on-contigs path.
* **Small genomes have few sketched k-mers.** A 10 kb virus at ``-c 100``
  yields on the order of 100 sketched k-mers, close to sylph's minimum. This is
  why the viral-ngs default is ``-c 100`` rather than sylph's own 200.
* Database curation, viral sensitivity floors and cutoff tuning are tracked in
  GitHub issue #1166; the defaults here are placeholders from sylph's viral
  cookbook guidance.

An empty input BAM, and a sample with no hits, both produce a header-only
profile TSV rather than a zero-byte file.

Command reference
-----------------

.. argparse::
    :module:  viral_ngs.metagenomics
    :func:    full_parser
    :prog:    metagenomics.py
