# CheckV test inputs

`host_flanked.fna` is the unmodified `UHGV-0000346` record from
`test/test_sequences.fna` in the CheckV 1.1.1 source distribution:

https://pypi.org/project/checkv/1.1.1/

The source archive SHA256 is
`ed675601dafa8c6a10739c86499af7493c50d38bb491c3da87933759c1ef5f4a`.
The extracted fixture SHA256 is
`ca864ab509f3230448635d10041e830f2cdec1673d7ee9756b6d05d5f69313c2`.
CheckV's distributed ground truth calls this a 7,028-base proviral contig
with a 4,899-base viral region followed by microbial host sequence.
The accompanying upstream license is retained in `CHECKV_LICENSE`.

The opt-in integration test asserts this contig's completeness, quality tier,
and host-region values with DB v1.5 and DIAMOND 2.0.4 (96.83% completeness,
top AAI hit CheckV-027556), and requires the same results alone as in mixed
input. Under DIAMOND 2.2.x, CheckV 1.1.1 mis-groups interleaved hits and this
contig scores 96.97% alone but 98.86% in the test's mixed input. CheckV's
packaged ground truth (100.0%) reflects interleaved output, so it is not used.

`no_genes.fna` is a synthetic 150-base random sequence generated with Python's
`random.seed(1148)`. CheckV 1.1.1's pyrodigal-gv gene caller predicts no genes
in it. Alone, it makes CheckV's `end_to_end` fail in hmmsearch; mixed with
other contigs, CheckV reports it as Not-determined.

The real-database integration test also reuses the first complete RNA-virus
record from `tests/input/ebola.fasta` and the first influenza segment from
`tests/input/TestOrderAndOrient/ref.influenza.fasta`. It adds a geNomad-style
provirus suffix to the segment's ID to check identifier preservation, not
to claim that the segment is biologically a provirus.

Small structural and empty-input fixtures are generated in pytest temporary
directories. Real-database checks require a prepared CheckV DB v1.5 and are
opt-in via `VIRAL_NGS_CHECKV_DB` and pytest's `--runslow` option.
