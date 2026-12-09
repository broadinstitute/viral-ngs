# Unit tests for illumina.py
# -*- coding: utf-8 -*-

__author__ = "dpark@broadinstitute.org"

import unittest
import os
import os.path
import tempfile
import argparse
import filecmp
import shutil
import io
import json
import gzip
import glob
import pytest
import pysam
import pandas as pd
import viral_ngs.core
import viral_ngs.illumina
import viral_ngs.core.samtools
import viral_ngs.core.picard
import viral_ngs.core.splitcode
from tests import TestCaseWithTmp, assert_equal_bam_reads


class TestCommandHelp(unittest.TestCase):

    def test_help_parser_for_each_command(self):
        for cmd_name, parser_fun in viral_ngs.illumina.__commands__:
            parser = parser_fun(argparse.ArgumentParser())
            helpstring = parser.format_help()


class TestSampleSheet(TestCaseWithTmp):

    def test_miseq(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        samples = viral_ngs.illumina.SampleSheet(os.path.join(inDir, 'SampleSheet-miseq-1.csv'))
        self.assertEqual(samples.num_indexes(), 2)
        self.assertEqual(len(samples.get_rows()), 20)

    def test_broad_platform(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        samples = viral_ngs.illumina.SampleSheet(os.path.join(inDir, 'SampleSheet-hiseq-1.csv'), only_lane=2)
        self.assertEqual(samples.num_indexes(), 2)
        self.assertEqual(len(samples.get_rows()), 24)
        samples = viral_ngs.illumina.SampleSheet(os.path.join(inDir, 'SampleSheet-hiseq-1.csv'), allow_non_unique=True)
        self.assertEqual(len(samples.get_rows()), 48)

    def test_walkup_submission_no_header_no_lf(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        samples = viral_ngs.illumina.SampleSheet(os.path.join(inDir, 'SampleSheet-submit-1.csv'))
        self.assertEqual(samples.num_indexes(), 2)
        self.assertEqual(len(samples.get_rows()), 24)

    def test_walkup_submission(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        samples = viral_ngs.illumina.SampleSheet(os.path.join(inDir, 'SampleSheet-submit-2.csv'))
        self.assertEqual(samples.num_indexes(), 2)
        self.assertEqual(len(samples.get_rows()), 96)

    def test_walkup_submission_no_lf(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        samples = viral_ngs.illumina.SampleSheet(os.path.join(inDir, 'SampleSheet-submit-3.csv'))
        self.assertEqual(samples.num_indexes(), 2)
        self.assertEqual(len(samples.get_rows()), 24)

    def test_tabfile(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        samples = viral_ngs.illumina.SampleSheet(os.path.join(inDir, 'SampleSheet-custom-1.txt'))
        self.assertEqual(samples.num_indexes(), 2)
        self.assertEqual(len(samples.get_rows()), 24)

    def test_dup_index_collapse_at_init(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        samples = viral_ngs.illumina.SampleSheet(
                                        os.path.join(inDir, 'SampleSheet-custom-inner-barcodes-outer-collapse.tsv'),
                                        collapse_duplicates=True,
                                        allow_non_unique = True)
        self.assertEqual(samples.num_indexes(), 2)
        self.assertEqual(samples.duplicate_rows_collapsed, True)
        self.assertEqual(len(samples.get_rows()), 4)

    def test_dup_index_collapse(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        samples = viral_ngs.illumina.SampleSheet(
                                        os.path.join(inDir, 'SampleSheet-custom-inner-barcodes-outer-collapse.tsv'),
                                        allow_non_unique = True
                                      )
        self.assertEqual(samples.num_indexes(), 2)
        self.assertEqual(samples.duplicate_rows_collapsed, False)
        self.assertEqual(samples.has_collapsible_duplicates, True)
        self.assertEqual(samples.num_samples, 96)

        samples.collapse_sample_index_duplicates()

        self.assertEqual(samples.num_indexes(), 2)
        self.assertEqual(samples.duplicate_rows_collapsed, True)
        self.assertEqual(samples.has_collapsible_duplicates, False)
        self.assertEqual(len(samples.get_rows()), 4)

        # check that unique values in grouped rows are preserved
        # and others are collapsed to the md5sum of the (joined) unique values
        collapsed_row = next((r for r in samples.get_rows() if r["sample"] == "CTGATCGT-GCGCATAT" and r["barcode_1"] == "CTGATCGT" and r["barcode_2"] == "GCGCATAT"), None)
        self.assertEqual(collapsed_row["library_id_per_sample"], "Pool_1")
        self.assertEqual(collapsed_row["barcode_3"],"2e094627_muxed")

        # check for dups in the collapsed output
        self.assertEqual(len(set((r["barcode_1"] for r in samples.get_rows()))), len(list((r["barcode_1"] for r in samples.get_rows()))))
        self.assertEqual(len(set((r["barcode_2"] for r in samples.get_rows()))), len(list((r["barcode_2"] for r in samples.get_rows()))))

        # check that the collapsed output is what we expect
        self.assertEqual(tuple(r["barcode_1"] for r in samples.get_rows()), ("CTGATCGT","ACTCTCGA","TGAGCTAG","GAGACGAT"))
        self.assertEqual(tuple(r["barcode_2"] for r in samples.get_rows()), ("GCGCATAT","CTGTACCA","GAACGGTT","ACCGGTTA"))

    def test_has_collapsible_duplicates_single_row(self):
        """A one-row sheet has nothing to collapse, and that is not an error.

        The predicate is "two or more rows share an index pair", so one row is
        always False. Guards the N==1 boundary that the 96-row fixture above
        never reaches, and that issue #1115 tripped over by reading this
        property (and an inline copy of it) as "these rows form one pool".
        """
        with tempfile.TemporaryDirectory() as sheet_dir:
            sheet = os.path.join(sheet_dir, 'SampleSheet-one-row.tsv')
            with open(sheet, 'wt') as outf:
                outf.write("sample\tbarcode_1\tbarcode_2\tbarcode_3\tlibrary_id_per_sample\n")
                outf.write("TestSampleSolo\tATCGATCG\tGCTAGCTA\tAAAAAAAA\tL1\n")

            samples = viral_ngs.illumina.SampleSheet(sheet, allow_non_unique=True)

            self.assertEqual(samples.num_samples, 1)
            self.assertEqual(samples.has_collapsible_duplicates, False)
            # and the inner demux map builds fine from it -- nothing here needs N>1
            self.assertEqual(len(samples.inner_demux_mapper()), 1)


    def test_tabfile_win_endings(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        samples = viral_ngs.illumina.SampleSheet(os.path.join(inDir, 'SampleSheet-custom-1_win-endings.txt'))
        self.assertEqual(samples.num_indexes(), 2)
        self.assertEqual(len(samples.get_rows()), 24)

    def test_gz_tabfile_win_endings(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        samples = viral_ngs.illumina.SampleSheet(os.path.join(inDir, 'SampleSheet-custom-1_win-endings.txt.gz'))
        self.assertEqual(samples.num_indexes(), 2)
        self.assertEqual(len(samples.get_rows()), 24)

    def test_tabfile_macos9_endings(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        samples = viral_ngs.illumina.SampleSheet(os.path.join(inDir, 'SampleSheet-custom-1_macos9-endings.txt'))
        self.assertEqual(samples.num_indexes(), 2)
        self.assertEqual(len(samples.get_rows()), 24)

    def test_tabfile_extras(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        samples = viral_ngs.illumina.SampleSheet(os.path.join(inDir, 'SampleSheet-custom-2.txt'))
        self.assertEqual(samples.num_indexes(), 2)
        self.assertEqual(len(samples.get_rows()), 96)

    def test_tabfile_extras_win(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        samples = viral_ngs.illumina.SampleSheet(os.path.join(inDir, 'SampleSheet-custom-2_win-endings.tsv'))
        self.assertEqual(samples.num_indexes(), 2)
        self.assertEqual(len(samples.get_rows()), 96)

    def test_blank_line_in_tabular_section(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        samples = viral_ngs.illumina.SampleSheet(os.path.join(inDir, 'SampleSheet-with-blanklines.csv'))
        self.assertEqual(samples.num_indexes(), 2)
        self.assertEqual(len(samples.get_rows()), 12)

    def test_picard_block(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        samples = viral_ngs.illumina.SampleSheet(os.path.join(inDir, 'SampleSheet-in-Broad-MiSeq-Format_with_Picard_Block.csv'))
        self.assertEqual(samples.num_indexes(), 2)
        self.assertEqual(len(samples.get_rows()), 11)

    def test_rev_comp_barcode_values(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        samples = viral_ngs.illumina.SampleSheet(os.path.join(inDir, 'SampleSheet-custom-1.txt'))
        self.assertEqual(samples.get_rows()[0]["barcode_2"], "TAGATCGC")
        samples.rev_comp_barcode_values()
        self.assertEqual(samples.get_rows()[0]["barcode_2"], "GCGATCTA")

    def test_rev_comp_barcode_value_barcode2_at_load(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        samples = viral_ngs.illumina.SampleSheet(os.path.join(inDir, 'SampleSheet-custom-1.txt'), rev_comp_barcode_2=True)
        self.assertEqual(samples.get_rows()[0]["barcode_2"], "GCGATCTA")
        self.assertTrue(samples.barcodes_revcomped_relative_to_input)
        self.assertIn("barcode_2", samples.barcodes_revcomped_column_names)
        self.assertNotIn("barcode_1", samples.barcodes_revcomped_column_names)

    def test_rev_comp_barcode_values_specified_at_load_two_columns(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        samples = viral_ngs.illumina.SampleSheet(os.path.join(inDir, 'SampleSheet-custom-1.txt'), barcode_columns_to_revcomp=["barcode_1","barcode_2"])
        self.assertEqual(samples.get_rows()[23]["barcode_1"], "TCCTCTAC")
        self.assertEqual(samples.get_rows()[23]["barcode_2"], "AGAGGATA")
        self.assertTrue(samples.barcodes_revcomped_relative_to_input)
        self.assertIn("barcode_1", samples.barcodes_revcomped_column_names)
        self.assertIn("barcode_2", samples.barcodes_revcomped_column_names)

    def test_rev_comp_barcode_values_specified_one_column(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        samples = viral_ngs.illumina.SampleSheet(os.path.join(inDir, 'SampleSheet-custom-1.txt'))
        self.assertEqual(samples.get_rows()[23]["barcode_1"], "GTAGAGGA")
        samples.rev_comp_barcode_values(barcode_columns_to_revcomp=["barcode_1"])
        self.assertEqual(samples.get_rows()[23]["barcode_1"], "TCCTCTAC")
        # barcode_2 should be unchanged
        self.assertEqual(samples.get_rows()[23]["barcode_2"], "TATCCTCT")
        self.assertIn("barcode_1", samples.barcodes_revcomped_column_names)
        self.assertNotIn("barcode_2", samples.barcodes_revcomped_column_names)

    def test_rev_comp_barcode_values_specified_two_columns(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        samples = viral_ngs.illumina.SampleSheet(os.path.join(inDir, 'SampleSheet-custom-1.txt'))
        self.assertEqual(samples.get_rows()[23]["barcode_1"], "GTAGAGGA")
        self.assertEqual(samples.get_rows()[23]["barcode_2"], "TATCCTCT")
        samples.rev_comp_barcode_values(barcode_columns_to_revcomp=["barcode_1","barcode_2"])
        self.assertEqual(samples.get_rows()[23]["barcode_1"], "TCCTCTAC")
        self.assertEqual(samples.get_rows()[23]["barcode_2"], "AGAGGATA")
        self.assertIn("barcode_1", samples.barcodes_revcomped_column_names)
        self.assertIn("barcode_2", samples.barcodes_revcomped_column_names)

    def test_rev_comp_barcode_values_undo(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        samples = viral_ngs.illumina.SampleSheet(os.path.join(inDir, 'SampleSheet-custom-1.txt'))
        self.assertEqual(samples.get_rows()[0]["barcode_2"], "TAGATCGC")
        samples.rev_comp_barcode_values()
        self.assertEqual(samples.get_rows()[0]["barcode_2"], "GCGATCTA")
        samples.rev_comp_barcode_values()
        self.assertEqual(samples.get_rows()[0]["barcode_2"], "TAGATCGC")

    def test_rev_comp_barcode_values_not_inplace(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        samples = viral_ngs.illumina.SampleSheet(os.path.join(inDir, 'SampleSheet-custom-1.txt'))
        self.assertEqual(samples.get_rows()[0]["barcode_2"], "TAGATCGC")
        samples_revcomped = samples.rev_comp_barcode_values(inplace=False)
        # the original shet should be unchanged
        self.assertEqual(samples.get_rows()[0]["barcode_2"], "TAGATCGC")
        # the returned copy should be rev-comped
        self.assertEqual(samples_revcomped.get_rows()[0]["barcode_2"], "GCGATCTA")

class TestRunInfo(TestCaseWithTmp):

    def test_miseq(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        runinfo = viral_ngs.illumina.RunInfo(os.path.join(inDir, 'RunInfo-miseq.xml'))
        self.assertEqual(runinfo.get_flowcell(), 'AEF96')
        self.assertEqual(runinfo.get_rundate_american(), '08/21/2015')
        self.assertEqual(runinfo.get_rundate_iso(), '2015-08-21')
        self.assertEqual(runinfo.get_machine(), 'M04004')
        self.assertEqual(runinfo.get_read_structure(), '101T8B8B101T')
        self.assertEqual(runinfo.num_reads(), 2)
        self.assertEqual(runinfo.get_machine_model(), "Illumina MiSeq")
        self.assertEqual(runinfo.get_flowcell_lane_count(), 1)

    def test_hiseq(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        runinfo = viral_ngs.illumina.RunInfo(os.path.join(inDir, 'RunInfo-hiseq.xml'))
        self.assertEqual(runinfo.get_flowcell(), 'HVFF2ADXX')
        self.assertEqual(runinfo.get_rundate_american(), '08/21/2015')
        self.assertEqual(runinfo.get_rundate_iso(), '2015-08-21')
        self.assertEqual(runinfo.get_machine(), 'SL-HDF')
        self.assertEqual(runinfo.get_read_structure(), '101T8B8B101T')
        self.assertEqual(runinfo.num_reads(), 2)
        self.assertEqual(runinfo.get_machine_model(), "Illumina HiSeq 2500")
        self.assertEqual(runinfo.get_flowcell_lane_count(), 2)

    def test_novaseq(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        runinfo = viral_ngs.illumina.RunInfo(os.path.join(inDir, 'RunInfo-novaseq.xml'))
        self.assertEqual(runinfo.get_flowcell(), 'HCYTJDMXX')
        self.assertEqual(runinfo.get_rundate_american(), '06/27/2018')
        self.assertEqual(runinfo.get_rundate_iso(), '2018-06-27')
        self.assertEqual(runinfo.get_machine(), 'A00198')
        self.assertEqual(runinfo.get_read_structure(), '101T8B8B101T')
        self.assertEqual(runinfo.num_reads(), 2)
        self.assertEqual(runinfo.get_machine_model(), "Illumina NovaSeq 6000")
        self.assertEqual(runinfo.get_flowcell_lane_count(), 2)

    def test_nextseq550(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        runinfo = viral_ngs.illumina.RunInfo(os.path.join(inDir, 'RunInfo-nextseq550.xml'))
        self.assertEqual(runinfo.get_flowcell(), 'HMTLKAFX2')
        self.assertEqual(runinfo.get_rundate_american(), '02/21/2021')
        self.assertEqual(runinfo.get_rundate_iso(), '2021-02-21')
        self.assertEqual(runinfo.get_machine(), 'NB552060')
        self.assertEqual(runinfo.get_read_structure(), '149T10B10B149T')
        self.assertEqual(runinfo.num_reads(), 2)
        self.assertEqual(runinfo.get_machine_model(), "NextSeq 550")
        self.assertEqual(runinfo.get_flowcell_lane_count(), 4)

    def test_novaseq_x_plus(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        runinfo = viral_ngs.illumina.RunInfo(os.path.join(inDir, 'RunInfo-novaseq-x-plus.xml'))
        self.assertEqual(runinfo.get_flowcell(), '22J5GLLT4')
        self.assertEqual(runinfo.get_rundate_american(), '12/17/2024')
        self.assertEqual(runinfo.get_rundate_iso(), '2024-12-17')
        self.assertEqual(runinfo.get_machine(), 'LH00118')
        self.assertEqual(runinfo.get_read_structure(), '151T10B10B151T')
        self.assertEqual(runinfo.num_reads(), 2)
        self.assertEqual(runinfo.get_machine_model(), "Illumina NovaSeq X Plus")
        self.assertEqual(runinfo.get_flowcell_lane_count(), 8)

    def test_nextseq_1000_2000_p1(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        runinfo = viral_ngs.illumina.RunInfo(os.path.join(inDir, 'RunInfo-nextseq-1000-2000-p1.xml'))
        self.assertEqual(runinfo.get_flowcell(), 'AAG27M7M5')
        self.assertEqual(runinfo.get_rundate_american(), '09/27/2024')
        self.assertEqual(runinfo.get_rundate_iso(), '2024-09-27')
        self.assertEqual(runinfo.get_machine(), 'VH01619')
        self.assertEqual(runinfo.get_read_structure(), '151T8B8B151T')
        self.assertEqual(runinfo.num_reads(), 2)
        self.assertEqual(runinfo.get_machine_model(), "NextSeq 1000/2000")
        self.assertEqual(runinfo.get_flowcell_lane_count(), 1)

    def test_novel_tile_count_but_known_fcid(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        runinfo = viral_ngs.illumina.RunInfo(os.path.join(inDir, 'RunInfo-novel-tile-count.xml'))
        self.assertEqual(runinfo.get_machine_model(), "Illumina MiSeq")

    def test_novel_fcid_but_known_tile_count(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        runinfo = viral_ngs.illumina.RunInfo(os.path.join(inDir, 'RunInfo-novel-fcid.xml'))
        self.assertEqual(runinfo.get_machine_model(), "Illumina MiSeq")

    def test_novel_tile_count_and_fcid(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        runinfo = viral_ngs.illumina.RunInfo(os.path.join(inDir, 'RunInfo-novel-fcid-and-tilecount.xml'))
        self.assertEqual(runinfo.get_machine_model(), "UNKNOWN")

    def test_hiseq_x_flowcell_ids(self):
        for fcid in ('HXXXXALXX', 'H7HXXCCXX'):
            machines = viral_ngs.illumina.RunInfo.get_machines_for_flowcell_id(fcid)
            self.assertEqual([m['machine'] for m in machines], ['HiSeq X Ten'])


class TestIlluminaDir(TestCaseWithTmp):

    def test_directory(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        test_in = os.path.join(inDir, 'empty_dir')
        with viral_ngs.illumina.IlluminaDirectory(test_in) as idir:
            self.assertTrue(os.path.isdir(idir.get_BCLdir()))

    def test_tarball_normal(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        with viral_ngs.illumina.IlluminaDirectory(os.path.join(inDir, 'bcl-plain.tgz')) as idir:
            self.assertTrue(os.path.isdir(idir.get_BCLdir()))
        with viral_ngs.illumina.IlluminaDirectory(os.path.join(inDir, 'bcl-plain.tar.bz2')) as idir:
            self.assertTrue(os.path.isdir(idir.get_BCLdir()))
        with viral_ngs.illumina.IlluminaDirectory(os.path.join(inDir, 'bcl-plain.tar.lz4')) as idir:
            self.assertTrue(os.path.isdir(idir.get_BCLdir()))

    def test_tarball_indented(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        with viral_ngs.illumina.IlluminaDirectory(os.path.join(inDir, 'bcl-indented.tgz')) as idir:
            self.assertTrue(os.path.isdir(idir.get_BCLdir()))

    def test_tarball_sample_sheet(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        with viral_ngs.illumina.IlluminaDirectory(os.path.join(inDir, 'bcl-samplesheet.tar.gz')) as idir:
            self.assertTrue(os.path.isdir(idir.get_BCLdir()))
            self.assertEqual(len(idir.get_SampleSheet().get_rows()), 15)
        with viral_ngs.illumina.IlluminaDirectory(os.path.join(inDir, 'bcl-both.tar.gz')) as idir:
            self.assertTrue(os.path.isdir(idir.get_BCLdir()))
            self.assertEqual(len(idir.get_SampleSheet().get_rows()), 15)

    def test_tarball_uncompressed(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        with viral_ngs.illumina.IlluminaDirectory(os.path.join(inDir, 'bcl-both-uncompressed.tar')) as idir:
            self.assertTrue(os.path.isdir(idir.get_BCLdir()))
            self.assertEqual(len(idir.get_SampleSheet().get_rows()), 15)

    def test_tarball_deep_dir_tree(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        with viral_ngs.illumina.IlluminaDirectory(os.path.join(inDir, 'bcl-both-broad_full_path.tar.gz')) as idir:
            self.assertTrue(os.path.isdir(idir.get_BCLdir()))
            self.assertEqual(len(idir.get_SampleSheet().get_rows()), 15)

    def test_zip_archive(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        with viral_ngs.illumina.IlluminaDirectory(os.path.join(inDir, 'bcl-both-2.zip')) as idir:
            self.assertTrue(os.path.isdir(idir.get_BCLdir()))
            self.assertEqual(len(idir.get_SampleSheet().get_rows()), 15)

    def test_tarball_run_info(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        with viral_ngs.illumina.IlluminaDirectory(os.path.join(inDir, 'bcl-runinfo.tar.gz')) as idir:
            self.assertTrue(os.path.isdir(idir.get_BCLdir()))
            self.assertEqual(idir.get_RunInfo().get_flowcell(), 'AHVPA')
            self.assertEqual(idir.get_RunInfo().get_machine(), 'M04004')
            self.assertEqual(idir.get_RunInfo().get_rundate_iso(), '2015-08-27')
        with viral_ngs.illumina.IlluminaDirectory(os.path.join(inDir, 'bcl-both.tar.gz')) as idir:
            self.assertTrue(os.path.isdir(idir.get_BCLdir()))
            self.assertEqual(idir.get_RunInfo().get_flowcell(), 'AHVPA')
            self.assertEqual(idir.get_RunInfo().get_read_structure(), '101T8B8B101T')

    def test_tarball_fail_missing_data(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        with viral_ngs.illumina.IlluminaDirectory(os.path.join(inDir, 'bcl-runinfo.tar.gz')) as idir:
            self.assertRaises(Exception, idir.get_SampleSheet)
        with viral_ngs.illumina.IlluminaDirectory(os.path.join(inDir, 'bcl-samplesheet.tar.gz')) as idir:
            self.assertRaises(Exception, idir.get_RunInfo)


class TestDifficultSampleNames(TestCaseWithTmp):

    def test_paired_1(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        outBam = viral_ngs.core.file.mkstempfname('.bam')
        outHeader = viral_ngs.core.file.mkstempfname('.txt')
        sampleSheet = os.path.join(inDir, 'SampleSheet.csv')
        runInfo = os.path.join(inDir, 'RunInfo.xml')
        fastq = (os.path.join(inDir, 'mebv-0-1_S5_L001_R1_001.fastq.gz'),
                 os.path.join(inDir, 'mebv-0-1_S5_L001_R2_001.fastq.gz'))
        viral_ngs.illumina.miseq_fastq_to_bam(outBam, sampleSheet, fastq[0], inFastq2=fastq[1], runInfo=runInfo)
        rgs = list(viral_ngs.core.samtools.SamtoolsTool().getReadGroups(outBam).values())
        self.assertEqual(len(rgs), 1)
        rgs = rgs[0]
        self.assertEqual(rgs.get('ID'), 'AEF96')
        self.assertEqual(rgs.get('PL'), 'illumina')
        self.assertEqual(rgs.get('PU'), 'AEF96.1.CGTACTAG-CTAAGCCT')
        self.assertEqual(rgs.get('LB'), u'GID-14-E021.ldifficult-value+for_-Sénégalsample_name0.1')
        self.assertEqual(rgs.get('SM'), u'GID-14-E021')
        self.assertEqual(rgs.get('CN'), 'M04004')
        self.assertTrue(rgs.get('DT','').startswith('2015-08-2'))

    def test_inline_commas_strings(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        samples = viral_ngs.illumina.SampleSheet(os.path.join(inDir, 'SampleSheet-inline-commas-strings.csv'))
        self.assertEqual(samples.num_indexes(), 2)
        self.assertEqual(len(samples.get_rows()), 18)

        sample_names = [r["sample"] for r in samples.get_rows()]
        names_to_validate = [
            'Zika "seedstock_1 (in K562, 5ng)',
            "Zika 'seedstock_3 (in K562, 5ng)",
            "Zika seedstock_7 (in K562, 10pg)"
        ]
        for sample_name in names_to_validate:
            assert viral_ngs.core.file.string_to_file_name(sample_name) in sample_names


class TestIlluminaBarcodeHelper(TestCaseWithTmp):
    def test_one_correction(self):
        dir_prefix = "one_correction"
        in_dir = viral_ngs.core.file.get_test_input_path(self)
        in_barcodes = os.path.join(in_dir,dir_prefix,"barcodes.txt")
        in_metrics = os.path.join(in_dir,dir_prefix,"metrics.txt")
        out_report = viral_ngs.core.file.mkstempfname('.txt')
        expected = os.path.join(in_dir,dir_prefix,"expected.txt")

        args = [in_barcodes, in_metrics, out_report]
        args = viral_ngs.illumina.parser_guess_barcodes(argparse.ArgumentParser()).parse_args(args)
        args.func_main(args)

        self.assertEqualContents(out_report, expected)

    def test_ambiguous(self):
        dir_prefix = "ambiguous"
        in_dir = viral_ngs.core.file.get_test_input_path(self)
        in_barcodes = os.path.join(in_dir,dir_prefix,"barcodes.txt")
        in_metrics = os.path.join(in_dir,dir_prefix,"metrics.txt")
        out_report = viral_ngs.core.file.mkstempfname('.txt')
        expected = os.path.join(in_dir,dir_prefix,"expected.txt")

        args = [in_barcodes, in_metrics, out_report]
        args = viral_ngs.illumina.parser_guess_barcodes(argparse.ArgumentParser()).parse_args(args)
        args.func_main(args)

        self.assertEqualContents(out_report, expected)

    def test_single_index_run(self):
        dir_prefix = "single_index"
        in_dir = viral_ngs.core.file.get_test_input_path(self)
        in_barcodes = os.path.join(in_dir,dir_prefix,"barcodes.txt")
        in_metrics = os.path.join(in_dir,dir_prefix,"metrics.txt")
        out_report = viral_ngs.core.file.mkstempfname('.txt')
        expected = os.path.join(in_dir,dir_prefix,"expected.txt")

        args = [in_barcodes, in_metrics, out_report]
        args = viral_ngs.illumina.parser_guess_barcodes(argparse.ArgumentParser()).parse_args(args)
        args.func_main(args)

        self.assertEqualContents(out_report, expected)

    def test_single_index_i5_only_run(self):
        dir_prefix = "single_index_i5_only"
        in_dir = viral_ngs.core.file.get_test_input_path(self)
        in_barcodes = os.path.join(in_dir,dir_prefix,"barcodes.txt")
        in_metrics = os.path.join(in_dir,dir_prefix,"metrics.txt")
        out_report = viral_ngs.core.file.mkstempfname('.txt')
        expected = os.path.join(in_dir,dir_prefix,"expected.txt")

        args = [in_barcodes, in_metrics, out_report]
        args = viral_ngs.illumina.parser_guess_barcodes(argparse.ArgumentParser()).parse_args(args)
        args.func_main(args)

        self.assertEqualContents(out_report, expected)

    def test_few_assigned(self):
        dir_prefix = "few_assigned"
        in_dir = viral_ngs.core.file.get_test_input_path(self)
        in_barcodes = os.path.join(in_dir,dir_prefix,"barcodes.txt")
        in_metrics = os.path.join(in_dir,dir_prefix,"metrics.txt")
        out_report = viral_ngs.core.file.mkstempfname('.txt')

        self.assertRaises(Exception, viral_ngs.illumina.main_guess_barcodes, in_barcodes, in_metrics, out_report)

class TestMiseqToBam(TestCaseWithTmp):

    def test_paired_1(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        outBam = viral_ngs.core.file.mkstempfname('.bam')
        outHeader = viral_ngs.core.file.mkstempfname('.txt')
        sampleSheet = os.path.join(inDir, 'SampleSheet.csv')
        runInfo = os.path.join(inDir, 'RunInfo.xml')
        fastq = (os.path.join(inDir, 'mebv-0-1_S5_L001_R1_001.fastq.gz'),
                 os.path.join(inDir, 'mebv-0-1_S5_L001_R2_001.fastq.gz'))
        viral_ngs.illumina.miseq_fastq_to_bam(outBam, sampleSheet, fastq[0], inFastq2=fastq[1], runInfo=runInfo)
        rgs = list(viral_ngs.core.samtools.SamtoolsTool().getReadGroups(outBam).values())
        self.assertEqual(len(rgs), 1)
        rgs = rgs[0]
        self.assertEqual(rgs.get('ID'), 'AEF96')
        self.assertEqual(rgs.get('PL'), 'illumina')
        self.assertEqual(rgs.get('PU'), 'AEF96.1.CGTACTAG-CTAAGCCT')
        self.assertEqual(rgs.get('LB'), 'mebv.0.1')
        self.assertEqual(rgs.get('SM'), 'mebv.0.1')
        self.assertEqual(rgs.get('CN'), 'M04004')
        self.assertTrue(rgs.get('DT','').startswith('2015-08-2'))

    def test_paired_2(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        outBam = viral_ngs.core.file.mkstempfname('.bam')
        outHeader = viral_ngs.core.file.mkstempfname('.txt')
        sampleSheet = os.path.join(inDir, 'SampleSheet.csv')
        runInfo = os.path.join(inDir, 'RunInfo.xml')
        fastq = (os.path.join(inDir, 'mebv-48-5_S17_L001_R1_001.fastq.gz'),
                 os.path.join(inDir, 'mebv-48-5_S17_L001_R2_001.fastq.gz'))
        viral_ngs.illumina.miseq_fastq_to_bam(outBam, sampleSheet, fastq[0], inFastq2=fastq[1], runInfo=runInfo)
        rgs = list(viral_ngs.core.samtools.SamtoolsTool().getReadGroups(outBam).values())
        self.assertEqual(len(rgs), 1)
        rgs = rgs[0]
        self.assertEqual(rgs.get('ID'), 'AEF96')
        self.assertEqual(rgs.get('PL'), 'illumina')
        self.assertEqual(rgs.get('PU'), 'AEF96.1.GGACTCCT-TATCCTCT')
        self.assertEqual(rgs.get('LB'), 'mebv.48.5')
        self.assertEqual(rgs.get('SM'), 'mebv.48.5')
        self.assertEqual(rgs.get('CN'), 'M04004')
        self.assertTrue(rgs.get('DT','').startswith('2015-08-2'))

    def test_paired_custom_seq_center(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        outBam = viral_ngs.core.file.mkstempfname('.bam')
        outHeader = viral_ngs.core.file.mkstempfname('.txt')
        sampleSheet = os.path.join(inDir, 'SampleSheet.csv')
        runInfo = os.path.join(inDir, 'RunInfo.xml')
        fastq = (os.path.join(inDir, 'mebv-48-5_S17_L001_R1_001.fastq.gz'),
                 os.path.join(inDir, 'mebv-48-5_S17_L001_R2_001.fastq.gz'))
        viral_ngs.illumina.miseq_fastq_to_bam(outBam, sampleSheet, fastq[0], inFastq2=fastq[1], runInfo=runInfo, sequencing_center='CustomSeqCenter')
        rgs = list(viral_ngs.core.samtools.SamtoolsTool().getReadGroups(outBam).values())
        self.assertEqual(len(rgs), 1)
        rgs = rgs[0]
        self.assertEqual(rgs.get('ID'), 'AEF96')
        self.assertEqual(rgs.get('PL'), 'illumina')
        self.assertEqual(rgs.get('PU'), 'AEF96.1.GGACTCCT-TATCCTCT')
        self.assertEqual(rgs.get('LB'), 'mebv.48.5')
        self.assertEqual(rgs.get('SM'), 'mebv.48.5')
        self.assertEqual(rgs.get('CN'), 'CustomSeqCenter')
        self.assertTrue(rgs.get('DT','').startswith('2015-08-2'))

    def test_fail_missing_pair(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        outBam = viral_ngs.core.file.mkstempfname('.bam')
        sampleSheet = os.path.join(inDir, 'SampleSheet.csv')
        runInfo = os.path.join(inDir, 'RunInfo.xml')
        fastq = (os.path.join(inDir, 'mebv-48-5_S17_L001_R1_001.fastq.gz'),)
        self.assertRaises(Exception, viral_ngs.illumina.miseq_fastq_to_bam, outBam, sampleSheet, fastq[0], runInfo=runInfo)

    def test_fail_backwards_pair(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        outBam = viral_ngs.core.file.mkstempfname('.bam')
        sampleSheet = os.path.join(inDir, 'SampleSheet.csv')
        runInfo = os.path.join(inDir, 'RunInfo.xml')
        fastq = (os.path.join(inDir, 'mebv-48-5_S17_L001_R2_001.fastq.gz'),
                 os.path.join(inDir, 'mebv-48-5_S17_L001_R1_001.fastq.gz'))
        self.assertRaises(Exception, viral_ngs.illumina.miseq_fastq_to_bam, outBam, sampleSheet, fastq[0], fastq2=fastq[1], runInfo=runInfo)

    def test_fail_mismatched_pair(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        outBam = viral_ngs.core.file.mkstempfname('.bam')
        sampleSheet = os.path.join(inDir, 'SampleSheet.csv')
        runInfo = os.path.join(inDir, 'RunInfo.xml')
        fastq = (os.path.join(inDir, 'mebv-48-5_S16_L001_R1_001.fastq.gz'),
                 os.path.join(inDir, 'mebv-48-5_S17_L001_R2_001.fastq.gz'))
        self.assertRaises(Exception, viral_ngs.illumina.miseq_fastq_to_bam, outBam, sampleSheet, fastq[0], fastq2=fastq[1], runInfo=runInfo)

    def test_fail_oob_index(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        outBam = viral_ngs.core.file.mkstempfname('.bam')
        sampleSheet = os.path.join(inDir, 'SampleSheet.csv')
        runInfo = os.path.join(inDir, 'RunInfo.xml')
        fastq = (os.path.join(inDir, 'mebv-48-5_S33_L001_R1_001.fastq.gz'),
                 os.path.join(inDir, 'mebv-48-5_S33_L001_R2_001.fastq.gz'))
        self.assertRaises(Exception, viral_ngs.illumina.miseq_fastq_to_bam, outBam, sampleSheet, fastq[0], fastq2=fastq[1], runInfo=runInfo)

    def test_fail_bad_format(self):
        inDir = viral_ngs.core.file.get_test_input_path(self)
        outBam = viral_ngs.core.file.mkstempfname('.bam')
        sampleSheet = os.path.join(inDir, 'SampleSheet.csv')
        runInfo = os.path.join(inDir, 'RunInfo.xml')
        fastq = (os.path.join(inDir, 'mebv-48-5_S17_L001_R1_002.fastq.gz'),
                 os.path.join(inDir, 'mebv-48-5_S17_L001_R2_002.fastq.gz'))
        self.assertRaises(Exception, viral_ngs.illumina.miseq_fastq_to_bam, outBam, sampleSheet, fastq[0], fastq2=fastq[1], runInfo=runInfo)
        fastq = (os.path.join(inDir, 'mebv-48-5_S17_L002_R1_001.fastq.gz'),
                 os.path.join(inDir, 'mebv-48-5_S17_L002_R2_001.fastq.gz'))
        self.assertRaises(Exception, viral_ngs.illumina.miseq_fastq_to_bam, outBam, sampleSheet, fastq[0], fastq2=fastq[1], runInfo=runInfo)
        fastq = (os.path.join(inDir, 'mebv-48-5_17_L001_R1_001.fastq.gz'),
                 os.path.join(inDir, 'mebv-48-5_17_L001_R2_001.fastq.gz'))
        self.assertRaises(Exception, viral_ngs.illumina.miseq_fastq_to_bam, outBam, sampleSheet, fastq[0], fastq2=fastq[1], runInfo=runInfo)


class TestBarcodeGroupForRow(unittest.TestCase):
    """Pool identity is the outer barcodes, with a missing barcode_2 read as absent.

    Callers hand rows in from dicts, from pd.read_csv(dtype=str), and from
    frames that have been through .astype(str), so an empty barcode_2 arrives
    as "", as NaN, or as the literal string "nan". All three mean single-index.
    """

    def test_dual_index(self):
        self.assertEqual(
            viral_ngs.core.splitcode.barcode_group_for_row(
                {'barcode_1': 'ATCGATCG', 'barcode_2': 'GCTAGCTA'}),
            'ATCGATCG-GCTAGCTA')

    def test_single_index_shapes_of_missing_barcode_2(self):
        """Every shape an absent barcode_2 arrives in yields the bare barcode_1."""
        for barcode_2 in ('', '   ', None, float('nan'), 'nan'):
            row = {'barcode_1': 'ATCGATCG'}
            if barcode_2 is not None:
                row['barcode_2'] = barcode_2
            self.assertEqual(
                viral_ngs.core.splitcode.barcode_group_for_row(row), 'ATCGATCG',
                f"barcode_2={barcode_2!r} should read as absent")

    def test_column_absent_entirely(self):
        self.assertEqual(
            viral_ngs.core.splitcode.barcode_group_for_row({'barcode_1': 'ATCGATCG'}),
            'ATCGATCG')

    def test_single_index_frame_from_read_csv(self):
        """The shape that actually reaches the metrics and plot code.

        Those three consumers read the LUT with pd.read_csv(dtype=str), which
        turns an empty barcode_2 cell into NaN. Before this was handled, a
        single-index run was grouped under the pool id "ATCGATCG-nan".
        """
        df = pd.read_csv(io.StringIO(
            "barcode_1,barcode_2,inline_barcode\n"
            "ATCGATCG,,AAAAAAAA\n"
            "ATCGATCG,,CCCCCCCC\n"), dtype=str)
        pools = df.apply(viral_ngs.core.splitcode.barcode_group_for_row, axis=1)
        self.assertEqual(list(pools), ['ATCGATCG', 'ATCGATCG'])

    def test_barcodes_are_stripped(self):
        self.assertEqual(
            viral_ngs.core.splitcode.barcode_group_for_row(
                {'barcode_1': ' ATCGATCG ', 'barcode_2': ' GCTAGCTA '}),
            'ATCGATCG-GCTAGCTA')


class TestSplitcodeDemuxIntegration(TestCaseWithTmp):
    """
    End-to-end integration test for splitcode_demux command.

    Tests a typical workflow:
    - Input: BAM files from outer barcode demux (one per pool)
    - Sample sheet with inner barcodes (barcode_3)
    - RunInfo.xml with run metadata
    - Output: Per-sample BAM files after inner barcode demux
    """

    def setUp(self):
        super().setUp()
        self.samtools = viral_ngs.core.samtools.SamtoolsTool()
        self.picard = viral_ngs.core.picard.FastqToSamTool()

    def create_test_bam_with_inline_barcodes(self, output_bam, barcode_reads):
        """
        Create a test BAM file with reads containing inline barcodes.

        This simulates what Picard creates from a sequencer with read structure "50T8B8B50T":
        - R1: 50bp template (first 8bp are inline barcode, remaining 42bp are actual sequence)
        - R2: 50bp template
        - The index reads (8B8B) are not included in the BAM template sequences

        Args:
            output_bam: Path to output BAM file
            barcode_reads: Dict mapping barcode -> num_reads
                          e.g., {"AAAACCCC": 10, "GGGGTTTT": 5}
        """
        r1_fastq = viral_ngs.core.file.mkstempfname('.fastq')
        r2_fastq = viral_ngs.core.file.mkstempfname('.fastq')

        with open(r1_fastq, 'w') as f1, open(r2_fastq, 'w') as f2:
            read_id = 0
            for barcode, num_reads in barcode_reads.items():
                for _ in range(num_reads):
                    # R1: 50bp total (8bp inline barcode + 42bp sequence)
                    # Picard treats all 50bp as template, doesn't know about the inline barcode
                    seq_r1 = barcode + ("ACGT" * 10) + "AC"  # 8bp + 40bp + 2bp = 50bp
                    qual_r1 = "I" * len(seq_r1)

                    # R2: 50bp template
                    seq_r2 = "TGCA" * 12 + "TG"  # 50bp
                    qual_r2 = "I" * len(seq_r2)

                    f1.write(f"@read{read_id}\n{seq_r1}\n+\n{qual_r1}\n")
                    f2.write(f"@read{read_id}\n{seq_r2}\n+\n{qual_r2}\n")
                    read_id += 1

        # Convert to BAM
        self.picard.execute(
            r1_fastq,
            r2_fastq,
            "PoolSample",
            output_bam,
            picardOptions=['LIBRARY_NAME=TestPool', 'PLATFORM=ILLUMINA']
        )

        os.unlink(r1_fastq)
        os.unlink(r2_fastq)

        return output_bam

    def create_expected_output_bam(self, output_bam, sample_name, barcode, num_reads, sample_idx=0, starting_read_id=0):
        """
        Create an expected output BAM file with reads after splitcode demux.

        After demuxing with splitcode using read structure "50T8B8B50T":
        - R1: Original 50bp read (barcode trimmed off)
        - R2: Original 50bp read (unchanged)

        Args:
            output_bam: Path to output BAM file
            sample_name: Sample name for read group
            barcode: The inline barcode (for verification, not included in output)
            num_reads: Number of reads to create
            sample_idx: Sample index (0-based) for read group name generation
            starting_read_id: Starting read ID number (for sequential read numbering)
        """
        r1_fastq = viral_ngs.core.file.mkstempfname('.fastq')
        r2_fastq = viral_ngs.core.file.mkstempfname('.fastq')

        with open(r1_fastq, 'w') as f1, open(r2_fastq, 'w') as f2:
            for i in range(num_reads):
                read_id = starting_read_id + i
                # After splitcode demux:
                # R1: The barcode is trimmed, leaving only the 42bp sequence after barcode
                # (splitcode trims the 8bp inline barcode from the start of the 50bp R1)
                seq_r1 = ("ACGT" * 10) + "AC"  # 42bp (barcode already removed)
                qual_r1 = "I" * len(seq_r1)

                # R2: Unchanged 50bp
                seq_r2 = "TGCA" * 12 + "TG"  # 50bp
                qual_r2 = "I" * len(seq_r2)

                f1.write(f"@read{read_id}\n{seq_r1}\n+\n{qual_r1}\n")
                f2.write(f"@read{read_id}\n{seq_r2}\n+\n{qual_r2}\n")

        # Convert to BAM with same read group structure as splitcode_demux output
        # Read group name format: {sequencing_center}.{lane}.{sample_idx+1}
        read_group_name = f"TEST.1.{sample_idx + 1}"
        self.picard.execute(
            r1_fastq,
            r2_fastq,
            sample_name,
            output_bam,
            picardOptions=[
                f'LIBRARY_NAME=L1',
                'PLATFORM=ILLUMINA',
                'SEQUENCING_CENTER=TEST',
                f'RUN_DATE=2025-01-01',
                f'READ_GROUP_NAME={read_group_name}',
            ]
        )

        os.unlink(r1_fastq)
        os.unlink(r2_fastq)

        return output_bam

    def test_splitcode_demux_basic(self):
        """
        Test splitcode_demux command with minimal realistic input.

        Simulates a pool with 2 samples distinguished by inner barcodes.
        Verifies that:
        - Command runs without error
        - Output BAM files are created for each sample
        - Output BAMs contain expected number of reads
        - Output BAM content matches expected (reads correctly demuxed and trimmed)
        """
        # Get test input directory
        inDir = viral_ngs.core.file.get_test_input_path(self)

        # Define expected read counts per sample
        sample1_reads = 100
        sample2_reads = 50

        # Create temporary directories
        with tempfile.TemporaryDirectory() as input_bams_dir:
            with tempfile.TemporaryDirectory() as outDir:
                with tempfile.TemporaryDirectory() as expectedDir:
                    # Create a pool BAM file with reads from 2 barcodes
                    # Pool identifier from sample sheet: ATCGATCG-GCTAGCTA.lL1.TESTFLOW.1
                    pool_bam = os.path.join(input_bams_dir, 'ATCGATCG-GCTAGCTA.lL1.TESTFLOW.1.bam')
                    self.create_test_bam_with_inline_barcodes(
                        pool_bam,
                        {
                            "AAAAAAAA": sample1_reads,  # TestSample1 barcode
                            "CCCCCCCC": sample2_reads,   # TestSample2 barcode
                        }
                    )

                    # Create expected output BAM files
                    expected_sample1_bam = os.path.join(expectedDir, 'TestSample1.lL1.TESTFLOW.1.bam')
                    expected_sample2_bam = os.path.join(expectedDir, 'TestSample2.lL1.TESTFLOW.1.bam')

                    self.create_expected_output_bam(
                        expected_sample1_bam,
                        "TestSample1",
                        "AAAAAAAA",
                        sample1_reads,
                        sample_idx=0,  # First sample in samplesheet
                        starting_read_id=0  # Reads 0-99
                    )
                    self.create_expected_output_bam(
                        expected_sample2_bam,
                        "TestSample2",
                        "CCCCCCCC",
                        sample2_reads,
                        sample_idx=1,  # Second sample in samplesheet
                        starting_read_id=sample1_reads  # Reads 100-149
                    )

                    # Run splitcode_demux
                    out_meta_by_sample = os.path.join(outDir, 'test_meta_by_sample.txt')
                    viral_ngs.illumina.splitcode_demux(
                        inDir=input_bams_dir,
                        lane="1",
                        outDir=outDir,
                        sampleSheet=os.path.join(inDir, 'SampleSheet.tsv'),
                        runinfo=os.path.join(inDir, 'RunInfo.xml'),
                        flowcell="TESTFLOW",
                        run_id="TESTFLOW.1",
                        run_date="2025-01-01",
                        read_structure="50T8B8B50T",
                        platform_name="ILLUMINA",
                        sequencing_center="TEST",
                        unmatched_name="Unmatched",
                        max_hamming_dist=1,
                        threads=1,
                        out_meta_by_sample=out_meta_by_sample
                    )

                    # Verify output files exist and have correct read counts
                    actual_sample1_bam = os.path.join(outDir, 'TestSample1.lL1.TESTFLOW.1.bam')
                    actual_sample2_bam = os.path.join(outDir, 'TestSample2.lL1.TESTFLOW.1.bam')

                    # Verify files exist
                    self.assertTrue(
                        os.path.exists(actual_sample1_bam),
                        f"Expected output BAM not found: {actual_sample1_bam}"
                    )
                    self.assertTrue(
                        os.path.exists(actual_sample2_bam),
                        f"Expected output BAM not found: {actual_sample2_bam}"
                    )

                    # Verify read counts match expected
                    actual_sample1_count = self.samtools.count(actual_sample1_bam)
                    actual_sample2_count = self.samtools.count(actual_sample2_bam)
                    expected_sample1_count = self.samtools.count(expected_sample1_bam)
                    expected_sample2_count = self.samtools.count(expected_sample2_bam)

                    self.assertEqual(
                        actual_sample1_count,
                        expected_sample1_count,
                        f"TestSample1 read count mismatch: got {actual_sample1_count}, expected {expected_sample1_count}"
                    )
                    self.assertEqual(
                        actual_sample2_count,
                        expected_sample2_count,
                        f"TestSample2 read count mismatch: got {actual_sample2_count}, expected {expected_sample2_count}"
                    )

                    # Verify BAM content matches expected
                    assert_equal_bam_reads(self, actual_sample1_bam, expected_sample1_bam)
                    assert_equal_bam_reads(self, actual_sample2_bam, expected_sample2_bam)

    def test_splitcode_demux_singleton_pools(self):
        """
        Test splitcode_demux on a samplesheet where every pool holds one sample.

        Regression test for GitHub issue #1115. The collapsibility check asks
        whether any outer-barcode pair is duplicated; when each pool carries a
        single library nothing is, so inner_demux_barcode_map_df was left None
        and then dereferenced -- an AttributeError, not a clean diagnostic.

        This is the shape of the samplesheet that failed in production: 7 rows,
        each with distinct outer barcodes.

        The pool BAM names are derived rather than written out: a pool of one
        never collapses, so the outer demux names its BAM after the *sample*
        ("TestSampleA.lL1.TESTFLOW.1.bam"), not after the barcode group. This
        test originally hard-coded barcode-group names, which no demux would
        produce, so it passed without exercising that lookup at all.
        """
        inDir = viral_ngs.core.file.get_test_input_path(self)
        samplesheet = os.path.join(inDir, 'SampleSheet-singleton-pools.tsv')
        pool_bams = self._pool_bam_names(samplesheet, "TESTFLOW.1")

        sample_a_pairs = 100
        sample_b_pairs = 50

        with tempfile.TemporaryDirectory() as input_bams_dir:
            with tempfile.TemporaryDirectory() as outDir:
                # One pool BAM per singleton pool
                self.create_test_bam_with_inline_barcodes(
                    os.path.join(input_bams_dir, pool_bams['ATCGATCG-GCTAGCTA']),
                    {"AAAAAAAA": sample_a_pairs},
                )
                self.create_test_bam_with_inline_barcodes(
                    os.path.join(input_bams_dir, pool_bams['CTGATCGT-TAGATCGC']),
                    {"CCCCCCCC": sample_b_pairs},
                )

                viral_ngs.illumina.splitcode_demux(
                    inDir=input_bams_dir,
                    lane="1",
                    outDir=outDir,
                    sampleSheet=samplesheet,
                    runinfo=os.path.join(inDir, 'RunInfo.xml'),
                    flowcell="TESTFLOW",
                    run_id="TESTFLOW.1",
                    run_date="2025-01-01",
                    read_structure="50T8B8B50T",
                    platform_name="ILLUMINA",
                    sequencing_center="TEST",
                    unmatched_name="Unmatched",
                    max_hamming_dist=1,
                    threads=1,
                )

                for sample, expected_pairs in (('TestSampleA', sample_a_pairs),
                                               ('TestSampleB', sample_b_pairs)):
                    bam = os.path.join(outDir, f'{sample}.lL1.TESTFLOW.1.bam')
                    self.assertTrue(os.path.exists(bam),
                                    f"Expected output BAM not found: {bam}; "
                                    f"got {sorted(os.listdir(outDir))}")
                    # samtools.count() reports records (R1+R2); the helper above
                    # takes pairs
                    self.assertEqual(self.samtools.count(bam) // 2, expected_pairs,
                                     f"{sample} read pair count mismatch")


    def test_splitcode_demux_mixed_collapsed_and_singleton_pools(self):
        """Demux a sheet where one pool collapsed and another did not.

        Scenario unsupported before this fix, and the realistic shape for this
        entry point: splitcode_demux only runs when *something* collapsed, so a
        run routinely carries both kinds of pool at once. The two are named by
        different rules --

            pool of 3 (collapses)  ATCGATCG-GCTAGCTA.l1_2_muxed.TESTFLOW.1.bam
            pool of 1 (singleton)  TestSampleC.l1.TESTFLOW.1.bam

        -- so no single filename pattern finds both. Globbing the barcode group
        locates the collapsed pool but never the singleton one, and the
        muxed_run pattern it replaced found neither, so either way the run dies
        with FileNotFoundError on the singleton rows.
        """
        inDir = viral_ngs.core.file.get_test_input_path(self)
        samplesheet = os.path.join(inDir, 'SampleSheet-mixed-pools.tsv')
        pool_bams = self._pool_bam_names(samplesheet, "TESTFLOW.1")

        # the collapsed pool is named after its barcodes, the singleton after its sample
        self.assertIn('_muxed', pool_bams['ATCGATCG-GCTAGCTA'])
        self.assertTrue(pool_bams['CTGATCGT-TAGATCGC'].startswith('TestSampleC.'),
                        f"expected a sample-named singleton pool BAM, got {pool_bams['CTGATCGT-TAGATCGC']}")

        with tempfile.TemporaryDirectory() as input_bams_dir:
            with tempfile.TemporaryDirectory() as outDir:
                self.create_test_bam_with_inline_barcodes(
                    os.path.join(input_bams_dir, pool_bams['ATCGATCG-GCTAGCTA']),
                    {"AAAAAAAA": 100, "CCCCCCCC": 75},
                )
                self.create_test_bam_with_inline_barcodes(
                    os.path.join(input_bams_dir, pool_bams['CTGATCGT-TAGATCGC']),
                    {"GGGGTTTT": 50},
                )

                viral_ngs.illumina.splitcode_demux(
                    inDir=input_bams_dir,
                    lane="1",
                    outDir=outDir,
                    sampleSheet=samplesheet,
                    runinfo=os.path.join(inDir, 'RunInfo.xml'),
                    flowcell="TESTFLOW",
                    run_id="TESTFLOW.1",
                    run_date="2025-01-01",
                    read_structure="50T8B8B50T",
                    platform_name="ILLUMINA",
                    sequencing_center="TEST",
                    unmatched_name="Unmatched",
                    max_hamming_dist=1,
                    threads=1,
                )

                for run_id, expected_pairs in (('TestSampleA.l1', 100),
                                               ('TestSampleA.l2', 75),
                                               ('TestSampleC.l1', 50)):
                    bam = os.path.join(outDir, f'{run_id}.TESTFLOW.1.bam')
                    self.assertTrue(os.path.exists(bam),
                                    f"Expected output BAM not found: {bam}; "
                                    f"got {sorted(os.listdir(outDir))}")
                    self.assertEqual(self.samtools.count(bam) // 2, expected_pairs,
                                     f"{run_id} read pair count mismatch")

    # ------------------------------------------------------------------
    # Pools holding more than one library_id_per_sample (issue #1117)
    #
    # A pool is its outer barcode pair. library_id_per_sample is per-sample --
    # "independent libraries from the same original sample" -- so two preps of
    # one sample legitimately share a pool. The outer Picard demux collapses
    # such a pool into ONE BAM whose name folds the differing library ids
    # together (ATCGATCG-GCTAGCTA.l1_2_muxed.TESTFLOW.1.bam), while this
    # function rebuilds the name per row from that row's own library id.
    # ------------------------------------------------------------------

    def _pool_bam_names(self, samplesheet, run_id):
        """Map each pool (outer barcodes) to the BAM basename the OUTER demux writes.

        Derived rather than hard-coded, because the naming rule is not uniform:
        the outer demux names every pool after row["run"] of the *collapsed*
        samplesheet, and a pool that collapsed is named after its barcode group
        with the differing columns folded together
        ("ATCGATCG-GCTAGCTA.l1_2_muxed.RUNID.bam"), while a pool that never
        collapsed -- a single sample on its own barcode pair -- keeps that
        sample's own name ("TestSampleC.l1.RUNID.bam"). Reproducing the collapse
        here keeps the fixtures honest and documents that the two are coupled.
        """
        samples = viral_ngs.illumina.SampleSheet(
            samplesheet, allow_non_unique=True, append_run_id=run_id)
        return dict(
            (viral_ngs.core.splitcode.barcode_group_for_row(row), row["run"] + ".bam")
            for row in samples.collapse_sample_index_duplicates(overwrite_instance_data=False))

    def test_splitcode_demux_pool_with_mixed_library_ids(self):
        """Demux a pool that holds two library preps of the same sample.

        Scenario unsupported before this fix: SampleSheet-multilib.tsv puts
        TestSampleA library 1, TestSampleA library 2 and TestSampleB library 1
        on one outer barcode pair. Because the library ids differ, the outer
        demux collapses them and names the single pool BAM
        "ATCGATCG-GCTAGCTA.l1_2_muxed.TESTFLOW.1.bam". splitcode_demux rebuilt
        that name per row as "...l1.TESTFLOW.1" / "...l2.TESTFLOW.1" and
        globbed for it; the run id sits after the library id, so the glob's
        trailing wildcard cannot absorb the "_2_muxed" in the middle and no
        row matched. The task died with FileNotFoundError before demuxing a
        single read -- every sample in the pool lost, not just the odd one.
        """
        inDir = viral_ngs.core.file.get_test_input_path(self)
        samplesheet = os.path.join(inDir, 'SampleSheet-multilib.tsv')
        expected = (('TestSampleA.l1', 'AAAAAAAA', 100),
                    ('TestSampleA.l2', 'CCCCCCCC', 75),
                    ('TestSampleB.l1', 'GGGGTTTT', 50))

        with tempfile.TemporaryDirectory() as input_bams_dir:
            with tempfile.TemporaryDirectory() as outDir:
                pool_bam = self._pool_bam_names(samplesheet, "TESTFLOW.1")['ATCGATCG-GCTAGCTA']
                self.create_test_bam_with_inline_barcodes(
                    os.path.join(input_bams_dir, pool_bam),
                    dict((barcode, pairs) for _run, barcode, pairs in expected),
                )

                viral_ngs.illumina.splitcode_demux(
                    inDir=input_bams_dir,
                    lane="1",
                    outDir=outDir,
                    sampleSheet=samplesheet,
                    runinfo=os.path.join(inDir, 'RunInfo.xml'),
                    flowcell="TESTFLOW",
                    run_id="TESTFLOW.1",
                    run_date="2025-01-01",
                    read_structure="50T8B8B50T",
                    platform_name="ILLUMINA",
                    sequencing_center="TEST",
                    unmatched_name="Unmatched",
                    max_hamming_dist=1,
                    threads=1,
                )

                for run_id, _barcode, expected_pairs in expected:
                    bam = os.path.join(outDir, f'{run_id}.TESTFLOW.1.bam')
                    self.assertTrue(os.path.exists(bam),
                                    f"Expected output BAM not found: {bam}; "
                                    f"got {sorted(os.listdir(outDir))}")
                    self.assertEqual(self.samtools.count(bam) // 2, expected_pairs,
                                     f"{run_id} read pair count mismatch")

    def test_splitcode_demux_runs_once_per_pool(self):
        """One physical pool must be demultiplexed exactly once.

        Scenario unsupported before this fix: the pool dictionaries were keyed
        by the per-row name "{bc1}-{bc2}.l{library_id}.{run_id}", so a pool
        whose samples carry two library ids looked like two pools sharing one
        BAM. splitcode would then be invoked twice over the same input, each
        pass given only the inline barcodes of its own library id and quietly
        writing the other library's reads out as unassigned. Nothing raised,
        so the only visible trace was one splitcode summary JSON per phantom
        pool -- which is what this test counts.
        """
        inDir = viral_ngs.core.file.get_test_input_path(self)
        samplesheet = os.path.join(inDir, 'SampleSheet-multilib.tsv')

        with tempfile.TemporaryDirectory() as input_bams_dir:
            with tempfile.TemporaryDirectory() as outDir:
                pool_bam = self._pool_bam_names(samplesheet, "TESTFLOW.1")['ATCGATCG-GCTAGCTA']
                self.create_test_bam_with_inline_barcodes(
                    os.path.join(input_bams_dir, pool_bam),
                    {"AAAAAAAA": 100, "CCCCCCCC": 75, "GGGGTTTT": 50},
                )

                viral_ngs.illumina.splitcode_demux(
                    inDir=input_bams_dir,
                    lane="1",
                    outDir=outDir,
                    sampleSheet=samplesheet,
                    runinfo=os.path.join(inDir, 'RunInfo.xml'),
                    flowcell="TESTFLOW",
                    run_id="TESTFLOW.1",
                    run_date="2025-01-01",
                    read_structure="50T8B8B50T",
                    platform_name="ILLUMINA",
                    sequencing_center="TEST",
                    unmatched_name="Unmatched",
                    max_hamming_dist=1,
                    threads=1,
                )

                summaries = sorted(os.path.basename(p)
                                   for p in glob.glob(os.path.join(outDir, '*_summary.json')))
                self.assertEqual(len(summaries), 1,
                                 f"one pool should produce one splitcode run; got {summaries}")

    def test_splitcode_demux_metrics_group_by_pool(self):
        """Metrics must report a mixed-library pool as one pool.

        Scenario unsupported before this fix: the metrics and plots identify a
        pool by library_id rather than by its barcodes, so the pool above was
        reported as two pools -- one per library id -- each with a denominator
        covering only part of the pool's reads, giving per-barcode percentages
        that do not add up over the real pool.
        """
        inDir = viral_ngs.core.file.get_test_input_path(self)
        samplesheet = os.path.join(inDir, 'SampleSheet-multilib.tsv')

        with tempfile.TemporaryDirectory() as input_bams_dir:
            with tempfile.TemporaryDirectory() as outDir:
                pool_bam = self._pool_bam_names(samplesheet, "TESTFLOW.1")['ATCGATCG-GCTAGCTA']
                self.create_test_bam_with_inline_barcodes(
                    os.path.join(input_bams_dir, pool_bam),
                    {"AAAAAAAA": 100, "CCCCCCCC": 75, "GGGGTTTT": 50},
                )

                viral_ngs.illumina.splitcode_demux(
                    inDir=input_bams_dir,
                    lane="1",
                    outDir=outDir,
                    sampleSheet=samplesheet,
                    runinfo=os.path.join(inDir, 'RunInfo.xml'),
                    flowcell="TESTFLOW",
                    run_id="TESTFLOW.1",
                    run_date="2025-01-01",
                    read_structure="50T8B8B50T",
                    platform_name="ILLUMINA",
                    sequencing_center="TEST",
                    unmatched_name="Unmatched",
                    max_hamming_dist=1,
                    threads=1,
                )

                lut = pd.read_csv(os.path.join(outDir, 'bc2sample_lut.csv'), dtype=str)
                sample_rows = lut[lut['run'].isin(
                    ['TestSampleA.l1.TESTFLOW.1', 'TestSampleA.l2.TESTFLOW.1',
                     'TestSampleB.l1.TESTFLOW.1'])]
                self.assertEqual(len(sample_rows), 3,
                                 f"all three libraries should appear in the LUT; got {list(lut['run'])}")
                self.assertEqual(sample_rows['muxed_pool'].nunique(), 1,
                                 "the three libraries share one pool, so one muxed_pool value: "
                                 f"got {sorted(sample_rows['muxed_pool'].unique())}")

                # reads_per_bc.csv emits one set of columns per pool
                per_bc = pd.read_csv(os.path.join(outDir, 'reads_per_bc.csv'), dtype=str)
                pool_pct_cols = [c for c in per_bc.columns if c.endswith('_reads_pool_pct')]
                self.assertEqual(len(pool_pct_cols), 1,
                                 f"one pool should yield one set of pool columns; got {pool_pct_cols}")


class TestParseIlluminaFastqFilename(unittest.TestCase):
    """Test parsing of Illumina DRAGEN FASTQ filename patterns.

    DRAGEN format: {flowcell}_{lane}_{numeric_id}_{sample_name}_{S#}_{L00#}_{R#}_{chunk}.fastq.gz
    Example: 22J5GLLT4_6_0420593812_B13Pool1a_S1_L006_R1_001.fastq.gz

    Simple format:  {sample_name}_{S#}_{L00#}_{R#}_{chunk}.fastq.gz
    No-lane format: {sample_name}_{S#}_{R#}_{chunk}.fastq.gz  (DRAGEN with no
    lane splitting; see issue #1113)
    """

    def test_standard_dragen_format_r1(self):
        """Test standard DRAGEN FASTQ naming with flowcell ID."""
        filename = "22J5GLLT4_6_0420593812_B13Pool1a_S1_L006_R1_001.fastq.gz"
        result = viral_ngs.illumina.parse_illumina_fastq_filename(filename)

        self.assertEqual(result['flowcell'], '22J5GLLT4')
        self.assertEqual(result['lane_short'], 6)
        self.assertEqual(result['numeric_id'], '0420593812')
        self.assertEqual(result['sample_name'], 'B13Pool1a')
        self.assertEqual(result['sample_number'], 1)
        self.assertEqual(result['lane'], 6)
        self.assertEqual(result['read'], 1)
        self.assertEqual(result['chunk'], 1)

    def test_standard_dragen_format_r2(self):
        """Test standard DRAGEN format for R2 file."""
        filename = "22J5GLLT4_6_0420593812_B13Pool1a_S1_L006_R2_001.fastq.gz"
        result = viral_ngs.illumina.parse_illumina_fastq_filename(filename)

        self.assertEqual(result['flowcell'], '22J5GLLT4')
        self.assertEqual(result['sample_name'], 'B13Pool1a')
        self.assertEqual(result['read'], 2)

    def test_sample_name_with_underscores(self):
        """Test sample names containing underscores."""
        filename = "22J5GLLT4_6_0420593812_RS_Batch_20_NTC_01_S5_L006_R1_001.fastq.gz"
        result = viral_ngs.illumina.parse_illumina_fastq_filename(filename)

        self.assertEqual(result['flowcell'], '22J5GLLT4')
        self.assertEqual(result['lane_short'], 6)
        self.assertEqual(result['numeric_id'], '0420593812')
        self.assertEqual(result['sample_name'], 'RS_Batch_20_NTC_01')
        self.assertEqual(result['sample_number'], 5)
        self.assertEqual(result['lane'], 6)
        self.assertEqual(result['read'], 1)

    def test_different_flowcells(self):
        """Test parsing files from different flowcell IDs."""
        test_cases = [
            "ABCDEFGH1_1_1234567890_Sample1_S1_L001_R1_001.fastq.gz",
            "22J5GLLT4_1_1234567890_Sample1_S1_L001_R1_001.fastq.gz",
            "H7YVLDSXY_1_1234567890_Sample1_S1_L001_R1_001.fastq.gz",
        ]
        expected_flowcells = ['ABCDEFGH1', '22J5GLLT4', 'H7YVLDSXY']

        for filename, expected_fc in zip(test_cases, expected_flowcells):
            result = viral_ngs.illumina.parse_illumina_fastq_filename(filename)
            self.assertEqual(result['flowcell'], expected_fc)

    def test_different_lane_numbers(self):
        """Test parsing files from different lanes."""
        for lane in [1, 2, 3, 4, 5, 6, 7, 8]:
            filename = f"22J5GLLT4_{lane}_0420593812_Sample1_S1_L00{lane}_R1_001.fastq.gz"
            result = viral_ngs.illumina.parse_illumina_fastq_filename(filename)
            self.assertEqual(result['lane'], lane)
            self.assertEqual(result['lane_short'], lane)

    def test_different_sample_numbers(self):
        """Test parsing files with various sample numbers."""
        test_cases = [
            ("22J5GLLT4_6_0420593812_Sample1_S1_L006_R1_001.fastq.gz", 1),
            ("22J5GLLT4_6_0420593812_Sample1_S10_L006_R1_001.fastq.gz", 10),
            ("22J5GLLT4_6_0420593812_Sample1_S100_L006_R1_001.fastq.gz", 100),
        ]
        for filename, expected_num in test_cases:
            result = viral_ngs.illumina.parse_illumina_fastq_filename(filename)
            self.assertEqual(result['sample_number'], expected_num)

    def test_different_chunk_numbers(self):
        """Test parsing files with different chunk numbers."""
        filename = "22J5GLLT4_6_0420593812_Sample1_S1_L006_R1_002.fastq.gz"
        result = viral_ngs.illumina.parse_illumina_fastq_filename(filename)
        self.assertEqual(result['chunk'], 2)

        filename = "22J5GLLT4_6_0420593812_Sample1_S1_L006_R1_003.fastq.gz"
        result = viral_ngs.illumina.parse_illumina_fastq_filename(filename)
        self.assertEqual(result['chunk'], 3)

    def test_with_full_path(self):
        """Test parsing filename with full directory path."""
        filename = "/path/to/data/22J5GLLT4_6_0420593812_Sample1_S1_L006_R1_001.fastq.gz"
        result = viral_ngs.illumina.parse_illumina_fastq_filename(filename)

        self.assertEqual(result['flowcell'], '22J5GLLT4')
        self.assertEqual(result['sample_name'], 'Sample1')
        self.assertEqual(result['lane'], 6)

    def test_without_gz_extension(self):
        """Test parsing filename without .gz extension."""
        filename = "22J5GLLT4_6_0420593812_Sample1_S1_L006_R1_001.fastq"
        result = viral_ngs.illumina.parse_illumina_fastq_filename(filename)

        self.assertEqual(result['flowcell'], '22J5GLLT4')
        self.assertEqual(result['sample_name'], 'Sample1')

    def test_simple_format_without_flowcell(self):
        """Test simple Illumina format without flowcell ID (backward compatibility).

        Format: {sample_name}_{S#}_{L00#}_{R#}_{chunk}.fastq.gz
        Example: mebv-48-5_S17_L001_R1_001.fastq.gz
        """
        filename = "mebv-48-5_S17_L001_R1_001.fastq.gz"
        result = viral_ngs.illumina.parse_illumina_fastq_filename(filename)

        self.assertEqual(result['sample_name'], 'mebv-48-5')
        self.assertEqual(result['sample_number'], 17)
        self.assertEqual(result['lane'], 1)
        self.assertEqual(result['read'], 1)
        self.assertEqual(result['chunk'], 1)
        self.assertIsNone(result.get('flowcell'))

    def test_simple_format_r2(self):
        """Test simple format for R2 file."""
        filename = "Sample1_S5_L001_R2_001.fastq.gz"
        result = viral_ngs.illumina.parse_illumina_fastq_filename(filename)

        self.assertEqual(result['sample_name'], 'Sample1')
        self.assertEqual(result['sample_number'], 5)
        self.assertEqual(result['lane'], 1)
        self.assertEqual(result['read'], 2)

    def test_malformed_invalid_format(self):
        """Test error handling for completely invalid filename."""
        filename = "random_file.fastq.gz"
        with self.assertRaises(ValueError) as context:
            viral_ngs.illumina.parse_illumina_fastq_filename(filename)
        self.assertIn("does not match", str(context.exception).lower())

    def test_empty_filename(self):
        """Test error handling for empty filename."""
        with self.assertRaises(ValueError):
            viral_ngs.illumina.parse_illumina_fastq_filename("")

    def test_malformed_missing_read_number(self):
        """Test error handling for filename missing read number."""
        filename = "22J5GLLT4_6_0420593812_Sample1_S1_L006_001.fastq.gz"
        with self.assertRaises(ValueError) as context:
            viral_ngs.illumina.parse_illumina_fastq_filename(filename)
        self.assertIn("does not match", str(context.exception).lower())

    def test_index_reads_not_supported(self):
        """Test that index reads (I1, I2) are handled appropriately.

        Note: DRAGEN may not produce I1/I2 files in the same way as bcl2fastq.
        This test documents expected behavior if encountered.
        """
        # If DRAGEN produces index files, they might follow a different pattern
        # For now, test that we handle them gracefully or raise appropriate errors
        pass

    # ------------------------------------------------------------------
    # No-lane-splitting names (issue #1113)
    #
    # DRAGEN on-instrument demux omits the _L00N_ token entirely when the run
    # is not lane-split (single-lane flowcells always are). These names carry
    # no lane at all, so the parser reports lane=None and leaves it to the
    # caller to decide what an absent lane means.
    # ------------------------------------------------------------------

    def test_nolane_format_r1(self):
        """Test no-lane-splitting DRAGEN format: {sample}_{S#}_{R#}_{chunk}."""
        filename = "NTC_S1_R1_001.fastq.gz"
        result = viral_ngs.illumina.parse_illumina_fastq_filename(filename)

        # 'lane' must be present (callers index it directly, not via .get())
        self.assertIn('lane', result)
        self.assertIsNone(result['lane'])
        self.assertEqual(result['sample_name'], 'NTC')
        self.assertEqual(result['sample_number'], 1)
        self.assertEqual(result['read'], 1)
        self.assertEqual(result['chunk'], 1)
        self.assertFalse(result['is_index'])
        self.assertIsNone(result.get('flowcell'))

    def test_nolane_format_r2(self):
        """Test no-lane-splitting format for R2.

        Guards against a group-index off-by-one: the no-lane pattern has one
        fewer capture group than the lane-split one, so a copy-pasted return
        dict silently reports chunk as the read number.
        """
        filename = "NTC_S1_R2_001.fastq.gz"
        result = viral_ngs.illumina.parse_illumina_fastq_filename(filename)

        self.assertEqual(result['read'], 2)
        self.assertEqual(result['chunk'], 1)
        self.assertIsNone(result['lane'])

    def test_nolane_sample_name_with_underscores(self):
        """Test no-lane-splitting name whose sample name spans underscores.

        This is the literal filename from issue #1113.
        """
        filename = "RU_01_rep_S5_R1_001.fastq.gz"
        result = viral_ngs.illumina.parse_illumina_fastq_filename(filename)

        self.assertEqual(result['sample_name'], 'RU_01_rep')
        self.assertEqual(result['sample_number'], 5)
        self.assertEqual(result['read'], 1)
        self.assertIsNone(result['lane'])

    def test_nolane_index_read(self):
        """Test that index reads are flagged in no-lane-splitting names."""
        filename = "NTC_S1_I1_001.fastq.gz"
        result = viral_ngs.illumina.parse_illumina_fastq_filename(filename)

        self.assertTrue(result['is_index'])
        self.assertEqual(result['read'], 1)
        self.assertIsNone(result['lane'])

    def test_nolane_with_full_path(self):
        """Test no-lane-splitting name with a full directory path."""
        filename = "/path/to/data/NTC_S1_R1_001.fastq.gz"
        result = viral_ngs.illumina.parse_illumina_fastq_filename(filename)

        self.assertEqual(result['sample_name'], 'NTC')
        self.assertIsNone(result['lane'])

    def test_nolane_without_gz_extension(self):
        """Test no-lane-splitting name without the .gz extension."""
        filename = "NTC_S1_R1_001.fastq"
        result = viral_ngs.illumina.parse_illumina_fastq_filename(filename)

        self.assertEqual(result['sample_name'], 'NTC')
        self.assertEqual(result['chunk'], 1)

    def test_nolane_chunk_number(self):
        """Test chunk numbers other than 001 in no-lane-splitting names."""
        filename = "NTC_S1_R1_002.fastq.gz"
        result = viral_ngs.illumina.parse_illumina_fastq_filename(filename)

        self.assertEqual(result['chunk'], 2)
        self.assertEqual(result['read'], 1)

    def test_lane_pattern_takes_precedence_over_nolane(self):
        """Test that a lane-split name still reports its lane.

        Regression guard on pattern ordering: the no-lane pattern would also
        match if it were tried first, silently dropping the lane from every
        lane-split run.
        """
        result = viral_ngs.illumina.parse_illumina_fastq_filename("Sample1_S1_L001_R1_001.fastq.gz")
        self.assertEqual(result['lane'], 1)

        result = viral_ngs.illumina.parse_illumina_fastq_filename(
            "22J5GLLT4_6_0420593812_B13Pool1a_S1_L006_R1_001.fastq.gz")
        self.assertEqual(result['lane'], 6)
        self.assertEqual(result['flowcell'], '22J5GLLT4')

    def test_nolane_does_not_shadow_malformed(self):
        """Test that the no-lane pattern does not accept malformed names."""
        for filename in (
            'Sample_S1_L006_001.fastq.gz',       # no read token
            'Sample_R1_001.fastq.gz',            # no sample number
            'Sample_S1_R1.fastq.gz',             # no chunk
            'Sample_S1_R1_0011.fastq.gz',        # 4-digit chunk
            'Sample_S1_R1_001_extra.fastq.gz',   # trailing junk
            'random_file.fastq.gz',
        ):
            with self.assertRaises(ValueError, msg=f"should not have parsed: {filename}"):
                viral_ngs.illumina.parse_illumina_fastq_filename(filename)

    def test_multi_digit_lane(self):
        """Test that lane tokens beyond L009 parse."""
        filename = "mebv-48-5_S17_L010_R1_001.fastq.gz"
        result = viral_ngs.illumina.parse_illumina_fastq_filename(filename)

        self.assertEqual(result['sample_name'], 'mebv-48-5')
        self.assertEqual(result['lane'], 10)

    def test_multi_digit_lane_short_dragen(self):
        """Test that a DRAGEN name with a multi-digit lane prefix stays DRAGEN.

        Without a multi-digit lane_short group this falls through to the simple
        pattern and silently swallows the flowcell prefix into the sample name.
        """
        filename = "22J5GLLT4_10_0420593812_B13Pool1a_S1_L010_R1_001.fastq.gz"
        result = viral_ngs.illumina.parse_illumina_fastq_filename(filename)

        self.assertEqual(result['flowcell'], '22J5GLLT4')
        self.assertEqual(result['lane_short'], 10)
        self.assertEqual(result['numeric_id'], '0420593812')
        self.assertEqual(result['sample_name'], 'B13Pool1a')
        self.assertEqual(result['lane'], 10)

        # single-digit lane token, two-digit lane prefix: this one parses today,
        # but silently as the simple format with the prefix eaten by sample_name
        result = viral_ngs.illumina.parse_illumina_fastq_filename(
            "22J5GLLT4_11_0420593812_B13Pool1a_S1_L006_R1_001.fastq.gz")
        self.assertEqual(result['flowcell'], '22J5GLLT4')
        self.assertEqual(result['lane_short'], 11)
        self.assertEqual(result['sample_name'], 'B13Pool1a')
        self.assertEqual(result['lane'], 6)

    def test_error_message_lists_all_three_formats(self):
        """Test that the error message documents every accepted format."""
        with self.assertRaises(ValueError) as context:
            viral_ngs.illumina.parse_illumina_fastq_filename("random_file.fastq.gz")

        message = str(context.exception)
        self.assertIn("DRAGEN", message)
        self.assertIn("Simple", message)
        # the no-lane form must be discoverable from the error itself
        self.assertIn("S#_R#", message)
        # ...and the lane-split forms must not still advertise a 3-padded,
        # single-digit lane token, which the patterns no longer require
        self.assertNotIn("L00#", message)


class TestNormalizeBarcode(unittest.TestCase):
    """Test barcode normalization function."""

    def test_uppercase_conversion(self):
        """Test that lowercase barcodes are converted to uppercase."""
        self.assertEqual(viral_ngs.illumina.normalize_barcode("acgt"), "ACGT")
        self.assertEqual(viral_ngs.illumina.normalize_barcode("atcgatcg"), "ATCGATCG")
        self.assertEqual(viral_ngs.illumina.normalize_barcode("aCgT"), "ACGT")

    def test_whitespace_trimming(self):
        """Test that leading and trailing whitespace is removed."""
        self.assertEqual(viral_ngs.illumina.normalize_barcode("  ACGT  "), "ACGT")
        self.assertEqual(viral_ngs.illumina.normalize_barcode("\tACGT\n"), "ACGT")
        self.assertEqual(viral_ngs.illumina.normalize_barcode(" ATCGATCG "), "ATCGATCG")

    def test_combined_normalization(self):
        """Test combined uppercase conversion and whitespace trimming."""
        self.assertEqual(viral_ngs.illumina.normalize_barcode(" acgt "), "ACGT")
        self.assertEqual(viral_ngs.illumina.normalize_barcode("\tatcg\n"), "ATCG")

    def test_already_normalized(self):
        """Test that already-normalized barcodes pass through unchanged."""
        self.assertEqual(viral_ngs.illumina.normalize_barcode("ACGT"), "ACGT")
        self.assertEqual(viral_ngs.illumina.normalize_barcode("ATCGATCG"), "ATCGATCG")

    def test_empty_string(self):
        """Test handling of empty strings."""
        self.assertEqual(viral_ngs.illumina.normalize_barcode(""), "")
        self.assertEqual(viral_ngs.illumina.normalize_barcode("  "), "")

    def test_valid_characters_only(self):
        """Test validation that only ACGTN characters are allowed."""
        # Valid barcodes
        self.assertEqual(viral_ngs.illumina.normalize_barcode("ACGT"), "ACGT")
        self.assertEqual(viral_ngs.illumina.normalize_barcode("AAACCCGGGTTT"), "AAACCCGGGTTT")
        self.assertEqual(viral_ngs.illumina.normalize_barcode("ACGTN"), "ACGTN")  # N for ambiguous base
        self.assertEqual(viral_ngs.illumina.normalize_barcode("NNNACGT"), "NNNACGT")

    def test_invalid_characters(self):
        """Test that invalid characters raise ValueError."""
        with self.assertRaises(ValueError) as context:
            viral_ngs.illumina.normalize_barcode("ACGTX")
        self.assertIn("invalid", str(context.exception).lower())

        with self.assertRaises(ValueError):
            viral_ngs.illumina.normalize_barcode("ACG-TGC")

        with self.assertRaises(ValueError):
            viral_ngs.illumina.normalize_barcode("ACG TGC")  # space in middle

        with self.assertRaises(ValueError):
            viral_ngs.illumina.normalize_barcode("123")

    def test_mixed_case_with_n(self):
        """Test mixed case barcodes containing N."""
        self.assertEqual(viral_ngs.illumina.normalize_barcode("acgtn"), "ACGTN")
        self.assertEqual(viral_ngs.illumina.normalize_barcode("NNNacgt"), "NNNACGT")

    def test_typical_illumina_barcodes(self):
        """Test with real Illumina barcode sequences."""
        # Typical 8bp dual index barcodes
        self.assertEqual(viral_ngs.illumina.normalize_barcode("CTGATCGT"), "CTGATCGT")
        self.assertEqual(viral_ngs.illumina.normalize_barcode("ctgatcgt"), "CTGATCGT")

        # Typical 10bp barcode
        self.assertEqual(viral_ngs.illumina.normalize_barcode("AACCGGTTAA"), "AACCGGTTAA")

        # With whitespace (common in CSV files)
        self.assertEqual(viral_ngs.illumina.normalize_barcode(" CTGATCGT "), "CTGATCGT")

    def test_none_input(self):
        """Test handling of None input."""
        with self.assertRaises((ValueError, TypeError)):
            viral_ngs.illumina.normalize_barcode(None)

    def test_non_string_input(self):
        """Test handling of non-string input."""
        with self.assertRaises((ValueError, TypeError)):
            viral_ngs.illumina.normalize_barcode(12345)

        with self.assertRaises((ValueError, TypeError)):
            viral_ngs.illumina.normalize_barcode(['A', 'C', 'G', 'T'])


class TestBarcodeOrientationAutoDetection(unittest.TestCase):
    """
    Test suite for automatic i5 (barcode_2) orientation detection.

    Tests the match_barcodes_with_orientation() function which automatically
    tries reverse complement of barcode_2 when direct matching fails.

    Note: Only barcode_2 (i5) orientation is auto-detected because this is the
    only barcode that varies in orientation across Illumina sequencer generations.
    barcode_1 (i7) is consistent across all platforms.
    """

    def test_direct_match(self):
        """Test that direct barcode match works without reverse complement."""
        sample_rows = [
            {'sample': 'S1', 'barcode_1': 'ATCGATCG', 'barcode_2': 'GCTAGCTA'},
            {'sample': 'S2', 'barcode_1': 'AAAAAAAA', 'barcode_2': 'TTTTTTTT'},
        ]
        matched, info = viral_ngs.illumina.match_barcodes_with_orientation(
            'ATCGATCG', 'GCTAGCTA', sample_rows
        )
        self.assertEqual(len(matched), 1)
        self.assertEqual(matched[0]['sample'], 'S1')
        self.assertFalse(info['barcode_2_revcomp'])

    def test_barcode2_revcomp_match(self):
        """Test that reverse complement of barcode_2/i5 is auto-detected."""
        # Samplesheet has ACTGCAGCCG, FASTQ has reverse complement CGGCTGCAGT
        sample_rows = [
            {'sample': 'S1', 'barcode_1': 'AGTTAATGCT', 'barcode_2': 'ACTGCAGCCG'},
        ]
        matched, info = viral_ngs.illumina.match_barcodes_with_orientation(
            'AGTTAATGCT', 'CGGCTGCAGT', sample_rows  # CGGCTGCAGT = revcomp(ACTGCAGCCG)
        )
        self.assertEqual(len(matched), 1)
        self.assertTrue(info['barcode_2_revcomp'])
        self.assertEqual(info['matched_bc2'], 'ACTGCAGCCG')

    def test_no_match_returns_empty(self):
        """Test that no match returns empty list with skipped_reason='no_match'."""
        sample_rows = [
            {'sample': 'S1', 'barcode_1': 'ATCGATCG', 'barcode_2': 'GCTAGCTA'},
        ]
        # Use completely different barcodes that won't match
        matched, info = viral_ngs.illumina.match_barcodes_with_orientation(
            'GGGGGGGG', 'CCCCCCCC', sample_rows
        )
        self.assertEqual(len(matched), 0)
        self.assertEqual(info.get('skipped_reason'), 'no_match')

    def test_single_barcode_matching(self):
        """Test matching with only barcode_1 (barcode_2 is None)."""
        sample_rows = [
            {'sample': 'S1', 'barcode_1': 'ATCGATCG', 'barcode_2': ''},
        ]
        matched, info = viral_ngs.illumina.match_barcodes_with_orientation(
            'ATCGATCG', None, sample_rows
        )
        self.assertEqual(len(matched), 1)

    def test_case_insensitive_matching(self):
        """Test that barcode matching is case-insensitive."""
        sample_rows = [
            {'sample': 'S1', 'barcode_1': 'atcgatcg', 'barcode_2': 'GCTAGCTA'},
        ]
        matched, info = viral_ngs.illumina.match_barcodes_with_orientation(
            'ATCGATCG', 'gctagcta', sample_rows
        )
        self.assertEqual(len(matched), 1)

    def test_multiple_samples_same_outer_barcodes(self):
        """Test matching returns all samples with same outer barcodes (3-barcode case)."""
        sample_rows = [
            {'sample': 'S1', 'barcode_1': 'ATCGATCG', 'barcode_2': 'GCTAGCTA', 'barcode_3': 'AAAAAAAA'},
            {'sample': 'S2', 'barcode_1': 'ATCGATCG', 'barcode_2': 'GCTAGCTA', 'barcode_3': 'CCCCCCCC'},
            {'sample': 'S3', 'barcode_1': 'GGGGGGGG', 'barcode_2': 'TTTTTTTT', 'barcode_3': 'AAAAAAAA'},
        ]
        matched, info = viral_ngs.illumina.match_barcodes_with_orientation(
            'ATCGATCG', 'GCTAGCTA', sample_rows
        )
        self.assertEqual(len(matched), 2)
        self.assertEqual({r['sample'] for r in matched}, {'S1', 'S2'})

    def test_barcode2_revcomp_with_multiple_samples(self):
        """Test i5 auto-detection works when multiple samples share outer barcodes."""
        sample_rows = [
            {'sample': 'S1', 'barcode_1': 'ATCGATCG', 'barcode_2': 'GCTAGCTA', 'barcode_3': 'AAAAAAAA'},
            {'sample': 'S2', 'barcode_1': 'ATCGATCG', 'barcode_2': 'GCTAGCTA', 'barcode_3': 'CCCCCCCC'},
        ]
        # TAGCTAGC = revcomp(GCTAGCTA)
        matched, info = viral_ngs.illumina.match_barcodes_with_orientation(
            'ATCGATCG', 'TAGCTAGC', sample_rows
        )
        self.assertEqual(len(matched), 2)
        self.assertTrue(info['barcode_2_revcomp'])

    def test_n_wildcard_in_fastq_barcode(self):
        """Test that N bases in FASTQ barcodes match any base in samplesheet.

        This handles sequencer no-call bases where a position couldn't be
        confidently determined. The N should act as a wildcard.
        """
        sample_rows = [
            {'sample': 'S1', 'barcode_1': 'ATCGATCG', 'barcode_2': 'GCTAGCTA'},
        ]
        # FASTQ has N at position 3, samplesheet has G
        matched, info = viral_ngs.illumina.match_barcodes_with_orientation(
            'ATCNATCG', 'GCTAGCTA', sample_rows
        )
        self.assertEqual(len(matched), 1)
        self.assertEqual(matched[0]['sample'], 'S1')
        self.assertFalse(info['barcode_2_revcomp'])

    def test_n_wildcard_in_barcode2(self):
        """Test N wildcard matching in barcode_2."""
        sample_rows = [
            {'sample': 'S1', 'barcode_1': 'ATCGATCG', 'barcode_2': 'GCTAGCTA'},
        ]
        # FASTQ has N at position 2 of barcode_2
        matched, info = viral_ngs.illumina.match_barcodes_with_orientation(
            'ATCGATCG', 'GCNAGCTA', sample_rows
        )
        self.assertEqual(len(matched), 1)
        self.assertEqual(matched[0]['sample'], 'S1')

    def test_n_wildcard_with_revcomp(self):
        """Test N wildcard matching combined with i5 reverse complement detection.

        This is the real-world case: FASTQ barcode_2 has N bases AND needs
        reverse complement to match samplesheet.
        """
        # Samplesheet has TTCCGACATT, revcomp is AATGTCGGAA
        sample_rows = [
            {'sample': 'VGG_21775', 'barcode_1': 'TAAGGAGGAA', 'barcode_2': 'TTCCGACATT'},
        ]
        # FASTQ has AANGTCGGAA (N at position 2, should match T in revcomp AATGTCGGAA)
        matched, info = viral_ngs.illumina.match_barcodes_with_orientation(
            'TAAGGAGGAA', 'AANGTCGGAA', sample_rows
        )
        self.assertEqual(len(matched), 1)
        self.assertEqual(matched[0]['sample'], 'VGG_21775')
        self.assertTrue(info['barcode_2_revcomp'])

    def test_multiple_n_wildcards(self):
        """Test multiple N bases in a barcode (up to 50% N allowed)."""
        sample_rows = [
            {'sample': 'S1', 'barcode_1': 'ATCGATCG', 'barcode_2': 'GCTAGCTA'},
        ]
        # FASTQ has N at positions 0 and 4 (2/8 = 25% N, under threshold)
        matched, info = viral_ngs.illumina.match_barcodes_with_orientation(
            'NTCGNTCG', 'GCTAGCTA', sample_rows
        )
        self.assertEqual(len(matched), 1)

    def test_high_n_fraction_returns_empty(self):
        """Test that barcodes with >50% N bases return empty (too low confidence)."""
        sample_rows = [
            {'sample': 'S1', 'barcode_1': 'ATCGATCG', 'barcode_2': 'GCTAGCTA'},
        ]
        # FASTQ with >50% N bases should return empty, not raise error
        matched, info = viral_ngs.illumina.match_barcodes_with_orientation(
            'NNNNNNNN', 'GCTAGCTA', sample_rows
        )
        self.assertEqual(len(matched), 0)
        self.assertEqual(info.get('skipped_reason'), 'high_n_fraction')

    def test_high_n_fraction_in_bc2_returns_empty(self):
        """Test that barcode_2 with >50% N bases also returns empty."""
        sample_rows = [
            {'sample': 'S1', 'barcode_1': 'ATCGATCG', 'barcode_2': 'GCTAGCTA'},
        ]
        # bc2 has >50% N
        matched, info = viral_ngs.illumina.match_barcodes_with_orientation(
            'ATCGATCG', 'NNNNNNCTA', sample_rows
        )
        self.assertEqual(len(matched), 0)
        self.assertEqual(info.get('skipped_reason'), 'high_n_fraction')

    def test_exactly_50_percent_n_allowed(self):
        """Test that exactly 50% N bases is allowed (boundary case)."""
        sample_rows = [
            {'sample': 'S1', 'barcode_1': 'ATCGATCG', 'barcode_2': 'GCTAGCTA'},
        ]
        # 4/8 = exactly 50% N is allowed (threshold is >50%)
        # NNNNATCG matches ATCGATCG at positions 4-7
        matched, info = viral_ngs.illumina.match_barcodes_with_orientation(
            'NNNNATCG', 'GCTAGCTA', sample_rows
        )
        self.assertEqual(len(matched), 1)
        self.assertNotIn('skipped_reason', info)

        # 5/8 = 62.5% > 50%, should be rejected
        matched, info = viral_ngs.illumina.match_barcodes_with_orientation(
            'NNNNNTCG', 'GCTAGCTA', sample_rows
        )
        self.assertEqual(len(matched), 0)
        self.assertEqual(info.get('skipped_reason'), 'high_n_fraction')

    def test_ambiguous_n_match_returns_empty(self):
        """Test that N-wildcard matching multiple distinct barcode pairs returns empty."""
        sample_rows = [
            {'sample': 'S1', 'barcode_1': 'ATCGATCG', 'barcode_2': 'GCTAGCTA'},
            {'sample': 'S2', 'barcode_1': 'GTCGATCG', 'barcode_2': 'GCTAGCTA'},  # differs only in first base
        ]
        # FASTQ with N at position 0 matches both S1 (A) and S2 (G) - ambiguous!
        matched, info = viral_ngs.illumina.match_barcodes_with_orientation(
            'NTCGATCG', 'GCTAGCTA', sample_rows
        )
        self.assertEqual(len(matched), 0)
        self.assertEqual(info.get('skipped_reason'), 'ambiguous')

    def test_n_in_samplesheet_does_not_match_with_strict(self):
        """Test that N in samplesheet barcode does NOT act as wildcard with max_mismatches=0.

        Only N in the FASTQ (observed) barcode should be a wildcard.
        N in samplesheet is treated as a concrete base; with strict matching (max_mismatches=0),
        G vs N is a mismatch and should not match.
        """
        sample_rows = [
            {'sample': 'S1', 'barcode_1': 'ATCNATCG', 'barcode_2': 'GCTAGCTA'},
        ]
        # FASTQ has G where samplesheet has N - with strict matching, should not match
        matched, info = viral_ngs.illumina.match_barcodes_with_orientation(
            'ATCGATCG', 'GCTAGCTA', sample_rows, max_mismatches=0
        )
        self.assertEqual(len(matched), 0)
        self.assertEqual(info.get('skipped_reason'), 'no_match')

    def test_n_in_samplesheet_matches_with_fuzzy(self):
        """N in samplesheet vs non-N in FASTQ is treated as a regular mismatch.

        With max_mismatches=1, this 1-base difference is tolerated.
        """
        sample_rows = [
            {'sample': 'S1', 'barcode_1': 'ATCNATCG', 'barcode_2': 'GCTAGCTA'},
        ]
        matched, info = viral_ngs.illumina.match_barcodes_with_orientation(
            'ATCGATCG', 'GCTAGCTA', sample_rows, max_mismatches=1
        )
        self.assertEqual(len(matched), 1)
        self.assertEqual(matched[0]['sample'], 'S1')

    def test_n_wildcard_no_false_positives(self):
        """Test that N wildcard doesn't cause incorrect matches."""
        sample_rows = [
            {'sample': 'S1', 'barcode_1': 'AAAAAAAA', 'barcode_2': 'TTTTTTTT'},
            {'sample': 'S2', 'barcode_1': 'CCCCCCCC', 'barcode_2': 'GGGGGGGG'},
        ]
        # FASTQ with 2 N bases (25%) should still only match one sample
        matched, info = viral_ngs.illumina.match_barcodes_with_orientation(
            'ANAAANNA', 'TTTTTTTT', sample_rows
        )
        self.assertEqual(len(matched), 1)
        self.assertEqual(matched[0]['sample'], 'S1')


class TestBarcodeFuzzyMatching(unittest.TestCase):
    """Test suite for barcode_matches_fuzzy() function."""

    def test_exact_match_zero_mismatches(self):
        ok, mm = viral_ngs.illumina.barcode_matches_fuzzy('ATCGATCG', 'ATCGATCG', 1)
        self.assertTrue(ok)
        self.assertEqual(mm, 0)

    def test_one_mismatch_allowed(self):
        ok, mm = viral_ngs.illumina.barcode_matches_fuzzy('ATCGATCG', 'ATCAATCG', 1)
        self.assertTrue(ok)
        self.assertEqual(mm, 1)

    def test_two_mismatches_rejected_at_threshold_1(self):
        ok, mm = viral_ngs.illumina.barcode_matches_fuzzy('ATCGATCG', 'ATAAATCG', 1)
        self.assertFalse(ok)
        self.assertEqual(mm, 2)

    def test_two_mismatches_allowed_at_threshold_2(self):
        ok, mm = viral_ngs.illumina.barcode_matches_fuzzy('ATCGATCG', 'ATAAATCG', 2)
        self.assertTrue(ok)
        self.assertEqual(mm, 2)

    def test_n_not_counted_as_mismatch(self):
        ok, mm = viral_ngs.illumina.barcode_matches_fuzzy('ATCNATCG', 'ATCGATCG', 0)
        self.assertTrue(ok)
        self.assertEqual(mm, 0)

    def test_n_plus_real_mismatch(self):
        # N at pos 3 (wildcard), real mismatch at pos 0 (A->G)
        ok, mm = viral_ngs.illumina.barcode_matches_fuzzy('ATCNATCG', 'GTCGATCG', 1)
        self.assertTrue(ok)
        self.assertEqual(mm, 1)

    def test_length_mismatch(self):
        ok, mm = viral_ngs.illumina.barcode_matches_fuzzy('ATCGATCG', 'ATCGATC', 1)
        self.assertFalse(ok)

    def test_zero_max_mismatches_is_strict(self):
        # With max_mismatches=0, a single non-N mismatch should fail
        ok, mm = viral_ngs.illumina.barcode_matches_fuzzy('ATCGATCG', 'ATCAATCG', 0)
        self.assertFalse(ok)
        self.assertEqual(mm, 1)

        # But N should still be a wildcard
        ok, mm = viral_ngs.illumina.barcode_matches_fuzzy('ATCNATCG', 'ATCGATCG', 0)
        self.assertTrue(ok)
        self.assertEqual(mm, 0)

    def test_all_n_matches_anything(self):
        ok, mm = viral_ngs.illumina.barcode_matches_fuzzy('NNNNNNNN', 'ATCGATCG', 0)
        self.assertTrue(ok)
        self.assertEqual(mm, 0)


class TestFuzzyMatchInOrientation(unittest.TestCase):
    """Test fuzzy matching integration in match_barcodes_with_orientation()."""

    def test_fuzzy_match_one_mismatch_bc1(self):
        """1 mismatch in bc1 should match with max_mismatches=1."""
        sample_rows = [
            {'sample': 'S1', 'barcode_1': 'ATCGATCG', 'barcode_2': 'GCTAGCTA'},
        ]
        matched, info = viral_ngs.illumina.match_barcodes_with_orientation(
            'ATCAATCG', 'GCTAGCTA', sample_rows, max_mismatches=1
        )
        self.assertEqual(len(matched), 1)
        self.assertEqual(matched[0]['sample'], 'S1')

    def test_fuzzy_match_one_mismatch_bc2(self):
        """1 mismatch in bc2 should match with max_mismatches=1."""
        sample_rows = [
            {'sample': 'S1', 'barcode_1': 'ATCGATCG', 'barcode_2': 'GCTAGCTA'},
        ]
        matched, info = viral_ngs.illumina.match_barcodes_with_orientation(
            'ATCGATCG', 'GCTAGCGA', sample_rows, max_mismatches=1
        )
        self.assertEqual(len(matched), 1)

    def test_fuzzy_match_rejected_at_zero_tolerance(self):
        """1 mismatch should fail with max_mismatches=0."""
        sample_rows = [
            {'sample': 'S1', 'barcode_1': 'ATCGATCG', 'barcode_2': 'GCTAGCTA'},
        ]
        matched, info = viral_ngs.illumina.match_barcodes_with_orientation(
            'ATCAATCG', 'GCTAGCTA', sample_rows, max_mismatches=0
        )
        self.assertEqual(len(matched), 0)
        self.assertEqual(info.get('skipped_reason'), 'no_match')

    def test_fuzzy_prefers_exact_over_fuzzy(self):
        """When one row is exact and another is 1-mismatch away, prefer exact."""
        sample_rows = [
            {'sample': 'S1', 'barcode_1': 'ATCGATCG', 'barcode_2': 'GCTAGCTA'},
            {'sample': 'S2', 'barcode_1': 'ATCAATCG', 'barcode_2': 'GCTAGCTA'},  # 1 mismatch from ATCGATCG
        ]
        matched, info = viral_ngs.illumina.match_barcodes_with_orientation(
            'ATCGATCG', 'GCTAGCTA', sample_rows, max_mismatches=1
        )
        self.assertEqual(len(matched), 1)
        self.assertEqual(matched[0]['sample'], 'S1')

    def test_fuzzy_ambiguous_same_distance(self):
        """Two rows at same mismatch distance should be flagged ambiguous."""
        sample_rows = [
            {'sample': 'S1', 'barcode_1': 'ATCGATCG', 'barcode_2': 'GCTAGCTA'},
            {'sample': 'S2', 'barcode_1': 'GTCGATCG', 'barcode_2': 'GCTAGCTA'},  # also 1 mismatch from CTCGATCG
        ]
        # CTCGATCG is 1 mismatch from both ATCGATCG (A->C) and GTCGATCG (G->C)
        matched, info = viral_ngs.illumina.match_barcodes_with_orientation(
            'CTCGATCG', 'GCTAGCTA', sample_rows, max_mismatches=1
        )
        self.assertEqual(len(matched), 0)
        self.assertEqual(info.get('skipped_reason'), 'ambiguous')

    def test_fuzzy_match_with_revcomp(self):
        """Fuzzy matching should work combined with i5 reverse complement."""
        # Samplesheet has GCTAGCTA, revcomp is TAGCTAGC
        sample_rows = [
            {'sample': 'S1', 'barcode_1': 'ATCGATCG', 'barcode_2': 'GCTAGCTA'},
        ]
        # FASTQ bc1 has 1 mismatch, bc2 needs revcomp
        matched, info = viral_ngs.illumina.match_barcodes_with_orientation(
            'ATCAATCG', 'TAGCTAGC', sample_rows, max_mismatches=1
        )
        self.assertEqual(len(matched), 1)
        self.assertTrue(info['barcode_2_revcomp'])


class TestSamplesheetAuthoritativeBarcodes(unittest.TestCase):
    """Test that orientation_info returns samplesheet barcode values, not FASTQ-observed."""

    def test_matched_bc_contains_samplesheet_values(self):
        """matched_bc1/bc2 should be samplesheet values, not FASTQ-observed."""
        sample_rows = [
            {'sample': 'S1', 'barcode_1': 'ATCGATCG', 'barcode_2': 'GCTAGCTA'},
        ]
        matched, info = viral_ngs.illumina.match_barcodes_with_orientation(
            'ATCGATCG', 'GCTAGCTA', sample_rows
        )
        self.assertEqual(info['matched_bc1'], 'ATCGATCG')
        self.assertEqual(info['matched_bc2'], 'GCTAGCTA')

    def test_matched_bc_with_n_contains_samplesheet_values(self):
        """When FASTQ has N, matched values should be samplesheet truth (no N)."""
        sample_rows = [
            {'sample': 'S1', 'barcode_1': 'ATCGATCG', 'barcode_2': 'GCTAGCTA'},
        ]
        matched, info = viral_ngs.illumina.match_barcodes_with_orientation(
            'ATCNATCG', 'GCTAGCTA', sample_rows
        )
        self.assertEqual(len(matched), 1)
        self.assertEqual(info['matched_bc1'], 'ATCGATCG')  # samplesheet, not ATCNATCG
        self.assertEqual(info['matched_bc2'], 'GCTAGCTA')

    def test_matched_bc_with_mismatch_contains_samplesheet_values(self):
        """When FASTQ has a mismatch, matched values should be samplesheet truth."""
        sample_rows = [
            {'sample': 'S1', 'barcode_1': 'ATCGATCG', 'barcode_2': 'GCTAGCTA'},
        ]
        matched, info = viral_ngs.illumina.match_barcodes_with_orientation(
            'ATCAATCG', 'GCTAGCTA', sample_rows, max_mismatches=1
        )
        self.assertEqual(len(matched), 1)
        self.assertEqual(info['matched_bc1'], 'ATCGATCG')  # samplesheet, not ATCAATCG
        self.assertEqual(info['matched_bc2'], 'GCTAGCTA')

    def test_matched_bc_with_revcomp_contains_samplesheet_values(self):
        """When revcomp is used, matched_bc2 should be samplesheet value."""
        sample_rows = [
            {'sample': 'S1', 'barcode_1': 'ATCGATCG', 'barcode_2': 'GCTAGCTA'},
        ]
        # TAGCTAGC = revcomp(GCTAGCTA)
        matched, info = viral_ngs.illumina.match_barcodes_with_orientation(
            'ATCGATCG', 'TAGCTAGC', sample_rows
        )
        self.assertEqual(len(matched), 1)
        self.assertTrue(info['barcode_2_revcomp'])
        self.assertEqual(info['matched_bc1'], 'ATCGATCG')
        self.assertEqual(info['matched_bc2'], 'GCTAGCTA')  # samplesheet, not TAGCTAGC


class TestConsensusBarcodeFromFastq(unittest.TestCase):
    """Test consensus_barcode_from_fastq() function."""

    def setUp(self):
        self.tmpdir = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmpdir, ignore_errors=True)

    def _write_fastq(self, path, reads):
        """Write a gzipped FASTQ file with given read headers.

        Args:
            path: Output file path
            reads: List of (header, seq) tuples. Quality will be auto-generated.
        """
        with gzip.open(path, 'wt') as f:
            for header, seq in reads:
                f.write(f"{header}\n")
                f.write(f"{seq}\n")
                f.write("+\n")
                f.write("I" * len(seq) + "\n")

    def test_identical_reads(self):
        """10 reads all with same barcode → that barcode."""
        fq = os.path.join(self.tmpdir, 'test.fastq.gz')
        reads = [
            (f"@INST:1:FC:1:1:1:{i} 1:N:0:ATCGATCG+GCTAGCTA", "ACGTACGT")
            for i in range(10)
        ]
        self._write_fastq(fq, reads)
        bc1, bc2 = viral_ngs.illumina.consensus_barcode_from_fastq(fq, num_reads=10)
        self.assertEqual(bc1, 'ATCGATCG')
        self.assertEqual(bc2, 'GCTAGCTA')

    def test_consensus_resolves_single_n(self):
        """9 reads with 'G' at pos 3, 1 read with 'N' → consensus has 'G'."""
        fq = os.path.join(self.tmpdir, 'test.fastq.gz')
        reads = []
        for i in range(9):
            reads.append((f"@INST:1:FC:1:1:1:{i} 1:N:0:ATCGATCG+GCTAGCTA", "ACGTACGT"))
        reads.append(("@INST:1:FC:1:1:1:9 1:N:0:ATCNATCG+GCTAGCTA", "ACGTACGT"))
        self._write_fastq(fq, reads)
        bc1, bc2 = viral_ngs.illumina.consensus_barcode_from_fastq(fq, num_reads=10)
        self.assertEqual(bc1, 'ATCGATCG')  # G wins over N

    def test_consensus_majority_vote(self):
        """7 reads with 'A', 3 reads with 'G' at pos 0 → consensus has 'A'."""
        fq = os.path.join(self.tmpdir, 'test.fastq.gz')
        reads = []
        for i in range(7):
            reads.append((f"@INST:1:FC:1:1:1:{i} 1:N:0:ATCGATCG+GCTAGCTA", "ACGTACGT"))
        for i in range(3):
            reads.append((f"@INST:1:FC:1:1:1:{7+i} 1:N:0:GTCGATCG+GCTAGCTA", "ACGTACGT"))
        self._write_fastq(fq, reads)
        bc1, bc2 = viral_ngs.illumina.consensus_barcode_from_fastq(fq, num_reads=10)
        self.assertEqual(bc1, 'ATCGATCG')  # A wins over G (7 vs 3)

    def test_consensus_all_n_stays_n(self):
        """All reads have N at a position → consensus has N."""
        fq = os.path.join(self.tmpdir, 'test.fastq.gz')
        reads = [
            (f"@INST:1:FC:1:1:1:{i} 1:N:0:ATCNATCG+GCTAGCTA", "ACGTACGT")
            for i in range(10)
        ]
        self._write_fastq(fq, reads)
        bc1, bc2 = viral_ngs.illumina.consensus_barcode_from_fastq(fq, num_reads=10)
        self.assertEqual(bc1, 'ATCNATCG')  # all N → stays N

    def test_empty_fastq_returns_none(self):
        """Empty FASTQ → (None, None)."""
        fq = os.path.join(self.tmpdir, 'test.fastq.gz')
        with gzip.open(fq, 'wt') as f:
            pass  # empty file
        bc1, bc2 = viral_ngs.illumina.consensus_barcode_from_fastq(fq, num_reads=10)
        self.assertIsNone(bc1)
        self.assertIsNone(bc2)

    def test_single_barcode_no_plus(self):
        """Single-index barcodes (no +) → bc2 is None."""
        fq = os.path.join(self.tmpdir, 'test.fastq.gz')
        reads = [
            (f"@INST:1:FC:1:1:1:{i} 1:N:0:ATCGATCG", "ACGTACGT")
            for i in range(5)
        ]
        self._write_fastq(fq, reads)
        bc1, bc2 = viral_ngs.illumina.consensus_barcode_from_fastq(fq, num_reads=5)
        self.assertEqual(bc1, 'ATCGATCG')
        self.assertIsNone(bc2)

    def test_single_read(self):
        """With num_reads=1, same as reading just the first read."""
        fq = os.path.join(self.tmpdir, 'test.fastq.gz')
        reads = [
            ("@INST:1:FC:1:1:1:0 1:N:0:ATCGATCG+GCTAGCTA", "ACGTACGT"),
            ("@INST:1:FC:1:1:1:1 1:N:0:GTCGATCG+GCTAGCTA", "ACGTACGT"),
        ]
        self._write_fastq(fq, reads)
        bc1, bc2 = viral_ngs.illumina.consensus_barcode_from_fastq(fq, num_reads=1)
        self.assertEqual(bc1, 'ATCGATCG')  # only first read

    def test_consensus_resolves_mismatch(self):
        """Real-world scenario: 1 read has mismatched barcode, 9 have correct."""
        fq = os.path.join(self.tmpdir, 'test.fastq.gz')
        reads = []
        # First read has T->C mismatch (the bug scenario)
        reads.append(("@INST:1:FC:1:1:1:0 1:N:0:ACCGATCG+GCTAGCTA", "ACGTACGT"))
        # Remaining 9 reads have correct barcode
        for i in range(1, 10):
            reads.append((f"@INST:1:FC:1:1:1:{i} 1:N:0:ATCGATCG+GCTAGCTA", "ACGTACGT"))
        self._write_fastq(fq, reads)
        bc1, bc2 = viral_ngs.illumina.consensus_barcode_from_fastq(fq, num_reads=10)
        self.assertEqual(bc1, 'ATCGATCG')  # consensus corrects the mismatch

    def test_consensus_tie_returns_n(self):
        """Even split (5 A vs 5 G) at a position → N (no strict majority)."""
        fq = os.path.join(self.tmpdir, 'test.fastq.gz')
        reads = []
        for i in range(5):
            reads.append((f"@INST:1:FC:1:1:1:{i} 1:N:0:ATCGATCG+GCTAGCTA", "ACGTACGT"))
        for i in range(5):
            reads.append((f"@INST:1:FC:1:1:1:{5+i} 1:N:0:GTCGATCG+GCTAGCTA", "ACGTACGT"))
        self._write_fastq(fq, reads)
        bc1, bc2 = viral_ngs.illumina.consensus_barcode_from_fastq(fq, num_reads=10)
        self.assertEqual(bc1[0], 'N')  # tie at pos 0 → N
        self.assertEqual(bc1[1:], 'TCGATCG')  # rest is unanimous

    def test_unparseable_headers_raises(self):
        """FASTQ with reads but no parseable barcode headers raises ValueError."""
        fq = os.path.join(self.tmpdir, 'test.fastq.gz')
        with gzip.open(fq, 'wt') as f:
            # Write reads with non-standard headers (no barcode field)
            for i in range(3):
                f.write(f"@read_{i}\n")
                f.write("ACGTACGT\n")
                f.write("+\n")
                f.write("IIIIIIII\n")
        with self.assertRaises(ValueError):
            viral_ngs.illumina.consensus_barcode_from_fastq(fq, num_reads=10)


class TestParseBarcode(unittest.TestCase):
    """Test _parse_barcode_from_header() helper."""

    def test_dual_index(self):
        bc1, bc2 = viral_ngs.illumina._parse_barcode_from_header(
            "@INST:1:FC:1:1:1:1 1:N:0:ATCGATCG+GCTAGCTA"
        )
        self.assertEqual(bc1, 'ATCGATCG')
        self.assertEqual(bc2, 'GCTAGCTA')

    def test_single_index(self):
        bc1, bc2 = viral_ngs.illumina._parse_barcode_from_header(
            "@INST:1:FC:1:1:1:1 1:N:0:ATCGATCG"
        )
        self.assertEqual(bc1, 'ATCGATCG')
        self.assertIsNone(bc2)

    def test_invalid_header(self):
        bc1, bc2 = viral_ngs.illumina._parse_barcode_from_header("@bad")
        self.assertIsNone(bc1)
        self.assertIsNone(bc2)


class TestBuildRunInfoJson(TestCaseWithTmp):
    """Test run_info.json construction."""

    def test_build_with_all_parameters(self):
        """Test building run_info.json with all parameters provided."""
        run_info_data = viral_ngs.illumina.build_run_info_json(
            sequencing_center="BROAD",
            run_start_date="2024-01-15",
            read_structure="76T8B8B76T",
            indexes=2,
            run_id="FLOWCELL123.1",
            lane=1,
            flowcell="FLOWCELL123",
            lane_count=8,
            surface_count=2,
            swath_count=3,
            tile_count=4,
            total_tile_count=192,
            sequencer_model="NextSeq 2000"
        )

        self.assertEqual(run_info_data['sequencing_center'], 'BROAD')
        self.assertEqual(run_info_data['run_start_date'], '2024-01-15')
        self.assertEqual(run_info_data['read_structure'], '76T8B8B76T')
        self.assertEqual(run_info_data['indexes'], '2')
        self.assertEqual(run_info_data['run_id'], 'FLOWCELL123.1')
        self.assertEqual(run_info_data['lane'], '1')
        self.assertEqual(run_info_data['flowcell'], 'FLOWCELL123')
        self.assertEqual(run_info_data['lane_count'], '8')
        self.assertEqual(run_info_data['surface_count'], '2')
        self.assertEqual(run_info_data['swath_count'], '3')
        self.assertEqual(run_info_data['tile_count'], '4')
        self.assertEqual(run_info_data['total_tile_count'], '192')
        self.assertEqual(run_info_data['sequencer_model'], 'NextSeq 2000')

    def test_build_with_minimal_parameters(self):
        """Test building with only required parameters."""
        run_info_data = viral_ngs.illumina.build_run_info_json(
            sequencing_center="BROAD",
            run_start_date="2024-01-15",
            read_structure="76T8B76T",
            indexes=1,
            run_id="FC123.1",
            lane=1,
            flowcell="FC123"
        )

        # Required fields should be present
        self.assertEqual(run_info_data['sequencing_center'], 'BROAD')
        self.assertEqual(run_info_data['run_start_date'], '2024-01-15')
        self.assertEqual(run_info_data['read_structure'], '76T8B76T')
        self.assertEqual(run_info_data['flowcell'], 'FC123')
        self.assertEqual(run_info_data['lane'], '1')
        self.assertEqual(run_info_data['indexes'], '1')

        # Optional fields should NOT be present when not provided
        self.assertNotIn('lane_count', run_info_data)
        self.assertNotIn('surface_count', run_info_data)
        self.assertNotIn('sequencer_model', run_info_data)

    def test_integer_to_string_conversion(self):
        """Test that integer parameters are converted to strings."""
        run_info_data = viral_ngs.illumina.build_run_info_json(
            sequencing_center="BROAD",
            run_start_date="2024-01-15",
            read_structure="76T",
            indexes=0,
            run_id="FC.1",
            lane=3,  # integer
            flowcell="FC",
            lane_count=8  # integer
        )

        # All numeric fields should be strings in the output
        self.assertIsInstance(run_info_data['lane'], str)
        self.assertEqual(run_info_data['lane'], '3')
        self.assertIsInstance(run_info_data['lane_count'], str)
        self.assertEqual(run_info_data['indexes'], '0')

    def test_consistency_with_existing_output_schema(self):
        """Test that output matches the schema used by illumina_demux and splitcode_demux."""
        run_info_data = viral_ngs.illumina.build_run_info_json(
            sequencing_center="SEQ_CENTER",
            run_start_date="2024-01-15",
            read_structure="76T8B8B76T",
            indexes=2,
            run_id="RUN.1",
            lane=1,
            flowcell="FLOWCELL",
            lane_count=8,
            surface_count=2,
            swath_count=3,
            tile_count=4,
            total_tile_count=192,
            sequencer_model="NextSeq"
        )

        # Verify all expected keys are present
        expected_keys = [
            'sequencing_center', 'run_start_date', 'read_structure', 'indexes',
            'run_id', 'lane', 'flowcell', 'lane_count', 'surface_count',
            'swath_count', 'tile_count', 'total_tile_count', 'sequencer_model'
        ]
        for key in expected_keys:
            self.assertIn(key, run_info_data, f"Missing expected key: {key}")

    def test_none_values_handled(self):
        """Test that None values for optional parameters are handled gracefully."""
        run_info_data = viral_ngs.illumina.build_run_info_json(
            sequencing_center="BROAD",
            run_start_date="2024-01-15",
            read_structure="76T",
            indexes=0,
            run_id="FC.1",
            lane=1,
            flowcell="FC",
            lane_count=None,
            sequencer_model=None
        )

        # Function should handle None gracefully
        self.assertIsNotNone(run_info_data)
        self.assertEqual(run_info_data['flowcell'], 'FC')


class TestIlluminaMetadata(TestCaseWithTmp):
    """
    Test suite for illumina_metadata entry point.

    Tests metadata JSON generation from RunInfo.xml and SampleSheet.csv
    without processing any read data. This function is designed to be run
    once per sequencing run to generate metadata that's shared across all
    parallel demux jobs.

    Outputs tested:
    - run_info.json: Run metadata (flowcell, dates, read structure, instrument)
    - meta_by_sample.json: Sample metadata indexed by sample name
    - meta_by_filename.json: Sample metadata indexed by library ID
    """

    def setUp(self):
        super().setUp()
        # Share test data with TestSplitcodeDemuxFastqs
        # Use the test input directory path construction that works
        test_dir = viral_ngs.core.file.get_test_path()
        self.input_dir = os.path.join(test_dir, 'input', 'TestSplitcodeDemuxFastqs')

        # Metadata input files
        self.runinfo_xml = os.path.join(self.input_dir, 'RunInfo.xml')
        self.samplesheet_csv = os.path.join(self.input_dir, 'SampleSheet.csv')

        # Verify test input files exist
        for f in [self.runinfo_xml, self.samplesheet_csv]:
            self.assertTrue(os.path.exists(f), f"Test input file missing: {f}")

    def test_runinfo_xml_parsing(self):
        """Test that RunInfo.xml can be parsed correctly."""
        runinfo = viral_ngs.illumina.RunInfo(self.runinfo_xml)

        # Verify basic metadata extraction
        self.assertEqual(runinfo.get_flowcell(), 'TESTFC01')
        self.assertEqual(runinfo.get_run_id(), '250101_TEST_0001_BTESTFC01')
        self.assertEqual(runinfo.get_machine(), 'TEST001')
        self.assertEqual(runinfo.get_lane_count(), 1)

        # Verify read structure
        read_structure = runinfo.get_read_structure()
        self.assertIn('50T', read_structure)  # 50bp template reads
        self.assertIn('8B', read_structure)   # 8bp barcode reads

    def test_samplesheet_parsing(self):
        """Test that SampleSheet.csv can be parsed correctly."""
        samples = viral_ngs.illumina.SampleSheet(
            self.samplesheet_csv,
            only_lane=1,
            allow_non_unique=False
        )

        # Verify we got the expected samples
        rows = list(samples.get_rows())
        self.assertGreater(len(rows), 0, "SampleSheet should contain samples")

        # Verify sample metadata structure
        for row in rows:
            self.assertIn('sample', row)
            self.assertIn('barcode_1', row)
            self.assertIn('barcode_2', row)

    def test_metadata_json_generation(self):
        """
        Test complete metadata JSON generation workflow.

        This is the main workflow test that verifies illumina_metadata
        can generate all three output JSON files with correct schemas.
        """
        out_dir = tempfile.mkdtemp()

        try:
            # Output paths
            out_runinfo = os.path.join(out_dir, 'run_info.json')
            out_meta_by_sample = os.path.join(out_dir, 'meta_by_sample.json')
            out_meta_by_filename = os.path.join(out_dir, 'meta_by_filename.json')

            # Call illumina_metadata (will fail until implemented - expected per TDD)
            viral_ngs.illumina.illumina_metadata(
                runinfo=self.runinfo_xml,
                samplesheet=self.samplesheet_csv,
                lane=1,
                sequencing_center='Broad',
                out_runinfo=out_runinfo,
                out_meta_by_sample=out_meta_by_sample,
                out_meta_by_filename=out_meta_by_filename
            )

            # Verify all output files were created
            self.assertTrue(os.path.exists(out_runinfo), "run_info.json not created")
            self.assertTrue(os.path.exists(out_meta_by_sample), "meta_by_sample.json not created")
            self.assertTrue(os.path.exists(out_meta_by_filename), "meta_by_filename.json not created")

            # Verify run_info.json schema
            with open(out_runinfo, 'r') as f:
                run_info = json.load(f)

            required_fields = [
                'sequencing_center', 'run_start_date', 'read_structure',
                'indexes', 'run_id', 'lane', 'flowcell', 'lane_count',
                'surface_count', 'swath_count', 'tile_count',
                'total_tile_count', 'sequencer_model'
            ]
            for field in required_fields:
                self.assertIn(field, run_info, f"Missing required field: {field}")

            # Verify specific values
            self.assertEqual(run_info['sequencing_center'], 'Broad')
            self.assertEqual(run_info['flowcell'], 'TESTFC01')
            self.assertEqual(run_info['lane'], '1')

            # Verify meta_by_sample.json schema
            with open(out_meta_by_sample, 'r') as f:
                meta_by_sample = json.load(f)

            self.assertIsInstance(meta_by_sample, dict, "meta_by_sample should be a dict")
            self.assertGreater(len(meta_by_sample), 0, "meta_by_sample should not be empty")

            # Each sample should have metadata with lane added
            for sample_name, metadata in meta_by_sample.items():
                self.assertIn('lane', metadata, "Sample metadata should include lane")
                self.assertEqual(metadata['lane'], '1')

            # Verify meta_by_filename.json schema
            with open(out_meta_by_filename, 'r') as f:
                meta_by_filename = json.load(f)

            self.assertIsInstance(meta_by_filename, dict, "meta_by_filename should be a dict")

        finally:
            shutil.rmtree(out_dir)

    def test_metadata_generation_with_optional_params(self):
        """Test metadata generation with optional parameters omitted."""
        out_dir = tempfile.mkdtemp()

        try:
            # Generate only run_info.json (omit sample metadata outputs)
            out_runinfo = os.path.join(out_dir, 'run_info.json')

            viral_ngs.illumina.illumina_metadata(
                runinfo=self.runinfo_xml,
                samplesheet=self.samplesheet_csv,
                lane=1,
                out_runinfo=out_runinfo,
                out_meta_by_sample=None,  # Optional
                out_meta_by_filename=None  # Optional
            )

            # Only run_info.json should exist
            self.assertTrue(os.path.exists(out_runinfo))
            self.assertFalse(os.path.exists(os.path.join(out_dir, 'meta_by_sample.json')))
            self.assertFalse(os.path.exists(os.path.join(out_dir, 'meta_by_filename.json')))

        finally:
            shutil.rmtree(out_dir)

    def test_metadata_consistency_with_existing_demux(self):
        """
        Test that illumina_metadata output matches the schema produced
        by existing illumina_demux and splitcode_demux functions.

        This ensures compatibility and validates that the refactoring
        maintains the same output format.
        """
        out_dir = tempfile.mkdtemp()

        try:
            out_runinfo = os.path.join(out_dir, 'run_info.json')

            viral_ngs.illumina.illumina_metadata(
                runinfo=self.runinfo_xml,
                samplesheet=self.samplesheet_csv,
                lane=1,
                sequencing_center='Broad',
                out_runinfo=out_runinfo
            )

            with open(out_runinfo, 'r') as f:
                run_info = json.load(f)

            # Verify the schema matches what build_run_info_json() produces
            # All values should be strings (as per existing implementation)
            for field in ['lane', 'lane_count', 'surface_count', 'swath_count',
                         'tile_count', 'total_tile_count']:
                self.assertIsInstance(run_info[field], str,
                                     f"{field} should be a string for compatibility")

        finally:
            shutil.rmtree(out_dir)

    def test_invalid_runinfo_path(self):
        """Test error handling for invalid RunInfo.xml path."""
        with self.assertRaises((FileNotFoundError, IOError)):
            viral_ngs.illumina.illumina_metadata(
                runinfo='/nonexistent/RunInfo.xml',
                samplesheet=self.samplesheet_csv,
                lane=1
            )

    def test_invalid_samplesheet_path(self):
        """Test error handling for invalid SampleSheet path."""
        with self.assertRaises((FileNotFoundError, IOError)):
            viral_ngs.illumina.illumina_metadata(
                runinfo=self.runinfo_xml,
                samplesheet='/nonexistent/SampleSheet.csv',
                lane=1
            )

    def test_illumina_metadata_via_parser(self):
        """
        Test illumina_metadata command via argument parser.

        This tests the full CLI code path including:
        - Parser argument processing
        - Argument validation
        - Main function invocation

        Regression test for issue #127 where split_args=True caused
        TypeError with main_illumina_metadata(args) signature.
        """
        out_dir = tempfile.mkdtemp()

        try:
            # Output paths
            out_runinfo = os.path.join(out_dir, 'run_info.json')
            out_meta_by_sample = os.path.join(out_dir, 'meta_by_sample.json')
            out_meta_by_filename = os.path.join(out_dir, 'meta_by_filename.json')

            # Call via parser (like CLI does)
            parser = viral_ngs.illumina.parser_illumina_metadata(argparse.ArgumentParser())
            args = parser.parse_args([
                '--runinfo', self.runinfo_xml,
                '--samplesheet', self.samplesheet_csv,
                '--lane', '1',
                '--sequencing_center', 'Broad',
                '--out_runinfo', out_runinfo,
                '--out_meta_by_sample', out_meta_by_sample,
                '--out_meta_by_filename', out_meta_by_filename
            ])
            args.func_main(args)

            # Verify all output files were created
            self.assertTrue(os.path.exists(out_runinfo), "run_info.json not created")
            self.assertTrue(os.path.exists(out_meta_by_sample), "meta_by_sample.json not created")
            self.assertTrue(os.path.exists(out_meta_by_filename), "meta_by_filename.json not created")

            # Basic validation that JSON files are valid
            with open(out_runinfo, 'r') as f:
                run_info = json.load(f)
            self.assertEqual(run_info['sequencing_center'], 'Broad')

        finally:
            shutil.rmtree(out_dir)

    def test_three_barcode_samplesheet(self):
        """
        Test illumina_metadata with pure 3-barcode samplesheet.

        This tests a samplesheet where all samples share outer barcodes (barcode_1 + barcode_2)
        but differ in inner barcodes (barcode_3). This is the typical use case for
        splitcode demultiplexing.

        Expected behavior:
        - Should handle samples with duplicate barcode_1+barcode_2 combinations
        - barcode_3 column should be preserved in output metadata
        - num_indexes should reflect the number of outer barcodes (2)
        """
        out_dir = tempfile.mkdtemp()

        # Use the 3-barcode samplesheet
        samples_3bc = os.path.join(self.input_dir, 'samples_3bc.tsv')
        self.assertTrue(os.path.exists(samples_3bc), f"Test file missing: {samples_3bc}")

        try:
            # Output paths
            out_runinfo = os.path.join(out_dir, 'run_info.json')
            out_meta_by_sample = os.path.join(out_dir, 'meta_by_sample.json')

            # Call illumina_metadata with 3-barcode samplesheet
            viral_ngs.illumina.illumina_metadata(
                runinfo=self.runinfo_xml,
                samplesheet=samples_3bc,
                lane=1,
                sequencing_center='Broad',
                out_runinfo=out_runinfo,
                out_meta_by_sample=out_meta_by_sample
            )

            # Verify output files were created
            self.assertTrue(os.path.exists(out_runinfo), "run_info.json not created")
            self.assertTrue(os.path.exists(out_meta_by_sample), "meta_by_sample.json not created")

            # Verify run_info.json has correct index count (should be 2, not 3)
            with open(out_runinfo, 'r') as f:
                run_info = json.load(f)
            self.assertEqual(run_info['indexes'], '2',
                           "num_indexes should be 2 (outer barcodes only)")

            # Verify meta_by_sample.json includes all samples with barcode_3
            with open(out_meta_by_sample, 'r') as f:
                meta_by_sample = json.load(f)

            # Should have samples from all three pools (7 samples total)
            self.assertEqual(len(meta_by_sample), 7,
                           "Should have all 7 samples from 3-barcode samplesheet")

            # Verify 3-barcode samples have barcode_3 field
            three_bc_samples = ['TestSample1', 'TestSample2', 'TestSample3',
                               'TestSampleEmpty', 'TestSample5', 'TestSample6']
            for sample_name in three_bc_samples:
                self.assertIn(sample_name, meta_by_sample,
                            f"Sample {sample_name} missing from metadata")
                self.assertIn('barcode_3', meta_by_sample[sample_name],
                            f"Sample {sample_name} should have barcode_3 field")
                self.assertNotEqual(meta_by_sample[sample_name]['barcode_3'], '',
                                  f"Sample {sample_name} should have non-empty barcode_3")

            # Verify 2-barcode sample has empty barcode_3
            self.assertIn('TestSampleNoSplitcode', meta_by_sample)
            # barcode_3 should either be empty string or not present (both acceptable)
            bc3 = meta_by_sample['TestSampleNoSplitcode'].get('barcode_3', '')
            self.assertEqual(bc3, '',
                           "2-barcode sample should have empty barcode_3")

        finally:
            shutil.rmtree(out_dir)

    def test_mixed_two_and_three_barcode_samplesheet(self):
        """
        Test illumina_metadata with mixed 2-barcode and 3-barcode samples.

        This tests a samplesheet containing both:
        - Samples with 3 barcodes (barcode_1 + barcode_2 + barcode_3)
        - Samples with 2 barcodes (barcode_1 + barcode_2, empty barcode_3)

        The same samplesheet is used for both scenarios since samples_3bc.tsv
        already contains this mix.

        Expected behavior:
        - Should handle both types of samples in the same samplesheet
        - All samples should be included in metadata output
        - barcode_3 field should be present for all samples (empty for 2-barcode samples)
        """
        out_dir = tempfile.mkdtemp()

        # Use the mixed barcode samplesheet
        samples_3bc = os.path.join(self.input_dir, 'samples_3bc.tsv')

        try:
            # Output paths
            out_meta_by_sample = os.path.join(out_dir, 'meta_by_sample.json')

            # Call illumina_metadata
            viral_ngs.illumina.illumina_metadata(
                runinfo=self.runinfo_xml,
                samplesheet=samples_3bc,
                lane=1,
                out_meta_by_sample=out_meta_by_sample
            )

            # Verify metadata includes both types of samples
            with open(out_meta_by_sample, 'r') as f:
                meta_by_sample = json.load(f)

            # Count samples with and without barcode_3
            samples_with_bc3 = []
            samples_without_bc3 = []

            for sample_name, metadata in meta_by_sample.items():
                bc3 = metadata.get('barcode_3', '')
                if bc3 and bc3.strip():
                    samples_with_bc3.append(sample_name)
                else:
                    samples_without_bc3.append(sample_name)

            # Should have 6 samples with barcode_3 (from Pool 1 and Pool 2)
            self.assertEqual(len(samples_with_bc3), 6,
                           f"Should have 6 samples with barcode_3, got: {samples_with_bc3}")

            # Should have 1 sample without barcode_3 (from Pool 3)
            self.assertEqual(len(samples_without_bc3), 1,
                           f"Should have 1 sample without barcode_3, got: {samples_without_bc3}")
            self.assertIn('TestSampleNoSplitcode', samples_without_bc3,
                        "TestSampleNoSplitcode should have empty barcode_3")

            # Verify specific samples are categorized correctly
            self.assertIn('TestSample1', samples_with_bc3)
            self.assertIn('TestSample2', samples_with_bc3)
            self.assertIn('TestSample5', samples_with_bc3)

        finally:
            shutil.rmtree(out_dir)

    def test_three_barcode_barcode_uniqueness(self):
        """
        Test that illumina_metadata properly handles duplicate outer barcodes in 3-barcode sheets.

        In 3-barcode samplesheets, multiple samples share the same barcode_1+barcode_2
        combination (outer barcodes) and differ only in barcode_3 (inner barcode).

        Expected behavior:
        - Should NOT raise an error about non-unique barcodes
        - Should successfully generate metadata for all samples
        - The function should internally handle allow_non_unique=True for 3-barcode sheets

        This is a regression test to ensure the function doesn't fail when samples
        share outer barcodes.
        """
        out_dir = tempfile.mkdtemp()
        samples_3bc = os.path.join(self.input_dir, 'samples_3bc.tsv')

        try:
            out_meta_by_sample = os.path.join(out_dir, 'meta_by_sample.json')

            # This should NOT raise an error even though Pool 1 has 4 samples
            # sharing ATCGATCG+GCTAGCTA outer barcodes
            viral_ngs.illumina.illumina_metadata(
                runinfo=self.runinfo_xml,
                samplesheet=samples_3bc,
                lane=1,
                out_meta_by_sample=out_meta_by_sample
            )

            # Verify all Pool 1 samples are present (they share outer barcodes)
            with open(out_meta_by_sample, 'r') as f:
                meta_by_sample = json.load(f)

            pool1_samples = ['TestSample1', 'TestSample2', 'TestSample3', 'TestSampleEmpty']
            for sample in pool1_samples:
                self.assertIn(sample, meta_by_sample,
                            f"Pool 1 sample {sample} should be in metadata")
                # All should have same outer barcodes
                self.assertEqual(meta_by_sample[sample]['barcode_1'], 'ATCGATCG')
                self.assertEqual(meta_by_sample[sample]['barcode_2'], 'GCTAGCTA')

            # All Pool 1 samples should have different barcode_3
            bc3_values = [meta_by_sample[s]['barcode_3'] for s in pool1_samples]
            self.assertEqual(len(set(bc3_values)), len(bc3_values),
                           "Pool 1 samples should have unique barcode_3 values")

        finally:
            shutil.rmtree(out_dir)

    def test_optional_lane_parameter(self):
        """
        Test illumina_metadata with lane=None (optional lane parameter).

        Verifies that:
        1. lane=None is accepted as a valid input
        2. run_info.json uses default lane value of "0"
        3. Sample metadata preserves lane values from samplesheet when present
        4. Sample metadata uses "0" when lane not in samplesheet
        """
        out_dir = tempfile.mkdtemp()

        try:
            # Output paths
            out_runinfo = os.path.join(out_dir, 'run_info.json')
            out_meta_by_sample = os.path.join(out_dir, 'meta_by_sample.json')

            # Call illumina_metadata with lane=None
            viral_ngs.illumina.illumina_metadata(
                runinfo=self.runinfo_xml,
                samplesheet=self.samplesheet_csv,
                lane=None,  # Test optional lane parameter
                sequencing_center='Broad',
                out_runinfo=out_runinfo,
                out_meta_by_sample=out_meta_by_sample
            )

            # Verify outputs were created
            self.assertTrue(os.path.exists(out_runinfo), "run_info.json not created")
            self.assertTrue(os.path.exists(out_meta_by_sample), "meta_by_sample.json not created")

            # Verify run_info.json uses default lane value of "0"
            with open(out_runinfo, 'r') as f:
                run_info = json.load(f)
            self.assertEqual(run_info['lane'], "0",
                           "run_info.json should use lane='0' when lane=None")

            # Verify sample metadata has lane field
            with open(out_meta_by_sample, 'r') as f:
                meta_by_sample = json.load(f)

            # All samples should have a lane value (either from samplesheet or default "0")
            for sample_name, sample_meta in meta_by_sample.items():
                self.assertIn('lane', sample_meta,
                            f"Sample {sample_name} should have lane field")
                # Lane should be a string
                self.assertIsInstance(sample_meta['lane'], str,
                                    f"Lane for {sample_name} should be a string")

        finally:
            shutil.rmtree(out_dir)

    def test_optional_lane_backwards_compatibility(self):
        """
        Test that existing code with explicit lane parameter still works.

        Ensures backwards compatibility - explicitly providing lane should work
        exactly as before.
        """
        out_dir = tempfile.mkdtemp()

        try:
            # Output paths
            out_runinfo = os.path.join(out_dir, 'run_info.json')
            out_meta_by_sample = os.path.join(out_dir, 'meta_by_sample.json')

            # Call illumina_metadata with explicit lane=1
            viral_ngs.illumina.illumina_metadata(
                runinfo=self.runinfo_xml,
                samplesheet=self.samplesheet_csv,
                lane=1,  # Explicit lane value
                sequencing_center='Broad',
                out_runinfo=out_runinfo,
                out_meta_by_sample=out_meta_by_sample
            )

            # Verify outputs were created
            self.assertTrue(os.path.exists(out_runinfo))
            self.assertTrue(os.path.exists(out_meta_by_sample))

            # Verify run_info.json uses the specified lane
            with open(out_runinfo, 'r') as f:
                run_info = json.load(f)
            self.assertEqual(run_info['lane'], "1",
                           "run_info.json should use specified lane value")

            # Verify all samples have the specified lane
            with open(out_meta_by_sample, 'r') as f:
                meta_by_sample = json.load(f)

            for sample_name, sample_meta in meta_by_sample.items():
                self.assertEqual(sample_meta['lane'], "1",
                               f"Sample {sample_name} should have lane='1'")

        finally:
            shutil.rmtree(out_dir)

    def test_metadata_with_append_run_id(self):
        """
        Test illumina_metadata with --append_run_id flag.

        When append_run_id=True, the 'run' field in metadata should include
        the flowcell ID and lane suffix (e.g., 'sample.l1.TESTFC01.1').
        This ensures metadata matches BAM filenames when demux commands
        use --append_run_id.

        Fixes GitHub issue #150.
        """
        out_dir = tempfile.mkdtemp()

        try:
            out_meta_by_filename = os.path.join(out_dir, 'meta_by_filename.json')

            # Call illumina_metadata with append_run_id=True
            viral_ngs.illumina.illumina_metadata(
                runinfo=self.runinfo_xml,
                samplesheet=self.samplesheet_csv,
                lane=1,
                append_run_id=True,
                out_meta_by_filename=out_meta_by_filename
            )

            # Verify output was created
            self.assertTrue(os.path.exists(out_meta_by_filename))

            # Verify run field includes flowcell.lane suffix
            with open(out_meta_by_filename, 'r') as f:
                meta = json.load(f)

            # All keys (run values) should end with .TESTFC01.1 (flowcell.lane)
            self.assertGreater(len(meta), 0, "Should have at least one sample")
            for run_key in meta.keys():
                self.assertTrue(
                    run_key.endswith('.TESTFC01.1'),
                    f"Expected run key to end with '.TESTFC01.1', got: {run_key}"
                )
                # Also verify the 'run' field in the metadata matches the key
                self.assertEqual(meta[run_key]['run'], run_key)

        finally:
            shutil.rmtree(out_dir)

    def test_metadata_without_append_run_id(self):
        """
        Test illumina_metadata without --append_run_id flag (default behavior).

        When append_run_id=False (default), the 'run' field should NOT include
        the flowcell ID and lane suffix.
        """
        out_dir = tempfile.mkdtemp()

        try:
            out_meta_by_filename = os.path.join(out_dir, 'meta_by_filename.json')

            # Call illumina_metadata without append_run_id (default=False)
            viral_ngs.illumina.illumina_metadata(
                runinfo=self.runinfo_xml,
                samplesheet=self.samplesheet_csv,
                lane=1,
                out_meta_by_filename=out_meta_by_filename
            )

            # Verify output was created
            self.assertTrue(os.path.exists(out_meta_by_filename))

            # Verify run field does NOT include flowcell.lane suffix
            with open(out_meta_by_filename, 'r') as f:
                meta = json.load(f)

            self.assertGreater(len(meta), 0, "Should have at least one sample")
            for run_key in meta.keys():
                self.assertFalse(
                    run_key.endswith('.TESTFC01.1'),
                    f"Expected run key to NOT end with '.TESTFC01.1', got: {run_key}"
                )

        finally:
            shutil.rmtree(out_dir)

    def test_metadata_append_run_id_via_parser(self):
        """
        Test illumina_metadata --append_run_id via argument parser.

        Verifies the argument is properly wired up through the parser.
        """
        out_dir = tempfile.mkdtemp()

        try:
            out_meta_by_filename = os.path.join(out_dir, 'meta_by_filename.json')

            # Build args via parser
            parser = viral_ngs.illumina.parser_illumina_metadata(argparse.ArgumentParser())
            args = parser.parse_args([
                '--runinfo', self.runinfo_xml,
                '--samplesheet', self.samplesheet_csv,
                '--lane', '1',
                '--append_run_id',
                '--out_meta_by_filename', out_meta_by_filename
            ])

            # Call via main function attached to parser
            args.func_main(args)

            # Verify run field includes flowcell.lane suffix
            with open(out_meta_by_filename, 'r') as f:
                meta = json.load(f)

            self.assertGreater(len(meta), 0, "Should have at least one sample")
            for run_key in meta.keys():
                self.assertTrue(
                    run_key.endswith('.TESTFC01.1'),
                    f"Expected run key to end with '.TESTFC01.1', got: {run_key}"
                )

        finally:
            shutil.rmtree(out_dir)

    def test_illumina_metadata_runinfo_only(self):
        """
        Test illumina_metadata with only --runinfo and --out_runinfo (no samplesheet).

        This tests the run-info-only mode where samplesheet is optional.
        The function should generate run_info.json without requiring a samplesheet.
        """
        out_dir = tempfile.mkdtemp()

        try:
            out_runinfo = os.path.join(out_dir, 'run_info.json')

            # Call illumina_metadata with only runinfo (no samplesheet)
            viral_ngs.illumina.illumina_metadata(
                runinfo=self.runinfo_xml,
                samplesheet=None,  # No samplesheet
                lane=1,
                out_runinfo=out_runinfo
            )

            # Verify run_info.json is created
            self.assertTrue(os.path.exists(out_runinfo),
                           "run_info.json should be created without samplesheet")

            # Verify run_info.json has valid structure
            with open(out_runinfo, 'r') as f:
                run_info = json.load(f)

            self.assertIn('sequencing_center', run_info)
            self.assertIn('flowcell', run_info)
            self.assertIn('lane', run_info)

        finally:
            shutil.rmtree(out_dir)

    def test_illumina_metadata_sample_output_requires_samplesheet(self):
        """
        Test that illumina_metadata raises error when sample metadata is requested without samplesheet.

        When --out_meta_by_sample or --out_meta_by_filename is provided,
        the samplesheet parameter becomes required.
        """
        out_dir = tempfile.mkdtemp()

        try:
            out_meta_by_sample = os.path.join(out_dir, 'meta_by_sample.json')

            # Should raise ValueError when sample metadata requested without samplesheet
            with self.assertRaises(ValueError) as context:
                viral_ngs.illumina.illumina_metadata(
                    runinfo=self.runinfo_xml,
                    samplesheet=None,  # No samplesheet
                    lane=1,
                    out_meta_by_sample=out_meta_by_sample  # But requesting sample metadata
                )

            self.assertIn('samplesheet', str(context.exception).lower(),
                         "Error should mention samplesheet is required")

        finally:
            shutil.rmtree(out_dir)

    def test_illumina_metadata_optional_samplesheet_via_parser(self):
        """
        Test illumina_metadata optional samplesheet via argument parser.

        Verifies the CLI correctly handles:
        1. --runinfo alone with --out_runinfo (should work)
        2. The samplesheet argument is optional
        """
        out_dir = tempfile.mkdtemp()

        try:
            out_runinfo = os.path.join(out_dir, 'run_info.json')

            # Build args via parser - only runinfo, no samplesheet
            parser = viral_ngs.illumina.parser_illumina_metadata(argparse.ArgumentParser())
            args = parser.parse_args([
                '--runinfo', self.runinfo_xml,
                '--lane', '1',
                '--out_runinfo', out_runinfo
                # Note: no --samplesheet argument
            ])

            # Call via main function attached to parser
            args.func_main(args)

            # Verify run_info.json is created
            self.assertTrue(os.path.exists(out_runinfo),
                           "run_info.json should be created via parser without samplesheet")

        finally:
            shutil.rmtree(out_dir)


class TestSplitcodeDemuxFastqs(TestCaseWithTmp):
    """
    Test suite for splitcode_demux_fastqs entry point.

    Tests SIMPLIFIED demultiplexing from paired DRAGEN FASTQ files using 3-barcode scheme:
    - Input: Paired R1/R2 FASTQ files + custom 3-barcode samplesheet ONLY
    - Output: Per-sample unaligned BAMs + demux metrics + barcode reports
    - Does NOT generate: run_info.json, meta_by_sample.json, meta_by_filename.json
      (use illumina_metadata entry point for those)

    Test data includes both 3-barcode and 2-barcode samples:

    - TestPool1 (ATCGATCG+GCTAGCTA) - 3 barcodes:
      * TestSample1 (AAAAAAAA): 100 reads
      * TestSample2 (CCCCCCCC): 75 reads
      * TestSample3 (GGGGTTTT): 50 reads
      * TestSampleEmpty (TTTTGGGG): 0 reads (empty sample)
      * Unmatched (NNNNANNN): 25 reads

    - TestPool3 (GGAATTCC+CCGGAATT) - 2 barcodes only (no barcode_3):
      * TestSampleNoSplitcode: 80 reads (should bypass splitcode, direct FASTQ→BAM)

    Note: This simplified version does NOT require RunInfo.xml or Illumina SampleSheet.csv.
    """

    def setUp(self):
        super().setUp()
        self.input_dir = viral_ngs.core.file.get_test_input_path(self)

        # Input FASTQ files
        self.r1_fastq = os.path.join(self.input_dir, 'TestPool1_S1_L001_R1_001.fastq.gz')
        self.r2_fastq = os.path.join(self.input_dir, 'TestPool1_S1_L001_R2_001.fastq.gz')

        # Custom 3-barcode samplesheet
        self.samples_3bc = os.path.join(self.input_dir, 'samples_3bc.tsv')

        # RunInfo.xml for richer BAM metadata
        self.runinfo_xml = os.path.join(self.input_dir, 'RunInfo.xml')

        # Verify test input files exist
        for f in [self.r1_fastq, self.r2_fastq, self.samples_3bc, self.runinfo_xml]:
            self.assertTrue(os.path.exists(f), f"Test input file missing: {f}")

    def test_parse_fastq_filename_from_test_data(self):
        """Test that our test FASTQ filenames can be parsed correctly."""
        # Test with simple format (no flowcell ID prefix)
        result = viral_ngs.illumina.parse_illumina_fastq_filename(self.r1_fastq)

        self.assertEqual(result['sample_name'], 'TestPool1')
        self.assertEqual(result['sample_number'], 1)
        self.assertEqual(result['lane'], 1)
        self.assertEqual(result['read'], 1)
        self.assertEqual(result['chunk'], 1)
        self.assertFalse(result.get('is_index', False))

    def test_barcode_normalization_on_samplesheet(self):
        """Test that barcodes from samplesheet can be normalized."""
        # Read the custom 3-barcode samplesheet
        # Note: allow_non_unique=True because samples share index1+index2, differ only in barcode_3
        samples = viral_ngs.illumina.SampleSheet(self.samples_3bc, allow_non_unique=True)

        # Get first sample's barcodes
        first_sample = samples.get_rows()[0]

        # Test normalization of each barcode
        bc1 = viral_ngs.illumina.normalize_barcode(first_sample['barcode_1'])
        bc2 = viral_ngs.illumina.normalize_barcode(first_sample['barcode_2'])
        bc3 = viral_ngs.illumina.normalize_barcode(first_sample['barcode_3'])

        # Should all be uppercase, valid DNA
        self.assertTrue(all(c in 'ACGTN' for c in bc1))
        self.assertTrue(all(c in 'ACGTN' for c in bc2))
        self.assertTrue(all(c in 'ACGTN' for c in bc3))

    def test_basic_demux_workflow(self):
        """
        Test basic demultiplexing workflow from paired FASTQs.

        Simplified workflow (no RunInfo.xml or Illumina SampleSheet.csv required):
        1. Parse FASTQ filenames for metadata
        2. Load custom 3-barcode samplesheet
        3. Run splitcode demultiplexing
        4. Verify output BAMs are created
        5. Verify demux metrics and barcode reports
        """
        out_dir = tempfile.mkdtemp()

        # Call the main function (will fail until implemented in Phase 3)
        # NOTE: Simplified interface - no runinfo_xml or illumina_samplesheet needed
        viral_ngs.illumina.splitcode_demux_fastqs(
            fastq_r1=self.r1_fastq,
            fastq_r2=self.r2_fastq,
            samplesheet=self.samples_3bc,
            outdir=out_dir,
            runinfo=self.runinfo_xml,
            threads=1
        )

        # Verify expected output BAMs exist (library name format: {sample}.l{library_id}.bam)
        expected_bams = [
            os.path.join(out_dir, 'TestSample1.lL1.bam'),
            os.path.join(out_dir, 'TestSample2.lL1.bam'),
            os.path.join(out_dir, 'TestSample3.lL1.bam'),
            os.path.join(out_dir, 'TestSampleEmpty.lL1.bam'),
        ]

        for bam in expected_bams:
            self.assertTrue(os.path.exists(bam), f"Expected output BAM missing: {bam}")

        # Verify demux metrics (but NOT metadata JSONs or barcode reports)
        self.assertTrue(os.path.exists(os.path.join(out_dir, 'demux_metrics.json')))

        # Should NOT generate these (use illumina_metadata or illumina_demux instead)
        self.assertFalse(os.path.exists(os.path.join(out_dir, 'run_info.json')))
        self.assertFalse(os.path.exists(os.path.join(out_dir, 'meta_by_sample.json')))
        self.assertFalse(os.path.exists(os.path.join(out_dir, 'meta_by_filename.json')))
        # Note: barcodes_common.txt and barcodes_outliers.txt are not generated by
        # splitcode_demux_fastqs (use illumina_demux for comprehensive barcode reporting)

    def test_barcode_matching_perfect_match(self):
        """
        Test that reads with perfect barcode matches are assigned correctly.

        Verify:
        - TestSample1 (AAAAAAAA) gets exactly 100 reads
        - TestSample2 (CCCCCCCC) gets exactly 75 reads
        - TestSample3 (GGGGTTTT) gets exactly 50 reads
        """
        out_dir = tempfile.mkdtemp()

        # Simplified call - no RunInfo.xml needed
        viral_ngs.illumina.splitcode_demux_fastqs(
            fastq_r1=self.r1_fastq,
            fastq_r2=self.r2_fastq,
            samplesheet=self.samples_3bc,
            outdir=out_dir,
            runinfo=self.runinfo_xml,
            threads=1
        )

        # Use samtools to count reads in each output BAM
        samtools = viral_ngs.core.samtools.SamtoolsTool()

        # BAM filenames now use library name format: {sample}.l{library_id_per_sample}.bam
        sample1_bam = os.path.join(out_dir, 'TestSample1.lL1.bam')
        sample2_bam = os.path.join(out_dir, 'TestSample2.lL1.bam')
        sample3_bam = os.path.join(out_dir, 'TestSample3.lL1.bam')

        # Count read pairs (samtools.count returns total reads, divide by 2 for pairs)
        sample1_pairs = samtools.count(sample1_bam) // 2
        sample2_pairs = samtools.count(sample2_bam) // 2
        sample3_pairs = samtools.count(sample3_bam) // 2

        self.assertEqual(sample1_pairs, 100, "TestSample1 should have exactly 100 read pairs")
        self.assertEqual(sample2_pairs, 75, "TestSample2 should have exactly 75 read pairs")
        self.assertEqual(sample3_pairs, 50, "TestSample3 should have exactly 50 read pairs")

    def test_unmatched_barcodes(self):
        """
        Test handling of reads with unmatched inline barcodes.

        Verify:
        - Reads with outlier barcodes (GGAATTTT, CCCCAAAA, ATATAGAG totaling 25 reads)
          are handled without errors
        - No crashes when some reads don't match any sample
        - Unassigned reads are written to unassigned FASTQs

        Note: This test does NOT check barcodes_outliers.txt (not generated by
        splitcode_demux_fastqs). Use illumina_demux for comprehensive barcode reporting.
        """
        out_dir = tempfile.mkdtemp()

        # Should not crash even with unmatched barcodes
        viral_ngs.illumina.splitcode_demux_fastqs(
            fastq_r1=self.r1_fastq,
            fastq_r2=self.r2_fastq,
            samplesheet=self.samples_3bc,
            outdir=out_dir,
            runinfo=self.runinfo_xml,
            threads=1
        )

        # Verify unassigned FASTQs exist
        unassigned_r1 = os.path.join(out_dir, 'unassigned_R1.fastq.gz')
        unassigned_r2 = os.path.join(out_dir, 'unassigned_R2.fastq.gz')
        self.assertTrue(os.path.exists(unassigned_r1), "Unassigned R1 should exist")
        self.assertTrue(os.path.exists(unassigned_r2), "Unassigned R2 should exist")

        # Verify unassigned files are not empty (should have 25 read pairs)
        samtools = viral_ngs.core.samtools.SamtoolsTool()
        # We'd need to convert FASTQ to BAM to count, but that's overkill.
        # Just verify the files have non-zero size.
        self.assertGreater(os.path.getsize(unassigned_r1), 0,
                          "Unassigned R1 should have content")
        self.assertGreater(os.path.getsize(unassigned_r2), 0,
                          "Unassigned R2 should have content")

    def test_empty_barcode_sample(self):
        """
        Test handling of sample with zero matching reads.

        Verify:
        - TestSampleEmpty (TTTTGGGG) is in samplesheet but has 0 reads
        - Empty BAM file is still created (or noted in metrics)
        - No errors/crashes when sample has zero reads
        """
        out_dir = tempfile.mkdtemp()

        # Should not raise an exception even though TestSampleEmpty has 0 reads
        # Simplified call - no RunInfo.xml needed
        viral_ngs.illumina.splitcode_demux_fastqs(
            fastq_r1=self.r1_fastq,
            fastq_r2=self.r2_fastq,
            samplesheet=self.samples_3bc,
            outdir=out_dir,
            runinfo=self.runinfo_xml,
            threads=1
        )

        # Empty sample should either:
        # 1. Have an empty BAM file created, OR
        # 2. Be noted in metrics as having 0 reads

        empty_bam = os.path.join(out_dir, 'TestSampleEmpty.lL1.bam')

        if os.path.exists(empty_bam):
            # If BAM exists, it should have 0 reads
            samtools = viral_ngs.core.samtools.SamtoolsTool()
            read_count = samtools.count(empty_bam)
            self.assertEqual(read_count, 0, "Empty sample should have 0 reads")
        else:
            # If no BAM, check metrics mentions this sample
            metrics_file = os.path.join(out_dir, 'demux_metrics.json')
            with open(metrics_file, 'r') as f:
                metrics = json.load(f)

            # TestSampleEmpty should be mentioned somewhere in metrics
            self.assertIn('TestSampleEmpty', str(metrics), "Empty sample should be mentioned in metrics")

    def test_output_schema_consistency(self):
        """
        Test that output files match expected schema.

        Verify:
        - demux_metrics.json has expected fields
        - BAM files are valid
        - Barcode reports are NOT generated (use illumina_demux for those)
        """
        out_dir = tempfile.mkdtemp()

        # Simplified call - no RunInfo.xml needed
        viral_ngs.illumina.splitcode_demux_fastqs(
            fastq_r1=self.r1_fastq,
            fastq_r2=self.r2_fastq,
            samplesheet=self.samples_3bc,
            outdir=out_dir,
            runinfo=self.runinfo_xml,
            threads=1
        )

        # Check demux_metrics.json has expected structure
        metrics_file = os.path.join(out_dir, 'demux_metrics.json')
        with open(metrics_file, 'r') as f:
            metrics = json.load(f)

        # Should have sample-level information
        self.assertIsInstance(metrics, (dict, list), "demux_metrics.json should be JSON dict or list")

        # Barcode reports should NOT be generated (not part of simplified workflow)
        common_file = os.path.join(out_dir, 'barcodes_common.txt')
        outliers_file = os.path.join(out_dir, 'barcodes_outliers.txt')

        self.assertFalse(os.path.exists(common_file),
                        "barcodes_common.txt should not be generated by splitcode_demux_fastqs")
        self.assertFalse(os.path.exists(outliers_file),
                        "barcodes_outliers.txt should not be generated by splitcode_demux_fastqs")

    def test_multi_pool_samplesheet_collapsibility_check(self):
        """
        Test that collapsibility is checked only on the filtered pool, not the entire samplesheet.

        This is a regression test for GitHub Copilot comment #2510390315.
        The bug: the collapsibility check (then SampleSheet.can_be_collapsed, now
        has_collapsible_duplicates) was applied to the entire samplesheet instead
        of just the filtered samples for the current pool.

        Scenario:
        - Samplesheet contains multiple pools:
          * Pool 1 (ATCGATCG+GCTAGCTA): 3-barcode samples (collapsible)
          * Pool 2 (CTGATCGT+TAGATCGC): 3-barcode samples (collapsible)
          * Pool 3 (GGAATTCC+CCGGAATT): 2-barcode sample (unique, not collapsible)
        - FASTQ file contains only Pool 1 data (ATCGATCG+GCTAGCTA)
        - Should succeed even though Pool 3 exists with unique outer barcodes

        Before fix: Would fail because the check covered the entire samplesheet
        After fix: Succeeds because collapsibility is checked only on Pool 1
        """
        out_dir = tempfile.mkdtemp()

        # The test samplesheet already has this structure:
        # - Pool 1: ATCGATCG+GCTAGCTA with 3-barcode samples (TestSample1-4)
        # - Pool 2: CTGATCGT+TAGATCGC with 3-barcode samples (TestSample5-6)
        # - Pool 3: GGAATTCC+CCGGAATT with 2-barcode sample (TestSampleNoSplitcode)

        # The test FASTQ contains Pool 1 data only (ATCGATCG+GCTAGCTA)
        # This should succeed even though the samplesheet contains Pool 3 with unique outer barcodes

        # This call should NOT raise ValueError about non-collapsible barcodes
        viral_ngs.illumina.splitcode_demux_fastqs(
            fastq_r1=self.r1_fastq,
            fastq_r2=self.r2_fastq,
            samplesheet=self.samples_3bc,  # Multi-pool samplesheet
            outdir=out_dir,
            runinfo=self.runinfo_xml,
            threads=1
        )

        # Verify successful demux - BAMs should be created for Pool 1 samples
        # (library name format: {sample}.l{library_id}.bam)
        expected_bams = [
            os.path.join(out_dir, 'TestSample1.lL1.bam'),
            os.path.join(out_dir, 'TestSample2.lL1.bam'),
            os.path.join(out_dir, 'TestSample3.lL1.bam'),
            os.path.join(out_dir, 'TestSampleEmpty.lL1.bam'),
        ]

        for bam in expected_bams:
            self.assertTrue(os.path.exists(bam), f"Expected output BAM missing: {bam}")

        # Pool 2 and Pool 3 samples should NOT be created (different outer barcodes)
        pool2_bams = [
            os.path.join(out_dir, 'TestSample5.lL2.bam'),
            os.path.join(out_dir, 'TestSample6.lL2.bam'),
        ]
        pool3_bams = [
            os.path.join(out_dir, 'TestSampleNoSplitcode.lL3.bam'),
        ]

        for bam in pool2_bams + pool3_bams:
            self.assertFalse(os.path.exists(bam),
                           f"BAM from different pool should not be created: {bam}")

    # ------------------------------------------------------------------
    # Single-sample 3-barcode pools (issue #1115)
    #
    # The collapsibility guard asked whether any outer-barcode pair occurred
    # more than once, rather than whether the filtered rows all shared one
    # pair. A pool holding a single library never has a "duplicate", so it
    # always failed -- even though one sample trivially satisfies the
    # condition the error message states.
    # ------------------------------------------------------------------

    def test_single_sample_3bc_pool(self):
        """A 3-barcode pool with exactly one sample demuxes normally.

        samples_3bc_single.tsv holds one row on Pool 1's outer barcodes with
        inline barcode AAAAAAAA, which is 100 of the 250 read pairs in the
        TestPool1 FASTQs; the other 125 are left unassigned.
        """
        out_dir = tempfile.mkdtemp()
        samples_single = os.path.join(self.input_dir, 'samples_3bc_single.tsv')

        try:
            viral_ngs.illumina.splitcode_demux_fastqs(
                fastq_r1=self.r1_fastq,
                fastq_r2=self.r2_fastq,
                samplesheet=samples_single,
                outdir=out_dir,
                runinfo=self.runinfo_xml,
                threads=1
            )

            bam = os.path.join(out_dir, 'TestSampleSolo.lL1.bam')
            self.assertTrue(os.path.exists(bam),
                            f"Expected output BAM missing: {bam}; got {sorted(os.listdir(out_dir))}")

            samtools = viral_ngs.core.samtools.SamtoolsTool()
            self.assertEqual(samtools.count(bam) // 2, 100,
                             "TestSampleSolo should have 100 read pairs")

            with open(os.path.join(out_dir, 'demux_metrics.json'), 'rt') as f:
                metrics = json.load(f)
            self.assertIn('TestSampleSolo.lL1', metrics['samples'])
            self.assertEqual(metrics['samples']['TestSampleSolo.lL1']['sample'], 'TestSampleSolo')
            self.assertEqual(metrics['samples']['TestSampleSolo.lL1']['read_count'], 100)

        finally:
            shutil.rmtree(out_dir)

    def test_single_sample_3bc_pool_with_append_run_id(self):
        """Single-sample 3-barcode pool through the append_run_id naming path.

        Exercises pool_id / muxed_run derivation on a one-row frame, which is
        where a singleton pool would break if anything downstream still
        assumed more than one sample.
        """
        out_dir = tempfile.mkdtemp()
        samples_single = os.path.join(self.input_dir, 'samples_3bc_single.tsv')

        try:
            viral_ngs.illumina.splitcode_demux_fastqs(
                fastq_r1=self.r1_fastq,
                fastq_r2=self.r2_fastq,
                samplesheet=samples_single,
                outdir=out_dir,
                runinfo=self.runinfo_xml,
                append_run_id=True,
                threads=1
            )

            bam = os.path.join(out_dir, 'TestSampleSolo.lL1.TESTFC01.1.bam')
            self.assertTrue(os.path.exists(bam),
                            f"Expected output BAM missing: {bam}; got {sorted(os.listdir(out_dir))}")

            samtools = viral_ngs.core.samtools.SamtoolsTool()
            self.assertEqual(samtools.count(bam) // 2, 100)

        finally:
            shutil.rmtree(out_dir)

    def test_multi_sample_3bc_pool_still_works(self):
        """A pool of several samples sharing outer barcodes keeps working.

        Green before and after the #1115 fix -- a regression guard that
        correcting the N==1 case does not loosen the N>1 one.
        """
        out_dir = tempfile.mkdtemp()

        try:
            viral_ngs.illumina.splitcode_demux_fastqs(
                fastq_r1=self.r1_fastq,
                fastq_r2=self.r2_fastq,
                samplesheet=self.samples_3bc,
                outdir=out_dir,
                runinfo=self.runinfo_xml,
                threads=1
            )

            samtools = viral_ngs.core.samtools.SamtoolsTool()
            for sample, expected_pairs in (('TestSample1', 100), ('TestSample2', 75), ('TestSample3', 50)):
                bam = os.path.join(out_dir, f'{sample}.lL1.bam')
                self.assertTrue(os.path.exists(bam), f"Expected output BAM missing: {bam}")
                self.assertEqual(samtools.count(bam) // 2, expected_pairs)

        finally:
            shutil.rmtree(out_dir)

    # ------------------------------------------------------------------
    # Pools whose samples carry different library_id_per_sample
    #
    # A pool is defined by its outer barcodes; library_id_per_sample is
    # per-sample ("independent libraries from the same original sample"), so
    # two preps of one sample can legitimately sit in one pool. But the pool
    # was identified by the *name* muxed_run = "{bc1}-{bc2}.l{library_id}",
    # which is a filename, not a key -- grouping on it silently splits one
    # physical pool in two and demuxes only the first.
    #
    # samples_3bc_multilib.tsv is one pool (ATCGATCG+GCTAGCTA) holding
    # TestSampleA libraries 1 and 2 plus TestSampleB library 1, matching the
    # 100 / 75 / 50 read pairs in the TestPool1 FASTQs.
    # ------------------------------------------------------------------

    EXPECTED_MULTILIB = (
        # run id,          inline barcode, read pairs
        ('TestSampleA.l1', 'AAAAAAAA', 100),
        ('TestSampleA.l2', 'CCCCCCCC', 75),
        ('TestSampleB.l1', 'GGGGTTTT', 50),
    )

    def test_pool_with_mixed_library_ids(self):
        """Every library in a pool is demuxed, not just the first library id."""
        out_dir = tempfile.mkdtemp()
        samplesheet = os.path.join(self.input_dir, 'samples_3bc_multilib.tsv')

        try:
            viral_ngs.illumina.splitcode_demux_fastqs(
                fastq_r1=self.r1_fastq,
                fastq_r2=self.r2_fastq,
                samplesheet=samplesheet,
                outdir=out_dir,
                runinfo=self.runinfo_xml,
                threads=1
            )

            samtools = viral_ngs.core.samtools.SamtoolsTool()
            for run_id, _inline, expected_pairs in self.EXPECTED_MULTILIB:
                bam = os.path.join(out_dir, f'{run_id}.bam')
                self.assertTrue(os.path.exists(bam),
                                f"Expected output BAM missing: {bam}; got {sorted(os.listdir(out_dir))}")
                self.assertEqual(samtools.count(bam) // 2, expected_pairs,
                                 f"{run_id} read pair count mismatch")

        finally:
            shutil.rmtree(out_dir)

    def test_pool_with_mixed_library_ids_platform_units(self):
        """Each library gets its own inline barcode in the read-group PU.

        Guards a second consequence of the same confusion: the barcode is
        looked up by sample name, which is not unique across libraries of one
        sample, so the wrong barcode_3 can be attached (or the lookup returns
        several rows at once).
        """
        out_dir = tempfile.mkdtemp()
        samplesheet = os.path.join(self.input_dir, 'samples_3bc_multilib.tsv')

        try:
            viral_ngs.illumina.splitcode_demux_fastqs(
                fastq_r1=self.r1_fastq,
                fastq_r2=self.r2_fastq,
                samplesheet=samplesheet,
                outdir=out_dir,
                runinfo=self.runinfo_xml,
                threads=1
            )

            for run_id, inline, _pairs in self.EXPECTED_MULTILIB:
                bam = os.path.join(out_dir, f'{run_id}.bam')
                self.assertTrue(os.path.exists(bam), f"Expected output BAM missing: {bam}")
                with pysam.AlignmentFile(bam, 'rb', check_sq=False) as samfile:
                    read_groups = samfile.header.to_dict()['RG']
                self.assertEqual(read_groups[0]['PU'],
                                 f'TESTFC01.1.ATCGATCG-GCTAGCTA-{inline}',
                                 f"{run_id} carries the wrong inline barcode in its PU")

        finally:
            shutil.rmtree(out_dir)

    def test_pool_with_mixed_library_ids_metadata(self):
        """Metadata and metrics account for every library, not just the first.

        meta_by_filename and demux_metrics are keyed by the library id, which
        is unique; the bare sample name is not, and would collapse the two
        TestSampleA libraries into one entry.
        """
        out_dir = tempfile.mkdtemp()
        samplesheet = os.path.join(self.input_dir, 'samples_3bc_multilib.tsv')

        try:
            out_meta_by_filename = os.path.join(out_dir, 'meta_by_filename.json')

            viral_ngs.illumina.splitcode_demux_fastqs(
                fastq_r1=self.r1_fastq,
                fastq_r2=self.r2_fastq,
                samplesheet=samplesheet,
                outdir=out_dir,
                runinfo=self.runinfo_xml,
                out_meta_by_filename=out_meta_by_filename,
                threads=1
            )

            with open(out_meta_by_filename, 'rt') as f:
                meta_by_filename = json.load(f)
            with open(os.path.join(out_dir, 'demux_metrics.json'), 'rt') as f:
                metrics = json.load(f)

            expected_runs = sorted(r for r, _i, _p in self.EXPECTED_MULTILIB)
            self.assertEqual(sorted(meta_by_filename), expected_runs)
            for run_id in expected_runs:
                self.assertTrue(os.path.exists(os.path.join(out_dir, run_id + '.bam')),
                                f"no BAM matching metadata key {run_id}")

            self.assertEqual(sorted(metrics['samples']), expected_runs)
            for run_id, _inline, expected_pairs in self.EXPECTED_MULTILIB:
                self.assertEqual(metrics['samples'][run_id]['read_count'], expected_pairs)

        finally:
            shutil.rmtree(out_dir)

    def test_pool_with_mixed_library_ids_append_run_id(self):
        """Mixed-library pool through the append_run_id naming path."""
        out_dir = tempfile.mkdtemp()
        samplesheet = os.path.join(self.input_dir, 'samples_3bc_multilib.tsv')

        try:
            viral_ngs.illumina.splitcode_demux_fastqs(
                fastq_r1=self.r1_fastq,
                fastq_r2=self.r2_fastq,
                samplesheet=samplesheet,
                outdir=out_dir,
                runinfo=self.runinfo_xml,
                append_run_id=True,
                threads=1
            )

            samtools = viral_ngs.core.samtools.SamtoolsTool()
            for run_id, _inline, expected_pairs in self.EXPECTED_MULTILIB:
                bam = os.path.join(out_dir, f'{run_id}.TESTFC01.1.bam')
                self.assertTrue(os.path.exists(bam),
                                f"Expected output BAM missing: {bam}; got {sorted(os.listdir(out_dir))}")
                self.assertEqual(samtools.count(bam) // 2, expected_pairs)

        finally:
            shutil.rmtree(out_dir)

    def test_fastq_filename_parsing(self):
        """
        Test extraction of metadata from FASTQ filenames.

        Verify:
        - Pool/sample name extracted correctly
        - Lane number extracted correctly
        - Read number (R1/R2) extracted correctly
        """
        out_dir = tempfile.mkdtemp()

        # Simplified call - no RunInfo.xml needed
        viral_ngs.illumina.splitcode_demux_fastqs(
            fastq_r1=self.r1_fastq,
            fastq_r2=self.r2_fastq,
            samplesheet=self.samples_3bc,
            outdir=out_dir,
            runinfo=self.runinfo_xml,
            threads=1
        )

        # Metadata extracted from FASTQ filename should be used in output
        # Check demux_metrics.json for evidence of correct parsing
        metrics_file = os.path.join(out_dir, 'demux_metrics.json')
        with open(metrics_file, 'r') as f:
            metrics = json.load(f)

        # Should have metadata about the pool/samples
        # Exact structure TBD, but should contain sample information
        self.assertIsInstance(metrics, (dict, list), "Metrics should be valid JSON")

    def test_two_barcode_sample_bypass_splitcode(self):
        """
        Test handling of 2-barcode samples (empty barcode_3).

        This tests a mixed samplesheet where some rows have 3 barcodes (requiring
        splitcode demux) and other rows have only 2 barcodes (empty barcode_3).

        For 2-barcode rows, splitcode_demux_fastqs should:
        - Skip splitcode demultiplexing
        - Perform direct FASTQ → BAM conversion
        - Produce exactly one output BAM (the pool itself)
        - Still generate standard output files (JSONs, metrics)

        Test data:
        - TestPool3 (GGAATTCC+CCGGAATT): 80 reads, no inline barcode
        - Expected: Single BAM file with all 80 reads
        """
        out_dir = tempfile.mkdtemp()

        # Use TestPool3 which has empty barcode_3 (2-barcode sample)
        r1_fastq = os.path.join(self.input_dir, 'TestPool3_S3_L001_R1_001.fastq.gz')
        r2_fastq = os.path.join(self.input_dir, 'TestPool3_S3_L001_R2_001.fastq.gz')

        # Verify test files exist
        self.assertTrue(os.path.exists(r1_fastq), f"Test FASTQ missing: {r1_fastq}")
        self.assertTrue(os.path.exists(r2_fastq), f"Test FASTQ missing: {r2_fastq}")

        # Run demux on 2-barcode sample
        viral_ngs.illumina.splitcode_demux_fastqs(
            fastq_r1=r1_fastq,
            fastq_r2=r2_fastq,
            samplesheet=self.samples_3bc,
            outdir=out_dir,
            runinfo=self.runinfo_xml,
            threads=1
        )

        # For 2-barcode sample, should produce exactly one BAM file
        # (the entire pool, no splitcode demux)
        # BAM filename uses library name format: {sample}.l{library_id}.bam
        expected_bam = os.path.join(out_dir, 'TestSampleNoSplitcode.lL3.bam')
        self.assertTrue(os.path.exists(expected_bam),
                       "2-barcode sample should produce a single BAM file")

        # Verify all 80 reads are in the output BAM
        samtools = viral_ngs.core.samtools.SamtoolsTool()
        total_reads = samtools.count(expected_bam)
        read_pairs = total_reads // 2
        self.assertEqual(read_pairs, 80,
                        "All 80 read pairs should be in the 2-barcode sample BAM")

        # Verify standard output files still exist (but NOT metadata JSONs)
        self.assertTrue(os.path.exists(os.path.join(out_dir, 'demux_metrics.json')))

        # Should NOT generate run_info.json (use illumina_metadata instead)
        self.assertFalse(os.path.exists(os.path.join(out_dir, 'run_info.json')))
        self.assertFalse(os.path.exists(os.path.join(out_dir, 'meta_by_sample.json')))
        self.assertFalse(os.path.exists(os.path.join(out_dir, 'meta_by_filename.json')))

    def test_splitcode_demux_fastqs_via_parser(self):
        """
        Test splitcode_demux_fastqs command via argument parser.

        This tests the full CLI code path including:
        - Parser argument processing
        - Argument validation
        - Main function invocation

        Regression test for issue #127 where split_args=True caused
        TypeError with main_splitcode_demux_fastqs(args) signature.
        """
        out_dir = tempfile.mkdtemp()

        try:
            # Call via parser (like CLI does)
            parser = viral_ngs.illumina.parser_splitcode_demux_fastqs(argparse.ArgumentParser())
            args = parser.parse_args([
                '--fastq_r1', self.r1_fastq,
                '--fastq_r2', self.r2_fastq,
                '--samplesheet', self.samples_3bc,
                '--runinfo', self.runinfo_xml,
                '--outdir', out_dir
            ])
            args.func_main(args)

            # Verify output files were created
            self.assertTrue(os.path.exists(os.path.join(out_dir, 'demux_metrics.json')))

            # Verify at least one BAM file was created
            bam_files = [f for f in os.listdir(out_dir) if f.endswith('.bam')]
            self.assertGreater(len(bam_files), 0, "Should produce at least one BAM file")

        finally:
            shutil.rmtree(out_dir)

    def test_splitcode_demux_fastqs_parser_trim_hamming_args(self):
        """
        CLI parser round-trip for the trim/hamming knobs added in GH #1095.

        Verifies that parser_splitcode_demux_fastqs() exposes:
          --max_hamming_dist (default 1)
          --predemux_trim_r1_5prime  (dest: predemux_r1_trim_5prime_num_bp, const 18)
          --predemux_trim_r1_3prime  (dest: predemux_r1_trim_3prime_num_bp, const 18)
          --predemux_trim_r2_5prime  (dest: predemux_r2_trim_5prime_num_bp, const 18)
          --predemux_trim_r2_3prime  (dest: predemux_r2_trim_3prime_num_bp, const 18)
          --trim_r1_right_of_barcode (dest: r1_trim_bp_right_of_barcode,    const 10)
          --trim_r2_left_of_barcode  (dest: r2_trim_bp_left_of_barcode,     const 10)
        """
        parser = viral_ngs.illumina.parser_splitcode_demux_fastqs(argparse.ArgumentParser())
        required_args = ['--fastq_r1', 'R1.fastq.gz',
                         '--fastq_r2', 'R2.fastq.gz',
                         '--samplesheet', 'samples.tsv',
                         '--outdir', '/tmp/out']

        # ---- defaults (flags absent) ----
        args = parser.parse_args(required_args)
        self.assertEqual(args.max_hamming_dist, 1, "--max_hamming_dist default should be 1")
        self.assertIsNone(args.predemux_r1_trim_5prime_num_bp,  "--predemux_trim_r1_5prime default should be None")
        self.assertIsNone(args.predemux_r1_trim_3prime_num_bp,  "--predemux_trim_r1_3prime default should be None")
        self.assertIsNone(args.predemux_r2_trim_5prime_num_bp,  "--predemux_trim_r2_5prime default should be None")
        self.assertIsNone(args.predemux_r2_trim_3prime_num_bp,  "--predemux_trim_r2_3prime default should be None")
        self.assertIsNone(args.r1_trim_bp_right_of_barcode,     "--trim_r1_right_of_barcode default should be None")
        self.assertIsNone(args.r2_trim_bp_left_of_barcode,      "--trim_r2_left_of_barcode default should be None")

        # ---- explicit int values ----
        args2 = parser.parse_args(required_args + [
            '--max_hamming_dist', '2',
            '--predemux_trim_r1_5prime', '12',
            '--predemux_trim_r1_3prime', '14',
            '--predemux_trim_r2_5prime', '16',
            '--predemux_trim_r2_3prime', '20',
            '--trim_r1_right_of_barcode', '8',
            '--trim_r2_left_of_barcode', '6',
        ])
        self.assertEqual(args2.max_hamming_dist,                2)
        self.assertEqual(args2.predemux_r1_trim_5prime_num_bp, 12)
        self.assertEqual(args2.predemux_r1_trim_3prime_num_bp, 14)
        self.assertEqual(args2.predemux_r2_trim_5prime_num_bp, 16)
        self.assertEqual(args2.predemux_r2_trim_3prime_num_bp, 20)
        self.assertEqual(args2.r1_trim_bp_right_of_barcode,    8)
        self.assertEqual(args2.r2_trim_bp_left_of_barcode,     6)

        # ---- bare flags → const values ----
        args3 = parser.parse_args(required_args + [
            '--predemux_trim_r1_5prime',
            '--predemux_trim_r1_3prime',
            '--predemux_trim_r2_5prime',
            '--predemux_trim_r2_3prime',
            '--trim_r1_right_of_barcode',
            '--trim_r2_left_of_barcode',
        ])
        self.assertEqual(args3.predemux_r1_trim_5prime_num_bp, 18)
        self.assertEqual(args3.predemux_r1_trim_3prime_num_bp, 18)
        self.assertEqual(args3.predemux_r2_trim_5prime_num_bp, 18)
        self.assertEqual(args3.predemux_r2_trim_3prime_num_bp, 18)
        self.assertEqual(args3.r1_trim_bp_right_of_barcode,    10)
        self.assertEqual(args3.r2_trim_bp_left_of_barcode,     10)

    def test_i5_reverse_complement_3bc_demux(self):
        """
        Test 3-barcode demultiplexing when i5 barcode requires reverse complement.

        This is a regression test for issue #133.

        Scenario:
        - Samplesheet has barcode_2 = GCTAGCTA (forward orientation)
        - FASTQ headers have barcode_2 = TAGCTAGC (reverse complement)
        - The function should auto-detect the i5 reverse complement orientation
        - Demux should succeed using the corrected barcode values

        Expected behavior:
        - Auto-detection logs i5 reverse complement match
        - 3-barcode demultiplexing succeeds
        - Output BAMs created with correct read counts
        - No "no_3bc_match" error
        """
        out_dir = tempfile.mkdtemp()

        try:
            # Use test files with reverse complement i5
            r1_fastq = os.path.join(self.input_dir, 'TestPool1_RC_S4_L001_R1_001.fastq.gz')
            r2_fastq = os.path.join(self.input_dir, 'TestPool1_RC_S4_L001_R2_001.fastq.gz')
            samples_rc = os.path.join(self.input_dir, 'samples_3bc_i5_revcomp.tsv')

            # Verify test input files exist
            self.assertTrue(os.path.exists(r1_fastq), f"Test FASTQ missing: {r1_fastq}")
            self.assertTrue(os.path.exists(r2_fastq), f"Test FASTQ missing: {r2_fastq}")
            self.assertTrue(os.path.exists(samples_rc), f"Test samplesheet missing: {samples_rc}")

            # Run splitcode demux with i5 reverse complement scenario
            viral_ngs.illumina.splitcode_demux_fastqs(
                fastq_r1=r1_fastq,
                fastq_r2=r2_fastq,
                samplesheet=samples_rc,
                outdir=out_dir,
                runinfo=self.runinfo_xml,
                threads=1
            )

            # Verify expected output BAMs exist (library name format: {sample}.l{library_id}.bam)
            expected_bams = [
                os.path.join(out_dir, 'TestSample1_RC.lL1.bam'),
                os.path.join(out_dir, 'TestSample2_RC.lL1.bam'),
                os.path.join(out_dir, 'TestSample3_RC.lL1.bam')
            ]

            for bam in expected_bams:
                self.assertTrue(os.path.exists(bam), f"Expected output BAM missing: {bam}")

            # Verify read counts using samtools
            # Note: samtools.count() returns total reads (R1 + R2 for paired-end)
            samtools = viral_ngs.core.samtools.SamtoolsTool()

            # TestSample1_RC (AAAAAAAA): should have 2 read pairs = 4 total reads
            count1 = int(samtools.count(expected_bams[0]))
            self.assertEqual(count1, 4, "TestSample1_RC should have 2 read pairs (4 total reads)")

            # TestSample2_RC (CCCCCCCC): should have 2 read pairs = 4 total reads
            count2 = int(samtools.count(expected_bams[1]))
            self.assertEqual(count2, 4, "TestSample2_RC should have 2 read pairs (4 total reads)")

            # TestSample3_RC (GGGGTTTT): should have 1 read pair = 2 total reads
            count3 = int(samtools.count(expected_bams[2]))
            self.assertEqual(count3, 2, "TestSample3_RC should have 1 read pair (2 total reads)")

            # Verify demux metrics exist and indicate success (not "no_3bc_match")
            metrics_file = os.path.join(out_dir, 'demux_metrics.json')
            self.assertTrue(os.path.exists(metrics_file))

            with open(metrics_file, 'r') as f:
                metrics = json.load(f)

            # Should NOT have demux_type of "no_3bc_match"
            demux_type = metrics.get('demux_type', '')
            self.assertNotEqual(demux_type, 'no_3bc_match',
                              "Should successfully demux, not fail with no_3bc_match")

        finally:
            shutil.rmtree(out_dir)

    def test_splitcode_demux_3bc_with_n_bases_in_bc2_and_i5_rc(self):
        """
        Test 3-barcode demultiplexing with N bases in barcode_2 AND i5 reverse complement.

        This is a regression test for a bug where N-wildcard matching failed in the
        second filtering step for 3-barcode demux.

        Scenario:
        - Samplesheet has barcode_2 = ACGTTACGCA (forward orientation)
        - FASTQ headers have barcode_2 = TGNGTAACGT (reverse complement with N base)
        - After RC: TGNGTAACGT -> ACGTTACNCA
        - Should match ACGTTACGCA via N wildcard (N at position 8, 10% N fraction < 50% threshold)

        Expected behavior:
        - Auto-detection logs i5 reverse complement match
        - N-wildcard matching works in BOTH filtering steps (initial match + 3bc filter)
        - 3-barcode demultiplexing succeeds
        - Output BAMs created with correct read counts
        - No "no_3bc_match" or "no_match" error

        Bug being tested:
        The code had TWO filtering steps for 3-barcode samples:
        1. Initial match via match_barcodes_with_orientation() - uses N-wildcard matching ✓
        2. DataFrame filtering at lines 1094-1098 - used exact match, failed with N ✗
        """
        out_dir = tempfile.mkdtemp()

        try:
            # Use test files with N bases in barcode_2 + reverse complement i5
            r1_fastq = os.path.join(self.input_dir, 'TestPool1_N_S5_L001_R1_001.fastq.gz')
            r2_fastq = os.path.join(self.input_dir, 'TestPool1_N_S5_L001_R2_001.fastq.gz')
            samples_n = os.path.join(self.input_dir, 'samples_3bc_i5_rc_with_n.tsv')

            # Verify test input files exist
            self.assertTrue(os.path.exists(r1_fastq), f"Test FASTQ missing: {r1_fastq}")
            self.assertTrue(os.path.exists(r2_fastq), f"Test FASTQ missing: {r2_fastq}")
            self.assertTrue(os.path.exists(samples_n), f"Test samplesheet missing: {samples_n}")

            # Run splitcode demux with N bases + i5 reverse complement scenario
            viral_ngs.illumina.splitcode_demux_fastqs(
                fastq_r1=r1_fastq,
                fastq_r2=r2_fastq,
                samplesheet=samples_n,
                outdir=out_dir,
                runinfo=self.runinfo_xml,
                threads=1
            )

            # Verify expected output BAMs exist (library name format: {sample}.l{library_id}.bam)
            expected_bams = [
                os.path.join(out_dir, 'TestSample1_N.lL1.bam'),
                os.path.join(out_dir, 'TestSample2_N.lL1.bam'),
                os.path.join(out_dir, 'TestSample3_N.lL1.bam')
            ]

            for bam in expected_bams:
                self.assertTrue(os.path.exists(bam), f"Expected output BAM missing: {bam}")

            # Verify read counts using samtools
            # Note: samtools.count() returns total reads (R1 + R2 for paired-end)
            samtools = viral_ngs.core.samtools.SamtoolsTool()

            # TestSample1_N (AAAAAAAA): should have 2 read pairs = 4 total reads
            count1 = int(samtools.count(expected_bams[0]))
            self.assertEqual(count1, 4, "TestSample1_N should have 2 read pairs (4 total reads)")

            # TestSample2_N (CCCCCCCC): should have 2 read pairs = 4 total reads
            count2 = int(samtools.count(expected_bams[1]))
            self.assertEqual(count2, 4, "TestSample2_N should have 2 read pairs (4 total reads)")

            # TestSample3_N (GGGGTTTT): should have 1 read pair = 2 total reads
            count3 = int(samtools.count(expected_bams[2]))
            self.assertEqual(count3, 2, "TestSample3_N should have 1 read pair (2 total reads)")

            # Verify demux metrics exist and indicate success (not "no_3bc_match" or "no_match")
            metrics_file = os.path.join(out_dir, 'demux_metrics.json')
            self.assertTrue(os.path.exists(metrics_file))

            with open(metrics_file, 'r') as f:
                metrics = json.load(f)

            # Should NOT have demux_type indicating failure
            demux_type = metrics.get('demux_type', '')
            self.assertNotIn('no_3bc_match', demux_type,
                           "Should successfully demux, not fail with no_3bc_match")
            self.assertNotIn('no_match', demux_type,
                           "Should successfully demux, not fail with no_match")

        finally:
            shutil.rmtree(out_dir)

    def test_no_barcode_match_produces_zero_bams(self):
        """
        Test that when FASTQ barcodes don't match any samplesheet entry,
        zero BAMs are produced but metrics files are still generated.

        This tests the behavior change where we emit zero BAMs instead of
        an empty BAM when there's no barcode match.
        """
        out_dir = tempfile.mkdtemp()

        try:
            # Create test FASTQ files with barcodes that don't match the samplesheet
            # The samplesheet has entries for ATCGATCG+GCTAGCTA, CTGATCGT+TAGATCGC, GGAATTCC+CCGGAATT
            # We'll use AAAAAAAA+TTTTTTTT which uses valid DNA chars but matches none of them
            nonmatch_r1 = os.path.join(out_dir, 'NonMatch_S99_L001_R1_001.fastq.gz')
            nonmatch_r2 = os.path.join(out_dir, 'NonMatch_S99_L001_R2_001.fastq.gz')

            # Create R1 FASTQ with non-matching barcodes
            with gzip.open(nonmatch_r1, 'wt') as f:
                f.write("@TEST001:1:TESTFC01:1:1101:1000:2000 1:N:0:AAAAAAAA+TTTTTTTT\n")
                f.write("ACGTACGTACGTACGT\n")
                f.write("+\n")
                f.write("IIIIIIIIIIIIIIII\n")

            # Create R2 FASTQ
            with gzip.open(nonmatch_r2, 'wt') as f:
                f.write("@TEST001:1:TESTFC01:1:1101:1000:2000 2:N:0:AAAAAAAA+TTTTTTTT\n")
                f.write("TGCATGCATGCATGCA\n")
                f.write("+\n")
                f.write("IIIIIIIIIIIIIIII\n")

            # Run splitcode_demux_fastqs - should not raise an exception
            viral_ngs.illumina.splitcode_demux_fastqs(
                fastq_r1=nonmatch_r1,
                fastq_r2=nonmatch_r2,
                samplesheet=self.samples_3bc,
                outdir=out_dir,
                threads=1
            )

            # Verify NO BAM files were created (zero BAMs for no match)
            bam_files = [f for f in os.listdir(out_dir) if f.endswith('.bam')]
            self.assertEqual(len(bam_files), 0,
                           f"Expected zero BAM files for no barcode match, found: {bam_files}")

            # Verify metrics files ARE created
            metrics_file = os.path.join(out_dir, 'demux_metrics.json')
            self.assertTrue(os.path.exists(metrics_file),
                          "demux_metrics.json should be created even with no match")

            picard_metrics_file = os.path.join(out_dir, 'demux_metrics_picard-style.txt')
            self.assertTrue(os.path.exists(picard_metrics_file),
                          "demux_metrics_picard-style.txt should be created even with no match")

            # Verify metrics indicate no_barcode_match
            with open(metrics_file, 'r') as f:
                metrics = json.load(f)

            demux_type = metrics.get('demux_type', '')
            self.assertIn('no_barcode_match', demux_type,
                        f"demux_type should indicate no_barcode_match, got: {demux_type}")

            # Verify read_count is 0
            samples = metrics.get('samples', {})
            for sample_name, sample_info in samples.items():
                self.assertEqual(sample_info.get('read_count'), 0,
                               f"Sample {sample_name} should have 0 reads")

        finally:
            shutil.rmtree(out_dir)

    def test_append_run_id_3bc(self):
        """
        Test that append_run_id=True produces BAM filenames with flowcell and lane.

        Expected output format: {sample}.l{library_id}.{flowcell}.{lane}.bam
        Example: TestSample1.lL1.TESTFC01.1.bam
        """
        out_dir = tempfile.mkdtemp()

        try:
            viral_ngs.illumina.splitcode_demux_fastqs(
                fastq_r1=self.r1_fastq,
                fastq_r2=self.r2_fastq,
                samplesheet=self.samples_3bc,
                outdir=out_dir,
                runinfo=self.runinfo_xml,
                append_run_id=True,
                threads=1
            )

            # Verify BAM filenames include flowcell and lane
            # TESTFC01 is the flowcell from RunInfo.xml, lane 1 from FASTQ filename
            expected_bams = [
                os.path.join(out_dir, 'TestSample1.lL1.TESTFC01.1.bam'),
                os.path.join(out_dir, 'TestSample2.lL1.TESTFC01.1.bam'),
                os.path.join(out_dir, 'TestSample3.lL1.TESTFC01.1.bam'),
            ]

            for bam in expected_bams:
                self.assertTrue(os.path.exists(bam), f"Expected output BAM missing: {bam}")

            # Verify read counts
            samtools = viral_ngs.core.samtools.SamtoolsTool()
            sample1_pairs = samtools.count(expected_bams[0]) // 2
            sample2_pairs = samtools.count(expected_bams[1]) // 2
            sample3_pairs = samtools.count(expected_bams[2]) // 2

            self.assertEqual(sample1_pairs, 100, "TestSample1 should have 100 read pairs")
            self.assertEqual(sample2_pairs, 75, "TestSample2 should have 75 read pairs")
            self.assertEqual(sample3_pairs, 50, "TestSample3 should have 50 read pairs")

        finally:
            shutil.rmtree(out_dir)

    def test_append_run_id_2bc(self):
        """
        Test that append_run_id=True works for 2-barcode samples.

        Expected output format: {sample}.l{library_id}.{flowcell}.{lane}.bam
        Example: TestSampleNoSplitcode.lL3.TESTFC01.1.bam
        """
        out_dir = tempfile.mkdtemp()

        try:
            # Use Pool 3 files which have 2-barcode sample (no barcode_3)
            r1_fastq = os.path.join(self.input_dir, 'TestPool3_S3_L001_R1_001.fastq.gz')
            r2_fastq = os.path.join(self.input_dir, 'TestPool3_S3_L001_R2_001.fastq.gz')

            viral_ngs.illumina.splitcode_demux_fastqs(
                fastq_r1=r1_fastq,
                fastq_r2=r2_fastq,
                samplesheet=self.samples_3bc,
                outdir=out_dir,
                runinfo=self.runinfo_xml,
                append_run_id=True,
                threads=1
            )

            # Verify BAM filename includes flowcell and lane
            expected_bam = os.path.join(out_dir, 'TestSampleNoSplitcode.lL3.TESTFC01.1.bam')
            self.assertTrue(os.path.exists(expected_bam),
                           f"Expected output BAM missing: {expected_bam}")

            # Verify all 80 reads are in the output BAM
            samtools = viral_ngs.core.samtools.SamtoolsTool()
            read_pairs = samtools.count(expected_bam) // 2
            self.assertEqual(read_pairs, 80, "All 80 read pairs should be present")

        finally:
            shutil.rmtree(out_dir)

    def test_append_run_id_requires_flowcell(self):
        """
        Test that append_run_id=True without flowcell raises ValueError.
        """
        out_dir = tempfile.mkdtemp()

        try:
            with self.assertRaises(ValueError) as context:
                viral_ngs.illumina.splitcode_demux_fastqs(
                    fastq_r1=self.r1_fastq,
                    fastq_r2=self.r2_fastq,
                    samplesheet=self.samples_3bc,
                    outdir=out_dir,
                    # No runinfo and no flowcell_id
                    append_run_id=True,
                    threads=1
                )

            self.assertIn('flowcell', str(context.exception).lower(),
                         "Error should mention flowcell requirement")

        finally:
            shutil.rmtree(out_dir)

    # ------------------------------------------------------------------
    # No-lane-splitting FASTQ names (issue #1113)
    #
    # DRAGEN omits the _L00N_ token when the run is not lane-split, which is
    # always the case on a single-lane flowcell. The fixture RunInfo.xml here
    # already declares LaneCount="1", so it is exactly that situation; only the
    # filenames differ. The fixtures are copied under new names rather than
    # committed twice, since the name is the only thing under test.
    # ------------------------------------------------------------------

    def _stage_fastqs(self, r1_name, r2_name, src_r1=None, src_r2=None):
        """Copy the fixture FASTQ pair into a fresh temp dir under new names.

        Returns (staged_dir, r1_path, r2_path); the caller removes staged_dir.
        """
        staged_dir = tempfile.mkdtemp()
        r1 = os.path.join(staged_dir, r1_name)
        r2 = os.path.join(staged_dir, r2_name)
        shutil.copy(src_r1 or self.r1_fastq, r1)
        shutil.copy(src_r2 or self.r2_fastq, r2)
        return staged_dir, r1, r2

    def _runinfo_with_lane_count(self, dest_dir, lane_count):
        """Write a copy of the fixture RunInfo.xml with a different LaneCount."""
        with open(self.runinfo_xml, 'rt') as inf:
            xml_text = inf.read()
        self.assertIn('LaneCount="1"', xml_text)
        path = os.path.join(dest_dir, f'RunInfo_lanecount{lane_count}.xml')
        with open(path, 'wt') as outf:
            outf.write(xml_text.replace('LaneCount="1"', f'LaneCount="{lane_count}"'))
        return path

    def test_lane_from_filename_wins_over_runinfo(self):
        """Test that a lane in the filename is used verbatim, not inferred.

        The fixture RunInfo says LaneCount=1, so an implementation that derives
        the lane from RunInfo instead of only falling back to it would produce
        lane 1 here and be wrong. Every other fixture in this class is L001,
        which makes that mistake invisible.
        """
        out_dir = tempfile.mkdtemp()
        staged_dir, r1, r2 = self._stage_fastqs(
            'TestPool1_S1_L002_R1_001.fastq.gz', 'TestPool1_S1_L002_R2_001.fastq.gz')

        try:
            viral_ngs.illumina.splitcode_demux_fastqs(
                fastq_r1=r1,
                fastq_r2=r2,
                samplesheet=self.samples_3bc,
                outdir=out_dir,
                runinfo=self.runinfo_xml,
                append_run_id=True,
                threads=1
            )

            self.assertTrue(os.path.exists(os.path.join(out_dir, 'TestSample1.lL1.TESTFC01.2.bam')),
                            f"lane 2 from the filename should win; got {sorted(os.listdir(out_dir))}")

        finally:
            shutil.rmtree(out_dir)
            shutil.rmtree(staged_dir)

    def test_nolane_names_with_runinfo(self):
        """Test lane-less FASTQ names on a single-lane flowcell.

        Output must be indistinguishable from the lane-split run of the same
        flowcell (compare test_append_run_id_3bc).
        """
        out_dir = tempfile.mkdtemp()
        staged_dir, r1, r2 = self._stage_fastqs(
            'TestPool1_S1_R1_001.fastq.gz', 'TestPool1_S1_R2_001.fastq.gz')

        try:
            viral_ngs.illumina.splitcode_demux_fastqs(
                fastq_r1=r1,
                fastq_r2=r2,
                samplesheet=self.samples_3bc,
                outdir=out_dir,
                runinfo=self.runinfo_xml,
                append_run_id=True,
                threads=1
            )

            expected_bams = [
                os.path.join(out_dir, 'TestSample1.lL1.TESTFC01.1.bam'),
                os.path.join(out_dir, 'TestSample2.lL1.TESTFC01.1.bam'),
                os.path.join(out_dir, 'TestSample3.lL1.TESTFC01.1.bam'),
            ]
            for bam in expected_bams:
                self.assertTrue(os.path.exists(bam),
                                f"Expected output BAM missing: {bam}; got {sorted(os.listdir(out_dir))}")

            samtools = viral_ngs.core.samtools.SamtoolsTool()
            self.assertEqual(samtools.count(expected_bams[0]) // 2, 100)
            self.assertEqual(samtools.count(expected_bams[1]) // 2, 75)
            self.assertEqual(samtools.count(expected_bams[2]) // 2, 50)

        finally:
            shutil.rmtree(out_dir)
            shutil.rmtree(staged_dir)

    def test_nolane_names_without_runinfo(self):
        """Test lane-less names with no RunInfo to prove the lane count.

        Without RunInfo the lane is genuinely unknown, so it falls back to the
        0 sentinel this codebase already uses for an unspecified lane.
        """
        out_dir = tempfile.mkdtemp()
        staged_dir, r1, r2 = self._stage_fastqs(
            'TestPool1_S1_R1_001.fastq.gz', 'TestPool1_S1_R2_001.fastq.gz')

        try:
            viral_ngs.illumina.splitcode_demux_fastqs(
                fastq_r1=r1,
                fastq_r2=r2,
                samplesheet=self.samples_3bc,
                outdir=out_dir,
                # no runinfo: flowcell supplied directly, lane unknowable
                flowcell_id='TESTFC01',
                append_run_id=True,
                threads=1
            )

            self.assertTrue(os.path.exists(os.path.join(out_dir, 'TestSample1.lL1.TESTFC01.0.bam')),
                            f"expected lane 0 fallback; got {sorted(os.listdir(out_dir))}")

        finally:
            shutil.rmtree(out_dir)
            shutil.rmtree(staged_dir)

    def test_nolane_multilane_runinfo_resolves_to_zero(self):
        """Test lane-less names on a multi-lane flowcell.

        No lane splitting on a 4-lane flowcell means the FASTQ spans all of
        them, so no single lane number is correct and 0 means "all/unknown".
        """
        out_dir = tempfile.mkdtemp()
        staged_dir, r1, r2 = self._stage_fastqs(
            'TestPool1_S1_R1_001.fastq.gz', 'TestPool1_S1_R2_001.fastq.gz')

        try:
            runinfo_4lane = self._runinfo_with_lane_count(staged_dir, 4)

            viral_ngs.illumina.splitcode_demux_fastqs(
                fastq_r1=r1,
                fastq_r2=r2,
                samplesheet=self.samples_3bc,
                outdir=out_dir,
                runinfo=runinfo_4lane,
                append_run_id=True,
                threads=1
            )

            self.assertTrue(os.path.exists(os.path.join(out_dir, 'TestSample1.lL1.TESTFC01.0.bam')),
                            f"expected lane 0 on a 4-lane flowcell; got {sorted(os.listdir(out_dir))}")

        finally:
            shutil.rmtree(out_dir)
            shutil.rmtree(staged_dir)

    def test_nolane_runinfo_missing_flowcell_layout(self):
        """Test lane-less names against a RunInfo.xml with no FlowcellLayout.

        Hand-rolled minimal RunInfo.xml files are common (the --runinfo help
        calls it optional metadata), and they work today because this command
        never reads FlowcellLayout. Resolving a missing lane must not turn that
        into a crash.
        """
        out_dir = tempfile.mkdtemp()
        staged_dir, r1, r2 = self._stage_fastqs(
            'TestPool1_S1_R1_001.fastq.gz', 'TestPool1_S1_R2_001.fastq.gz')

        try:
            minimal_runinfo = os.path.join(staged_dir, 'RunInfo_minimal.xml')
            with open(minimal_runinfo, 'wt') as outf:
                outf.write(
                    '<?xml version="1.0"?>\n'
                    '<RunInfo Version="6">\n'
                    '  <Run Id="250101_TEST_0001_BTESTFC01" Number="1">\n'
                    '    <Flowcell>TESTFC01</Flowcell>\n'
                    '    <Instrument>TEST001</Instrument>\n'
                    '    <Date>2025-01-01T10:00:00Z</Date>\n'
                    '    <Reads>\n'
                    '      <Read Number="1" NumCycles="50" IsIndexedRead="N" IsReverseComplement="N"/>\n'
                    '      <Read Number="2" NumCycles="8" IsIndexedRead="Y" IsReverseComplement="N"/>\n'
                    '      <Read Number="3" NumCycles="8" IsIndexedRead="Y" IsReverseComplement="Y"/>\n'
                    '      <Read Number="4" NumCycles="50" IsIndexedRead="N" IsReverseComplement="N"/>\n'
                    '    </Reads>\n'
                    '  </Run>\n'
                    '</RunInfo>\n'
                )

            viral_ngs.illumina.splitcode_demux_fastqs(
                fastq_r1=r1,
                fastq_r2=r2,
                samplesheet=self.samples_3bc,
                outdir=out_dir,
                runinfo=minimal_runinfo,
                append_run_id=True,
                threads=1
            )

            self.assertTrue(os.path.exists(os.path.join(out_dir, 'TestSample1.lL1.TESTFC01.0.bam')),
                            f"expected lane 0 fallback; got {sorted(os.listdir(out_dir))}")

        finally:
            shutil.rmtree(out_dir)
            shutil.rmtree(staged_dir)

    def test_nolane_metadata_lane_field(self):
        """Test the lane field in metadata JSON for lane-less FASTQ names."""
        out_dir = tempfile.mkdtemp()
        staged_dir, r1, r2 = self._stage_fastqs(
            'TestPool1_S1_R1_001.fastq.gz', 'TestPool1_S1_R2_001.fastq.gz')

        try:
            out_meta_by_sample = os.path.join(out_dir, 'meta_by_sample.json')
            out_meta_by_filename = os.path.join(out_dir, 'meta_by_filename.json')

            viral_ngs.illumina.splitcode_demux_fastqs(
                fastq_r1=r1,
                fastq_r2=r2,
                samplesheet=self.samples_3bc,
                outdir=out_dir,
                runinfo=self.runinfo_xml,
                append_run_id=True,
                out_meta_by_sample=out_meta_by_sample,
                out_meta_by_filename=out_meta_by_filename,
                threads=1
            )

            with open(out_meta_by_sample, 'rt') as f:
                meta_by_sample = json.load(f)
            with open(out_meta_by_filename, 'rt') as f:
                meta_by_filename = json.load(f)

            self.assertTrue(meta_by_sample)
            for sample_name, metadata in meta_by_sample.items():
                self.assertEqual(metadata['lane'], '1',
                                 f"{sample_name} lane should be resolved to '1' on a single-lane flowcell")

            # the meta_by_filename keys must still match the BAM basenames
            for run_id in meta_by_filename:
                self.assertTrue(os.path.exists(os.path.join(out_dir, run_id + '.bam')),
                                f"no BAM matching metadata key {run_id}")

            # an unresolved lane would show up as the literal string 'None' somewhere
            self.assertNotIn('None', json.dumps(meta_by_sample))
            self.assertNotIn('None', json.dumps(meta_by_filename))

        finally:
            shutil.rmtree(out_dir)
            shutil.rmtree(staged_dir)

    def test_nolane_platform_unit_in_bam_header(self):
        """Test the read-group PLATFORM_UNIT for lane-less names (3-barcode path)."""
        out_dir = tempfile.mkdtemp()
        staged_dir, r1, r2 = self._stage_fastqs(
            'TestPool1_S1_R1_001.fastq.gz', 'TestPool1_S1_R2_001.fastq.gz')

        try:
            viral_ngs.illumina.splitcode_demux_fastqs(
                fastq_r1=r1,
                fastq_r2=r2,
                samplesheet=self.samples_3bc,
                outdir=out_dir,
                runinfo=self.runinfo_xml,
                append_run_id=True,
                threads=1
            )

            bam = os.path.join(out_dir, 'TestSample1.lL1.TESTFC01.1.bam')
            self.assertTrue(os.path.exists(bam))

            with pysam.AlignmentFile(bam, 'rb', check_sq=False) as samfile:
                read_groups = samfile.header.to_dict()['RG']
            self.assertEqual(read_groups[0]['PU'], 'TESTFC01.1.ATCGATCG-GCTAGCTA-AAAAAAAA')

        finally:
            shutil.rmtree(out_dir)
            shutil.rmtree(staged_dir)

    def test_nolane_2bc_bypass(self):
        """Test lane-less names through the 2-barcode direct-conversion path.

        The 2-barcode branch bypasses splitcode entirely and builds its own
        read group, so it needs the resolved lane independently of the
        3-barcode path.
        """
        out_dir = tempfile.mkdtemp()
        staged_dir, r1, r2 = self._stage_fastqs(
            'TestPool3_S3_R1_001.fastq.gz', 'TestPool3_S3_R2_001.fastq.gz',
            src_r1=os.path.join(self.input_dir, 'TestPool3_S3_L001_R1_001.fastq.gz'),
            src_r2=os.path.join(self.input_dir, 'TestPool3_S3_L001_R2_001.fastq.gz'))

        try:
            viral_ngs.illumina.splitcode_demux_fastqs(
                fastq_r1=r1,
                fastq_r2=r2,
                samplesheet=self.samples_3bc,
                outdir=out_dir,
                runinfo=self.runinfo_xml,
                append_run_id=True,
                threads=1
            )

            bam = os.path.join(out_dir, 'TestSampleNoSplitcode.lL3.TESTFC01.1.bam')
            self.assertTrue(os.path.exists(bam),
                            f"Expected output BAM missing: {bam}; got {sorted(os.listdir(out_dir))}")

            samtools = viral_ngs.core.samtools.SamtoolsTool()
            self.assertEqual(samtools.count(bam) // 2, 80)

            with pysam.AlignmentFile(bam, 'rb', check_sq=False) as samfile:
                read_groups = samfile.header.to_dict()['RG']
            self.assertEqual(read_groups[0]['PU'], 'TESTFC01.1.GGAATTCC-CCGGAATT')

        finally:
            shutil.rmtree(out_dir)
            shutil.rmtree(staged_dir)

    def test_nolane_via_parser(self):
        """CLI round-trip for lane-less FASTQ names (the path real users hit)."""
        out_dir = tempfile.mkdtemp()
        staged_dir, r1, r2 = self._stage_fastqs(
            'TestPool1_S1_R1_001.fastq.gz', 'TestPool1_S1_R2_001.fastq.gz')

        try:
            parser = viral_ngs.illumina.parser_splitcode_demux_fastqs(argparse.ArgumentParser())
            args = parser.parse_args([
                '--fastq_r1', r1,
                '--fastq_r2', r2,
                '--samplesheet', self.samples_3bc,
                '--runinfo', self.runinfo_xml,
                '--outdir', out_dir,
                '--append_run_id',
            ])
            args.func_main(args)

            self.assertTrue(os.path.exists(os.path.join(out_dir, 'TestSample1.lL1.TESTFC01.1.bam')),
                            f"got {sorted(os.listdir(out_dir))}")

        finally:
            shutil.rmtree(out_dir)
            shutil.rmtree(staged_dir)


    def test_splitcode_demux_fastqs_metadata_output(self):
        """
        Test that splitcode_demux_fastqs generates metadata JSON files when requested.

        Verifies:
        - meta_by_sample.json is created when --out_meta_by_sample is provided
        - meta_by_filename.json is created when --out_meta_by_filename is provided
        - Both JSONs contain the expected sample metadata structure
        """
        out_dir = tempfile.mkdtemp()

        try:
            out_meta_by_sample = os.path.join(out_dir, 'meta_by_sample.json')
            out_meta_by_filename = os.path.join(out_dir, 'meta_by_filename.json')

            viral_ngs.illumina.splitcode_demux_fastqs(
                fastq_r1=self.r1_fastq,
                fastq_r2=self.r2_fastq,
                samplesheet=self.samples_3bc,
                outdir=out_dir,
                runinfo=self.runinfo_xml,
                append_run_id=True,
                out_meta_by_sample=out_meta_by_sample,
                out_meta_by_filename=out_meta_by_filename,
                threads=1
            )

            # Verify both JSON files are created
            self.assertTrue(os.path.exists(out_meta_by_sample),
                           "meta_by_sample.json should be created")
            self.assertTrue(os.path.exists(out_meta_by_filename),
                           "meta_by_filename.json should be created")

            # Verify meta_by_sample.json structure
            with open(out_meta_by_sample, 'r') as f:
                meta_by_sample = json.load(f)

            # Should have entries for matched samples
            self.assertIsInstance(meta_by_sample, dict)
            self.assertGreater(len(meta_by_sample), 0, "meta_by_sample should have entries")

            # Each entry should have required fields
            for sample_name, metadata in meta_by_sample.items():
                self.assertIn('sample', metadata)
                self.assertIn('lane', metadata)
                self.assertIn('run', metadata)

            # Verify meta_by_filename.json structure
            with open(out_meta_by_filename, 'r') as f:
                meta_by_filename = json.load(f)

            self.assertIsInstance(meta_by_filename, dict)
            self.assertGreater(len(meta_by_filename), 0, "meta_by_filename should have entries")

        finally:
            shutil.rmtree(out_dir)

    def test_splitcode_demux_fastqs_metadata_lane_from_fastq(self):
        """
        Test that metadata lane field uses actual lane from FASTQ filename.

        This is the critical fix: the lane value should come from the FASTQ filename
        (e.g., L001 -> lane=1) and NOT be a default value like 0.

        Test FASTQ: TestPool1_S1_L001_R1_001.fastq.gz (lane=1)
        """
        out_dir = tempfile.mkdtemp()

        try:
            out_meta_by_sample = os.path.join(out_dir, 'meta_by_sample.json')

            viral_ngs.illumina.splitcode_demux_fastqs(
                fastq_r1=self.r1_fastq,  # TestPool1_S1_L001_R1_001.fastq.gz
                fastq_r2=self.r2_fastq,
                samplesheet=self.samples_3bc,
                outdir=out_dir,
                runinfo=self.runinfo_xml,
                append_run_id=True,
                out_meta_by_sample=out_meta_by_sample,
                threads=1
            )

            with open(out_meta_by_sample, 'r') as f:
                meta_by_sample = json.load(f)

            # All samples should have lane=1 (from L001 in filename)
            for sample_name, metadata in meta_by_sample.items():
                self.assertEqual(metadata['lane'], '1',
                               f"Sample {sample_name} lane should be '1' from FASTQ filename, not '0'")

        finally:
            shutil.rmtree(out_dir)

    def test_splitcode_demux_fastqs_metadata_run_matches_bam(self):
        """
        Test that metadata 'run' field matches BAM filenames when append_run_id=True.

        This is the core fix for the metadata mismatch bug:
        - BAM filename: {sample}.l{library_id}.{flowcell}.{lane}.bam
        - Metadata 'run' field should match: {sample}.l{library_id}.{flowcell}.{lane}

        The metadata 'run' field is used as the key in meta_by_filename.json.
        """
        out_dir = tempfile.mkdtemp()

        try:
            out_meta_by_filename = os.path.join(out_dir, 'meta_by_filename.json')

            viral_ngs.illumina.splitcode_demux_fastqs(
                fastq_r1=self.r1_fastq,
                fastq_r2=self.r2_fastq,
                samplesheet=self.samples_3bc,
                outdir=out_dir,
                runinfo=self.runinfo_xml,
                append_run_id=True,
                out_meta_by_filename=out_meta_by_filename,
                threads=1
            )

            with open(out_meta_by_filename, 'r') as f:
                meta_by_filename = json.load(f)

            # Get list of output BAMs
            bam_files = [f for f in os.listdir(out_dir) if f.endswith('.bam')]
            self.assertGreater(len(bam_files), 0, "Should have output BAMs")

            # For each BAM, verify there's a matching metadata entry
            for bam_file in bam_files:
                bam_basename = bam_file.replace('.bam', '')
                self.assertIn(bam_basename, meta_by_filename,
                             f"meta_by_filename should have key matching BAM basename: {bam_basename}")

        finally:
            shutil.rmtree(out_dir)

    def test_splitcode_demux_fastqs_2bc_metadata(self):
        """
        Test metadata generation for 2-barcode samples (bypass splitcode path).

        2-barcode samples skip splitcode and go directly to FASTQ→BAM conversion.
        Metadata should still be generated correctly with proper lane values.
        """
        out_dir = tempfile.mkdtemp()

        try:
            # Use 2-barcode sample FASTQs
            r1_fastq = os.path.join(self.input_dir, 'TestPool3_S3_L001_R1_001.fastq.gz')
            r2_fastq = os.path.join(self.input_dir, 'TestPool3_S3_L001_R2_001.fastq.gz')

            # Skip if test files don't exist
            if not os.path.exists(r1_fastq) or not os.path.exists(r2_fastq):
                self.skipTest("2-barcode test FASTQs not available")

            out_meta_by_sample = os.path.join(out_dir, 'meta_by_sample.json')
            out_meta_by_filename = os.path.join(out_dir, 'meta_by_filename.json')

            viral_ngs.illumina.splitcode_demux_fastqs(
                fastq_r1=r1_fastq,
                fastq_r2=r2_fastq,
                samplesheet=self.samples_3bc,
                outdir=out_dir,
                runinfo=self.runinfo_xml,
                append_run_id=True,
                out_meta_by_sample=out_meta_by_sample,
                out_meta_by_filename=out_meta_by_filename,
                threads=1
            )

            # Verify metadata files are created for 2-barcode case
            self.assertTrue(os.path.exists(out_meta_by_sample),
                           "meta_by_sample.json should be created for 2-barcode samples")
            self.assertTrue(os.path.exists(out_meta_by_filename),
                           "meta_by_filename.json should be created for 2-barcode samples")

            # Verify lane is correct
            with open(out_meta_by_sample, 'r') as f:
                meta_by_sample = json.load(f)

            for sample_name, metadata in meta_by_sample.items():
                self.assertEqual(metadata['lane'], '1',
                               "Lane should be '1' from FASTQ filename")

        finally:
            shutil.rmtree(out_dir)


class TestMergeDemuxMetrics(TestCaseWithTmp):
    """
    Test suite for merge_demux_metrics entry point.

    Regression tests for issue #127 CLI argument parsing.
    """

    def test_merge_demux_metrics_via_parser(self):
        """
        Test merge_demux_metrics command via argument parser.

        This tests the full CLI code path including:
        - Parser argument processing
        - Argument validation
        - Main function invocation

        Regression test for issue #127 where split_args=True caused
        TypeError with main_merge_demux_metrics(args) signature.
        """
        # Get test input files
        test_dir = viral_ngs.core.file.get_test_path()
        input1 = os.path.join(test_dir, 'input', 'TestIlluminaBarcodeHelper', 'single_index', 'metrics.txt')
        input2 = os.path.join(test_dir, 'input', 'TestIlluminaBarcodeHelper', 'one_correction', 'metrics.txt')

        self.assertTrue(os.path.exists(input1), f"Test input missing: {input1}")
        self.assertTrue(os.path.exists(input2), f"Test input missing: {input2}")

        out_file = viral_ngs.core.file.mkstempfname('.txt')

        try:
            # Call via parser (like CLI does)
            parser = viral_ngs.illumina.parser_merge_demux_metrics(argparse.ArgumentParser())
            args = parser.parse_args([input1, input2, out_file])
            args.func_main(args)

            # Verify output file was created
            self.assertTrue(os.path.exists(out_file), "Merged metrics file should be created")

            # Verify it has content
            with open(out_file, 'r') as f:
                content = f.read()
                self.assertGreater(len(content), 0, "Merged file should have content")

        finally:
            if os.path.exists(out_file):
                os.remove(out_file)
