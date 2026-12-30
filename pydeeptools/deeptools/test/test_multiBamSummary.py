import csv
import math
import os.path
import tempfile

import numpy as np
import numpy.testing as nt
import pytest

import deeptools.multiBamSummary2 as mbs

TEST_DATA = os.path.dirname(os.path.abspath(__file__)) + "/test_data/"
ROOT = TEST_DATA + "test_mbs/"
BAM = ROOT + "test1"
GTF = ROOT + "test.gtf"
BED = ROOT + "test.bed"
BED2 = ROOT + "test2.bed"
BED12 = ROOT + "bed12.bed"
BAMA = ROOT + "testA"
BAMB = ROOT + "testB"
BLACKLIST = ROOT + "blacklist.bed"
BLACKLIST_GZ = ROOT + "blacklist.bed.gz"
GTF2 = ROOT + "test_customids.gtf"
BED_GZ = ROOT + "test.bed.gz"
GTF_GZ = ROOT + "test.gtf.gz"
PAIRED_BAM = TEST_DATA + "paired_chr2L.bam"

def compare_tsv(exp_tsv, obs_tsv, delta=1.0):
    with open(exp_tsv) as e, open(obs_tsv) as o:
        exp = list(csv.reader(e, delimiter="\t"))
        obs = list(csv.reader(o, delimiter="\t"))

    assert len(exp) == len(obs), f"row count differs: {len(exp)} != {len(obs)}"

    for i, (erow, orow) in enumerate(zip(exp, obs)):
        assert len(erow) == len(orow), f"col count differs on row {i}"
        for j, (a, b) in enumerate(zip(erow, orow)):
            try:
                assert math.isclose(float(a), float(b), abs_tol=delta), \
                    f"row {i}, col {j}: {a} != {b}"
            except ValueError:
                a = a.replace('.cram', '').replace('.bam', '')
                b = b.replace('.cram', '').replace('.bam', '')
                assert a == b, f"row {i}, col {j}: {a!r} != {b!r}"

def test_multiBamSummary_bedmode_gtf():
    _, outfile = tempfile.mkstemp(suffix=".npz")
    for fname in ['.bam', '.cram']:
        fname = BAM + fname
        args = f"BED-file --BED {GTF} -b {fname} {fname} -o {outfile}".split()
        mbs.main(args)
        resp = np.load(outfile)
        matrix = resp['matrix']

        nt.assert_allclose(matrix, np.array([[144.0, 144.0],[143.0, 143.0]]))

def test_multiBamSummary_bedmode_bed():
    _, outfile = tempfile.mkstemp(suffix=".npz")
    for fname in ['.bam', '.cram']:
        fname = BAM + fname
        args = f"BED-file --BED {BED} -b {fname} {fname} -o {outfile}".split()
        mbs.main(args)
        resp = np.load(outfile)
        matrix = resp['matrix']

        nt.assert_allclose(matrix,
            np.array(
                [[1.0, 1.0], [144.0, 144.0], [144.0, 144.0], [6.0, 6.0], [143.0, 143.0], [22.0, 22.0], [25.0, 25.0], [1.0, 1.0], [0.0, 0.0]]
            )
        )

def test_multiBamSummary_bedmode_gtf_gz():
    _, outfile = tempfile.mkstemp(suffix=".npz")
    for fname in ['.bam', '.cram']:
        fname = BAM + fname
        args = f"BED-file --BED {GTF_GZ} -b {fname} {fname} -o {outfile}".split()
        mbs.main(args)
        resp = np.load(outfile)
        matrix = resp['matrix']

        nt.assert_allclose(matrix, np.array([[144.0, 144.0],[143.0, 143.0]]))

def test_multiBamSummary_bedmode_bed_gz():
    _, outfile = tempfile.mkstemp(suffix=".npz")
    for fname in ['.bam', '.cram']:
        fname = BAM + fname
        args = f"BED-file --BED {BED_GZ} -b {fname} {fname} -o {outfile}".split()
        mbs.main(args)
        resp = np.load(outfile)
        matrix = resp['matrix']

        nt.assert_allclose(matrix,
            np.array(
                [[1.0, 1.0], [144.0, 144.0], [144.0, 144.0], [6.0, 6.0], [143.0, 143.0], [22.0, 22.0], [25.0, 25.0], [1.0, 1.0], [0.0, 0.0]]
            )
        )

def test_multiBamSummary_bedmode_multibed():
    _, outfile = tempfile.mkstemp(suffix=".npz")
    for fname in ['.bam', '.cram']:
        fname = BAM + fname
        args = f"BED-file --BED {BED} {GTF} {BED} -b {fname} {fname} -o {outfile}".split()
        mbs.main(args)
        resp = np.load(outfile)
        matrix = resp['matrix']

        nt.assert_allclose(matrix,
            np.array(
                [[144.0, 144.0], [1.0, 1.0], [1.0, 1.0], [144.0, 144.0], [144.0, 144.0], [144.0, 144.0], [144.0, 144.0], [143.0, 143.0], [6.0, 6.0], [6.0, 6.0], [143.0, 143.0], [143.0, 143.0], [22.0, 22.0], [22.0, 22.0], [25.0, 25.0], [25.0, 25.0], [1.0, 1.0], [1.0, 1.0], [0.0, 0.0], [0.0, 0.0]]
            )
        )

def test_multiBamSummary_bedmode_diffbam():
    _, outfile = tempfile.mkstemp(suffix=".npz")
    for fname in ['.bam', '.cram']:
        fname1 = BAMA + fname
        fname2 = BAMB + fname
        args = f"BED-file --BED {BED} -b {fname1} {fname2} -o {outfile}".split()
        mbs.main(args)
        resp = np.load(outfile)
        matrix = resp['matrix']

        nt.assert_allclose(matrix,
            np.array(
                [[0.0, 0.0], [2.0, 4.0], [2.0, 4.0], [1.0, 1.0], [2.0, 3.0]]
            )
        )

def test_multiBamSummary_bedmode_labels():
    _, outfile = tempfile.mkstemp(suffix=".npz")
    for fname in ['.bam', '.cram']:
        fname1 = BAMA + fname
        fname2 = BAMB + fname
        args = f"BED-file --BED {BED} -b {fname1} {fname2} -o {outfile} --labels bam_part1 bam2".split()
        mbs.main(args)
        resp = np.load(outfile)
        labels = resp['labels']
        decoded_labels = [bytes(lab).decode('ascii').rstrip('\x00') for lab in labels]

        assert decoded_labels == ['bam_part1', 'bam2']

def test_multiBamSummary_bedmode_smartlabels():
    _, outfile = tempfile.mkstemp(suffix=".npz")
    for fname in ['.bam', '.cram']:
        fname1 = BAMA + fname
        fname2 = BAMB + fname
        args = f"BED-file --BED {BED} -b {fname1} {fname2} -o {outfile} --smartLabels".split()
        mbs.main(args)
        resp = np.load(outfile)
        labels = resp['labels']
        decoded_labels = [bytes(lab).decode('ascii').rstrip('\x00') for lab in labels]

        assert decoded_labels == ['testA', 'testB']

def test_multiBamSummary_bedmode_region():
    _, outfile = tempfile.mkstemp(suffix=".npz")
    for fname in ['.bam', '.cram']:
        fname = BAM + fname
        args = f"BED-file --BED {BED} -b {fname} {fname} -o {outfile} --region 3R:500:1000".split()
        mbs.main(args)
        resp = np.load(outfile)
        matrix = resp['matrix']

        nt.assert_allclose(matrix,
            np.array(
                [[144.0, 144.0], [144.0, 144.0], [143.0, 143.0], [22.0, 22.0], [25.0, 25.0], [1.0, 1.0]]
            )
        )

def test_multiBamSummary_bedmode_blacklist():
    _, outfile = tempfile.mkstemp(suffix=".npz")
    for fname in ['.bam', '.cram']:
        fname = BAM + fname
        args = f"BED-file --BED {BED} -b {fname} {fname} -o {outfile} --blackListFileName {BLACKLIST}".split()
        mbs.main(args)
        resp = np.load(outfile)
        matrix = resp['matrix']

        nt.assert_allclose(matrix,
            np.array(
                [[1.0, 1.0], [59.0, 59.0], [59.0, 59.0], [6.0, 6.0], [58.0, 58.0], [16.0, 16.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0]]
            )
        )

def test_multiBamSummary_bedmode_blacklist_gz():
    _, outfile = tempfile.mkstemp(suffix=".npz")
    for fname in ['.bam', '.cram']:
        fname = BAM + fname
        args = f"BED-file --BED {BED} -b {fname} {fname} -o {outfile} --blackListFileName {BLACKLIST_GZ}".split()
        mbs.main(args)
        resp = np.load(outfile)
        matrix = resp['matrix']

        nt.assert_allclose(matrix,
            np.array(
                [[1.0, 1.0], [59.0, 59.0], [59.0, 59.0], [6.0, 6.0], [58.0, 58.0], [16.0, 16.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0]]
            )
        )

def test_multiBamSummary_bedmode_outcounts_sf():
    exp_count = ROOT + "bedmode_counts.tsv"
    exp_sf = ROOT + "bedmode_sf.txt"

    _, outfile = tempfile.mkstemp(suffix=".npz")
    _, osf = tempfile.mkstemp(suffix=".txt")
    _, ocount = tempfile.mkstemp(suffix=".tsv")
    for fname in ['.bam', '.cram']:
        fname = BAM + fname
        args = f"BED-file --BED {BED} -b {fname} {fname} -o {outfile} --outRawCounts {ocount} --scalingFactors {osf}".split()
        mbs.main(args)
        compare_tsv(exp_count, ocount)
        compare_tsv(exp_sf, osf)

def test_multiBamSummary_bedmode_outcounts_sf2():
    exp_count = ROOT + "bedmode_counts2.tsv"
    exp_sf = ROOT + "bedmode_sf2.txt"

    _, outfile = tempfile.mkstemp(suffix=".npz")
    _, osf = tempfile.mkstemp(suffix=".txt")
    _, ocount = tempfile.mkstemp(suffix=".tsv")
    for fname in ['.bam', '.cram']:
        fname1 = BAMA + fname
        fname2 = BAMB + fname
        args = f"BED-file --BED {BED} -b {fname1} {fname2} -o {outfile} --outRawCounts {ocount} --scalingFactors {osf}".split()
        mbs.main(args)
        compare_tsv(exp_count, ocount)
        compare_tsv(exp_sf, osf)

def test_multiBamSummary_bedmode_center_ext():
    _, outfile = tempfile.mkstemp(suffix=".npz")
    for fname in ['.bam', '.cram']:
        fname = BAM + fname
        args = f"BED-file --BED {BED} -b {fname} {fname} -o {outfile} -e 40 --centerReads".split()
        mbs.main(args)
        resp = np.load(outfile)
        matrix = resp['matrix']

        nt.assert_allclose(matrix,
            np.array(
                [[1.0, 1.0], [144.0, 144.0], [144.0, 144.0], [6.0, 6.0], [143.0, 143.0], [22.0, 22.0], [25.0, 25.0], [1.0, 1.0], [0.0, 0.0]]
            )
        )

def test_multiBamSummary_bedmode_center_ext2():
    _, outfile = tempfile.mkstemp(suffix=".npz")
    for fname in ['.bam', '.cram']:
        fname = BAM + fname
        args = f"BED-file --BED {BED} -b {fname} {fname} -o {outfile} -e 80 --centerReads".split()
        mbs.main(args)
        resp = np.load(outfile)
        matrix = resp['matrix']

        nt.assert_allclose(matrix,
            np.array(
                [[1.0, 1.0], [144.0, 144.0], [144.0, 144.0], [7.0, 7.0], [143.0, 143.0], [23.0, 23.0], [22.0, 22.0], [3.0, 3.0], [0.0, 0.0]]
            )
        )

def test_multiBamSummary_bedmode_center_ext3():
    _, outfile = tempfile.mkstemp(suffix=".npz")
    for fname in ['.bam', '.cram']:
        fname = BAM + fname
        args = f"BED-file --BED {BED} -b {fname} {fname} -o {outfile} -e 150".split()
        mbs.main(args)
        resp = np.load(outfile)
        matrix = resp['matrix']

        nt.assert_allclose(matrix,
            np.array(
                [[3.0, 3.0], [144.0, 144.0], [144.0, 144.0], [16.0, 16.0], [144.0, 144.0], [35.0, 35.0], [41.0, 41.0], [16.0, 16.0], [0.0, 0.0]]
            )
        )

def test_multiBamSummary_bedmode_center_ext4():
    _, outfile = tempfile.mkstemp(suffix=".npz")
    for fname in ['.bam', '.cram']:
        fname = BAM + fname
        args = f"BED-file --BED {BED} -b {fname} {fname} -o {outfile} --centerReads -e 150".split()
        mbs.main(args)
        resp = np.load(outfile)
        matrix = resp['matrix']

        nt.assert_allclose(matrix,
            np.array(
                [[1.0, 1.0], [144.0, 144.0], [144.0, 144.0], [10.0, 10.0], [143.0, 143.0], [23.0, 23.0], [23.0, 23.0], [5.0, 5.0], [0.0, 0.0]]
            )
        )

def test_multiBamSummary_gtf_customids():
    _, outfile = tempfile.mkstemp(suffix=".npz")
    for fname in ['.bam', '.cram']:
        fname = BAM + fname
        args = (
            f"BED-file --BED {GTF2} -b {fname} {fname} -o {outfile} "
            "--transcriptID mRNA --exonID CDS --transcript_id_designator ID"
        ).split()
        mbs.main(args)
        resp = np.load(outfile)
        matrix = resp['matrix']

        nt.assert_allclose(matrix, np.array([[144.0, 144.0], [143.0, 143.0]]))

def test_multiBamSummary_gtf_customids_metagene():
    _, outfile = tempfile.mkstemp(suffix=".npz")
    for fname in ['.bam', '.cram']:
        fname = BAM + fname
        args = (
            f"BED-file --BED {GTF2} -b {fname} {fname} -o {outfile} --metagene "
            "--transcriptID mRNA --exonID CDS --transcript_id_designator ID"
        ).split()
        mbs.main(args)
        resp = np.load(outfile)
        matrix = resp['matrix']

        nt.assert_allclose(matrix, np.array([[25.0, 25.0], [31.0, 31.0]]))

def test_multiBamSummary_bedmode_readfilters():
    _, outfile = tempfile.mkstemp(suffix=".npz")
    for fname in ['.bam', '.cram']:
        fname = BAM + fname
        args = (
            f"BED-file --BED {BED2} -b {fname} {fname} -o {outfile} "
            "--samFlagInclude 16 --samFlagExclude 1024 "
            "--minFragmentLength 40 --maxFragmentLength 60 "
            "--minMappingQuality 20"
        ).split()
        mbs.main(args)
        resp = np.load(outfile)
        matrix = resp['matrix']
        nt.assert_allclose(matrix, np.array([[36.0, 36.0], [36.0, 36.0]]))

def test_multiBamSummary_bedmode_gtfmg():
    _, outfile = tempfile.mkstemp(suffix=".npz")
    for fname in ['.bam', '.cram']:
        fname = BAM + fname
        args = (
            f"BED-file --BED {GTF} -b {fname} {fname} -o {outfile} "
            "--metagene "
        ).split()
        mbs.main(args)
        resp = np.load(outfile)
        matrix = resp['matrix']
        nt.assert_allclose(matrix, np.array([[25.0, 25.0], [31.0, 31.0]]))

def test_multiBamSummary_bedmode_bed12mg():
    _, outfile = tempfile.mkstemp(suffix=".npz")
    for fname in ['.bam', '.cram']:
        fname = BAM + fname
        args = (
            f"BED-file --BED {BED12} -b {fname} {fname} -o {outfile} "
            "--metagene "
        ).split()
        mbs.main(args)
        resp = np.load(outfile)
        matrix = resp['matrix']
        nt.assert_allclose(matrix, np.array([[25.0, 25.0], [31.0, 31.0]]))

def test_multiBamSummary_binmode():
    _, outfile = tempfile.mkstemp(suffix=".npz")
    for fname in ['.bam', '.cram']:
        fname = BAM + fname
        args = (
            f"bins --binSize 10 -b {fname} {fname} -o {outfile}"
        ).split()
        mbs.main(args)
        resp = np.load(outfile)
        matrix = resp['matrix']
        nt.assert_allclose(matrix, np.array(
            [[1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [0.0, 0.0], [1.0, 1.0], [2.0, 2.0], [3.0, 3.0], [3.0, 3.0], [4.0, 4.0], [4.0, 4.0], [4.0, 4.0], [4.0, 4.0], [7.0, 7.0], [10.0, 10.0], [17.0, 17.0], [21.0, 21.0], [21.0, 21.0], [20.0, 20.0], [17.0, 17.0], [17.0, 17.0], [12.0, 12.0], [8.0, 8.0], [7.0, 7.0], [8.0, 8.0], [8.0, 8.0], [7.0, 7.0], [5.0, 5.0], [6.0, 6.0], [6.0, 6.0], [5.0, 5.0], [4.0, 4.0], [5.0, 5.0], [4.0, 4.0], [3.0, 3.0], [4.0, 4.0], [6.0, 6.0], [8.0, 8.0], [8.0, 8.0], [10.0, 10.0], [12.0, 12.0], [13.0, 13.0], [13.0, 13.0], [12.0, 12.0], [11.0, 11.0], [10.0, 10.0], [9.0, 9.0], [7.0, 7.0], [6.0, 6.0], [5.0, 5.0], [5.0, 5.0], [5.0, 5.0], [6.0, 6.0], [6.0, 6.0], [5.0, 5.0], [9.0, 9.0], [10.0, 10.0], [10.0, 10.0], [14.0, 14.0], [14.0, 14.0], [14.0, 14.0], [11.0, 11.0], [8.0, 8.0], [10.0, 10.0], [5.0, 5.0], [6.0, 6.0], [8.0, 8.0], [8.0, 8.0], [11.0, 11.0], [9.0, 9.0], [15.0, 15.0], [14.0, 14.0], [12.0, 12.0], [13.0, 13.0], [12.0, 12.0], [13.0, 13.0], [6.0, 6.0], [6.0, 6.0], [6.0, 6.0], [4.0, 4.0], [3.0, 3.0], [1.0, 1.0], [3.0, 3.0], [5.0, 5.0], [15.0, 15.0], [22.0, 22.0], [23.0, 23.0], [26.0, 26.0], [25.0, 25.0], [26.0, 26.0], [18.0, 18.0], [11.0, 11.0], [9.0, 9.0], [6.0, 6.0], [6.0, 6.0], [3.0, 3.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0]]
        ))

def test_multiBamSummary_binmode2():
    _, outfile = tempfile.mkstemp(suffix=".npz")
    for fname in ['.bam', '.cram']:
        fname = BAM + fname
        args = (
            f"bins --binSize 18 -b {fname} {fname} -o {outfile}"
        ).split()
        mbs.main(args)
        resp = np.load(outfile)
        matrix = resp['matrix']
        nt.assert_allclose(matrix, np.array(
            [[1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [2.0, 2.0], [3.0, 3.0], [4.0, 4.0], [4.0, 4.0], [8.0, 8.0], [18.0, 18.0], [22.0, 22.0], [21.0, 21.0], [19.0, 19.0], [10.0, 10.0], [8.0, 8.0], [9.0, 9.0], [6.0, 6.0], [6.0, 6.0], [8.0, 8.0], [5.0, 5.0], [4.0, 4.0], [8.0, 8.0], [9.0, 9.0], [12.0, 12.0], [15.0, 15.0], [14.0, 14.0], [11.0, 11.0], [7.0, 7.0], [6.0, 6.0], [5.0, 5.0], [6.0, 6.0], [8.0, 8.0], [12.0, 12.0], [14.0, 14.0], [14.0, 14.0], [11.0, 11.0], [11.0, 11.0], [6.0, 6.0], [9.0, 9.0], [12.0, 12.0], [15.0, 15.0], [15.0, 15.0], [14.0, 14.0], [12.0, 12.0], [6.0, 6.0], [5.0, 5.0], [3.0, 3.0], [5.0, 5.0], [22.0, 22.0], [26.0, 26.0], [27.0, 27.0], [18.0, 18.0], [9.0, 9.0], [6.0, 6.0], [3.0, 3.0], [1.0, 1.0], [1.0, 1.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0]]
        ))

def test_multiBamSummary_binmode3():
    _, outfile = tempfile.mkstemp(suffix=".npz")
    for fname in ['.bam', '.cram']:
        fname = BAM + fname
        args = (
            f"bins --binSize 18 --distanceBetweenBins 3 -b {fname} {fname} -o {outfile}"
        ).split()
        mbs.main(args)
        resp = np.load(outfile)
        matrix = resp['matrix']
        nt.assert_allclose(matrix, np.array(
            [[1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [3.0, 3.0], [4.0, 4.0], [4.0, 4.0], [8.0, 8.0], [20.0, 20.0], [21.0, 21.0], [19.0, 19.0], [12.0, 12.0], [8.0, 8.0], [9.0, 9.0], [6.0, 6.0], [6.0, 6.0], [6.0, 6.0], [3.0, 3.0], [8.0, 8.0], [9.0, 9.0], [14.0, 14.0], [14.0, 14.0], [12.0, 12.0], [9.0, 9.0], [6.0, 6.0], [6.0, 6.0], [6.0, 6.0], [10.0, 10.0], [14.0, 14.0], [14.0, 14.0], [11.0, 11.0], [11.0, 11.0], [8.0, 8.0], [12.0, 12.0], [15.0, 15.0], [14.0, 14.0], [14.0, 14.0], [8.0, 8.0], [6.0, 6.0], [3.0, 3.0], [3.0, 3.0], [21.0, 21.0], [26.0, 26.0], [28.0, 28.0], [17.0, 17.0], [7.0, 7.0], [4.0, 4.0], [1.0, 1.0], [1.0, 1.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0]]
        ))

def test_multiBamSummary_binmode_labels():
    _, outfile = tempfile.mkstemp(suffix=".npz")
    for fname in ['.bam', '.cram']:
        fname1 = BAMA + fname
        fname2 = BAMB + fname
        args = f"bins --binSize 10 -b {fname1} {fname2} -o {outfile} --labels bam_part1 bam2".split()
        mbs.main(args)
        resp = np.load(outfile)
        labels = resp['labels']
        decoded_labels = [bytes(lab).decode('ascii').rstrip('\x00') for lab in labels]

        assert decoded_labels == ['bam_part1', 'bam2']

def test_multiBamSummary_binmode_smartlabels():
    _, outfile = tempfile.mkstemp(suffix=".npz")
    for fname in ['.bam', '.cram']:
        fname1 = BAMA + fname
        fname2 = BAMB + fname
        args = f"bins --binSize 10 -b {fname1} {fname2} -o {outfile} --smartLabels".split()
        mbs.main(args)
        resp = np.load(outfile)
        labels = resp['labels']
        decoded_labels = [bytes(lab).decode('ascii').rstrip('\x00') for lab in labels]

        assert decoded_labels == ['testA', 'testB']

def test_multiBamSummary_binmode_region():
    _, outfile = tempfile.mkstemp(suffix=".npz")
    for fname in ['.bam', '.cram']:
        fname = BAM + fname
        args = f"bins --binSize 10 -b {fname} {fname} -o {outfile} --region 3R:500:1000 ".split()
        mbs.main(args)
        resp = np.load(outfile)
        matrix = resp['matrix']
        nt.assert_allclose(matrix, np.array(
            [[6.0, 6.0], [5.0, 5.0], [5.0, 5.0], [5.0, 5.0], [6.0, 6.0], [6.0, 6.0], [5.0, 5.0], [9.0, 9.0], [10.0, 10.0], [10.0, 10.0], [14.0, 14.0], [14.0, 14.0], [14.0, 14.0], [11.0, 11.0], [8.0, 8.0], [10.0, 10.0], [5.0, 5.0], [6.0, 6.0], [8.0, 8.0], [8.0, 8.0], [11.0, 11.0], [9.0, 9.0], [15.0, 15.0], [14.0, 14.0], [12.0, 12.0], [13.0, 13.0], [12.0, 12.0], [13.0, 13.0], [6.0, 6.0], [6.0, 6.0], [6.0, 6.0], [4.0, 4.0], [3.0, 3.0], [1.0, 1.0], [3.0, 3.0], [5.0, 5.0], [15.0, 15.0], [22.0, 22.0], [23.0, 23.0], [26.0, 26.0], [25.0, 25.0], [26.0, 26.0], [18.0, 18.0], [11.0, 11.0], [9.0, 9.0], [6.0, 6.0], [6.0, 6.0], [3.0, 3.0], [1.0, 1.0], [1.0, 1.0]]
        ))

def test_multiBamSummary_binmode_blacklist():
    _, outfile = tempfile.mkstemp(suffix=".npz")
    for fname in ['.bam', '.cram']:
        fname = BAM + fname
        args = f"bins --binSize 10 -b {fname} {fname} -o {outfile} --blackListFileName {BLACKLIST} ".split()
        mbs.main(args)
        resp = np.load(outfile)
        matrix = resp['matrix']
        nt.assert_allclose(matrix, np.array(
            [[1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [0.0, 0.0], [1.0, 1.0], [2.0, 2.0], [3.0, 3.0], [3.0, 3.0], [4.0, 4.0], [4.0, 4.0], [4.0, 4.0], [4.0, 4.0], [7.0, 7.0], [10.0, 10.0], [17.0, 17.0], [21.0, 21.0], [21.0, 21.0], [20.0, 20.0], [17.0, 17.0], [17.0, 17.0], [12.0, 12.0], [8.0, 8.0], [7.0, 7.0], [8.0, 8.0], [8.0, 8.0], [7.0, 7.0], [5.0, 5.0], [6.0, 6.0], [6.0, 6.0], [5.0, 5.0], [4.0, 4.0], [5.0, 5.0], [4.0, 4.0], [3.0, 3.0], [4.0, 4.0], [6.0, 6.0], [8.0, 8.0], [8.0, 8.0], [10.0, 10.0], [12.0, 12.0], [13.0, 13.0], [13.0, 13.0], [11.0, 11.0], [8.0, 8.0], [6.0, 6.0], [4.0, 4.0], [2.0, 2.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0]]
        ))

def test_multiBamSummary_binmode_outcounts_sf():
    exp_count = ROOT + "binmode_counts.tsv"
    exp_sf = ROOT + "binmode_sf.txt"

    _, outfile = tempfile.mkstemp(suffix=".npz")
    _, osf = tempfile.mkstemp(suffix=".txt")
    _, ocount = tempfile.mkstemp(suffix=".tsv")
    for fname in ['.bam', '.cram']:
        fname = BAM + fname
        args = f"bins --binSize 10 -b {fname} {fname} -o {outfile} --outRawCounts {ocount} --scalingFactors {osf}".split()
        mbs.main(args)
        compare_tsv(exp_count, ocount)
        compare_tsv(exp_sf, osf)

def test_multiBamSummary_binmode_outcounts_sf2():
    exp_count = ROOT + "binmode_counts2.tsv"
    exp_sf = ROOT + "binmode_sf2.txt"

    _, outfile = tempfile.mkstemp(suffix=".npz")
    _, osf = tempfile.mkstemp(suffix=".txt")
    _, ocount = tempfile.mkstemp(suffix=".tsv")
    for fname in ['.bam', '.cram']:
        fname1 = BAMA + fname
        fname2 = BAMB + fname
        args = f"bins --binSize 10 -b {fname1} {fname2} -o {outfile} --outRawCounts {ocount} --scalingFactors {osf}".split()
        mbs.main(args)
        compare_tsv(exp_count, ocount)
        compare_tsv(exp_sf, osf)

def test_multiBamSummary_binmode_center_ext():
    _, outfile = tempfile.mkstemp(suffix=".npz")
    for fname in ['.bam', '.cram']:
        fname = BAM + fname
        args = f"bins --binSize 10 -b {fname} {fname} -o {outfile} --centerReads --extendReads 20 ".split()
        mbs.main(args)
        resp = np.load(outfile)
        matrix = resp['matrix']
        nt.assert_allclose(matrix, np.array(
            [[1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [0.0, 0.0], [1.0, 1.0], [2.0, 2.0], [3.0, 3.0], [3.0, 3.0], [4.0, 4.0], [4.0, 4.0], [4.0, 4.0], [4.0, 4.0], [7.0, 7.0], [10.0, 10.0], [17.0, 17.0], [21.0, 21.0], [21.0, 21.0], [20.0, 20.0], [17.0, 17.0], [17.0, 17.0], [12.0, 12.0], [8.0, 8.0], [7.0, 7.0], [8.0, 8.0], [8.0, 8.0], [7.0, 7.0], [5.0, 5.0], [6.0, 6.0], [6.0, 6.0], [5.0, 5.0], [4.0, 4.0], [5.0, 5.0], [4.0, 4.0], [3.0, 3.0], [4.0, 4.0], [6.0, 6.0], [8.0, 8.0], [8.0, 8.0], [10.0, 10.0], [12.0, 12.0], [13.0, 13.0], [13.0, 13.0], [12.0, 12.0], [11.0, 11.0], [10.0, 10.0], [9.0, 9.0], [7.0, 7.0], [6.0, 6.0], [5.0, 5.0], [5.0, 5.0], [5.0, 5.0], [6.0, 6.0], [6.0, 6.0], [5.0, 5.0], [9.0, 9.0], [10.0, 10.0], [10.0, 10.0], [14.0, 14.0], [14.0, 14.0], [14.0, 14.0], [11.0, 11.0], [8.0, 8.0], [10.0, 10.0], [5.0, 5.0], [6.0, 6.0], [8.0, 8.0], [8.0, 8.0], [11.0, 11.0], [9.0, 9.0], [15.0, 15.0], [14.0, 14.0], [12.0, 12.0], [13.0, 13.0], [12.0, 12.0], [13.0, 13.0], [6.0, 6.0], [6.0, 6.0], [6.0, 6.0], [4.0, 4.0], [3.0, 3.0], [1.0, 1.0], [3.0, 3.0], [5.0, 5.0], [15.0, 15.0], [22.0, 22.0], [23.0, 23.0], [26.0, 26.0], [25.0, 25.0], [26.0, 26.0], [18.0, 18.0], [11.0, 11.0], [9.0, 9.0], [6.0, 6.0], [6.0, 6.0], [3.0, 3.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0]]
        ))

def test_multiBamSummary_binmode_center_ext2():
    _, outfile = tempfile.mkstemp(suffix=".npz")
    for fname in ['.bam', '.cram']:
        fname = BAM + fname
        args = f"bins --binSize 10 -b {fname} {fname} -o {outfile} --centerReads --extendReads 80 ".split()
        mbs.main(args)
        resp = np.load(outfile)
        matrix = resp['matrix']
        nt.assert_allclose(matrix, np.array(
            [[0.0, 0.0], [0.0, 0.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [2.0, 2.0], [2.0, 2.0], [2.0, 2.0], [1.0, 1.0], [2.0, 2.0], [3.0, 3.0], [3.0, 3.0], [3.0, 3.0], [4.0, 4.0], [6.0, 6.0], [7.0, 7.0], [10.0, 10.0], [11.0, 11.0], [18.0, 18.0], [20.0, 20.0], [19.0, 19.0], [18.0, 18.0], [16.0, 16.0], [16.0, 16.0], [11.0, 11.0], [9.0, 9.0], [8.0, 8.0], [9.0, 9.0], [7.0, 7.0], [7.0, 7.0], [5.0, 5.0], [5.0, 5.0], [8.0, 8.0], [6.0, 6.0], [6.0, 6.0], [4.0, 4.0], [4.0, 4.0], [4.0, 4.0], [4.0, 4.0], [7.0, 7.0], [8.0, 8.0], [10.0, 10.0], [10.0, 10.0], [11.0, 11.0], [11.0, 11.0], [9.0, 9.0], [10.0, 10.0], [10.0, 10.0], [11.0, 11.0], [10.0, 10.0], [8.0, 8.0], [8.0, 8.0], [8.0, 8.0], [6.0, 6.0], [5.0, 5.0], [7.0, 7.0], [7.0, 7.0], [7.0, 7.0], [6.0, 6.0], [9.0, 9.0], [11.0, 11.0], [11.0, 11.0], [12.0, 12.0], [12.0, 12.0], [12.0, 12.0], [9.0, 9.0], [9.0, 9.0], [9.0, 9.0], [7.0, 7.0], [6.0, 6.0], [5.0, 5.0], [9.0, 9.0], [10.0, 10.0], [11.0, 11.0], [13.0, 13.0], [15.0, 15.0], [16.0, 16.0], [12.0, 12.0], [11.0, 11.0], [7.0, 7.0], [5.0, 5.0], [3.0, 3.0], [2.0, 2.0], [3.0, 3.0], [1.0, 1.0], [12.0, 12.0], [16.0, 16.0], [20.0, 20.0], [25.0, 25.0], [26.0, 26.0], [28.0, 28.0], [18.0, 18.0], [15.0, 15.0], [12.0, 12.0], [8.0, 8.0], [7.0, 7.0], [5.0, 5.0], [4.0, 4.0], [3.0, 3.0], [2.0, 2.0], [1.0, 1.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0]]
        ))

def test_multiBamSummary_binmode_center_ext3():
    _, outfile = tempfile.mkstemp(suffix=".npz")
    for fname in ['.bam', '.cram']:
        fname = BAM + fname
        args = f"bins --binSize 10 -b {fname} {fname} -o {outfile} --extendReads 150 ".split()
        mbs.main(args)
        resp = np.load(outfile)
        matrix = resp['matrix']
        nt.assert_allclose(matrix, np.array(
            [[2.0, 2.0], [2.0, 2.0], [2.0, 2.0], [3.0, 3.0], [3.0, 3.0], [3.0, 3.0], [5.0, 5.0], [7.0, 7.0], [9.0, 9.0], [11.0, 11.0], [11.0, 11.0], [12.0, 12.0], [13.0, 13.0], [14.0, 14.0], [15.0, 15.0], [18.0, 18.0], [19.0, 19.0], [26.0, 26.0], [30.0, 30.0], [30.0, 30.0], [30.0, 30.0], [30.0, 30.0], [31.0, 31.0], [30.0, 30.0], [31.0, 31.0], [29.0, 29.0], [29.0, 29.0], [29.0, 29.0], [29.0, 29.0], [29.0, 29.0], [31.0, 31.0], [29.0, 29.0], [25.0, 25.0], [21.0, 21.0], [17.0, 17.0], [17.0, 17.0], [17.0, 17.0], [18.0, 18.0], [18.0, 18.0], [18.0, 18.0], [17.0, 17.0], [18.0, 18.0], [21.0, 21.0], [23.0, 23.0], [24.0, 24.0], [23.0, 23.0], [22.0, 22.0], [24.0, 24.0], [23.0, 23.0], [24.0, 24.0], [26.0, 26.0], [25.0, 25.0], [25.0, 25.0], [24.0, 24.0], [23.0, 23.0], [23.0, 23.0], [22.0, 22.0], [23.0, 23.0], [25.0, 25.0], [22.0, 22.0], [23.0, 23.0], [23.0, 23.0], [23.0, 23.0], [20.0, 20.0], [20.0, 20.0], [21.0, 21.0], [22.0, 22.0], [22.0, 22.0], [22.0, 22.0], [22.0, 22.0], [24.0, 24.0], [24.0, 24.0], [28.0, 28.0], [26.0, 26.0], [21.0, 21.0], [22.0, 22.0], [27.0, 27.0], [31.0, 31.0], [31.0, 31.0], [32.0, 32.0], [33.0, 33.0], [32.0, 32.0], [31.0, 31.0], [31.0, 31.0], [33.0, 33.0], [34.0, 34.0], [31.0, 31.0], [37.0, 37.0], [32.0, 32.0], [34.0, 34.0], [34.0, 34.0], [34.0, 34.0], [27.0, 27.0], [23.0, 23.0], [21.0, 21.0], [20.0, 20.0], [19.0, 19.0], [17.0, 17.0], [16.0, 16.0], [15.0, 15.0], [14.0, 14.0], [12.0, 12.0], [10.0, 10.0], [5.0, 5.0], [4.0, 4.0], [3.0, 3.0], [3.0, 3.0], [2.0, 2.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0]]
        ))

def test_multiBamSummary_binmode_center_ext4():
    _, outfile = tempfile.mkstemp(suffix=".npz")
    for fname in ['.bam', '.cram']:
        fname = BAM + fname
        args = f"bins --binSize 10 -b {fname} {fname} -o {outfile} --centerReads --extendReads 150 ".split()
        mbs.main(args)
        resp = np.load(outfile)
        matrix = resp['matrix']
        nt.assert_allclose(matrix, np.array(
            [[0.0, 0.0], [0.0, 0.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [2.0, 2.0], [2.0, 2.0], [2.0, 2.0], [2.0, 2.0], [2.0, 2.0], [3.0, 3.0], [3.0, 3.0], [5.0, 5.0], [7.0, 7.0], [8.0, 8.0], [8.0, 8.0], [8.0, 8.0], [8.0, 8.0], [8.0, 8.0], [7.0, 7.0], [8.0, 8.0], [13.0, 13.0], [16.0, 16.0], [19.0, 19.0], [18.0, 18.0], [17.0, 17.0], [15.0, 15.0], [12.0, 12.0], [9.0, 9.0], [8.0, 8.0], [7.0, 7.0], [7.0, 7.0], [7.0, 7.0], [7.0, 7.0], [7.0, 7.0], [7.0, 7.0], [8.0, 8.0], [9.0, 9.0], [8.0, 8.0], [6.0, 6.0], [6.0, 6.0], [3.0, 3.0], [4.0, 4.0], [5.0, 5.0], [6.0, 6.0], [8.0, 8.0], [8.0, 8.0], [11.0, 11.0], [12.0, 12.0], [13.0, 13.0], [12.0, 12.0], [12.0, 12.0], [14.0, 14.0], [11.0, 11.0], [9.0, 9.0], [8.0, 8.0], [8.0, 8.0], [6.0, 6.0], [4.0, 4.0], [5.0, 5.0], [5.0, 5.0], [4.0, 4.0], [6.0, 6.0], [11.0, 11.0], [10.0, 10.0], [13.0, 13.0], [12.0, 12.0], [13.0, 13.0], [11.0, 11.0], [6.0, 6.0], [9.0, 9.0], [7.0, 7.0], [7.0, 7.0], [5.0, 5.0], [6.0, 6.0], [10.0, 10.0], [7.0, 7.0], [10.0, 10.0], [10.0, 10.0], [10.0, 10.0], [10.0, 10.0], [15.0, 15.0], [19.0, 19.0], [16.0, 16.0], [17.0, 17.0], [18.0, 18.0], [19.0, 19.0], [11.0, 11.0], [8.0, 8.0], [7.0, 7.0], [8.0, 8.0], [9.0, 9.0], [12.0, 12.0], [12.0, 12.0], [12.0, 12.0], [11.0, 11.0], [10.0, 10.0], [10.0, 10.0], [5.0, 5.0], [4.0, 4.0], [3.0, 3.0], [3.0, 3.0], [2.0, 2.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0]]
        ))

def test_multiBamSummary_binmode_readfilters():
    _, outfile = tempfile.mkstemp(suffix=".npz")
    for fname in ['.bam', '.cram']:
        fname = BAM + fname
        args = (
            f"bins --binSize 5 -b {fname} {fname} -o {outfile} "
            "--samFlagInclude 16 --samFlagExclude 1024 "
            "--minFragmentLength 40 --maxFragmentLength 60 "
            "--minMappingQuality 20"
        ).split()
        mbs.main(args)
        resp = np.load(outfile)
        matrix = resp['matrix']
        nt.assert_allclose(matrix, np.array(
            [[0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [2.0, 2.0], [2.0, 2.0], [2.0, 2.0], [3.0, 3.0], [3.0, 3.0], [3.0, 3.0], [3.0, 3.0], [4.0, 4.0], [4.0, 4.0], [4.0, 4.0], [4.0, 4.0], [3.0, 3.0], [3.0, 3.0], [3.0, 3.0], [3.0, 3.0], [3.0, 3.0], [5.0, 5.0], [4.0, 4.0], [3.0, 3.0], [3.0, 3.0], [3.0, 3.0], [3.0, 3.0], [3.0, 3.0], [3.0, 3.0], [3.0, 3.0], [2.0, 2.0], [3.0, 3.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [2.0, 2.0], [2.0, 2.0], [2.0, 2.0], [2.0, 2.0], [2.0, 2.0], [2.0, 2.0], [2.0, 2.0], [2.0, 2.0], [2.0, 2.0], [3.0, 3.0], [3.0, 3.0], [2.0, 2.0], [4.0, 4.0], [4.0, 4.0], [5.0, 5.0], [5.0, 5.0], [5.0, 5.0], [5.0, 5.0], [5.0, 5.0], [5.0, 5.0], [4.0, 4.0], [4.0, 4.0], [3.0, 3.0], [1.0, 1.0], [1.0, 1.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [2.0, 2.0], [2.0, 2.0], [2.0, 2.0], [3.0, 3.0], [3.0, 3.0], [3.0, 3.0], [3.0, 3.0], [2.0, 2.0], [2.0, 2.0], [3.0, 3.0], [3.0, 3.0], [2.0, 2.0], [2.0, 2.0], [2.0, 2.0], [1.0, 1.0], [2.0, 2.0], [3.0, 3.0], [3.0, 3.0], [3.0, 3.0], [3.0, 3.0], [2.0, 2.0], [2.0, 2.0], [2.0, 2.0], [2.0, 2.0], [2.0, 2.0], [2.0, 2.0], [1.0, 1.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [2.0, 2.0], [2.0, 2.0], [2.0, 2.0], [2.0, 2.0], [2.0, 2.0], [2.0, 2.0], [2.0, 2.0], [2.0, 2.0], [2.0, 2.0], [2.0, 2.0], [2.0, 2.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [5.0, 5.0], [5.0, 5.0], [7.0, 7.0], [8.0, 8.0], [8.0, 8.0], [9.0, 9.0], [9.0, 9.0], [10.0, 10.0], [10.0, 10.0], [10.0, 10.0], [11.0, 11.0], [6.0, 6.0], [6.0, 6.0], [4.0, 4.0], [3.0, 3.0], [3.0, 3.0], [2.0, 2.0], [2.0, 2.0], [1.0, 1.0], [1.0, 1.0], [2.0, 2.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0]]
        ))

def test_multiBamSummary_metagene_overlapping_exons(tmp_path):
    # Issue 1537: testA has two reads on 3R:100-200. Grouped by gene_id, an exon shared by
    # two transcripts must not count them twice.
    gtf = tmp_path / "gene.gtf"
    gtf.write_text("".join(
        f'3R\ttest\t{feature}\t101\t200\t.\t+\t.\tgene_id "gene"; transcript_id "{tx}";\n'
        for tx in ("tx1", "tx2") for feature in ("transcript", "exon")
    ))
    outfile = tmp_path / "out.npz"
    mbs.main(["BED-file", "-b", BAMA + ".bam", BAMA + ".bam", "--BED", str(gtf), "-o", str(outfile),
              "--metagene", "--transcript_id_designator", "gene_id"])
    nt.assert_allclose(np.load(outfile)['matrix'], [[2.0, 2.0]])


@pytest.mark.parametrize("extra", [
    pytest.param([], id="default"),
    pytest.param(["--extendReads", "60"], id="extend"),
    pytest.param(["--extendReads", "60", "--centerReads"], id="extend_center"),
])
@pytest.mark.parametrize(("exons", "expected"), [
    pytest.param([(10, 50)], 1, id="one_exon"),
    pytest.param([(10, 30), (40, 50)], 1, id="two_exons"),
    pytest.param([(10, 15), (20, 30), (40, 50)], 1, id="three_exons"),
    # The read skips 30-40 (10N), so it is fetched for 32-38 without covering it.
    pytest.param([(32, 38), (40, 50)], 1, id="first_exon_in_read_gap"),
    pytest.param([(100, 120), (140, 150)], 0, id="no_read"),
])
def test_multiBamSummary_metagene_spliced_read(tmp_path, exons, expected, extra):
    # testA has a single read on chr_cigar, spliced into 10-30 and 40-50. It should count once,
    # however many exons it covers.
    gtf = tmp_path / "gene.gtf"
    features = [("transcript", exons[0][0], exons[-1][1])] + [("exon", s, e) for s, e in exons]
    gtf.write_text("".join(
        f'chr_cigar\ttest\t{feature}\t{start + 1}\t{end}\t.\t+\t.\ttranscript_id "tx";\n'
        for feature, start, end in features
    ))
    outfile = tmp_path / "out.npz"
    mbs.main(["BED-file", "-b", BAMA + ".bam", BAMA + ".bam", "--BED", str(gtf), "-o", str(outfile),
              "--metagene", *extra])
    nt.assert_allclose(np.load(outfile)['matrix'], [[expected, expected]])


@pytest.mark.parametrize("extra", [[], ["--metagene"]])
def test_multiBamSummary_region_inside_intron(tmp_path, extra):
    # The read on chr_cigar has an intron at 30-40, so it does not cover 32-38.
    gtf = tmp_path / "gene.gtf"
    gtf.write_text("".join(
        f'chr_cigar\ttest\t{feature}\t33\t38\t.\t+\t.\ttranscript_id "tx";\n'
        for feature in ("transcript", "exon")
    ))
    outfile = tmp_path / "out.npz"
    mbs.main(["BED-file", "-b", BAMA + ".bam", BAMA + ".bam", "--BED", str(gtf), "-o", str(outfile), *extra])
    nt.assert_allclose(np.load(outfile)['matrix'], [[0, 0]])


@pytest.mark.parametrize("mode", [["bins", "--binSize", "10"], ["BED-file", "--BED", BED]])
def test_multiBamSummary_centerReads_without_extendReads(tmp_path, mode):
    # Without a fragment length there is nothing to center, reads should count as usual.
    matrices = []
    for extra in ([], ["--centerReads"]):
        outfile = tmp_path / "out.npz"
        mbs.main([*mode, "-b", BAM + ".bam", BAM + ".bam", "-o", str(outfile), *extra])
        matrices.append(np.load(outfile)['matrix'])
    assert matrices[0].sum() > 0
    nt.assert_array_equal(matrices[0], matrices[1])


@pytest.mark.parametrize("extra", [[], ["--centerReads"]])
def test_multiBamSummary_extendReads_same_counts_in_bins_and_bed(tmp_path, extra):
    # A fragment can cover a region that neither of its mates is close to.
    # The region ends within the last bin, reads after it must not be counted there.
    bed = tmp_path / "bins.bed"
    bed.write_text("".join(f"chr2L\t{start}\t{min(start + 100, 9950)}\n" for start in range(0, 9950, 100)))
    matrices = []
    for mode in (["bins", "--binSize", "100", "--region", "chr2L:0:9950"], ["BED-file", "--BED", str(bed)]):
        outfile = tmp_path / "out.npz"
        mbs.main([*mode, "-b", PAIRED_BAM, PAIRED_BAM, "-o", str(outfile), "--extendReads", "150", *extra])
        matrices.append(np.load(outfile)['matrix'])
    assert matrices[0].shape == (100, 2)
    assert matrices[0].sum() > 0
    nt.assert_array_equal(matrices[0], matrices[1])


def test_multiBamSummary_extendReads_counts_at_region_edges(tmp_path):
    # Reads outside of --region can reach into it once they are extended.
    def count(region):
        outfile = tmp_path / "out.npz"
        mbs.main(["bins", "--binSize", "100", "--region", region, "-b", PAIRED_BAM, PAIRED_BAM,
                  "-o", str(outfile), "--extendReads", "150"])
        return np.load(outfile)['matrix']
    whole = count("chr2L:0:10000")
    parts = [count(region) for region in ("chr2L:0:3000", "chr2L:3000:7000", "chr2L:7000:10000")]
    nt.assert_array_equal(np.concatenate(parts), whole)
