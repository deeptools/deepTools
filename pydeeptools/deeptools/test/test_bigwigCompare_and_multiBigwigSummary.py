import os.path
import tempfile
from os import unlink

import numpy as np
import numpy.testing as nt
import pyBigWig
import pytest

import deeptools.bigwigCompare as bwComp
import deeptools.multiBigwigSummary as bwCorr

ROOT = os.path.dirname(os.path.abspath(__file__)) + "/test_data/"
BIGWIG_A = ROOT + "testA_skipNAs.bw"
BIGWIG_B = ROOT + "testB_skipNAs.bw"
BIGWIG_C = ROOT + "test1.bw.bw"


"""
The distribution of reads for the bam file is:

              0                              100                           200
              |------------------------------------------------------------|
testA.bam  3R                                ==============>
                                                            <==============


testB.bam  3R                 <==============               ==============>
                                             ==============>
                                                            ==============>

The resulting bigwig files are as follows:

testA_skipNas:
    3R      100     200     1
    chr_cigar       0       50      2

testB_skipNas:
    3R      50      150     1
    3R      150     200     2
"""


def test_bigwigCompare():
    _, outfile = tempfile.mkstemp(suffix=".bg")
    args = f"-b1 {BIGWIG_A} -b2 {BIGWIG_B} -o {outfile} --operation add --outFileFormat bedgraph".split()
    bwComp.main(args)
    with open(outfile, 'r') as _foo:
        resp = _foo.readlines()
    expected = ['3R\t0\t50\t0\n', '3R\t50\t100\t1\n', '3R\t100\t150\t2\n', '3R\t150\t200\t3\n']
    assert f"{resp}" == f"{expected}", f"{resp} != {expected}"
    unlink(outfile)


def test_bigwigCompare_skipnas():
    _, outfile = tempfile.mkstemp(suffix=".bg")
    args = f"-b1 {BIGWIG_A} -b2 {BIGWIG_B} -o {outfile} --operation add --skipNAs " \
           "--outFileFormat bedgraph".split()
    bwComp.main(args)
    with open(outfile, 'r') as _foo:
        resp = _foo.readlines()
    expected = ['3R\t100\t150\t2\n', '3R\t150\t200\t3\n']
    assert f"{resp}" == f"{expected}", f"{resp} != {expected}"
    unlink(outfile)


def test_bigwigCompare_skipnas_partially_covered_bins(tmp_path):
    # Single base scores, as in methylation data: no bin is fully covered.
    sparse = str(tmp_path / "sparse.bw")
    with pyBigWig.open(sparse, "w") as bw:
        bw.addHeader([("chr1", 200)])
        bw.addEntries(["chr1"] * 3, [10, 30, 120], ends=[11, 31, 121], values=[0.5, 1.0, 0.25])

    args = ["-b1", sparse, "-b2", sparse, "--operation", "mean", "--binSize", "50", "--skipNAs"]
    bedgraph = tmp_path / "out.bg"
    bwComp.main(args + ["--outFileFormat", "bedgraph", "-o", str(bedgraph)])
    assert bedgraph.read_text() == "chr1\t0\t50\t0.75\nchr1\t100\t150\t0.25\n"

    bigwig = str(tmp_path / "out.bw")
    bwComp.main(args + ["-o", bigwig])
    with pyBigWig.open(bigwig) as bw:
        assert bw.intervals("chr1") == ((0, 50, 0.75), (100, 150, 0.25))


def test_bigwigCompare_skipZeroOverZero():
    _, outfile = tempfile.mkstemp(suffix=".bg")
    args = f"-b1 {BIGWIG_A} -b2 {BIGWIG_A} -o {outfile} --skipZeroOverZero --pseudocount 1 3 --outFileFormat bedgraph".split()
    bwComp.main(args)
    with open(outfile, 'r') as _foo:
        resp = _foo.readlines()
    expected = ['3R\t100\t200\t-1\n', 'chr_cigar\t0\t50\t-0.736966\n']
    assert f"{resp}" == f"{expected}", f"{resp} != {expected}"
    unlink(outfile)


def test_bigwigCompare_keeps_final_zero_difference(tmp_path):
    # The input means at 100 bp are [1, 2] and [1, 2].
    args = [
        "-b1", ROOT + "testA.bw", "-b2", ROOT + "testB.bw",
        "--operation", "subtract", "--binSize", "100", "--outFileFormat", "bedgraph",
    ]
    fixed = tmp_path / "fixed.bg"
    bwComp.main(args + ["--fixedStep", "-o", str(fixed)])
    assert fixed.read_text() == "3R\t0\t100\t0\n3R\t100\t200\t0\n"

    merged = tmp_path / "merged.bg"
    bwComp.main(args + ["-o", str(merged)])
    assert merged.read_text() == "3R\t0\t200\t0\n"


@pytest.mark.parametrize(("operation", "expected"), [
    ("subtract", "3R\t50\t100\t-2\n3R\t150\t200\t-2\n"),
    ("add", "3R\t50\t100\t0\n3R\t150\t200\t0\n"),
])
def test_bigwigCompare_skipZeroOverZero_keeps_opposing_scores(tmp_path, operation, expected):
    # Derive two signed tracks from the fixtures: A-B is [0, -1, 0, -1] and
    # B-A is [0, 1, 0, 1] in 50 bp bins. Only the all-zero bins may be skipped.
    signed = {}
    for name, b1, b2 in (("a_minus_b", BIGWIG_A, BIGWIG_B), ("b_minus_a", BIGWIG_B, BIGWIG_A)):
        signed[name] = tmp_path / f"{name}.bw"
        bwComp.main(["-b1", b1, "-b2", b2, "--operation", "subtract",
                     "--binSize", "50", "-o", str(signed[name])])

    output = tmp_path / "out.bg"
    bwComp.main(["-b1", str(signed["a_minus_b"]), "-b2", str(signed["b_minus_a"]),
                 "--operation", operation, "--binSize", "50", "--skipZeroOverZero",
                 "--outFileFormat", "bedgraph", "-o", str(output)])
    assert output.read_text() == expected


def test_multiBigwigSummary():
    _, outfile = tempfile.mkstemp(suffix=".npz")
    args = f"bins -b {BIGWIG_A} {BIGWIG_B} --binSize 50 -o {outfile}".split()
    bwCorr.main(args)
    resp = np.load(outfile)
    matrix = resp['matrix']
    labels = resp['labels']
    nt.assert_equal(matrix, np.array([[np.nan, np.nan],
                                      [np.nan, 1.],
                                      [1., 1.],
                                      [1., 2.]]))
    nt.assert_equal(labels, ['testA_skipNAs.bw', 'testB_skipNAs.bw'])
    unlink(outfile)


def test_multiBigwigSummary_outrawcounts():
    """
    Test multiBigwigSummary raw counts output
    """
    _, nullfile = tempfile.mkstemp(suffix=".npz")
    _, outfile = tempfile.mkstemp(suffix=".txt")
    args = f"bins -b {BIGWIG_A} {BIGWIG_B} --binSize 50 -o {nullfile} --outRawCounts {outfile} ".split()
    bwCorr.main(args)
    with open(outfile, 'r') as _foo:
        resp = _foo.read()
    expected = """#'chr'	'start'	'end'	'testA_skipNAs.bw'	'testB_skipNAs.bw'
3R	0	50	nan	nan
3R	50	100	nan	1.0
3R	100	150	1.0	1.0
3R	150	200	1.0	2.0
"""
    assert f"{resp}" == f"{expected}", f"{resp} != {expected}"
    unlink(outfile)
    unlink(nullfile)


def test_multiBigwigSummary_gtf():
    _, outfile = tempfile.mkstemp(suffix=".npz")
    args = f"BED-file -b {BIGWIG_C} {BIGWIG_C} --BED {ROOT}/test.gtf -o {outfile}".split()
    bwCorr.main(args)
    resp = np.load(outfile)
    matrix = resp['matrix']
    labels = resp['labels']
    nt.assert_equal(labels, ['test1.bw.bw', 'test1.bw.bw'])
    nt.assert_allclose(matrix, np.array([[27.475, 27.475],
                                         [27.31248719, 27.31248719]]))
    unlink(outfile)


def test_multiBigwigSummary_metagene():
    _, outfile = tempfile.mkstemp(suffix=".npz")
    args = f"BED-file --metagene -b {BIGWIG_C} {BIGWIG_C} --BED {ROOT}/test.gtf -o {outfile}".split()
    bwCorr.main(args)
    resp = np.load(outfile)
    matrix = resp['matrix']
    labels = resp['labels']
    nt.assert_equal(labels, ['test1.bw.bw', 'test1.bw.bw'])
    nt.assert_allclose(matrix, np.array([[20.28956028, 20.28956028],
                                         [22.1923501, 22.1923501]]))
    unlink(outfile)
