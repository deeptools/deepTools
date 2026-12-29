import filecmp
import os
from tempfile import NamedTemporaryFile

import pysam
import pytest
from matplotlib.testing.compare import compare_images

import deeptools.plotEnrichment
import deeptools.utilities

__author__ = 'Bjoern'


TEST_DATA = os.path.dirname(os.path.abspath(__file__)) + "/test_data/"
ROOT = os.path.dirname(os.path.abspath(__file__)) + "/test_plotEnrichment/"

# Headroom for anti-aliasing/text-hinting drift between matplotlib patch
# versions (e.g. 3.10.x vs 3.11.x render identical plots with slightly
# different sub-pixel edges); see matplotlib_defaults.py.
tolerance = 20


def run_plotEnrichment(extra_args=None):
    """Run plotEnrichment and return generated plot and count files."""

    with (
        NamedTemporaryFile(
            suffix='.png',
            prefix='deeptools_testfile_',
            delete=False
        ) as plotfile,
        NamedTemporaryFile(
            suffix='.tab',
            prefix='deeptools_testfile_',
            delete=False
        ) as txtfile,
    ):
        args = (
            f"--bamfiles {TEST_DATA}test1.bam "
            f"{TEST_DATA}test2.bam "
            f"--BED {TEST_DATA}test.gtf "
            f"--plotFile {plotfile.name} "
            f"--plotFileFormat png "
            f"--outRawCounts {txtfile.name}"
        ).split()

        if extra_args:
            args.extend(extra_args)

        deeptools.plotEnrichment.main(args)

        return plotfile.name, txtfile.name


def cleanup(*files):
    for f in files:
        if os.path.exists(f):
            os.remove(f)


def test_plotEnrichment_default():
    """Test default plotEnrichment output and raw counts."""

    plotfile, txtfile = run_plotEnrichment()

    try:
        assert filecmp.cmp(
            os.path.join(ROOT, "outRawCounts_default.tabular"),
            txtfile
        ) is True

        res = compare_images(
            os.path.join(ROOT, "plotEnrichment_defaults.png"),
            plotfile,
            tolerance
        )

        assert res is None, res

    finally:
        cleanup(plotfile, txtfile)


def test_plotEnrichment_ggplot():
    """Test plotEnrichment output with --ggplot."""

    plotfile, txtfile = run_plotEnrichment(
        ["--ggplot"]
    )

    try:
        res = compare_images(
            os.path.join(ROOT, "plotEnrichment_ggplot.png"),
            plotfile,
            tolerance
        )

        assert res is None, res

    finally:
        cleanup(plotfile, txtfile)


@pytest.mark.parametrize("offset, percent, count", [
    (None, "22.46", 2828),
    ([1], " 6.54", 823),
    ([12], " 5.70", 717),
    ([-1], " 7.23", 910),
    ([-12], " 6.14", 773),
    ([5, -1], "20.57", 2589),
    ([1, 10], " 9.34", 1176),
    ([-10, -5], " 8.21", 1034),
    ([500], " 0.00", 0),  # past the end of every alignment
])
def test_plotEnrichment_offset(tmp_path, offset, percent, count):
    """
    --Offset must select the same bases in every alignment. The expected counts
    were computed from the aligned positions reported by pysam.
    """
    bed = tmp_path / "peaks.bed"
    bed.write_text("".join(f"chr2L\t{start}\t{start + 20}\n" for start in range(5000, 10000, 200)))
    counts = tmp_path / "counts.tab"
    args = ["--bamfiles", f"{TEST_DATA}paired_chr2L.bam", "--BED", str(bed), "--outRawCounts", str(counts)]
    if offset:
        args += ["--Offset"] + [str(x) for x in offset]
    deeptools.plotEnrichment.main(args)
    assert counts.read_text().splitlines()[1].split("\t")[2:] == [percent, str(count), "12589"]


def test_getBAMBlocks_keeps_offset():
    """The offset is reused for all reads and must not change between them."""
    offset = [5, -1]
    with pysam.AlignmentFile(f"{TEST_DATA}test1.bam") as bam:
        for read in bam:
            (start, end), = read.get_blocks()
            expected = (start, end - 4) if read.is_reverse else (start + 4, end)
            assert deeptools.plotEnrichment.getBAMBlocks(read, "read length", False, offset) == [expected]
    assert offset == [5, -1]
