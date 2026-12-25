import filecmp
import os
from tempfile import NamedTemporaryFile

import matplotlib.pyplot as plt
import pytest
from matplotlib.colors import to_hex
from matplotlib.testing.compare import compare_images

import deeptools.plotCoverage
import deeptools.utilities

__author__ = 'Bjoern'


TEST_DATA = os.path.dirname(os.path.abspath(__file__)) + "/test_data/"
ROOT = os.path.dirname(os.path.abspath(__file__)) + "/test_plotCoverage/"

tolerance = 13


def run_plotCoverage(extra_args=None):
    """Run plotCoverage and return generated plot and raw count files."""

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
            f"--plotFile {plotfile.name} "
            f"--plotFileFormat png "
            f"--outRawCounts {txtfile.name}"
        ).split()

        if extra_args:
            args.extend(extra_args)

        deeptools.plotCoverage.main(args)

        return plotfile.name, txtfile.name


def cleanup(*files):
    for f in files:
        if os.path.exists(f):
            os.remove(f)


def test_plotCoverage_default():
    """Test default plotCoverage output and raw counts."""

    plotfile, txtfile = run_plotCoverage()

    try:
        assert filecmp.cmp(
            os.path.join(ROOT, "outRawCounts_default.tabular"),
            txtfile
        ) is True

        res = compare_images(
            os.path.join(ROOT, "plotCoverage_default.png"),
            plotfile,
            tolerance
        )

        assert res is None, res

    finally:
        print(plotfile, txtfile)


def test_plotCoverage_ggplot():
    """Test plotCoverage output with --ggplot."""

    plotfile, txtfile = run_plotCoverage(
        ["--ggplot"]
    )

    try:
        res = compare_images(
            os.path.join(ROOT, "plotCoverage_ggplot.png"),
            plotfile,
            tolerance
        )

        assert res is None, res

    finally:
        print(plotfile, txtfile)


def _line_colors(monkeypatch, extra_args):
    """Run plotCoverage and return the line colors (as hex) of both panels."""
    captured = {}

    def fake_savefig(*args, **kwargs):
        captured['fig'] = plt.gcf()

    monkeypatch.setattr(plt, "savefig", fake_savefig)
    plotfile, txtfile = run_plotCoverage(extra_args)
    cleanup(plotfile, txtfile)

    return [[to_hex(line.get_color()) for line in ax.get_lines()]
            for ax in captured['fig'].axes]


def test_plotCoverage_colors(monkeypatch):
    """--colors sets one color per sample, identical in both panels."""
    colors = _line_colors(monkeypatch, ["--colors", "red", "#00ff00"])
    assert colors == [["#ff0000", "#00ff00"], ["#ff0000", "#00ff00"]]


def test_plotCoverage_colors_recycled(monkeypatch):
    """Fewer colors than samples are recycled."""
    colors = _line_colors(monkeypatch, ["--colors", "red"])
    assert colors == [["#ff0000", "#ff0000"], ["#ff0000", "#ff0000"]]


def test_plotCoverage_colors_invalid():
    """An invalid --colors value is rejected by argparse."""
    args = (
        f"--bamfiles {TEST_DATA}test1.bam {TEST_DATA}test2.bam "
        "--colors notacolor"
    ).split()
    with pytest.raises(SystemExit):
        deeptools.plotCoverage.main(args)
