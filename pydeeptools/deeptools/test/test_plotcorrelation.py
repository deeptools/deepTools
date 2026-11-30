import os.path
import tempfile

import pytest
from matplotlib.testing.compare import compare_images

import deeptools.plotCorrelation as pc

ROOT = os.path.dirname(os.path.abspath(__file__)) + "/test_data/"
COR_DATA_IN1 = ROOT + "multiBamSummary_result1.npz"
COR_PLOT_1 = ROOT + "plotCorrelation_result1.png"
COR_PLOT_2 = ROOT + "plotCorrelation_result2.png"

COR_PLOT_GG_1 = ROOT + "plotCorrelation_result1_ggplot.png"
COR_PLOT_GG_2 = ROOT + "plotCorrelation_result2_ggplot.png"


def test_correlation_labels_length_mismatch_exits():
    _, out_png = tempfile.mkstemp(suffix=".png")
    args = f"--corData {COR_DATA_IN1} -p heatmap -c pearson -o {out_png} " \
           "--labels sample1 sample2 sample3".split()
    with pytest.raises(SystemExit):
        pc.main(args)


@pytest.mark.filterwarnings(
    "ignore:Attempting to set identical low and high xlims:UserWarning"
)
def test_correlation_plot_with_minimal_options():
    """
    Test minimal command line args for correlation plot
    with output as correlation matrix along with matrix
    """
    _, out_matrix = tempfile.mkstemp(suffix=".tsv")
    _, out_png = tempfile.mkstemp(suffix=".png")
    args = f"--corData {COR_DATA_IN1} -p heatmap -c pearson -o {out_png}  --outFileCorMatrix {out_matrix}".split()
    pc.main(args)

    with open(out_matrix, "r") as _foo:
        resp = _foo.readlines()[2]
    expected = "'bowtie2 test1.bam'\t1.0000\t1.0000\n"
    assert expected in resp, f"'{expected}' not found in '{resp}'"

    res = compare_images(COR_PLOT_1, out_png, 50)
    assert res is None, "Plots do not match"

def test_correlation_plot_scatter():
    """
    Test command line args for correlation plot with output as scatter plot
    """
    _, out_png2 = tempfile.mkstemp(suffix=".png")
    args = f"--corData {COR_DATA_IN1} -p scatterplot -c pearson  -o {out_png2}".split()
    pc.main(args)

    res = compare_images(COR_PLOT_2, out_png2, 50)
    assert res is None, "Plots do not match"

@pytest.mark.parametrize(("x_range", "y_range"), [
    ((0, 100), None),
    (None, (2, 20)),
    ((0, 100), (2, 20)),
])
def test_scatter_axis_ranges(x_range, y_range, tmp_path, monkeypatch):
    limits = []

    def capture_limits(*args, **kwargs):
        ax, = (ax for ax in pc.plt.gcf().axes if ax.collections)
        limits.append((ax.get_xlim(), ax.get_ylim()))

    monkeypatch.setattr(pc.plt, "savefig", capture_limits)
    args = ["-in", COR_DATA_IN1, "-p", "scatterplot", "-c", "pearson", "-o", str(tmp_path / "plot.png")]
    pc.main(args)
    default_x, default_y = limits[-1]
    if x_range is not None:
        args.extend(["--xRange", *map(str, x_range)])
    if y_range is not None:
        args.extend(["--yRange", *map(str, y_range)])
    pc.main(args)
    assert limits[-1] == (x_range or default_x, y_range or default_y)

def test_correlation_plot_with_minimal_options_ggplot():
    """
    Test minimal command line args for correlation plot
    with output as correlation matrix along with matrix
    """
    _, out_matrix_gg = tempfile.mkstemp(suffix=".tsv")
    _, out_png_gg = tempfile.mkstemp(suffix=".png")
    args = f"--corData {COR_DATA_IN1} -p heatmap -c pearson -o {out_png_gg}  --outFileCorMatrix {out_matrix_gg} --ggplot".split()
    pc.main(args)

    with open(out_matrix_gg, "r") as _foo:
        resp = _foo.readlines()[2]
    expected = "'bowtie2 test1.bam'\t1.0000\t1.0000\n"
    assert expected in resp, f"'{expected}' not found in '{resp}'"

    res = compare_images(COR_PLOT_GG_1, out_png_gg, 50)
    assert res is None, "Plots do not match"

def test_correlation_plot_scatter_ggplot():
    """
    Test command line args for correlation plot with output as scatter plot
    """
    _, out_png2_gg = tempfile.mkstemp(suffix=".png")
    args = f"--corData {COR_DATA_IN1} -p scatterplot -c pearson  -o {out_png2_gg} --ggplot".split()
    pc.main(args)

    res = compare_images(COR_PLOT_GG_2, out_png2_gg, 50)
    assert res is None, "Plots do not match"
