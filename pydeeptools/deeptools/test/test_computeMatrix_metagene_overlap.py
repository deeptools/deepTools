"""
Issue 1537: computeMatrix --metagene with a GTF grouped by gene_id.

ch3 of computeMatrix2.bw has a signal of 3 at 50-75 and 0 around it:

    0         25        50        75        100       125
    |    0    |    0    |    3    |    0    |    0    |
                        [  exon   ]

A gene whose exons together cover 50-75 should therefore always give
[0, 0, 3, 0, 0], however many transcripts it has.
"""
import gzip
import os.path

import pytest

import deeptools.computeMatrix2 as cm

BIGWIG = os.path.dirname(os.path.abspath(__file__)) + "/test_data/computeMatrix2.bw"


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("exons", [
    pytest.param([(50, 75)], id="one_transcript"),
    pytest.param([(50, 75), (50, 75)], id="identical"),
    pytest.param([(50, 75), (50, 65)], id="same_start"),
    pytest.param([(50, 75), (55, 65)], id="nested"),
])
def test_metagene_gene_id_overlapping_exons(tmp_path, exons, strand):
    # One single-exon transcript per entry in exons, all belonging to one gene.
    gtf = tmp_path / "gene.gtf"
    with open(gtf, "w") as f:
        for i, (start, end) in enumerate(exons):
            f.writelines(f'ch3\ttest\t{feature}\t{start + 1}\t{end}\t.\t{strand}\t.\t'
                        f'gene_id "gene"; transcript_id "tx{i}";\n' for feature in ("transcript", "exon"))

    out = tmp_path / "matrix.gz"
    cm.main(["scale-regions", "-S", BIGWIG, "-R", str(gtf), "-o", str(out),
             "--metagene", "--transcript_id_designator", "gene_id",
             "-b", "50", "-m", "25", "-a", "50", "--binSize", "25"])

    with gzip.open(out, "rt") as f:
        rows = [line.split("\t") for line in f if not line.startswith("@")]
    assert len(rows) == 1
    assert [float(x) for x in rows[0][6:]] == [0, 0, 3, 0, 0]
