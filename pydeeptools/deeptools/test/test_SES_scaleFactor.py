import numpy as np

import deeptools.countReadsPerBin as countR
from deeptools.SES_scaleFactor import Tester, estimateScaleFactor


def test_mean_ignores_bins_above_90th_percentile(monkeypatch):
    counts = np.array([[1, 2]] * 9 + [[100, 2]], dtype=float)
    monkeypatch.setattr(countR.CountReadsPerBin, "run", lambda self: counts)
    t = Tester()
    res = estimateScaleFactor([t.bamFile1, t.bamFile2], 50, 10, 1,
                              mappingStatsList=[10, 10])
    np.testing.assert_allclose(res["mean"], [1, 2])
    np.testing.assert_allclose(res["std"], [0, 0])
    np.testing.assert_allclose(res["size_factors_based_on_mean"], [1, 0.5])
