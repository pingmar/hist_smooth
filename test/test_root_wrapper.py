"""Checks the ROOT wrapper against the boost-histogram path.

ROOT is not required: a minimal stand-in for TH1 is used, so the test
verifies that root_smoothing reads/writes bins correctly and gives the
same result as smooth_hist_general on hist/boost_histogram objects.
"""

import sys
import types

import numpy as np
import pytest

import hist
import boost_histogram as bh


class FakeTH1:
    """Minimal TH1-like object (1-based bin indexing, like ROOT)."""

    def __init__(self, values, errors, name="h"):
        self._v = [float(x) for x in values]
        self._e = [float(x) for x in errors]
        self._name = name

    def Clone(self, name):
        return FakeTH1(self._v, self._e, name)

    def GetName(self):
        return self._name

    def GetNbinsX(self):
        return len(self._v)

    def GetBinContent(self, i):
        return self._v[i - 1]

    def GetBinError(self, i):
        return self._e[i - 1]

    def SetBinContent(self, i, x):
        self._v[i - 1] = float(x)

    def SetBinError(self, i, x):
        self._e[i - 1] = float(x)


@pytest.fixture
def root_smooth(monkeypatch):
    if "ROOT" not in sys.modules:
        monkeypatch.setitem(sys.modules, "ROOT", types.ModuleType("ROOT"))
    from hist_smooth.root_smoothing import root_smooth_hist_general

    return root_smooth_hist_general


def make_boost(values, variances):
    h = hist.Hist(hist.axis.Regular(len(values), 0, len(values)), storage=bh.storage.Weight())
    h[...] = list(zip(values, variances))
    return h


HNOM = [100.0] * 10
HSYS = [105.0, 80.0, 120.0, 160.0, 140.0, 110.0, 180.0, 100.0, 100.0, 90.0]


@pytest.mark.parametrize("algorithm", ["monotonic", "parabolic", "353QH", "4253H"])
def test_root_matches_boost(root_smooth, algorithm):
    import hist_smooth

    nom_root = FakeTH1(HNOM, np.sqrt(HNOM))
    sys_root = FakeTH1(HSYS, np.sqrt(HSYS))
    out_root = root_smooth(nom_root, algorithm, hsys_hist=sys_root)

    out_boost = hist_smooth.smooth_hist_general(
        make_boost(HNOM, HNOM), algorithm, hsys_hist=make_boost(HSYS, HSYS)
    )

    np.testing.assert_allclose(out_root._v, out_boost.values(), rtol=1e-5)
    # the input histogram must stay untouched
    assert nom_root._v == HNOM
