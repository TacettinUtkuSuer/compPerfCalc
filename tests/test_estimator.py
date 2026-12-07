"""Takip modlu tahminci, orijinal anaKod/VCS.py ile aynı sonucu vermeli."""
import importlib.util
import random
from pathlib import Path

import pytest

from vcsmon.estimator import Config, FastEstimator, Sample

ROOT = Path(__file__).resolve().parents[1]


def _orig():
    spec = importlib.util.spec_from_file_location("vcs_orig", ROOT / "anaKod" / "VCS.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


ORIG = _orig()
BASES = [(1, 20, 2, 4, 71.48, 32000), (1.1, 22, 2.3, 4.6, 78, 35000), (1, 20, 2, 4, 90, 32000)]


@pytest.mark.parametrize("scen", range(len(BASES)))
def test_parity_with_original(scen):
    rnd = random.Random(scen)
    base = BASES[scen]
    o = ORIG.Estimator(ORIG.Config())
    f = FastEstimator(Config(), 1000)
    n = 150
    for i in range(n):
        d = i / n
        v = [base[0] * (1 + .02 * d) + rnd.gauss(0, .003), base[1] + rnd.gauss(0, .1),
             base[2] * (1 + .02 * d) + rnd.gauss(0, .005), base[3] * (1 + .02 * d) + rnd.gauss(0, .01),
             base[4] + rnd.gauss(0, .2), base[5] * (1 + .03 * d) + rnd.gauss(0, 30)]
        asv = 1 if 60 <= i < 65 else 0
        a = o.update(ORIG.Sample(*v, asv), now_ms=i * 20)
        b = f.update(Sample(*v, asv), now_ms=i * 20)
        assert a["Status"] == b["Status"], i
        assert a["Current"] == b["Current"]
        if a["Current"]:
            for k in ORIG.MAIN + ("Region_1", "Region_2", "Eta_1", "Eta_2", "Mdot_Bearing", "Delta_T_dis_K"):
                assert b[k] == pytest.approx(a[k], rel=1e-7, abs=1e-9), (i, k)
    assert f.track_count > n * 0.7  # takip modu gerçekten devrede


def test_readme_example_matches():
    r = FastEstimator().update(Sample(1, 20, 2, 4, 71.48, 32000, 0), 0)
    exp = {"Mdot_Corr_1": 0.40348450, "Mdot_Real_1": 0.39560511, "PR_TT_1": 1.98734342,
           "Mdot_Corr_2": 0.19476064, "Mdot_Real_2": 0.36659845, "PR_TT_2": 2.00823998}
    for k, v in exp.items():
        assert r[k] == pytest.approx(v, abs=5e-8)
    assert r["Status"] == "OK"
