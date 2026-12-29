"""simulate() of fitted models, sim_look(), expand_scenarios() and sim_study() against R with the same seed (golden/p8_study.json.gz, written by tools/export_golden_p8_study.R)."""
import gzip
import json
from pathlib import Path

import numpy as np
import pytest

import survx
from survx import SurvXError

PATH = Path(__file__).parent / "golden" / "p8_study.json.gz"
pytestmark = [pytest.mark.skipif(not PATH.exists(), reason="no golden file"), pytest.mark.filterwarnings("ignore")]
G = json.loads(gzip.decompress(PATH.read_bytes())) if PATH.exists() else {}
E = lambda rhs, status="status": f"Event(time, {status}) ~ {rhs}"
NUM = lambda v: np.array([np.nan if k is None or k == "NA" else float(k) for k in v])
FAILED = {"parsurv": "event type", "cox": "nothing"}


def base():
    return {k: NUM(v) for k, v in G["base"].items()}


def one(rate, **kw):
    return dict(baseline="exponential", rate=rate, **kw)


def close(got, want, rel=1e-8, ab=1e-9):
    np.testing.assert_allclose(np.asarray(got, dtype=float), NUM(want), rtol=rel, atol=ab)


FITS = {"cox": lambda d: survx.cox(E("x + g", "ev"), d), "stratified": lambda d: survx.cox(E("x + strata(g)", "ev"), d), "weibull": lambda d: survx.parsurv(E("x + g", "ev"), d),
        "aft": lambda d: survx.parsurv(E("x + g", "ev"), d, baseline="lognormal"), "rp": lambda d: survx.parsurv(E("x + g", "ev"), d, baseline="rp"), "cure": lambda d: survx.cure(E("x + g", "ev"), d),
        "csc": lambda d: survx.csc(E("x + g"), d), "parametric": lambda d: survx.csc(E("x + g"), d, baseline="weibull"), "direct": lambda d: survx.directcif(E("x + g"), d),
        "po": lambda d: survx.directcif(E("x + g"), d, link="PO")}


@pytest.mark.parametrize("name", FITS)
def test_simulate_equals_r(name):
    d = base()
    f, new = FITS[name](d), {k: d[k][:G["nd"]] for k in ("x", "g")}
    want = G["drawn"][name]
    x = f.simulate(newdata=new, rng=11)
    assert list(x) == list(want["plain"])
    for k in x:
        close(x[k], want["plain"][k], 1e-6)
    two = f.simulate(nsim=2, newdata=new, rng=12, censoring=[survx.cens_exponential(0.05), survx.cens_administrative(6)], tmax=8)
    for x, w in zip(two, want["censored"], strict=True):
        for k in x:
            close(x[k], w[k], 1e-6)
    assert survx.km("Event(time, status > 0) ~ 1", two[0]) is not None                                       # accepted as data


def test_models_without_a_distribution_refuse():
    d = base()
    no = {"fg": survx.fg(E("x + g"), d), "frailty": survx.cox(E("x + frailty(g)", "ev"), {**d, "g": np.repeat(np.arange(30), 10)}), "binreg": survx.cifreg_binom(E("x + g"), d, time=5),
          "pseudo": survx.pseudo_glm(E("x + g"), d, times=5), "km": survx.km(E("1", "ev"), d), "aj": survx.aj(E("1"), d)}
    for k, f in no.items():
        with pytest.raises(SurvXError) as e:
            f.simulate(newdata=d)
        got = str(e.value)
        want = (G["refused"][k].replace("(frailty = )", "(frailty=...)").replace('Event(time, status) ~ 1, baseline = "weibull"', "'Event(time, status) ~ 1', data, baseline='weibull'"))
        assert got == want


def scenarios():
    return survx.expand_scenarios(n=[100, 200], build=lambda n: dict(n=n, covariates=dict(x=survx.sim_normal()), censoring=survx.cens_exponential(0.05),
                                                                     causes=dict(baseline="weibull", rate=0.1, shape=1.2, formula="~ x", coef=0.5)))


F = E("x")
TWO = {"two": dict(n=150, covariates=dict(x=survx.sim_binary(0.5)), causes=dict(a=one(0.2, formula="~ x", coef=0.3), b=one(0.1)), censoring=survx.cens_exponential(0.05), times=[1, 3])}
ALONE = {"one": dict(n=150, causes=one(0.2), censoring=survx.cens_exponential(0.05), times=[1, 3], tau=6)}
SUB = {"sub": dict(n=200, covariates=dict(x=survx.sim_normal()), censoring=survx.cens_exponential(0.05),
                   causes=dict(a=dict(scale="subdistribution", baseline="weibull", rate=0.2, shape=1, plateau=0.4, formula="~ x", coef=0.6), b=one(0.2)))}
STUDIES = {
    "measures": lambda: survx.sim_study(scenarios(), dict(cox=dict(fit="cox", formula=F), bad=dict(fit="cox", formula=E("nothing"))), nrep=30, rng=1),
    "targets": lambda: survx.sim_study(TWO, dict(fg=dict(fit="fg", formula=F), csc=dict(fit="csc", formula=F), pcsc=dict(fit="csc", formula=F, baseline="weibull"), dc=dict(fit="directcif", formula=F),
                                                 gray=dict(fit="gray_test", group="x"), logrank=dict(fit="logrank_test", group="x"), binom=dict(fit="cifreg_binom", formula=F, time=3),
                                                 pseudo=dict(fit="pseudo_glm", formula=F, times=3, type="cuminc"), aft=dict(fit="parsurv", formula=F, baseline="lognormal"),
                                                 par=dict(fit="parsurv", formula=F)), nrep=4, targets=["coef", "cif", "survival", "rmst", "test", "loglik"], rng=2),
    "second": lambda: survx.sim_study(TWO, dict(csc=dict(fit="csc", formula=F), aj=dict(fit="aj", formula=F), km=dict(fit="km", formula=E("1"))), nrep=5, targets=["coef", "cif"], cause=2,
                                      truth_at={"x": [1]}, alpha=0.1, level=0.9, rng=3),
    "curves": lambda: survx.sim_study(ALONE, dict(km=dict(fit="km", formula=E("1")), par=dict(fit="parsurv", formula=E("1")), rmst=dict(fit="rmst", tau=6), user=lambda d: {"m": 1}), nrep=6,
                                      targets=["coef", "survival", "rmst"], truth={"m": 2}, rng=2),
    "times": lambda: survx.sim_study(TWO, dict(joint=dict(fit="cifreg_binom", formula=E("1"), time=[1, 2, 3], exposure="x"), one=dict(fit="cifreg_binom", formula=F, time=3),
                                               pseudo=dict(fit="pseudo_glm", formula=F, times=[1, 3]), fg=dict(fit="fg", formula=F, cause=1), other=dict(fit="cifreg_binom", formula=F, time=2)),
                                     nrep=5, targets="cif", cause=2, rng=6),
    "means": lambda: survx.sim_study(ALONE, dict(surv=dict(fit="pseudo_glm", formula=E("1"), times=3, type="survival"), rmst=dict(fit="pseudo_glm", formula=E("1"), times=6, type="rmst"),
                                                 km=dict(fit="km", formula=E("1"))), nrep=4, targets=["survival", "rmst"], rng=7),
    "incidence": lambda: survx.sim_study(SUB, dict(fg=dict(fit="fg", formula=F), csc=dict(fit="csc", formula=F)), nrep=5, truth={"sub": {"x": 0.6}}, rng=5)}


def from_zero(term):
    """Rows of the truth are counted from 0 in Python."""
    return None if term is None else term.replace("row 1,", "row 0,")


@pytest.mark.parametrize("name", STUDIES)
def test_the_study_equals_r(name):
    x, w = STUDIES[name](), G["studies"][name]
    for got, want in ((x.results, w["results"]), (x.measures, w["measures"])):
        for k, v in want.items():
            v = [None if a == "NA" else a for a in (v if isinstance(v, list) else [v])]
            if k == "rng":
                continue
            assert len(got[k]) == len(v), k
            if k in ("scenario", "method", "target", "term"):
                assert list(got[k]) == [from_zero(a) for a in v], k
            elif k == "error":
                assert [a is None for a in got[k]] == [a is None for a in v]
            elif k == "converged" and isinstance(v[0], bool):
                assert list(got[k]) == v
            else:
                close(got[k], v, 1e-6, 1e-7)
    clean = lambda t: " ".join(t.replace("row 1,", "row 0,").replace(', rng "core"', "").replace('attr(summary(x), "failures")', 'x.summary().attrs["failures"]').split())
    assert clean(repr(x)) == clean("\n".join(w["print"]))


def test_expand_scenarios_and_looks_equal_r():
    s = survx.expand_scenarios(n=[100, 1000], rate=[0.05, 0.1], effect={"none": 0, "large": [1, 2]}, causes=[one(1), one(2)])
    assert list(s) == G["names"]
    for k, v in G["factors"].items():
        assert [s.factors[k].levels[c] for c in s.factors[k].codes] == v
    t = survx.sim_surv(n=200, covariates=dict(z=survx.sim_binary(0.5)), causes=one(0.2, formula="~ z", coef=-0.4), censoring=survx.cens_exponential(0.02), rng=9,
                       trial=survx.sim_trial(accrual=2, followup=3, events=[30, 60, 90], treatment="z"))
    for k, want in enumerate(G["looks"], 1):
        got = survx.sim_look(t, k)
        assert list(got) == list(want)
        for c in got:
            close(got[c], want[c])
