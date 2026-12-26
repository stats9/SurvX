"""Rejection rates of three versions of Gray's test at the 5 % level when the cumulative incidences of cause 1 are equal in both groups (true rate 0.05).

    python validation/python_oracles/gray_size.py [samples]      default 2000 samples of 200 subjects, about a minute; seed 7

Settings: (1) the same censoring in both groups; (2) censoring on (0, 3) in one group and (0, 12) in the other; (3) the same censoring, the competing event early in one group and late
in the other. The time of an event of cause 1 (probability 0.5) is exponential in every setting, so the incidence of cause 1 is the same function in both groups."""
import sys

import numpy as np

import insurance_competing_risks
import pycrr
import survx

R, n = int(sys.argv[1]) if len(sys.argv) > 1 else 2000, 200
g = np.arange(n) % 2


def sample(r, setting):
    first = r.uniform(size=n) < 0.5
    x = np.where(first, r.exponential(1 / 0.6, n), r.exponential(np.where(g == 1, 0.2, 5.0) if setting == 3 else 1 / 0.6, n))
    c = r.uniform(0, np.where((g == 0) & (setting == 2), 12.0, 3.0))
    return np.minimum(x, c), np.where(x > c, 0, np.where(first, 1, 2)), g


for setting, what in ((1, "same censoring"), (2, "censoring differs"), (3, "competing event differs")):
    r = np.random.default_rng(7)
    p = np.array([[survx.gray_test(*d)["p.value"], pycrr.gray_test(*d).pvalue, insurance_competing_risks.gray_test(*d).p_value] for d in (sample(r, setting) for _ in range(R))])
    print(f"{what:26s}" + "".join(f"{name} {100 * v:5.1f} %   " for name, v in zip(("SurvX", "pycrr", "insurance-competing-risks"), (p < 0.05).mean(axis=0))), f"simulation error {100 * (0.05 * 0.95 / R) ** 0.5:.1f} %")
