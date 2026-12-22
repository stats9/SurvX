# survx (Python)

Python front end of [SurvX](https://github.com/stats9/SurvX): survival and competing-risks analysis computed by the
same dependency-free C++ core as the R package. The Python API is a **complete, R-like port**: same function names,
arguments, defaults, results and messages as the R package (see `docs/PROGRESS.md` for what is ported so far).

```python
import survx

ev = survx.Event([5, 8, 3, 6], [1, 0, 2, 1])     # 0 censored, 1 and 2 event types
print(ev)                                         # [1] 5 (1) 8+    3 (2) 6 (1)

survx.logrank_test(time, status, group)           # like R: method, statistic, df, p.value, observed, expected
survx.gray_test(time, status, group, cause=1)
survx.rmst(time, status, tau=3)
survx.brier_score(time, status, risk, t=2, se=True)
survx.auc_t(time, status, risk, t=2, se=True)
survx.calibration(time, status, risk, t=2, groups=5)
```

Ported so far (stage 1): `Event`, `Interval`, `logrank_test`, `gray_test`, `rmst`, `brier_score`, `auc_t`, `calibration`.
The other R functions follow in the order of `docs/PORT_INVENTORY.md`; a function is added only when it is complete.

Resampling functions (later stages) take a required keyword `rng`: an integer `0 <= rng < 2**64` or a
`numpy.random.Generator`; there is no hidden seed.

Install from GitHub (needs a C++17 compiler):

```sh
pip install "git+https://github.com/stats9/SurvX.git#subdirectory=python"
```

License: GPL (>= 3).
