"""Everything of the article on the Python package that is computed: the example, the numbers of the text, Tables 2 and 3, Figures 2 and 3.

    python validation/softwarex/make_results.py [folder]      about 10 seconds; needs survx[pandas,plot] and comprisk

Written to the folder (default: validation/softwarex/out) are results/ and figures/. The comparisons with other packages are read from the
results of validation/validate_python.py, run jss2026; they are not repeated here."""
import contextlib, csv, io, os, pathlib, re, sys, textwrap, warnings
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
warnings.filterwarnings("ignore")
HERE = pathlib.Path(__file__).resolve().parent; ROOT = HERE.parents[1]
RUN = ROOT / "validation/article/results/jss2026"
BASE = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else HERE / "out").resolve(); OUT, FIG = BASE / "results", BASE / "figures"
for k in (OUT, FIG): k.mkdir(parents=True, exist_ok=True)
os.chdir(HERE)       # example.py reads pbc.csv and writes risks.pdf here

# ---- the example, part by part
space = {}
for part in re.split(r"^# -- ", pathlib.Path("example.py").read_text(encoding="utf8"), flags=re.M)[1:]:
    name, code = part.split("\n", 1); say = io.StringIO()
    with contextlib.redirect_stdout(say): exec(compile(code, name, "exec"), space)
    (OUT / f"{name}.py").write_text(code.rstrip() + "\n", encoding="utf8"); (OUT / f"{name}.txt").write_text(say.getvalue(), encoding="utf8")
pathlib.Path("risks.pdf").unlink()
fit = (OUT / "fit.txt").read_text(encoding="utf8").split("\n")
i = next(k for k, l in enumerate(fit) if l.startswith("Reading")); (OUT / "fit_short.txt").write_text("\n".join(fit[:i + 1] + textwrap.wrap(fit[i + 1], 88, initial_indent="  ", subsequent_indent="    ") + ["  ..."]) + "\n", encoding="utf8")
cv = space["cv"].to_frame().set_index("model")
diffs = space["cv"].to_frame(what="differences")
print(diffs.to_string())

# ---- Figure 2: the two patients
survx = space["survx"]; plt.close("all")
f = survx.cif_plot({"cause-specific Cox": space["rate"], "Fine-Gray": space["risk"]}, newdata=space["two"], cause=2, conf_int=False, risk_table=False,
                   labels=["cause-specific Cox, patient 1", "cause-specific Cox, patient 2", "Fine-Gray, patient 1", "Fine-Gray, patient 2"], cause_names=["transplantation", "death"], title=None, subtitle=None, caption=None, xlab="Years", ylab="Risk of death", xlim=(0, 12), figsize=(5.4, 3.3))
f.save(str(FIG / "risks.pdf"))

# ---- numbers of the validation
rows = list(csv.DictReader(open(RUN / "python/python_packages.csv", encoding="utf8")))
agree = list(csv.DictReader(open(RUN / "R/article/case_study_agreement.csv", encoding="utf8")))
own = {"", "F (1 - F) / n", "SurvX, no oracle", "exact spending", "numerical Hessian", "jackknife survml"}
names = set()
for r in rows:
    if r["oracle"] in own or r["oracle"].startswith("own formula"): continue
    for p in re.split(r"\+|, |/", r["oracle"].replace("lifelines/sksurv", "lifelines").replace(" (its C index)", "").replace(" get_ic", "")): names.add(p.strip())
names -= {"scipy", "numpy", "nnls"}
print(len(names), sorted(names))


def sci(x):
    e = int(np.floor(np.log10(x))); return rf"{x / 10**e:.1f}\times 10^{{{e}}}"


t = lambda n, k: f"{100 * cv.loc[n, k]:.0f}"
num = {"nagree": sum(int(r["numbers"]) for r in agree), "agreemax": sci(max(float(r["max_rel"] or 0) for r in agree)), "npackages": len(names),
       "ipacsc": t("cause-specific Cox", "ipa_cv"), "ipafg": t("Fine-Gray", "ipa_cv"), "ipaforest": t("forest (comprisk)", "ipa_cv"),
       "auccsc": f"{cv.loc['cause-specific Cox', 'auc_cv']:.2f}", "aucforest": f"{cv.loc['forest (comprisk)', 'auc_cv']:.2f}",
       "briercsc": f"{cv.loc['cause-specific Cox', 'brier_cv']:.3f}", "brierforest": f"{cv.loc['forest (comprisk)', 'brier_cv']:.3f}",
       "pbrier": f"{cv.loc['forest (comprisk)', 'brier_diff_p_cv']:.2f}", "pauc": f"{cv.loc['forest (comprisk)', 'auc_diff_p_cv']:.3f}"}
test = space["check"].to_frame().set_index("term")
num |= {"phedema": f"{test.loc['edema', 'p']:.3f}", "phprotime": f"{test.loc['log(protime)', 'p']:.3f}"}
a, b = (np.asarray(space[k].predict(space["two"], times=[5], cause=2) if k == "rate" else space[k].predict(space["two"], times=[5]))[:, 0] for k in ("rate", "risk"))
joint = space["both"].estimates() if hasattr(space["both"], "estimates") else space["survx"].estimates(space["both"])
joint = joint.to_frame() if hasattr(joint, "to_frame") else joint
joint = joint[(joint["role"] == "effect") & (joint["cause"] == 2)]
for k, (_, r) in zip(("five", "eight"), joint.iterrows()):
    num |= {f"rr{k}": f"{r['exp_estimate']:.2f}", f"rr{k}low": f"{r['exp_lower']:.2f}", f"rr{k}high": f"{r['exp_upper']:.2f}"}
num |= {"riskone": f"{100 * a[0]:.0f}", "risktwo": f"{100 * a[1]:.0f}", "riskonefg": f"{100 * b[0]:.0f}", "risktwofg": f"{100 * b[1]:.0f}"}

# ---- table: accuracy and time at the largest number of subjects, same method on both sides
F = lambda x: float(x) if x not in ("", "nan") else 0.0
pick = [("km()", "Kaplan--Meier", "km", "lifelines"), ("km()", "Kaplan--Meier", "km", "statsmodels"), ("logrank_test()", "log-rank test", "logrank_test", "scikit-survival"),
        ("aj()", "Aalen--Johansen", "aj", "scikit-survival"), ("gray_test()", "Gray's test", "gray_test", "pycmprsk"),
        ("cox()", "Efron ties", "cox, efron", "lifelines"), ("cox()", "Efron ties", "cox, efron", "scikit-survival"), ("cox()", "Efron ties", "cox, efron", "statsmodels"),
        ("csc()", "cause-specific Cox", "csc, breslow", "comprisk"), ("fg()", "Fine--Gray", "fg", "comprisk"), ("fg()", "Fine--Gray", "fg", "pycmprsk"),
        ("fg_path()", "lasso, 50 penalties", "fg_path lasso", "comprisk"), ("parsurv()", "Weibull", "parsurv weibull", "lifelines"),
        ("rforest()", "survival forest", "rforest, survival", "scikit-survival"), ("rforest()", "competing risks", "rforest, logrankcr", "comprisk"),
        ("brier_score()", "competing risks", "brier_score, causes", "comprisk"), ("auc_t()", "competing risks", "auc_t, causes", "comprisk"),
        ("roc_curve()", "binary outcome", "roc_curve, binary", "scikit-learn")]
lines, short = [], {"lifelines": "ll", "scikit-survival": "sk", "statsmodels": "sm", "comprisk": "cr", "pycmprsk": "py"}
ms = lambda v: f"{v:,.0f}" if v >= 100 else f"{v:.1f}"
for fn, text, what, pk in pick:
    w = [r for r in rows if r["what"] == {"cox": "cox, efron"}.get(what, what) and r["oracle"] == pk and r["oracle_ms"]]; assert w, (what, pk)
    n = max(int(r["n"]) for r in w); big = next(r for r in w if int(r["n"]) == n); diff = max(F(r["abs"]) for r in w)
    x, y = F(big["survx_ms"]), F(big["oracle_ms"]); ratio = y / x; ratio = f"{ratio:,.0f}" if ratio >= 10 else f"{ratio:.1f}"
    lines.append(rf"\code{{{fn.replace('_', chr(92) + '_')}}} & {text} & {pk} & {'$' + sci(diff) + '$' if diff else '0'} & {n:,} & {ms(x)} & {ms(y)} & {ratio} \\")
    if fn in ("cox()", "fg()"): k = fn[:-2] + short[pk]; num |= {k: ratio, k + "ms": ms(x), k + "other": ms(y)}
(OUT / "accuracy.tex").write_text("\n".join(lines) + "\n", encoding="utf8")

# ---- table of tasks
feat = list(csv.DictReader(open(RUN / "python/python_features.csv", encoding="utf8"))); cols = list(feat[0])[1:]
(OUT / "features.tex").write_text("\n".join((r"\quad " if r["task"].startswith(" ") else "") + r["task"].strip().replace("Fine-Gray", "Fine--Gray") + "".join(" & " + (r"$\bullet$" if r[c] == "yes" else "") for c in cols) + r" \\" for r in feat) + "\n", encoding="utf8")
(OUT / "features_versions.txt").write_text((RUN / "python/python_features_versions.txt").read_text(encoding="utf8"), encoding="utf8")
num |= {"ntasks": len(feat), "nonly": sum(r["survx"] == "yes" and all(r[c] != "yes" for c in cols[1:]) for r in feat)}

# ---- Figure 3: time against n
show = [("Cox model", "cox", ["lifelines", "scikit-survival", "statsmodels"]), ("Fine-Gray model", "fg", ["comprisk", "pycmprsk"])]
look = {"survx": ("#0072B2", "o", "-"), "lifelines": ("#D55E00", "s", "--"), "scikit-survival": ("#009E73", "^", "-."), "statsmodels": ("#CC79A7", "D", ":"), "comprisk": ("#D55E00", "s", "--"), "pycmprsk": ("#009E73", "^", "-.")}
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(1, 2, figsize=(6.3, 2.7), layout="constrained")
for x, (title, what, packs) in zip(ax, show):
    mine = {}
    for p in packs:
        z = {}
        for r in rows:
            if r["what"] == {"cox": "cox, efron"}.get(what, what) and r["oracle"] == p and r["oracle_ms"] and r["survx_ms"]:
                n = int(r["n"]); z[n] = float(r["oracle_ms"]); mine.setdefault(n, float(r["survx_ms"]))
        print(what, p, z); c, m, l = look[p]; x.plot(list(z), [v / 1000 for v in z.values()], color=c, marker=m, ls=l, ms=4, lw=1.3, label=p)
    print(what, "survx", mine); c, m, l = look["survx"]; n = sorted(mine); x.plot(n, [mine[k] / 1000 for k in n], color=c, marker=m, ls=l, ms=4, lw=1.8, label="survx")
    x.set(xscale="log", yscale="log", xlabel="Subjects", title=title); x.legend(frameon=False, fontsize=7, loc="upper left")
    x.set_xticks(sorted(mine), [f"{k:,}" for k in sorted(mine)]); x.minorticks_off()
ax[0].set_ylabel("Time (seconds)")
fig.savefig(FIG / "time.pdf")
(OUT / "numbers.tex").write_text("".join(rf"\newcommand{{\{k}}}{{{v}}}" + "\n" for k, v in num.items()), encoding="utf8")
print((OUT / "numbers.tex").read_text())
