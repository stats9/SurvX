"""Complete validation of the Python package: one command, one report, and every number about it that an article needs.

From the root of the repository, with the package installed (pip install "./python[test,pandas]") and, for the comparisons, the packages of
validation/python_oracles/requirements.txt; on a machine that is otherwise idle:

    python validation/validate_python.py [--level quick|article|full] [--run NAME] [--only REGEX] [--redo REGEX] [--list]

quick    a few minutes: the case study, the agreement with R and small parts of the comparisons
article  agreement with R, the case study, the comparisons with the published Python packages (accuracy, hard data, time), the identities
full     article, the whole test suite with the guides, and the growth of the time with n

Every stage is a process of its own. A finished stage is not run again (--redo forces it), so the same command continues an interrupted run. The results are in
validation/article/results/<run>/python/: REPORT.md (read this first), the tables as csv, logs/ and state/. The case study needs the results of the R package:
Rscript validation/validate_R.R with the same run name first (without them that stage is reported as not run)."""
import argparse
import collections
import csv
import json
import os
import pathlib
import platform
import re
import subprocess
import sys
import time
from importlib import metadata

ROOT = pathlib.Path(__file__).resolve().parents[1]
ORACLES = ROOT / "validation" / "python_oracles"


def sections(program):
    """The names of the sections of compare.py or stability.py."""
    return subprocess.run([sys.executable, str(ORACLES / program), "--list"], cwd=ROOT, capture_output=True, text=True, check=True).stdout.split()


def stages(level, r_folder):
    """Name, what it shows, command."""
    quick = level == "quick"
    py = [sys.executable, "-X", "utf8"]
    tests = [*py, "-m", "pytest", "-q", "-p", "no:cacheprovider"]
    yield "case study", "every number of the analyses of the article, R against Python", [*py, "validation/article/case_study.py", str(r_folder)]
    golden = sorted(str(p.relative_to(ROOT)) for p in (ROOT / "python" / "tests").glob("test_golden*.py"))
    yield "agreement with R", "stored results of the R package, function by function", [*tests, *(golden[:4] if quick else golden)]
    some = ("km", "fg") if quick else sections("compare.py")
    for s in some:
        yield f"other packages: {s}", "accuracy and time against published Python packages", [*py, str(ORACLES / "compare.py"), s]
    for s in ("cox",) if quick else sections("stability.py"):
        yield f"hard data: {s}", "extreme units, few events, ties, separation, against published Python packages", [*py, str(ORACLES / "stability.py"), s]
    if quick:
        return
    yield "identities", "the same analysis written in two ways", [*py, "validation/identities/identities.py"]
    yield "identities of functions", "the same for tests, curves and measures", [*py, "validation/identities/functions.py"]
    yield "hard data: every model", "no value without a meaning and no internal error", [*py, "validation/identities/hard.py"]
    yield "scikit-learn", "estimators of survx.sklearn beside scikit-survival, lifelines and comprisk", [*py, str(ORACLES / "sklearn_layer.py")]
    yield "size of Gray's test", "rejection rates under the null hypothesis", [*py, str(ORACLES / "gray_size.py")]
    if level == "full":
        yield "test suite", "all tests of the package and all cells of the guides", [*tests, "python/tests"]
        yield "growth with n", "exponent of the time in the number of subjects", [*py, "validation/identities/scaling.py"]


def write(path, header, rows):
    with open(path, "w", newline="", encoding="utf-8") as handle:
        out = csv.writer(handle, lineterminator="\n")
        out.writerow(header)
        out.writerows(rows)


def packages(out, names):
    """The comparisons of this run: one line per function, quantity group and package."""
    every, versions = [], {}
    for s in names:
        f = out / "results" / f"{s}.json"
        if f.exists():
            d = json.loads(f.read_text(encoding="utf-8"))
            versions.update({k: v for k, v in d["versions"].items() if v})
            every += [(s, r) for r in d["rows"]]
    keys = ("what", "quantity", "oracle", "n", "values", "left_out", "abs", "rel", "survx_ms", "oracle_ms", "note")
    write(out / "python_packages.csv", ("section", *keys), [[s, *(r.get(k) for k in keys)] for s, r in every])
    groups = collections.OrderedDict()
    for s, r in every:
        if r.get("oracle"):
            groups.setdefault((s, r.get("what"), r["oracle"]), []).append(r)
    lines = []
    for (_, what, oracle), rows in groups.items():
        rel = [r["rel"] for r in rows if r.get("rel") is not None]
        largest = max(rows, key=lambda r: r.get("n") or 0)
        ratio = largest["oracle_ms"] / largest["survx_ms"] if largest.get("oracle_ms") and largest.get("survx_ms") else None
        notes = "; ".join(dict.fromkeys(r["note"] for r in rows if r.get("note")))
        lines.append((what, oracle, f"{max(rel):.1e}" if rel else "", largest.get("n"), "" if ratio is None else f"{ratio:.1f}", notes.replace("|", "/")))
    return lines, versions


def missing_packages():
    names = re.findall(r"^([A-Za-z][\w-]*)|([\w-]+)==", (ORACLES / "requirements.txt").read_text(encoding="utf-8"), re.M)
    out = []
    for name in dict.fromkeys(a or b for a, b in names):
        try:
            metadata.version(name)
        except metadata.PackageNotFoundError:
            out.append(name)
    return out


def last_lines(log, n=3):
    text = [x for x in log.read_text(encoding="utf-8", errors="replace").splitlines() if x.strip()] if log.exists() else []
    return text[-n:]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--level", choices=("quick", "article", "full"), default="article")
    p.add_argument("--run")
    p.add_argument("--only", default="")
    p.add_argument("--redo", default="(?!)")
    p.add_argument("--list", action="store_true")
    a = p.parse_args()
    run = a.run or a.level
    base = ROOT / "validation" / "article" / "results" / run
    out, r_folder = base / "python", base / "R" / "article"
    todo = list(stages(a.level, r_folder))
    if a.list:
        for name, what, _ in todo:
            print(f"{name:36s}{what}")
        return 0
    (out / "logs").mkdir(parents=True, exist_ok=True)
    (out / "state").mkdir(exist_ok=True)
    environment = {**os.environ, "PYTHONIOENCODING": "utf-8", "MPLBACKEND": "Agg", "SURVX_VALIDATION_OUT": str(out)}
    results = []
    for i, (name, what, command) in enumerate(todo, 1):
        key = re.sub(r"[^A-Za-z0-9]+", "_", name)
        state, log = out / "state" / f"{key}.json", out / "logs" / f"{key}.log"
        kept = json.loads(state.read_text(encoding="utf-8")) if state.exists() else None
        if name == "case study" and not (r_folder / "case_study_R.csv").exists():
            print(f"[{i}/{len(todo)}] {name}: needs Rscript validation/validate_R.R run={run} first")
        elif re.search(a.only, name) and not (kept and kept["exit"] == 0 and not re.search(a.redo, name)):
            print(f"[{i}/{len(todo)}] {name} ... ", end="", flush=True)
            start = time.perf_counter()
            with open(log, "w", encoding="utf-8") as handle:
                code = subprocess.run(command, cwd=ROOT, env=environment, stdout=handle, stderr=subprocess.STDOUT).returncode
            kept = dict(exit=code, seconds=round(time.perf_counter() - start), ended=time.strftime("%Y-%m-%d %H:%M"))
            state.write_text(json.dumps(kept), encoding="utf-8")
            print("ok" if code == 0 else f"EXIT {code}, see {log.relative_to(ROOT)}", f"({kept['seconds']} s)", flush=True)
        results.append((name, what, kept, log))

    absent = missing_packages()
    compared = [n.split(": ")[1] for n, _, kept, _ in results if n.startswith("other packages") and kept and kept["exit"] == 0]
    lines, versions = packages(out, compared)
    import survx                                                                 # only for its version
    text = ["# Validation of the Python package survx", "",
            f"Level {a.level}, run {run}, {time.strftime('%Y-%m-%d %H:%M')}. survx {survx.__version__}, Python {platform.python_version()}, {platform.platform()}, {platform.processor()}.", "",
            "## Points to look at", ""]
    failed = [f"- stage \"{n}\" ended with an error: {log.relative_to(ROOT).as_posix()}" for n, _, k, log in results if k and k["exit"] != 0]
    if absent:
        failed.append("- not installed, so their comparisons are left out: " + ", ".join(absent) + " (validation/python_oracles/requirements.txt)")
    text += failed or ["None."]
    text += ["", "## Stages", "", "| Stage | What it shows | Result | Seconds |", "|---|---|---|---|"]
    text += [f"| {n} | {w} | {'not run' if not k else 'finished' if k['exit'] == 0 else 'EXIT ' + str(k['exit'])} | {k['seconds'] if k else ''} |" for n, w, k, _ in results]
    agreement = r_folder / "case_study_agreement.csv"
    if agreement.exists():
        with open(agreement, encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle))
        text += ["", "## The case study of the article: R against Python", "", f"{sum(int(r['numbers']) for r in rows)} numbers of {len(rows)} quantities; largest absolute difference "
                 f"{max(float(r['max_abs']) for r in rows):.1e}, largest relative difference {max(float(r['max_rel']) for r in rows):.1e}. By quantity: `{agreement.relative_to(ROOT).as_posix()}`."]
    if lines:
        text += ["", "## Published Python packages", "", "Largest relative difference over all sizes and quantities; ratio: time of the other package divided by that of survx at the largest n (above 1: survx is faster). A note names the "
                 "settings or the known reason of a difference; the conclusions are in the register of comparisons.", "", "| Function | Package | Largest relative difference | n | Ratio | Note |", "|---|---|---|---|---|---|"]
        text += [f"| {' | '.join(str(v) for v in line)} |" for line in lines]
        text += ["", "Versions: " + ", ".join(f"{k} {v}" for k, v in versions.items() if k not in ("system", "processor")) + "."]
    ends = [(n, last_lines(log)) for n, _, k, log in results if k and not n.startswith(("other packages", "hard data: ")) or n == "hard data: every model" and k]
    text += ["", "## Last lines of the other stages", ""] + [x for n, tail in ends for x in (f"**{n}**", "", "```", *tail, "```", "")]
    (out / "REPORT.md").write_text("\n".join(text) + "\n", encoding="utf-8")
    print(f"\nreport: {(out / 'REPORT.md').relative_to(ROOT).as_posix()}\n{len(failed)} points to look at")
    return int(any(k and k["exit"] != 0 for _, _, k, _ in results))


if __name__ == "__main__":
    sys.exit(main())
