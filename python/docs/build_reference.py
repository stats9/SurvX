"""Writes reference/: one page per public name of survx, from its docstring, and an index by topic.    python build_reference.py"""
import inspect
import pathlib
import re

import survx

HERE = pathlib.Path(__file__).resolve().parent / "reference"
TOPICS = {
    "Data and nonparametric analysis": "Event Interval km aj turnbull rmst rmtl rmtl_test logrank_test gray_test area_test pepe_mori_test fixed_time_test hazard_np hazard_plot cif_data cif_plot",
    "Regression": "cox fg csc parsurv directcif cure cifreg_binom pseudo_glm cif_coherent fg_path landmark tt_effect dist_plot",
    "Checks of models": "ph_test link_test cum_resid_test time_effects model_guide model_scan term_value",
    "Causal effects": "adjusted_risk separable_effects causal_forest average_effect",
    "Prediction": "assess compare_models sx_model risk_input predictive_bound brier_score auc_t cindex calibration decision_curve roc_curve roc_compare roc_multiclass roc_reg roc_power "
                  "assess_register assess_registered assess_unregister",
    "Forests": "rforest importance min_depth partial_dependence proximity forest_tree representative_tree",
    "Design and monitoring of trials": "sample_size_surv power_surv gs_design gs_derived gs_monitor gs_rci monitor_plot cond_power cond_error cp_futility curtail_bounds adaptive_design "
                                       "adaptive_analysis adaptive_inference adaptive_logrank adaptive_crp adaptive_plot",
    "Simulation": "sim_surv sim_trial sim_study expand_scenarios sim_describe",
    "Reports and references": "report methods_used estimates sx_references show_versions guide",
}


def inline(text, names):
    """Roles and literals of the docstrings as Markdown; public names become links."""
    text = re.sub(r":(?:func|class|meth|mod):`~?([\w.]+)`", lambda m: f"[`{m[1]}`]({m[1]}.qmd)" if m[1] in names else f"`{m[1]}`", text)
    return re.sub(r"``(.+?)``", r"`\1`", text, flags=re.S)


def sections(doc):
    """The docstring as (title, lines); the first title is empty."""
    lines, out = doc.splitlines(), [("", [])]
    i = 0
    while i < len(lines):
        if i + 1 < len(lines) and lines[i].strip() and re.fullmatch(r"-{3,}", lines[i + 1].strip()):
            out.append((lines[i].strip(), []))
            i += 2
            continue
        out[-1][1].append(lines[i])
        i += 1
    return out


def entries(lines, names):
    """Parameters and results: a name with its type, then its indented description."""
    out = []
    for line in lines:
        if line.strip() and not line.startswith(" "):
            name, _, kind = line.partition(" : ")
            out.append(f"\n**`{name.strip()}`**" + (f" ({inline(kind.strip(), names)})" if kind else "") + "\n")
        else:
            out.append("  " + inline(line.strip(), names) if line.strip() else "")
    return "\n".join(out)


def page(name, names):
    item = getattr(survx, name)
    text = [f"---\ntitle: \"{name}\"\n---\n"]
    if callable(item):
        try:
            signature = re.sub(r"<text of the package>", "...", str(inspect.signature(item)))
            text.append("```python\nsurvx." + name + signature + "\n```\n")
        except (TypeError, ValueError):
            pass
    for title, lines in sections(inspect.getdoc(item) or ""):
        if title:
            text.append(f"\n## {title}\n")
        if title in ("Parameters", "Returns", "Attributes", "Raises", "Other Parameters"):
            text.append(entries(lines, names))
        elif title == "Examples":
            text.append("```python\n" + "\n".join(lines).strip() + "\n```")
        elif title == "See Also":
            text.append(", ".join(f"[`{n}`]({n}.qmd)" if n in names else f"`{n}`" for n in re.findall(r"[A-Za-z_][\w.]*", " ".join(lines))))
        else:
            text.append(inline("\n".join(lines), names))
    return "\n".join(text).rstrip() + "\n"


def main():
    HERE.mkdir(exist_ok=True)
    names = {n for n in survx.__all__ if callable(getattr(survx, n)) and (inspect.getdoc(getattr(survx, n)) or "").strip()}
    listed = {n for v in TOPICS.values() for n in v.split()}
    if listed - names:
        raise SystemExit(f"not public: {sorted(listed - names)}")
    topics = {k: v.split() for k, v in TOPICS.items()}
    parts = sorted(n for n in names - listed if n.startswith(("sim_", "cens_")))
    topics["Simulation"] += parts
    topics["Classes of results and errors"] = sorted(names - listed - set(parts), key=str.lower)
    for old in HERE.glob("*.qmd"):
        old.unlink()
    index = ["---\ntitle: \"Reference\"\n---\n", "Every function has the name, the arguments and the defaults of the R package SurvX.\n"]
    for topic, members in topics.items():
        index.append(f"\n## {topic}\n\n| | |\n|---|---|")
        for n in members:
            (HERE / f"{n}.qmd").write_text(page(n, names), encoding="utf-8", newline="\n")
            first = re.split(r"\n\s*\n|(?<=[.:]) ", inspect.getdoc(getattr(survx, n)), maxsplit=1)[0]
            index.append(f"| [`{n}`]({n}.qmd) | {inline(' '.join(first.split()), names).replace('|', chr(92) + '|')} |")
    (HERE / "index.qmd").write_text("\n".join(index) + "\n", encoding="utf-8", newline="\n")
    print(len(names), "pages")


if __name__ == "__main__":
    main()
