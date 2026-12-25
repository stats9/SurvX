"""Writes the guides (guides/*.qmd) as executed Jupyter notebooks into src/survx/guides/, which are part of the installed package (survx.guide()).

    python build_notebooks.py [name ...]     run the guides and write the notebooks (needs jupyter, matplotlib, pandas, scikit-learn, statsmodels, lifelines)
    python build_notebooks.py --check        stops if a notebook is not that of the present text of its guide
"""
import hashlib
import json
import pathlib
import re
import shutil
import sys

HERE = pathlib.Path(__file__).resolve().parent
TARGET = HERE.parent / "src" / "survx" / "guides"
FOLDERS = ("data", "precomputed")
START = "*Run the cells from top to bottom. Text and results belong to survx {version}; the notebook with its data is copied into a folder by* `survx.guide(\"{name}\", folder=\"...\")`."


def source_key(path):
    return hashlib.sha256(path.read_text(encoding="utf-8").encode()).hexdigest()


def cells_of(text, name, version):
    """The guide as a list of (kind, source, hidden)."""
    head, body = re.fullmatch(r"---\n(.*?)\n---\n(.*)", text, flags=re.S).groups()
    title = re.search(r'^title: "?(.*?)"?$', head, flags=re.M)[1].replace('\\"', '"')
    out = [("markdown", f"# {title}\n\n{START.format(version=version, name=name)}", False)]
    for part in re.split(r"(```\{python\}\n.*?```)", body, flags=re.S):
        code = re.fullmatch(r"```\{python\}\n(.*?)\n?```", part, flags=re.S)
        if not code:
            if part.strip():
                out.append(("markdown", part.strip(), False))
            continue
        lines = code[1].split("\n")
        options = dict(re.match(r"#\| ([\w-]+): *(.*)", x).groups() for x in lines if x.startswith("#|"))
        source = "\n".join(x for x in lines if not x.startswith("#|")).strip()
        for folder in FOLDERS:
            source = source.replace(f"../{folder}/", f"{folder}/")
        if options.get("eval") == "false":
            out.append(("markdown", f"```python\n{source}\n```", False))
            continue
        out.append(("code", source, options.get("echo") == "false"))
        if "fig-cap" in options:
            out.append(("markdown", "*" + options["fig-cap"].strip().strip('"').replace("*", "") + "*", False))
    return out


def build(path):
    import nbclient
    import nbformat

    import survx
    book = nbformat.v4.new_notebook()
    book.metadata = {"kernelspec": {"name": "python3", "display_name": "Python 3", "language": "python"}, "language_info": {"name": "python"},
                     "survx": {"source": source_key(path)}}
    for i, (kind, source, hidden) in enumerate(cells_of(path.read_text(encoding="utf-8"), path.stem, survx.__version__)):
        cell = nbformat.v4.new_code_cell(source) if kind == "code" else nbformat.v4.new_markdown_cell(source)
        cell.id = f"cell-{i}"
        if hidden:
            cell.metadata = {"jupyter": {"source_hidden": True}, "tags": ["hide-input"]}
        book.cells.append(cell)
    nbclient.NotebookClient(book, timeout=600, kernel_name="python3", resources={"metadata": {"path": str(TARGET)}}, record_timing=False).execute()
    for cell in book.cells:                                              # a warning is shown without the temporary file of the kernel and without the line of code
        for output in cell.get("outputs", []):
            if output.output_type == "stream" and output.name == "stderr":
                output.text = re.sub(r"^\S.*?:\d+: (\w*Warning: .*)\n(?:  .*\n?)?", r"\1\n", output.text, flags=re.M)
    text = nbformat.writes(book)
    for private in {str(pathlib.Path.home()), str(pathlib.Path.home()).replace("\\", "/"), pathlib.Path.home().name}:
        if private in text:
            raise SystemExit(f"{path.name}: the output names a folder of this computer")
    (TARGET / f"{path.stem}.ipynb").write_text(text + "\n", encoding="utf-8", newline="\n")
    print(path.stem, f"{len(text) / 1024:.0f} KB", flush=True)


def main():
    guides = sorted((HERE / "guides").glob("*.qmd"))
    if sys.argv[1:] == ["--check"]:
        bad = [p.stem for p in guides if not (TARGET / f"{p.stem}.ipynb").is_file()
               or json.loads((TARGET / f"{p.stem}.ipynb").read_text(encoding="utf-8"))["metadata"]["survx"]["source"] != source_key(p)]
        bad += [p.stem for p in TARGET.glob("*.ipynb") if p.stem not in {q.stem for q in guides}]
        bad += [f"{k}/{p.name}" for k in FOLDERS for p in (HERE / k).glob("*.csv") if not (TARGET / k / p.name).is_file() or (TARGET / k / p.name).read_bytes() != p.read_bytes()]
        if bad:
            raise SystemExit(f"not up to date, run build_notebooks.py: {', '.join(bad)}")
        print(f"All {len(guides)} notebooks belong to the present guides.")
        return
    for folder in FOLDERS:
        (TARGET / folder).mkdir(parents=True, exist_ok=True)
        for file in (HERE / folder).glob("*.csv"):
            shutil.copyfile(file, TARGET / folder / file.name)
    for path in guides:
        if not sys.argv[1:] or path.stem in sys.argv[1:]:
            build(path)


if __name__ == "__main__":
    main()
