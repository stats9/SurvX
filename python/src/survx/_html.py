"""The pieces of the HTML files of report(): style, tables and figures as pictures inside the file."""
import base64
import html
import io

import numpy as np

from . import _format as fmt

STYLE = ("<style>body{font-family:system-ui,sans-serif;max-width:1100px;margin:2em auto;color:#222;line-height:1.5}table{border-collapse:collapse;font-size:13px;margin:1em 0}"
         "th,td{border-bottom:1px solid #ddd;padding:4px 8px;text-align:right}th:nth-child(2),td:nth-child(2),td:last-child,th:last-child{text-align:left}"
         "pre{background:#f6f6f6;padding:1em;overflow-x:auto}img{max-width:100%}</style>")


def escape(v):
    return html.escape(str(v), quote=False)


def html_table(cols):
    row = lambda cells, tag: "<tr>" + "".join(f"<{tag}>{escape(c)}</{tag}>" for c in cells) + "</tr>"
    return "<table>" + row(cols, "th") + "".join(row(r, "td") for r in zip(*(v if isinstance(v, list) else fmt.format_real(v) if v.dtype.kind == "f" else v for v in cols.values()))) + "</table>"


def image(draw, name, width, height, say=False):
    """One figure, drawn by draw(figsize=), as a picture inside the file; a figure that cannot be drawn for this result is left out, or named with the reason (say)."""
    import matplotlib.pyplot as plt

    from ._errors import SurvXError
    try:
        f = draw(figsize=(width, height))
    except SurvXError as e:
        return f"<p>Figure not drawn ({escape(name)}): {escape(e)}</p>" if say else ""
    data = io.BytesIO()
    f.fig.savefig(data, format="png", dpi=110)
    plt.close(f.fig)
    return f"<img alt='{escape(name)}' src='data:image/png;base64,{base64.b64encode(data.getvalue()).decode()}'/>"
