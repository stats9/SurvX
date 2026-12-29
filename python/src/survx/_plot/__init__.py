"""The shared layer of every figure (matplotlib); no figure makes its own title, legend or margins (project rule 15)."""
from ._figure import COMMON, FigureResult, figure

__all__ = ["COMMON", "FigureResult", "figure"]
