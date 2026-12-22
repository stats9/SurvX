from ._references import BIB


def references(keys):
    """Full references for the given keys, the same text as R's sx_references()."""
    return [BIB[k][1] for k in keys]


def short(keys):
    return [BIB[k][0] for k in keys]
