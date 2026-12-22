"""ADR-008: there is no hidden seed. Every function that resamples takes a required keyword `rng`."""
import numbers

import numpy as np

from ._errors import InvalidInputError, InvalidTypeError

SEED_LIMIT = 2 ** 64          # the core takes an unsigned 64-bit seed (R: seed up to .Machine$integer.max)


def resolve_seed(rng, name="rng"):
    """The 64-bit seed that goes to the core.

    rng: a whole number 0 <= rng < 2**64, or a numpy.random.Generator (one 64-bit draw is taken from it).
    bool, negative numbers, floats, None and numpy.random.RandomState are rejected with a clear error.
    """
    if rng is None:
        raise InvalidTypeError(f"{name} is required and has no default (no hidden seed): give a whole number "
                               f"0 <= {name} < 2**64 or a numpy.random.Generator, e.g. {name}=numpy.random.default_rng(1)")
    if isinstance(rng, np.random.Generator):
        return int(rng.integers(0, SEED_LIMIT, dtype=np.uint64))
    if isinstance(rng, np.random.RandomState):
        raise InvalidTypeError(f"{name}: numpy.random.RandomState is not supported; use numpy.random.default_rng(seed)")
    if isinstance(rng, (bool, np.bool_)):
        raise InvalidTypeError(f"{name} must be a whole number or a numpy.random.Generator, not a bool")
    if isinstance(rng, numbers.Integral):
        v = int(rng)
        if v < 0:
            raise InvalidInputError(f"{name} must not be negative (got {v})")
        if v >= SEED_LIMIT:
            raise InvalidInputError(f"{name} must be smaller than 2**64 (got {v})")
        return v
    if isinstance(rng, numbers.Real):
        raise InvalidTypeError(f"{name} must be a whole number, not a float ({rng!r}); write {name}=int(...) if it is whole")
    raise InvalidTypeError(f"{name} must be a whole number or a numpy.random.Generator, not {type(rng).__name__}")
