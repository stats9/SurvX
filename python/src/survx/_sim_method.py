"""The method simulate() of the fitted models (r/R/simulate_fit.R); the numbers are drawn in _sim_fit.py."""
import numpy as np

from . import _ew
from ._args import public
from ._errors import InvalidInputError

DOC = """New outcomes for given covariates, drawn from the curves that ``predict()`` of the fit gives.

        The time is found by inversion of the distribution function of the event and, with competing causes, the cause is drawn in proportion to the increments of
        the cumulative incidences (Beyersmann et al. 2009). For the Cox models the times are the event times of the fitted data (the curves are step functions); for
        the parametric models they are continuous, taken linear on a grid of 1000 times graded towards zero.

        Parameters
        ----------
        nsim : int
            The number of data sets.
        rng : int or numpy.random.Generator
            Required: the whole number or generator that the random numbers come from. The same number gives the numbers of R with ``rng = "core"``.
        newdata : data frame or dict
            The covariates, one row per subject to be drawn; required. Give the data of the fit for a parametric bootstrap.
        censoring : censoring mechanism, dict, function or list, optional
            As in :func:`sim_surv`; none by default.
        tmax : float, optional
            The time up to which the curves are used (the largest observed time of the fit); later events are censored there.

        Returns
        -------
        Columns
            ``newdata`` with the columns ``time`` and ``status`` (0 censored, else the cause), or a list of ``nsim`` such data sets. It is accepted as ``data`` by every
            function of the package; ``to_frame()`` gives a pandas data frame.

        Notes
        -----
        Strata, offsets and the other options of the fit are honoured as far as ``predict()`` supports them. Models that do not specify the distribution of the
        data (``fg()``, frailty, binomial and pseudo-observation regressions, the nonparametric estimates, landmark models) refuse with the way out.
        """


def simulator(step, competing):
    """The method simulate() of a class of fits."""
    def simulate(self, nsim=1, rng=None, newdata=None, censoring=None, tmax=None):
        from ._sim_fit import draw_sets                      # here: the simulator itself uses the models
        from ._sim_spec import ew
        if getattr(self, "estimation", None) == "weighted":
            raise InvalidInputError("simulate() is not defined for a weighted directcif() model: it describes the incidence of one cause only, so the competing events of new data are not specified; use estimation=\"joint\" or csc()")
        if competing:
            return draw_sets(self, lambda x, t, k: self.predict(x, times=t, cause=k), self.K, step, nsim, newdata, censoring, tmax, rng)
        return draw_sets(self, lambda x, t, k: ew(_ew.COMPLEMENT, np.asarray(self.predict(x, times=t, type="survival"), dtype=np.float64)), 1, step, nsim, newdata, censoring, tmax, rng)
    simulate.__doc__ = DOC
    return public("simulate")(simulate)
