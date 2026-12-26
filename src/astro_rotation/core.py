"""SPARC-style ingestion and conventional, fixed-M/L baseline models."""
from dataclasses import dataclass
from pathlib import Path
import re
import numpy as np
from scipy.optimize import least_squares


@dataclass(frozen=True)
class RotationCurve:
    """One galaxy: radii in kpc, speeds and uncertainties in km/s."""
    galaxy: str
    radius: np.ndarray
    observed: np.ndarray
    uncertainty: np.ndarray
    gas: np.ndarray
    disk: np.ndarray
    bulge: np.ndarray

    def __post_init__(self):
        fields = ("radius", "observed", "uncertainty", "gas", "disk", "bulge")
        for key in fields:
            arr = np.asarray(getattr(self, key), dtype=float)
            if arr.ndim != 1 or not np.all(np.isfinite(arr)):
                raise ValueError(f"{key} must be a finite one-dimensional array")
            arr = arr.copy()
            arr.flags.writeable = False
            object.__setattr__(self, key, arr)
        n = len(self.radius)
        if n < 3 or any(len(getattr(self, k)) != n for k in fields):
            raise ValueError("At least three matched measurements are required")
        if np.any(self.radius <= 0) or np.any(self.uncertainty <= 0):
            raise ValueError("Radii and velocity uncertainties must be positive")
        if np.any(self.observed < 0):
            raise ValueError("Observed circular speeds must be nonnegative")


def read_sparc(path: str | Path) -> dict[str, RotationCurve]:
    """Read whitespace-delimited SPARC MassModels_Lelli2016c.mrt rows.

    Expected columns: ID D R Vobs eVobs Vgas Vdisk Vbul SBdisk SBbul.
    Headers are skipped. Numeric data rows are validated, not silently repaired.
    """
    groups = {}
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        parts = line.split()
        if len(parts) != 10 or not re.fullmatch(r"[A-Za-z0-9+_.-]+", parts[0]):
            continue
        if not any(c.isalpha() for c in parts[0]):
            continue
        try:
            nums = [float(x) for x in parts[1:]]
        except ValueError:
            continue
        if not np.all(np.isfinite(nums)):
            raise ValueError(f"Nonfinite data in {parts[0]}")
        groups.setdefault(parts[0], []).append(nums)
    if not groups:
        raise ValueError("No SPARC-format measurements found")
    curves = {}
    for name, rows in sorted(groups.items()):
        data = np.asarray(rows)
        data = data[np.argsort(data[:, 1])]
        curves[name] = RotationCurve(name, *(data[:, i] for i in range(1, 7)))
    return curves


def baryon_v2(curve: RotationCurve, disk_ml: float = .5, bulge_ml: float = .7):
    """Compute signed squared-speed contributions, with fixed stellar M/L."""
    if not np.isfinite([disk_ml, bulge_ml]).all() or min(disk_ml, bulge_ml) < 0:
        raise ValueError("Mass-to-light ratios must be finite and nonnegative")
    def signed_square(v):
        return v * np.abs(v)
    return signed_square(curve.gas) + disk_ml * signed_square(curve.disk) + bulge_ml * signed_square(curve.bulge)


def nfw_v2(radius, v_scale, r_scale):
    """NFW profile normalized to v_scale at r_scale (not virial velocity)."""
    r = np.asarray(radius, dtype=float)
    if not np.isfinite([v_scale, r_scale]).all() or v_scale < 0 or r_scale <= 0 or not np.all(np.isfinite(r)) or np.any(r <= 0):
        raise ValueError("Require finite positive radii and scale radius, nonnegative scale speed")
    x = r / r_scale
    # Small-x series avoids cancellation in log(1+x)-x/(1+x).
    f = np.where(x < 1e-4, x*x*(.5 - 2*x/3 + .75*x*x),
                 np.log1p(x) - x/(1+x))
    return v_scale**2 * (f/x) / (np.log(2.)-.5)


def fit_curve(curve: RotationCurve, model="baryons", *, disk_ml=.5, bulge_ml=.7,
              error_floor=None):
    """Fit one curve with fixed stellar M/L and independent Gaussian errors.

    Return fit statistics and parameters. AIC/BIC omit a shared likelihood
    constant; compare only fits to the same data with identical errors.
    """
    n = len(curve.radius)
    if error_floor is not None and (not np.isfinite(error_floor) or error_floor <= 0):
        raise ValueError("error_floor must be positive")
    sigma = curve.uncertainty if error_floor is None else np.maximum(curve.uncertainty, error_floor)
    vb = baryon_v2(curve, disk_ml, bulge_ml)
    if model == "baryons":
        total = vb
        params, ok, k = {}, True, 0
    elif model == "nfw":
        if n <= 2:
            raise ValueError("NFW fit requires more than two measurements")
        def objective(p):
            v2 = vb + nfw_v2(curve.radius, np.exp(p[0]), np.exp(p[1]))
            return (np.sqrt(np.maximum(v2, 0)) - curve.observed) / sigma
        v0 = max(float(np.max(curve.observed)), 1.)
        r0 = float(np.median(curve.radius))
        lo = np.log([1e-4, max(float(np.min(curve.radius))*1e-3, 1e-8)])
        hi = np.log([max(v0*100, 10.), max(float(np.max(curve.radius))*1e3, 1.)])
        start = np.clip(np.log([v0, r0]), lo + 1e-8, hi - 1e-8)
        result = least_squares(objective, start, bounds=(lo, hi), max_nfev=10000)
        v, r = np.exp(result.x)
        params = {"v_scale": float(v), "r_scale": float(r)}
        total = vb + nfw_v2(curve.radius, v, r)
        ok, k = bool(result.success), 2
    else:
        raise ValueError("model must be 'baryons' or 'nfw'")
    # Negative total v² is unphysical; retain the row and flag the fit.
    negative = int(np.count_nonzero(total < 0))
    predicted = np.sqrt(np.maximum(total, 0))
    residual = predicted - curve.observed
    chi2 = float(np.sum((residual/sigma)**2))
    return {"galaxy": curve.galaxy, "model": model, "n": n, "k": k,
            "chi2": chi2, "rmse": float(np.sqrt(np.mean(residual**2))),
            "aic_relative": chi2+2*k, "bic_relative": chi2+k*np.log(n),
            "negative_v2_points": negative, "valid": ok and negative == 0,
            **params}
