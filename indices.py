"""Heat-stress indices, the break-even margin and the evaporative increment.

Temperatures in deg C, vapour pressure in hPa. The heat index follows the United States National Weather Service
algorithm (Rothfusz 1990, with adjustments); the wet-bulb temperature follows Stull (2011).
"""
from pathlib import Path
import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[2]
INP, OUT = ROOT / 'data' / 'input', ROOT / 'data' / 'derived'


def rh_magnus(t, td):
    """Relative humidity (%), Alduchov and Eskridge (1996)."""
    return 100 * np.exp(17.625 * td / (243.04 + td)) / np.exp(17.625 * t / (243.04 + t))


def heat_index(t, td):
    t = np.asarray(t, float); td = np.asarray(td, float)
    r = rh_magnus(t, td); f = t * 9 / 5 + 32
    simple = 0.5 * (f + 61.0 + 1.2 * (f - 68.0) + 0.094 * r)
    hi = (-42.379 + 2.04901523 * f + 10.14333127 * r - 0.22475541 * f * r - 6.83783e-3 * f ** 2 - 5.481717e-2 * r ** 2
          + 1.22874e-3 * f ** 2 * r + 8.5282e-4 * f * r ** 2 - 1.99e-6 * f ** 2 * r ** 2)
    hi = np.where((r < 13) & (f >= 80) & (f <= 112),
                  hi - ((13 - r) / 4) * np.sqrt(np.clip((17 - np.abs(f - 95)) / 17, 0, None)), hi)
    hi = np.where((r > 85) & (f >= 80) & (f <= 87), hi + ((r - 85) / 10) * ((87 - f) / 5), hi)
    return (np.where((simple + f) / 2 < 80, simple, hi) - 32) * 5 / 9


def _stull(t, rh):
    return (t * np.arctan(0.151977 * np.sqrt(rh + 8.313659)) + np.arctan(t + rh) - np.arctan(rh - 1.676331)
            + 0.00391838 * rh ** 1.5 * np.arctan(0.023101 * rh) - 4.686035)


def wet_bulb(t, td):
    """Wet-bulb temperature for observed and reference hours; humidity limited to the valid range of 5-99 %."""
    return _stull(t, np.clip(rh_magnus(t, td), 5, 99))


def e_sat(t):
    return 6.112 * np.exp(17.67 * t / (t + 243.5))


def wet_bulb_state(t, td):
    """Wet-bulb temperature for constructed states in the margin calculation (humidity from vapour pressures)."""
    return _stull(t, 100 * e_sat(td) / e_sat(t))


def swbgt(t, td):
    return 0.567 * t + 0.393 * e_sat(td) + 3.94


def humidex(t, td):
    return t + 0.5555 * (6.11 * np.exp(5417.7530 * (1 / 273.16 - 1 / (273.15 + td))) - 10)


def margin(index, t, td, cooling=0.5):
    """Break-even margin x*: the dew-point excess at which a site cooler by `cooling` has the same index value as its
    warmer comparator at (t, td). NaN when there is no solution before saturation."""
    target = float(index(t, td)); top = t - cooling - td
    g = lambda x: float(index(t - cooling, td + x)) - target
    return brentq(g, 0, top) if top > 0 and g(0) < 0 < g(top) else np.nan


def evaporative_increment(t, td, cooling=0.5, p=1000.0):
    """Dew-point rise when the energy of `cooling` is used entirely to evaporate water into the same air."""
    e0 = e_sat(td); q1 = 0.622 * e0 / (p - 0.378 * e0) + 1005 * cooling / 2.45e6
    x = np.log(q1 * p / (0.622 + 0.378 * q1) / 6.112)
    return 243.5 * x / (17.67 - x) - td
