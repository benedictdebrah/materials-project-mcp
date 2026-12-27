"""Limits that separate real property values from failed calculations.

The Materials Project keeps some failed calculations, such as bulk moduli of millions of GPa.
Ranked without a limit, those come first. The limits sit above the highest known real values
(diamond: K about 440 GPa, G about 520 GPa).
"""

LIMITS = {
    "bulk_modulus": (0, 500),  # GPa
    "shear_modulus": (0, 550),  # GPa
    "dielectric_constant": (1, 1000),
    "refractive_index": (1, 10),
    "piezoelectric": (0, 50),  # C/m²
}


def plausible(name: str, value: float | None) -> bool:
    """Whether a value can be real. Missing values and unlisted properties count as plausible."""
    if value is None or name not in LIMITS:
        return True
    low, high = LIMITS[name]
    return low <= value <= high
