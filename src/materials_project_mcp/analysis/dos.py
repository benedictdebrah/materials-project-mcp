import numpy as np


def summarize_dos(dos, tolerance: float = 1e-3) -> dict:
    """
    Return the band gap and band edges (eV) of an electronic density of states.

    `zero` is the energy to plot as 0: the top of the valence band if there is a gap,
    otherwise the Fermi level.
    """
    gap = float(dos.get_gap(tol=tolerance, abs_tol=True))
    if gap <= 0:
        return {"gap": 0.0, "vbm": None, "cbm": None, "zero": float(dos.efermi)}
    cbm, vbm = dos.get_cbm_vbm(tol=tolerance, abs_tol=True)
    return {"gap": gap, "vbm": float(vbm), "cbm": float(cbm), "zero": float(vbm)}


def dos_window(dos, zero: float, low: float, high: float):
    """Return energies relative to `zero` and spin densities inside [low, high]."""
    energies = np.asarray(dos.energies) - zero
    keep = (energies >= low) & (energies <= high)
    return energies[keep], {spin: np.asarray(values)[keep] for spin, values in dos.densities.items()}
