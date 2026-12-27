def powder_peaks(structure, wavelength: float, two_theta: tuple[float, float], min_intensity: float = 0.5):
    """
    Simulate a powder X-ray diffraction pattern.

    Returns the peaks as (2θ in degrees, relative intensity in %, d-spacing in Å, list of hkl).
    """
    from pymatgen.analysis.diffraction.xrd import XRDCalculator
    from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

    # The conventional cell gives the hkl labels used in textbooks and reference cards.
    cell = SpacegroupAnalyzer(structure, symprec=0.1).get_conventional_standard_structure()
    pattern = XRDCalculator(wavelength=wavelength, symprec=0.1).get_pattern(cell, two_theta_range=two_theta)
    return [
        (float(x), float(y), float(d), [tuple(h["hkl"]) for h in hkls])
        for x, y, d, hkls in zip(pattern.x, pattern.y, pattern.d_hkls, pattern.hkls, strict=True)
        if y >= min_intensity
    ]
