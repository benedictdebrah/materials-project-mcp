<!-- Made by scripts/build_docs.py. Do not edit by hand. -->

# How far to trust Materials Project values

All values are computed with density functional theory (DFT) at 0 K without pressure, unless a tool says otherwise.
Use them to choose what to study, not as measurements.

| Property | What to expect | Watch out for |
|---|---|---|
| Lattice parameters | Usually within 1-2% of experiment | Layered materials, where weak forces matter, are worse |
| Band gap | Usually too small, often by 30-50% | Some semiconductors appear as metals |
| Energy above hull | Good for ranking phases of similar chemistry | Differences of a few tens of meV/atom are within the error |
| Elastic moduli | Often within about 15% of experiment [1] | Failed calculations give impossible values |
| Magnetic ordering | Often only the ferromagnetic state was tried | The real ground state can be antiferromagnetic |
| Phases named from a measured XRD pattern | Often right for mixtures of two phases, less so for three | Experimental. A good fit does not prove the answer |
| Simulated XRD | Good for identifying phases | Peaks shift with the lattice error; no texture or peak widths |
| Battery voltage | Good for comparing materials | Capacity is the theoretical limit |

## Is a material with energy above hull greater than 0 impossible to make?

No. Of the metastable materials seen experimentally, half lie within about 15 meV/atom of the hull and 90% within
about 67 meV/atom [2]. It depends strongly on the chemistry. Equally, a stable material may never have been made.

## Rules for comparing values

1. Compare values computed with the same method. PBE, PBE+U, SCAN and r2SCAN give different energies and band gaps.
2. Check the space group: polymorphs of one formula can have very different properties.
3. "n/a" means not calculated. It does not mean zero.

## Sources

1. M. de Jong et al., Sci. Data 2, 150009 (2015)
2. W. Sun et al., Sci. Adv. 2, e1600225 (2016)

More: https://docs.materialsproject.org/methodology
