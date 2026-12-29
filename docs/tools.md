<!-- Made by scripts/build_docs.py. Do not edit by hand. -->

# Tool reference

All 34 tools. You do not need to know their names: ask your question, and the assistant picks the tools. This page is for checking what is possible.

- [Start from a question](#start-from-a-question)
- [Find and describe](#find-and-describe)
- [Electrons and phonons](#electrons-and-phonons)
- [Properties](#properties)
- [Compare with experiments](#compare-with-experiments)
- [Surfaces, films and batteries](#surfaces-films-and-batteries)
- [Reference data](#reference-data)

## Start from a question

### identify_structure

Match your own crystal structure, from a CIF or POSCAR, to materials in the database.

| Input | Type | Default | Meaning |
|---|---|---|---|
| `structure` | text | **required** | The full text of a CIF or POSCAR file. |
| `file_format` | `cif` or `poscar` | `cif` | Format of the text. |

### identify_phases

Name the phases in a measured powder XRD pattern, including mixtures. Experimental.

Takes 1 to 10 minutes. If the answer is "still running", call again with the same inputs to get the result.
Ask the user which elements the sample can contain, and never guess them from the file name.

| Input | Type | Default | Meaning |
|---|---|---|---|
| `pattern_file` | text | **required** | Full path of the measured pattern on this computer: .xy (2θ and intensity), .xrdml, .raw or .rasx. |
| `elements` | list of text | **required** | Every element that may be in the sample, e.g. ['Li', 'Fe', 'P', 'O']. Include O, C and H if oxides, carbonates or hydroxides are possible. |
| `include_metals` | yes/no | no | Also try pure elements, alloys and carbides in a sample that contains oxygen. |
| `radiation` | `Cu` or `Co` or `Cr` or `Fe` or `Mo` | `Cu` | X-ray tube of the diffractometer. |
| `instrument` | text | `Aeris-fds-Pixcel1d-Medipix3` | Dara's name for the diffractometer. A wrong name returns the full list. |

### screen_materials

Find the best materials for a purpose: filter on several properties and rank the matches.

Values that cannot be real, from failed calculations, are left out automatically.

| Input | Type | Default | Meaning |
|---|---|---|---|
| `ranges` | object | **required** | Property limits as [minimum, maximum], with null for no limit. For example {'band_gap': [1.1, 1.7], 'bulk_modulus': [100, null]}. Units: band_gap eV, moduli GPa, piezoelectric C/m², magnetisation μB/Å³, density g/cm³, energy_above_hull eV/atom. |
| `rank_by` | `band_gap` or `bulk_modulus` or `shear_modulus` or `dielectric_constant` or `refractive_index` or `piezoelectric` or `magnetisation` or `density` or `energy_above_hull` | `energy_above_hull` | Property to rank the matches by. |
| `highest_first` | yes/no | no | True ranks the highest value first. |
| `elements` | list of text | none | Elements it must contain. |
| `exclude_elements` | list of text | none | Elements to avoid, e.g. ['Pb', 'Cd', 'Hg'] for toxicity. |
| `max_elements` | whole number | none | Maximum number of different elements. Between 1 and 10. |
| `experimental_only` | yes/no | no | Only materials that have been seen experimentally. |
| `direct_gap_only` | yes/no | no | Only materials with a direct band gap. |
| `max_energy_above_hull` | number | `0.05` | Stability limit in eV/atom. 0 means only stable materials. At least 0. |
| `max_results` | whole number | `20` | Maximum number of results. Between 1 and 100. |
| `as_csv` | yes/no | no | Return the results as CSV instead of a table. |

### find_alternatives

Find replacements for a material, for example without a toxic, rare or expensive element.

Lists materials where an excluded element is directly swapped for another, and materials
whose atoms are arranged in a similar way.

| Input | Type | Default | Meaning |
|---|---|---|---|
| `material_id` | text | **required** | Materials Project ID, e.g. 'mp-149'. Use search_materials to find it. |
| `exclude_elements` | list of text | none | Elements to avoid, e.g. ['Pb'] or ['Co']. |
| `require_elements` | list of text | none | Elements it must contain. |
| `band_gap` | [minimum, maximum] | none | Band gap limits in eV as [minimum, maximum]. |
| `max_energy_above_hull` | number | `0.05` | Stability limit in eV/atom. At least 0. |
| `max_results` | whole number | `15` | Maximum number of results. Between 1 and 100. |

### compare_materials

Compare materials side by side: structure, stability, electronic, mechanical and other properties.

Warns when the band gaps come from different methods and so should not be compared directly.

| Input | Type | Default | Meaning |
|---|---|---|---|
| `material_ids` | list of text | **required** | 2 to 8 Materials Project IDs to compare. |

### get_synthesis_recipes

Find published ways to make a material: precursors, heating steps and the source paper.

| Input | Type | Default | Meaning |
|---|---|---|---|
| `formula` | text | **required** | Formula of the material to make, e.g. 'LiFePO4'. |
| `max_results` | whole number | `5` | Maximum number of recipes. Between 1 and 20. |

### export_notebook

Turn an analysis into a Jupyter notebook that repeats it without an AI assistant.

Returns the content of an .ipynb file. Save it unchanged, or give it to the user to save.

| Input | Type | Default | Meaning |
|---|---|---|---|
| `title` | text | **required** | Title of the notebook. |
| `steps` | list of object | **required** | The tool calls to repeat, in order. |

## Find and describe

### search_materials

Find materials by composition, band gap and stability. Give at least one filter.

Results are sorted by energy above hull, most stable first, and the total number of
matches is always reported.

| Input | Type | Default | Meaning |
|---|---|---|---|
| `elements` | list of text | none | Elements it must contain, e.g. ['Si', 'O']. Others may be present; for an exact set use chemsys. |
| `exclude_elements` | list of text | none | Elements it must not contain, e.g. ['Pb']. |
| `formula` | text | none | Formula ('LiFePO4'), anonymous formula ('ABC3') or wildcard ('*2O3'). |
| `chemsys` | text | none | Exact chemical system: 'Li-Fe-O' finds materials made of exactly these elements. |
| `band_gap_min` | number | none | Minimum band gap in eV. At least 0. |
| `band_gap_max` | number | none | Maximum band gap in eV. At least 0. |
| `energy_above_hull_max` | number | none | Maximum energy above hull in eV/atom. 0.05 includes near-stable materials. At least 0. |
| `is_stable` | yes/no | none | True: only on the convex hull. False: only NOT on it. Leave out for both. |
| `max_results` | whole number | `50` | Maximum number of results to show. Between 1 and 200. |

### get_structure_by_id

Get a crystal structure: space group, lattice parameters, atomic positions and a CIF.

Lattice parameters are given for both the conventional cell (used in textbooks and XRD)
and the smaller primitive cell (used in calculations).

| Input | Type | Default | Meaning |
|---|---|---|---|
| `material_id` | text | **required** | Materials Project ID, e.g. 'mp-149'. Use search_materials to find it. |
| `cif_cell` | `conventional` or `primitive` | `conventional` | Which cell to write in the CIF file. |

### describe_structure

Describe a crystal structure in words: how each atom is surrounded, with bond lengths.

| Input | Type | Default | Meaning |
|---|---|---|---|
| `material_id` | text | **required** | Materials Project ID, e.g. 'mp-149'. Use search_materials to find it. |

### get_phase_diagram

Get the phase diagram of a chemical system: which compounds are stable, with a plot.

Shows what a sample made of these elements should turn into at equilibrium.

| Input | Type | Default | Meaning |
|---|---|---|---|
| `chemsys` | text | **required** | 2 to 4 elements, e.g. 'Li-Fe-O'. |
| `near_hull` | number | `0.025` | Also list materials up to this energy above the hull, in eV/atom. Between 0 and 0.2. |

### get_pourbaix_diagram

Get a Pourbaix diagram: what is stable in water at each pH and potential, with a plot.

Useful for corrosion, electrocatalysis and dissolution. Several elements are mixed in equal amounts,
or in the ratio of the material if one is given.

| Input | Type | Default | Meaning |
|---|---|---|---|
| `elements` | list of text | **required** | 1 to 3 elements other than O and H, e.g. ['Fe']. |
| `ph` | number | `7` | pH at which to report the stable state. Between -2 and 16. |
| `potential` | number | `0` | Potential in V against SHE at which to report it. Between -4 and 4. |
| `material_id` | text | none | Optional: also report how unstable this solid is in water at that point. |

### get_thermo_stability

Get thermodynamic stability: energy above hull, formation energy and what it decomposes into.

| Input | Type | Default | Meaning |
|---|---|---|---|
| `material_ids` | list of text | **required** | Materials Project IDs, e.g. ['mp-149', 'mp-13']. |
| `thermo_types` | list of `GGA_GGA+U_R2SCAN` or `GGA_GGA+U` or `R2SCAN` | `GGA_GGA+U_R2SCAN` | Which set of calculations to use. The default mixes all of them and suits most cases. |

### get_doi

Get the DOI to cite for a Materials Project entry, and BibTeX for the papers behind its structure.

| Input | Type | Default | Meaning |
|---|---|---|---|
| `material_id` | text | **required** | Materials Project ID, e.g. 'mp-149'. Use search_materials to find it. |
| `max_references` | whole number | `10` | Maximum number of source papers to list. Between 0 and 50. |

## Electrons and phonons

### get_electronic_bandstructure

Plot the electronic band structure, with the band gap and whether it is direct.

| Input | Type | Default | Meaning |
|---|---|---|---|
| `material_id` | text | **required** | Materials Project ID, e.g. 'mp-149'. Use search_materials to find it. |
| `path_type` | `setyawan_curtarolo` or `hinuma` or `latimer_munro` | `setyawan_curtarolo` | Convention for the path through reciprocal space. They differ in route and labels only. |

### get_electronic_dos_by_id

Plot the electronic density of states, with the band gap and band edges.

| Input | Type | Default | Meaning |
|---|---|---|---|
| `material_id` | text | **required** | Materials Project ID, e.g. 'mp-149'. Use search_materials to find it. |

### get_charge_density_by_id

Summarise the valence charge density: electron count, range and spin.

The full grid has hundreds of thousands of points, so this gives a summary and a plot
of the density averaged along each lattice direction. Slower than most tools.

| Input | Type | Default | Meaning |
|---|---|---|---|
| `material_ids` | text | **required** | Materials Project ID, e.g. 'mp-149'. Use search_materials to find it. |

### get_phonon_bandstructure

Plot the phonon band structure and report whether the structure is dynamically stable.

| Input | Type | Default | Meaning |
|---|---|---|---|
| `material_id` | text | **required** | Materials Project ID, e.g. 'mp-149'. Use search_materials to find it. |

### get_phonon_dos_by_id

Plot the phonon density of states, with heat capacity and zero-point energy.

| Input | Type | Default | Meaning |
|---|---|---|---|
| `material_id` | text | **required** | Materials Project ID, e.g. 'mp-149'. Use search_materials to find it. |

## Properties

### get_elastic_constants

Get mechanical properties: bulk, shear and Young's modulus, Poisson ratio and elastic tensor.

| Input | Type | Default | Meaning |
|---|---|---|---|
| `material_ids` | list of text | **required** | Materials Project IDs, e.g. ['mp-149', 'mp-13']. |

### get_magnetic_data_by_id

Get magnetic ordering, total magnetisation and the moment on each magnetic atom.

| Input | Type | Default | Meaning |
|---|---|---|---|
| `material_ids` | list of text | **required** | Materials Project IDs, e.g. ['mp-149', 'mp-13']. |

### get_dielectric_data_by_id

Get the dielectric constant (electronic and ionic parts), refractive index and tensors.

| Input | Type | Default | Meaning |
|---|---|---|---|
| `material_id` | text | **required** | Materials Project ID, e.g. 'mp-149'. Use search_materials to find it. |

### get_piezoelectric_data

Get the piezoelectric tensor and its largest response.

| Input | Type | Default | Meaning |
|---|---|---|---|
| `material_id` | text | **required** | Materials Project ID, e.g. 'mp-149'. Use search_materials to find it. |

### get_oxidation_states

Get the likely oxidation state of each element in a material.

| Input | Type | Default | Meaning |
|---|---|---|---|
| `material_id` | text | **required** | Materials Project ID, e.g. 'mp-149'. Use search_materials to find it. |
| `formula` | text | none | No longer needed. Ignored; use material_id. |

### get_cohesive_energy

Get the cohesive energy: the energy change when free atoms form the crystal.

| Input | Type | Default | Meaning |
|---|---|---|---|
| `material_ids` | list of text | **required** | Materials Project IDs, e.g. ['mp-149', 'mp-13']. |
| `normalization` | `atom` or `formula_unit` | `atom` | Give the energy per atom or per formula unit. |

## Compare with experiments

### get_diffraction_patterns

Simulate a powder X-ray diffraction (XRD) pattern: peak positions, intensities and hkl.

| Input | Type | Default | Meaning |
|---|---|---|---|
| `material_id` | text | **required** | Materials Project ID, e.g. 'mp-149'. Use search_materials to find it. |
| `source` | `CuKa` or `CoKa` or `MoKa` or `CrKa` or `FeKa` or `AgKa` | `CuKa` | X-ray source of the instrument. |
| `two_theta_min` | number | `5` | Start of the 2θ range in degrees. Between 0 and 180. |
| `two_theta_max` | number | `90` | End of the 2θ range in degrees. Between 0 and 180. |

### get_xRay_absorption_spectra

Plot computed X-ray absorption spectra (XANES, EXAFS, XAFS), one panel per element and edge.

| Input | Type | Default | Meaning |
|---|---|---|---|
| `material_ids` | list of text | **required** | Materials Project IDs, e.g. ['mp-149', 'mp-13']. |
| `element` | text | none | Show only spectra of this absorbing element, e.g. 'Fe'. |

## Surfaces, films and batteries

### get_surface_properties

Get the energy and work function of each surface, and its share of the crystal's shape.

| Input | Type | Default | Meaning |
|---|---|---|---|
| `material_id` | text | **required** | Materials Project ID, e.g. 'mp-149'. Use search_materials to find it. |

### construct_wulff_shape

Plot the Wulff shape: the equilibrium shape of a crystal particle.

| Input | Type | Default | Meaning |
|---|---|---|---|
| `material_id` | text | **required** | Materials Project ID, e.g. 'mp-149'. Use search_materials to find it. |

### get_grain_boundaries

Get computed grain boundary energies and works of separation.

| Input | Type | Default | Meaning |
|---|---|---|---|
| `material_id` | text | **required** | Materials Project ID, e.g. 'mp-149'. Use search_materials to find it. |

### get_suggested_substrates

Suggest substrates for growing a material as a thin film, smallest shared lattice cell first.

| Input | Type | Default | Meaning |
|---|---|---|---|
| `material_id` | text | **required** | Materials Project ID, e.g. 'mp-149'. Use search_materials to find it. |
| `max_results` | whole number | `20` | Maximum number of substrates to show. Between 1 and 100. |

### get_insertion_electrodes

Get battery electrode data for a material: voltage, capacity, energy density and volume change.

Covers insertion electrodes in which the material is one of the charged or discharged phases.

| Input | Type | Default | Meaning |
|---|---|---|---|
| `material_id` | text | **required** | Materials Project ID, e.g. 'mp-149'. Use search_materials to find it. |

## Reference data

### get_atom_reference_data

Get the computed energy of isolated neutral atoms, used as the zero for cohesive energies.

| Input | Type | Default | Meaning |
|---|---|---|---|
| `funcs` | list of `PBE` or `SCAN` or `r2SCAN` | `PBE` | Functionals to list. |
| `elements` | list of text | none | Show only these elements, e.g. ['Li', 'O']. |

### get_ion_reference_data_for_chemsys

Get experimental formation energies of ions in water, used to build Pourbaix diagrams.

| Input | Type | Default | Meaning |
|---|---|---|---|
| `chemsys` | text or list of text | **required** | Elements, as 'Li-Fe-O' or ['Li', 'Fe', 'O']. |
