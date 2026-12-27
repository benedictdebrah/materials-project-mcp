# Materials Project MCP

Ask your AI assistant about materials, and get answers you can check.

This server connects assistants such as Claude, VS Code Copilot and Cursor to the
[Materials Project](https://materialsproject.org), a free database of more than 150,000 computed materials.
Every answer gives units, a material ID you can look up, and notes on how far to trust it.

![Phase diagram of Li-Fe-O, band structure of silicon and its simulated XRD pattern](https://raw.githubusercontent.com/benedictdebrah/materials-project-mcp/main/docs/examples.png)

## Try asking

- *I need a lead-free replacement for CsPbBr3 with a band gap between 1 and 2 eV. What are my options?*
- *Here is my CIF file. Which material is it, and is it stable?*
- *Compare LiFePO4, LiCoO2 and LiMn2O4 as battery cathodes.*
- *How do people make LiFePO4, and which XRD peaks would show that it worked?*
- *At which pH and potential does iron rust?*

## Install

You need a free [Materials Project API key](https://materialsproject.org/api) and
[uv](https://docs.astral.sh/uv/getting-started/installation/). Keep the key private.

**1. Check that it works.** The first run downloads about 150 packages, so it can take a few minutes.

```bash
MP_API_KEY=your-key uvx --from git+https://github.com/benedictdebrah/materials-project-mcp materials-project-mcp doctor
```

On Windows PowerShell, run `$env:MP_API_KEY="your-key"` first, then the command from `uvx` on.

**2. Add it to your assistant.**

<details open>
<summary><b>Claude Desktop</b></summary>

Open Settings, Developer, Edit Config, and add:

```json
{
  "mcpServers": {
    "materials-project": {
      "command": "uvx",
      "args": ["--from", "git+https://github.com/benedictdebrah/materials-project-mcp", "materials-project-mcp"],
      "env": { "MP_API_KEY": "your-key" }
    }
  }
}
```

Then restart Claude Desktop.
</details>

<details>
<summary><b>Claude Code</b></summary>

```bash
claude mcp add materials-project -e MP_API_KEY=your-key -- uvx --from git+https://github.com/benedictdebrah/materials-project-mcp materials-project-mcp
```
</details>

<details>
<summary><b>VS Code Copilot</b></summary>

Create `.vscode/mcp.json`. VS Code asks for the key and stores it safely:

```json
{
  "inputs": [
    { "type": "promptString", "id": "mp-key", "description": "Materials Project API key", "password": true }
  ],
  "servers": {
    "materials-project": {
      "command": "uvx",
      "args": ["--from", "git+https://github.com/benedictdebrah/materials-project-mcp", "materials-project-mcp"],
      "env": { "MP_API_KEY": "${input:mp-key}" }
    }
  }
}
```
</details>

<details>
<summary><b>Docker instead of uv</b></summary>

Docker must be running. Use this in any of the settings above:

```json
{
  "command": "docker",
  "args": ["run", "--rm", "-i", "-e", "MP_API_KEY", "benedict2002/materials-project-mcp"],
  "env": { "MP_API_KEY": "your-key" }
}
```
</details>

<details>
<summary><b>From a clone of this repository</b></summary>

Run `uv sync`, then use:

```json
{
  "command": "uv",
  "args": ["run", "--directory", "/path/to/materials-project-mcp", "materials-project-mcp"],
  "env": { "MP_API_KEY": "your-key" }
}
```

Settings that start `server/server.py` still work.
</details>

## How far to trust the answers

The values are computed with density functional theory at 0 K. They are good for choosing what to study, but they
are not measurements. For example, band gaps are usually too small, often by 30-50%. The
`materials://guide/accuracy` resource covers each property, with sources.

An assistant can still misread a correct answer. Check the material ID on
[materialsproject.org](https://materialsproject.org) before you rely on a value.

## Tools

**Start from a question**
- **identify_structure** - Match your own CIF or POSCAR to known materials
- **screen_materials** - Filter on several properties, rank the matches, export as CSV
- **find_alternatives** - Replace an element, or find materials with a similar structure
- **compare_materials** - Side-by-side table that warns when methods differ
- **export_notebook** - Save an analysis as a Jupyter notebook that repeats it without an AI
- **get_synthesis_recipes** - Published precursors, heating steps and source papers

**Find and describe**
- **search_materials** - Search by elements, formula, chemical system, band gap and stability; most stable first
- **get_structure_by_id** - Space group, lattice, atomic positions and a CIF file
- **describe_structure** - The structure in words, with bond lengths
- **get_phase_diagram** - Stable compounds of a chemical system, with a plot
- **get_pourbaix_diagram** - What is stable in water at each pH and potential
- **get_thermo_stability** - Energy above hull, formation energy and decomposition products
- **get_doi** - How to cite an entry, with BibTeX for the source papers

**Electrons and phonons**
- **get_electronic_bandstructure** - Band structure plot, band gap and gap type
- **get_electronic_dos_by_id** - Density of states plot
- **get_charge_density_by_id** - Valence charge density summary and profile
- **get_phonon_bandstructure** - Phonon plot and dynamic stability
- **get_phonon_dos_by_id** - Phonon density of states, heat capacity and zero-point energy

**Properties**
- **get_elastic_constants** - Bulk, shear and Young's modulus, and the elastic tensor
- **get_magnetic_data_by_id** - Magnetic ordering and moments
- **get_dielectric_data_by_id** - Dielectric constant and refractive index
- **get_piezoelectric_data** - Piezoelectric tensor and largest response
- **get_oxidation_states** - Likely oxidation state of each element
- **get_cohesive_energy** - Cohesive energy per atom or formula unit

**Compare with experiments**
- **get_diffraction_patterns** - Simulated powder XRD for six X-ray sources, with hkl labels
- **get_xRay_absorption_spectra** - XANES, EXAFS and XAFS plots

**Surfaces, films and batteries**
- **get_surface_properties** - Surface energies and work functions
- **construct_wulff_shape** - Equilibrium crystal shape
- **get_grain_boundaries** - Grain boundary energies
- **get_suggested_substrates** - Substrates for thin films
- **get_insertion_electrodes** - Voltage, capacity and volume change

**Reference data**
- **get_atom_reference_data** - Energies of isolated atoms
- **get_ion_reference_data_for_chemsys** - Ions in water, for Pourbaix diagrams

### Resources

Your MCP client can attach these to a conversation:
- `materials://guide/accuracy` - How far to trust each kind of computed value, with sources
- `materials://guide/tools` - Which tool answers which question
- `materials://database` - Database version to report in a paper
- `materials://material/mp-149` - Overview of any material, by ID
- `materials://structure/mp-149` - Structure and CIF of any material, by ID

### Prompts

Ready-made starting points: `analyse_material`, `find_material_for`, `replace_material` and `plan_synthesis`.

## Troubleshooting

Run the `doctor` command from step 1 first. It says whether the key, the connection or something else is wrong.

- **No tools in your assistant:** check the settings file for a missing comma or bracket, then restart the assistant.
- **`uvx` is not found:** give its full path as the command. `which uvx` prints it (`where uvx` on Windows).
- **The first start times out:** run `doctor` once in a terminal, which downloads everything.

Still stuck, or an answer looks wrong? [Open an issue](https://github.com/benedictdebrah/materials-project-mcp/issues).

## Contributing and citing

See [CONTRIBUTING.md](https://github.com/benedictdebrah/materials-project-mcp/blob/main/CONTRIBUTING.md). To cite this
software use [CITATION.cff](https://github.com/benedictdebrah/materials-project-mcp/blob/main/CITATION.cff), and please
[cite the Materials Project](https://materialsproject.org/about/cite) too.

### Authors

- Benedict Debrah
- Peniel Fiawornu

### Reference

Yin, Xiangyu. 2025. "Building an MCP Server for the Materials Project." March 23, 2025. https://xiangyu-yin.com/content/post_mp_mcp.html.
