# Changelog

## 0.3.0 (not released yet)

### Added
- `export_notebook`, which saves an analysis as a Jupyter notebook.
- Nine tools: `screen_materials`, `find_alternatives`, `compare_materials`, `identify_structure`,
  `get_phase_diagram`, `get_pourbaix_diagram`, `get_synthesis_recipes`, `describe_structure` and
  `get_piezoelectric_data`.
- Resources (accuracy guide, tool guide, database version, material overview and structure) and
  prompts (`find_material_for`, `replace_material`, `plan_synthesis`, `analyse_material`).
- `materials-project-mcp doctor`, which checks your key and connection.
- Installation as a Python package.

### Changed
- Every answer is a short table with units and notes on its limits, instead of raw data.
- Substrates are ranked by matching area first, then strain.

### Fixed
- Invalid material IDs are refused. They used to return the data of an unrelated material.
- Searches hid all stable materials unless told otherwise.
- 16 of 23 tools had stopped working after changes at the Materials Project.
- Failed calculations are left out of rankings and flagged in other answers.

### Removed
- The `materials_docs` resource, which never worked, and the `uniform` band structure option.
