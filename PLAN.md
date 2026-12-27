# Work plan

The step-by-step companion to [ROADMAP.md](ROADMAP.md). The roadmap says *what and why*;
this file says *what to do next*. Work top to bottom and tick items off as they merge.

**Rules**

- One milestone at a time. Do not start the next until the current "Done when" is met.
- One task is one pull request, with its tests.
- No new feature ships without a source, a unit, and a test against a known answer.
- Items marked **[person]** cannot be done by code: they need the team.

## Live check, 27 December 2026

Each tool was called once against the live MP API.

- **Pinned versions (`mp-api` 0.45.5, `emmet-core` 0.84.6):** 16 of 23 tools fail, including
  search. MP has changed its material ID format and data models, which the old client
  rejects. 5 tools return something, and 2 were not tested.
- **Current versions (`mp-api` 0.47.4, `pymatgen` 2026.10.24):** the server does not start,
  because `BSPathType` moved to `emmet.core.band_theory`. With that import worked around,
  15 of the 20 tools tested return data. `get_doi` and `get_insertion_electrodes` fail, and the three
  plots do not work.
- **Search bug confirmed:** for Li-Fe-P-O, `is_stable=False` returns 769 materials, none
  stable. LiFePO4 is missing. With no filter there are 780, of which 11 are stable.

`get_cohesive_energy`, `get_atom_reference_data`, and `get_ion_reference_data_for_chemsys`
also use `contribs-api.materialsproject.org`, which was blocked, so they are untested on
current versions. Returning data is not the same as being correct: that is M2.

**So the upgrade comes first (M0).**

## Overview

| Milestone | Release | Result | Needs |
|---|---|---|---|
| M0 Working again | 0.1.1 | The server runs on current MP versions | – |
| M1 Safety net | – | Tests and CI around the current code | M0 |
| M2 Correct tools | 0.2.0 | All 23 tools return correct, usable answers | M1, API key |
| M3 Easy install | 0.3.0 | One-command install from PyPI | M2 |
| M4 Material answers | 0.4.0 | Stability, comparison, screening | M3 |
| M5 First users | 0.5.0 | Five researchers have used it for real work | M4 |
| M6 XRD prototype | – | Go/no-go decision on Dara | Test patterns |
| M7 XRD in the product | 0.6.0 | Pattern in, sourced answer out | M4, M6 = go |
| M8 Proof and 1.0 | 1.0.0 | Benchmark, tutorials, citable release | M5, M7 |

M6 is separate from the product code, so it can start as soon as test patterns arrive.

## Start now [person]

- [ ] Ask labs and co-authors for 10–20 experimental XRD patterns of **known, single-phase**
      materials. For each: the data file, the known phase, the X-ray source, the instrument
      model, and written permission to use it in public tests.
- [ ] List 5–10 researchers willing to try early versions.
- [ ] Replace any API key that has been shared, then add an `MP_API_KEY` secret to the repository for live tests.

---

## M0: Working again

- [x] **0.1 Cut dependencies and upgrade.** Replace the ~190 pins in `pyproject.toml` with direct ones:
      `mcp`, `mp-api`, `mpcontribs-client`, `pymatgen`, `emmet-core`, `matplotlib`,
      `python-dotenv`. Move to current versions, keep `uv.lock` for exact ones, and remove
      `requirements.txt`.
- [x] **0.2 Fix what the upgrade breaks:** the `BSPathType` import, `get_doi` (no `bibtex`
      field), and `get_insertion_electrodes` (passes a material ID as a battery ID).
- [x] **0.3 Fix search and the three plots** (details in 2.2 and 2.3).
- [x] **0.4 Add a live check script** that calls every tool: `scripts/live_check.py`.
- [ ] **0.5 Replace the Docker image [person].** Delete `benedict2002/materials-project-mcp` from Docker
      Hub and build a new one. The repository no longer refers to the old image.

Result, 27 December 2026: 23 of 23 tools pass the live check.

**Done when:** all 23 tools run against the live API. Release **0.1.1**.

## M1: Safety net

- [x] **1.2 Add test setup.** `pytest`, `ruff`, and a fake MP client that replays saved
      responses, so tests need no key or network.
- [x] **1.3 Record responses** (old and new ID formats) for a fixed set of materials: `mp-149` (Si), `mp-5020`
      (BaTiO3), one LiFePO4 entry, one metal, one magnetic material, and one invalid ID.
- [x] **1.4 Write one test per tool**, marking known bugs as expected failures.
- [x] **1.5 Add GitHub Actions:** lint and offline tests on each pull request, live tests weekly.

**Done when:** CI runs on every pull request and every known bug has a failing test that
proves it.

## M2: Correct tools

**Structure**

- [x] **2.1 Split `server/server.py`** with no behaviour change:

      src/materials_project_mcp/
        server.py      starts the server
        app.py         the server object, the `tool` decorator and the answer cache
        client.py      MP connection, ID checks, error messages
        tools/         one module per topic
        analysis/      science code, with no MCP imports
        formatting.py  tables, units and notes
        plotting.py    figure -> image

      Keeping `analysis/` free of MCP code lets it be reused later as a library.

**Bugs, in order of harm**

- [x] **2.2 Search.** Make `is_stable` default to "no filter". Add formula, exact chemical
      system, excluded elements, and hull-energy filters. Sort by stability. Fetch only what
      is needed (`chunk_size`, `num_chunks`) and report how many matched in total.
- [x] **2.3 Images.** One helper turns a figure *or* axes into an MCP `Image` and closes it.
      Use it for band structure, phonon, and Wulff plots.
- [x] **2.4 Structure.** Return CIF, space group, atomic positions, and both the primitive
      and the conventional cell, clearly labelled.
- [x] **2.5 DOS, charge density, XAS, grain boundaries.** Return a short summary and a plot
      where useful, never raw arrays or whole structures.
- [x] **2.6 Diffraction.** Return a table of 2θ, intensity, and hkl, plus a plot. Allow other
      X-ray sources. State that it is simulated, and X-ray only.
- [x] **2.7 Raw dumps.** Elastic, magnetic, dielectric, and oxidation-state tools return
      chosen fields with units.
- [x] **2.8 Server behaviour.** No `print` to stdout; run blocking calls in a thread; clear
      messages for a missing key, a bad ID, and no data. Remove bare `except:`.

- [x] **2.9 Refuse invalid IDs.** The MP client decodes any text as an ID, so "foo" returned
      the data of a real but unrelated material.
- [ ] **2.10 [person] Check ten answers** against the MP website.

**Done when:** no expected failures remain, the live suite passes, and a person has checked
ten answers against the MP website. Release **0.2.0**.

## M3: Easy install

- [ ] **3.1 Publish to PyPI** from CI on a version tag. Check that the name is free first.
- [x] **3.2 Add a `doctor` command** that checks the key, the network, and one query.
- [ ] **3.3 Publish the new Docker image** once the team has built it, and add it to `docs/install.md`.
      CI already checks that the image builds and starts.
- [x] **3.4 Rewrite the README:** what it does with one screenshot, a one-minute install,
      five example questions, then reference. Fix the wrong paths.
- [x] **3.5 Add** `CONTRIBUTING.md`, `CITATION.cff`, `CHANGELOG.md`, and issue templates.
      3.1 is written (`release.yml`) but needs the one-time setup in `CONTRIBUTING.md` **[person]**.
      After the first release, shorten the README command to `uvx materials-project-mcp`.
- [x] **3.8 Documentation** in `docs/`: install, tutorials, accuracy, tool reference, developer guide.
- [ ] **3.6 Archive on Zenodo** for a DOI, and list it in MCP directories.
- [ ] **3.7 [person] Watch two newcomers install it** without helping them.

**Done when:** both newcomers get a correct answer within five minutes of having a key.
Release **0.3.0**.

## M4: Material answers

- [ ] **4.1 A shared result format:** value, unit, material ID, method or functional, source,
      database version, and warnings. Every tool uses it.
- [ ] **4.2 `get_properties`:** one tool for elastic, dielectric, magnetic, and other data.
- [ ] **4.3 `check_stability`:** energy above hull, competing phases, decomposition products,
      and a phase-diagram plot.
- [x] **4.4 `compare_materials`:** a side-by-side table that never compares values from
      different methods without a warning.
- [x] **4.5 `screen_materials`:** several filters, a ranking, the reason each was ranked, CSV.
- [x] **4.6 `find_alternatives`:** similar materials under limits such as "no lead".
- [ ] **4.7 Caveat rules**, written and reviewed by a materials scientist **[person]**.
      Examples: PBE band gaps, metastable phases, 0 K energies.
- [x] **4.10 Phase and Pourbaix diagrams, published recipes, matching a user's CIF,**
      structure descriptions, piezoelectric data.
- [x] **4.11 Resources and prompts:** accuracy guide, tool guide, database version, material overview.
      The accuracy guide needs an expert's review with 4.7.
- [x] **4.8 `export_notebook`:** repeats the analysis in Python. CI runs one to prove it works.
- [ ] **4.9 Retire old tools:** keep old names for one release with a notice.

Target tool list:

| Tool | Replaces or adds |
|---|---|
| `search_materials`, `screen_materials`, `find_alternatives` | search |
| `get_structure`, `get_properties` | structure, elastic, dielectric, magnetic, oxidation, cohesive energy |
| `check_stability`, `compare_materials` | thermo, phase diagrams |
| `plot_electronic`, `plot_phonon`, `plot_surface` | bands, DOS, Wulff, surfaces |
| `simulate_spectrum` | diffraction, XAS |
| `get_electrode_data`, `get_substrates` | batteries, thin films |
| `export_notebook`, `get_citation` | DOI |

Charge density, grain boundaries, and reference data: keep only if users ask for them.

**Done when:** 20 benchmark questions with expert-checked answers pass. Release **0.4.0**.

## M5: First users [person]

- [ ] **5.1** Sit with five researchers from outside the team, each with their own task.
- [ ] **5.2** Record where they got stuck, what they did not trust, and what they asked for.
- [ ] **5.3** Fix the top five problems.
- [ ] **5.4** Ask again a month later: who still uses it, and why or why not?

**Done when:** five have finished a real task. If nobody returns after a month, stop and
rethink before building more. Release **0.5.0**.

## M6: XRD prototype (go/no-go)

Work in `prototypes/xrd/`, outside the product.

- [ ] **6.1 Check BGMN's licence**, which Dara downloads on first use, and that both run on
      Windows, macOS, and Linux.
- [ ] **6.2 Run Dara by hand** on three patterns with `search_phases`. Record run time and
      memory. Dara also needs an instrument profile and X-ray source: find out how much a
      wrong or generic profile hurts.
- [ ] **6.3 Get candidate structures** from COD for the elements given.
- [ ] **6.4 Run every pattern** and record the rank of the correct phase and the fit quality.
- [ ] **6.5 Link to MP** with pymatgen's `StructureMatcher`. Record correct, wrong, and missing links.
- [ ] **6.6 Test failure:** leave the right element out, and use a phase not in the database.
      Does the result look weak, or falsely confident?
- [ ] **6.7 Write up** the results in one page, failures included.

**Go if** the correct phase is in the top 3 for at least 80% of patterns, most MP links are
right, and wrong answers look weak. With 10–20 patterns this is a rough check, not proof;
the larger test comes in M8. **If not:** narrow to materials where it works, or drop XRD and
move the battery pack forward.

## M7: XRD in the product

- [ ] **7.1 File input.** Local MCP servers generally do not receive files attached to a
      chat. Accept a file path or pasted two-column data. In Docker, the user's folder must
      be mounted, so recommend the PyPI install for XRD. Start with `.xy`, `.csv`, `.xrdml`.
- [ ] **7.2 `load_pattern`:** plot it and warn about problems, before any matching.
- [ ] **7.3 `identify_phases`:** ranked candidates with fit quality and unexplained peaks.
      Runs as a background job with a way to check progress.
- [ ] **7.4 `explain_sample`:** links to MP, then stability, properties, and alternatives.
- [ ] **7.5 Evidence labels:** strong, possible, or weak, with thresholds set from M6 data.
- [ ] **7.6 Report:** overlay plot, sources, and notebook.
- [ ] **7.7 Optional install:** `materials-project-mcp[xrd]`, so the basic install stays small.
- [ ] **7.8 [person] Try it with three labs** on their own samples.

**Done when:** three labs have used it, and an expert agrees with its evidence labels.
Release **0.6.0**.

## M8: Proof and 1.0

- [ ] **8.1 Grow the benchmark** to about 50 questions and a larger XRD set.
- [ ] **8.2 Compare** this server, MP's official server, and no tools, with the same model.
      Publish the method, results, and failures.
- [ ] **8.3 Write three tutorials:** identify a powder, screen for a material, compare candidates.
- [ ] **8.4 Freeze tool names** and release **1.0.0** with a new DOI.
- [ ] **8.5 Decide [person]:** paper, hosted version, or battery pack next, based on what
      users asked for.

**Done when:** someone the team has never met has used it and opened an issue or pull request.

---

## Main risks

| Risk | Early sign | Response |
|---|---|---|
| XRD is not accurate enough | M6 below target | Narrow it or drop it; M1–M5 still stand |
| No test patterns | None after asking several labs | Look for openly licensed patterns in public repositories |
| Nobody uses it | M5 users do not return | Stop building; interview them |
| Confident wrong answers | Experts disagree with labels | Tighten thresholds; show more evidence |
| MP changes its API | Weekly live tests fail | `client.py` keeps the fix in one place |
| Someone else does it first | Mat-AI or the official server grows | Compete on accuracy and trust, or contribute to them |

## Start here

As of 27 December 2026, M0 to M3 and most of M4 are in pull requests #21 to #27, to be merged in order.

Waiting for the team **[person]**: the release setup (3.1, 3.3), the expert checks (2.10, 4.7) and the XRD
patterns for M6. Without those, the next items are 4.1, 4.2 and 4.9, which change existing tools, so ask first.
