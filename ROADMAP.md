# Roadmap

**Goal:** a research assistant that takes a materials question to an evidence-backed,
reproducible answer, rather than a chat wrapper around a database.

**First audience (proposed):** experimentalists who measure powder XRD patterns.
They need this most: many do not write Python, and "what phase is in my sample?" is a
frequent question. Battery researchers are the proposed second audience.

**Positioning:** the Materials Project (MP) ships its own MCP server in `mp-api`
(search, fetch, phase diagrams). We do not compete on lookup. We build analysis,
plots, the user's own data, and workflows on top of MP data.

Phases are ordered by dependency. Each one ends when its exit test passes, not on a date.

---

## Phase 1: Reliable

Nothing new until what exists is correct.

| Work | Detail |
|---|---|
| Fix search | `is_stable=False` currently returns only *unstable* materials. Make it an optional filter; filter by exact chemical system or formula; limit results at the API rather than after downloading everything; report the total match count. |
| Fix plots | Band structure returns the text `"Figure(...)"`; phonon and Wulff plots call `savefig` on an Axes object. Return MCP image content from all three. |
| Fix outputs | Structures: add CIF, space group, atomic positions, and the conventional cell. DOS and charge density: return summaries and plots, not raw arrays. |
| Fix server hygiene | Stop printing to stdout (it carries the MCP protocol), run blocking API calls off the event loop, and return clear errors for a missing key, a bad ID, or no data. |
| Dependencies | Cut the ~190 pins to the few direct dependencies, then upgrade `mp-api` and `pymatgen` together. |
| Tests and CI | Offline tests on recorded MP responses for every tool, plus a small live suite that needs a key. |
| Packaging | Publish to PyPI so `uvx materials-project-mcp` works. Keep Docker as an alternative. Correct the `server.py` paths in the README. |
| Code layout | Split the 1,200-line `server.py` into `tools/`, `analysis/`, `plotting/`, and `mp/`. |

**Exit test:** every tool has a passing test, and a new user gets a first correct answer
within five minutes of having an API key.

## Phase 2: Useful

| Work | Example question |
|---|---|
| Multi-property screening | "Stable lead-free oxides with a 1.2–1.8 eV gap, ranked, as CSV" |
| Phase diagrams and competing phases | "What does this decompose into?" |
| Reaction energies and Pourbaix diagrams | "Is this stable in water at pH 7?" |
| Side-by-side comparison | "Compare these three cathodes" |
| Provenance on every value | Unit, material ID, functional, DOI, and database version |
| Automatic caveats | For example, PBE usually underestimates band gaps |
| Notebook export | Reproduces the analysis without the assistant |

Also reduce 23 narrow tools to roughly a dozen broader ones, so that the assistant picks
the right one more often. For example, one `get_properties` tool replaces separate tools
for elastic, dielectric, magnetic, and other data. Keep old names working for one release.

**Exit test:** five researchers outside the team each finish a real task from their own work.

## Phase 3: Distinctive

**3a. XRD phase matching (flagship)**

1. Read common pattern formats (`.xy`, `.csv`, `.xrdml`) and find the peaks.
2. The user gives the elements that may be present; fetch those phases from MP.
3. Simulate their patterns, score the matches, and overlay the best on the measured data.
4. Report ranked candidates with peaks left unexplained, never a single "answer".

*Main risk:* DFT lattice parameters are typically off by a percent or so, which shifts
peaks. Matching must allow the cell to scale. Mixtures, preferred orientation, and
amorphous content are also hard. Prototype this on known patterns *before* building the
interface, and stop or narrow it if the prototype fails.

*Go/no-go (proposed):* the correct phase is in the top 3 for at least 80% of a set of
single-phase experimental patterns.

**3b. Bring your own structure:** upload a CIF; substitute, strain, or build supercells
and slabs; find similar MP entries.

**3c. Machine-learned potentials:** relax structures and estimate stability with MACE or
CHGNet. An optional install, because it is large and benefits from a GPU. Label results as
model predictions, and check each model's licence before shipping it.

**3d. Simulation handoff:** VASP and Quantum ESPRESSO inputs using MP-compatible settings.

**Exit test:** 3a meets its go/no-go target, and at least three labs use it on their own samples.

## Phase 4: Widely used

- **Battery pack:** voltage profiles, capacity, volume change, and electrode comparison.
- **More databases** through OPTIMADE, always labelled by source. Energies from different
  databases must not be mixed on one hull.
- **Hosted version**, so users install nothing. Needs per-user API keys, privacy for
  uploaded data, funding for compute, and a check of MP's terms of use.
- **Tutorials**, one per real research task, and a guide to contributing tools.

**Exit test:** people the team has never spoken to use it monthly and contribute to it.

---

## Benchmark and paper

Start the benchmark in Phase 1 and grow it with each phase: about 50 real questions with
expert-checked answers, comparing an assistant with this server, with MP's official server,
and with no tools.

Before submitting the current paper:

- Rerun the case studies after the Phase 1 fixes.
- Discuss MP's official MCP server under related work.
- Match claims to the code. The paper names `get_thermodynamic_stability`,
  `get_dielectric_properties`, `get_elastic_tensor`, and `get_magnetic_properties`,
  which do not exist under those names, and describes output schemas and rival phase
  diagrams that are not implemented.
- Correct the chemistry: Li2FeO3, LiFeO2, and Li5FeO4 are ternary oxides, not binary.

## Not planned

- Our own chat interface: MCP clients already provide one.
- Our own database or general-purpose model.
- Running DFT for users: we prepare inputs, and their cluster runs them.

## Open decisions

1. **First audience:** XRD experimentalists (proposed) or battery researchers? If battery,
   the battery pack swaps places with 3a. Phases 1 and 2 stay the same.
2. **Paper timing:** submit after Phase 1 as a software paper, or after Phase 3a with the
   benchmark and XRD results (proposed, as the stronger contribution)?
3. **Test data:** who can supply experimental patterns with known phases for 3a?
