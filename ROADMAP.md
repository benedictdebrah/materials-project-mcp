# Roadmap

**Goal:** help a researcher go from a lab measurement to an evidence-backed answer:

> identify my sample → check its stability → compare its properties → suggest alternatives

Step-by-step tasks are in [PLAN.md](PLAN.md).

It stays an MCP server, used from Claude, VS Code Copilot, and other MCP clients.

**First audience (proposed):** experimentalists who measure powder XRD patterns, many of
whom do not write Python. Battery researchers are the proposed second audience.

## What already exists (checked December 2026)

From project pages and READMEs, except the official server, whose released code we also
read. None has been run or tested by us.

| Project | Covers | What it means for us |
|---|---|---|
| [Official MP server](https://docs.materialsproject.org/services/ml-and-ai-applications/mcp) (`mp-api`) | Search, fetch, phase diagrams | Do not compete on lookup |
| [mcp-materials-server](https://github.com/HeshamFS/mcp-materials-server) | Comparison, phase diagrams, CIF, elastic search | These are expected basics, not selling points |
| [Mat-AI](https://github.com/qingzhouhh/Mat-AI) | XRD matching, MP screening, comparison, literature | Closest to our workflow, and very new. Watch it |
| [Profex-MCP](https://github.com/XinProf/Profex-MCP) | XRD matching and refinement through MCP | GPL-2.0: do not copy its code into this MIT project |
| [Dara](https://github.com/CederGroupHub/dara) | Multi-phase XRD identification and refinement | Peer-reviewed and MIT: build on it |

**How we stand out:** not by feature count, but by measured accuracy, sources on every
number, easy setup, and real labs using it.

Phases are ordered by dependency. Each one ends when its exit test passes, not on a date.

---

## Phase 1: Reliable

**Status, December 2026:** done except publishing to PyPI. The table describes the problems as they were.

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

Only what the lab workflow needs once a phase has been identified.

| Work | Example question |
|---|---|
| Stability and competing phases | "Is this phase stable, and what would it decompose into?" |
| Property summary and comparison | "Compare these three candidates" |
| Screening for alternatives | "Similar stable, lead-free oxides with a 1.2–1.8 eV gap, as CSV" |
| Provenance on every value | Unit, material ID, functional, DOI, and database version |
| Automatic caveats | For example, PBE usually underestimates band gaps |

Also merge the 23 narrow tools into roughly a dozen broader ones, so that the assistant
picks the right one more often. For example, one `get_properties` tool replaces separate
tools for elastic, dielectric, magnetic, and other data. Keep old names for one release.

**Exit test:** five researchers outside the team each finish a real task from their own work.

## Phase 3: Lab to answer (flagship)

We do **not** write our own XRD matcher.

1. **Prototype first.** Run Dara on experimental patterns with known phases, before
   writing any MCP code.
2. **Identify.** The user gives a pattern and the elements that may be present. Dara
   returns ranked candidates.
3. **Link to MP.** Dara can search experimental structures from the Crystallography Open
   Database (COD). Match each identified structure to its MP entry by structure, not only
   by formula, and say so when there is no good match.
4. **Answer.** Run the Phase 2 tools on the result: stability, properties, alternatives.
5. **Report.** Overlay plot, fit quality, unexplained peaks, sources, and a notebook that
   reproduces the analysis.

Always show several candidates and their fit quality, and say when the evidence is weak.
Agents are known to over-trust weak fits.

*Go/no-go (proposed):* the correct phase is in the top 3 for at least 80% of a set of
single-phase experimental patterns, **and** the correct MP entry is linked for most of them.
If not, narrow the scope to the materials where it works, or stop.

*Known issues to settle in the prototype:*

- Dara downloads a separate program, BGMN, on first use. Check BGMN's licence and that it
  runs on Windows, macOS, and Linux.
- Dara has heavy dependencies (including Ray), so make it an optional install.
- Refinement may take longer than an MCP client will wait. Plan for background jobs.
- Mixtures, preferred orientation, and amorphous content are harder. Start with single phases.

**Exit test:** the go/no-go target is met, and at least three labs use it on their own samples.

## Phase 4: Widely used

- **Tutorials**, one per real research task, and a guide to contributing tools.
- **Battery pack:** voltage profiles, capacity, volume change, and electrode comparison.
- **Hosted version**, so users install nothing. Needs per-user API keys, privacy for
  uploaded data, funding for compute, and a check of MP's terms of use.

**Exit test:** people the team has never spoken to use it monthly and contribute to it.

## Later, if users ask

- Editing your own structures: substitution, strain, supercells, and slabs.
- Relaxation with machine-learned potentials (MACE, CHGNet), labelled as predictions.
- VASP and Quantum ESPRESSO input files.
- Pourbaix diagrams and reaction energies.
- More databases through OPTIMADE. Never mix energies from different databases on one hull.

---

## Proving it works

Start a benchmark in Phase 1 and grow it with each phase: about 50 real questions with
expert-checked answers, comparing an assistant with this server, with MP's official server,
and with no tools. Publish the results, including the failures.

## Publishing

**Software:** after Phase 1, make a tagged release on PyPI and archive it on Zenodo for a
citable DOI.

**Paper:** on hold. When it resumes, the options are:

- A software paper in the Journal of Open Source Software. It looks for releases, public
  issues or pull requests, evidence of research use, and disclosure of AI assistance.
- A research paper built on the benchmark and the Phase 3 results. Harder, but stronger.

The `paper.md` draft must first be brought in line with the code. It names tools that do not
exist under those names (`get_thermodynamic_stability`, `get_dielectric_properties`,
`get_elastic_tensor`, `get_magnetic_properties`), describes output schemas and rival phase
diagrams that are not implemented, calls ternary oxides (Li2FeO3, LiFeO2, Li5FeO4) binary,
and does not discuss MP's official server.

## Not planned

- Our own XRD matching or refinement engine: we use Dara.
- Our own chat interface: MCP clients already provide one.
- Our own database or general-purpose model.
- Running DFT for users.

## Open decisions

1. **First audience:** XRD experimentalists (proposed) or battery researchers? If battery,
   the battery pack becomes Phase 3. Phases 1 and 2 stay nearly the same.
2. **Test data:** who can supply experimental patterns with known phases? The Phase 3
   prototype cannot start without them.
