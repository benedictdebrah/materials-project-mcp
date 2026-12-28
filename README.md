# Materials Project MCP

Ask your AI assistant about materials, and get answers you can check.

![Phase diagram of Li-Fe-O, band structure of silicon and its simulated XRD pattern](https://raw.githubusercontent.com/benedictdebrah/materials-project-mcp/main/docs/examples.png)

- [About the project](#about-the-project)
- [Why we built it](#why-we-built-it)
- [Features](#features)
- [How to use it](#how-to-use-it)
- [Previous version and now](#previous-version-and-now)
- [Challenges and how we solved them](#challenges-and-how-we-solved-them)
- [Tests and results](#tests-and-results)
- [How far to trust the answers](#how-far-to-trust-the-answers)
- [Documentation](#documentation)

## About the project

The [Materials Project](https://materialsproject.org) is a free database of more than 150,000 computed materials:
their crystal structures, stability, and electronic, mechanical and other properties.

This project connects that database to AI assistants such as Claude, VS Code Copilot and Cursor. You ask a question in
plain language. The assistant looks up the real data and answers with tables, plots and a material ID for each result,
so you can check it yourself.

It works through the [Model Context Protocol](https://modelcontextprotocol.io) (MCP), an open standard that lets
assistants use outside tools. It is a server that runs on your own computer, not a separate app or chatbot.

It is for:

- **Experimentalists** who want to know what a sample is, whether it is stable and what to compare it with
- **Computational researchers** who want quick look-ups without writing a script each time
- **Students** learning how structure and properties are connected

## Why we built it

- **The data is free, but hard to reach.** Asking the Materials Project detailed questions normally means writing Python
  and reading nested data files. Many researchers who could use the data do not program.
- **Assistants make up numbers.** Asked about a material from memory, an AI can give a wrong value that looks right.
  With this server it looks the value up and shows where it came from.
- **A number alone is not enough.** A computed band gap or energy has known limits. Answers here say what they are, so a
  prediction is not mistaken for a measurement.

## Features

33 tools, which your assistant picks for you:

| Topic | What you can do |
|---|---|
| Choose a material | Screen by several properties, find replacements, compare side by side |
| Know your sample | Match a CIF file, simulate XRD and X-ray absorption, describe the structure |
| Stability | Energy above hull, phase diagrams, Pourbaix diagrams, phonons |
| Properties | Electronic, elastic, magnetic, dielectric, piezoelectric |
| Applications | Battery electrodes, thin-film substrates, surfaces and crystal shapes |
| Make and share it | Published recipes, citations, export to a Jupyter notebook |

Built into every answer:

- **Units** on values, and the material IDs behind them
- **Notes on limits,** and warnings when values come from different methods
- **Checks for bad data:** invalid IDs are refused, and failed calculations are left out of rankings or flagged when
  they can be detected

It also has guides and ready-made prompts that you can attach to a conversation, described in the
[tutorials](https://github.com/benedictdebrah/materials-project-mcp/blob/main/docs/tutorials.md#get-better-answers).

## How to use it

### Install

You need a free [Materials Project API key](https://materialsproject.org/api) and
[uv](https://docs.astral.sh/uv/getting-started/installation/). Keep the key private.

**1. Check that it works.** The first run downloads about 150 packages, so it can take a few minutes.

```bash
MP_API_KEY=your-key uvx --from git+https://github.com/benedictdebrah/materials-project-mcp materials-project-mcp doctor
```

On Windows PowerShell, run `$env:MP_API_KEY="your-key"` first, then the command from `uvx` on.

**2. Add it to your assistant.**

For Claude Desktop, open Settings, Developer, Edit Config, and add:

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

**Claude Code, VS Code Copilot, other assistants, Docker, or running from a clone:** see the
[install guide](https://github.com/benedictdebrah/materials-project-mcp/blob/main/docs/install.md).

### Ask a question

Ask in your own words. You do not need to know the tools or any material IDs:

- *I need a lead-free replacement for CsPbBr3 with a band gap between 1 and 2 eV. What are my options?*
- *Here is my CIF file. Which material is it, and is it stable?*
- *Compare LiFePO4, LiCoO2 and LiMn2O4 as battery cathodes.*
- *How do people make LiFePO4, and which XRD peaks would show that it worked?*
- *At which pH and potential does iron rust?*

For better answers, name the polymorph or space group if you know it, and ask for the material ID with every value. The
[tutorials](https://github.com/benedictdebrah/materials-project-mcp/blob/main/docs/tutorials.md) work through four questions with real answers.

## Previous version and now

The project began in May 2025. The first version (0.1) proved the idea: an assistant could query the Materials Project
in plain language. By December 2026, changes at the Materials Project had stopped 16 of its 23 tools from working. The
current version (0.3) is a rebuild.

| | Previous version (0.1) | Now (0.3) |
|---|---|---|
| Tools | 23, for looking up one kind of data at a time | 33, adding tools to screen, compare, replace, identify and make materials |
| Working with current Materials Project data | 7 of 23 | All 33 |
| Answers | Often raw data, up to tens of thousands of characters | Short tables and plots with units and notes |
| Wrong material ID | Could return the data of an unrelated material | Refused, with advice on how to find the right one |
| Searching | Hid stable materials unless told otherwise | Shows all matches, most stable first |
| Installing | Docker, or a copy of the code | One command to test, one block of settings to paste |
| Testing | None | Automatic tests on every change |
| Guides | README only | Install guide, tutorials, accuracy guide and tool reference |

Settings from the previous version that start `server/server.py` still work. The old Docker image does not have these
changes. See the [changelog](https://github.com/benedictdebrah/materials-project-mcp/blob/main/CHANGELOG.md) for details.

## Challenges and how we solved them

| Challenge | What we did |
|---|---|
| The Materials Project changed its material IDs and data layouts, and 16 of 23 tools stopped working | Moved to the current libraries, and added a test of every tool on the live database to catch the next change |
| Search left out every stable material. A search for Li, Fe, P and O gave 769 results without LiFePO4 | Removed the hidden filter. The same search gave 780, with the 11 stable ones first |
| Any text was accepted as a material ID: `foo` returned the data of a real, unrelated material | Every ID is checked first, and wrong ones are refused |
| The database holds some failed calculations, such as moduli of millions of GPa | Impossible values are left out of rankings, or flagged |
| Raw data flooded the assistant, and plots did not reach it | Answers are short tables with units, and plots are sent as images |
| Values computed with different methods were easy to mix up | Answers name the method, and comparisons warn when methods differ |
| About 190 packages were fixed to exact versions, which made installing and updating hard | Only the packages the server uses directly are listed |

## Tests and results

Every pull request is tested automatically. Results from 28 December 2026:

| Measure | First version | Now |
|---|---|---|
| Tools that work on live data | 7 of 23 | 33 of 33 |
| Automatic tests | None | 105, all passing |
| Stable materials found in the Li-Fe-P-O search | 0 of 11 | 11 of 11 |
| Time for a tool to answer | Not measured | 1.3 s typical, 13 s for the slowest |

There are three kinds of test:

- **Offline tests** use recorded Materials Project answers, so they give the same result every time
- **Live tests** call every tool on the real database. They run every Monday
- **Installation tests** install the package and the Docker image and connect to them as an assistant would

### Trial: naming the phases in a measured XRD pattern

This is not a feature yet. We are testing [Dara](https://github.com/CederGroupHub/dara), a free phase identification
tool, with Materials Project structures. We used the measured patterns of 20 powder mixtures of known content that come
with Dara, and gave it only the elements in each sample:

| Measure | Unit cell may differ by 1% | By 3% | By 3%, without metals and carbides |
|---|---|---|---|
| Samples with every phase right and none extra | 13 of 20 | 15 of 20 | 18 of 20 |
| Two-phase mixtures | 9 of 10 | 8 of 10 | 10 of 10 |
| Three-phase mixtures | 4 of 10 | 7 of 10 | 8 of 10 |
| Phases found | 44 of 50 | 46 of 50 | 48 of 50 |
| Samples where it named a phase that was not there | 3 of 20 | 4 of 20 | 2 of 20 |
| Typical time per sample, on 4 processor cores | 105 s | 93 s | 77 s |
| Slowest sample | 34 minutes | Stopped after more than an hour, counted as wrong | 7 minutes |

This passes our target of 80%, with two cautions:

- These same mixtures were used to choose the settings, so other samples may score lower.
- A good fit does not prove the answer. The two wrong answers fitted as well as many right ones (Rwp of 6% and 11%,
  against 5-18% for the right ones).

Problems met so far:

| Challenge | What we did |
|---|---|
| Every fit failed with the newest NumPy | Used NumPy below 2.4 |
| The same slow step was repeated for every candidate structure | Did it once: 125 s instead of 504 s on one sample, with the same answer |
| Phases were missed, because computed unit cells differ slightly from real ones | Allowed a 3% difference instead of 1%. Three-phase mixtures improved from 4 to 7 of 10 |
| Metals and a carbide were named in oxide powders | Left them out, which suits samples made in air. The answer has to say so |
| One sample took more than an hour | With metals and carbides left out it takes 7 minutes |
| Extra titanium compounds are named in two mixtures with TiO2 and NiO | Open |

**Not measured yet:** how often assistants read the answers correctly, how the answers compare with experiments, and
installation on Windows and macOS.

## How far to trust the answers

The values are computed with density functional theory at 0 K. They are good for choosing what to study, but they
are not measurements. For example, band gaps are usually too small, often by 30-50%.

An assistant can still misread a correct answer. Check the material ID on
[materialsproject.org](https://materialsproject.org) before you rely on a value.

Stuck, or an answer looks wrong? [Open an issue](https://github.com/benedictdebrah/materials-project-mcp/issues).

## Documentation

- [Install guide](https://github.com/benedictdebrah/materials-project-mcp/blob/main/docs/install.md), with fixes for common problems
- [Tutorials](https://github.com/benedictdebrah/materials-project-mcp/blob/main/docs/tutorials.md): four research questions worked through with real answers
- [How far to trust the values](https://github.com/benedictdebrah/materials-project-mcp/blob/main/docs/accuracy.md)
- [Tool reference](https://github.com/benedictdebrah/materials-project-mcp/blob/main/docs/tools.md)
- [How the code works](https://github.com/benedictdebrah/materials-project-mcp/blob/main/docs/developers.md)

## Contributing and citing

See [CONTRIBUTING.md](https://github.com/benedictdebrah/materials-project-mcp/blob/main/CONTRIBUTING.md). To cite this
software use [CITATION.cff](https://github.com/benedictdebrah/materials-project-mcp/blob/main/CITATION.cff), and please
[cite the Materials Project](https://materialsproject.org/about/cite) too.

### Authors

- Benedict Debrah
- Peniel Fiawornu

### Reference

Yin, Xiangyu. 2025. "Building an MCP Server for the Materials Project." March 23, 2025. https://xiangyu-yin.com/content/post_mp_mcp.html.
