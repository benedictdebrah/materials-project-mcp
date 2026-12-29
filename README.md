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

34 tools, which your assistant picks for you:

| Topic | What you can do |
|---|---|
| Choose a material | Screen by several properties, find replacements, compare side by side |
| Know your sample | Name the phases in a measured XRD pattern (experimental), match a CIF file, simulate XRD and X-ray absorption, describe the structure |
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
- *My XRD pattern is in this file, and the sample contains Zn, In and O. Which phases are in it?* This one needs an
  [optional extra](https://github.com/benedictdebrah/materials-project-mcp/blob/main/docs/phase-identification.md#set-it-up).

For better answers, name the polymorph or space group if you know it, and ask for the material ID with every value. The
[tutorials](https://github.com/benedictdebrah/materials-project-mcp/blob/main/docs/tutorials.md) work through five questions with real answers.

## Previous version and now

The project began in May 2025. The first version (0.1) proved the idea: an assistant could query the Materials Project
in plain language. By December 2026, changes at the Materials Project had stopped 16 of its 23 tools from working. The
current version (0.3) is a rebuild.

| | Previous version (0.1) | Now (0.3) |
|---|---|---|
| Tools | 23, for looking up one kind of data at a time | 34, adding tools to screen, compare, replace, identify and make materials |
| Working with current Materials Project data | 7 of 23 | All 34 |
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
| Correct phases were missed in XRD patterns, because computed unit cells differ slightly from real ones | Allowed a 3% difference. Three-phase mixtures went from 4 to 7 of 10 |
| Ray, a program that Dara uses, opened network ports on every address of the computer | Replaced it, so no ports are open |
| About 190 packages were fixed to exact versions, which made installing and updating hard | Only the packages the server uses directly are listed |

## Tests and results

Every pull request is tested automatically. Results from 28 December 2026:

| Measure | First version | Now |
|---|---|---|
| Tools that work on live data | 7 of 23 | 34 of 34 |
| Automatic tests | None | 131, all passing |
| Stable materials found in the Li-Fe-P-O search | 0 of 11 | 11 of 11 |
| Time for a tool to answer | Not measured | 1.3 s typical, 13 s for the slowest, apart from naming phases |

There are four kinds of test:

- **Offline tests** use recorded Materials Project answers, so they give the same result every time
- **Live tests** call every tool on the real database. They run every Monday
- **Phase identification tests** run the search on a measured pattern on Linux, Windows and macOS
- **Installation tests** install the package and the Docker image and connect to them as an assistant would

### Naming phases in an XRD pattern

This newest tool is experimental. We tested it on the measured patterns of 20 powder mixtures of known content, which come
with [Dara](https://github.com/CederGroupHub/dara), the program it is built on:

| Measure | First trial | Finished tool |
|---|---|---|
| Samples with every phase right and none extra | 13 of 20 | 18 of 20 |
| Two-phase mixtures | 9 of 10 | 10 of 10 |
| Three-phase mixtures | 4 of 10 | 8 of 10 |
| Typical time per sample, on 4 processor cores | 105 s | 131 s, while the computer ran about 45% slower |
| Slowest sample | 34 minutes | 6 minutes |

These mixtures were also used to choose the settings, so your samples may score lower. A good fit does not prove the
answer. All results and findings are in the
[phase identification guide](https://github.com/benedictdebrah/materials-project-mcp/blob/main/docs/phase-identification.md).

**Not measured yet:** how often assistants read the answers correctly, how the answers compare with experiments, and
using the server inside an assistant on Windows and macOS.

## How far to trust the answers

The values are computed with density functional theory at 0 K. They are good for choosing what to study, but they
are not measurements. For example, band gaps are usually too small, often by 30-50%.

An assistant can still misread a correct answer. Check the material ID on
[materialsproject.org](https://materialsproject.org) before you rely on a value.

Stuck, or an answer looks wrong? [Open an issue](https://github.com/benedictdebrah/materials-project-mcp/issues).

## Documentation

- [Install guide](https://github.com/benedictdebrah/materials-project-mcp/blob/main/docs/install.md), with fixes for common problems
- [Tutorials](https://github.com/benedictdebrah/materials-project-mcp/blob/main/docs/tutorials.md): five research questions worked through with real answers
- [Name the phases in an XRD pattern](https://github.com/benedictdebrah/materials-project-mcp/blob/main/docs/phase-identification.md): set it up, use it, and how we tested it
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
