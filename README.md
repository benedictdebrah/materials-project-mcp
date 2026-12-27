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

## Documentation

- [Install guide](https://github.com/benedictdebrah/materials-project-mcp/blob/main/docs/install.md), with fixes for common problems
- [Tutorials](https://github.com/benedictdebrah/materials-project-mcp/blob/main/docs/tutorials.md): four research questions worked through with real answers
- [How far to trust the values](https://github.com/benedictdebrah/materials-project-mcp/blob/main/docs/accuracy.md)
- [Tool reference](https://github.com/benedictdebrah/materials-project-mcp/blob/main/docs/tools.md)
- [How the code works](https://github.com/benedictdebrah/materials-project-mcp/blob/main/docs/developers.md)

## What it can do

33 tools, which your assistant picks for you:

| Topic | Examples |
|---|---|
| Choose a material | Screen by several properties, find replacements, compare side by side |
| Know your sample | Match a CIF file, simulate XRD and X-ray absorption, describe the structure |
| Stability | Energy above hull, phase diagrams, Pourbaix diagrams, phonons |
| Properties | Electronic, elastic, magnetic, dielectric, piezoelectric |
| Applications | Battery electrodes, thin-film substrates, surfaces and crystal shapes |
| Make and share it | Published recipes, citations, export to a Jupyter notebook |

It also offers resources and ready-made prompts, described in the
[tutorials](https://github.com/benedictdebrah/materials-project-mcp/blob/main/docs/tutorials.md#get-better-answers).

## How far to trust the answers

The values are computed with density functional theory at 0 K. They are good for choosing what to study, but they
are not measurements. For example, band gaps are usually too small, often by 30-50%.

An assistant can still misread a correct answer. Check the material ID on
[materialsproject.org](https://materialsproject.org) before you rely on a value.

Stuck, or an answer looks wrong? [Open an issue](https://github.com/benedictdebrah/materials-project-mcp/issues).

## Contributing and citing

See [CONTRIBUTING.md](https://github.com/benedictdebrah/materials-project-mcp/blob/main/CONTRIBUTING.md). To cite this
software use [CITATION.cff](https://github.com/benedictdebrah/materials-project-mcp/blob/main/CITATION.cff), and please
[cite the Materials Project](https://materialsproject.org/about/cite) too.

### Authors

- Benedict Debrah
- Peniel Fiawornu

### Reference

Yin, Xiangyu. 2025. "Building an MCP Server for the Materials Project." March 23, 2025. https://xiangyu-yin.com/content/post_mp_mcp.html.
