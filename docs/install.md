# Install

You need two things:

1. A free [Materials Project API key](https://materialsproject.org/api). Keep it private: never put it in a chat, a
   screenshot or a public file.
2. [uv](https://docs.astral.sh/uv/getting-started/installation/), which downloads and runs the server for you.

## 1. Check that it works

The first run downloads about 150 packages, so it can take a few minutes. Later starts take seconds.

macOS and Linux:

```bash
MP_API_KEY=your-key uvx --from git+https://github.com/benedictdebrah/materials-project-mcp materials-project-mcp doctor
```

Windows PowerShell:

```powershell
$env:MP_API_KEY="your-key"
uvx --from git+https://github.com/benedictdebrah/materials-project-mcp materials-project-mcp doctor
```

You should see `[ok] Materials Project answered`. If not, the message says what to fix.

## 2. Add it to your assistant

### Claude Desktop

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

If the file already lists other servers, add only the `"materials-project"` part inside `"mcpServers"`. Then quit and
reopen Claude Desktop.

### Claude Code

```bash
claude mcp add materials-project -e MP_API_KEY=your-key -- uvx --from git+https://github.com/benedictdebrah/materials-project-mcp materials-project-mcp
```

### VS Code Copilot

Create `.vscode/mcp.json` in your project. VS Code asks for the key and stores it safely:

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

### Other assistants

Any assistant that supports local MCP servers works. Give it the same command, arguments and `MP_API_KEY` as above.

## 3. Ask something

Start with: *What is the band gap of silicon, and how reliable is that number?* You should get about 0.61 eV, the ID
mp-149, and a warning that computed gaps are usually too small (the measured gap is about 1.1 eV).

Then try the [tutorials](tutorials.md).

## Update

`uvx` keeps the version it first downloaded. To get the newest one, run this and restart your assistant:

```bash
uvx --refresh --from git+https://github.com/benedictdebrah/materials-project-mcp materials-project-mcp doctor
```

## Add XRD phase identification

Naming the phases in a measured XRD pattern is an optional extra of about 1 GB. See
[how to set it up](phase-identification.md#set-it-up).

## Other ways to run it

### From a clone

```bash
git clone https://github.com/benedictdebrah/materials-project-mcp
cd materials-project-mcp
uv sync
```

Then use this in your assistant's settings:

```json
{
  "command": "uv",
  "args": ["run", "--directory", "/path/to/materials-project-mcp", "materials-project-mcp"],
  "env": { "MP_API_KEY": "your-key" }
}
```

Older settings that start `server/server.py` still work.

### With Docker

There is no published image at the moment, so build your own from a clone. The image is about 1.4 GB.

```bash
docker build -t materials-project-mcp .
```

Then use this in your assistant's settings, with Docker running:

```json
{
  "command": "docker",
  "args": ["run", "--rm", "-i", "-e", "MP_API_KEY", "materials-project-mcp"],
  "env": { "MP_API_KEY": "your-key" }
}
```

If you used the earlier image `benedict2002/materials-project-mcp`, change your settings: it is out of date and most of
its tools no longer work.

## Problems

Run the `doctor` command from step 1 first.

| Problem | What to do |
|---|---|
| The assistant shows no tools | Check the settings file for a missing comma or bracket, then restart the assistant |
| `uvx` is not found | Use its full path as the command. `which uvx` prints it (`where.exe uvx` on Windows) |
| The first start times out | Run `doctor` once in a terminal, which downloads everything |
| "rejected the API key" | Copy the key again from the Materials Project website. Keys have 32 characters |
| "limiting requests" | Wait a minute, then ask for fewer materials at once |
| "is not a Materials Project ID" | IDs look like mp-149. Ask the assistant to search for the formula first |
| "The phase search failed" | The message says why. Check that every element is listed and that the file opens in other XRD software |
| "BGMN ... could not be downloaded" | Phase identification needs cedergrouphub.github.io once. Ask your IT department to allow it, or try another network |
| "No ... data found" | That property has not been computed for this material. Another polymorph may have it |

Still stuck? [Open an issue](https://github.com/benedictdebrah/materials-project-mcp/issues).
