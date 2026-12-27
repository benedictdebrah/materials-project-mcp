# Materials Project MCP

A Model Context Protocol (MCP) server for querying the Materials Project database using the mp_api client.

## Requirements

- **Materials Project API Key** - [Get one here](https://materialsproject.org/) (free account required)
- **Docker Desktop** (must be running)
- **Python 3.12+** with [uv](https://github.com/astral-sh/uv)



### Getting Your Materials Project API Key

1. Visit [Materials Project](https://materialsproject.org/)
2. Create a free account or log in
3. Go to your dashboard
4. Navigate to API settings
5. Generate or copy your API key
6. Keep this key secure - you'll need it for setup

## Installation Options

### Step 1: Docker (Recommended)

#### Using Docker Run
1. **Install Docker Desktop:**
   - Download from [docker.com](https://www.docker.com/products/docker-desktop/)
   - Install and **make sure Docker Desktop is running**

2. **Pull the Docker image:**
   ```bash
   docker pull benedict2002/materials-project-mcp
   ```

3. **Test the installation:**
   ```bash
   docker run --rm -i -e MP_API_KEY="your-api-key" benedict2002/materials-project-mcp
   ```

#### Using Docker Compose (Easiest)
1. **Install Docker Desktop and make sure it's running**

2. **Clone the repository:**
   ```bash
   git clone <repository-url>
   cd materials-project-mcp
   ```

3. **Create a `.env` file:**
   ```bash
   echo "MP_API_KEY=your-materials-project-api-key" > .env
   ```

4. **Test the setup:**
   ```bash
   docker-compose up
   ```

5. **For background running:**
   ```bash
   docker-compose up -d
   ```

6. **Stop the service:**
   ```bash
   docker-compose down
   ```

### Step 1 : Local Python Installation

1. **Install uv (if not already installed):**
   ```bash
   curl -Ls https://astral.sh/uv/install.sh | sh
   ```

2. **Clone the repository:**
   ```bash
   git clone <repository-url>
   cd materials-project-mcp
   ```

3. **Install dependencies:**
   ```bash
   uv sync
   ```

4. **Set your API key:**
   ```bash
   export MP_API_KEY="your-api-key"  # Linux/macOS
   # or
   set MP_API_KEY=your-api-key       # Windows
   ```

5. **Test the installation:**
   ```bash
   uv run materials-project-mcp
   ```

## Step 2 : Setup with Claude Desktop

1. **Locate your Claude configuration file:**
   - **macOS**: `~/Library/Application Support/Claude/claude_desktop_config.json`
   - **Windows**: `%APPDATA%\Claude\claude_desktop_config.json`

2. **Choose your configuration method:**

   **Using Docker Run**
   ```json
   {
     "mcpServers": {
       "Materials Project MCP": {
         "command": "docker",
         "args": [
           "run", "--rm", "-i",
           "-e", "MP_API_KEY=your-materials-project-api-key",
           "benedict2002/materials-project-mcp"
         ]
       }
     }
   }
   ```

3. **Replace `your-materials-project-api-key` with your actual API key**

4. **Ensure Docker Desktop is running**

5. **Restart Claude Desktop**

6. **Verify installation:**
   - Open a new chat in Claude
   - Ask something like "Search for silicon materials in the Materials Project database" or test any of the availabe tools.
   - You should see Materials Project data in the response

## Setup with VS Code Copilot

1. **Open VS Code Settings:**
   - Press `Ctrl+Shift+P` (Windows/Linux) or `Cmd+Shift+P` (macOS)
   - Type "Preferences: Open User Settings (JSON)"
   - Select it to open settings.json

2. **Add MCP configuration:**
   ```json
   {
     "mcp": {
       "inputs": [],
       "servers": {
         "Materials Project MCP": {
           "command": "docker",
           "args": [
             "run", "--rm", "-i",
             "-e", "MP_API_KEY=your-api-key",
             "benedict2002/materials-project-mcp"
           ]
         }
       }
     },
     "chat.mcp.discovery.enabled": true,
     "workbench.secondarySideBar.showLabels": false
   }
   ```

3. **Alternative: Local Python setup for VS Code:**
   ```json
   {
     "mcp": {
       "inputs": [],
       "servers": {
         "Materials Project MCP": {
           "command": "/usr/local/bin/uv",
           "args": [
             "run",
             "--directory",
             "/path/to/materials-project-mcp",
             "materials-project-mcp"
           ],
           "env": {
             "MP_API_KEY": "your-api-key"
           }
         }
       }
     },
     "chat.mcp.discovery.enabled": true
   }
   ```

4. **Replace placeholders:**
   - `your-api-key` with your Materials Project API key
   - `/path/to/materials-project-mcp` with the folder you cloned

5. **Ensure Docker Desktop is running** (for Docker configurations)

6. **Restart VS Code**

7. **Test in VS Code:**
   - Open VS Code chat/copilot
   - Ask about materials from the Materials Project
   - The Docker container will start automatically when VS Code makes requests


## Testing & Development (developers)

### Testing Your Installation

1. **Test MCP server locally:**
   ```bash
   uv run mcp dev server/server.py
   ```
   Look for the line "🔗 Open inspector with token pre-filled:" and use that URL

2. **Run the offline tests** (no API key needed):
   ```bash
   uv run pytest
   ```

3. **Call every tool against the live Materials Project** (needs `MP_API_KEY`):
   ```bash
   uv run python scripts/live_check.py
   ```

### Development Workflow

1. **Create a feature branch:**
   ```bash
   git checkout -b feature-name
   ```

2. **Make your changes and test:**
   ```bash
   # Local testing with MCP Inspector
   uv run mcp dev server/server.py
   # Use the inspector URL to test your changes interactively
   
   # Docker testing
   docker build -t materials-project-mcp-local .
   docker run --rm -i -e MP_API_KEY="your-api-key" materials-project-mcp-local
   
   # Docker Compose testing
   docker-compose up --build
   ```

3. **Commit and push:**
   ```bash
   git add .
   git commit -m "Add feature description"
   git push origin feature-name
   ```

4. **Open a pull request**


## Available Tools & Features

Every answer gives units, the material ID and notes on its limits. Plots are returned as images.

**Start from a question**
- **identify_structure** - Match your own CIF or POSCAR to known materials
- **screen_materials** - Filter on several properties, rank the matches, export as CSV
- **find_alternatives** - Replace an element, or find materials with a similar structure
- **compare_materials** - Side-by-side table that warns when methods differ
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

### Common Issues

1. **"Invalid API key" error:**
   - Verify your API key is correct
   - Check that you've set the environment variable properly
   - Ensure your Materials Project account is active

2. **"Docker not found" or "Cannot connect to Docker daemon":**
   - **Make sure Docker Desktop is installed and running**
   - You should see the Docker Desktop icon in your system tray/menu bar
   - Try `docker --version` to verify Docker is accessible
   - On Windows/Mac: Open Docker Desktop application
   - On Linux: Start Docker service with `sudo systemctl start docker`

3. **Container startup issues:**
   - Docker containers start automatically when Claude/VS Code makes requests
   - No need to manually start containers - they're ephemeral (start → run → stop)
   - Each query creates a fresh container instance

4. **Docker Compose issues:**
   - Make sure Docker Compose is installed: `docker-compose --version`
   - Check your `.env` file exists and has the correct API key
   - Verify the docker-compose.yml file is in the correct location
   - Ensure Docker Desktop is running

5. **MCP server not recognized in Claude:**
   - Check your configuration file path
   - Verify JSON syntax is correct
   - Restart Claude Desktop after configuration changes
   - Ensure Docker Desktop is running


### Getting Help

- **MCP Inspector**: Use `uv run mcp dev server/server.py` for interactive testing and debugging.
- **GitHub Issues**: [Create an Issue](https://github.com/yourusername/materials-project-mcp/issues) for bug reports, feature requests, or questions.
- **Materials Project API Docs**: [docs.materialsproject.org](https://docs.materialsproject.org/)
- **MCP Documentation**: [modelcontextprotocol.io](https://modelcontextprotocol.io/)
- **Docker Help**: [docs.docker.com](https://docs.docker.com/)

---
### Authors

- Benedict Debrah
- Peniel Fiawornu

### Reference

Yin, Xiangyu. 2025. "Building an MCP Server for the Materials Project." March 23, 2025. https://xiangyu-yin.com/content/post_mp_mcp.html.