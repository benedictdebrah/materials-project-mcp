import logging
import os
from typing import List, Optional, Union

import matplotlib
from mcp.server.fastmcp import FastMCP, Image
from pydantic import Field

matplotlib.use("Agg")  # no display is available when running as a server
import io
import sys
from typing import Literal

import matplotlib.pyplot as plt
from dotenv import load_dotenv
from emmet.core.band_theory import BSPathType
from mp_api.client import MPRester
from mp_api.client.core import MPRestError
from pymatgen.analysis.diffraction.xrd import XRDCalculator
from pymatgen.electronic_structure.bandstructure import BandStructureSymmLine
from pymatgen.electronic_structure.plotter import BSPlotter
from pymatgen.phonon.dos import PhononDos
from pymatgen.phonon.plotter import PhononBSPlotter
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))
# Setup logging
logging.basicConfig(level=logging.INFO)
logger = logging.getLogger("materials_project_mcp")
load_dotenv()
API_KEY = os.environ.get("MP_API_KEY")

# Create the MCP server instance
mcp = FastMCP()


def _get_mp_rester() -> MPRester:
    """
    Initialize and return a MPRester session with the user's API key.
    
    Returns:
        MPRester: An authenticated MPRester instance for querying the Materials Project API.
        
    Note:
        If no API key is found in environment variables, attempts to initialize without key.
    """
    if not API_KEY:
        logger.warning(
            "No MP_API_KEY found in environment. Attempting MPRester() without key."
        )
        return MPRester()
    return MPRester(API_KEY)


def _plot_to_image(plot, dpi: int = 150) -> Image:
    """Convert a matplotlib Figure or Axes to an MCP image and close the figure."""
    fig = plot if isinstance(plot, plt.Figure) else plot.get_figure()
    buffer = io.BytesIO()
    fig.savefig(buffer, format="png", dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    return Image(data=buffer.getvalue(), format="png")


def _get_phonon_data(getter, material_id: str):
    """
    Fetch phonon data, preferring the newer "pheasy" dataset over "dfpt".

    Returns:
        (data, method), or (None, None) if the material has no phonon data.
    """
    for method in ("pheasy", "dfpt"):
        try:
            data = getter(material_id, phonon_method=method)
        except MPRestError as e:
            if not str(e).startswith("No "):  # e.g. "No dfpt phonon data for ..."
                raise
            continue
        if data:
            return data, method
    return None, None


@mcp.tool()
async def search_materials(
    elements: Optional[List[str]] = Field(
        default=None,
        description="Elements the material must contain (e.g. ['Si', 'O']). Other elements may also be present; use chemsys for an exact set.",
    ),
    exclude_elements: Optional[List[str]] = Field(
        default=None,
        description="Elements the material must not contain (e.g. ['Pb']).",
    ),
    formula: Optional[str] = Field(
        default=None,
        description="Chemical formula (e.g. 'LiFePO4'), anonymous formula (e.g. 'ABO3') or wildcard (e.g. 'Si*').",
    ),
    chemsys: Optional[str] = Field(
        default=None,
        description="Exact chemical system (e.g. 'Li-Fe-O' returns only materials made of exactly Li, Fe and O).",
    ),
    band_gap_min: Optional[float] = Field(
        default=None,
        description="Minimum band gap in eV. If None, there is no lower limit.",
    ),
    band_gap_max: Optional[float] = Field(
        default=None,
        description="Maximum band gap in eV. If None, there is no upper limit.",
    ),
    energy_above_hull_max: Optional[float] = Field(
        default=None,
        description="Maximum energy above hull in eV/atom (e.g. 0.05 to include near-stable materials).",
    ),
    is_stable: Optional[bool] = Field(
        default=None,
        description="True: only materials on the convex hull. False: only materials NOT on the hull. None (default): both.",
    ),
    max_results: int = Field(
        default=50, 
        ge=1, 
        le=200, 
        description="Maximum number of results to return. Must be between 1 and 200.",
    ),
) -> str:
    """
    Search for materials in the Materials Project database using various filters.
    
    At least one filter is required. Results are sorted by energy above hull, so the
    most stable materials come first, and the total number of matches is reported even
    when only some are shown.
        
    Returns:
        str: A formatted markdown string containing the search results
        
    Example:
        >>> search_materials(elements=['Si', 'O'], band_gap_min=1.0, band_gap_max=5.0)
        Returns materials containing Si and O with band gaps between 1 and 5 eV
    """
    logger.info("Starting search_materials query...")
    if chemsys and "*" not in chemsys:
        chemsys = "-".join(sorted(el.strip() for el in chemsys.split("-")))

    # Arguments for the client, and the same filters as raw API parameters for counting.
    search_args = {}
    count_args = {}
    if elements:
        search_args["elements"] = elements
        count_args["elements"] = ",".join(elements)
    if exclude_elements:
        search_args["exclude_elements"] = exclude_elements
        count_args["exclude_elements"] = ",".join(exclude_elements)
    if formula:
        search_args["formula"] = count_args["formula"] = formula
    if chemsys:
        search_args["chemsys"] = count_args["chemsys"] = chemsys
    if band_gap_min is not None or band_gap_max is not None:
        search_args["band_gap"] = (band_gap_min, band_gap_max)
        if band_gap_min is not None:
            count_args["band_gap_min"] = band_gap_min
        if band_gap_max is not None:
            count_args["band_gap_max"] = band_gap_max
    if energy_above_hull_max is not None:
        search_args["energy_above_hull"] = (None, energy_above_hull_max)
        count_args["energy_above_hull_max"] = energy_above_hull_max
    if is_stable is not None:
        search_args["is_stable"] = count_args["is_stable"] = is_stable

    if not search_args:
        return "Please give at least one filter, such as elements, formula, chemsys or a band gap range."

    with _get_mp_rester() as mpr:
        docs = mpr.materials.summary.search(
            **search_args,
            fields=["material_id", "formula_pretty", "band_gap", "energy_above_hull"],
            num_chunks=1,
            chunk_size=max_results,
            _sort_fields="energy_above_hull",
        )
        if not docs:
            return "No materials found matching your criteria."
        total = mpr.materials.summary.count(count_args)

    filters_md = "".join(f"- **{name}**: {value}\n" for name, value in count_args.items())
    results_md = (
        f"## Materials Search Results\n\n"
        f"{filters_md}\n"
        f"**Showing {len(docs)} of {total} matches, most stable first**\n\n"
    )

    def fmt(value, unit):
        return "N/A" if value is None else f"{value:.3f} {unit}"

    for i, mat in enumerate(docs, 1):
        results_md += (
            f"**{i}.** ID: `{mat.material_id}` | Formula: **{mat.formula_pretty}** | "
            f"Band gap: {fmt(mat.band_gap, 'eV')} | E above hull: {fmt(mat.energy_above_hull, 'eV/atom')}\n"
        )
    return results_md


@mcp.tool()
async def get_structure_by_id(
    material_id: str = Field(
        ..., 
        description="Materials Project ID (e.g. 'mp-149'). Must be a valid MP ID."
    )
) -> str:
    """
    Retrieve and format the crystal structure for a given material from the Materials Project.
    
    This function fetches the final computed structure for a material and returns a
    formatted summary including the lattice parameters, number of sites, and chemical formula.
    
    Args:
        material_id: The Materials Project ID of the material (e.g. 'mp-149')
        
    Returns:
        str: A formatted markdown string containing the structure information
        
    Example:
        >>> get_structure_by_id('mp-149')
        Returns the crystal structure information for silicon (mp-149)
    """
    logger.info(f"Fetching structure for {material_id}...")
    with _get_mp_rester() as mpr:
        structure = mpr.get_structure_by_material_id(material_id)

    if not structure:
        return f"No structure found for {material_id}."

    formula = structure.composition.reduced_formula
    lattice = structure.lattice
    sites_count = len(structure)
    text_summary = (
        f"## Structure for {material_id}\n\n"
        f"- **Formula**: {formula}\n"
        f"- **Lattice**:\n"
        f"   a = {lattice.a:.3f} Å, b = {lattice.b:.3f} Å, c = {lattice.c:.3f} Å\n"
        f"   α = {lattice.alpha:.2f}°, β = {lattice.beta:.2f}°, γ = {lattice.gamma:.2f}°\n"
        f"- **Number of sites**: {sites_count}\n"
        f"- **Reduced formula**: {structure.composition.reduced_formula}\n"
    )
    return text_summary


@mcp.tool()
async def get_electronic_bandstructure(
    material_id: str = Field(
        ..., 
        description="Materials Project ID (e.g. 'mp-149'). Must be a valid MP ID."
    ),
    path_type: Literal["setyawan_curtarolo", "hinuma", "latimer_munro", "uniform"] = Field(
        default="setyawan_curtarolo",
        description="Type of k-point path to use for the band structure plot. Options are:\n"
                   "- setyawan_curtarolo: Standard path for cubic systems\n"
                   "- hinuma: Standard path for hexagonal systems\n"
                   "- latimer_munro: Alternative path for cubic systems\n"
                   "- uniform: Uniform k-point sampling (not recommended for plotting)"
    ),
):
    """
    Generate and return a electronic band structure plot for a given material.
    
    This function fetches the band structure data from the Materials Project and creates
    a plot showing the electronic band structure along high-symmetry k-points. The plot
    is returned as a PNG image.
    
    Args:
        material_id: The Materials Project ID of the material (e.g. 'mp-149')
        path_type: The type of k-point path to use for the band structure plot
        
    Returns:
        A plot of the electronic band structure 
        
    Example:
        >>> get_electronic_bandstructure('mp-149', path_type='setyawan_curtarolo')
        Returns a band structure plot for silicon using the standard cubic path
    """
    logger.info(f"Plotting band structure for {material_id} with path_type: {path_type}")

    with _get_mp_rester() as mpr:
        if path_type == "uniform":
            bs = mpr.get_bandstructure_by_material_id(material_id, line_mode=False)
        else:
            bs = mpr.get_bandstructure_by_material_id(
                material_id, path_type=BSPathType(path_type)
            )

    if not isinstance(bs, BandStructureSymmLine):
        return f"Cannot plot `{path_type}` band structure. Only line-mode paths are plottable."
    
    # Generate the plot 
    plotter = BSPlotter(bs)
    ax = plotter.get_plot()
    ax.set_title(f"Band Structure for {material_id} using {path_type} path")
    return _plot_to_image(ax)


@mcp.tool()
async def get_electronic_dos_by_id(
    material_id: str = Field(
        ..., 
        description="Materials Project ID (e.g. 'mp-149'). Must be a valid MP ID."
    ),
) -> str:
    """
    Retrieve the electronic density of states (DOS) data for a given material.
    
    This function fetches the electronic density of states data from the Materials Project
    for the specified material. The DOS data includes information about the
    electronic states available to electrons in the material.
    
    Args:
        material_id: The Materials Project ID of the material (e.g. 'mp-149')
        
    Returns:
        str: A string containing the density of states information
        
    Example:
        >>> get_electronic_dos_by_id('mp-149')
        Returns the electronic density of states data for silicon
    """   
    logger.info(f"Fetching electronic density of states for {material_id}...")
    with _get_mp_rester() as mpr:
        dos = mpr.get_dos_by_material_id(material_id)

    if not dos:
        return f"No density of states found for {material_id}."
    
    return f"Electronic density of states for {material_id}: {dos}"

#phonons
@mcp.tool()
async def get_phonon_bandstructure(
    material_id: str = Field(
        ..., 
        description="Materials Project ID (e.g. 'mp-149'). Must be a valid MP ID."
    ),
):
    """
    Retrieve the phonon band structure for a given material.
    
    This function fetches the phonon band structure data from the Materials Project
    for the specified material. The phonon band structure includes information about
    the vibrational modes and frequencies of the material.
    
    Args:
        material_id: The Materials Project ID of the material (e.g. 'mp-149')
        
    Returns:
        A plot of the phonon band structure 
    """

    logger.info(f"Fetching phonon band structure for {material_id}...")
    with _get_mp_rester() as mpr:
        bs, method = _get_phonon_data(mpr.get_phonon_bandstructure_by_material_id, material_id)

    if not bs:
        return f"No phonon band structure found for {material_id}."

    ax = PhononBSPlotter(bs.to_pmg).get_plot()
    ax.set_title(f"Phonon Band Structure for {material_id} ({method})")
    return _plot_to_image(ax)


@mcp.tool()
async def get_phonon_dos_by_id(
    material_id: str = Field(
        ..., 
        description="Materials Project ID (e.g. 'mp-149'). Must be a valid MP ID."
    ),
) -> str:
    """
    Retrieve the phonon density of states (DOS) data for a given material.
    
    This function fetches the phonon density of states data from the Materials Project
    for the specified material. The DOS data includes information about the
    vibrational modes and frequencies of the material.
    """
    logger.info(f"Fetching phonon density of states for {material_id}...")
    with _get_mp_rester() as mpr:
        dos, method = _get_phonon_data(mpr.get_phonon_dos_by_material_id, material_id)

    if not dos:
        return f"No density of states found for {material_id}."

    # A CompletePhononDos prints only its structure, so print the plain DOS instead.
    table = PhononDos(dos.to_pmg.frequencies, dos.to_pmg.densities)
    return f"Phonon density of states for {material_id} ({method}), frequency in THz:\n{table}"
    

@mcp.tool()
async def get_ion_reference_data_for_chemsys(
    chemsys: Optional[Union[List, str]] = Field(
        ..., 
        description="Chemical system string comprising element symbols separated by dashes, e.g., 'Li-Fe-O' or List of element symbols, e.g., ['Li', 'Fe', 'O']"
    )
) -> str: 
    """
    Downloads aqueouse  ion reference data used in the contruction Pourbaix 
    The data returned from this method can be passed to get_ion_entries(). 

    Args:
        chemsys (str | list):  Chemical system string comprising element
                symbols separated by dashes, e.g., "Li-Fe-O" or List of element
                symbols, e.g., ["Li", "Fe", "O"].

    Returns:
            str: markdown format of the reference data for ions 
    """

    logger.info("Fetch reference data for ion by Chemsys")
    mpr_rester = _get_mp_rester()

    with mpr_rester as mpr: 
        ion_reference_data = mpr.get_ion_reference_data_for_chemsys(chemsys=chemsys)

    if not ion_reference_data: 
        logger.info(f"data not found for {chemsys}")
        return f"No ion reference data for {chemsys}"


    ion_data = f"Ion Reference Data for Chemical System: {chemsys}\n\n"

    for idx, ion in enumerate(ion_reference_data, 1): 
        identifier = ion.get("identifier", "Unknown")
        formula = ion.get("formula", "Unknown")
        data = ion.get("data", {})

        # get the properties for idx 
        charge_info = data.get("charge", {})
        charge_value = charge_info.get('value', 0)
        charge_display = charge_info.get('display', str(charge_value))
            
        delta_gf_info = data.get('ΔGᶠ', {})
        delta_gf_value = delta_gf_info.get('value', 'N/A')
        delta_gf_display = delta_gf_info.get('display', f'{delta_gf_value} kJ/mol' if delta_gf_value != 'N/A' else 'N/A')

        maj_elements = data.get('MajElements', 'Unknown')
        ref_solid = data.get('RefSolid', 'Unknown')

        ref_solid_info = data.get('ΔGᶠRefSolid', {})
        ref_solid_value = ref_solid_info.get('value', 'N/A')
        ref_solid_display = ref_solid_info.get('display', f'{ref_solid_value} kJ/mol' if ref_solid_value != 'N/A' else 'N/A')

        reference = data.get('reference', 'No reference provided')

        ion_data +=  f"""## {idx}. {identifier}

            | Property | Value |
            |----------|--------|
            | *Formula* | {formula} |
            | *Charge* | {charge_display} |
            | *Formation Energy (ΔGᶠ)* | {delta_gf_display} |
            | *Major Elements* | {maj_elements} |
            | *Reference Solid* | {ref_solid} |
            | *Ref. Solid ΔGᶠ* | {ref_solid_display} |

            *Reference:* {reference}
        """

    return ion_data


@mcp.tool()
async def get_cohesive_energy(
        material_ids: List[str] = Field(
            ...,
            description="List of Material IDs to compute cohesive energies"
        ),
        normalization: str = Field(
            default="atom",
            description="The normalization to use, whether to normalize cohesive energy by number of atoms (deflaut) or by number of formula units  "
        )
) -> str:
    """
    Obtain the cohesive energy of the structure(s) corresponding to single or multiple material IDs

    Args:
        material_ids: List to material IDs to compute their cohesive energy
        normalization: Whether to normalize cohesive energy using number of atoms or number of formula

    Returns:
        str: The Markdown of  cohesive energies (in eV/atom or eV/formula unit) for
            each material, indexed by Material IDs .

    """
    logger.info("Getting cohesive energy for material IDs")

    with _get_mp_rester() as mpr:
        cohesive_energies = mpr.get_cohesive_energy(material_ids=material_ids, normalization=normalization)

    if not cohesive_energies:
        logger.info(f"No cohesive energy was retrived for {material_ids}")
        return f"No cohesive energies found for these Material IDs: {material_ids}"


    energies = "## Cohesive Energies \n"
    for identifier, energy in cohesive_energies.items():
        unit = "eV/atom" if normalization == "atom" else "eV/formula unit"
        energies += f"-- **{identifier}** : {energy} {unit}\n"

    return energies


@mcp.tool()
async def get_atom_reference_data(
        funcs: tuple[str, ...] = Field(
            default=("PBE",),
            description="list of functionals to retrieve data for "
        )
) -> str:
    """
    Retrieve reference energies of isolated neutral atoms. this energies can be used to calculate formations energies of compounds,
    Write the meaning of these funcs eg thier full names
    Args:
        funcs ([str] or None ) : list of functionals to retrieve data for.
    Returns:
        str : Markdown containing isolated atom energies 
    """
    logger.info("Getting Atom Reference Data")
    with _get_mp_rester() as mpr:
        atom_data = mpr.get_atom_reference_data(funcs=funcs)

    if not atom_data:
        return f"No atom data retrieved for functionals {funcs}"

    atom_references = "| Functional | Element | Reference Energy (eV/atom) |\n|---|---|---|\n"

    for func, energies in atom_data.items():
        for element, energy in energies.items():
            atom_references += f"| {func} | **{element}** | {energy} |\n"

    return atom_references



@mcp.tool()
async def get_magnetic_data_by_id(
        material_ids: list[str] = Field(
            ...,
            description="Material ID of the material"
        ),
) -> str: 
    """
    Get magnetic data using material ID. The materials api provides computed
    magnetic propertics from Density Functional Theory (DFT) calculations. This includes
    1. Magnetic ordering
    2. Total Magnetization
    3. Site-projected Magnetic Moments
    4. Spin-polarized electronic structures

    Args:
        material_id: Material ID of the material e.g., mp-20664, which is Mn2Sb
    
    Returns:
        (str): returns a markdown string containing the magnetic data for the material.
    """
    logger.info(f"Getting magnetic data for material{material_ids}")
    with _get_mp_rester() as mpr:
        magnetic_data = mpr.materials.magnetism.search(material_ids=material_ids)


    if not magnetic_data:
        logger.info(f"Not data collected for {material_ids}")
        return f"No magnetic data found for material {material_ids}"
    
    data_md  = "|##      Magnetic Data for Material IDs    |\n\n"
    for idx, model in enumerate(magnetic_data): 
        data_md += f"idx : {idx}"
        data = model.model_dump()
        for key, value in data.items(): 
            data_md += f"| **{key}       :         {value}   |\n\n"
            
    
    return data_md
    


@mcp.tool()
async def get_charge_density_by_id(
        material_ids: str = Field(
            ...,
            description="Material ID of the material"
        )
):
    """
    Get charge density data for a given materials project ID
    Args:
        material_id: Material Project ID

    Returns:
        str :

    """
    logging.info(f"Getting charge density of material {material_ids}")
    with _get_mp_rester() as mpr:
        charge_density = mpr.get_charge_density_from_material_id(material_id=material_ids)
        logger.info(f"Charge density data retrieved for {material_ids}")
        

    if not charge_density:
        return f"No data found for material {charge_density}"

    density_data = f"""
            ## Material ID: {material_ids}
        
            ### Structure Summary:
            {charge_density.structure}
        
            ### Charge Density (Total):
            {charge_density.data["total"]}
            
            ### Is charge Density Polarized : 
            {charge_density.is_spin_polarized}
            
        """

    return density_data


@mcp.tool()
async def get_dielectric_data_by_id(
        material_id: str = Field(
            ..., 
            description="Material ID of the material"
    )
) -> str: 
    """
    Gets the dielectric data for a given material. Dielectric is a 
    material the can be polarized by an applied electric field. 
    The mathematical description of the dielectric effect is a tensor 
    constant of proportionality that relates an externally applied electric 
    field to the field within the material
    
    Args: 
        material_id (str): Material ID for the material

    Returns: 
        str: markdown of the dielectric data


    """
    logger.info(f"Getting Dielectric data for material: {material_id}")
    with _get_mp_rester() as mpr: 
        dielectric_data = mpr.materials.dielectric.search(material_id)
    
    if not dielectric_data: 
        logger.info(f"No data found for material {material_id}")
        return f"No data for the material: {material_id}"

    data_md  = "|##    Dielectric Data  for Material IDs    |\n\n"
    for idx, model in enumerate(dielectric_data): 
        data_md += f"idx : {idx}"
        data = model.model_dump()
        for key, value in data.items(): 
            data_md += f"| **{key}    :    {value}   |\n\n"
            
    return data_md
    


@mcp.tool()
async def get_diffraction_patterns(
    material_id : str = Field(
        ..., 
        description="Material ID of the material "
    )
) -> str: 
    """
    Gets diffraction patterns of a material given its ID. 
    Diffraction occurs when waves (electrons, x-rays, neutrons)
    scattering from obstructions act as a secondary sources of propagations

    Args: 
        material id (str): the material id of the material to get the diffracton pattern 


    Return: 
        str: markdown of the patterns 
    
    """
    logger.info(f"Getting the Diffraction Pattern of element: {material_id}")
  
    with _get_mp_rester() as mpr: 
        # first retrieve the relevant structure 
        structure = mpr.get_structure_by_material_id(material_id)
    conventional_structure = SpacegroupAnalyzer(structure).get_conventional_standard_structure()
    pattern = XRDCalculator(wavelength="CuKa").get_pattern(conventional_structure)
    return str(pattern)


@mcp.tool()
async def get_xRay_absorption_spectra(
    material_ids: List[str] = Field(
        ..., 
        description="Material ID of the material"
    )
) -> str:
    """
    Obtain X-ray Absorption Spectra using single or multiple IDs,
    following the methodology as discussed by Mathew et al and Chen et al.

    Args: 
        material_ids (List[str]) : material_ids of the elements
    
    Return: 
        str: 
    
    """
    logging.info("")
    with _get_mp_rester() as mpr: 
        xas_doc = mpr.materials.xas.search(material_ids=material_ids)

    if not xas_doc: 
        logging.info(f"No data retrieve for material(s) : {material_ids}")
        return f"No data retrieve for material(s) : {material_ids}"

    data_md = "|##  X-ray absorption spectra for Material IDs    |\n\n"
    for idx, model in enumerate(xas_doc):
        data_md += f"idx : {idx}"
        data = model.model_dump()
        for key, value in data.items():
            data_md += f"| **{key}  :  {value}   |\n\n"

    return data_md


@mcp.tool()
async def get_elastic_constants(
    material_ids: List[str] = Field(
        ..., 
        description="Material ID of the material"
    )
):
    """
    Obtain Elastic constants given material IDs.
    Elasticity describes a material's ability to resist deformations
    (i.e. size and shape) when subjected to external forces.

    :param material_ids :   material ID(s) of the elements

    :return:
        str: markdown of the elastic constants

    """
    logging.info(f"Getting Elastic Constant for material(s): {material_ids}")
    with _get_mp_rester() as mpr:
        elasticity_doc = mpr.materials.elasticity.search(material_ids=material_ids)

    if not elasticity_doc:
        return f"No Elasticity data retrieved for material: {material_ids}"

    data_md = "|##     Elastic Constants   |\n\n"
    for idx, model in enumerate(elasticity_doc):
        data_md += f"idx : {idx}"
        data = model.model_dump()
        for key, value in data.items():
            data_md += f"| **{key}  :  {value}   |\n\n"

    return data_md



 

@mcp.tool()
async def get_suggested_substrates(
    material_id: str = Field(
        ..., 
        description="Material ID of the material"
    )
) -> str: 
    """
    Obtains Suggested substrates for a film material. 
    It helps to find suitable substrate materials for thin films 
    
    Args: 
        material_id (str): material ID of the material 
    
    Returns: 
        str: markdown of the data 
    
    """
    logging.info(f"Getting suggested substrates for the material : {material_id}")
    with _get_mp_rester() as mpr: 
        substrates_doc = mpr.materials.substrates.search(film_id=material_id)

    if not substrates_doc: 
        return f"No substrates gotten for material: {material_id}"

    sub_md = ""
    for idx, data in enumerate(substrates_doc):
        sub_md += f"## Substrate {idx + 1}\n\n"
        # Create a detailed view for each substrate
        sub_md += f"- **Index**: {idx}\n"
        sub_md += f"- **Substrate Formula**: {getattr(data, 'sub_form', 'N/A')}\n"
        sub_md += f"- **Substrate ID**: {getattr(data, 'sub_id', 'N/A')}\n"
        sub_md += f"- **Film Orientation**: {getattr(data, 'film_orient', 'N/A')}\n"
        sub_md += f"- **Area**: {getattr(data, 'area', 'N/A')}\n"
        sub_md += f"- **Energy**: {getattr(data, 'energy', 'N/A')}\n"
        sub_md += f"- **Film ID**: {getattr(data, 'film_id', 'N/A')}\n"
        sub_md += f"- **Orientation**: {getattr(data, 'orient', 'N/A')}\n\n"
        sub_md += "---\n\n"
    
    return sub_md



@mcp.tool()
async def get_thermo_stability(
    material_ids: List[str] = Field(
        ..., 
        description="Materials IDs of the material"
    ), 
    thermo_types: List[str] = Field(
        default=["GGA_GGA+U_R2SCAN"], 
        description=""
    )
) -> str: 
    """
    Obtains thermodynamic stability data for a material

    Args: 
        material_ids (List[str]) : A list of the material ID(s) eg. ["mp-861883"]
        thermo_types (List[str]) : 

    Returns: 
        str: Markdown of the thermodynamic stability data 
    
    """
    logging.info(f"Getting thermodynamic stability for material(s):{material_ids}")
    with _get_mp_rester() as mpr: 
        thermo_docs = mpr.materials.thermo.search(
            material_ids=material_ids, 
            thermo_types=thermo_types
        )

    if not thermo_docs: 
        logging.info("No thermodynamic stability data retrieved for ")
        return f"No thermodynamic stability data retrieved for materials: {material_ids}"
    
    thermo_md = f"Thermodynamic Stability for: {material_ids}"
    for idx, data in enumerate(thermo_docs):
        thermo_md += f"\n--- Material {idx + 1} ---\n"
       
        energy_above_hull = getattr(data, "energy_above_hull", "Not available")
        thermo_md += f"| ** | energy_above_hull : {energy_above_hull} | \n"
      
        formation_energy = getattr(data, "formation_energy_per_atom", "Not available")
        thermo_md += f"| ** | formation_energy_per_atom : {formation_energy} | \n"
        
        thermo_type = getattr(data, "thermo_type", "Not available")
        thermo_md += f"| ** | thermo_type : {thermo_type} | \n"
        
        
        is_stable = getattr(data, "is_stable", False)
        thermo_md += f"| ** | is_stable : {is_stable} | \n"
    
        formula_pretty = getattr(data, 'formula_pretty', 'Not available')
        thermo_md += f"| ** | formula : {formula_pretty} | \n"

    return thermo_md


@mcp.tool()
async def get_surface_properties(
        material_id: str = Field(
            ...,
            description="Material ID of the material"
        ),
) -> str:
    """
    Gets Surface properties data for materials as discussed by
    the methodology by Tran et. al.

    :param
        material_id: Material ID for the material
        response_limit (int) : Response limit for each call
    :return:
        Markdown of the surface data

    """
    logging.info(f"Getting surface data for material: {material_id}")
    with _get_mp_rester() as mpr:
        surface_docs = mpr.materials.surface_properties.search(material_id)

    if not surface_docs:
        logging.info(f"No surface data retrieved for material: {material_id}")
        return f"No surface data retrieved for material: {material_id}"

    surface_md = f"# Surface Properties for material: {material_id}\n\n"

    # surface_docs is a list of surface documents
    for idx, surface_doc in enumerate(surface_docs):
        # Access the surfaces from each document
        if hasattr(surface_doc, 'surfaces') and surface_doc.surfaces:
            for surface_idx, surface in enumerate(surface_doc.surfaces):
                miller_index = surface.miller_index
                miller_str = f"({miller_index[0]}{miller_index[1]}{miller_index[2]})"

                surface_md += f"## Surface {idx + 1}.{surface_idx + 1}: {miller_str}\n\n"
                surface_md += f"- **Miller Index:** {miller_index}\n"
                surface_md += f"- **Surface Energy:** {surface.surface_energy:.4f} J/m²\n"
                surface_md += f"- **Surface Energy (eV/Ų):** {getattr(surface, 'surface_energy_EV_PER_ANG2', 'N/A')}\n"
                surface_md += f"- **Work Function:** {getattr(surface, 'work_function', 'N/A')} eV\n"
                surface_md += f"- **Fermi Energy:** {getattr(surface, 'efermi', 'N/A')} eV\n"
                surface_md += f"- **Area Fraction:** {getattr(surface, 'area_fraction', 'N/A')}\n"
                surface_md += f"- **Is Reconstructed:** {'Yes' if getattr(surface, 'is_reconstructed', False) else 'No'}\n"
                surface_md += f"- **Has Wulff Shape:** {'Yes' if getattr(surface, 'has_wulff', False) else 'No'}\n\n"

        # Add material properties from the document
        surface_md += "### Material Properties\n\n"
        surface_md += f"- **Material ID:** {getattr(surface_doc, 'material_id', 'N/A')}\n"
        surface_md += f"- **Formula:** {getattr(surface_doc, 'formula_pretty', 'N/A')}\n"
        surface_md += f"- **Crystal System:** {getattr(surface_doc, 'crystal_system', 'N/A')}\n"
        surface_md += f"- **Space Group:** {getattr(surface_doc, 'space_group', 'N/A')}\n\n"

    return surface_md


@mcp.tool()
async def get_grain_boundaries(
        material_id: str = Field(
            ...,
            description="Material ID of the material"
        )
):

    """
    Get Computed Grain Boundaries for a material.

    :param material_id (str): Material ID of the material

    :return:
        Markdown of the grain boundaries data
    """
    logger.info(f"Getting Grain Boundaries for material: {material_id}")
    with _get_mp_rester() as mpr:
        grain_boundary_docs = mpr.materials.grain_boundaries.search(material_id)

    if not grain_boundary_docs:
        logger.info(f"No Grain Boundaries data for material: {material_id}")
        return f"No Grain Boundaries data for material: {material_id}"

    grain_md = f"# Grain Boundaries for material: {material_id} \n\n"
    for idx, data in enumerate(grain_boundary_docs):
        grain_md += f"- **Initial Structure : ** {getattr(data, "initial_structure", "N/A")}\n\n"
        grain_md += f"- ** Final Structure : ** {getattr(data, "final_structure", "N/A")} \n\n"
    return grain_md


# Everything shown below, without the large structures that come by default.
ELECTRODE_FIELDS = [
    "material_ids",
    "battery_type",
    "battery_formula",
    "working_ion",
    "num_steps",
    "max_voltage_step",
    "last_updated",
    "framework",
    "framework_formula",
    "elements",
    "nelements",
    "chemsys",
    "formula_anonymous",
    "warnings",
    "formula_charge",
    "formula_discharge",
    "max_delta_volume",
    "average_voltage",
    "capacity_grav",
    "capacity_vol",
    "energy_grav",
    "energy_vol",
    "fracA_charge",
    "fracA_discharge",
    "stability_charge",
    "stability_discharge",
    "id_charge",
    "id_discharge",
    "adj_pairs",
]


@mcp.tool()
async def get_insertion_electrodes(
        material_id: str = Field(
            ...,
            description="Material ID of the material"
        )
) -> str:
    """
    Get Insertion Electrodes data for a material.


    :param 
        material_id (str): Material ID of the material
    :return
        str: Markdown of the Insertion Electrodes data

    """
    logger.info(f"Getting Insertion Electrodes data for material: {material_id}")
    with _get_mp_rester() as mpr:
        materials = mpr.materials.summary.search(
            material_ids=[material_id], fields=["material_id", "elements"]
        )
        if not materials:
            return f"No material found with ID {material_id}."
        # Electrodes cannot be queried by material ID, so search by composition and
        # keep those in which this material is one of the phases.
        material = materials[0]
        n_elements = len(material.elements)
        candidates = mpr.materials.insertion_electrodes.search(
            elements=[str(el) for el in material.elements],
            num_elements=(max(1, n_elements - 1), n_elements + 1),
            fields=ELECTRODE_FIELDS,
        )
        electrodes_docs = [
            doc for doc in candidates
            if material.material_id in (doc.material_ids or [])
        ]

    if not electrodes_docs:
        logger.info(f"No Insertion Electrodes data for material: {material_id}")
        return f"No Insertion Electrodes data for material: {material_id}"
    
    electrodes_md = f"# Insertion Electrodes for material: {material_id}\n\n"
    for idx, data in enumerate(electrodes_docs):
        electrodes_md += f"## Electrode {idx + 1}\n\n"
        electrodes_md += f"- **Battery Type:** {getattr(data, 'battery_type', 'N/A')}\n"
        electrodes_md += f"- **Battery Formula:** {getattr(data, 'battery_formula', 'N/A')}\n"
        electrodes_md += f"- **Working Ion:** {getattr(data, 'working_ion', 'N/A')}\n"
        electrodes_md += f"- **Number of Steps:** {getattr(data, 'num_steps', 'N/A')}\n"
        electrodes_md += f"- **Max Voltage Step:** {getattr(data, 'max_voltage_step', 'N/A')}\n"
        electrodes_md += f"- **Last Updated:** {getattr(data, 'last_updated', 'N/A')}\n"
        electrodes_md += f"- **Framework:** {getattr(data, 'framework', 'N/A')}\n"
        electrodes_md += f"- **Framework Formula:** {getattr(data, 'framework_formula', 'N/A')}\n"
        electrodes_md += f"- **Elements:** {getattr(data, 'elements', 'N/A')}\n"
        electrodes_md += f"- **Number of Elements:** {getattr(data, 'nelements', 'N/A')}\n"
        electrodes_md += f"- **Chemical System:** {getattr(data, 'chemsys', 'N/A')}\n"
        electrodes_md += f"- **Formula Anonymous:** {getattr(data, 'formula_anonymous', 'N/A')}\n"
        electrodes_md += f"- **Warnings:** {getattr(data, 'warnings', 'N/A')}\n"
        electrodes_md += f"- **Formula Charge:** {getattr(data, 'formula_charge', 'N/A')}\n"
        electrodes_md += f"- **Formula Discharge:** {getattr(data, 'formula_discharge', 'N/A')}\n"
        electrodes_md += f"- **Max Delta Volume:** {getattr(data, 'max_delta_volume', 'N/A')}\n"
        electrodes_md += f"- **Average Voltage:** {getattr(data, 'average_voltage', 'N/A')}\n"
        electrodes_md += f"- **Capacity Gravimetric:** {getattr(data, 'capacity_grav', 'N/A')}\n"
        electrodes_md += f"- **Capacity Volumetric:** {getattr(data, 'capacity_vol', 'N/A')}\n"
        electrodes_md += f"- **Energy Gravimetric:** {getattr(data, 'energy_grav', 'N/A')}\n"
        electrodes_md += f"- **Energy Volumetric:** {getattr(data, 'energy_vol', 'N/A')}\n"
        electrodes_md += f"- **Fraction A Charge:** {getattr(data, 'fracA_charge', 'N/A')}\n"
        electrodes_md += f"- **Fraction A Discharge:** {getattr(data, 'fracA_discharge', 'N/A')}\n"
        electrodes_md += f"- **Stability Charge:** {getattr(data, 'stability_charge', 'N/A')}\n"
        electrodes_md += f"- **Stability Discharge:** {getattr(data, 'stability_discharge', 'N/A')}\n"
        electrodes_md += f"- **ID Charge:** {getattr(data, 'id_charge', 'N/A')}\n"
        electrodes_md += f"- **ID Discharge:** {getattr(data, 'id_discharge', 'N/A')}\n"
        
        # Add adjacent pairs information
        adj_pairs = getattr(data, 'adj_pairs', [])
        if adj_pairs:
            electrodes_md += "\n### Adjacent Pairs:\n"
            for pair in adj_pairs:
                     # Use getattr instead of .get for pydantic/model objects
                electrodes_md += f"- **Formula Charge:** {getattr(pair, 'formula_charge', 'N/A')}\n"
                electrodes_md += f"- **Formula Discharge:** {getattr(pair, 'formula_discharge', 'N/A')}\n"
                electrodes_md += f"- **Max Delta Volume:** {getattr(pair, 'max_delta_volume', 'N/A')}\n"
                electrodes_md += f"- **Average Voltage:** {getattr(pair, 'average_voltage', 'N/A')}\n"
                electrodes_md += f"- **Capacity Gravimetric:** {getattr(pair, 'capacity_grav', 'N/A')}\n"
                electrodes_md += f"- **Capacity Volumetric:** {getattr(pair, 'capacity_vol', 'N/A')}\n"
                electrodes_md += f"- **Energy Gravimetric:** {getattr(pair, 'energy_grav', 'N/A')}\n"
                electrodes_md += f"- **Energy Volumetric:** {getattr(pair, 'energy_vol', 'N/A')}\n"
                electrodes_md += f"- **Fraction A Charge:** {getattr(pair, 'fracA_charge', 'N/A')}\n"
                electrodes_md += f"- **Fraction A Discharge:** {getattr(pair, 'fracA_discharge', 'N/A')}\n"
                electrodes_md += f"- **Stability Charge:** {getattr(pair, 'stability_charge', 'N/A')}\n"
                electrodes_md += f"- **Stability Discharge:** {getattr(pair, 'stability_discharge', 'N/A')}\n"
                electrodes_md += f"- **ID Charge:** {getattr(pair, 'id_charge', 'N/A')}\n"
                electrodes_md += f"- **ID Discharge:** {getattr(pair, 'id_discharge', 'N/A')}\n"
        
    return electrodes_md



@mcp.tool()
async def get_oxidation_states(
    material_id : str = Field(
        ...,
        description="Material ID for the material"
    ),
    formula: Optional[str] = Field(
        default=None, 
        description="Query by formula including anonymized formula or by including wild cards"
    )
) -> str:
    """
    Get oxidation states for a given material ID or formula.
    
    This function retrieves the oxidation states of elements in a material
    from the Materials Project database. It can be queried by material ID or
    by formula, including anonymized formulas or wildcards.
    
    Args:
        material_id: The Materials Project ID of the material (e.g. 'mp-149')
        formula: Optional formula to query oxidation states (e.g. 'LiFeO2')
        
    Returns:
        str: A formatted markdown string containing the oxidation states information
        
    Example:
        >>> get_oxidation_states('mp-149')
        Returns oxidation states for silicon (mp-149)
    """
    logger.info(f"Fetching oxidation states for {material_id} with formula {formula}...")
    with _get_mp_rester() as mpr:
        oxidation_states = mpr.materials.oxidation_states.search(
            material_ids=material_id,
            formula=formula
        )

    if not oxidation_states:
        return f"No oxidation states found for {material_id}."

    oxidation_md = f"## Oxidation States for {material_id}\n\n"
    for idx, data in enumerate(oxidation_states):
        #oxidation_md = f"## Oxidation States for {material_id}\n\n"
        #oxidation_md += f"- **Material ID**: {material_id}\n"
        oxidation_md += f"- **Formula**: {getattr(data, "formula_pretty", "N/A")}\n\n"
        oxidation_md += f"- **formula_anonymous**: {getattr(data, "formula_anonymous", "N/A")}\n\n"
        oxidation_md += f"- **density** : {getattr(data, "density", "N/A")}\n\n"
        oxidation_md += f"- **volume**: {getattr(data, "volume", "N/A")}\n\n"
        oxidation_md += f"- **symmetry**: {getattr(data, "symmetry", "N/A")}\n\n"
        oxidation_md += f"- **nelements**: {getattr(data, "nelements", "N/A")}\n\n"
        oxidation_md += f"- **density_atomic**: {getattr(data, "density_atomic", "N/A")}\n\n"
        oxidation_md += f"- **property_name: {getattr(data, "property_name", "N/A")}\n\n"
        oxidation_md += f"- **structure**: {getattr(data, "structure", "N/A")}\n\n"
        oxidation_md += f"- **possible_species**: {getattr(data, "possible_species", "N/A")}\n\n"
        oxidation_md += f"- **possible_valances**: {getattr(data, "possible_valences", "N/A")}\n\n"
        oxidation_md += f"- **method**: {getattr(data, "method", "N/A")}\n\n"

    return oxidation_md

@mcp.tool()
async def construct_wulff_shape(
    material_id: str = Field(
        ..., 
        description="material ID of the material "
    )
): 
    """
    Constructs a Wulff shape for a material.
    
    Args:
        material_id (str): Materials Project material_id, e.g. 'mp-123'.
    
    Returns: 
        object: image of the wulff shape 
        
    """
    logging.info(f"Getting Wulff shape for material: {material_id}")
    with _get_mp_rester() as mpr: 
        wulff_shape = mpr.get_wulff_shape(material_id)

    if wulff_shape is None:
        return f"No surface data available to build a Wulff shape for {material_id}."

    facets = "\n".join(
        f"- {tuple(miller)}: {energy:.3f} J/m², {wulff_shape.area_fraction_dict[tuple(miller)]:.1%} of the area"
        for miller, energy in sorted(wulff_shape.miller_energy_dict.items(), key=lambda kv: kv[1])
    )
    summary = (
        f"Wulff shape for {material_id}\n\n"
        f"- Weighted surface energy: {wulff_shape.weighted_surface_energy:.3f} J/m²\n"
        f"- Shape factor: {wulff_shape.shape_factor:.3f}\n\n"
        f"Surface energies:\n{facets}"
    )
    return [summary, _plot_to_image(wulff_shape.get_plot())]


@mcp.resource(uri="materials_docs://{filename}")
async def get_materials_docs(
    filename: str
) -> str: 
    """
    Retrieve docs from the markdown folder
    
    Args:
        filename (str): The name of the file to retrieve from the folder eg. apidocs or docsmaterials
        
    """
    from utils.utility_functions import MARKDOWN_FOLDER, MarkdownResourceManager
    logger.info(f"Retrieving documentation file: {filename}")
    resource_manager = MarkdownResourceManager(MARKDOWN_FOLDER)
    try: 
        resource_manager.load_files()
        if filename not in resource_manager.files:
            logger.error(f"File {filename} not found in the documentation resources.")
            return f"File {filename} not found in the documentation resources."
        file_content = resource_manager.files[filename].content
        print(file_content)
        return file_content
    except Exception as e:
        logger.error(f"Error retrieving documentation file {filename}: {e}")
        return f"Error retrieving documentation file {filename}: {e}"


@mcp.prompt(name="get_electronic_bandstructure")
async def BandStructurePrompt() -> str:
   """Prompt for retrieving electronic band structure data."""
   from utils.prompts_templates import ElectronicBandStructurePrompt
    # I want to return 
   return ElectronicBandStructurePrompt.template


@mcp.tool()
async def get_doi(
    material_id: str = Field(
        ..., 
        description="Material ID of the material"
    )
) -> str: 
    """
    Get the DOI of a Materials Project entry, and BibTeX for the literature it is based on.
    
    Args:
        material_id (str): The Materials Project ID of the material (e.g. 'mp-149')
    Returns:
        str: A formatted markdown string containing the DOI and source references
    """
    logger.info(f"Fetching DOI for material ID {material_id}...")
    with _get_mp_rester() as mpr:
        doi_docs = mpr.doi.search(material_ids=[material_id])
        references = mpr.get_material_id_references(material_id)

    doi = doi_docs[0].doi if doi_docs else None
    if not doi and not references:
        return f"No DOI found for material ID {material_id}."
    
    doi_markdown = f"## DOI Information for {material_id}\n\n"
    doi_markdown += f"- **Materials Project DOI:** {f'https://doi.org/{doi}' if doi else 'N/A'}\n\n"
    if references:
        shown = references[:10]
        doi_markdown += f"### Source references (showing {len(shown)} of {len(references)})\n\n"
        doi_markdown += "```bibtex\n" + "\n".join(ref.strip() for ref in shown) + "\n```\n"
    
    return doi_markdown


if __name__ == "__main__":
    # Initialize and run the server
    mcp.run(transport='stdio')