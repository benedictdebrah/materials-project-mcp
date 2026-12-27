from dataclasses import dataclass




@dataclass
class ElectronicBandStructurePrompt:
    """
    Dataclass to store the prompt template for electronic band structure tool usage.
    Contains the comprehensive template with instructions, parameters, and examples.
    """
    template: str = """
        # Electronic Band Structure Tool Usage Guide

        ## Tool Overview
        The get_electronic_bandstructure tool plots the electronic band structure of a material from the Materials Project database. It returns the plot directly as a PNG image.

        ## Tool Parameters
        - material_id (required): Materials Project ID (e.g., 'mp-149', 'mp-22526')
        - path_type (optional): K-point path type:
        - 'setyawan_curtarolo' (default) - Standard path for cubic systems
        - 'hinuma' - Standard path for hexagonal systems
        - 'latimer_munro' - Alternative path for cubic systems
        - 'uniform' - Uniform k-point sampling (not recommended for plotting)
        """
