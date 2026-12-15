#!/usr/bin/env python3
#
# This script will read an image and build the template project file template
# to be used in the seisarT program
#
# -----------------------------------------------------------------------------

import argparse
import numpy as np
import matplotlib.image as mpimg
from typing import Tuple, List, Dict
from scipy.io import FortranFile
import json 
import xml.etree.ElementTree as ET  
import re                           

__all__ = [
    'prjbuild',
    'generate_template',
    'update_json',
    'image2int',
]

# ------------------------------------------------------------------------------
SOLVERS = ('pseudospectral', 'sgfdtd', 'imex')
DEFAULT_SOLVER = 'pseudospectral'
SUFFIX6 = ['x', 'y', 'z', 'yz', 'xz', 'xy']

# ------------------------------------------------------------------------------
def imex_blocks(nmats):
    """Extra per-material inputs that only the Biot IMEX solver reads."""
    return {
        "Tortuosity": [dict(id=i, **{f"tau_{s}": 0.0 for s in SUFFIX6})
                       for i in range(nmats)],
        "Drag": [dict(id=i, **{f"drag_{s}": 0.0 for s in SUFFIX6})
                 for i in range(nmats)],
        "Poroelastic": [dict(id=i, density_solid=None,      # None -> derived from rho, porosity
                             density_fluid=1000.0,
                             bulk_modulus_fluid=2.2e9) for i in range(nmats)],
    }

# ------------------------------------------------------------------------------
def generate_template(nmats, dim=2, solver=DEFAULT_SOLVER, **kwargs):
    """
    Generate a JSON-serialisable project-file template.

    :param nmats: Number of unique material IDs in the domain.
    :type nmats: int
    :param dim: Dimensionality of the simulation (2, 2.5, or 3). Defaults to 2.
    :type dim: float
    :param kwargs: Optional key=value overrides applied after the template is
        built. Keys use underscore notation (e.g. ``Domain_nx=200``).
    """
    if solver not in SOLVERS:
        raise ValueError(f"Solver '{solver}' is not supported. Choose from {SOLVERS}.")
    
    template = {
        "Domain": {
            "dim": dim,
            "numerical_model": solver,
            "nx": None,
            "ny": 1,
            "nz": None,
            "dx": None,
            "dy": 1,
            "dz": None,
            "cpml": 10,
            "nmats": nmats,
            "alpha_max_scalar": 1.0,
            "kappa_max": 5,
            "NP": 2,
            "NPA": 2,
            "Rcoef": 0.0010,
            "image_file": None
        },
        "Materials": [
            {
                "id": i,
                "name": None,
                "rgb": f"{-i}/{-i}/{-i}",
                "temperature": None,
                "density": None,
                "porosity": None,
                "water_content": None,
                "is_anisotropic": None,
                "euler_angles": None
            } for i in range(nmats)
        ],
        "Seismic": {
            "Source": {
                "dt": 1e-12,
                "time_steps": 0,
                "x": 1.0,
                "y": 1.0,
                "z": 1.0,
                "xind": 0,
                "yind": 0,
                "zind": 0,
                "source_frequency": 1.0,
                "strike": 0,
                "dip": 0,
                "rake": 0,
                "azimuth": 0,
                "plunge": 0,
                "magnitude": 1.0,
                "source_wavelet": "gaus1",
                "source_type": "ac"
            },
            "Attenuation": [
                {
                    "id": i,
                    "gamma_x": 0.0,
                    "gamma_y": 0.0,
                    "gamma_z": 0.0,
                    "gamma_yz": 0.0,
                    "gamma_xz": 0.0,
                    "gamma_xy": 0.0,
                    "reference_frequency": 1.0
                } for i in range(nmats)
            ],
            "Stiffness_Coefficients": [
                {
                    "id": i,
                    "c11": 0.0,
                    "c12": 0.0,
                    "c13": 0.0,
                    "c14": 0.0,
                    "c15": 0.0,
                    "c16": 0.0,
                    "c22": 0.0,
                    "c23": 0.0,
                    "c24": 0.0,
                    "c25": 0.0,
                    "c26": 0.0,
                    "c33": 0.0,
                    "c34": 0.0,
                    "c35": 0.0,
                    "c36": 0.0,
                    "c44": 0.0,
                    "c45": 0.0,
                    "c46": 0.0,
                    "c55": 0.0,
                    "c56": 0.0,
                    "c66": 0.0,
                    "rho": 0.0
                } for i in range(nmats)
            ]
        },
        "Electromagnetic": {
            "Source": {
                "dt": 1e-12,
                "time_steps": 0,
                "x": 1.0,
                "y": 1.0,
                "z": 1.0,
                "xind": 0,
                "yind": 0,
                "zind": 0,
                "source_frequency": 1.0,
                "azimuth": 0,
                "plunge": 0,
                "amplitude": 1.0,
                "source_wavelet": "gaus1",
                "source_type": "ps"
            },
            "Permittivity_Coefficients": [
                {
                    "id": i,
                    "e11": 0.0,
                    "e12": 0.0,
                    "e13": 0.0,
                    "e22": 0.0,
                    "e23": 0.0,
                    "e33": 0.0
                } for i in range(nmats)
            ],
            "Conductivity_Coefficients": [
                {
                    "id": i,
                    "s11": 0.0,
                    "s12": 0.0,
                    "s13": 0.0,
                    "s22": 0.0,
                    "s23": 0.0,
                    "s33": 0.0
                } for i in range(nmats)
            ],
            "Electrokinetic_Coefficients": [
                {
                    "id": i,
                    "l11": 0.0,
                    "l12": 0.0,
                    "l13": 0.0,
                    "l22": 0.0,
                    "l23": 0.0,
                    "l33": 0.0
                } for i in range(nmats)
            ]
        }
    }

    if solver == 'imex':
        template["Seismic"].update(imex_blocks(nmats))
    
    # Apply updates from **kwargs
    for kwarg_key, value in kwargs.items():
        path = parse_kwargs_to_path(kwarg_key)
        set_value_in_dict(template, path, value)
    
    return template

# ------------------------------------------------------------------------------
def parse_kwargs_to_path(kwarg_key):
    """
    Converts a kwarg like 'Domain_nx' or 'Electromagnetic.Conductivity.s11' into 'Domain.nx' 
    to handle nested dictionary paths.
    
    It also handles array indexing by converting 'Electromagnetic_0_Conductivity_0_s11' into 
    'Electromagnetic[0].Conductivity[0].s11'.
    """
    if '.' in kwarg_key:
        # If dot notation is used, return it as is
        return kwarg_key
    
    # Handle underscore notation by converting it to dot notation with array indexing
    keys = kwarg_key.split('_')
    path = []
    for key in keys:
        if key.isdigit():
            path[-1] = f'{path[-1]}[{key}]'  # Handles array index conversion
        else:
            path.append(key)
    return '.'.join(path)

# ------------------------------------------------------------------------------
# Helper function to set a value in a nested dictionary using dot notation
def set_value_in_dict(data, path, value):
    """
    Set a value in a nested dictionary using a dotted path.

    List indices can be specified with bracket notation, for example
    ``"Materials[0].rgb"``.

    :param data: Dictionary to update in place.
    :type data: dict
    :param path: Dotted path to the target field.
    :type path: str
    :param value: New value to assign.
    :return: None
    :rtype: None
    """
    keys = path.split('.')
    d = data
    for key in keys[:-1]:
        # Handle list indices if they appear in the path
        if '[' in key and ']' in key:
            key, idx = key.split('[')
            idx = int(idx[:-1])  # Extract index and cast to integer
            d = d[key][idx]
        else:
            d = d[key]
    # Final key to set the value
    if '[' in keys[-1] and ']' in keys[-1]:
        key, idx = keys[-1].split('[')
        idx = int(idx[:-1])
        d[key][idx] = value
    else:
        d[keys[-1]] = value

# ------------------------------------------------------------------------------
def set_value_by_id(data, section, id_value, field, value):
    """
    Sets a value in a list of dictionaries where the dictionary has a specific `id`.
    
    Parameters:
    - data (dict): The dictionary to update.
    - section (str): The top-level section to look for the id (e.g., 'Materials' or 'Seismic').
    - id_value (int): The id to look for.
    - field (str): The field to update (e.g., 'rgb' or 'Attenuation.gamma_x').
    - value: The value to set.
    """
    # Find the dictionary in the section where 'id' matches id_value
    for item in data[section]:
        if item['id'] == id_value:
            # Split the field if it's a nested field (like 'Attenuation.gamma_x')
            keys = field.split('.')
            d = item
            for key in keys[:-1]:
                d = d[key]
            d[keys[-1]] = value
            break

# ------------------------------------------------------------------------------
def update_json(template, updates):
    """
    Apply field updates to a generated project template.

    Update keys may use dotted paths, underscore-separated paths, or tuple
    paths that identify a section, material/model id, and field name.

    :param template: Project-template dictionary to update in place.
    :type template: dict
    :param updates: Mapping from update paths to replacement values.
    :type updates: dict
    :return: Updated project-template dictionary.
    :rtype: dict

    .. code-block:: python

       updates = {
           ("Materials", 0, "rgb"): "255/0/0",
           "Domain.nx": 800,
           "Electromagnetic_0_Conductivity_0_s11": 0.002,
       }
       updated_template = update_json(template, updates)
    """
    for key, value in updates.items():
        if isinstance(key, tuple):
            # If it's a tuple, determine the structure of the tuple and handle it accordingly
            if len(key) == 2:
                path = '.'.join(key)
                set_value_in_dict(template, path, value)
            elif len(key) == 3:
                # Case 1: (section, id, field) e.g. ("Materials", 0, "rgb")
                section, id_value, field = key
                set_value_by_id(template, section, id_value, field, value)
            elif len(key) == 4:
                # Case 2: (section, field, id_position, value) where id_position is dynamic
                section, field, id_value, sub_field = key
                set_value_by_id(template, section, id_value, f"{field}.{sub_field}", value)
            else:
                raise ValueError(f"Unsupported tuple format: {key}")
        else:
            # If it's not a tuple, it's a regular dot or underscore notation update
            path = parse_kwargs_to_path(key)
            set_value_in_dict(template, path, value)
    
    print("JSON file updated with the provided values.")
    return template

# ------------------------ Some Necessary Definitions -------------------------
def image2int(imfilename: str) -> Tuple[np.ndarray, np.ndarray]:
    """
    Converts an image file to a 2D array of integer values representing unique
    RGB combinations and returns the unique RGB values.

    :param imfilename: The path to the image file.
    :type imfilename: str
    :return: A tuple containing the 2D array of integer values and the array of unique RGB values.
    :rtype: Tuple[np.ndarray, np.ndarray]
    """
    # read the image
    img = mpimg.imread(imfilename)
    # Convert RGB to a single value
    rgb_int = np.array(65536*img[:,:,0] +  255*img[:,:,1] + img[:,:,2])
    # Get the unique values of the image
    rgb_uni = np.unique(rgb_int)
    # We want the unique rgb values too
    rgb = np.zeros( [len(rgb_uni), 3] )
    # reshape the image. We know it's three channels
    img_vect = np.zeros( [np.prod(rgb_int.shape), 3] )
    img_vect[:,0] = np.reshape(img[:, :, 0], np.prod(np.shape(img[:, :, 0]) ) )
    img_vect[:,1] =	np.reshape(img[:, :, 1], np.prod(np.shape(img[:, :, 1]) ) )
    img_vect[:,2] =	np.reshape(img[:, :, 2], np.prod(np.shape(img[:, :, 2]) ) )
    
    for ind in range(0, len(rgb_uni) ):
        rgb_ind = np.reshape(rgb_int == rgb_uni[ind], [np.prod(rgb_int.shape)])
        rgb[ind,:] = (img_vect[rgb_ind,:])[0,:]
        rgb_int[ rgb_int == rgb_uni[ind] ] = ind
    
    if np.max(rgb) <= 1.0:
        rgb = rgb * 255
        rgb = rgb.astype(int)
    
    rgb_int = rgb_int.astype(int)
    f = FortranFile('geometry.dat', 'w')
    f.write_record(rgb_int)
    f.close()
    
    return( rgb_int, rgb)

# ------------------------------------------------------------------------------
def readwrite_json(jsonfile: str, data: dict = None):
    """
    
    """
    if data:
        with open(jsonfile, 'w') as file:
            class NumpyEncoder(json.JSONEncoder):
                def default(self, obj):
                    if isinstance(obj, np.integer):
                        return int(obj)
                    if isinstance(obj, np.floating):
                        return float(obj)
                    if isinstance(obj, np.ndarray):
                        return obj.tolist()
                    return super(NumpyEncoder, self).default(obj)
            
            json.dump(data, file, indent=4, cls=NumpyEncoder)
    else:
        with open(jsonfile, 'r') as file:
            data = json.load(file)
        return(data)
    
    file.close()

# ------------------------------------------------------------------------------
def svg2materials(svg_filename: str) -> Tuple[List[str], Dict[str, str]]:
    """
    Parses the SVG file as text/XML, extracting unique hex RGB fill values robustly.
     Handles inline styles, presentation attributes, and document class stylesheets.
    """
    tree = ET.parse(svg_filename)
    root = tree.getroot()
    namespaces = {'svg': 'http://www.w3.org/2000/svg'}
    
    # 1. First, parse any global CSS classes defined in the header stylesheet
    class_colors = {}
    for style_elem in root.findall('.//svg:style', namespaces):
        if style_elem.text:
            # Find definitions like .cls-1{fill:#ff0000}
            matches = re.findall(r'\.([a-zA-Z0-9_-]+)\s*\{\s*[^}]*fill:\s*(#[0-9a-fA-F]{3,6})', style_elem.text)
            for cls_name, color in matches:
                class_colors[cls_name] = color.lower()

    unique_colors = set()
    
    # 2. Iterate over all path vector elements across all layers
    for path in root.findall('.//svg:path', namespaces):
        # Check A: Direct inline style string style="fill:#ff0000;"
        style_str = path.get('style', '')
        fill_match = re.search(r'fill:\s*(#[0-9a-fA-F]{3,6})', style_str)
        
        if fill_match:
            unique_colors.add(fill_match.group(1).lower())
            continue
            
        # Check B: Direct fallback attribute fill="#ff0000"
        fill_attr = path.get('fill')
        if fill_attr and fill_attr.startswith('#'):
            unique_colors.add(fill_attr.lower())
            continue

        # Check C: Class-based stylesheet link class="cls-1"
        class_attr = path.get('class')
        if class_attr in class_colors:
            unique_colors.add(class_colors[class_attr])
            continue
                
    unique_colors_list = sorted(list(unique_colors))
    
    # Build mapping translation matching SeidarT notation rules
    rgb_mapping = {}
    for color in unique_colors_list:
        rgb_mapping[color] = hex_to_rgb_string(color)
        
    print(f"Vector parser located {len(unique_colors_list)} unique material layers: {unique_colors_list}")
    return unique_colors_list, rgb_mapping

# ------------------------------------------------------------------------------
def build_svg(image_file: str, outputjson: str, solver: str=DEFAULT_SOLVER) -> None:
    """
    Generates a project file (.json) based on an input SVG file instead of a PNG.
    The domain structure is driven by explicit mathematical vector definitions.
    """
    # Extract unique vector layers by their unique RGB definitions
    unique_hex_colors, rgb_mapping = svg2materials(image_file)
    nmats = len(unique_hex_colors)
    
    # Base initialization
    template = generate_template(nmats, solver=solver)
    
    # Map physical parameters matching your key tuple design rules
    updates = {}
    for i, hex_color in enumerate(unique_hex_colors):
        updates[("Materials", i, "rgb")] = rgb_mapping[hex_color]
        updates[("Materials", i, "name")] = f"Layer_{hex_color.replace('#','')}"
    
    updates[("Domain", "image_file")] = image_file
    
    # Note: Vector documents do not contain integer pixel grids (nx, nz).
    # These fields are left as placeholders for the subsequent mesh initialization.
    updates[("Domain", "nx")] = "MESH_DEFINED"
    updates[("Domain", "nz")] = "MESH_DEFINED"
    
    updated_template = update_json(template, updates)
    
    class NumpyEncoder(json.JSONEncoder):
        def default(self, obj):
            if isinstance(obj, np.integer): return int(obj)
            if isinstance(obj, np.floating): return float(obj)
            if isinstance(obj, np.ndarray): return obj.tolist()
            return super(NumpyEncoder, self).default(obj)

    with open(outputjson, 'w') as f:
        json.dump(updated_template, f, indent=4, cls=NumpyEncoder)
        
    print(f"Project template successfully compiled using SVG vector parameters: {outputjson}")

# ------------------------------------------------------------------------------
def hex_to_rgb_string(hex_str: str) -> str:
    """Converts a #RRGGBB hex string into a 'R/G/B' string format for SeidarT."""
    hex_str = hex_str.lstrip('#')
    # If shorthand hex like #fff, convert to standard #ffffff
    if len(hex_str) == 3:
        hex_str = ''.join([c*2 for c in hex_str])
    r = int(hex_str[0:2], 16)
    g = int(hex_str[2:4], 16)
    b = int(hex_str[4:6], 16)
    return f"{r}/{g}/{b}"

# ------------------------------------------------------------------------------
def prjbuild(
        image_file: str=None,
        svg_file: str=None, 
        outputjson: str=None,
        solver=args.solver,
    ) -> None:
    """
    Generates a project file (.json) based on an input image file. This file
    contains domain parameters, material parameters, attenuation parameters,
    seismic parameters, and electromagnetic parameters derived from the image.

    :param image_file: The path to the input image file.
    :param outputjson: The path where the project file is to be saved.
    :type image_file: str
    :type outputjson: str
    
    """
    if image_file:
        # ----- Read the image file
        im, rgb = image2int(image_file)
        im = im.transpose()
        material_id = np.unique(im)
        
        nx, nz = im.shape
        nmats = len(material_id)
        template = generate_template(nmats, Domain_nx = nx, Domain_nz = nz, solver=solver)
            
            # -------------------------------------------------------------------------
        updates = {}
        for i in range(nmats):
            updates[("Materials", material_id[i], "rgb")] = '/'.join(rgb[i].astype(str))
        
        updates[("Domain","image_file")] = image_file
        updated_template = update_json(template, updates)
        # Save the generated template JSON file
        with open(outputjson, 'w') as f:
            json.dump(updated_template, f, indent=4)
        
    elif svg_file:
        updated_template = build_svg(svg_file, outputjson, solver=solver)
    else:
        raise ValueError("Either an image file or an SVG file must be provided.")
    # -------------------------------------------------------------------------
    

def buildwizard(jsonfile):
    """
    Placeholder for an interactive project-file build workflow.

    :param jsonfile: Path to the project JSON file to create or modify.
    :type jsonfile: str
    :return: None
    :rtype: None
    """
    pass 

def main():
    """
    Command-line entry point for creating a SeidarT project file.

    The command parses an input image path and output project-file path, then
    calls :func:`prjbuild`.
    """
    # -------------------------- Command Line Arguments ------------------------
    parser = argparse.ArgumentParser(description="""The SeidarT software 
        requires a .PNG image that is used to construct the model domain for 
        seismic and electromagnetic wave propagation. Given the image file, a 
        project file will be constructed which contains all the necessary 
        parameters to be read in to the finite differences time domain modeling 
        schemes.""" )
    
    parser.add_argument(
        '-i','--imagefile', 
        nargs=1, type=str, required = False,
        help='the full file path for the PNG image', default=None
    )
    
    parser.add_argument(
        '-s', '--svgfile',
        nargs=1, type=str, required = False,
        help='the full file path for the SVG image (alternative to PNG)', default=None
    )
    
    parser.add_argument(
        '-o', '--outputjson',
        nargs=1, type=str, required = False, default = 'steven_bernsen_rules.json',
        help = """Name of output file path with extension .json and excluding
        the full path directory."""
    )

    g = parser.add_mutually_exclusive_group()
    g.add_argument('-m', '--solver', choices=SOLVERS,
                help='numerical solver (default: pseudospectral)')
    g.add_argument('--sgfdtd', dest='solver', action='store_const', const='sgfdtd',
                help='staggered-grid CPML FDTD')
    g.add_argument('--imex', dest='solver', action='store_const', const='imex',
                help='Biot poroelastic IMEX pseudospectral (adds tortuosity, drag, poroelastic blocks)')
    parser.set_defaults(solver=DEFAULT_SOLVER)
    
    # Get the arguments
    args = parser.parse_args()
    image_file = ''.join(args.imagefile) if args.imagefile is not None else None
    svg_file = ''.join(args.svgfile) if args.svgfile is not None else None
    outputjson = ''.join(args.outputjson)
    prjbuild(image_file=image_file, svg_file=svg_file, outputjson=outputjson)
if __name__ == "__main__":
    main()
