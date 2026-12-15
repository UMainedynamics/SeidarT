import numpy as np
import pandas as pd
from typing import Union, Tuple
from numpy.typing import NDArray
from scipy.interpolate import interp1d

from __future__ import annotations

__all__ = [
    'vrh2',
    'vrh4',
    'pressure_array',
    'anisotropic_boolean',
    'get_seismic',
    'get_perm',
    'get_jca',
    'rho_water_correction',
    'isotropic_stiffness_tensor',
    'isotropic_permittivity_tensor',
    'porewater_correction',
    'moduli2stiffness',
    'astiffness2moduli',
    'voigt_to_full_tensor',
    'get_christoffel_matrix',
    'get_complex_refractive_index',    
    'anisotropy_parameters',
    'compute_volume_fractions',
    'bulk_modulus_water',
    'bulk_modulus_air',
    'moduli_rock',
    'moduli_sand_silt_clay',
    'snow_stiffness',
    'ice_stiffness_petrenko',
    'ice_stiffness_gagnon',
    'ice_permittivity',
    'ice_density',
    'tensor2velocities',
    'snow_permittivity',
    'snow_conductivity',
    'sand_silt_clay_permittivity_conductivity',
    'read_ang',
    'rotator',
    'rotator_euler',
    'fabric_tensor',
    'trend_plunge_to_rotation_matrix',
    'rotation_matrix_to_trend_plunge_orientation',
    'rotation_matrix_to_euler_angles',
    'bond',
    'highfreq_stability_conditions',
    'fujita_complex_permittivity',
    'scalar2tensor',
    'wolff_fujita_complex_permittivity',
    'ice_acidity_correction',
    'wolff_conductivity',
    "elastic_backus_average",
    "em_backus_average",
]

# Global constants
eps0 = 8.85418782e-12 # used for em only
mu0 = 4.0*np.pi*1.0e-7 # used for em only
c_light = 299792458
R_gas = 8.314462618 

"""
Seismic values can be found in: 
      Acoustics of Porous Media (1992), Bourbie, Coussy, and Zinszner
      
Permittivity values can be found in:
        Electrical Properties of Rocks and Minerals
    The following values are provided by:
        Seismic Velocities - https://pangea.stanford.edu/courses/gp262/Notes/8.SeismicVelocity.pdf
        Permeabilitues - http://www.geo.umass.edu/faculty/wclement/dielec.html
        Conductivities - Duba et al. (1977), Duba et al. (1978), Watanabe (1970), 
                    Mohammadi and Mohammadi (2016),
                    https://www.nrcs.usda.gov/INTERNET/FSE_DOCUMENTS/NRCS142P2_053280.PDF,
                    https://en.wikipedia.org/wiki/Electrical_resistivity_and_conductivity
    Values are: 
        Vp_min, Vp_max, Vs_min, Vs_max, Rel_Perm_min, Rel_Perm_max, Conductivity_min, Conductivity_max
    
    Permittivity is given as the relative permittivity and for most cases we 
    will assume that relative permeability is unity; however, if we include
    materials that are high in magnetite, hematite, etc. then we will need to
    accomodate for better permeability estimates.
    
    We are given a range of velocities of different materials found empirically. 
    For isotropic materials we can determine the Lame constants from the equations:
        Vp = sqrt( lambda + 2 mu  / rho ),
        Vs = sqrt( mu / rho ),
        c11 = c22 = c33 = lambda + 2 mu,
        c12 = c13 = c23 = lambda,
        c44 = c55 = c66 = mu
        
    Created by Steven Bernsen
"""

# =============================================================================
#                       Define material dictionaries
# =============================================================================
# When adding new materials use:
#   "name":np.array([Vp_min, Vp_max, Vs_min, Vs_max, Perm_min, Perm_max, Cond_min, Cond_max])

isotropic_materials = {
    "air":np.array([343, 343, 0.0, 0.0, 1.0, 1.0, 1.0e-16, 1.0e-15]),
    "ice1h":np.array([3400, 3800, 1700, 1900, 3.1, 3.22, 1.0e-7, 1.0e-6]),
    "snow":np.array([100, 2000, 50, 500, 1.0, 70, 1.0e-9, 1.0e-4]),
    "soil":np.array([300, 700, 100, 300, 3.9, 29.4, 1.0e-2, 1.0e-1]), # Permittivity estimates are best constructed with the snow_permittivity() function
    "water":np.array([1450, 1500, 0, 0, 80.36, 80.36, 5.5e-6, 5.0e-2]), # This can change drastically depending on the ions in solution
    "oil":np.array([1200, 1250, 0, 0, 2.07, 2.14, 5.7e-8, 2.1e-7]),
    "sand":np.array([400, 1200, 100, 500, 2.9, 4.7, 1.0e-3, 1.0e-3]), # perm porositiy dependence
    "silt":np.array([1500, 2000, 400, 600, 2.9, 105, 2.5e-4, 1.2e-3]), 
    "clay":np.array([1500, 2000, 400, 600, 2.9, 105, 2.5e-4, 1.2e-3]), 
    "granite":np.array([4500, 6000, 2500, 3300, 4.8, 18.9, 4.0e-5, 2.5e-4]),
    "gneiss":np.array([4400, 5200, 2700, 3200, 8.5, 8.5, 2.5e-4, 2.5e-3]),
    "basalt":np.array([5000, 6000, 2800, 3400, 12, 12, 1.0e-6, 1.0e-4]),
    "limestone":np.array([3500, 6000, 2000, 3300, 7.8, 8.5, 2.5e-4, 1.0e-3]),
    "anhydrite":np.array([4000, 5500, 2200, 3100, 5, 11.5, 1.0e-6, 1.0e-5]), # permittivity value from Gypsum
    "coal":np.array([2200, 2700, 1000, 1400, 5.6, 6.3, 1.0e-8, 1.0e-3]), # This has a water dependency
    "salt":np.array([4500, 5500, 2500, 3100, 5.6, 5.6, 1.0e-7, 1.0e2]) # This is dependent on ions and water content
}

# ==============================================================================
#                                   General
# ==============================================================================
# ------------------------------------------------------------------------------
def pressure_array(
        im: Union[list, np.ndarray], 
        temp: Union[list, np.ndarray], 
        rho: Union[list, np.ndarray], 
        dz: Union[list, np.ndarray], 
        porosity: Union[list, np.ndarray] = [0], 
        lwc: Union[list, np.ndarray] = [0]
    ) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Computes the hydrostatic pressure, temperature, and density at each grid 
    point based on material ID, accounting for porosity and water content. The
    output units of pressure are in Pascals. Gammon uses kbar to compute the 
    ice stiffness tensor. 

    :param im: An m-by-n array of integer values representing material IDs.
    :param temp: Temperatures at each grid point.
    :param rho: Densities at each grid point.
    :param dz: Vertical spacing between grid points.
    :param porosity: Porosities at each grid point, default is a list of zeros.
    :param lwc: Liquid water contents at each grid point, default is a list 
        of zeros.
    :type im: Union[list, np.ndarray]
    :type temp: Union[list, np.ndarray]
    :type rho: Union[list, np.ndarray]
    :type dz: Union[list, np.ndarray]
    :type porosity: Union[list, np.ndarray], optional
    :type lwc: Union[list, np.ndarray], optional
    :return: A tuple containing arrays for temperature, density, and hydrostatic
        pressure at each grid point.
    :rtype: Tuple[np.ndarray, np.ndarray, np.ndarray]
    """
    
    # First match the size of 
    k = np.unique(im)
    
    m, n = im.shape
    # allocate the pressure, temperature and density
    pressure = np.zeros([m, n])
    density = np.zeros([m, n])
    
    if not temp.shape == im.shape:
        temperature = np.zeros([m, n])
    for j in range(0,n):
        for i in range(0, m):
            temperature[i,j] = temp[ im[i,j] ]
            density[i,j],_,_ = porewater_correction(
                temperature[i,j], 
                rho[ im[i,j] ], 
                porosity[ im[i,j]], 
                lwc[ im[i,j]]
            )
            pressure[i,j] = np.mean(density[0:i,j]) * 9.80665 * i * dz
    
    return(temperature, density, pressure)

# -----------------------------------------------------------------------------
def anisotropic_boolean(
        im: Union[np.ndarray, list], 
        matbool: Union[np.ndarray, list], 
        angvect: Union[np.ndarray, list]
    ) -> Tuple[np.ndarray, np.ndarray]:
    """
    Determines if materials identified in an image are anisotropic and provides
    corresponding angular file names if applicable.

    :param im: An array representing material IDs in an image.
    :param matbool: Array indicating whether a material is anisotropic.
    :param angvect: Array of angular file names for anisotropic materials.
    :type im: Union[np.ndarray, list]
    :type matbool: Union[np.ndarray, list]
    :type angvect: Union[np.ndarray, list]
    :return: A tuple of two arrays; the first indicates anisotropy (boolean), 
        the second contains angular file names.
    :rtype: Tuple[np.ndarray, np.ndarray]
    """
    
    m,n = im.shape
    anisotropic = np.zeros([m,n], dtype = bool)
    afile = np.zeros([m,n], dtype = str)
    
    for i in range(0, m):
        for j in range(0,n):

            # The booolean in anisotropic could be true, True, TRUE     
            anisotropic[i,j] = (
                matbool[ im[i,j] ] == 'true' or \
                matbool[ im[i,j] ] == 'TRUE' or \
                matbool[ im[i,j] ] == 'True'
            )
            
            if anisotropic[i,j]:
                afile[i,j] = angvect[ im[i,j] ]
    
    return(anisotropic, afile)

# -----------------------------------------------------------------------------
def vrh2(
        permittivity: NDArray[np.floating],
        conductivity: NDArray[np.floating],
        eulerangles: NDArray[np.floating],
    ) -> Tuple[NDArray[np.floating], NDArray[np.floating]]:
    """
    Compute Voigt-Reuss-Hill averages for 2nd-order permittivity and conductivity tensors.

    The function takes a single anisotropic permittivity and conductivity
    tensor and a set of crystal/element orientations given by Euler
    angles. For each orientation, tensors are rotated, Voigt and Reuss
    bounds are formed, and their Hill (arithmetic) average is returned
    for both permittivity and conductivity.

    :param permittivity: Base permittivity tensor of shape ``(3, 3)`` in
                         the material coordinate system.
    :type permittivity: numpy.typing.NDArray[numpy.floating]
    :param conductivity: Base conductivity tensor of shape ``(3, 3)`` in
                         the material coordinate system.
    :type conductivity: numpy.typing.NDArray[numpy.floating]
    :param eulerangles: Array of Euler angle triplets with shape
                        ``(P, 3)``, where ``P`` is the number of
                        orientations. Angles are interpreted according
                        to the convention used by :func:`rotator_euler`.
    :type eulerangles: numpy.typing.NDArray[numpy.floating]
    :returns: A tuple ``(eps_vrh, sigma_vrh)`` where:
              ``eps_vrh`` is the Voigt–Reuss–Hill averaged permittivity
              tensor of shape ``(3, 3)``, and
              ``sigma_vrh`` is the corresponding averaged conductivity
              tensor of shape ``(3, 3)``.
    :rtype: tuple
    :raises ValueError: If the input tensors are not 3x3 or if
                        ``eulerangles`` does not have shape ``(P, 3)``.
    
    .. note::
    
       Voigt averages are formed by rotating the tensors into the
       laboratory frame for each orientation and averaging directly.
       Reuss averages are formed by averaging the inverses (compliance
       tensors) in the rotated frames and then inverting the result.
       The Voigt–Reuss–Hill estimate is the arithmetic mean of these
       two bounds.
    
       The rotation matrices are obtained from :func:`rotator_euler`,
       which must be consistent with the Euler angle convention used to
       describe the orientations.
    
    .. code-block:: python
    
       # Example: VRH average over a set of orientations
       eps = np.eye(3) * 5.0
       sigma = np.eye(3) * 1e-3
       eulers = np.array([
           [0.0, 0.0, 0.0],
           [30.0, 45.0, 60.0],
       ])  # units must match rotator_euler
    
       eps_vrh, sigma_vrh = vrh2(eps, sigma, eulers)
    
    """
    if permittivity.shape != (3, 3) or conductivity.shape != (3, 3):
        raise ValueError("permittivity and conductivity must be 3x3 tensors")
    if eulerangles.ndim != 2 or eulerangles.shape[1] != 3:
        raise ValueError("eulerangles must have shape (P, 3)")
    
    p = len(eulerangles[:, 0])
    
    pvoigt = np.zeros((3, 3), dtype=float)
    cvoigt = np.zeros((3, 3), dtype=float)
    preuss = np.zeros((3, 3), dtype=float)
    creuss = np.zeros((3, 3), dtype=float)
    
    Sp = np.linalg.inv(permittivity)
    Sc = np.linalg.inv(conductivity)
    
    for k in range(p):
        R = rotator_euler(eulerangles[k, :])
        Ri = np.linalg.inv(R)
        
        pvoigt = pvoigt + R @ permittivity @ R.T
        cvoigt = cvoigt + R @ conductivity @ R.T
        preuss = preuss + Ri @ Sp @ Ri.T
        creuss = creuss + Ri @ Sc @ Ri.T
    
    pvoigt = pvoigt / p
    cvoigt = cvoigt / p
    preuss = preuss / p
    creuss = creuss / p
    preuss = np.linalg.inv(preuss)
    creuss = np.linalg.inv(creuss)
    
    # Calculate the Hill average
    permittivity_vrh = (pvoigt + preuss) / 2.0
    conductivity_vrh = (cvoigt + creuss) / 2.0
    
    return permittivity_vrh, conductivity_vrh

# -----------------------------------------------------------------------------
def vrh4(
        C: NDArray[np.floating],
        eulerangles: NDArray[np.floating],
    ) -> NDArray[np.floating]:
    """
    Compute Voigt–Reuss–Hill estimates for a 4th-order tensor in Voigt notation.
    
    The input stiffness tensor in 6x6 Voigt notation is averaged over a
    set of orientations given by Euler angles. For each orientation, the
    tensor is rotated, Voigt and Reuss bounds are formed, and their Hill
    (arithmetic) average is returned as an effective stiffness tensor.
    
    :param C: Stiffness tensor in 6x6 Voigt notation, with shape ``(6, 6)``.
    :type C: numpy.typing.NDArray[numpy.floating]
    :param eulerangles: Array of Euler angle triplets with shape
                        ``(M, 3)``, where ``M`` is the number of
                        orientations. Angles must follow the same
                        convention as used in :func:`rotator_euler`.
    :type eulerangles: numpy.typing.NDArray[numpy.floating]
    :returns: Voigt–Reuss–Hill averaged stiffness tensor in 6x6 Voigt
              notation with shape ``(6, 6)``.
    :rtype: numpy.typing.NDArray[numpy.floating]
    :raises ValueError: If ``C`` is not 6x6 or ``eulerangles`` does not
                        have shape ``(M, 3)``.
    
    .. note::
    
       Voigt averages are obtained by rotating the stiffness tensor
       into the laboratory frame for each orientation using the Bond
       transformation matrix :math:`M` and averaging the results.
       Reuss averages are obtained by averaging the rotated compliance
       tensors (inverses of stiffness) using the inverse Bond transform
       :math:`N`, and then inverting the result.
    
       The Hill estimate is defined as the arithmetic mean of the Voigt
       and Reuss bounds. The functions :func:`rotator_euler` and
       :func:`bond` must be consistent in their use of Euler angles and
       coordinate conventions.
    
    .. code-block:: python
    
       # Example: VRH averaging of a stiffness tensor over orientations
       C = np.eye(6) * 1e9  # simple isotropic-like placeholder
       eulers = np.array([
           [0.0, 0.0, 0.0],
           [30.0, 45.0, 60.0],
       ])  # units must match rotator_euler

       C_vrh = vrh4(C, eulers)
    
    """
    if C.shape != (6, 6):
        raise ValueError("C must be a 6x6 stiffness tensor in Voigt notation")
    if eulerangles.ndim != 2 or eulerangles.shape[1] != 3:
        raise ValueError("eulerangles must have shape (M, 3)")
    
    S = np.linalg.inv(C)
    m, n = eulerangles.shape
    cvoigt = np.zeros((6, 6), dtype=float)
    creuss = np.zeros((6, 6), dtype=float)
    for k in range(m):
        R = rotator_euler(eulerangles[k, :])
        M = bond(R)
        N = np.linalg.inv(M).T
        cvoigt = cvoigt + M @ C @ M.T
        creuss = creuss + N @ S @ N.T
    
    # Normalize the Voigt and Reuss estimates
    cvoigt /= m
    creuss /= m
    creuss = np.linalg.inv(creuss)
    
    # Calculate the Hill average
    hill = (cvoigt + creuss) / 2.0
    return hill

# -----------------------------------------------------------------------------
def read_ang(filepath: str) -> np.ndarray:
    """
    Reads Euler angles from a space delimited .ang file, typically associated 
    with EBSD (Electron Backscatter Diffraction) data. Synthetic data can be 
    built with the fabricsynth module.
    
    :param filepath: The path to the .ang file.
    :type filepath: str
    :return: An array of Euler angles extracted from the file.
    :rtype: np.ndarray
    
    Note:
        The .ang file is expected to contain columns for Euler angles in 
        radians, following Bunge's notation (z-x-z rotation), among other data 
        related to EBSD measurements.
    """
    
    # Load the file in as a data frame
    euler = pd.read_table(filepath, delimiter = " ").to_numpy()
    
    # take only the euler angles...for now
    if euler.shape[0] > 3 :
        euler = euler[:,0:3]
    
    # Unfortunately, the space delimiters are inconsistent :(
    # We know there are 10 columns and the rows shouldn't contain all NA's
    m, n = np.shape(euler)
    
    # reshape to M-by-1 vector
    euler = euler.reshape(m*n,1)
    
    # remvoe 'nan'
    euler = euler[~np.isnan(euler)]
    
    # reshape back to array
    euler = euler.reshape(m, int( len(euler)/m ) )
    
    # save ferris
    return(euler)

# -----------------------------------------------------------------------------
def rotator(angle: float, axis: str) -> NDArray[np.floating]:
    """
    Construct a 3x3 rotation matrix for a rotation about a coordinate axis.
    
    The rotation is performed in 3D about one of the Cartesian axes
    (``'x'``, ``'y'``, or ``'z'``) by the specified angle in radians.
    
    :param angle: Rotation angle in radians.
    :type angle: float
    :param axis: Axis of rotation; must be one of ``'x'``, ``'y'``, or ``'z'``.
    :type axis: str
    :returns: 3x3 rotation matrix corresponding to the requested axis and angle.
    :rtype: numpy.typing.NDArray[numpy.floating]
    :raises ValueError: If ``axis`` is not one of ``'x'``, ``'y'``, or ``'z'``.
    
    .. note::
    
       The rotation matrices are defined in the standard right-handed
       Cartesian coordinate system. Angles follow the right-hand rule:
       a positive angle corresponds to a counter-clockwise rotation when
       looking along the positive axis toward the origin.
    
    .. code-block:: python
    
       # Example: rotate a vector by 30 degrees about the z-axis
       v = np.array([1.0, 0.0, 0.0])
       R = rotator(np.deg2rad(30.0), axis="z")
       v_rot = R @ v
    
    """
    R = np.zeros((3, 3), dtype=float)
    if axis == "x":
        R[0, :] = [1.0, 0.0, 0.0]
        R[1, :] = [0.0, np.cos(angle), -np.sin(angle)]
        R[2, :] = [0.0, np.sin(angle), np.cos(angle)]
    elif axis == "y":
        R[0, :] = [np.cos(angle), 0.0, np.sin(angle)]
        R[1, :] = [0.0, 1.0, 0.0]
        R[2, :] = [-np.sin(angle), 0.0, np.cos(angle)]
    elif axis == "z":
        R[0, :] = [np.cos(angle), -np.sin(angle), 0.0]
        R[1, :] = [np.sin(angle), np.cos(angle), 0.0]
        R[2, :] = [0.0, 0.0, 1.0]
    else:
        raise ValueError("axis must be 'x', 'y', or 'z'.")
    
    return R

# ------------------------------------------------------------------------------
def rotator_euler(
        eul: NDArray[np.floating], rot: str = "zxz"
    ) -> NDArray[np.floating]:
    """
    Generate a 3x3 rotation matrix from Euler angles for a given rotation sequence.
    
    The three Euler angles are applied in the order specified by the
    rotation sequence string (e.g. ``"zxz"``, ``"zyx"``), using
    :func:`rotator` to build the individual axis rotations. The default
    sequence is ``"zxz"``.
    
    :param eul: Array containing the three Euler angles in radians, in
                the order implied by ``rot``.
    :type eul: numpy.typing.NDArray[numpy.floating]
    :param rot: Rotation sequence as a three-character string specifying
                the axes of rotation (e.g. ``"zxz"``, ``"xyx"``,
                ``"zyx"``). Default is ``"zxz"``.
    :type rot: str
    :returns: 3x3 rotation matrix derived from the Euler angles and
              rotation sequence.
    :rtype: numpy.typing.NDArray[numpy.floating]
    :raises ValueError: If ``rot`` does not contain exactly three axis
                        characters.
    
    .. note::
    
       The order of rotations and the active/passive convention must be
       consistent with how you interpret the Euler angles elsewhere in
       your code. The individual axis rotations are constructed using
       :func:`rotator`, and combined as ``R = R3 @ R2 @ R1`` where each
       ``Ri`` corresponds to one Euler angle and axis from ``rot``.
    
    .. code-block:: python
    
       # Example: build a zxz Euler rotation from three angles
       angles = np.array([0.1, 0.2, 0.3])  # radians
       R = rotator_euler(angles, rot="zxz")
    
    """
    if len(rot) != 3:
        raise ValueError(
            "Rotation sequence needs three axes specified, "
            f"for example 'zxz' or 'xyx'. You have specified '{rot}'."
        )
    
    # From the 3 Euler angles and rotation sequence, compute the rotation matrix
    D = rotator(eul[0], rot[0])
    C = rotator(eul[1], rot[1])
    B = rotator(eul[2], rot[2])
    
    R = B @ C @ D
    return R

# --------------------------------------------------------------------------
def trend_plunge_to_rotation_matrix(trend, plunge, orientation): 
    '''
    Compute the rotation matrix from a trend and plunge pair. 
    
    :param trend: The trend value in degrees 
    :type trend: float 
    :param plunge: The plunge value in degrees  
    :type plunge: float 
    :param orientation: The orientation/rotation angle around the axis of 
        the plunge.
    :type orientation: float
    
    :return: rotation_matrix
    :rtype: np.ndarray
    '''
    # Convert trend and plunge to radians
    trend_rad = np.radians(trend)
    plunge_rad = np.radians(plunge)
    orient_rad = np.radians(orientation)
    
    # Rotation matrix for trend (rotation around Z-axis)
    Rt = np.array([
        [np.cos(trend_rad), -np.sin(trend_rad), 0],
        [np.sin(trend_rad), np.cos(trend_rad), 0],
        [0, 0, 1]
    ])
    
    # Rotation matrix for plunge (rotation around X-axis)
    Rp = np.array([
        [1, 0, 0],
        [0, np.cos(plunge_rad), -np.sin(plunge_rad)],
        [0, np.sin(plunge_rad), np.cos(plunge_rad)]
    ])
    
    Ro = np.array([
        [np.cos(orient_rad), -np.sin(orient_rad), 0],
        [np.sin(orient_rad), np.cos(orient_rad), 0],
        [0, 0, 1]
    ])
    
    # Combined rotation matrix
    rotation_matrix = Rt @ Rp @ Ro
    return rotation_matrix

# --------------------------------------------------------------------------
def rotation_matrix_to_trend_plunge_orientation(
        R: NDArray[np.floating],
    ) -> Tuple[float, float, float]:
    """
    Convert a rotation matrix to trend, plunge, and orientation angles.
    
    This is the inverse of a trend–plunge–orientation based rotation
    construction. From a 3x3 rotation matrix, it recovers the trend and
    plunge of the transformed c-axis and the rotation (orientation)
    about that axis, all in radians.
    
    :param R: 3x3 rotation matrix.
    :type R: numpy.typing.NDArray[numpy.floating]
    :returns: A tuple ``(trend, plunge, orientation)`` where all angles
              are in radians. ``trend`` is the azimuth of the c-axis
              measured in the horizontal plane, ``plunge`` is the angle
              of the c-axis from horizontal (positive downward), and
              ``orientation`` is the rotation about the c-axis.
    :rtype: tuple[float, float, float]
    :raises ValueError: If ``R`` is not a 3x3 matrix or if numerical
                        issues prevent defining a unique orientation.
    
    .. note::
    
       The c-axis direction is obtained as the image of the local
       :math:`(0, 0, 1)` vector under ``R``. The trend and plunge are
       then computed from this direction. The orientation is determined
       by projecting the transformed local x-axis into the plane
       perpendicular to the c-axis and measuring its angle relative to
       the similarly projected global x-axis.
    
       The helper function :func:`rotation_matrix_to_euler_angles` is
       called internally, though its Euler angles are not used directly
       in the final trend–plunge–orientation values here.
    
    .. code-block:: python
    
       # Example: recover trend, plunge, orientation from a rotation
       R = rotator_euler(np.array([0.2, 0.3, 0.4]), rot="zxz")
       trend, plunge, orientation = rotation_matrix_to_trend_plunge_orientation(R)
    
    """
    R = np.asarray(R, dtype=float)
    if R.shape != (3, 3):
        raise ValueError("R must be a 3x3 rotation matrix")
    
    # 1) rotation matrix -> Bunge Euler angles (not used further here but kept for consistency)
    phi1, Phi, phi2 = rotation_matrix_to_euler_angles(R)
    
    # 2) c-axis: image of local (0, 0, 1)
    cx, cy, cz = R @ np.array([0.0, 0.0, 1.0])
    
    # 3) trend and plunge of c-axis
    plunge = np.arcsin(cz)          # radians
    trend = np.arctan2(cy, cx)      # radians
    
    # 4) orientation: rotation about c-axis
    #    Use the image of local x as "a-axis" and measure its angle around c.
    ax, ay, az = R @ np.array([1.0, 0.0, 0.0])
    
    c_vec = np.array([cx, cy, cz])
    a_vec = np.array([ax, ay, az])
    
    # Project a_vec into plane perpendicular to c_vec
    a_perp = a_vec - np.dot(a_vec, c_vec) * c_vec
    a_perp /= np.linalg.norm(a_perp)
    
    # Reference direction in that plane: projection of global x
    ref = np.array([1.0, 0.0, 0.0])
    ref_perp = ref - np.dot(ref, c_vec) * c_vec
    ref_perp /= np.linalg.norm(ref_perp)
    
    cos_o = np.clip(np.dot(ref_perp, a_perp), -1.0, 1.0)
    sin_o = np.dot(c_vec, np.cross(ref_perp, a_perp))
    orientation = np.arctan2(sin_o, cos_o)  # radians
    
    return trend, plunge, orientation

# --------------------------------------------------------------------------
def rotation_matrix_to_euler_angles(
        rotation_matrix: NDArray[np.floating],
    ) -> Tuple[float, float, float]:
    """
    Convert a 3x3 rotation matrix to Euler angles.
    
    The input orthogonal rotation matrix is converted to a set of
    three Euler angles (``phi1``, ``Phi``, ``phi2``) in radians,
    following the same convention used in the associated rotation
    routines.
    
    :param rotation_matrix: 3x3 orthogonal rotation matrix with
                            determinant 1.
    :type rotation_matrix: numpy.typing.NDArray[numpy.floating]
    :returns: A tuple ``(phi1, Phi, phi2)`` of Euler angles in radians.
    :rtype: tuple[float, float, float]
    :raises ValueError: If the input matrix is not 3x3 or is not a
                        valid rotation matrix (orthogonal with
                        determinant equal to 1).
    
    .. note::
    
       The matrix is first checked for orthogonality and unit
       determinant within numerical tolerance to ensure it represents
       a valid rotation. The angle extraction formula assumes a specific
       Euler-angle convention consistent with the rest of your
       rotation utilities.
    
    .. code-block:: python
    
       # Example: recover Euler angles from a rotation matrix
       R = rotator_euler(np.array([0.2, 0.3, 0.4]), rot="zxz")
       phi1, Phi, phi2 = rotation_matrix_to_euler_angles(R)
    
    """
    if rotation_matrix.shape != (3, 3):
        raise ValueError("Input matrix must be 3x3")
    
    # Ensure the matrix is a valid rotation matrix
    if not np.allclose(rotation_matrix @ rotation_matrix.T, np.eye(3)) or not np.isclose(
        np.linalg.det(rotation_matrix), 1
    ):
        raise ValueError("Input matrix is not a valid rotation matrix")
    
    # Extract the Euler angles
    Phi = np.arccos(rotation_matrix[2, 2])
    phi1 = np.arctan2(rotation_matrix[0, 2], -rotation_matrix[1, 2])
    phi2 = np.arctan2(rotation_matrix[2, 0], rotation_matrix[2, 1])
    
    return phi1, Phi, phi2


# -----------------------------------------------------------------------------
def bond(R: np.ndarray) -> np.ndarray:
    """
    Calculates the 6x6 Bond transformation matrix from a 3x3 rotation matrix, 
    useful for transforming stiffness or compliance matrices in crystallography 
    and materials science.
    
    :param R: The 3x3 rotation matrix.
    :type R: np.ndarray
    :return M: The 6x6 Bond transformation matrix.
    :rtype M: np.ndarray
    """
    
    # Initialize the 6x6 Bond matrix
    M = np.zeros([6,6])
    
    # Fill the Bond matrix according to the transformation rules
    M[0,:] = [ 
        R[0,0]**2, R[0,1]**2, R[0,2]**2, 
        2*R[0,1]*R[0,2], 2*R[0,2]*R[0,0], 2*R[0,0]*R[0,1] 
    ]
    M[1,:] = [ 
        R[1,0]**2, R[1,1]**2, R[1,2]**2, 
        2*R[1,1]*R[1,2], 2*R[1,2]*R[1,0], 2*R[1,0]*R[1,1] 
    ]
    M[2,:] = [ 
        R[2,0]**2, R[2,1]**2, R[2,2]**2, 
        2*R[2,1]*R[2,2], 2*R[2,2]*R[2,0], 2*R[2,0]*R[2,1] 
    ]
    M[3,:] = [ 
        R[1,0]*R[2,0], R[1,1]*R[2,1], R[1,2]*R[2,2], 
        R[1,1]*R[2,2] + R[1,2]*R[2,1], R[1,2]*R[2,0] + R[1,0]*R[2,2], R[1,0]*R[2,1] + R[1,1]*R[2,0] 
    ]
    M[4,:] = [ 
        R[2,0]*R[0,0], R[2,1]*R[0,1], R[2,2]*R[0,2], 
        R[2,1]*R[0,2] + R[2,2]*R[0,1], R[2,2]*R[0,0] + R[2,0]*R[0,2], R[2,0]*R[0,1] + R[2,1]*R[0,0] 
    ]
    M[5,:] = [ 
        R[0,0]*R[1,0], R[0,1]*R[1,1], R[0,2]*R[1,2], 
        R[0,1]*R[1,2] + R[0,2]*R[1,1], R[0,2]*R[1,0] + R[0,0]*R[1,2], R[0,0]*R[1,1] + R[0,1]*R[1,0] 
    ]
    
    return M

# ------------------------------------------------------------------------------
def highfreq_stability_conditions(T):
    """
    This is a check to make sure that no numerical instabilities or unreal wave 
    modes are generated. See Bécache (2003) and Komatitsch (2007) for more 
    details.
    
    :param T: This is either a 2nd order (3-by-3) or 4th order (6-by-6) tensor 
    :type T: np.ndarray
    :return: The stability condition values 
    :rtype: tuple
    """
    cond1 = (( T[0,1] + T[2,2] )**2 - T[0,0] * (T[1,1] - T[2,2] )) * \
        (( T[0,1]+T[2,2] )**2 + T[2,2]*(T[1,1] - T[2,2] ))
    cond2 = ( T[0,1] + 2 * T[2,2] )**2 - T[0,0]*T[1,1]
    cond3 = ( T[0,1] + T[2,2] )**2 - T[0,0]*T[2,2] - T[2,2]**2
    
    if cond1 > 0:
        print('Failed to pass high frequency stability condition 1.')
    if cond2 > 0:
        print('Failed to pass high frequency stability condition 2.')
    if cond3 > 0:
        print('Failed to pass high frequency stability condition 3.')
    
    return cond1, cond2, cond3 

# -----------------------------------------------------------------------------
def tensor2velocities(
        T: Union[NDArray[np.floating], pd.DataFrame],
        rho: float = 910.0,
        seismic: bool = True,
    ):
    """
    Compute characteristic velocities from elastic or dielectric tensors.
    
    The input can be a Voigt-form tensor for seismic stiffness (6 or 21
    components), a full matrix, or a DataFrame with named components.
    Depending on ``seismic``, the function returns either seismic
    velocities (``vpv, vph, vsv, vsh``) or EM phase velocities
    (``vx, vy, vz``).
    
    :param T: Tensor representation. Accepted forms include a 1D array of
              length 6, a 1D array of length 21, a 3x3 or 6x6 full NumPy
              array, or a :class:`pandas.DataFrame` with appropriate column
              names such as ``'e11'``, ``'e22'``, and ``'e33'`` for EM data or
              ``'c11'``, ``'c12'``, ``'c33'``, ``'c44'``, and ``'rho'`` for
              seismic data.
    :type T: numpy.typing.NDArray[numpy.floating] or pandas.DataFrame
    :param rho: Density in kg/m^3 used for seismic velocity calculation.
                Ignored when a DataFrame with its own ``'rho'`` column
                is provided. Default is ``910.0``.
    :type rho: float
    :param seismic: If ``True``, interpret ``T`` as a stiffness tensor
                    and return seismic velocities. If ``False``,
                    interpret ``T`` as a dielectric tensor and return EM
                    phase velocities.
    :type seismic: bool
    :returns: If ``seismic`` is ``True``, returns a tuple
              ``(vpv, vph, vsv, vsh)`` (all in m/s). If ``seismic`` is
              ``False``, returns a tuple ``(vx, vy, vz)`` of EM phase
              velocities (m/s) along the principal axes.
    :rtype: tuple[float, float, float, float] or tuple[float, float, float]
    :raises ValueError: If ``T`` has an unsupported shape or required
                        fields are missing from the DataFrame.
    
    .. note::
    
       For 1D NumPy arrays, upper-triangular Voigt-style representations
       are expanded into full symmetric tensors before velocities are
       computed. For seismic tensors, the standard relationships
       :math:`v = \\sqrt{C / \\rho}` are used for the relevant stiffness
       components. For dielectric tensors, the phase velocities are
       computed from the principal permittivities using
       :math:`v = c_0 \\sqrt{1 / \\varepsilon}`.
    
       When a :class:`pandas.DataFrame` is provided, field names such as
       ``'e11'``, ``'e22'``, ``'e33'`` (EM) or ``'c11'``, ``'c12'``,
       ``'c33'``, ``'c44'``, and ``'rho'`` (seismic) are expected.
    
    .. code-block:: python
    
       # Example (seismic): velocities from a Voigt stiffness vector
       T_voigt = np.array([
           c11, c12, c13, c22, c23, c33,
           c44, c45, c46, c55, c56,
           c66, c14, c15, c16, c24, c25, c26, c34, c35, c36
       ])  # length 21
       vpv, vph, vsv, vsh = tensor2velocities(T_voigt, rho=2000.0, seismic=True)
    
       # Example (EM): velocities from diagonal permittivity entries
       eps_vec = np.array([eps_xx, eps_yy, eps_zz, 0.0, 0.0, 0.0])
       vx, vy, vz = tensor2velocities(eps_vec, seismic=False)
    
    """
    # 6-component 2nd-order tensor
    if T.shape == (6,):
        if isinstance(T, pd.DataFrame):
            vx = c_light * np.sqrt(1.0 / T["e11"])
            vy = c_light * np.sqrt(1.0 / T["e22"])
            vz = c_light * np.sqrt(1.0 / T["e33"])
            return vx, vy, vz
        else:
            temp = np.zeros((3, 3), dtype=float)
            temp[0, :] = T[0:3]
            temp[1, 1:] = T[3:5]
            temp[2, 2] = T[5]
            T = np.triu(temp).T + np.triu(temp, 1)
    
    # 21- or 22-component 4th-order tensor in Voigt notation
    if T.shape == (21,) or T.shape == (22,):
        temp = np.zeros((6, 6), dtype=float)
        if isinstance(T, pd.DataFrame):
            rho = T["rho"]
            vpv = np.sqrt(T["c33"] / rho)
            vph = np.sqrt(T["c11"] / rho)
            vsv = np.sqrt(T["c44"] / rho)
            vsh = np.sqrt((T["c11"] - T["c12"]) / (2.0 * rho))
            return vpv, vph, vsv, vsh
        else:
            temp[0, :] = T[0:6]
            temp[1, 1:] = T[6:11]
            temp[2, 2:] = T[11:15]
            temp[3, 3:] = T[15:18]
            temp[4, 4:] = T[18:20]
            temp[5, 5] = T[20]
            T = np.triu(temp).T + np.triu(temp, 1)
    
    # At this point, T is expected to be a full 3x3 or 6x6 array
    if seismic:
        # Seismic velocities from stiffness tensor
        vpv = np.sqrt(T[2, 2] / rho)
        vph = np.sqrt(T[0, 0] / rho)
        vsv = np.sqrt(T[3, 3] / rho)
        vsh = np.sqrt((T[0, 0] - T[0, 1]) / (2.0 * rho))
        return vpv, vph, vsv, vsh
    else:
        # EM phase velocities from permittivity tensor
        vx = c_light * np.sqrt(1.0 / T[0, 0])
        vy = c_light * np.sqrt(1.0 / T[1, 1])
        vz = c_light * np.sqrt(1.0 / T[2, 2])
        return vx, vy, vz

# -----------------------------------------------------------------------------
def voigt_to_full_tensor(C_voigt: NDArray[np.floating]) -> NDArray[np.floating]:
    """
    Convert a 6x6 stiffness matrix in Voigt notation to a 3x3x3x3 tensor.
    
    The input stiffness matrix in 6x6 Voigt notation is expanded into the
    full 4th-order stiffness tensor :math:`C_{ijkl}` using the standard
    Voigt index mapping and appropriate normalization factors for shear
    components.
    
    :param C_voigt: Stiffness matrix in Voigt notation with shape
                    ``(6, 6)``.
    :type C_voigt: numpy.typing.NDArray[numpy.floating]
    :returns: Full stiffness tensor with shape ``(3, 3, 3, 3)``.
    :rtype: numpy.typing.NDArray[numpy.floating]
    :raises ValueError: If ``C_voigt`` is not a 6x6 array.
    
    .. note::
    
       The mapping from index pairs :math:`(i, j)` to Voigt indices
       :math:`I` follows the standard convention:
       ``(0,0)->0``, ``(1,1)->1``, ``(2,2)->2``, ``(1,2)->3``,
       ``(0,2)->4``, ``(0,1)->5`` (with symmetric pairs treated
       identically). Shear components include a factor of
       :math:`1/\\sqrt{2}` to ensure consistent energy normalization.
    
    .. code-block:: python
    
       # Example: convert an isotropic stiffness matrix to full tensor
       C_voigt = np.zeros((6, 6))
       C_voigt[0, 0] = C_voigt[1, 1] = C_voigt[2, 2] = 10.0
       C_voigt[3, 3] = C_voigt[4, 4] = C_voigt[5, 5] = 5.0
    
       C_full = voigt_to_full_tensor(C_voigt)
    
    """
    C_voigt = np.asarray(C_voigt, dtype=float)
    if C_voigt.shape != (6, 6):
        raise ValueError("C_voigt must be a 6x6 stiffness matrix in Voigt notation")
    
    # Initialize full tensor with zeros
    C_full = np.zeros((3, 3, 3, 3), dtype=float)
    
    # Mapping from sorted index pairs to Voigt index
    voigt_map = {
        (0, 0): 0,
        (1, 1): 1,
        (2, 2): 2,
        (1, 2): 3,
        (0, 2): 4,
        (0, 1): 5,
    }
    
    # Conversion factor: 1 if i == j, else 1/sqrt(2)
    def factor(i: int, j: int) -> float:
        return 1.0 if i == j else 1.0 / np.sqrt(2.0)
    
    # Loop over all tensor indices
    for i in range(3):
        for j in range(3):
            I = voigt_map[tuple(sorted((i, j)))]
            for k in range(3):
                for l in range(3):
                    J = voigt_map[tuple(sorted((k, l)))]
                    C_full[i, j, k, l] = factor(i, j) * factor(k, l) * C_voigt[I, J]
    
    return C_full

# -----------------------------------------------------------------------------
def voigt_to_mandel(C_voigt) -> NDArray[np.floating]:
    """
    Convert a 6x6 fourth-order tensor from Voigt to Mandel notation.
    
    The Voigt representation is rescaled so that shear components are
    weighted by :math:`\\sqrt{2}`, yielding the Mandel form, which is
    often more convenient for inner products and energy norms.
    
    :param C_voigt: 6x6 tensor in Voigt notation.
    :type C_voigt: array_like
    :returns: 6x6 tensor in Mandel notation.
    :rtype: numpy.typing.NDArray[numpy.floating]
    :raises ValueError: If ``C_voigt`` is not a 6x6 array.
    
    .. note::
    
       The Mandel tensor :math:`C^{M}` is related to the Voigt tensor
       :math:`C^{V}` via a similarity transform
       :math:`C^{M} = S C^{V} S`, where
       :math:`S = \\mathrm{diag}(1, 1, 1, \\sqrt{2}, \\sqrt{2}, \\sqrt{2})`.
       This preserves tensor norms and inner products in the 6D space.
    
    .. code-block:: python
    
       # Example: convert a Voigt stiffness matrix to Mandel notation
       C_voigt = np.eye(6)
       C_mandel = voigt_to_mandel(C_voigt)
    
    """
    C_voigt = np.asarray(C_voigt, dtype=float)
    if C_voigt.shape != (6, 6):
        raise ValueError("C_voigt must be a 6x6 tensor in Voigt notation")
    
    # Scaling vector: [1, 1, 1, sqrt(2), sqrt(2), sqrt(2)]
    s = np.ones(6, dtype=float)
    s[3:] = np.sqrt(2.0)
    
    # Similarity transform: C_M = S * C_V * S, with S = diag(s)
    C_mandel = C_voigt * s[:, None] * s[None, :]
    
    return C_mandel

# -----------------------------------------------------------------------------
def get_christoffel_matrix(
        coefficients: pd.Series,
        f0: float,
        direction: Union[str, NDArray[np.floating]],
    ):
    """
    Build the Christoffel matrix and wave velocities for a given propagation direction.
    
    The stiffness coefficients and density from a single row (e.g., a
    :class:`pandas.Series`) are used to construct the 4th-order stiffness
    tensor. For a specified propagation direction, the Christoffel matrix
    is formed and its eigen-decomposition yields phase velocities and
    polarization vectors.
    
    :param coefficients: Material properties for a single medium, stored
                         as a Series with keys ``'rho'`` and ``'c11'``,
                         ``'c12'``, ..., ``'c66'``.
    :type coefficients: pandas.Series
    :param f0: Reference frequency in Hz (currently unused, reserved for
               future frequency-dependent extensions).
    :type f0: float
    :param direction: Propagation direction, either as a string key
                      (``'x'``, ``'y'``, ``'z'``, ``'xy'``, ``'xz'``,
                      ``'yz'``) or as a 3-element NumPy array specifying
                      the direction vector.
    :type direction: str or numpy.typing.NDArray[numpy.floating]
    :returns: A tuple ``(Gamma, eigenvalues, eigenvectors, velocities)``
              where:
              ``Gamma`` is the 3x3 Christoffel matrix,
              ``eigenvalues`` are its eigenvalues,
              ``eigenvectors`` are the corresponding eigenvectors, and
              ``velocities`` are the (sorted) phase velocities obtained
              as the square roots of the eigenvalues (with negative
              values clipped to zero).
    :rtype: tuple
    :raises ValueError: If ``direction`` is an invalid string key, if the
                        propagation vector is zero, or if required
                        stiffness/density fields are missing.
    :raises TypeError: If ``direction`` is neither a recognized string
                       nor a 3-element NumPy array.
    
    .. note::
    
       For string-valued directions, predefined unit vectors are used
       (e.g. ``'x'`` maps to :math:`[1, 0, 0]`, ``'xy'`` maps to
       :math:`[1, 1, 0]/\\sqrt{2}`). For array input, the vector is
       normalized to unit length before forming the Christoffel matrix.
    
       The stiffness matrix in Voigt notation is first assembled from
       the ``cij`` fields, converted to a 3x3x3x3 tensor by
       :func:`voigt_to_full_tensor`, and then contracted with the
       propagation direction to produce the Christoffel matrix.
    
    .. code-block:: python
    
       # Example: compute Christoffel matrix and velocities along x
       row = df.iloc[0]  # pandas Series with c11..c66 and rho
       Gamma, eigvals, eigvecs, velocities = get_christoffel_matrix(
           row,
           f0=10.0,
           direction="x",
       )
    
    """
    direction_map = {
        "x": np.array([1.0, 0.0, 0.0]),
        "y": np.array([0.0, 1.0, 0.0]),
        "z": np.array([0.0, 0.0, 1.0]),
        "xy": np.array([1.0, 1.0, 0.0]) / np.sqrt(2.0),
        "xz": np.array([1.0, 0.0, 1.0]) / np.sqrt(2.0),
        "yz": np.array([0.0, 1.0, 1.0]) / np.sqrt(2.0),
    }
    
    # Handle string input (predefined directions)
    if isinstance(direction, str):
        if direction not in direction_map:
            raise ValueError(
                f"Invalid direction: {direction}. Choose from {list(direction_map.keys())}."
            )
        n = direction_map[direction]
    
    # Handle unit vector input
    elif isinstance(direction, np.ndarray) and direction.shape == (3,):
        n = direction
    else:
        raise TypeError("Direction must be either a string ('x', 'y', ...) or a 3-element numpy array.")
    
    # Normalize direction vector
    if np.linalg.norm(n) == 0:
        raise ValueError("Propagation vector cannot be zero.")
    n = n / np.linalg.norm(n)
    
    rho = coefficients["rho"]
    
    # Extract stiffness coefficients from the specified row
    C = np.array(
        [
            [
                coefficients["c11"],
                coefficients["c12"],
                coefficients["c13"],
                coefficients["c14"],
                coefficients["c15"],
                coefficients["c16"],
            ],
            [
                coefficients["c12"],
                coefficients["c22"],
                coefficients["c23"],
                coefficients["c24"],
                coefficients["c25"],
                coefficients["c26"],
            ],
            [
                coefficients["c13"],
                coefficients["c23"],
                coefficients["c33"],
                coefficients["c34"],
                coefficients["c35"],
                coefficients["c36"],
            ],
            [
                coefficients["c14"],
                coefficients["c24"],
                coefficients["c34"],
                coefficients["c44"],
                coefficients["c45"],
                coefficients["c46"],
            ],
            [
                coefficients["c15"],
                coefficients["c25"],
                coefficients["c35"],
                coefficients["c45"],
                coefficients["c55"],
                coefficients["c56"],
            ],
            [
                coefficients["c16"],
                coefficients["c26"],
                coefficients["c36"],
                coefficients["c46"],
                coefficients["c56"],
                coefficients["c66"],
            ],
        ]
    )
    
    C_full = voigt_to_full_tensor(C)
    
    Gamma = np.zeros((3, 3), dtype=float)
    for i in range(3):
        for j in range(3):
            Gamma[i, j] = np.sum(C_full[i, :, j, :] * np.outer(n, n)) / rho
    
    eigenvalues, eigenvectors = np.linalg.eigh(Gamma)
    velocities = np.sqrt(np.clip(eigenvalues, a_min=0.0, a_max=None))
    velocities.sort()
    return Gamma, eigenvalues, eigenvectors, velocities

# -----------------------------------------------------------------------------
def get_complex_refractive_index(
        coefficients: pd.Series,
        f0: float,
        direction,
        mu: float = 4e-7 * np.pi,
    ):
    """
    Compute complex refractive indices for a given propagation direction.
    
    Relative permittivity and (absolute) conductivity tensors are taken
    from a coefficient row, combined into a complex permittivity, and
    projected onto the plane perpendicular to the propagation direction.
    The resulting 2x2 operator is diagonalized to obtain complex
    refractive indices for the two transverse modes.
    
    :param coefficients: Material properties for a single medium stored
                         as a Series with entries ``'e11'``, ``'e12'``,
                         ``'e13'``, ``'e22'``, ``'e23'``, ``'e33'`` for
                         relative permittivity and ``'s11'``, ``'s12'``,
                         ``'s13'``, ``'s22'``, ``'s23'``, ``'s33'`` for
                         conductivity.
    :type coefficients: pandas.Series
    :param f0: Reference frequency in Hz.
    :type f0: float
    :param direction: Propagation direction, either as a string key
                      (``'x'``, ``'y'``, ``'z'``, ``'xy'``, ``'xz'``,
                      ``'yz'``) or as a 3-element NumPy array specifying
                      the direction vector.
    :type direction: str or numpy.typing.NDArray[numpy.floating]
    :param mu: Magnetic permeability in H/m. Default is the vacuum
               permeability ``4e-7 * pi``. (Currently not used in the
               computation but included for completeness.)
    :type mu: float
    :returns: A tuple ``(lam, vecs, complex_index)`` where:
              ``lam`` is a 1D array of eigenvalues of the transverse
              operator,
              ``vecs`` is the corresponding 2x2 matrix of eigenvectors,
              and ``complex_index`` is a 1D array of complex refractive
              indices for the two transverse modes.
    :rtype: tuple
    :raises ValueError: If an invalid direction key is given, the
                        propagation vector is zero, or required fields
                        are missing.
    :raises TypeError: If ``direction`` is neither a recognized string
                       nor a 3-element NumPy array.
    
    .. note::
    
       The complex permittivity is formed as
       :math:`\\varepsilon_\\mathrm{eff} = \\varepsilon - i \\, \\sigma / (\\omega \\varepsilon_0)`
       using relative permittivity components and conductivity, where
       :math:`\\omega = 2\\pi f_0`. The operator is then projected onto
       the plane perpendicular to the propagation direction and
       diagonalized.
    
       Complex refractive indices are obtained as
       :math:`n = 1 / \\sqrt{\\lambda}` for each eigenvalue
       :math:`\\lambda`. Indices with non-positive real part are flipped
       to enforce a positive real component. Zero eigenvalues are mapped
       to ``NaN + 1j*NaN``.
    
    .. code-block:: python
    
       # Example: compute complex indices along x
       row = df.iloc[0]  # pandas Series with e.. and s.. fields
       lam, vecs, n_complex = get_complex_refractive_index(
           row,
           f0=10.0,
           direction="x",
       )
    
    """
    direction_map = {
        "x": np.array([1.0, 0.0, 0.0]),
        "y": np.array([0.0, 1.0, 0.0]),
        "z": np.array([0.0, 0.0, 1.0]),
        "xy": np.array([1.0, 1.0, 0.0]) / np.sqrt(2.0),
        "xz": np.array([1.0, 0.0, 1.0]) / np.sqrt(2.0),
        "yz": np.array([0.0, 1.0, 1.0]) / np.sqrt(2.0),
    }
    
    # Handle string input (predefined directions)
    if isinstance(direction, str):
        if direction not in direction_map:
            raise ValueError(
                f"Invalid direction: {direction}. Choose from {list(direction_map.keys())}."
            )
        n = direction_map[direction]
    
    # Handle unit vector input
    elif isinstance(direction, np.ndarray) and direction.shape == (3,):
        n = direction
    else:
        raise TypeError("Direction must be either a string ('x', 'y', ...) or a 3-element numpy array.")
    
    # Normalize direction vector
    if np.linalg.norm(n) == 0:
        raise ValueError("Propagation vector cannot be zero.")
    n = n / np.linalg.norm(n)
    
    # Extract permittivity values from the specified row (relative)
    epsilon = np.array(
        [
            [coefficients["e11"], coefficients["e12"], coefficients["e13"]],
            [coefficients["e12"], coefficients["e22"], coefficients["e23"]],
            [coefficients["e13"], coefficients["e23"], coefficients["e33"]],
        ],
        dtype=float,
    )
    
    # Extract conductivity values from the specified row
    sigma = np.array(
        [
            [coefficients["s11"], coefficients["s12"], coefficients["s13"]],
            [coefficients["s12"], coefficients["s22"], coefficients["s23"]],
            [coefficients["s13"], coefficients["s23"], coefficients["s33"]],
        ],
        dtype=float,
    )
    
    omega = 2.0 * np.pi * f0  # Angular frequency
    
    # complex permittivity
    epsilon_eff = epsilon - 1j * sigma / (omega * eps0)
    epsilon_eff_inv = np.linalg.inv(epsilon_eff)
    
    I = np.eye(3, dtype=float)
    P = I - np.outer(n, n)
    A = P @ epsilon_eff_inv @ P
    
    # Build orthonormal basis in plane perpendicular to n
    e1 = np.cross(n, [0.0, 0.0, 1.0])
    if np.linalg.norm(e1) < 1e-8:
        e1 = np.cross(n, [0.0, 1.0, 0.0])
    
    e1 = e1 / np.linalg.norm(e1)
    e2 = np.cross(n, e1)
    e2 = e2 / np.linalg.norm(e2)
    
    A_perp = np.array(
        [
            [e1 @ A @ e1, e1 @ A @ e2],
            [e2 @ A @ e1, e2 @ A @ e2],
        ],
        dtype=complex,
    )
    
    lam, vecs = np.linalg.eig(A_perp)
    
    complex_index = np.empty_like(lam, dtype=complex)
    for i, val in enumerate(lam):
        if val == 0.0:
            complex_index[i] = np.nan + 1j * np.nan
        else:
            index_i = 1.0 / np.sqrt(val)
            if index_i.real < 0:
                index_i = -index_i
            complex_index[i] = index_i
    
    return lam, vecs, complex_index

# -----------------------------------------------------------------------------
def anisotropy_parameters(tensor: NDArray[np.floating]) -> Tuple[float, float, float]:
    """
    Compute simple anisotropy measures from a symmetric 3x3 tensor.
    
    Eigenvalues of the input tensor are used to derive a ratio, absolute
    birefringence, and normalized spread as scalar measures of anisotropy.
    
    :param tensor: Symmetric 3x3 tensor (e.g., permittivity or stiffness
                   in a principal coordinate basis).
    :type tensor: numpy.typing.NDArray[numpy.floating]
    :returns: A tuple ``(ratio, birefringence, spread)`` where:
              ``ratio`` is ``max(eigvals) / min(eigvals)``,
              ``birefringence`` is ``max(eigvals) - min(eigvals)``, and
              ``spread`` is ``birefringence / mean(eigvals)``.
    :rtype: tuple[float, float, float]
    :raises ValueError: If ``tensor`` is not 3x3 or if its smallest
                        eigenvalue is effectively zero.
    
    .. note::
    
       These parameters provide a compact summary of anisotropy strength.
       A ratio close to 1 and small birefringence indicate near-isotropy,
       while larger values reflect stronger anisotropy.
    
    .. code-block:: python
    
       # Example: anisotropy of a diagonal tensor
       T = np.diag([1.0, 1.2, 1.5])
       ratio, biref, spread = anisotropy_parameters(T)
    
    """
    tensor = np.asarray(tensor, dtype=float)
    if tensor.shape != (3, 3):
        raise ValueError("tensor must be a 3x3 array")
    
    eigvals, eigvecs = np.linalg.eigh(tensor)
    if np.isclose(eigvals.min(), 0.0):
        raise ValueError("Smallest eigenvalue is too close to zero to form a stable ratio")
    
    ratio = eigvals.max() / eigvals.min()
    birefringence = eigvals.max() - eigvals.min()
    spread = birefringence / eigvals.mean()
    return ratio, birefringence, spread

# ==============================================================================
#                                   Seismic
# ==============================================================================
def moduli2stiffness(K: float, G: float) -> NDArray[np.floating]:
    """
    Construct an isotropic stiffness matrix in Voigt notation from bulk and shear moduli.
    
    Given the bulk modulus :math:`K` and shear modulus :math:`G`, this
    function returns the 6x6 stiffness matrix for an isotropic material
    in Voigt notation.
    
    :param K: Bulk modulus in consistent units (e.g., Pa).
    :type K: float
    :param G: Shear modulus in consistent units (e.g., Pa).
    :type G: float
    :returns: 6x6 stiffness matrix in Voigt notation.
    :rtype: numpy.typing.NDArray[numpy.floating]
    
    .. note::
    
       For isotropic media, the normal components satisfy
       :math:`C_{11} = C_{22} = C_{33} = K + 4G/3` and
       :math:`C_{12} = C_{13} = C_{23} = K - 2G/3`, while the shear
       components are :math:`C_{44} = C_{55} = C_{66} = G`. Off-diagonal
       shear terms are zero.
    
    .. code-block:: python
    
       # Example: build isotropic stiffness from K and G
       K, G = 20e9, 10e9
       C_iso = moduli2stiffness(K, G)

    """
    C = np.zeros((6, 6), dtype=float)
    C[(0, 1, 2), (0, 1, 2)] = K + 4.0 * G / 3.0
    C[(0, 0, 1, 1, 2, 2), (1, 2, 0, 2, 0, 1)] = K - 2.0 * G / 3.0
    C[(3, 4, 5), (3, 4, 5)] = G
    return C

# -----------------------------------------------------------------------------
def astiffness2moduli(
        C: NDArray[np.floating],
        transversely_isotropic: bool = True,
    ) -> Tuple[float, float, NDArray[np.floating]]:
    """
    Compute isotropic bulk and shear moduli from an anisotropic stiffness tensor.

    Hill (Voigt–Reuss) averages are used to derive effective isotropic bulk
    and shear moduli from a 6x6 anisotropic stiffness tensor. For
    transversely isotropic media, specialized approximate formulas are
    used; otherwise, general isotropic Voigt–Reuss expressions are
    applied.
    
    :param C: Anisotropic stiffness tensor in 6x6 Voigt notation (Pa).
    :type C: numpy.typing.NDArray[numpy.floating]
    :param transversely_isotropic: If ``True``, use formulas tailored to
                                   transversely isotropic (TI) media.
                                   If ``False``, use general isotropic
                                   Voigt–Reuss expressions.
    :type transversely_isotropic: bool
    :returns: A tuple ``(K_iso, mu_iso, C_isotropic)`` where:
              ``K_iso`` is the effective isotropic bulk modulus (Pa),
              ``mu_iso`` is the effective isotropic shear modulus (Pa),
              and ``C_isotropic`` is the corresponding 6x6 isotropic
              stiffness tensor (Pa).
    :rtype: tuple[float, float, numpy.typing.NDArray[numpy.floating]]
    :raises ValueError: If ``C`` is not a 6x6 array or is singular.
    
    .. note::
    
       The Voigt bulk modulus is computed directly from stiffness
       components, while the Reuss bulk modulus is derived from the
       compliance matrix (inverse of ``C``). The Hill bulk modulus is
       the arithmetic mean of these two bounds, and similarly for the
       shear modulus.
    
       The resulting isotropic stiffness tensor is constructed from
       ``K_iso`` and ``mu_iso`` using standard isotropic relationships,
       with Lamé parameter :math:`\\lambda = K_\\mathrm{iso} - 2
       \\mu_\\mathrm{iso} / 3`.
    
    .. code-block:: python
    
       # Example: isotropic moduli from a TI stiffness tensor
       C_ti = np.zeros((6, 6))
       # ... fill C_ti with TI stiffness components ...
       K_iso, mu_iso, C_iso = astiffness2moduli(C_ti, transversely_isotropic=True)

    """
    C = np.asarray(C, dtype=float)
    if C.shape != (6, 6):
        raise ValueError("C must be a 6x6 stiffness tensor in Voigt notation")
    
    # Compliance matrix
    S = np.linalg.inv(C)
    
    if transversely_isotropic:
        # --- Voigt average for bulk modulus (TI) ---
        Kv = (C[0, 0] + C[0, 1] + 2 * C[0, 2] + 2 * C[2, 2] + 2 * C[3, 3]) / 6.0
        
        # --- Reuss average for bulk modulus (compliance-based, TI-like form) ---
        Kr = 1.0 / (
            S[0, 0] + S[1, 1] + S[2, 2] + 2.0 * (S[0, 1] + S[0, 2] + S[1, 2])
        )
        
        # --- Voigt average for shear modulus (TI) ---
        mu_V = (2.0 * C[5, 5] + C[3, 3] + C[4, 4] + C[3, 3]) / 5.0
        
        # --- Reuss average for shear modulus (TI) ---
        mu_R = 5.0 / (2.0 / C[5, 5] + 1.0 / C[3, 3] + 1.0 / C[4, 4] + 1.0 / C[3, 3])
    else:
        # --- Voigt averages (general isotropic formulas) ---
        K_V = (
            C[0, 0]+ C[1, 1] + C[2, 2]
            + 2.0 * (C[0, 1] + C[0, 2] + C[1, 2])
        ) / 9.0
        mu_V = ((C[0, 0] + C[1, 1] + C[2, 2] - C[0, 1] - C[0, 2] \
             - C[1, 2]) + 3.0 * (C[3, 3] + C[4, 4] + C[5, 5])) / 15.0
        
        # --- Reuss averages (compliance-based) ---
        K_R = 1.0 / (S[0, 0] + S[1, 1] + S[2, 2] + 2.0 * (S[0, 1] + S[0, 2] + S[1, 2]))
        mu_R = 15.0 / (4.0 \
            * (S[0, 0]+ S[1, 1]+ S[2, 2]- S[0, 1]- S[0, 2]- \
               S[1, 2]) + 3.0 * (S[3, 3] + S[4, 4] + S[5, 5]))
        
        Kv = K_V
        Kr = K_R
    
    # --- Hill averages ---
    K_iso = (Kv + Kr) / 2.0
    mu_iso = (mu_V + mu_R) / 2.0
    
    # --- Construct isotropic stiffness tensor ---
    C_isotropic = np.zeros((6, 6), dtype=float)
    lam = K_iso - 2.0 * mu_iso / 3.0
    
    for i in range(3):
        for j in range(3):
            C_isotropic[i, j] = lam
        C_isotropic[i, i] = lam + 2.0 * mu_iso
    
    C_isotropic[3:, 3:] = np.eye(3) * mu_iso
    
    return K_iso, mu_iso, C_isotropic

# -----------------------------------------------------------------------------

def bulk_modulus_water(T: float) -> Tuple[float, NDArray[np.floating]]:
    """
    Compute the bulk modulus of water as a function of temperature.
    
    The bulk modulus is evaluated from empirical polynomial fits for
    liquid and supercooled water and returned in pascals. An equivalent
    isotropic stiffness matrix in 6x6 Voigt notation is also constructed
    with the bulk modulus in the normal components.
    
    :param T: Temperature in degrees Celsius. Valid range is
              approximately ``[-30, 100]``.
    :type T: float
    :returns: A tuple ``(K, C)`` where:
              ``K`` is the bulk modulus in pascals and
              ``C`` is a 6x6 isotropic stiffness matrix in Voigt
              notation with normal components equal to ``K``.
    :rtype: tuple[float, numpy.typing.NDArray[numpy.floating]]
    :raises ValueError: If the temperature is below ``-30`` °C, outside
                        the range covered by the empirical fits.
    
    .. note::
    
       For ``T >= 0`` °C, a cubic polynomial is used for liquid water.
       For ``-30 <= T < 0`` °C, a quadratic fit is used to represent
       the supercooled regime. The returned stiffness matrix ``C``
       places ``K`` on the normal entries (0–2, 0–2) and zeros elsewhere.
    
    .. code-bl  ock:: python
    
       # Example: bulk modulus and stiffness at 20 °C
       K, C = bulk_modulus_water(20.0)
    
    """
    if T >= 0:
        # Liquid water (0°C to 100°C)
        K = 2.15 - 0.0164 * T + 4.72e-5 * T**2 - 6.5e-7 * T**3
    elif T >= -30:
        # Supercooled water (-30°C to 0°C)
        K = 2.25 - 0.016 * T - 6.9e-5 * T**2
    else:
        raise ValueError("Temperature is too low for known water bulk modulus data.")
    
    # Convert from GPa to Pa
    K *= 1e9
    
    C = np.zeros((6, 6), dtype=float)
    C[0:3, 0:3] = K
    
    return K, C

def fluid_bulk_modulus(temperature, lwc_percent, mixing='wood', brie_exponent=3.0):
    """
    Effective bulk modulus (Pa) of the pore fluid, a mix of water and air.

    mixing='wood' : 1/Kf = Sw/Kw + (1-Sw)/Ka   (uniform mixing, Reuss bound)
    mixing='brie' : Kf = (Kw - Ka) * Sw**e + Ka (patchy saturation, stiffer at partial Sw)
    """
    Sw = np.clip(lwc_percent / 100.0, 0.0, 1.0)      # fraction of pore space holding water
    Kw = float(np.ravel(bulk_modulus_water(temperature)[0])[0])
    Ka = float(np.ravel(bulk_modulus_air(temperature)[0])[0])
    if mixing == 'brie':
        return (Kw - Ka) * Sw**brie_exponent + Ka
    return 1.0 / (Sw / Kw + (1.0 - Sw) / Ka)

# -----------------------------------------------------------------------------
def bulk_modulus_air(T, P=101325):
    """
    Computes the bulk modulus of air (Pa) as a function of temperature (°C) and pressure (Pa),
    while accounting for variable air density.

    :param T_C: Temperature in Celsius
    :param P: Pressure in Pascals (default is atmospheric pressure, 101325 Pa)
    :return: Bulk modulus in Pascals (Pa)
    """
    gamma = 1.4  # Adiabatic index for dry air
    R = 8.314  # Universal gas constant (J/(mol·K))
    M = 0.029  # Molar mass of dry air (kg/mol)
    
    T = T + 273.15  # Convert temperature to Kelvin
    rho = (P * M) / (R * T)  # Compute air density (kg/m³)
    
    K = gamma * rho * (R / M) * T  # Compute bulk modulus
    
    C = np.zeros([6,6])
    C[0:3, 0:3] = K
    
    return K, C, rho

# -----------------------------------------------------------------------------
def moduli_rock(
        rock_type: str,
        T: float,
        P: float,
    ) -> Tuple[float, float]:
    """
    Dispatch to rock-type-specific bulk and shear modulus models.
    
    This function selects an empirical modulus model based on the
    specified rock type (e.g. basalt, granite, gneiss) and returns the
    corresponding bulk and shear moduli as functions of temperature
    and confining pressure.
    
    :param rock_type: Name of the rock type. Supported values include
                      ``"basalt"``, ``"granite"``, and ``"gneiss"``.
                      The comparison is case-insensitive.
    :type rock_type: st
    :param T: Temperature in degrees Celsius.
    :type T: float
    :param P: Confining pressure in megapascals (MPa).
    :type P: float
    :returns: Bulk modulus ``K`` and shear modulus ``G`` in pascals.
    :rtype: tuple[float, float]
    :raises ValueError: If ``rock_type`` is not recognized.
    
    .. note::
    
       This dispatcher computes the moduli directly using internal
       empirical relations for each supported rock type. Additional
       rock types can be added by extending the conditional branches
       with new parameterizations.
    
    .. code-block:: python
    
       # Example: get moduli for basalt at 60 °C and 30 MPa
       K, G = moduli_rock("basalt", T=60.0, P=30.0)

    """
    rock_key = rock_type.lower()
    
    if rock_key == "basalt":
        K = (50e9 - 0.02e9 * T + 0.1 * P)  # Pa
        G = (32e9 - 0.015e9 * T + 0.08 * P)  # Pa
    elif rock_key == "granite":
        K = (45e9 - 0.025e9 * T + 0.12 * P)  # Pa
        G = (27e9 - 0.02e9 * T + 0.1 * P)  # Pa
    elif rock_key == "gneiss":
        K = (50e9 - 0.03e9 * T + 0.15 * P)  # Pa
        G = (25e9 - 0.02e9 * T + 0.1 * P)  # Pa
    else:
        raise ValueError(
            f"Unsupported rock_type '{rock_type}'. "
            "Supported types include 'basalt', 'granite', and 'gneiss'."
        )
    
    return K,G 

# -----------------------------------------------------------------------------
def moduli_sand_silt_clay(
        P, T, lwc, porosity = 0.0,
        composition = {"sand": 1.0, "silt": 0.0, "clay": 0.0}
    ):
    """
    Computes the bulk modulus (K) and shear modulus (G) for a sand-silt-clay mixture 
    based on pressure, temperature, and water content using Gassmann's equation.

    :param P: Overburden pressure in Pascals (Pa).
    :param T: Temperature in degrees Celsius.
    :param lwc: Water content fraction (0 to 1).
    :param composition: Dictionary with fractions of sand, silt, and clay (must sum to 1).
    :return: Bulk modulus (Pa), Shear modulus (Pa)
    """
    
    # Porosity and liquid water content are input as percentage
    porosity = porosity/100 
    lwc = lwc/100 
    
    
    # Check that composition sums to 1
    if not np.isclose(sum(composition.values()), 1.0):
        raise ValueError("Composition fractions must sum to 1.")
    
    # Material properties for sand, silt, and clay (from experimental data)
     # Material properties for sand, silt, and clay (from experimental data)
    properties = {
        "sand": {"K_dry": 30e9, "G_dry": 25e9, "K_mineral": 36e9, "G_mineral": 30e9, "rho_solid": 2650},
        "silt": {"K_dry": 20e9, "G_dry": 15e9, "K_mineral": 28e9, "G_mineral": 22e9, "rho_solid": 2700},
        "clay": {"K_dry": 10e9, "G_dry": 5e9, "K_mineral": 20e9, "G_mineral": 15e9, "rho_solid": 2750},
    }
    
    # Bulk modulus of water at given temperature (Fine & Millero, 1973)
    K_water, _ = bulk_modulus_water(T)
    
    # Compute weighted dry bulk modulus and shear modulus
    K_dry_mix = sum(composition[mat] * properties[mat]["K_dry"] for mat in composition)
    G_dry_mix = sum(composition[mat] * properties[mat]["G_dry"] for mat in composition)
    K_mineral_mix = sum(composition[mat] * properties[mat]["K_mineral"] for mat in composition)
    G_mineral_mix = sum(composition[mat] * properties[mat]["G_mineral"] for mat in composition)
    # porosity = sum(composition[mat] * properties[mat]["porosity"] for mat in composition)
    
    # Gassmann’s equation for saturated bulk modulus
    K = K_dry_mix + ((1 - K_dry_mix / K_mineral_mix)**2) / (
        porosity / K_water + (1 - porosity) / K_mineral_mix - K_dry_mix / K_mineral_mix**2)
    
    # Hardin-Drnevich empirical model for shear modulus (adjusted for water content)
    void_ratio = porosity / (1 - porosity)  # Approximate e from porosity
    OCR = 1.0  # Assume normally consolidated for now
    plasticity_index = 0.3  # Representative value for mixed soils
    
    G_max = 14760 * ((2.973 - void_ratio)**2 / (1 + void_ratio)) * (OCR)**plasticity_index * (P)**0.5
    
    # Adjust shear modulus based on water content (more water reduces G)
    G = G_max * (1 - 0.5 * lwc) 
    
    # We need the effective density too 
    # Compute dry density (assuming fully dry state)
    rho_solid_mix = sum(composition[mat] * properties[mat]["rho_solid"] for mat in composition)
    rho_dry = rho_solid_mix * (1 - porosity)
    
    rho_water = rho_water_correction(T) 
    _, _, rho_air = bulk_modulus_air(T) 
    rho_eff = (1 - porosity) * rho_dry + porosity * lwc * rho_water + porosity * (1 - lwc) * rho_air
    
    return K, G, rho_eff

# -----------------------------------------------------------------------------
def gassmann_bulk_modulus(K_dry, K_mineral, K_fluid, porosity, small_denominator=1e-12):
    """
    Computes the bulk modulus of a fluid-saturated porous material using Gassmann's equation.
    
    :param K_dry: Bulk modulus of the dry matrix (Pa).
    :param K_mineral: Bulk modulus of the solid grains (Pa).
    :param K_fluid: Bulk modulus of the saturating fluid (Pa).
    :param porosity: Porosity (fraction, 0 to 1).
    :param small_denominator: A small threshold to avoid division by zero or negative denominators.
    :return: Saturated bulk modulus (Pa).
    """
    numerator = (1 - K_dry / K_mineral) ** 2
    denominator = (porosity / K_fluid) + ((1 - porosity) / K_mineral) - (K_dry / (K_mineral**2))
    
    # Check if the denominator is too small or negative.
    if denominator <= small_denominator:
        # You can clamp or do some fallback:
        denominator = small_denominator
    
    return K_dry + (numerator / denominator)

# -----------------------------------------------------------------------------
def compute_dry_bulk_modulus(
        K_ice: float,
        porosity_percent: float,
        exponent: float = 2.0,
    ) -> float:
    """
    Estimate the dry frame bulk modulus for porous snow or ice.

    The estimate is based on an empirical scaling of the solid ice bulk
    modulus with porosity:

    .. math::

       K_\\mathrm{dry} = K_\\mathrm{ice} (1 - \\phi)^n,

    where :math:`\\phi` is porosity (fraction) and :math:`n` is a
    user-defined exponent.

    :param K_ice: Bulk modulus of solid ice in pascals.
    :type K_ice: float
    :param porosity_percent: Porosity as a percentage in the range
                             ``0``–``100``.
    :type porosity_percent: float
    :param exponent: Exponent controlling sensitivity to porosity.
                     Default is ``2.0``.
    :type exponent: float
    :returns: Estimated dry frame bulk modulus in pascals.
    :rtype: float
    :raises ValueError: If ``porosity_percent`` is outside ``[0, 100]``.
    
    .. note::
    
       This simple power-law scaling is often used as a first-order
       approximation for porous media. Higher exponents produce a
       stronger reduction of the bulk modulus with porosity.
    
    .. code-block:: python
    
       # Example: K_dry for 40% porosity snow
       K_ice = 9.0e9  # Pa
       K_dry = compute_dry_bulk_modulus(K_ice, porosity_percent=40.0, exponent=2.0)
    
    """
    if not (0.0 <= porosity_percent <= 100.0):
        raise ValueError("porosity_percent must lie between 0 and 100")
    
    porosity_fraction = porosity_percent / 100.0
    return K_ice * (1.0 - porosity_fraction) ** exponent

# -----------------------------------------------------------------------------
def compute_volume_fractions(porosity, lwc):
    """
    Computes volume fractions of ice, air, and water based on porosity and liquid water content.
    
    :param porosity: Porosity fraction (0 to 1)
    :param lwc: Liquid water content fraction (0 to 1)
    :return: (V_ice, V_air, V_water)
    """
    # porosity /= 100 
    # lwc /= 100
    V_air = porosity * (1 - lwc)  # Air fraction
    V_water = porosity * lwc      # Water fraction
    V_ice = 1 - porosity          # Ice fraction
    
    return V_ice, V_air, V_water

# -----------------------------------------------------------------------------
def eshelby_tensor(C_matrix, aspect_ratio=1.0):
    """
    Computes the Eshelby tensor for a spherical pore in an isotropic matrix.
    
    :param C_matrix: 6x6 stiffness tensor of the matrix material (ice).
    :param aspect_ratio: Shape of the inclusion (1.0 for spheres, <1 for oblate).
    :return: 6x6 Eshelby tensor.
    """
    S = np.zeros((6,6))  # Placeholder for Eshelby tensor
    # Simplified Eshelby tensor for spherical pores
    S[:3, :3] = np.eye(3) * (3 * aspect_ratio) / (4 * (1 + aspect_ratio))
    S[3:, 3:] = np.eye(3) * (aspect_ratio) / (2 * (1 + aspect_ratio))
    return S

# -----------------------------------------------------------------------------
def self_consistent_approximation(
        C: NDArray[np.floating],
        C_air: NDArray[np.floating],
        porosity: float,
        tol: float = 1e-6,
        max_iter: int = 100,
    ) -> NDArray[np.floating]:
    """
    Compute the effective stiffness tensor via a self-consistent approximation (SCA).
    
    A self-consistent scheme is used to estimate the effective stiffness
    of a porous solid with spherical pores, given the matrix stiffness
    tensor and the pore (air) stiffness tensor in Voigt notation.

    :param C: 6x6 stiffness tensor of the solid matrix (Pa) in Voigt notation.
    :type C: numpy.typing.NDArray[numpy.floating]
    :param C_air: 6x6 stiffness tensor of the pore phase (e.g., air) in
                  Voigt notation.
    :type C_air: numpy.typing.NDArray[numpy.floating]
    :param porosity: Volume fraction of the pore phase in the range
                     ``0``–``1``.
    :type porosity: float
    :param tol: Convergence tolerance for the iterative update of the
                effective stiffness tensor. Default is ``1e-6``.
    :type tol: float
    :param max_iter: Maximum number of iterations allowed. Default is
                     ``100``.
    :type max_iter: int
    :returns: Effective 6x6 stiffness tensor of the porous medium in
              Voigt notation.
    :rtype: numpy.typing.NDArray[numpy.floating]
    :raises ValueError: If ``porosity`` is not in ``[0, 1]`` or the
                        input tensors are not 6x6.
    
    .. note::
    
       The method uses a self-consistent fixed-point iteration. The
       Eshelby tensor for spherical inclusions is computed from the
       current estimate of ``C`` via :func:`eshelby_tensor`, and an
       interaction tensor is formed to update ``C_eff`` until the
       change falls below ``tol`` or ``max_iter`` is reached.
    
    .. code-block:: python
    
       # Example: effective stiffness of a porous snow frame
       C_matrix = moduli2stiffness(K=5.0e9, G=2.0e9)
       C_air = np.zeros((6, 6))
       C_eff = self_consistent_approximation(
           C_matrix,
           C_air,
           porosity=0.6,
       )
    
    """
    C = np.asarray(C, dtype=float)
    C_air = np.asarray(C_air, dtype=float)
    
    if C.shape != (6, 6) or C_air.shape != (6, 6):
        raise ValueError("C and C_air must both be 6x6 tensors in Voigt notation")
    if not (0.0 <= porosity <= 1.0):
        raise ValueError("porosity must lie between 0 and 1")
    
    C_eff = (1.0 - porosity) * C  # Initial guess
    S = eshelby_tensor(C)  # Compute Eshelby tensor for spherical pores
    
    for _ in range(max_iter):
        # Compute the interaction tensor
        P = np.linalg.inv(np.eye(6) + S @ (C_air - C_eff))
        
        # Update the effective stiffness tensor
        C_new = C_eff + porosity * (C_air - C_eff) @ P
        
        # Convergence check
        if np.linalg.norm(C_new - C_eff) < tol:
            C_eff = C_new
            break
        
        C_eff = C_new
    
    return C_eff

# -----------------------------------------------------------------------------
def isotropic_stiffness_tensor(
        pressure: float, 
        density: float, 
        material_limits: np.ndarray
        ) -> np.ndarray:
    """
    Computes the isotropic stiffness tensor for a given material based on 
    pressure, density, and predefined material properties.

    :param pressure: The hydrostatic pressure to which the material is 
        subjected. Units are Pa.
    :param density: The density of the material.
    :param material_limits: An array containing the material's velocity limits 
        and other relevant properties.
    :type pressure: float
    :type density: float
    :type material_limits: np.ndarray
    :return: The isotropic stiffness tensor for the material.
    :rtype: np.ndarray
    """ 

    Vp = material_limits[0:2]
    Vs = material_limits[2:4]
    cp = 2*(Vp[1] - Vp[0])/np.pi 
    cs = 2*(Vs[1] - Vs[0])/np.pi
    
    # Correct for pressure
    pvelocity = cp*np.arctan(pressure ) + Vp[0]
    svelocity = cs*np.arctan(pressure) + Vs[0]
    
    # Compute the lame parameters
    mu = density*(svelocity**2)
    lam = density*(pvelocity**2) - 2*mu

    # Assign the matrix
    C = np.zeros([6,6])
    C[0:3,0:3] = lam
    np.fill_diagonal(C, C.diagonal() + mu)
    C[0,0] = lam + 2*mu
    C[1,1]= C[1,1] + mu
    C[2,2] = C[2,2] + mu

    return(C)

# -----------------------------------------------------------------------------
def get_seismic(
        self,
        material, snow_method = 'Hill', ice_method = 'Petrenko'
    ):
    """
    Calculates seismic stiffness coefficients based on material properties,
    accounting for anisotropic conditions where applicable.

    :param material: The class object that contains material parameters.
    :type material: Material 
    """

    m = len(material.temp)
    stiffness_coefficients = np.zeros([m, 22])

    # Adjust the stiffness tensor according to the pressure and temperature 
    # conditions for ice
    for ind in range(0, m):
        density,_,_ = porewater_correction(
            material.temp[ind], 
            material.rho[ind], 
            material.porosity[ind], 
            material.lwc[ind] 
        )

        if material.material[ind] == 'ice1h':
            print('Computing the stiffness for anisotropic material ice1h.')
            # Assume a constant p ressure of 0.1 MPa (Why? because this is 
            # approximately 1 ATM)
            pressure = 0.1 * 1e-1 # in kbar
            if ice_method == 'Gagnon':
                C_ice = ice_stiffness_gagnon(material.temp[ind], pressure)
            else:
                C_ice = ice_stiffness_petrenko(material.temp[ind], pressure)
            
            if material.is_anisotropic[ind]:
                euler = read_ang(material.angfile[ind])
                C = vrh4(C_ice, euler)
            else:
                print('Computing the homogeneous stiffness coefficients for ice1h.')
                _,_, C = astiffness2moduli(C_ice)
            # The stiffness matrix needs to be positive definite which means all
            # of the eigenvalues must be positive
            eigenvalues, eigenvectors = np.linalg.eigh(C)
            if np.sum(eigenvalues <= 0) > 0:
                print('Stiffness tensor is not positive definite.')
            else:
                print('Stiffness tensor is positive definite')            
        elif material.material[ind] == 'snow':
            if material.is_anisotropic[ind]:
                __, __, C, density = snow_stiffness(
                    material.temp[ind], material.lwc, material.porosity,
                    use_fabric=True, eulerangles=euler, method=snow_method, 
                    exponent=2, epsilon=1e-6, small_denominator=1e-12
                )
            else:
                __, __, C, density = snow_stiffness(
                    material.temp[ind], material.lwc[ind], 
                    material.porosity[ind], method=snow_method, exponent=3
                )
        else:
            material_limits = isotropic_materials[ material.material[ind] ]
            C = isotropic_stiffness_tensor(0.1, density, material_limits )
        
        # The high frequency stability conditions will never pass for anisotropic ice
        cond1, cond2, cond3 = highfreq_stability_conditions(C)
        
        # Assign the values        
        C = np.round(C)
        self.stiffness_coefficients.loc[ind] = np.array([
            C[0,0], C[0,1], C[0,2], C[0,3], C[0,4], C[0,5],
                    C[1,1], C[1,2], C[1,3], C[1,4], C[1,5],
                            C[2,2], C[2,3], C[2,4], C[2,5],
                                    C[3,3], C[3,4], C[3,5],
                                            C[4,4], C[4,5],
                                                    C[5,5], 
            density
        ])
    
# -----------------------------------------------------------------------------
def snow_stiffness(
        temperature, lwc, porosity, pressure=0.0,
        use_fabric=False, eulerangles=None, method=None, exponent=2, 
        epsilon=1e-6, small_denominator=1e-12, ice_method = 'Petrenko'
    ):
    """
    Computes the effective stiffness tensor for snow using Hill, SCA, or Gassmann's equations.
    
    :param temperature: Temperature in Celsius.
    :param lwc: Liquid water content (% of pore space filled with water).
    :param porosity: Total porosity of the snow (% of volume that is pore space).
    :param pressure: Pressure in Pascals (default: 0 Pa).
    :param use_fabric: If True, fabric-based stiffness is used; otherwise, isotropic stiffness is computed.
    :param eulerangles: (m x 3) array of Euler angles for fabric-based calculations.
    :param method: Override homogenization method; options: "Hill", "SCA", "Gassmann", "SCA-Gassmann", etc.
    :param exponent: Exponent for reducing K_ice (and optionally G_ice) by porosity.
    :param epsilon: Small regularization for fluid shear terms in Hill or SCA-Hill mixing.
    :param small_denominator: Threshold to clamp Gassmann's denominator.
    :return: (K_snow, G_snow, C_snow, rho_eff)
        - K_snow: Bulk modulus of snow (Pa).
        - G_snow: Shear modulus of snow (Pa).
        - C_snow: 6x6 effective stiffness tensor (Pa).
        - rho_eff: Effective density (kg/m³).
    """
    # Convert percentage inputs to fractions
    porosity /= 100.0
    lwc /= 100.0
    
    # Determine default method
    if method is None:
        if porosity <= 0.50 and lwc >= 0.8:
            method = "Gassmann"
        elif porosity > 0.5 and lwc > 0.0:
            method = "SCA-Gassmann" if lwc >= 0.8 else "SCA-Hill"
        elif porosity > 0.5 and lwc == 0.0:
            method = "SCA"
        else:
            method = "Hill" 
    
    # Get properties of water, air, and ice
    K_water, C_water = bulk_modulus_water(temperature)
    rho_water = rho_water_correction(temperature)
    K_air, C_air, rho_air = bulk_modulus_air(temperature)
    G_air = 0.0  # Air has no shear strength
    G_water = 0.0  # Water has no shear strength

    # Compute ice stiffness tensor and bulk/shear moduli
    if ice_method == 'Gagnon':
        C_ice = ice_stiffness_gagnon(temperature, pressure)
    else: 
        C_ice = ice_stiffness_petrenko(temperature, pressure)
    
    K_ice, G_ice, C_ice_iso = astiffness2moduli(C_ice)  # Convert to isotropic equivalent if needed

    # If using fabric-based stiffness
    if use_fabric:
        # Typically you'd do: S_ice = np.linalg.inv(C_ice)
        # C_ice = vrh4(C_ice, S_ice, eulerangles)
        # but depends on your function signature
        pass

    # Compute volume fractions of ice, air, and water
    V_ice, V_air, V_water = compute_volume_fractions(porosity, lwc)

    # Compute effective density
    rho_eff = V_ice * ice_density(temperature) + V_air * rho_air + V_water * rho_water

    # Empirical "dry" frame moduli for the porous skeleton
    K_dry = K_ice * (1 - porosity)**exponent
    # (Optional) You can do the same for shear:
    G_dry = G_ice * (1 - porosity)**exponent

    # Now compute the final bulk/shear moduli using your chosen method
    if method == "SCA":
        # Self-Consistent Approximation (SCA) for high porosity
        C_snow = self_consistent_approximation(C_ice, C_air, porosity)
        K_snow, G_snow, _ = astiffness2moduli(C_snow)

    elif method == "Gassmann":
        # Single-step fluid substitution with water, skipping air.
        # This is recommended if K_dry is your best estimate of the "dry" skeleton.
        K_snow = gassmann_bulk_modulus(K_dry, K_ice, K_water, porosity, small_denominator)
        # Gassmann doesn't change the shear modulus, so keep the "dry" shear
        G_snow = G_dry
        C_snow = moduli2stiffness(K_snow, G_snow)

    elif method == "SCA-Gassmann":
        # 1) SCA to get a better "dry" framework at high porosity
        C_snow = self_consistent_approximation(C_ice, C_air, porosity)
        K_dry_sca, G_sca, _ = astiffness2moduli(C_snow)
        # 2) Now apply Gassmann with water
        K_snow = gassmann_bulk_modulus(K_dry_sca, K_ice, K_water, porosity, small_denominator)
        # Shear remains the SCA "dry" shear
        G_snow = G_sca
        C_snow = moduli2stiffness(K_snow, G_snow)
    elif method == "SCA-Hill":
        # Example: SCA for the dry skeleton, then Hill average with fluid phases
        C_snow = self_consistent_approximation(C_ice, C_air, porosity)
        # Regularize fluid shear
        C_air_reg = C_air.copy()
        C_water_reg = C_water.copy()
        for i in range(3, 6):
            if C_air_reg[i, i] == 0:
                C_air_reg[i, i] = epsilon
            if C_water_reg[i, i] == 0:
                C_water_reg[i, i] = epsilon
        # Weighted Voigt/Reuss
        C_voigt = (1 - porosity) * C_snow + porosity * (1 - lwc) * C_air + porosity * lwc * C_water
        C_reuss = np.linalg.pinv(
            (1 - porosity) * np.linalg.pinv(C_snow) +
            porosity * (1 - lwc) * np.linalg.pinv(C_air_reg) +
            porosity * lwc * np.linalg.pinv(C_water_reg)
        )
        C_snow = (C_voigt + C_reuss)/2
        K_snow, G_snow, _ = astiffness2moduli(C_snow)
    else:  # Default to Hill estimate
        C_air_reg = C_air.copy()
        C_water_reg = C_water.copy()
        for i in range(3, 6):
            if C_air_reg[i, i] == 0:
                C_air_reg[i, i] = epsilon
            if C_water_reg[i, i] == 0:
                C_water_reg[i, i] = epsilon
        
        C_voigt = (1 - porosity)*C_ice + porosity*(1 - lwc)*C_air + porosity*lwc*C_water
        C_reuss = np.linalg.pinv(
            (1 - porosity)*np.linalg.pinv(C_ice) +
            porosity*(1 - lwc)*np.linalg.pinv(C_air_reg) +
            porosity*lwc*np.linalg.pinv(C_water_reg)
        )
        C_snow = (C_voigt + C_reuss)/2
        K_snow, G_snow, _ = astiffness2moduli(C_snow)
    
    return K_snow, G_snow, C_snow, rho_eff

# -----------------------------------------------------------------------------
def ice_stiffness_petrenko(temperature: float, pressure = 0) -> np.ndarray:
    """
    Calculate the 6×6 stiffness tensor (in Voigt notation) for ice Ih based on
    empirical formulas similar to those given in "Physics of Ice" by Petrenko & Whitworth.
    
    Parameters:
        temperature (float): Temperature in °C.
        pressure (float): Pressure in kbar.
        
    Returns:
        np.ndarray: 6×6 stiffness tensor in Pa.
        
    Note:
        The five independent elastic constants for hexagonal ice are C11, C12, C13, C33, and C44.
        The sixth constant, C66, is given by (C11 - C12)/2.
        The formulas below use linear (or quadratic) pressure and temperature derivatives.
        The coefficients here are only examples—please check with the actual values from
        "Physics of Ice" for your application.
    """
    # Example reference values at T0 = 0 °C and P0 = 0 kbar (in GPa)
    C11_0 = 11.0    # GPa
    C12_0 = 5.0     # GPa
    C13_0 = 4.5     # GPa
    C33_0 = 11.5    # GPa
    C44_0 = 3.2     # GPa
    
    # Temperature derivatives (example values, in GPa/°C)
    dC11_dT = -0.05  
    dC12_dT = -0.03  
    dC13_dT = -0.03  
    dC33_dT = -0.05  
    dC44_dT = -0.02  
    
    # Pressure derivatives (example values, in GPa/kbar)
    dC11_dP = 0.4    
    dC12_dP = 0.3    
    dC13_dP = 0.35   
    dC33_dP = 0.5    
    dC44_dP = 0.1    
    
    # Calculate the elastic constants at the given temperature and pressure
    # (Assuming linear dependence; if quadratic terms are needed, add them accordingly)
    C11 = C11_0 + dC11_dT * temperature + dC11_dP * pressure
    C12 = C12_0 + dC12_dT * temperature + dC12_dP * pressure
    C13 = C13_0 + dC13_dT * temperature + dC13_dP * pressure
    C33 = C33_0 + dC33_dT * temperature + dC33_dP * pressure
    C44 = C44_0 + dC44_dT * temperature + dC44_dP * pressure
    
    # For hexagonal ice, C66 is given by (C11 - C12)/2.
    C66 = (C11 - C12) / 2.0
    
    # Convert from GPa to Pa (1 GPa = 1e9 Pa)
    conv = 1e9
    C11 *= conv
    C12 *= conv
    C13 *= conv
    C33 *= conv
    C44 *= conv
    C66 *= conv
    
    # Build the 6x6 stiffness tensor in Voigt notation.
    # The tensor for hexagonal symmetry (ice Ih) is:
    # [ [ C11, C12, C13,   0,   0,   0 ],
    #   [ C12, C11, C13,   0,   0,   0 ],
    #   [ C13, C13, C33,   0,   0,   0 ],
    #   [   0,   0,   0, C44,   0,   0 ],
    #   [   0,   0,   0,   0, C44,   0 ],
    #   [   0,   0,   0,   0,   0, C66] ]
    C = np.zeros((6,6))
    C[0,0] = C11; C[0,1] = C12; C[0,2] = C13
    C[1,0] = C12; C[1,1] = C11; C[1,2] = C13
    C[2,0] = C13; C[2,1] = C13; C[2,2] = C33
    C[3,3] = C44
    C[4,4] = C44
    C[5,5] = C66
    
    return C

# -----------------------------------------------------------------------------
def ice_stiffness_gagnon(
        temperature: float = None, 
        pressure: float = 0.0
    ) -> np.ndarray:
    """
    Computes the stiffness tensor for ice under specified temperature and 
    pressure conditions based on empirical relationships.

    :param temperature: The temperature at which to compute the stiffness 
        tensor. Units are in Celsius.
    :param pressure: The pressure at which to compute the stiffness tensor. 
        Units are in kbar.
    :type temperature: float, optional
    :type pressure: float
    :return: The stiffness tensor for ice.
    :rtype: np.ndarray
    """
    
    # Allocate space for the stiffness tensor
    C = np.zeros([6,6])
    
    C[0,0] = 136.813 - 0.28941*temperature - 0.0017827*(temperature**2) \
      + 4.7546*pressure - 0.11307*(pressure**2) 
    C[0,1] = 72.639 - 0.14673*temperature - 0.00090362*(temperature**2) \
      + 7.2109*pressure + 0.37096*(pressure**2)
    C[0,2] = 61.445 - 0.11916*temperature - 0.00073120*(temperature**2) \
      + 2.8083*pressure - .12510*(pressure**2)
    C[2,2] = 157.960 - 0.31129*temperature - 0.0018948*(temperature**2) \
      + 2.8083*pressure - 0.12510*(pressure**2)
    C[3,3] = 29.490 - 0.062874*temperature - 0.00038956*(temperature**2) \
      + 1.5055*pressure + 0.2677*(pressure**2)
    
    # Fill in the symmetry
    C[1,1] = C[0,0]
    C[1,0] = C[0,1]
    C[2,0] = C[0,2]
    C[1,2] = C[0,2]
    # C[2,1] = C[1,2]
    C[2,1] = C[0,2]
    C[4,4] = C[3,3]
    C[5,5] = (C[0,0] - C[0,1] )/2
    
    stiffness = C*1e8
    
    return(stiffness)

# -----------------------------------------------------------------------------
def ice_density(temperature: float, pressure: float = 0.0, method: str = None):
    '''
    Compute the density of an ice crystal given the temperature.

    :param temperature: The value of the temperature in celsius
    :type temperature: float
    :param method: Specify which method to be used. Default is 
    '''
    rho_o = 917 # Reference density at 0C
    alpha = 51.0e-6
    if method == 'gammon':
        # This is suitable for warmer ice (i.e. > -20 C)
        rho = (1/rho_o) * (
            1+ 1.576e-4*(temperature) - \
                    2.778e-7*(temperature**2) + \
                        8.850e-9*(temperature**3) - \
                            1.778e-10*(temperature**4) 
            )
        rho = 1/rho 
    elif method == 'gagnon':
        rho = 922.15 + 10.28e-2 * pressure - 0.250310e-4 * pressure **2 - 0.1445 * temperature + 2.77e-4 * temperature**2
    else:
        # The reference temperature is 273.15K; 0C
        rho = rho_o * ( 1 - alpha * temperature)
    return(rho)

# -----------------------------------------------------------------------------
def rho_water_correction(temperature: float = 0.0) -> float:
    """
    Corrects the density of water based on temperature using the empirical 
    formula derived from the Kell equation for water >= 0C and Wagner et al. 
    (1994) for supercoold water.

    :param temperature: The temperature at which to compute the water density 
        correction.
    :type temperature: float
    :return: The corrected water density.
    :rtype: float
    """
    if temperature >= 0.0: # Use Kell equation for 0-100 C
        rho_water = (
            999.83952 + \
                16.945176 * temperature - \
                    7.9870401e-3 * temperature**2 - \
                        46.170461e-6 * temperature**3 + \
                            105.56302e-9 * temperature**4 - \
                                280.54253e-12 * temperature**5
            )/(1 + 16.897850e-3 * temperature)
    else:
        rho_water = (
            999.85 + 0.07055 * temperature + \
                0.000273 * temperature ** 2 + \
                    2.2e-7 * temperature ** 3 
        )
    
    return rho_water 

# -----------------------------------------------------------------------------
def porewater_correction(
        temperature: float, 
        density: float, 
        porosity: float, 
        liquid_water_content: float
    ) -> Tuple[float, float, float]:
    """
    Applies corrections to the bulk density of a material based on its porosity 
    and water content, considering temperature adjustments to the densities of 
    air and water.

    :param temperature: The temperature of the material.
    :param density: The initial density of the material.
    :param porosity: The porosity percentage of the material.
    :param liquid_water_content: The percentage of the pore space filled with 
        water.
    :type temperature: float
    :type density: float
    :type porosity: float
    :type liquid_water_content: float
    :return: A tuple containing the corrected density, the density contribution 
        from air, and the density contribution from water.
    :rtype: Tuple[float, float, float]
    """

    rho_air = 0.02897/(8.2057338e-5 * (273 + temperature) )
    # Kell Equation; This doesn't incorporate pressure. That would be a nice
    # addition so that we can mimic super cooled water at depth. 
    rho_water = rho_water_correction(temperature)
    
    # rho_water = -4.6074e-7*temperature**4 + \
    #   1.0326e-4*temperature**3 - 1.0833e-2*temperature**2 + \
    #       9.4207e-2*temperature**1 + 999.998

    # There are certain limits such as phase changes so let's put practical 
    # limits on this
    # We can't quite accomodate supercooled water density
    rho_water = np.max( (rho_water, 950) ) 
    # beyond the freezing and vaporization temperatures, things get wonky
    rho_water = np.min( (rho_water, rho_water_correction() )) 
    
    # the water content is the percent of pores that contain water
    grams_air = (1-liquid_water_content/100)*rho_air
    grams_water = (liquid_water_content/100)*rho_water
    rho_wc = grams_air + grams_water
        
    density = (1-porosity/100)*density + (porosity/100)*rho_wc

    return(density, grams_air, grams_water)

# -----------------------------------------------------------------------------
# Some functions for the Biot poroelasticity values 
def fabric_tensor(euler_angles: NDArray[np.floating]) -> NDArray[np.floating]:
    """
    Compute a second-order fabric tensor from a set of orientations.
    
    For each orientation given by Euler angles, the associated rotation
    matrix is formed and the (global) c-axis direction is extracted.
    The fabric tensor is then computed as the average of the dyadic
    products :math:`n \\otimes n` over all orientations.
    
    :param euler_angles: Array of Euler angle triplets with shape
                         ``(M, 3)``, where each row contains
                         ``(phi, theta, psi)`` in radians.
    :type euler_angles: numpy.typing.NDArray[numpy.floating]
    :returns: Symmetric 3x3 fabric tensor.
    :rtype: numpy.typing.NDArray[numpy.floating]
    :raises ValueError: If ``euler_angles`` does not have shape ``(M, 3)``.
    
    .. note::
    
       The rotation matrix for each orientation is obtained via
       :func:`rotator_euler`. The unit vector corresponding to the local
       c-axis is taken as the third column of this matrix, and its outer
       product with itself is accumulated and averaged.
    
       The resulting tensor summarizes the preferred orientation of the
       c-axis distribution and is often used as a measure of material
       anisotropy.
    
    .. code-block:: python
    
       # Example: fabric tensor from random orientations
       eulers = np.random.rand(100, 3)  # radians
       F = fabric_tensor(eulers)
    
    """
    euler_angles = np.asarray(euler_angles, dtype=float)
    if euler_angles.ndim != 2 or euler_angles.shape[1] != 3:
        raise ValueError("euler_angles must have shape (M, 3)")
    
    F = np.zeros((3, 3), dtype=float)
    m, n = euler_angles.shape
    
    for ii in range(m):
        phi, theta, psi = euler_angles[ii, 0], euler_angles[ii, 1], euler_angles[ii, 2]
        R = rotator_euler(euler_angles[ii, :])
        n_vec = R[:, 2]
        F += np.outer(n_vec, n_vec)
    
    F /= float(m)
    return F

# -----------------------------------------------------------------------------
def permeability(
        porosity: float,
        grain_size: float,
        euler_angles: NDArray[np.floating],
    ) -> Tuple[float, NDArray[np.floating]]:
    """
    Estimate scalar and tensorial permeability from porosity, grain size, and fabric.
    
    A scalar (isotropic) permeability is first computed using a
    Kozeny–Carman–type relation. A second-order fabric tensor is then
    used to distribute this permeability anisotropically in 3D, yielding
    a full permeability tensor.
    
    :param porosity: Porosity as a fraction in the range ``0``–``1``,
                     where values near 1 represent highly porous or
                     air-like material.
    :type porosity: float
    :param grain_size: Characteristic grain size (same length units as
                       desired for the permeability scaling, typically
                       meters).
    :type grain_size: float
    :param euler_angles: Array of Euler angle triplets with shape
                         ``(M, 3)`` defining the orientation
                         distribution used in :func:`fabric_tensor`.
    :type euler_angles: numpy.typing.NDArray[numpy.floating]
    :returns: A tuple ``(k_iso, k_global)`` where:
              ``k_iso`` is the scalar (isotropic) permeability estimate,
              and ``k_global`` is the 3x3 permeability tensor in global
              coordinates.
    :rtype: tuple[float, numpy.typing.NDArray[numpy.floating]]
    :raises ValueError: If ``porosity`` is not in ``(0, 1)`` or if
                        ``euler_angles`` has an invalid shape.
    
    .. note::
    
       The scalar permeability is computed as
    
       .. math::
    
          k = \\frac{\\phi^3 \\, d^2}{(1 - \\phi)^2},
    
       where :math:`\\phi` is porosity and :math:`d` is grain size.
       The fabric tensor eigenvalues define a directional weighting of
       this scalar permeability to form a principal permeability tensor,
       which is then rotated back to the global frame.
    
       If the fabric tensor is degenerate (sum of eigenvalues
       non-positive), an isotropic permeability tensor
       :math:`k I_3` is returned.
    
    .. code-block:: python
    
       # Example: permeability tensor from porosity, grain size, and fabric
       porosity = 0.4
       grain_size = 1e-3  # m
       eulers = np.random.rand(100, 3)
       k_iso, k_tensor = permeability(porosity, grain_size, eulers)
    
    """
    if not (0.0 < porosity < 1.0):
        raise ValueError("porosity must lie between 0 and 1 (exclusive)")
    
    # Scalar Kozeny–Carman-type permeability
    k = (porosity**3 * grain_size**2) / ((1.0 - porosity) ** 2)
    
    F = fabric_tensor(euler_angles)
    eigval, eigvec = np.linalg.eig(F)
    
    if np.sum(eigval) <= 0.0:
        # Degenerate: fallback isotropic
        k_global = k * np.eye(3)
        return k, k_global
    
    eigval_norm = eigval / np.sum(eigval)
    
    k_principal = np.diag(3.0 * k * eigval_norm)
    k_global = eigvec @ k_principal @ eigvec.T
    
    return k, k_global

# -----------------------------------------------------------------------------
def viscosity_water(
        temperature: float,
        method: str = "andrade-vogel",
        units: str = "mPas",
    ) -> float:
    """
    Compute the dynamic viscosity of water as a function of temperature.
    
    The viscosity is evaluated using either an Andrade–Vogel-type
    correlation or the Patek et al. reference correlation, and returned
    in either millipascal-seconds or pascal-seconds.

    :param temperature: Temperature in degrees Celsius.
    :type temperature: float
    :param method: Correlation method to use. Supported options are
                   ``"andrade-vogel"`` (default) and ``"patek"``.
    :type method: str
    :param units: Desired output units. Use ``"mPas"`` for
                  millipascal-seconds (default) or ``"PaS"`` for
                  pascal-seconds.
    :type units: str
    :returns: Dynamic viscosity of water at the given temperature in the
              requested units.
    :rtype: float
    :raises ValueError: If ``method`` or ``units`` is not recognized.
    
    .. note::
    
       The Patek correlation is recommended for a wide temperature range
       including supercooled water, while the Andrade–Vogel form
       provides a simpler empirical fit. For temperatures below about
       ``-5`` °C, the Patek method is generally more appropriate.
    
    .. code-block:: python
    
       # Example: viscosity at 20 °C in mPa·s
       mu_mpas = viscosity_water(20.0)

       # Example: viscosity at 20 °C in Pa·s using Patek
       mu_pas = viscosity_water(20.0, method="patek", units="PaS")
    
    """
    tempK = temperature + 273.15
    method = method.lower()
    units = units.lower()
    
    if temperature < -5.0 and method == "andrade-vogel":
        # Warn the user that Patek may be more appropriate in this regime.
        print('For super cooled water consider using method="patek"')
    
    if method == "patek":
        if tempK >= 253.15:
            a = np.array([280.68, 511.45, 61.13, 0.4590])
            b = np.array([-1.9, -7.7, -19.6, -40.0])
        else:
            a = np.array([749.95, 56.39, 55.70, 5.77e-4])
            b = np.array([-4.6, -13.2, -22.0, -71.7])
        
        tempK_scaled = tempK / 300.0
        mu = np.sum(a * tempK_scaled**b)
    elif method == "andrade-vogel":
        A, B, C = -3.7188, 578.919, -137.546
        mu = exp(A + B / (C + tempK))
    else:
        raise ValueError(
            f'Unsupported method "{method}". Use "andrade-vogel" or "patek".'
        )
    
    if units == "pas":
        return mu * 1.0e-3
    elif units == "mpas":
        return mu
    else:
        raise ValueError('Unsupported units "{units}". Use "mPas" or "PaS".')

# -----------------------------------------------------------------------------
def biot_material(
        Cmineral: NDArray[np.float64], porosity: float, temperature: float, 
        Keff: float, eulerangles = None,
        ) -> Tuple[ 
            NDArray[np.float64], NDArray[np.float64], 
            NDArray[np.float64], NDArray[np.float64], 
            float ]:
    """
    Compute the Biot poroelastic material properties from mineral stiffness,
    porosity, and the the effective bulk modulus of the fluid.
    
    :param Cmineral: 6x6 stiffness tensor of the mineral (Pa).
    :param porosity: Porosity as a fraction in the range ``[0, 1)``.
    :param temperature: Temperature in degrees Celsius.
    :param Keff: Effective bulk modulus of the pore fluid (Pa).
    :param eulerangles: Optional array of Euler angle triplets with shape
                        ``(M, 3)`` used to construct the fabric tensor via
                        :func:`fabric_tensor`. If ``None``, no anisotropic
                        weighting is applied and the coefficient remains
                        isotropic.
    # :param method: Method for computing the dry frame stiffness. Options are
    #                ``"SCA"`` (Self-Consistent Approximation) or ``"Hill"``.
    # :param frame_exponent: Exponent used in the empirical relation for the
    #                         dry frame stiffness, typically in the range
    #                         ``[1, 3]``. Default is ``2.0``.
    :type Cmineral: numpy.typing.NDArray[numpy.floating]
    :type porosity: float
    :type temperature: float
    :type Keff: float
    :type eulerangles: numpy.typing.NDArray[numpy.floating] or None
    # :type method: str
    # :type frame_exponent: float
    :returns: A tuple ``(Cdry, alpha, Cbiot)`` where
              ``Cdry`` is the 6x6 dry-frame stiffness tensor (Pa),
              ``alpha`` is the 6, set of Biot coefficient, and
              ``Cbiot`` is the 6x6 saturated-undrained stiffness tensor (Pa).
    :rtype: tuple[numpy.typing.NDArray[numpy.floating], float, numpy.typing.NDArray[numpy.floating]]
    :raises ValueError: If ``porosity`` is not in ``[0, 1)``, or 
        if ``Cmineral`` is not a valid 6x6 stiffness tensor.
    """
    if not (0.0 <= porosity < 1.0):
        raise ValueError("porosity must lie in [0, 1)")
    if Cmineral.shape != (6, 6):
        raise ValueError("Cmineral must be a 6x6 stiffness tensor") 

    if eulerangles is not None:
        Csolid = vrh4(Cmineral, eulerangles)
    else:
        Csolid = Cmineral.copy()

    __, C_air, __ = bulk_modulus_air(temperature)
    Cdrained = self_consistent_approximation(Csolid, C_air, porosity)
    alpha, Cundrained, Minv = biot_tensors(Csolid, Cdrained, Keff, porosity)

    M = 1.0 / Minv
    
    return Csolid, Cdrained, Cundrained, alpha, M    

# -----------------------------------------------------------------------------
def biot_tensors(
            Cmineral: NDArray[np.float64],
            Cdry: NDArray[np.float64],
            Keff: float,
            porosity: float,
    ) -> Tuple[NDArray[np.float64], NDArray[np.float64], float]:
    """
    Compute anisotropic Biot coefficients and undrained stiffness.

    Uses the single-fluid anisotropic Biot-Gassmann relation in engineering
    Voigt order [11, 22, 33, 23, 13, 12].

    Parameters
    ----------
    Cmineral : NDArray, shape (6, 6)
        Solid-constituent (unjacketed) stiffness matrix, C^s [Pa]. This is the
        effective stiffness of the solid mineral grains which may constitute
        a single mineral or a mixture of minerals. 

    Cdry : NDArray, shape (6, 6)
        Drained porous-frame stiffness matrix, C^d [Pa]. This is essentially the
        homogenization that combines Cmineral with the drained pore structure
        (i.e. air). 

    Keff : float
        Effective pore-fluid bulk modulus, K_f [Pa]. May represent water,
        brine, air, or an effective water-air mixture.

    porosity : float
        Connected pore-volume fraction, phi [-], where 0 <= phi < 1.

    Returns
    -------
    alpha : NDArray, shape (6,)
        Biot coefficient vector
        [alpha_11, alpha_22, alpha_33, alpha_23, alpha_13, alpha_12].

    Cundrained : NDArray, shape (6, 6)
        Saturated-undrained stiffness matrix, C^u [Pa].

    Minv : float
        Inverse Biot modulus, M^(-1) [Pa^-1].
    """
    h = np.array([1.0, 1.0, 1.0, 0.0, 0.0, 0.0])
    Smineral = np.linalg.inv(Cmineral)
    beta = Smineral @ h 
    alpha = h - Cdry @ beta
    Minv = ( porosity / Keff ) + ( alpha - porosity * h).T @ beta
    Cundrained = Cdry + np.outer(alpha, alpha) / Minv
    return alpha, Cundrained, Minv


# -----------------------------------------------------------------------------
def mass_matrix_tensor(
        rho_s: float, rho_f: float,
        porosity: float, tau: NDArray[np.floating] | None = None,
    ) -> Tuple[NDArray[np.floating], NDArray[np.floating], NDArray[np.floating]]:
    """
    Compute Biot-type mass (inertial) coupling tensors for a porous medium.
    
    The solid, fluid, and coupling mass tensors are formed from the
    solid and fluid densities, porosity, and an optional tortuosity
    tensor.
    
    :param rho_s: Effective density of the solid matrix in kg/m³.
    :type rho_s: float
    :param rho_f: Effective density of the pore fluid in kg/m³.
    :type rho_f: float
    :param porosity: Porosity as a fraction in the range ``[0, 1)``.
    :type porosity: float
    :param tau: Optional 3x3 tortuosity tensor. If ``None``, the
                identity tensor is used (isotropic tortuosity).
    :type tau: numpy.typing.NDArray[numpy.floating] or None
    :returns: A tuple ``(rho11, rho12, rho22)`` of 3x3 tensors where:
              ``rho11`` is the effective solid-phase mass tensor,
              ``rho12`` is the solid–fluid coupling mass tensor, and
              ``rho22`` is the effective fluid-phase mass tensor.
    :rtype: tuple[
        numpy.typing.NDArray[numpy.floating],
        numpy.typing.NDArray[numpy.floating],
        numpy.typing.NDArray[numpy.floating]
    ]
    :raises ValueError: If ``porosity`` is not in ``[0, 1)`` or if ``tau``
                        is provided but not 3x3.
    
    .. note::
    
       When ``tau`` is the identity tensor, the expressions reduce to
    
       .. math::
    
          \\rho_{11} &= (1-\\phi)\\,\\rho_s I + \\phi\\,\\rho_f I,\\\\
          \\rho_{12} &= 0,\\\\
          \\rho_{22} &= \\phi\\,\\rho_f I,
    
       where :math:`\\phi` is porosity, :math:`I` is the identity
       tensor, and :math:`\\rho_s`, :math:`\\rho_f` are solid and fluid
       densities.
    
    .. code-block:: python
    
       # Example: mass tensors for a simple porous medium
       rho_s = 2600.0  # kg/m^3
       rho_f = 1000.0  # kg/m^3
       phi = 0.3
    
    """
    if not (0.0 <= porosity < 1.0):
        raise ValueError("porosity must lie in [0, 1)")
    I = np.eye(3, dtype=float)
    
    if tau is None:
        tau = I.copy()
    else:
        tau = np.asarray(tau, dtype=float)
        if tau.shape != (3, 3):
            raise ValueError("tau must be a 3x3 tensor if provided")

    dirac = np.eye(3, dtype=float)
    rhoA = porosity * rho_f *( tau - dirac)
    rho11 = ( 1 - porosity) * rho_s * dirac + rhoA
    rho12 = -rhoA
    rho22 = porosity * rho_f * dirac + rhoA
    
    return rho11, rho12, rho22

# -----------------------------------------------------------------------------
def tortuosity_from_porosity(
        porosity: float,
        method: str = "berryman",
        shape_factor: float = 0.5,
        minimum_porosity: float = 1.0e-6,
    ) -> float:
    """
    Compute scalar tortuosity from porosity.

    Supported methods are ``"sqrt"`` for :math:`alpha = 1 / sqrt(phi)` and
    ``"berryman"`` for :math:`alpha = 1 + s(1 / phi - 1)`, where ``s`` is a
    pore-shape factor. With the default ``s = 0.5``, the Berryman form reduces
    to ``0.5 * (1 + 1 / phi)``.
    """
    if float(porosity) <= 0.0:
        return 1.0
    phi = max(float(porosity), minimum_porosity)
    method = method.lower()

    if method in ["sqrt", "square_root", "1/sqrt"]:
        return 1.0 / np.sqrt(phi)
    if method == "berryman":
        return 1.0 + float(shape_factor) * (1.0 / phi - 1.0)

    raise ValueError('Unsupported tortuosity method. Use "berryman" or "sqrt".')

# -----------------------------------------------------------------------------
def stiffness_bulk_modulus_voigt(C: NDArray[np.floating]) -> float:
    """
    Compute a robust Voigt bulk modulus from a 6x6 stiffness tensor.

    This avoids requiring an invertible stiffness matrix, which is important for
    air, water, and very weak materials that can have singular shear blocks.
    """
    C = np.asarray(C, dtype=float)
    return (
        C[0, 0] + C[1, 1] + C[2, 2] +
        2.0 * (C[0, 1] + C[0, 2] + C[1, 2])
    ) / 9.0

# -----------------------------------------------------------------------------
def get_biot(
        self,
        material,
        grain_size: float = 1.0e-3,
        tortuosity: NDArray[np.floating] | None = None,
        tortuosity_method: str = "berryman",
        shape_factor: float | NDArray[np.floating] = 0.5,
    ) -> None:
    """
    Compute per-material Biot poroelastic coefficients for FDTD input files.

    This helper expects ``self.stiffness_coefficients`` to be populated. It
    writes a ``biot_coefficients`` DataFrame on ``self`` with coefficient names
    matching the new backend ``biot2`` and ``biot25`` routines.
    """
    columns = [
        "alpha_x", "alpha_y", "alpha_z", "alpha_yz", "alpha_xz", "alpha_xy",
        "biot_m", "rho_fluid", "permeability_x", "permeability_y",
        "permeability_z", "viscosity", "tortuosity_x", "tortuosity_y",
        "tortuosity_z", "hydraulic_active", "mechanical_active"
    ]
    self.biot_coefficients = pd.DataFrame(
        np.zeros([len(material.temp), len(columns)]), columns=columns
    )
    shape_factor_values = np.asarray(shape_factor, dtype=float)
    if shape_factor_values.ndim == 0:
        shape_factor_values = np.full(len(material.temp), float(shape_factor_values))
    elif len(shape_factor_values) != len(material.temp):
        raise ValueError("shape_factor must be scalar or have one value per material")

    for ind in range(len(material.temp)):
        phi_raw = np.clip(float(material.porosity[ind]) / 100.0, 0.0, 0.999999)
        phi = np.clip(max(phi_raw, 1.0e-4), 1.0e-4, 0.999999)
        lwc = np.clip(float(material.lwc[ind]) / 100.0, 0.0, 1.0)
        if tortuosity is None:
            tau_scalar = tortuosity_from_porosity(
                phi,
                method=tortuosity_method,
                shape_factor=shape_factor_values[ind],
            )
            tau_tensor = tau_scalar * np.eye(3)
        else:
            tau_array = np.asarray(tortuosity, dtype=float)
            if tau_array.ndim == 1:
                tau_tensor = np.diag(tau_array)
            elif tau_array.ndim == 2:
                tau_tensor = tau_array
            elif tau_array.ndim == 3:
                tau_tensor = tau_array[ind]
            else:
                raise ValueError("tortuosity must be a scalar vector, 3x3 tensor, or per-material tensor array")

        stiffness_values = self.stiffness_coefficients.loc[ind].drop("rho").to_numpy(dtype=float)
        C = np.zeros([6, 6], dtype=float)
        iu = np.triu_indices(6)
        C[iu] = stiffness_values
        C = C + np.triu(C, 1).T
        try:
            K_frame, _, _ = astiffness2moduli(C)
        except np.linalg.LinAlgError:
            K_frame = stiffness_bulk_modulus_voigt(C)
        K_frame = max(float(K_frame), 1.0)

        K_water, _ = bulk_modulus_water(float(material.temp[ind]))
        K_air, _, rho_air = bulk_modulus_air(float(material.temp[ind]))
        rho_water = rho_water_correction(float(material.temp[ind]))
        rho_fluid = lwc * rho_water + (1.0 - lwc) * rho_air
        K_fluid = 1.0 / ((lwc / K_water) + ((1.0 - lwc) / K_air))

        if phi > 0.0:
            K_mineral = max(K_frame / max((1.0 - phi) ** 2, 1.0e-12), K_frame * 1.000001)
        else:
            K_mineral = max(K_frame * 1.000001, 1.0)

        euler = None
        is_anisotropic = str(material.is_anisotropic[ind]).lower() == "true"
        if is_anisotropic and material.angfile[ind] not in [None, "n/a", ""]:
            try:
                euler = read_ang(material.angfile[ind])
            except Exception:
                euler = None

        alpha, alpha_tensor, Minv = biot_stress(
            max(K_frame, 1.0),
            max(K_mineral, 1.0),
            max(K_fluid, 1.0),
            phi,
            euler_angles=euler,
        )
        biot_m = 1.0 / max(Minv, 1.0e-18)

        if phi > 0.0:
            if euler is None:
                k_iso = (phi**3 * grain_size**2) / max((1.0 - phi) ** 2, 1.0e-18)
                k_tensor = k_iso * np.eye(3)
            else:
                _, k_tensor = permeability(phi, grain_size, euler)
        else:
            k_tensor = np.zeros([3, 3], dtype=float)
        hydraulic_active = float(phi_raw > 0.0 and np.max(np.diag(k_tensor)) > 0.0)
        material_name = str(material.material[ind]).strip().lower()
        mechanical_active = float(material_name not in {"air", "water", "oil"})

        try:
            mu_water = viscosity_water(float(material.temp[ind]), units="PaS")
        except Exception:
            mu_water = 1.0e-3
        try:
            mu_air = viscosity_air(float(material.temp[ind]))
        except Exception:
            mu_air = 1.8e-5
        mu_fluid = lwc * mu_water + (1.0 - lwc) * mu_air

        self.biot_coefficients.loc[ind] = [
            alpha_tensor[0, 0],
            alpha_tensor[1, 1],
            alpha_tensor[2, 2],
            alpha_tensor[1, 2],
            alpha_tensor[0, 2],
            alpha_tensor[0, 1],
            biot_m,
            max(rho_fluid, 1.0),
            max(k_tensor[0, 0], 0.0),
            max(k_tensor[1, 1], 0.0),
            max(k_tensor[2, 2], 0.0),
            max(mu_fluid, 1.0e-6),
            tau_tensor[0, 0],
            tau_tensor[1, 1],
            tau_tensor[2, 2],
            hydraulic_active,
            mechanical_active,
        ]

# -----------------------------------------------------------------------------
def viscosity_air(temperature: float) -> float:
    """
    Compute dynamic viscosity of air in Pa s using Sutherland's law.
    """
    temp_k = float(temperature) + 273.15
    mu0 = 1.716e-5
    t0 = 273.15
    sutherland = 111.0
    return mu0 * (temp_k / t0) ** 1.5 * (t0 + sutherland) / (temp_k + sutherland)

# -----------------------------------------------------------------------------
def thermal_conductivity_air(temperature: float) -> float:
    """
    Compute a simple temperature-dependent thermal conductivity for air.
    """
    temp_k = float(temperature) + 273.15
    return 0.0241 * (temp_k / 273.15) ** 0.9

# -----------------------------------------------------------------------------
def jca_effective_properties(
        frequency: float,
        porosity: float,
        flow_resistivity: float,
        tortuosity: float,
        viscous_length: float,
        thermal_length: float,
        temperature: float,
        pressure: float = 101325.0,
    ) -> tuple[complex, complex, float]:
    """
    Compute Johnson-Champoux-Allard equivalent-fluid properties.

    Returns complex effective density, complex bulk modulus, and an attenuation
    coefficient estimated from the complex wavenumber. Porosity is a fraction.
    """
    phi = np.clip(float(porosity), 1.0e-6, 0.999999)
    sigma = max(float(flow_resistivity), 1.0e-12)
    alpha_inf = max(float(tortuosity), 1.0)
    lambda_v = max(float(viscous_length), 1.0e-12)
    lambda_t = max(float(thermal_length), 1.0e-12)
    omega = 2.0 * np.pi * max(float(frequency), 1.0e-12)
    eta = viscosity_air(temperature)
    gamma = 1.4
    prandtl = 0.71
    p0 = float(pressure)
    _, c0, rho0 = bulk_modulus_air(float(temperature), P=p0)

    density_term = np.sqrt(
        1.0 + 4.0j * alpha_inf**2 * eta * rho0 * omega /
        (sigma**2 * lambda_v**2 * phi**2)
    )
    rho_eff = (rho0 * alpha_inf / phi) * (
        1.0 + sigma * phi / (1.0j * omega * rho0 * alpha_inf) * density_term
    )

    thermal_term = np.sqrt(
        1.0 + 1.0j * rho0 * omega * prandtl * lambda_t**2 / (16.0 * eta)
    )
    thermal_correction = (
        1.0 + 8.0 * eta /
        (1.0j * omega * prandtl * rho0 * lambda_t**2) * thermal_term
    )
    bulk_eff = (gamma * p0 / phi) / (gamma - (gamma - 1.0) / thermal_correction)

    wave_number = omega * np.sqrt(rho_eff / bulk_eff)
    attenuation = max(float(np.imag(wave_number)), 0.0) * c0
    return rho_eff, bulk_eff, attenuation

# -----------------------------------------------------------------------------
def get_jca(
        self,
        material,
        flow_resistivity: float | NDArray[np.floating] | None = None,
        tortuosity: float | NDArray[np.floating] | None = None,
        viscous_characteristic_length: float | NDArray[np.floating] | None = None,
        thermal_characteristic_length: float | NDArray[np.floating] | None = None,
        pressure: float = 101325.0,
    ) -> None:
    """
    Compute Johnson-Champoux-Allard coefficients for air-saturated media.

    Coefficients are evaluated at ``self.f0`` and stored as real-valued fields
    consumed by the backend time-domain equivalent-fluid solver.
    """
    columns = [
        "jca_rho_x", "jca_rho_y", "jca_rho_z", "jca_bulk_modulus",
        "jca_attenuation", "jca_phase_velocity", "jca_impedance",
        "jca_flow_resistivity"
    ]
    nmat = len(material.temp)
    self.jca_coefficients = pd.DataFrame(np.zeros([nmat, len(columns)]), columns=columns)

    def per_material_values(values, default):
        if values is None:
            default_arr = np.asarray(default, dtype=float)
            if default_arr.ndim == 0:
                return np.full(nmat, float(default_arr), dtype=float)
            if len(default_arr) != nmat:
                raise ValueError("JCA default arrays must have one value per material")
            return default_arr
        arr = np.asarray(values, dtype=float)
        if arr.ndim == 0:
            return np.full(nmat, float(arr), dtype=float)
        if len(arr) != nmat:
            raise ValueError("JCA parameter arrays must have one value per material")
        return arr

    phi_values = np.clip(np.asarray(material.porosity, dtype=float) / 100.0, 1.0e-6, 0.999999)
    sigma_values = per_material_values(
        flow_resistivity,
        180.0 * viscosity_air(0.0) / np.maximum(phi_values, 1.0e-6) ** 3 / (1.0e-3 ** 2),
    )
    tau_values = per_material_values(tortuosity, 1.0 + 0.5 * (1.0 / phi_values - 1.0))
    viscous_values = per_material_values(viscous_characteristic_length, 1.0e-4)
    thermal_values = per_material_values(thermal_characteristic_length, 2.0 * viscous_values)

    for ind in range(nmat):
        rho_eff, bulk_eff, attenuation = jca_effective_properties(
            self.f0,
            phi_values[ind],
            sigma_values[ind],
            tau_values[ind],
            viscous_values[ind],
            thermal_values[ind],
            material.temp[ind],
            pressure=pressure,
        )
        rho_real = max(float(np.real(rho_eff)), 1.0e-6)
        bulk_real = max(float(np.real(bulk_eff)), 1.0)
        phase_velocity = np.sqrt(bulk_real / rho_real)
        impedance = np.sqrt(bulk_real * rho_real)

        self.jca_coefficients.loc[ind] = [
            rho_real,
            rho_real,
            rho_real,
            bulk_real,
            attenuation,
            phase_velocity,
            impedance,
            sigma_values[ind],
        ]

# ==============================================================================
#                                Permittivity
# ==============================================================================
# -----------------------------------------------------------------------------
def conglomerate_permittivity_conductivity(
        T: float,  
        composition: dict, 
        max_epsilon_weights: dict, 
        lwc: float=0.0, 
        porosity: float=0.0, 
        method = 'arithmetic'
    ):
    """
    Compute bulk relative permittivity and electrical conductivity for a
    heterogeneous material mixture.

    The relative permittivity of each material is estimated by linearly
    interpolating between literature minimum and maximum values using the
    corresponding weight in ``max_epsilon_weights``. Bulk permittivity is then
    computed using the selected mixing rule. Electrical conductivity is mixed
    arithmetically at both the dry-mix and bulk-mix stages.

    :param T: Temperature in degrees Celsius.
    :type T: float
    :param composition: Dictionary mapping material names to fractional
        abundances. If the fractions do not sum to 1, they are normalized.
    :type composition: dict
    :param max_epsilon_weights: Dictionary mapping material names to
        interpolation weights in the range [0, 1], where 0 selects the
        literature minimum and 1 selects the literature maximum.
    :type max_epsilon_weights: dict
    :param lwc: Liquid water content in percent, from 0 to 100.
    :type lwc: float, optional
    :param porosity: Porosity in percent, from 0 to 100.
    :type porosity: float, optional
    :param method: Mixing rule used for permittivity. Supported values are
        ``"arithmetic"``, ``"crim"``, and ``"lichtenecker"``.
    :type method: str, optional
    :return: Bulk relative permittivity and electrical conductivity.
    :rtype: tuple[float, float]
    :raises KeyError: If a material name is missing from ``max_epsilon_weights``
        or ``isotropic_materials``.
    :raises ValueError: If ``method`` is not supported, or if a non-positive
        permittivity is used with the Lichtenecker rule.
    """
    porosity /= 100.0 
    lwc /= 100.0
    
    # Check that composition sums to 1
    if not np.isclose(sum(composition.values()), 1.0):
        print("Composition fractions must sum to 1. Normalizing...")
        composition = {mat: val / sum(composition.values()) for mat, val in composition.items()}
        
    # Material properties for sand, silt, and clay (from experimental data)
    mats = composition.keys()
    
    # Permittivity and conductivity of water at given temperature (Debye model)
    epsilon_water = 80.36 - 0.3 * (T - 25)  # Empirical relationship
    sigma_water = 0.055 * np.exp(0.02 * (T - 25))  # S/m (increases with temp)
    
    # Permittivity and conductivity of air
    epsilon_air = 1.0
    sigma_air = 0.0

    epsilon_dry = 0.0
    sigma_dry = 0.0
    for material_name, comp in composition.items():
        wt = np.clip(max_epsilon_weights[material_name], 0.0, 1.0)
        
        eps_min, eps_max = isotropic_materials[material_name][4:6]
        sig_min, sig_max = isotropic_materials[material_name][6:]
        
        epsilon_ave = (1.0 - wt) * eps_min + wt * eps_max
        sigma_ave = (1.0 - wt) * sig_min + wt * sig_max
        
        if method == 'crim':
            epsilon_dry += comp * np.sqrt(epsilon_ave)
        elif method == 'lichtenecker':
            epsilon_dry += comp * np.log(epsilon_ave)
        else: # Arithmetic
            epsilon_dry += comp * epsilon_ave 
        
        sigma_dry += comp * sigma_ave
    
    if method == 'crim':
        epsilon_dry = epsilon_dry ** 2 
        sigma_dry = sigma_dry ** 2 

        epsilon_mix = (
            (1 - porosity) * np.sqrt(epsilon_dry) +
            (porosity * (1 - lwc)) * np.sqrt(epsilon_air) +
            (porosity * lwc) * np.sqrt(epsilon_water)
        ) ** 2

    elif method == 'lichtenecker': 
        epsilon_dry = np.exp(epsilon_dry) 
        sigma_dry = np.exp(sigma_dry)

        epsilon_mix = np.exp(
            (1 - porosity) * np.log(epsilon_dry) +
            (porosity * (1 - lwc)) * np.log(epsilon_air) +
            (porosity * lwc) * np.log(epsilon_water)
        )
    else:
        epsilon_mix = (1 - porosity) * epsilon_dry + \
        porosity * (1 - lwc) * epsilon_air + \
            porosity * lwc * epsilon_water
    
    sigma_mix = (1 - porosity) * sigma_dry + \
    porosity * (1 - lwc) * sigma_air + \
        porosity * lwc * sigma_water
    
    return epsilon_mix, sigma_mix


def sand_silt_clay_permittivity_conductivity(
        T, lwc, porosity, 
        composition = {"sand": 1.0, "silt": 0.0, "clay": 0.0}
    ):
    """
    Computes the relative permittivity (ε_r) and electrical conductivity (σ) 
    for a sand-silt-clay mixture based on pressure, temperature, and water content.

    :param P: Overburden pressure in Pascals (Pa).
    :param T: Temperature in degrees Celsius.
    :param lwc: Water content fraction (0 to 1).
    :param composition: Dictionary with fractions of sand, silt, and clay (must sum to 1).
    :return: Relative permittivity (dimensionless), Electrical conductivity (S/m)
    """
    
    porosity /= 100.0 
    lwc /= 100.0
    
    # Check that composition sums to 1
    if not np.isclose(sum(composition.values()), 1.0):
        raise ValueError("Composition fractions must sum to 1.")
    
    # Material properties for sand, silt, and clay (from experimental data)
    properties = {
        "sand": {"epsilon": 4.7, "sigma": 1e-3},  # Relative permittivity, Conductivity (S/m)
        "silt": {"epsilon": 6.0, "sigma": 2e-3},
        "clay": {"epsilon": 12.0, "sigma": 1e-2},
    }
    
    # Permittivity and conductivity of water at given temperature (Debye model)
    epsilon_water = 80.36 - 0.3 * (T - 25)  # Empirical relationship
    sigma_water = 0.055 * np.exp(0.02 * (T - 25))  # S/m (increases with temp)
    
    # Permittivity and conductivity of air
    epsilon_air = 1.0
    sigma_air = 0.0
    
    # Compute weighted dry permittivity and conductivity
    epsilon_dry_mix = sum(composition[mat] * properties[mat]["epsilon"] for mat in composition)
    sigma_dry_mix = sum(composition[mat] * properties[mat]["sigma"] for mat in composition)
    
    # Mix permittivity using a nonlinear Lichtenecker (logarithmic) model
    epsilon = np.exp(
        (1 - porosity) * np.log(epsilon_dry_mix) +
        (porosity * (1 - lwc)) * np.log(epsilon_air) +
        (porosity * lwc) * np.log(epsilon_water)
    )
    
    # Mix conductivity using a weighted average model
    sigma = (1 - porosity) * sigma_dry_mix + \
        porosity * (1 - lwc) * sigma_air + \
            porosity * lwc * sigma_water
    
    return epsilon, sigma

# -----------------------------------------------------------------------------
def get_perm(
        self,
        material,
    ):
    """
    Computes the permittivity and conductivity tensors for materials based on attributes
    contained within material and model class instances.

    :param material: An instance of a class containing attributes for materials, including
                     temperature, density, porosity, water content, and anisotropic properties.
    :type material: Material
    """

    #!!!!! Use the material class as an input since it will have all of the values that you need instead of inputting all of them 
    # material.temp
    
    m = len(material.temp)
    # We will always compute the complex tensor. 
    permittivity_coefficients = np.zeros([m, 6], dtype = complex)
    conductivity_coefficients = np.zeros([m, 6])
    
    # Adjust the stiffness tensor according to the pressure and temperature 
    # conditions for ice
    for ind in range(0, m):
        
        if material.material[ind] == 'ice1h':
            permittivity = ice_permittivity(
                material.temp[ind],
                material.rho[ind],
                center_frequency = self.f0
            )
            conductivity = snow_conductivity(
                permittivity = permittivity, frequency = self.f0
            )
            
        elif material.material[ind] == 'snow':
            permittivity, rho_d = snow_permittivity(
                temperature = material.temp[ind],
                lwc = material.lwc[ind], 
                porosity = material.porosity[ind],
                center_frequency = self.f0
            )
            conductivity = snow_conductivity(
                permittivity = permittivity, frequency = self.f0
            )
        else:
            permittivity = np.round(
                isotropic_permittivity_tensor(
                    material.temp[ind], 
                    material.porosity[ind], 
                    material.lwc[ind], 
                    material.material[ind])[0], 
                    3
                )
            conductivity = isotropic_permittivity_tensor(
                material.temp[ind], 
                material.porosity[ind], 
                material.lwc[ind], material.material[ind]
            )[1]
        
        # Convert back to real
        permittivity = permittivity.real 
        conductivity = conductivity.real
        
        if material.is_anisotropic[ind]:
            
            euler = read_ang(material.angfile[ind])
            permittivity, conductivity = vrh2(permittivity, conductivity, euler)
            
            # Check to make sure the permittivity tensor is positive definite
            eigenvalues, eigenvectors = np.linalg.eigh(permittivity)
            if np.sum(eigenvalues <= 0) > 0:
                print('Permittivity tensor is not positive definite.')
                
        self.permittivity_coefficients.loc[ind] = np.array(
            [
                permittivity[0,0], permittivity[0,1], permittivity[0,2],
                permittivity[1,1], permittivity[1,2],
                permittivity[2,2]
            ]
        )
        self.conductivity_coefficients.loc[ind] = np.array(
            [
                conductivity[0,0], conductivity[0,1], conductivity[0,2],
                conductivity[1,1], conductivity[1,2],
                conductivity[2,2]
            ] 
        )

# -----------------------------------------------------------------------------
def isotropic_permittivity_tensor(
        temperature: float, 
        porosity: float, 
        water_content: float, 
        material_name: str
    ) -> Tuple[np.ndarray, np.ndarray]:
    """
    Computes the isotropic permittivity tensor for a material based on 
    temperature, porosity, water content, and the material's inherent properties.

    :param temperature: The temperature of the material.
    :param porosity: The porosity of the material.
    :param water_content: The water content in the material.
    :param material_name: The name of the material.
    :type temperature: float
    :type porosity: float
    :type water_content: float
    :type material_name: str
    :return: A tuple containing the permittivity and conductivity tensors.
    :rtype: Tuple[np.ndarray, np.ndarray]
    """
    
    material_limits = isotropic_materials[ material_name ]
    perm0 = material_limits[4]
    perm1 = material_limits[5]
    
    cond0 = material_limits[6]
    cond1 = material_limits[7]
    
    # Calculate the slope         
    if material_name == 'ice1h':
        # We'll assume that the maximum porosity of ice (a.k.a. fresh pow pow)
        # is 85%. The porosity is given as percent [0,100]
        perm0 = 3.1884 + 9.1e-4 * temperature
        perm_coef = (perm1 - perm0)/85
        cond_coef = (cond1 - cond0)/85
        permittivity = np.eye(3,3) * (perm_coef*(porosity) + perm0)
        conductivity = np.eye(3,3) * (cond_coef*(porosity) + cond0)
            
    elif material_name == 'soil' or material_name == 'dry sand':
        # The limit of these two materials is around 55%
        perm_coef = (perm1 - perm0)/55
        cond_coef = (cond1 - cond0)/55
        permittivity = np.eye(3,3) * (perm_coef*(porosity) + perm0)
        conductivity = np.eye(3,3) * (cond_coef*(porosity) + cond0)
    
    elif material_name == 'salt':
        # Permittivity will change a little bit but let's neglect it for now
        permittivity = np.eye(3,3) * perm0
        # Let's use a simple linear trend for a maximum of 20%? water content
        cond_coef = (cond1 - cond0)/20
        conductivity = np.eye(3,3) * (cond_coef*(water_content) +  cond0 )
    
    elif material_name == 'water' or material_name == 'oil':
        # Water and oil do not have a porosity.
        permittivity = np.eye(3,3) * material_limits[4]
        conductivity = np.eye(3,3) * material_limits[6]
    else:
        # For other materials we'll assume the limit is around 3%
        perm_coef = (perm1 - perm0)/3
        cond_coef = (cond1 - cond0)/3
        permittivity = np.eye(3,3) * (perm_coef*(porosity) + perm0)
        conductivity = np.eye(3,3) * (cond_coef*(porosity) + cond0)
    
    return(permittivity, conductivity)


# ------------------------------------------------------------------------------
def ice_permittivity(
        temperature: float, 
        density: float, 
        center_frequency: float = None,
        method: str = "fujita"
    ) -> np.ndarray:
    """
    Computes the complex permittivity of ice given its temperature, density, and
    the frequency of interest. Supports different methods of calculation.

    :param temperature: Temperature of the ice in degrees Celsius.
    :param density: Density of the ice in kg/m^3.
    :param center_frequency: Frequency at which to compute permittivity, in Hz.
    :param method: The method used for calculating permittivity. Supports 
        "kovacs" and "fujita".
    :type temperature: float
    :type density: float
    :type center_frequency: float, optional
    :type method: str
    :return: The complex permittivity tensor for ice.
    :rtype: np.ndarray
    """
    #Allocate
    P = np.zeros([3,3], dtype = complex)

    # The following is for 2-10 GHz. The details can be found in 
    if method == "kovacs":
        perm = (1 + 0.845 * density)**2
        perm_perp = complex(perm, 0.0)
        perm_par = complex(perm, 0.0)
    else: # Fujita et al. (2000)
        perm = 3.1884 + 9.1e-4 * temperature
        dP = 0.0256 + 3.57e-5 * (6.0e-6) * temperature
        complex_perm = fujita_complex_permittivity(
            temperature, center_frequency
        )
        
        perm_perp = complex(perm, -complex_perm)
        perm_par = complex(perm + dP, -complex_perm*1.2)
        
    # permittivity = np.eye(3,3) * perm_ast 
    # if method == 'fujita':
    #     permittivity[2,2] = complex(perm + dP, -complex_perm) 
    
    permittivity = np.eye(3, dtype = complex) * perm_perp
    permittivity[2,2] = perm_par
    
    return(permittivity)

# ------------------------------------------------------------------------------
def snow_permittivity(
        density: float = 917., 
        temperature: float = 0., 
        lwc: float = 0., 
        porosity: float = 50.,
        center_frequency: float = 1e7,
        method: str = "shivola-tiuri"
    ) -> np.ndarray:
    """
    Calculates the complex permittivity of snow based on its density, 
    temperature, liquid water content (LWC), porosity, and the chosen 
    calculation method.

    :param density: Density of the snow in kg/m^3.
    :param temperature: Temperature of the snow in degrees Celsius.
    :param lwc: Liquid water content of the pore space of the snow in 
        percentage.
    :param porosity: Porosity of the snow in percentage.
    :param method: The method to be used for calculating permittivity. Defaults 
        to "shivola-tiuri".
    :type density: float
    :type temperature: float
    :type lwc: float
    :type porosity: float
    :type method: str
    :return: The complex permittivity tensor for snow.
    :rtype: np.ndarray
    """

    # Temperature equations
    # jones (2005), liebe et al. (1991)
    # Density equations 
    # shivola and tiuri (1986), wise
    
    rho_d,grams_air,grams_water = porewater_correction(
        temperature, density, porosity, 0
    )
    
    rho_water = rho_water_correction(temperature)
    # LWC is a percentage we need it in g/cm3
    lwc = lwc/rho_water 
    # dry snow density is in kg/m3 but we also need it in g/cm3
    rho_d = rho_d / 1000
    # Put temperature in terms of kelvin
    T = temperature + 273.15

    if method == "shivola-tiuri":
        perm = 8.8*lwc + 70.4*(lwc**2) + 1 + 1.17*rho_d + 0.7*(rho_d**2)
    elif method == "wise":
        perm = 1 + 1.202*rho_d + 0.983*(rho_d**2) + 21.3*lwc
    elif method == "jones":
        perm = 78.51 * (
            1 - 4.579 * 1e-3 * (T - 298) + \
                1.19 * 1e-5 * (T - 298)**2 - \
                    2.8*1e-8 * (T - 298)**3
        )
    else: # Liebe et al.
        perm = 77.66 - 103.3 * (1 - (300/(T)) )
    
    # Compute the complex part
    if lwc > 0:
        complex_permittivity = 0.8*lwc + 0.72*(lwc**2)
    else:
        # The complex permittivity tensor for ice is anisotropic, but we will
        # assume snow is homogeneous and use the mean of the complex 
        # permittivity
        eps_i = np.diag(ice_permittivity(temperature, 917, center_frequency).imag).mean()
        complex_permittivity = eps_i * (0.52 * rho_d + 0.62 * rho_d**2)
    
    permittivity = np.eye(3,3) * complex(perm, -complex_permittivity)

    return(permittivity, rho_d)

# -----------------------------------------------------------------------------
def water_permittivity(temperature):
    """
    Placeholder for liquid-water permittivity as a function of temperature.

    :param temperature: Water temperature in degrees Celsius.
    :type temperature: float
    :return: Currently returns ``None`` until the implementation is added.
    :rtype: None
    """
    pass

# -----------------------------------------------------------------------------
def snow_conductivity(
        lwc: float = None, 
        permittivity: np.ndarray = None, 
        frequency: float = None,
        density: float = None,
        temperature: float = None,
        porosity: float = None
    ) -> np.ndarray:
    """
    Computes the electrical conductivity of snow given its liquid water content 
    (LWC), permittivity, and frequency of interest.

    :param lwc: Liquid water content of the snow, optionally used if 
        permittivity is not provided.
    :param permittivity: The complex permittivity of snow, if available.
    :param frequency: Frequency at which conductivity is to be calculated, 
        in Hz.
    :type lwc: float, optional
    :type permittivity: np.ndarray, optional
    :type frequency: float, optional
    :return: The conductivity tensor for snow.
    :rtype: np.ndarray
    """

    if np.iscomplexobj(permittivity):
        eps_pp = -permittivity.imag # The negative accounts for the issue of python pulling the negative from the complex permittivity
        sigma = eps_pp * frequency * eps0
    else:
        # granlund et al. (2010)
        _,_,grams_water = porewater_correction(
            temperature, density, porosity, lwc
        )
        
        # LWC is in kg/m3 but we need it in g/cm3
        lwc = grams_water / 1000
        # granlund provides an equation for micro-S/m so we multiply by 1e-4 to
        # put it in terms of S/m
        sigma = (20 + 3e3 * lwc) * 1e-4 
    
    conductivity = np.eye(3,3) * sigma 
    return(conductivity)


# -----------------------------------------------------------------------------
# -----------------------------------------------------------------------------
# The following is for the complex permittivity calculations that were defined
# by Fujita et al. 
T = np.array(
    [190, 200, 220, 240, 248, 253, 258, 263, 265]
)
A = np.array(
    [0.005, 0.010, 0.031, .268, .635, 1.059, 1.728, 2.769, 3.326]
)*10.e-4
B = np.array(
    [1.537, 1.747, 2.469, 3.495, 4.006, 4.380, 4.696, 5.277, 5.646]
)*10.e-5
C = np.array(
    [1.175, 1.168, 1.129, 1.088, 1.073, 1.062, 1.056, 1.038, 1.024]
)
# Interpolation functions for A, B, and C
A_interp = interp1d(T, A, kind='cubic', fill_value='extrapolate')
B_interp = interp1d(T, B, kind='cubic', fill_value='extrapolate')
C_interp = interp1d(T, C, kind='cubic', fill_value='extrapolate')

def fujita_complex_permittivity(temperature: float, frequency: float) -> float:
    """
    Calculates the complex permittivity of ice using Fujita's method, based on 
    the provided temperature and frequency.

    :param temperature: The temperature of ice in degrees Celsius.
    :param frequency: The frequency at which to calculate permittivity, in Hz.
    :type temperature: float
    :type frequency: float
    :return: The complex permittivity value for pure ice.
    :rtype: float
    """
    # frequency = 1 is equivalent to 1 GHz or 1e9 Hz. The input is in Hz.
    temperature = temperature + 273.15 # Convert to Kelvins
    frequency = frequency / 1e9
    A_val = A_interp(temperature)
    B_val = B_interp(temperature)
    C_val = C_interp(temperature)
    epsilon_val = A_val/frequency + B_val*(frequency**C_val)
    return epsilon_val

# -----------------------------------------------------------------------------
Ta = np.array([-10.0, -20.0, -30.0, -40.0]) # Celsius
Aa = np.array([4.283, 4.875, 5.279, 4.996])
Ba = np.array([-0.3337, -0.423, -0.480, -0.456])
Aa_interp = interp1d(Ta, Aa, kind = 'cubic', fill_value = 'extrapolate')
Ba_interp = interp1d(Ta, Ba, kind = 'cubic', fill_value = 'extrapolate')

def ice_acidity_correction(
        temperature: float,
        frequency: float,
        concentration: float,
    ) -> np.ndarray:
    """
    Compute the real-permittivity correction tensor due to acidity in ice.
    
    The scalar acidity increment Δε'_iso(T, f, C) from Fujita et al. (2000)
    is distributed isotropically and, optionally, anisotropically according
    to a fabric/structure tensor A and a scalar weighting beta:
    
    
    :param temperature:
        Ice temperature in degrees Celsius (≈ -40 to -10 °C for the fits).
    :type temperature: float
    :param frequency:
        Radar frequency in Hz at which to evaluate the correction.
    :type frequency: float
    :param concentration:
        Acid concentration C in molar units consistent with Fujita's
        definition (mol acid per liter of ice, or equivalent).
    :type concentration: float
    :type beta: float
    
    :return:
        scalar Δε' to be added to the pure-ice real permittivity.
    :rtype: numpy.ndarray
    """
    A_val = Aa_interp(temperature)
    B_val = Ba_interp(temperature)
    de_dC = (10.0 ** A_val) * (frequency ** B_val)
    # Scalar increment from acidity
    delta_eps = de_dC * concentration
    return delta_eps

def scalar2tensor(
        scalar, 
        A: np.ndarray = np.eye(3),
        beta: float = 0.0
    ) -> np.ndarray:
    """
    Lift a scalar into an anisotropic 3x3 tensor:

        T = scalar * [ I + beta (A - I/3) ].

    :param scalar: Isotropic magnitude.
    :param A: 3x3 fabric/structure tensor (trace ≈ 1).
    :param beta: Anisotropy weighting.
    :return: 3x3 tensor.
    """
    I = np.eye(3)
    deviator = A - I / 3.0
    factor = I + beta * deviator 
    tensor = scalar * factor 
    return tensor 

# ------------------------------------------------------------------------------
def molar_coeff_T(
        a_ref, 
        E_a, 
        temperature_K, 
        temperature_ref: float = 258.15
    ):
    """
    Wolff Eq. 3: temperature dependence of a molar conductivity coefficient estimated using the Arrhenius factor.

    a(T) = a_ref * exp[ -E_a/R * (1/T - 1/T_ref) ]

    where:
      - a_ref is the coefficient at T_ref = 258.15 K (-15 °C),
      - E_a_J_per_mol is activation energy in J/mol,
      - temperature_K is T in Kelvin.
    """
    return a_ref * np.exp( - (E_a / R_gas) * ( 1 / temperature_K - 1/ temperature_ref) )
 
def wolff_conductivity(
        temperature_C: float,
        concentrations: dict,
        activation_energies: dict = {'a0': 21.0e3, 'aH': 21.0e3, 'aNH4': 21.0e3, 'aCl': 21.0e3},
        a_ref: dict = {'a0': 9.0, 'aH': 4.0, 'aNH4': 1.0, 'aCl': 0.55},
    ):
    """
    Wolff-style scalar conductivity σ(T, C) from ions H+, NH4+, Cl-.

    concentrations:
        dict with keys 'H', 'NH4', 'Cl' giving concentrations in µeq/L.
    activation_energies:
        dict with keys 'a0', 'aH', 'aNH4', 'aCl' giving Ea in J/mol.
        If None, a shared Ea = 21 kJ/mol is used for all coefficients.

    Returns:
        σ in S/m (SI units).
    """
    temperature = temperature_C + 273.15
    a0 = molar_coeff_T(
        a_ref['a0'], activation_energies['a0'], temperature
    )
    aH = molar_coeff_T(
        a_ref['aH'], activation_energies['aH'], temperature
    )
    aNH4 = molar_coeff_T(
        a_ref['aNH4'], activation_energies['aNH4'], temperature
    )
    aCl = molar_coeff_T(
        a_ref['aCl'], activation_energies['aCl'], temperature
    )
    
    sigma = a0 + aH*concentrations['H'] + aNH4*concentrations['NH4'] + aCl*concentrations['Cl']
    # The above is output in microSiemens/m. We want to01[[]] output in Siemens/m
    sigma *= 1e-6
    return sigma

# ------------------------------------------------------------------------------
def wolff_fujita_complex_permittivity(
        temperature_C,
        frequency, 
        density,
        acidity_M: float,
        concentrations,
        A: np.ndarray = np.eye(3),
        beta: float = 1.0,
        a_ref: dict = None, 
        activation_energies: dict = None,
        T_ref: float = 263.15
    ):
    """
    Combine Wolff conductivity and Fujita permittivity corrections for ice.

    The function computes a fabric-aware real-permittivity tensor, an acidity
    correction tensor, and an imaginary-permittivity tensor derived from ionic
    conductivity.

    :param temperature_C: Ice temperature in degrees Celsius.
    :type temperature_C: float
    :param frequency: Radar frequency in Hz.
    :type frequency: float
    :param density: Ice density in kg/m^3.
    :type density: float
    :param acidity_M: Acid concentration used by
        :func:`ice_acidity_correction`.
    :type acidity_M: float
    :param concentrations: Ion concentrations for
        :func:`wolff_conductivity`, typically with keys ``"H"``, ``"NH4"``,
        and ``"Cl"``.
    :type concentrations: dict
    :param A: Fabric tensor used to distribute scalar corrections.
    :type A: numpy.ndarray
    :param beta: Fabric anisotropy weighting.
    :type beta: float
    :param a_ref: Reference molar conductivity coefficients.
    :type a_ref: dict, optional
    :param activation_energies: Activation energies for each conductivity
        coefficient.
    :type activation_energies: dict, optional
    :param T_ref: Reference temperature in Kelvin.
    :type T_ref: float
    :return: Tuple ``(eps_real_tensor, eps_imag_tensor)``.
    :rtype: tuple[numpy.ndarray, numpy.ndarray]
    """
    
    # Do the real permittivity first
    eps_real = ice_permittivity(
        temperature_C, 
        density, 
        center_frequency = frequency
    )
    delta_eps = ice_acidity_correction(
        temperature_C, 
        frequency, 
        acidity_M
    )
    sigma_acids = wolff_conductivity(
        temperature_C, 
        concentrations, 
        activation_energies, 
        a_ref
    )
    
    # Turn those scalars into tensors
    eps_real_ave = np.trace(eps_real)/3
    eps_real_fabric = scalar2tensor(eps_real_ave, A, beta) 
    delta_eps_tensor = scalar2tensor(delta_eps, A, beta)
    sigma_tensor = scalar2tensor(sigma_acids, A, beta)
    
    omega = 2.0 * np.pi * frequency 
    eps_imag = sigma_acids / (omega * eps0)

    eps_imag_tensor = sigma_tensor / (omega * eps0)
    eps_real_tensor = eps_real_fabric + delta_eps_tensor
    # complex_permittivity = complex(eps_real + delta_eps, eps_imag)
    return eps_real_tensor, eps_imag_tensor 

# ------------------------------------------------------------------------------
def jaccard_sigma(
        n0: float, mu0: float, e_i: float, 
        activation_energy: float, 
        temperature_C: float,
        T_ref: float = 258.15
    ) -> float:
    """
    """
    temperature = temperature_C + 273.15 
    n_T = molar_coeff_T(
        n0, activation_energy, temperature, T_ref
    )
    mu_T = molar_coeff_T(
        mu0, activation_energy, temperature, T_ref
    )
    return n_T * mu_T * e_i

# ==============================================================================
# ------------------------------------------------------------------------------
def backus_elastic_tensors(df, t1, t2):
    """
    Compute tangential and normal stiffness blocks for a single layer.

    This helper constructs the 6x6 stiffness matrix of one elastic
    layer from a pandas Series of Voigt coefficients, rotates it into
    a coordinate system aligned with the layer plane defined by
    ``t1`` and ``t2``, and extracts the 3x3 block matrices needed for
    Backus averaging of generally anisotropic layers.

    The local frame is built as an orthonormal triad
    (t1_hat, t2_hat, n_hat), where t1_hat and t2_hat span the layer
    (tangential) plane and n_hat is the unit normal. The stiffness
    tensor is then transformed with the Bond matrix M(Q) associated
    with this rotation.

    Parameters
    ----------
    df : pandas.Series
        Single-row Series containing the 21 independent stiffness
        components of the layer in Voigt form, with keys
        ``c11, c12, ..., c66``. Coefficients are assumed to be given
        in a common global coordinate system and in engineering Voigt
        convention.
    t1 : array_like, shape (3,)
        Approximate tangential direction in global coordinates lying
        in the layer plane. It does not need to be normalized; it is
        orthonormalized internally.
    t2 : array_like, shape (3,)
        Second approximate tangential direction in global coordinates.
        Must be linearly independent from ``t1``. The function
        orthonormalizes (t1, t2) via Gram–Schmidt and constructs the
        unit normal as their cross product.

    Returns
    -------
    CTT : ndarray, shape (3, 3)
        Tangential–tangential stiffness block in the layer-aligned
        frame, corresponding to components (11, 22, 12) x (11, 22, 12)
        in Voigt ordering.
    CTN : ndarray, shape (3, 3)
        Tangential–normal stiffness block in the layer-aligned frame,
        mapping tangential strains to normal stresses.
    CNT : ndarray, shape (3, 3)
        Normal–tangential stiffness block in the layer-aligned frame,
        mapping normal strains to tangential stresses.
    CNN : ndarray, shape (3, 3)
        Normal–normal stiffness block in the layer-aligned frame,
        corresponding to components (33, 13, 23) x (33, 13, 23) in
        Voigt ordering.
    Cp : ndarray, shape (6, 6)
        Full rotated stiffness matrix for the layer in the
        layer-aligned frame.
    Q : ndarray, shape (3, 3)
        Orthonormal rotation matrix whose columns are the unit
        tangential and normal vectors (t1_hat, t2_hat, n_hat).
    M : ndarray, shape (6, 6)
        Bond transformation matrix corresponding to ``Q``, used to
        rotate fourth-order stiffness tensors represented in Voigt
        form.

    Notes
    -----
    This function assumes that ``bond(Q)`` returns the 6x6 Bond matrix
    appropriate for rotating stiffness tensors in the same Voigt
    convention as the input coefficients. The rotation is applied as
    ``Cp = M @ C @ M.T``; if your Bond implementation uses the
    opposite convention, this multiplication order must be adjusted
    accordingly. [web:24][web:49]

    References
    ----------
    Backus, G. E. (1962), Long-wave elastic anisotropy produced by
        horizontal layering, J. Geophys. Res. [web:13]
    Schoenberg, M., & Muir, F. (1989), A calculus for finely layered
        anisotropic media, Geophysics.
    Bóna, A., Bucataru, I., & Slawinski, M. A. (2016), On Backus
        average for generally anisotropic layers. [web:24]
    """
    t1 /= np.linalg.norm(t1) 
    t2 = t2 - np.dot(t2, t1) * t1 
    if np.linalg.norm(t2) < 1e-15:
        raise ValueError("t1 and t2 are parallel or nearly parallel")
    
    t2 /= np.linalg.norm(t2)
    n = np.cross(t1, t2) 
    n /= np.linalg.norm(n)
    t2 = np.cross(n, t1)
    t2 /= np.linalg.norm(t2)

    # Extract stiffness coefficients from the specified row
    C = np.array(
        [
            [ df["c11"], df["c12"], df["c13"], df["c14"], df["c15"], df["c16"] ],
            [ df["c12"], df["c22"], df["c23"], df["c24"], df["c25"], df["c26"] ],
            [ df["c13"], df["c23"], df["c33"], df["c34"], df["c35"], df["c36"] ],
            [ df["c14"], df["c24"], df["c34"], df["c44"], df["c45"], df["c46"] ],
            [ df["c15"], df["c25"], df["c35"], df["c45"], df["c55"], df["c56"] ],
            [ df["c16"], df["c26"], df["c36"], df["c46"], df["c56"], df["c66"] ],
        ], dtype = float
    )
    
    Q = np.column_stack([t1, t2, n])
    M = bond(Q)
    Cp = M @ C @ M.T 
    
    T = np.array([0, 1, 5]) 
    N = np.array([2, 4, 3])
    CTT = Cp[np.ix_(T,T)] 
    CTN = Cp[np.ix_(T,N)]
    CNT = Cp[np.ix_(N,T)]
    CNN = Cp[np.ix_(N,N)]

    return CTT, CTN, CNT, CNN, Cp, Q, M 

def elastic_backus_average( df, t1=None, t2=None, density_col = "rho", thickness_col="h"):
    """
    Perform Backus averaging of a stack of anisotropic elastic layers.

    This function computes the long-wavelength (Backus) effective
    stiffness tensor and density for a stack of thin, parallel layers
    with arbitrary anisotropy. Each layer is described by its 6x6
    stiffness matrix in Voigt form, density, and thickness. The stack
    is assumed to be laterally homogeneous and composed of layers
    parallel to the plane spanned by ``t1`` and ``t2``.

    The algorithm follows the generalized Backus/Schoenberg–Muir
    approach: for each layer, the stiffness tensor is rotated into a
    layer-aligned frame, partitioned into tangential and normal
    3x3 blocks, and combined via thickness-weighted averages of
    functions of these blocks (involving CNN^{-1}) to obtain the
    equivalent medium blocks. The resulting effective stiffness is
    then assembled as a 6x6 matrix in the layer-aligned frame and
    rotated back to the global coordinates.

    Parameters
    ----------
    df : pandas.DataFrame
        DataFrame containing one row per layer. Each row must provide
        the 21 independent stiffness coefficients in Voigt form
        (columns ``c11, c12, ..., c66``), the layer density (column
        given by ``density_col``), and the layer thickness (column
        given by ``thickness_col``). All stiffnesses are assumed to be
        expressed in the same global coordinate system.
    t1 : array_like, shape (3,), optional
        Approximate tangential direction in global coordinates lying
        in the layer plane. If provided, it will be orthonormalized
        together with ``t2`` to define the layer-aligned frame
        (t1_hat, t2_hat, n_hat). This argument is required.
    t2 : array_like, shape (3,), optional
        Second approximate tangential direction in global coordinates.
        Must be linearly independent from ``t1``. It is used together
        with ``t1`` to construct the layer normal by cross product and
        define the local orthonormal basis. This argument is required.
    density_col : str, optional
        Name of the DataFrame column containing the density of each
        layer. Default is ``"rho"``.
    thickness_col : str, optional
        Name of the DataFrame column containing the thickness of each
        layer. Default is ``"h"``.

    Returns
    -------
    Cbar_global : ndarray, shape (6, 6)
        Effective stiffness matrix of the Backus-averaged medium in
        the original global coordinate system, expressed in Voigt
        notation.
    rho_eff : float
        Effective density of the Backus-averaged medium, computed as
        the thickness-weighted average of the layer densities.
    Cbar_local : ndarray, shape (6, 6)
        Effective stiffness matrix in the layer-aligned frame, where
        the symmetry axis is aligned with the layer normal. This
        matrix is assembled from the effective tangential and normal
        blocks Cbar_TT, Cbar_TN, Cbar_NT, Cbar_NN.

    Notes
    -----
    The Backus average is computed using the block-matrix formulas
    for generally anisotropic layers. Denoting by CTT_i, CTN_i,
    CNT_i, CNN_i the 3x3 block matrices of the i-th layer in the
    layer-aligned frame, and by w_i the normalized thickness weights,
    the following intermediate quantities are formed:

    * A1 = < CNN_i^{-1} >
    * A2 = < CTN_i CNN_i^{-1} >
    * A3 = < CNN_i^{-1} CNT_i >
    * A4 = < CTT_i >
    * A5 = < CTN_i CNN_i^{-1} CNT_i >

    where <·> denotes a thickness-weighted average over layers. The
    effective blocks of the equivalent medium in the layer-aligned
    frame are then

    * Cbar_NN = A1^{-1}
    * Cbar_TN = A2 @ Cbar_NN
    * Cbar_NT = Cbar_NN @ A3
    * Cbar_TT = A4 - A5 + A2 @ Cbar_NN @ A3

    These blocks are inserted into the 6x6 matrix Cbar_local using
    tangential indices (11,22,12) and normal indices (33,13,23)
    in Voigt ordering, and Cbar_local is finally rotated back to the
    global coordinates via the Bond matrix associated with the
    layer-aligned frame.

    References
    ----------
    Backus, G. E. (1962), Long-wave elastic anisotropy produced by
        horizontal layering, J. Geophys. Res.
    Schoenberg, M., & Muir, F. (1989), A calculus for finely layered
        anisotropic media, Geophysics.
    Bóna, A., Bucataru, I., & Slawinski, M. A. (2016), On Backus
        average for generally anisotropic layers.
    """
    T = np.array([0, 1, 5])
    N = np.array([2, 4, 3])
    h = df[thickness_col].to_numpy(dtype = float)
    w = h / h.sum() 

    A1 = np.zeros([3,3])
    A2 = A1.copy()
    A3 = A1.copy()
    A4 = A1.copy()
    A5 = A1.copy()

    rho_eff = 0.0 
    for wi, (_, row) in zip(w, df.iterrows() ):
        CTT, CTN, CNT, CNN, Cp, Q, M = backus_elastic_tensors(row, t1, t2) 

        CNN_inv = np.linalg.inv(CNN) 

        A1 += wi * CNN_inv 
        A2 += wi * (CTN @ CNN_inv)
        A3 += wi * (CNN_inv @ CNT)
        A4 += wi * CTT 
        A5 += wi * (CTN @ CNN_inv @ CNT) 

        rho_eff += wi * float(row[density_col])
    
    Cbar_NN = np.linalg.inv(A1) 
    Cbar_TN = A2 @ Cbar_NN 
    Cbar_NT = Cbar_NN @ A3 
    Cbar_TT = A4 - A5 + A2 @ Cbar_NN @ A3 
    
    Cbar_local = np.zeros([6,6]) 
    Cbar_local[np.ix_(T,T)] = Cbar_TT
    Cbar_local[np.ix_(T,N)] = Cbar_TN
    Cbar_local[np.ix_(N,T)] = Cbar_NT
    Cbar_local[np.ix_(N,N)] = Cbar_NN
    
    Cbar_global = M.T @ Cbar_local @ M 
    return Cbar_global, rho_eff, Cbar_local

# ------------------------------------------------------------------------------
def em_layer_tangential_normal(df, t1, t2, col_prefix="e"):
    """
    Compute tangential and normal components of a 2nd-order EM tensor
    (e.g., permittivity or conductivity) for a single layer.

    This helper builds the 3x3 symmetric EM tensor of one layer from a
    pandas Series, rotates it into a coordinate system aligned with
    the layer plane defined by ``t1`` and ``t2``, and extracts:
    - the 2x2 tangential block (in-plane components),
    - the scalar normal component,
    in the layer-aligned frame.

    Parameters
    ----------
    df : pandas.Series
        Single-row Series containing the 6 independent components of
        the symmetric 3x3 EM tensor in the global frame. By default,
        the expected keys are ``e11, e12, e13, e22, e23, e33``, where
        ``col_prefix`` = "e". Coefficients are assumed to be given in
        a common global coordinate system.
    t1 : array_like, shape (3,)
        Approximate tangential direction in global coordinates lying
        in the layer plane. It does not need to be normalized; it is
        orthonormalized internally.
    t2 : array_like, shape (3,)
        Second approximate tangential direction in global coordinates.
        Must be linearly independent from ``t1``. The function
        orthonormalizes (t1, t2) via Gram–Schmidt and constructs the
        unit normal as their cross product.

    col_prefix : str, optional
        Prefix used for the tensor component column names. For
        example, if ``col_prefix="e"``, the function looks for
        columns ``e11, e12, e13, e22, e23, e33``.

    Returns
    -------
    Ett : ndarray, shape (2, 2)
        Tangential–tangential block of the rotated EM tensor in the
        layer-aligned frame, corresponding to components along
        (t1_hat, t2_hat) directions.
    Enn : float
        Normal–normal component of the rotated EM tensor in the
        layer-aligned frame, corresponding to the n_hat direction.
    E_local : ndarray, shape (3, 3)
        Full EM tensor in the layer-aligned frame.
    Q : ndarray, shape (3, 3)
        Orthonormal rotation matrix whose columns are the unit
        tangential and normal vectors (t1_hat, t2_hat, n_hat).

    Notes
    -----
    The EM tensor is rotated as a proper 2nd-order tensor via

        E_local = Q.T @ E_global @ Q

    where Q is the 3x3 rotation matrix that maps global coordinates
    into the layer-aligned frame. [web:3][web:98]
    """
    # Orthonormalize t1, t2, build n
    t1 = np.asarray(t1, dtype=float)
    t2 = np.asarray(t2, dtype=float)

    t1 /= np.linalg.norm(t1)
    t2 = t2 - np.dot(t2, t1) * t1
    if np.linalg.norm(t2) < 1e-15:
        raise ValueError("t1 and t2 are parallel or nearly parallel")
    t2 /= np.linalg.norm(t2)

    n = np.cross(t1, t2)
    n /= np.linalg.norm(n)
    t2 = np.cross(n, t1)
    t2 /= np.linalg.norm(t2)

    Q = np.column_stack([t1, t2, n])

    # Build symmetric 3x3 EM tensor from df
    e11 = df[f"{col_prefix}11"]
    e12 = df[f"{col_prefix}12"]
    e13 = df[f"{col_prefix}13"]
    e22 = df[f"{col_prefix}22"]
    e23 = df[f"{col_prefix}23"]
    e33 = df[f"{col_prefix}33"]

    E = np.array([
        [e11, e12, e13],
        [e12, e22, e23],
        [e13, e23, e33],
    ], dtype=float)

    # Rotate to layer-aligned frame
    E_local = Q.T @ E @ Q

    # Tangential indices (0,1), normal index 2
    Ett = E_local[0:2, 0:2]
    Enn = E_local[2, 2]

    return Ett, Enn, E_local, Q

# ------------------------------------------------------------------------------
def em_backus_average(df, t1, t2, thickness_array,tensor_prefix="e"):
    """
    Backus-type averaging of a stack of anisotropic EM layers
    (2nd-order property tensor).

    This function computes a long-wavelength effective 3x3 EM tensor
    (e.g., permittivity or conductivity) for a stack of thin, parallel
    layers. Each layer is described by a symmetric 3x3 tensor in the
    global frame and a thickness. The stack is assumed to be laterally
    homogeneous and composed of layers parallel to the plane spanned
    by ``t1`` and ``t2``.

    For each layer, the EM tensor is rotated into a layer-aligned
    frame, partitioned into tangential (2x2) and normal (scalar)
    components, and combined via thickness-weighted arithmetic and
    harmonic averages along tangential and normal directions,
    respectively. The resulting effective tensor is then rotated back
    to the global coordinates.

    Parameters
    ----------
    df : pandas.DataFrame
        DataFrame containing one row per layer. Each row must provide
        the 6 independent components of a symmetric 3x3 EM tensor
        in the global frame, with column names
        ``f"{tensor_prefix}11"``, ``f"{tensor_prefix}12"``,
        ``f"{tensor_prefix}13"``, ``f"{tensor_prefix}22"``,
        ``f"{tensor_prefix}23"``, ``f"{tensor_prefix}33"``, and the
        layer thickness (column given by ``thickness_col``).
    t1 : array_like, shape (3,)
        Approximate tangential direction in global coordinates lying
        in the layer plane. It will be orthonormalized together with
        ``t2`` to define the layer-aligned frame (t1_hat, t2_hat,
        n_hat).
    t2 : array_like, shape (3,)
        Second approximate tangential direction in global coordinates.
        Must be linearly independent from ``t1``. It is used with
        ``t1`` to construct the layer normal by cross product and
        define the local orthonormal basis.
    tensor_prefix : str, optional
        Prefix for EM tensor component columns. For example, if
        ``tensor_prefix="e"``, the code expects columns
        ``e11, e12, e13, e22, e23, e33``.
    thickness_col : str, optional
        Name of the DataFrame column containing the thickness of each
        layer. Default is ``"h"``.

    Returns
    -------
    E_eff_global : ndarray, shape (3, 3)
        Effective EM property tensor of the Backus-averaged medium in
        the original global coordinate system.
    E_eff_local : ndarray, shape (3, 3)
        Effective EM tensor in the layer-aligned frame, where the
        symmetry axis is aligned with the layer normal.

    Notes
    -----
    In the layer-aligned frame, the effective tensor is constructed as

    * Ett_eff = < Ett_i >  (thickness-weighted arithmetic mean)
    * Enn_eff = < 1 / Enn_i >^{-1}  (thickness-weighted harmonic mean)

    where ``Ett_i`` is the 2x2 tangential block and ``Enn_i`` is the
    normal scalar of the i-th layer, and <> denotes averaging with
    respect to the normalized thickness weights. The effective tensor
    in that frame is then

        E_eff_local = [[Ett_eff(0,0), Ett_eff(0,1), 0],
                       [Ett_eff(1,0), Ett_eff(1,1), 0],
                       [0,             0,          Enn_eff]]

    which is finally rotated back to the global coordinates via

        E_eff_global = Q @ E_eff_local @ Q.T

    where Q is the orthonormal basis matrix built from (t1_hat,
    t2_hat, n_hat). [web:3][web:98]
    """
    # Thickness weights
    h = thickness_array #df[thickness_col].to_numpy(dtype=float)
    w = h / h.sum()

    # We will reuse the same Q for all layers; compute from t1,t2 once
    t1 = np.asarray(t1, dtype=float)
    t2 = np.asarray(t2, dtype=float)

    t1 /= np.linalg.norm(t1)
    t2 = t2 - np.dot(t2, t1) * t1
    if np.linalg.norm(t2) < 1e-15:
        raise ValueError("t1 and t2 are parallel or nearly parallel")
    t2 /= np.linalg.norm(t2)

    n = np.cross(t1, t2)
    n /= np.linalg.norm(n)
    t2 = np.cross(n, t1)
    t2 /= np.linalg.norm(t2)

    Q = np.column_stack([t1, t2, n])

    # Accumulators for Ett and 1/Enn
    Ett_acc = np.zeros((2, 2))
    invEnn_acc = 0.0

    for wi, (_, row) in zip(w, df.iterrows()):
        # Build E and rotate to local frame
        e11 = row[f"{tensor_prefix}11"]
        e12 = row[f"{tensor_prefix}12"]
        e13 = row[f"{tensor_prefix}13"]
        e22 = row[f"{tensor_prefix}22"]
        e23 = row[f"{tensor_prefix}23"]
        e33 = row[f"{tensor_prefix}33"]

        E = np.array([
            [e11, e12, e13],
            [e12, e22, e23],
            [e13, e23, e33],
        ], dtype=float)

        E_local = Q.T @ E @ Q

        Ett = E_local[0:2, 0:2]
        Enn = E_local[2, 2]

        Ett_acc += wi * Ett
        invEnn_acc += wi / Enn

    Ett_eff = Ett_acc
    Enn_eff = 1.0 / invEnn_acc

    E_eff_local = np.zeros((3, 3), dtype=float)
    E_eff_local[0:2, 0:2] = Ett_eff
    E_eff_local[2, 2] = Enn_eff

    E_eff_global = Q @ E_eff_local @ Q.T

    return E_eff_global, E_eff_local
