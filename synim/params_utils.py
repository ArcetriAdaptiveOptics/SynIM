"""Utility functions for handling simulation parameters in SynIM."""

import os
import re
import warnings
import yaml
import datetime
from pathlib import Path
import numpy as np
from astropy.io import fits

import synim as _synim
_synim._require_init(__name__)
from synim import cpuArray, to_xp, cpu_float_dtype

# Import all utility functions from utils
from synim.utils import *

try:
    import specula
except ImportError as exc:
    raise ImportError(
        "params_utils requires SPECULA.\n"
        "Install it with: pip install specula\n"
        "or from: https://github.com/ArcetriAdaptiveOptics/SPECULA"
    ) from exc

# Initialize SPECULA with the SynIM configuration only if the caller has not done it already
if specula.xp is None:
    specula.init(device_idx=_synim.default_target_device_idx,
                 precision=_synim.global_precision)

from specula.calib_manager import CalibManager
from specula.data_objects.ifunc import IFunc
from specula.data_objects.ifunc_inv import IFuncInv
from specula.data_objects.m2c import M2C
from specula.data_objects.simul_params import SimulParams
from specula.data_objects.pupilstop import Pupilstop
from specula.data_objects.subap_data import SubapData
from specula.data_objects.intmat import Intmat
from specula.lib.compute_zern_ifunc import compute_zern_ifunc
from specula.lib.compute_zonal_ifunc import compute_zonal_ifunc
from specula.lib.make_mask import make_mask
from specula.lib.modal_base_generator import make_modal_base_from_ifs_fft
from specula import np as specula_np, xp as specula_xp, cpuArray


def is_simple_config(config):
    """
    Detect if this is a simple SCAO config or a complex MCAO config.
    
    Args:
        config (dict): Configuration dictionary
        
    Returns:
        bool: True for simple SCAO config, False for complex MCAO config
    """
    # Check for multiple DMs
    dm_count = sum(1 for key in config if key.startswith('dm') and key != 'dm')

    # Check for multiple WFSs
    wfs_count = sum(1 for key in config if
                   (key.startswith('sh_') or key.startswith('pyramid')) and key != 'pyramid')

    return dm_count == 0 and wfs_count == 0

def wfs_fov_from_config(wfs_params):
    """
    Extract field of view value from WFS parameters.
    
    Args:
        wfs_params (dict): Dictionary with WFS parameters
        
    Returns:
        float: Field of view in arcseconds
    """
    if wfs_params.get('sensor_fov') is not None:
        wfs_fov_arcsec = wfs_params['sensor_fov']
    elif wfs_params.get('fov') is not None:
        wfs_fov_arcsec = wfs_params['fov']
    elif wfs_params.get('subap_wanted_fov') is not None:
        wfs_fov_arcsec = wfs_params['subap_wanted_fov']
    else:
        wfs_fov_arcsec = 0
    return wfs_fov_arcsec

def determine_source_type(wfs_name):
    """
    Determine the source type from a WFS name.
    
    Args:
        wfs_name (str): Name of the WFS
        
    Returns:
        str: Source type ('lgs', 'ngs', or 'ref')
    """
    if 'lgs' in wfs_name:
        return 'lgs'
    elif 'ngs' in wfs_name:
        return 'ngs'
    elif 'ref' in wfs_name:
        return 'ref'
    return 'ngs'  # default

def extract_source_coordinates(config, wfs_key):
    """
    Extract polar coordinates for a given source.
    
    Args:
        config (dict): Configuration dictionary
        wfs_key (str): Key of the WFS in the config
        
    Returns:
        list: [distance, angle] polar coordinates
    """
    # First check if coordinates are in WFS parameters
    if wfs_key in config and 'gs_pol_coo' in config[wfs_key]:
        return config[wfs_key]['gs_pol_coo']

    # Try to find source corresponding to this WFS
    source_match = re.search(r'((?:lgs|ngs|ref)\d+)', wfs_key)
    if source_match:
        source_key = f'source_{source_match.group(1)}'
        if source_key in config:
            if 'polar_coordinates' in config[source_key]:
                return config[source_key]['polar_coordinates']
            elif 'polar_coordinate' in config[source_key]:
                return config[source_key]['polar_coordinate']

    # Try on_axis_source for simple configs
    if 'on_axis_source' in config:
        if 'polar_coordinates' in config['on_axis_source']:
            return config['on_axis_source']['polar_coordinates']
        elif 'polar_coordinate' in config['on_axis_source']:
            return config['on_axis_source']['polar_coordinate']

    # Default to on-axis
    return [0.0, 0.0]

def extract_source_height(config, wfs_key):
    """
    Extracts the actual height of the source from the configuration.
    If zenithAngleInDeg is present, returns height * airmass.
    If height is not present, returns np.inf.
    """
    # Compute airmass
    if 'main' in config:
        zenith_angle = config['main'].get('zenithAngleInDeg', 0.0)
        zenith_rad = np.deg2rad(zenith_angle)
        airmass = 1.0 / np.cos(zenith_rad)
    else:
        airmass = 1.0

    # First check if coordinates are in WFS parameters
    if wfs_key in config and 'height' in config[wfs_key]:
        return config[wfs_key]['height'] * airmass

    # Try to find source corresponding to this WFS
    source_match = re.search(r'((?:lgs|ngs|ref)\d+)', wfs_key)
    if source_match:
        source_key = f'source_{source_match.group(1)}'
        if source_key in config:
            if 'height' in config[source_key]:
                return config[source_key]['height'] * airmass

    # Try on_axis_source for simple configs
    if 'on_axis_source' in config:
        if 'height' in config['on_axis_source']:
            return config['on_axis_source']['height'] * airmass

    return np.inf  # Default to infinity if no height is specified

def get_tag_or_object(params, base_key, look_for_tag=False, full_config=None):
    """
    Looks for and returns the value associated with '{base_key}_tag' or
    '{base_key}_object' or '{base_key}_ref' in params.
    Returns None if neither is present.
    """
    if f"{base_key}_tag" in params:
        return params[f"{base_key}_tag"]
    elif f"{base_key}_object" in params:
        return params[f"{base_key}_object"]
    elif f"{base_key}_ref" in params:
        ref_name = params[f"{base_key}_ref"]
        # Search in full_config first, then fallback to params
        search_dict = full_config if full_config is not None else params
        if ref_name in search_dict:
            ref_section = search_dict[ref_name]
            if 'tag' in ref_section:
                return ref_section['tag']
            else:
                raise ValueError(f"Referenced section '{ref_name}' does not contain a 'tag'")
        else:
            raise ValueError(f"Referenced section '{ref_name}' not found in config")
    elif f"tag" in params and look_for_tag:
        return params["tag"]
    return None

def load_pupilstop(cm, pupilstop_params, pixel_pupil, pixel_pitch, verbose=False):
    """
    Load or create a pupilstop.
    
    NOTE: Returns numpy array from disk - caller should convert with to_xp if needed
    """

    pupilstop_tag = get_tag_or_object(pupilstop_params, 'pupil_mask', look_for_tag=True)
    if pupilstop_tag is None:
        pupilstop_tag = get_tag_or_object(pupilstop_params, 'pupilstop')
    if pupilstop_tag is not None:
        if verbose:
            print(f"     Loading pupilstop from file, tag: {pupilstop_tag}")
        pupilstop_path = cm.filename('pupilstop', pupilstop_tag)
        pupilstop = Pupilstop.restore(pupilstop_path)
        # *** Returns numpy from FITS file ***
        return pupilstop.A
    else:
        # Create pupilstop from parameters
        mask_diam = pupilstop_params.get('mask_diam', 1.0)
        obs_diam = pupilstop_params.get('obs_diam', 0.0)

        # Create a new Pupilstop instance with the given parameters
        simul_params = SimulParams(pixel_pupil=pixel_pupil, pixel_pitch=pixel_pitch)
        pupilstop = Pupilstop(
            simul_params,
            mask_diam=mask_diam,
            obs_diam=obs_diam,
            target_device_idx=-1,
            precision=0
        )
        # *** Returns numpy ***
        return pupilstop.A

def check_base_mask_matches_pupil(base_mask, pup_mask) -> None:
    """
    Check that a projection basis was defined on the same pupil as the pupil mask.

    The rows of an inverse basis are mapped onto the valid pixels (> 0) of the
    pupil mask in row-major order (see dm2d_to_3d), so the two sets of valid
    pixels must have the same shape. Their position in the frame does not
    matter: the masks are compared after cropping each one to its bounding box,
    so e.g. the same pupil padded to a larger frame is accepted.

    Parameters
    ----------
    base_mask : array_like
        2D mask stored with the basis (mask_inf_func).
    pup_mask : array_like
        2D pupil mask used for the projection.

    Raises
    ------
    ValueError
        If the cropped valid-pixel patterns differ.
    """
    def _crop(mask):
        valid = np.asarray(cpuArray(mask)) > 0
        rows = np.flatnonzero(valid.any(axis=1))
        cols = np.flatnonzero(valid.any(axis=0))
        if rows.size == 0:
            return valid[:0, :0]
        return valid[rows[0]:rows[-1] + 1, cols[0]:cols[-1] + 1]

    base_crop = _crop(base_mask)
    pup_crop = _crop(pup_mask)
    if base_crop.shape == pup_crop.shape and np.array_equal(base_crop, pup_crop):
        return
    detail = ''
    if base_crop.shape == pup_crop.shape:
        detail = f', {int(np.sum(base_crop != pup_crop))} pixels differ'
    raise ValueError(
        f'Projection basis mask does not match the pupil mask: basis mask '
        f'{np.shape(base_mask)} with {int(base_crop.sum())} valid pixels '
        f'(bounding box {base_crop.shape}), pupil mask {np.shape(pup_mask)} with '
        f'{int(pup_crop.sum())} valid pixels (bounding box {pup_crop.shape}){detail}')


def _n_cols_on_disk(path, hdu_name):
    """
    Number of columns (FITS NAXIS1) of the array in HDU *hdu_name* (or HDU 1 if
    there is no HDU with that name) of a FITS file, read from the header only.
    Returns None if *path* is not an existing FITS file.
    """
    if os.path.splitext(path)[1].lower() != '.fits' or not os.path.exists(path):
        return None
    with fits.open(path, memmap=True) as hdul:
        try:
            header = hdul[hdu_name].header
        except KeyError:
            header = hdul[1].header
        return int(header['NAXIS1'])


def count_component_modes(cm, component_params, full_config=None):
    """
    Total number of modes of a DM/layer component defined by files:
    columns of the M2C if there is one, otherwise rows of the influence function.

    Same convention as load_influence_functions() (IFunc.restore() transposes the
    array on disk, and M2C.m2c is [n_actuators, n_modes]), so in both cases it is
    the number of columns of the array on disk. FITS files are read from the header
    only, other formats are loaded.

    Returns:
        int or None: number of modes, None if the component has no influence function file
    """
    ifunc_tag = get_tag_or_object(component_params, 'ifunc', full_config=full_config)
    if ifunc_tag is None:
        return None

    m2c_tag = get_tag_or_object(component_params, 'm2c', full_config=full_config)
    if m2c_tag is not None:
        path = cm.filename('m2c', m2c_tag)
        n_modes = _n_cols_on_disk(path, 'M2C')
        if n_modes is None:
            n_modes = M2C.restore(path).m2c.shape[1]
    else:
        path = cm.filename('ifunc', ifunc_tag)
        n_modes = _n_cols_on_disk(path, 'INFLUENCE_FUNCTION')
        if n_modes is None:
            n_modes = IFunc.restore(path).influence_function.shape[0]
    return int(n_modes)


def load_influence_functions(cm, dm_params, pixel_pupil, verbose=False,
                             is_inverse_basis=False, full_config=None,
                             xp_local=np, float_dtype_local=cpu_float_dtype,
                             as_2d=False):
    """
    Load or generate DM influence functions.
    
    Args:
        cm (CalibManager): SPECULA calibration manager
        dm_params (dict): DM parameters
        pixel_pupil (int): Number of pixels across pupil
        verbose (bool): Whether to print details
        is_inverse_basis (bool): If True, don't convert to 3D (for projection matrices)        
        full_config (dict): Full configuration dictionary (optional)
        xp_local: array module (numpy or cupy) on which the 3D array built
            from influence functions read from file is created. With cupy,
            the 2D influence functions are moved to the GPU (no copy if
            SPECULA already restored them there) and the 3D array is built
            on the GPU.
        float_dtype_local: data type of that 3D array
        as_2d (bool): For a normal basis, return the 2D array (n_modes,
            n_valid_pixels) instead of the 3D array, normalized as
            dm3d_to_2d would return it from the 3D array: the round trip
            through the 3D array is avoided. Created with xp_local.

    Returns:
        tuple: (dm_array, dm_mask) - For DM: 3D array (2D with as_2d),
            For inverse basis: 2D array
    """

    ifunc_tag = get_tag_or_object(dm_params, 'ifunc', full_config=full_config)

    if ifunc_tag is not None:
        if verbose:
            print(f"     Loading influence function from file, tag: {ifunc_tag}")
        ifunc_path = cm.filename('ifunc', ifunc_tag)
        ifunc = IFunc.restore(ifunc_path)

        m2c_tag = get_tag_or_object(dm_params, 'm2c', full_config=full_config)
        if m2c_tag is not None:
            if verbose:
                print(f"     Loading M2C from file, tag: {m2c_tag}")
            m2c_path = cm.filename('m2c', m2c_tag)
            m2c = M2C.restore(m2c_path)
            # multiply the influence function by the M2C
            ifunc.influence_function = m2c.m2c.T @ ifunc.influence_function

        # Check dimensions to determine if this is an inverse basis
        n_rows = ifunc.influence_function.shape[0]
        n_cols = ifunc.influence_function.shape[1]

        if ifunc.mask_inf_func is not None:
            n_valid_pixels = np.sum(ifunc.mask_inf_func > 0.5)
        else:
            raise ValueError("IFunc without mask_inf_func is not supported."
                           " Mask is required.")

        # If n_rows >> n_cols, this is likely an inverse basis (pixels x modes)
        # If n_cols >> n_rows, this is a normal basis (modes x pixels)
        is_inverse = n_rows > n_cols * 2  # Heuristic: if rows >> cols

        if verbose:
            print(f"     Influence function shape: {ifunc.influence_function.shape}")
            print(f"     Valid pixels in mask: {n_valid_pixels}")
            print(f"     Detected as: {'INVERSE basis' if is_inverse else 'NORMAL basis'}")

        # For inverse basis, ALWAYS return 2D
        if is_inverse or is_inverse_basis:
            if verbose:
                print(f"     Returning 2D inverse basis (optimized format)")

            if 'nmodes' in dm_params:
                if ifunc.influence_function.shape[1] > dm_params['nmodes']:
                    ifunc.influence_function = ifunc.influence_function[:, :dm_params['nmodes']]

            # Make sure it's (n_modes, n_pixels) format
            if ifunc.influence_function.shape[0] < ifunc.influence_function.shape[1]:
                # Already correct: n_modes x n_pixels
                return ifunc.influence_function, ifunc.mask_inf_func
            else:
                # Need to transpose: n_pixels x n_modes -> n_modes x n_pixels
                return ifunc.influence_function.T, ifunc.mask_inf_func

        # For normal basis, convert to 3D
        else:
            if 'nmodes' in dm_params:
                if ifunc.influence_function.shape[0] > dm_params['nmodes']:
                    ifunc.influence_function = ifunc.influence_function[:dm_params['nmodes'],:]

            if as_2d:
                return (_modes_2d(ifunc.influence_function, xp_local, float_dtype_local),
                        ifunc.mask_inf_func.copy())

            # Convert influence function from 2D to 3D
            dm_array = dm2d_to_3d(ifunc.influence_function, ifunc.mask_inf_func,
                                  xp_local=xp_local, float_dtype_local=float_dtype_local)
            if verbose:
                print(f"     DM array shape: {dm_array.shape}")
            dm_mask = ifunc.mask_inf_func.copy()
            if verbose:
                print(f"     DM mask shape: {dm_mask.shape}")
                print(f"     DM mask sum: {np.sum(dm_mask)}")
            return dm_array, dm_mask

    elif 'type_str' in dm_params:
        if verbose:
            print(f"     Loading influence function from type_str: {dm_params['type_str']}")

        nmodes = dm_params.get('nmodes', 100)
        obsratio = dm_params.get('obsratio', 0.0)
        npixels = dm_params.get('npixels', pixel_pupil)

        mask_tag = get_tag_or_object(dm_params, 'mask')
        if mask_tag is not None:
            mask_path = cm.filename('pupilstop', mask_tag)
            if verbose:
                print(f"     Loading mask from file, tag: {mask_tag}")
            pupilstop = Pupilstop.restore(mask_path)
            mask = pupilstop.A
        else:
            mask = None
            if verbose:
                print("     No mask provided. Using default mask.")

        z_ifunc, z_mask = compute_zern_ifunc(npixels, nmodes, xp=np, dtype=float,
                                             obsratio=obsratio, diaratio=1.0,
                                             start_mode=0, mask=mask)

        if as_2d:
            return _modes_2d(z_ifunc, xp_local, float_dtype_local), z_mask

        # For Zernike, always return 3D
        dm_array = dm2d_to_3d(z_ifunc, z_mask,
                              xp_local=np, float_dtype_local=cpu_float_dtype)
        if verbose:
            print(f"     DM array shape: {dm_array.shape}")
        dm_mask = z_mask
        if verbose:
            print(f"     DM mask shape: {dm_mask.shape}")
            print(f"     DM mask sum: {np.sum(dm_mask)}")
        return dm_array, dm_mask
    else:
        raise ValueError("No valid influence function configuration found."
                         " Need either 'ifunc_tag', 'ifunc_object', or 'type_str'.")


def _modes_2d(influence_function, xp_local, float_dtype_local):
    """
    2D modes (n_modes, n_valid_pixels) as dm3d_to_2d(dm2d_to_3d(...)) returns
    them: normalized twice (unit RMS, then piston removed), once by each
    conversion. The influence function array is normalized in place when
    it already has the right array type and dtype (no copy): the callers
    pass arrays that are not used afterwards.
    """
    modes = xp_local.ascontiguousarray(to_xp(xp_local, influence_function,
                                             dtype=float_dtype_local))
    normalize_modes(modes, xp_local=xp_local)
    normalize_modes(modes, xp_local=xp_local)
    return modes


def find_slopec_key(wfs_key, params):
    """
    Key of the slopec section of a WFS (e.g. sh_lgs1 -> slopec_lgs1,
    pyramid_ngs1 -> slopec_ngs1, sh1 -> slopec1), falling back to 'slopec'.

    Returns:
        str or None: the key, or None if there is no matching section
    """
    slopec_key = None
    if wfs_key.startswith('sh_'):
        potential_slopec = 'slopec_' + wfs_key[3:]
        if potential_slopec in params:
            slopec_key = potential_slopec
    elif wfs_key.startswith('pyramid_'):
        potential_slopec = 'slopec_' + wfs_key[8:]
        if potential_slopec in params:
            slopec_key = potential_slopec
    # Handle numeric indices (e.g., sh1 -> slopec1)
    elif any(char.isdigit() for char in wfs_key):
        numeric_part = ''.join(char for char in wfs_key if char.isdigit())
        potential_slopec = f'slopec{numeric_part}'
        if potential_slopec in params:
            slopec_key = potential_slopec

    # Check standard slopec key
    if slopec_key is None and 'slopec' in params:
        slopec_key = 'slopec'
    return slopec_key


def find_subapdata(cm, wfs_params, wfs_key, params, verbose=False, require_file=True):
    """
    Find and load SubapData for valid subapertures.

    Parameters
    ----------
    require_file : bool, optional
        If True, a subapdata tag/path that resolves to a non-existing file raises
        FileNotFoundError. If False, missing files are silently treated as absent.

    NOTE: Returns numpy array from disk - caller should convert with to_xp if needed

    Returns:
        numpy.ndarray: Array of valid subaperture indices (numpy) or None
    """

    subap_path = None
    subap_tag = None

    # First check - Try to get subapdata from WFS params
    subap_tag = get_tag_or_object(wfs_params, 'subapdata')
    if subap_tag is not None:
        if verbose:
            print("     Loading subapdata from file, tag:", subap_tag)
        subap_path = cm.filename('subapdata', subap_tag)

    # Second check - Try to find corresponding slopec section based on WFS name
    elif wfs_key is not None:
        slopec_key = find_slopec_key(wfs_key, params)

        if slopec_key:
            slopec_params = params[slopec_key]
            subap_tag = get_tag_or_object(slopec_params, 'subapdata')
            if subap_tag is not None:
                if verbose:
                    print(f"     Loading subapdata from {slopec_key}, tag:", subap_tag)
                subap_path = cm.filename('subapdata', subap_tag)

    # Third check - Try generic slopec section
    elif 'slopec' in params:
        slopec_params = params['slopec']
        subap_tag = get_tag_or_object(slopec_params, 'subapdata')
        if subap_tag is not None:
            if verbose:
                print("     Loading subapdata from slopec, tag:", subap_tag)
            subap_path = cm.filename('subapdata', subap_tag)

    if subap_path is None:
        if verbose:
            print("     No subapdata file found. Using default.")
        return None

    if not os.path.exists(subap_path):
        if require_file:
            raise FileNotFoundError(
                f"SubapData file declared but not found for {wfs_key}: {subap_path}"
            )
        if verbose:
            print(f"     Subapdata tag found but file is missing: {subap_path}")
        return None

    if verbose:
        print("     Subapdata file found:", subap_path)

    # Try to load the subapdata if a path was found
    if subap_path and os.path.exists(subap_path):
        if verbose:
            print("     Loading subapdata from file:", subap_path)
        subap_data = SubapData.restore(subap_path)

        # Preserve the original SubapData ordering used by SH Slopec.
        # This aligns idx_valid_sa ordering with flux_per_subaperture vectors.
        if hasattr(subap_data, 'display_map') and subap_data.display_map is not None:
            display_map = cpuArray(subap_data.display_map, dtype=np.int64)
            if display_map.ndim == 1 and display_map.size == subap_data.n_subaps:
                coords = np.column_stack(
                    np.unravel_index(display_map, (subap_data.nx, subap_data.ny))
                )
                return coords.astype(np.int64)

        # Fallback: derive valid coordinates from the mask if display_map is not usable.
        coords = np.transpose(np.asarray(np.where(cpuArray(subap_data.single_mask()))))
        sort_idx = np.lexsort((coords[:, 0], coords[:, 1]))
        return coords[sort_idx].astype(np.int64)

    return None

def insert_interaction_matrix_part(im_full, intmat_obj, mode_idx,
                                   slope_idx_start, slope_idx_end, verbose=False):
    """
    Insert part of an interaction matrix into a combined matrix.
    
    Args:
        im_full (numpy.ndarray): Target combined interaction matrix
        intmat_obj (Intmat): Source interaction matrix object
        mode_idx (list): Indices of modes to extract
        slope_idx_start (int): Start index for slopes in target matrix
        slope_idx_end (int): End index for slopes in target matrix
        verbose (bool): Whether to print details
        
    Returns:
        bool: True if insertion was successful
    """
    # Make sure we don't exceed matrix dimensions
    if not mode_idx or slope_idx_end > im_full.shape[1]:
        if verbose:
            print(f"  Warning: Invalid indices for matrix insertion")
        return False

    # Calculate how many modes we can actually use from this IM
    available_dm_modes = intmat_obj.intmat.shape[0]
    actual_mode_indices = [idx for idx in mode_idx if idx < available_dm_modes]

    if not actual_mode_indices:
        if verbose:
            print(f"  Warning: No valid mode indices. "
                  f"Available modes: {available_dm_modes}, requested: {mode_idx}")
        return False

    # Insert the valid modes into our combined matrix
    n_slopes = slope_idx_end - slope_idx_start
    im_full[mode_idx, slope_idx_start:slope_idx_end] = \
        intmat_obj.intmat[actual_mode_indices, :n_slopes]

    if verbose:
        print(f"  Inserted {len(actual_mode_indices)} modes at indices {actual_mode_indices}, "
              f"slopes {slope_idx_start}:{slope_idx_end}")

    return True

def build_source_filename_part(source_config, zenith_angle=None):
    """
    Build the source-specific part of the filename.
    
    Args:
        source_config (dict): Source configuration parameters
        zenith_angle (float, optional): Zenith angle override
        
    Returns:
        str: Source filename component
    """
    parts = []

    # Polar coordinates
    if 'polar_coordinate' in source_config or 'polar_coordinates' in source_config:
        pol_coords = source_config.get('polar_coordinate', source_config.get('polar_coordinates'))
        if isinstance(pol_coords, (list, tuple)) and len(pol_coords) >= 2:
            # Format: pdXXaYY where XX is angle in arcsec, YY is azimuth in degrees
            angle_arcsec = pol_coords[0]
            azimuth_deg = pol_coords[1]
            parts.append(f"pd{angle_arcsec:.1f}a{azimuth_deg:.0f}")

    # Height
    height = source_config.get('height', float('inf'))
    if zenith_angle is not None:
        zenith_rad = np.deg2rad(zenith_angle)
        airmass = 1.0 / np.cos(zenith_rad)
        height *= airmass
    if height != float('inf'):
        parts.append(f"h{height:.0f}")

    # Join all parts with underscore
    return "_".join(parts) if parts else "on_axis"


def build_pupil_filename_part(pupil_params):
    """
    Build filename part for pupil parameters.
    
    Args:
        pupil_params (dict): Pupil configuration
        
    Returns:
        list: Filename parts for pupil
    """
    parts = []

    if pupil_params:
        ps = pupil_params.get('pixel_pupil', 0)
        pp = pupil_params.get('pixel_pitch', 0)
        parts.append(f"ps{ps}p{pp:.4f}")

        if 'obsratio' in pupil_params and pupil_params['obsratio'] > 0:
            parts.append(f"o{pupil_params['obsratio']:.3f}")

    return parts

def build_wfs_filename_part(wfs_config, wfs_type=None):
    """
    Build the WFS-specific part of the filename.
    
    Args:
        wfs_config (dict): WFS configuration parameters
        wfs_type (str, optional): WFS type for context
        
    Returns:
        str: WFS filename component
    """
    parts = []

    # WFS type
    wfs_class = wfs_config.get('class', 'sh')

    # Number of subapertures or pupil diameter
    if 'subap_on_diameter' in wfs_config:
        n_subaps = wfs_config['subap_on_diameter']
        parts.append(f"{wfs_class}{n_subaps}x{n_subaps}")
    elif 'pup_diam' in wfs_config:
        pup_diam = wfs_config['pup_diam']
        parts.append(f"{wfs_class}{pup_diam}")

    # Wavelength
    if 'wavelength' in wfs_config:
        wl = wfs_config['wavelength']
        parts.append(f"wl{wl:.0f}")

    # Field of view
    if 'sensor_pxscale' in wfs_config and 'subap_npx' in wfs_config:
        fov = wfs_config['sensor_pxscale'] * wfs_config['subap_npx']
        parts.append(f"fv{fov:.1f}")

    # Number of pixels
    if 'subap_npx' in wfs_config:
        npx = wfs_config['subap_npx']
        parts.append(f"np{npx}")

    # Shifts
    if 'xShiftPhInPixel' in wfs_config or 'yShiftPhInPixel' in wfs_config:
        x_shift = wfs_config.get('xShiftPhInPixel', 0)
        y_shift = wfs_config.get('yShiftPhInPixel', 0)
        parts.append(f"shiftX{x_shift}Y{y_shift}")

    # Rotation
    if 'rotAnglePhInDeg' in wfs_config:
        parts.append(f"rot{wfs_config['rotAnglePhInDeg']}")

    # Magnification
    if 'magnification' in wfs_config:
        parts.append(f"mag{wfs_config['magnification']:.3f}")

    # Anamorphosis
    if 'anamorph90' in wfs_config:
        parts.append(f"an90d{wfs_config['anamorph90']:.3f}")
    if 'anamorph45' in wfs_config:
        parts.append(f"an45d{wfs_config['anamorph45']:.3f}")

    return "_".join(parts) if parts else "wfs"


def build_component_filename_part(component_config, component_type='dm', 
                                  include_height=True, n_modes_override=None,
                                  full_config=None):
    """
    Build the DM/Layer-specific part of the filename.
    
    Args:
        component_config (dict): DM or Layer configuration parameters
        component_type (str): Type of component ('dm' or 'layer')
        include_height (bool): Whether to include height in the output
        n_modes_override (int, optional): Number of modes ACTUALLY USED.
                                         Only adds suffix if < total nmodes.
        full_config (dict, optional): Full configuration for reference lookups
        
    Returns:
        str: DM or Layer filename component
    """
    parts = []

    # Only include height if requested
    if include_height:
        prefix = 'layH' if component_type == 'layer' else 'dmH'
        parts.append(f"{prefix}{component_config.get('height', 0.0):.1f}")

    ifunc_tag = get_tag_or_object(component_config, 'ifunc', full_config=full_config)
    if ifunc_tag is not None:
        parts.append(f"ifunc_{ifunc_tag}")

    m2c_tag = get_tag_or_object(component_config, 'm2c', full_config=full_config)
    if m2c_tag is not None:
        # *** Check if m2c_tag already contains "modes" ***
        if 'modes' in m2c_tag.lower():
            # Tag already has modes info (e.g., "base_162px_41acts_1260modes")

            if n_modes_override is not None:
                # Need to add override info
                # Extract total modes from tag if possible
                import re
                match = re.search(r'(\d+)modes', m2c_tag, re.IGNORECASE)
                if match:
                    nmodes_in_tag = int(match.group(1))

                    # Only add suffix if using fewer modes
                    if n_modes_override < nmodes_in_tag:
                        parts.append(f"m2c_{m2c_tag}_{n_modes_override}modes")
                    else:
                        # Using all modes from tag
                        parts.append(f"m2c_{m2c_tag}")
                else:
                    # Can't parse, just add the tag with override
                    parts.append(f"m2c_{m2c_tag}_{n_modes_override}modes")
            else:
                # No override, just use the tag as-is
                parts.append(f"m2c_{m2c_tag}")
        else:
            # Tag doesn't contain "modes", add it from config
            nmodes_total = component_config.get('nmodes', None)

            if n_modes_override is not None and nmodes_total is not None:
                # Only add suffix if using fewer modes
                if n_modes_override < nmodes_total:
                    parts.append(f"m2c_{m2c_tag}_{n_modes_override}modes")
                else:
                    # Using all modes
                    parts.append(f"m2c_{m2c_tag}_{nmodes_total}modes")
            elif nmodes_total is not None:
                # No override, use total
                parts.append(f"m2c_{m2c_tag}_{nmodes_total}modes")
            else:
                # No modes info
                parts.append(f"m2c_{m2c_tag}")

    return "_".join(parts) if parts else component_type


def parse_params_file(file_path):
    """
    Parse a parameters file (YAML or .pro) and return its contents as a dictionary.

    Args:
        file_path (str): Path to the parameters file.

    Returns:
        dict: Parsed data as a dictionary.
    """
    if file_path.endswith('.yml') or file_path.endswith('.yaml'):
        with open(file_path, 'r') as file:
            return yaml.safe_load(file)
    elif file_path.endswith('.pro'):
        raise ValueError(
            f"Unsupported file format: {file_path}. SynIM now uses standard .yaml files. "
            "Please convert your legacy .pro file using the provided 'convert_pro_file.py' tool."
        )
    else:
        raise ValueError(f"Unsupported file format: {file_path}")


def extract_wfs_list(config):
    """Extract all WFS configurations from config"""
    wfs_list = []

    # Find Pyramid WFSs
    for key in config:
        if key == 'pyramid' or (
            isinstance(key, str) and (key.startswith('pyramid') or key == 'pyr')
        ):
            wfs_list.append({
                'name': key,
                'type': 'pyr',
                'index': re.findall(r'\d+', key)[0] if re.findall(r'\d+', key) else '1',
                'config': config[key]
            })

    # Find Shack-Hartmann WFSs
    for key in config:
        if key == 'sh' or key.startswith('sh_') or key.startswith('sh'):
            wfs_list.append({
                'name': key,
                'type': 'sh', 
                'index': re.findall(r'\d+', key)[0] if re.findall(r'\d+', key) else '1',
                'config': config[key]
            })

    return wfs_list

def extract_dm_list(config):
    """Extract all DM configurations from config"""
    dm_list = []

    # Collect numbered DMs (dm1, dm2, ...) using strict pattern
    for key in config:
        if isinstance(key, str) and re.match(r'^dm\d+$', key):
            dm_list.append({
                'name': key,
                'index': re.findall(r'\d+', key)[0],
                'config': config[key]
            })

    # Fall back to bare 'dm' key only when no numbered DMs were found,
    # to avoid duplicate index '1' when both 'dm' and 'dm1' exist in config.
    if len(dm_list) == 0 and 'dm' in config:
        dm_list.append({
            'name': 'dm',
            'index': '1',
            'config': config['dm']
        })

    return dm_list


def extract_layer_list(config):
    """Extract all layer configurations from config"""
    layer_list = []

    for key in config:
        if isinstance(key, str) and key.startswith('layer'):
            layer_list.append({
                'name': key,
                'index': re.findall(r'\d+', key)[0] if re.findall(r'\d+', key) else '1',
                'config': config[key]
            })

    return layer_list

def extract_source_info(config, wfs_name):
    """Extract source information related to a specific WFS"""
    source_info = {}

    # Check both formats: direct reference or connection through prop
    if 'inputs' in config[wfs_name] and 'in_ef' in config[wfs_name]['inputs']:
        source_ref = config[wfs_name]['inputs']['in_ef']

        # Format might be 'prop.out_source_lgs1_ef' or direct 'out_source_lgs1_ef'
        match = re.search(r'out_(\w+)_ef', source_ref)
        if match:
            source_name = match.group(1)

            # Find the source in the config
            if source_name in config:
                source = config[source_name]
                source_info['type'] = 'lgs' if 'lgs' in source_name else 'ngs'
                source_info['name'] = source_name
                if 'polar_coordinate' in source or 'polar_coordinates' in source:
                    source_info['pol_coords'] = source.get(
                        'polar_coordinate', source.get('polar_coordinates')
                    )
                if 'height' in source:
                    source_info['height'] = source['height']
                if 'wavelengthInNm' in source:
                    source_info['wavelength'] = source['wavelengthInNm']

    # Direct reference within source objects (for simple YAML)
    if not source_info and 'on_axis_source' in config:
        source_info['type'] = 'ngs'
        source_info['name'] = 'on_axis_source'
        if config['on_axis_source'].source.get('polar_coordinate', source.get('polar_coordinates')):
            source_info['pol_coords'] = config['on_axis_source'].get(
                'polar_coordinate', config['on_axis_source'].get('polar_coordinates')
            )
        else:
            source_info['pol_coords'] = [0, 0]
        source_info['wavelength'] = config['on_axis_source'].get('wavelengthInNm', 750)

    return source_info


def extract_opt_list(params):
    """
    Extract list of optical sources (source_optX) from parameters.
    
    Args:
        params (dict): Configuration dictionary
        
    Returns:
        list: List of dictionaries with optical source information:
            - 'name': Source name (e.g., 'source_opt1')
            - 'index': Source index (1-based, as integer)
            - 'config': Configuration dictionary for this source
    """
    # Try YAML format first
    proj_params = extract_projection_params(params)
    if proj_params is not None:
        # Convert projection format to opt_list format
        opt_list = []
        for i, src in enumerate(proj_params['opt_sources']):
            opt_list.append({
                'name': f'opt{i+1}',
                'index': i+1,
                'config': src  # Already has 'polar_coordinates' and 'weight'
            })
        return opt_list

    # Fallback: IDL- style source_optX format
    opt_list = []
    pattern = re.compile(r'^source_opt(\d+)$')
    for key in params.keys():
        match = pattern.match(key)
        if match:
            opt_index = int(match.group(1))
            opt_list.append({
                'name': key,
                'index': opt_index,
                'config': params[key]
            })

    # Sort by index
    opt_list.sort(key=lambda x: x['index'])
    return opt_list


def validate_opt_sources(params, verbose=False):
    """
    Validate optical source configurations.
    
    Args:
        params (dict): Configuration dictionary
        verbose (bool): Whether to print validation messages
        
    Returns:
        bool: True if all sources are valid
        
    Raises:
        ValueError: If validation fails
    """
    opt_list = extract_opt_list(params)

    if len(opt_list) == 0:
        if verbose:
            print("Warning: No optical sources (source_optX) found in configuration")
        return True

    for opt in opt_list:
        opt_name = opt['name']
        opt_config = opt['config']

        # Check required fields
        if 'polar_coordinate' in opt_config:
            pc_string = 'polar_coordinate'
        elif 'polar_coordinates' in opt_config:
            pc_string = 'polar_coordinates'
        else:
            raise ValueError(f"{opt_name} missing required field:"
                             f" polar_coordinate or polar_coordinates")

        # Validate polar_coordinate format
        pol_coo = opt_config[pc_string]
        if not isinstance(pol_coo, (list, tuple)) or len(pol_coo) != 2:
            raise ValueError(
                f"{opt_name}.{pc_string} must be [distance, angle], "
                f"got {pol_coo}"
            )

        # Set defaults for optional fields
        if 'height' not in opt_config:
            opt_config['height'] = float('inf')
            if verbose:
                print(f"{opt_name}: height not specified, using infinity (NGS)")

        if 'weight' not in opt_config:
            opt_config['weight'] = 1.0
            if verbose:
                print(f"{opt_name}: weight not specified, using 1.0")

    if verbose:
        print(f"Validated {len(opt_list)} optical sources")
        for opt in opt_list:
            pol_coo = opt['config'][pc_string]
            height = opt['config']['height']
            weight = opt['config']['weight']
            h_str = f"{height:.0f}m" if not np.isinf(height) else "inf (NGS)"
            print(f"  {opt['name']}: [{pol_coo[0]:.1f}\", {pol_coo[1]:.0f} deg] "
                  f"h={h_str}, w={weight:.2f}")

    return True


def generate_im_filename(params_file, wfs_type=None,
                         wfs_index=None, dm_index=None,
                         layer_index=None, n_modes=None,
                         slope_method='derivatives',
                         timestamp=False, verbose=False):
    """
    Generate the interaction matrix filename for a given WFS-DM/Layer combination.
    
    Args:
        params_file (str or dict): Path to configuration file or dictionary
        wfs_type (str, optional): Type of WFS source ('lgs', 'ngs', 'ref')
        wfs_index (int, optional): Index of the WFS (1-based)
        dm_index (int, optional): Index of the DM (1-based)
        layer_index (int, optional): Index of the Layer (1-based)
        n_modes (int, optional): Number of modes used (if limited)
        slope_method (str): Slope computation method ('derivatives' or 'telsum').
            When not 'derivatives', the method name is appended to the filename.
        timestamp (bool): Whether to include a timestamp in the filename
        verbose (bool): Whether to print detailed information
        
    Returns:
        str: Generated filename
    """
    # Check that only one of dm_index or layer_index is specified
    if dm_index is not None and layer_index is not None:
        raise ValueError("Cannot specify both dm_index and layer_index")

    if dm_index is None and layer_index is None:
        raise ValueError("Must specify either dm_index or layer_index")

    # Load configuration if needed
    if isinstance(params_file, str):
        params = parse_params_file(params_file)
    else:
        params = params_file

    # Get main parameters
    main_params = params.get('main', {})

    # Find the WFS configuration
    wfs_key = None
    if wfs_type and wfs_index:
        wfs_key = f"sh_{wfs_type}{wfs_index}"
    elif wfs_type:
        wfs_key = f"sh_{wfs_type}1"  # Default to first WFS of this type

    if wfs_key and wfs_key not in params:
        # Try without index
        wfs_key = f"sh_{wfs_type}"
        if wfs_key not in params:
            if verbose:
                print(f"Warning: WFS key {wfs_key} not found in configuration")
            wfs_key = None

    # Build filename components
    filename_parts = ["IM_syn"]

    # Add source information
    if wfs_key:
        # Extract source configuration
        source_config = extract_source_config(params, wfs_key)
        source_info = build_source_filename_part(
            source_config,
            zenith_angle=main_params.get('zenithAngleInDeg', None),
        )
        filename_parts.append(source_info)

        # Add WFS information
        wfs_params = params[wfs_key]
        wfs_info = build_wfs_filename_part(wfs_params, wfs_type)
        filename_parts.append(wfs_info)

    # Add DM or Layer information
    if dm_index is not None:
        dm_key = f"dm{dm_index}"
        if dm_key in params:
            dm_info = build_component_filename_part(
                params[dm_key],
                'dm',
                n_modes_override=n_modes,
                full_config=params
            )
            filename_parts.append(dm_info)
        elif dm_index == 1 and "dm" in params:
            # Fallback: use 'dm' if 'dm1' not found and index==1
            dm_info = build_component_filename_part(
                params["dm"],
                'dm',
                n_modes_override=n_modes,
                full_config=params
            )
            filename_parts.append(dm_info)
    else:
        layer_key = f"layer{layer_index}"
        if layer_key in params:
            layer_info = build_component_filename_part(
                params[layer_key],
                'layer',
                n_modes_override=n_modes,
                full_config=params
            )
            filename_parts.append(layer_info)

    # Add slope method suffix when not the default
    if slope_method and slope_method != 'derivatives':
        filename_parts.append(slope_method)

    # Add timestamp if requested
    if timestamp:
        from datetime import datetime
        timestamp_str = datetime.now().strftime("%Y%m%d_%H%M%S")
        filename_parts.append(timestamp_str)

    # Join parts and add extension
    filename = "_".join(filename_parts) + ".fits"

    return filename


def extract_source_config(params, wfs_key):
    """
    Extract source configuration from WFS key.
    
    Args:
        params (dict): Full configuration
        wfs_key (str): WFS key (e.g., 'sh_lgs1')
        
    Returns:
        dict: Source configuration
    """
    # Extract source type and index from WFS key
    import re
    match = re.search(r'(lgs|ngs|ref)(\d*)', wfs_key)
    if match:
        source_type = match.group(1)
        source_index = match.group(2) if match.group(2) else '1'
        source_key = f"source_{source_type}{source_index}"

        if source_key in params:
            return params[source_key]

    # Default configuration
    return {
        'polar_coordinates': [0.0, 0.0],
        'height': float('inf') if 'ngs' in wfs_key or 'ref' in wfs_key else 90000.0
    }


def extract_projection_params(params):
    proj_params = params.get('projection', {})
    if not proj_params:
        return None

    reg_factor = proj_params.get('reg_factor', 1e-6)
    ifunc_inv_tag = proj_params['ifunc_inverse_tag']
    nmodes = proj_params.get('nmodes', None)

    opt_sources = proj_params['opt_sources']
    polar_coordinates = opt_sources['polar_coordinates']  # list of [r, theta]
    weights = opt_sources['weights']

    if len(polar_coordinates) != len(weights):
        raise ValueError(f"Mismatch: {len(polar_coordinates)} coordinates vs"
                         f" {len(weights)} weights")

    # Build the projection parameters dictionary
    source_list = []
    for (r, theta), weight in zip(polar_coordinates, weights):
        source_list.append({
            'polar_coordinates': [r, theta],
            'weight': weight
        })

    return {
        'reg_factor': reg_factor,
        'ifunc_inverse_tag': ifunc_inv_tag,
        'nmodes': nmodes,
        'opt_sources': source_list
    }


def generate_pm_filename(config_file, opt_index=None,
                        dm_index=None, layer_index=None,
                        timestamp=False, verbose=False):
    """
    Generate a specific projection matrix filename based on optical source and DM/layer indices.

    Args:
        config_file (str or dict): Path to YAML/PRO configuration file or config dictionary
        opt_index (int, optional): Index of the optical source to use (1-based)
        dm_index (int, optional): Index of the DM to use (1-based)
        layer_index (int, optional): Index of the layer to use (1-based)
        timestamp (bool, optional): Whether to include timestamp in the filename
        verbose (bool, optional): Whether to print verbose output

    Returns:
        str: Filename for the projection matrix with the specified parameters
    """
    # Check if both dm_index and layer_index are provided
    if dm_index is not None and layer_index is not None:
        raise ValueError("Cannot specify both dm_index and layer_index at the same time")

    if dm_index is None and layer_index is None:
        raise ValueError("Must specify either dm_index or layer_index")

    # Load configuration
    if isinstance(config_file, str):
        config = parse_params_file(config_file)
    else:
        config = config_file

    # Convert indices to strings for comparison
    opt_index_str = str(opt_index) if opt_index is not None else None
    dm_index_str = str(dm_index) if dm_index is not None else None
    layer_index_str = str(layer_index) if layer_index is not None else None

    # Find all optical sources
    opt_sources = extract_opt_list(config)

    # Extract DM and layer configurations
    dm_list = extract_dm_list(config) if dm_index is not None else []
    layer_list = extract_layer_list(config) if layer_index is not None else []

    # Filter optical sources based on opt_index
    if opt_index_str:
        filtered_sources = [src for src in opt_sources if src['index'] == int(opt_index_str)]
    else:
        filtered_sources = opt_sources

    # Filter DM or layer list based on provided index
    if dm_index_str:
        filtered_components = [dm for dm in dm_list if dm['index'] == dm_index_str]
        component_type = "dm"
    elif layer_index_str:
        filtered_components = [layer for layer in layer_list if layer['index'] == layer_index_str]
        component_type = "layer"
    else:
        # Default to first DM if no specific component requested
        filtered_components = dm_list
        component_type = "dm"

    # If we couldn't find matching source or component, return None
    if not filtered_sources or not filtered_components:
        if not filtered_sources:
            print("Warning: No matching optical source found with the specified parameters")
        if not filtered_components:
            print("Warning: No matching DM or layer found with the specified parameters")
        return None

    # Select the first source and component from the filtered lists
    selected_source = filtered_sources[0]
    selected_component = filtered_components[0]

    if verbose:
        print(f"Selected optical source: {selected_source['name']}"
              f" (index: {selected_source['index']})")
        print(f"Selected {component_type}: {selected_component['name']}"
              f" (index: {selected_component['index']})")

    # Extract source information
    source_config = selected_source['config']
    source_coords = source_config.get('polar_coordinates', None)
    if source_coords is None:
        source_coords = source_config.get('polar_coordinate', [0.0, 0.0])
    source_height = source_config.get('height', float('inf'))

    # Extract component configuration
    component_config = selected_component['config']
    component_height = component_config.get('height', 0)

    # *** Extract nmodes and start_mode ***
    component_nmodes = component_config.get('nmodes', None)
    component_start_mode = component_config.get('start_mode', 0)

    # Generate filename parts
    base_name = "PM_syn"
    parts = [base_name]

    # Source coordinates
    if source_coords and (source_coords[0] != 0.0 or source_coords[1] != 0.0):
        dist, angle = source_coords
        parts.append(f"pd{dist:.1f}a{angle:.0f}")
    else:
        parts.append("pd0.0a0")

    # Source height (only include if not infinite)
    if not np.isinf(source_height):
        parts.append(f"h{source_height:.0f}")

    # *** Component part - always use "dm" prefix, include modes info ***
    # Component height
    parts.append(f"dmH{component_height:.1f}")

    # *** Add modes information ***
    if component_nmodes is not None:
        if component_start_mode > 0:
            # Format: mn{nmodes}s{start_mode}
            # Actual modes used = nmodes - start_mode
            actual_modes = component_nmodes - component_start_mode
            parts.append(f"mn{actual_modes}s{component_start_mode}")
        else:
            # Format: mn{nmodes}
            parts.append(f"mn{component_nmodes}")

    # Add ifunc/m2c tags
    ifunc_tag = get_tag_or_object(component_config, 'ifunc',
                                  full_config=config)
    if ifunc_tag is not None:
        parts.append(f"ifunc_{ifunc_tag}")

    m2c_tag = get_tag_or_object(component_config, 'm2c',
                                full_config=config)
    if m2c_tag is not None:
        parts.append(f"m2c_{m2c_tag}")

    # Add timestamp if requested
    if timestamp:
        import datetime
        ts = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
        parts.append(ts)

    # Join all parts with underscores and add extension
    filename = "_".join(parts) + ".fits"
    return filename


def generate_pm_filenames(config_file, timestamp=False):
    """
    Generate projection matrix filenames for all optical source and DM combinations.
    
    Args:
        config_file (str or dict): Path to YAML/PRO file or config dictionary
        timestamp (bool, optional): Whether to include timestamp in filenames
        
    Returns:
        list: List of projection matrix filenames
    """
    # Load configuration
    if isinstance(config_file, str):
        config = parse_params_file(config_file)
    else:
        config = config_file

    # Find all optical sources
    opt_sources = extract_opt_list(config)

    # Extract all DM configurations
    dm_list = extract_dm_list(config)

    # Output list of filenames
    filenames = []

    # Generate filenames for all optical source and DM combinations
    for source in opt_sources:
        source_config = source['config']
        source_coords = source_config.get('polar_coordinate',
                                          source_config.get('polar_coordinates',
                                                            [0.0, 0.0]))
        source_height = source_config.get('height', float('inf'))

        for dm in dm_list:
            dm_config = dm['config']
            dm_height = dm_config.get('height', 0)

            # Generate filename parts
            base_name = "PM_syn"
            parts = [base_name]

            # Specific source identifier
            parts.append(f"opt{source['index']}")

            # Source coordinates
            if source_coords:
                dist, angle = source_coords
                parts.append(f"pd{dist:.1f}a{angle:.0f}")

            # Source height (only include if not infinite)
            if not np.isinf(source_height):
                parts.append(f"h{source_height:.0f}")

            # DM info
            parts.append(f"dm{dm['index']}")
            parts.append(f"dmH{dm_height}")

            # Add DM-specific parts
            parts.extend(build_component_filename_part(dm_config, 'dm',
                                                       full_config=config))

            # Add timestamp if requested
            if timestamp:
                ts = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
                parts.append(ts)

            # Join all parts with underscores and add extension
            filename = "_".join(parts) + ".fits"
            filenames.append(filename)

    return filenames


def generate_cov_filename(component_config, pup_diam_m, r0, L0,
                          full_config=None):
    """
    Generate a unique filename for a covariance matrix, handling _tag/_object.
    Args:
        component_config (dict): DM or layer config
        component_type (str): 'dm' or 'layer'
        pup_diam_m (float): pupil diameter in meters
        r0 (float): Fried parameter
        L0 (float): Outer scale
        full_config (dict): overall config
    Returns:
        str: filename
    """
    # Prefer m2c_tag, then ifunc_tag, then fallback
    base_tag = get_tag_or_object(component_config, 'm2c',
                                 full_config=full_config)
    if base_tag is None:
        base_tag = get_tag_or_object(component_config, 'ifunc',
                                     full_config=full_config)

    diam_str = f"{pup_diam_m:.1f}".strip()
    r0_str = f"{r0:.3f}".strip()
    L0_str = f"{L0:.1f}".strip()

    filename = f"covariance_{base_tag}_{diam_str}diam_{r0_str}r0_{L0_str}L0.fits"
    return filename, base_tag


def compute_layer_weights_from_turbulence(params,
                                          component_indices,
                                          component_type='layer',
                                          verbose=False):
    """
    Compute layer weights from atmospheric turbulence profile.
    
    Associates each layer/DM with the nearest turbulence height and assigns
    the corresponding CN² contribution as weight.
    
    Args:
        params (dict): Configuration dictionary with 'atmo' section
        component_indices (list): List of component indices to compute weights for
        component_type (str): Type of component ('layer' or 'dm')
        verbose (bool): Whether to print detailed information
        
    Returns:
        numpy.ndarray: Normalized weights for each component (sum to 1)
        
    Raises:
        ValueError: If 'atmo' section or required fields are missing
    """
    if 'atmo' not in params:
        raise ValueError("'atmo' section not found in configuration. Cannot compute layer weights.")

    atmo = params['atmo']

    cn2_key = 'cn2'
    if 'Cn2' in atmo:
        cn2_key = 'Cn2'
    elif 'CN2' in atmo:
        cn2_key = 'CN2'

    # Get turbulence profile
    if 'heights' not in atmo or cn2_key not in atmo:
        raise ValueError("'atmo.heights' and 'atmo.cn2' must be specified"
                         " for automatic weight computation")

    turb_heights = np.asarray(atmo['heights'], dtype=float)
    turb_cn2 = np.asarray(atmo[cn2_key], dtype=float)

    if turb_heights.ndim != 1 or turb_cn2.ndim != 1:
        raise ValueError("'atmo.heights' and 'atmo.cn2' must be 1D arrays")

    if len(turb_heights) != len(turb_cn2):
        raise ValueError(f"Mismatch: {len(turb_heights)} heights vs {len(turb_cn2)} CN^2 values")

    if not np.all(np.isfinite(turb_heights)) or not np.all(np.isfinite(turb_cn2)):
        raise ValueError("'atmo.heights' and 'atmo.cn2' must contain finite values")

    cn2_sum = np.sum(turb_cn2)
    if cn2_sum <= 0:
        raise ValueError("Sum of 'atmo.cn2' must be > 0")

    # IDL-compatible airmass scaling: alt *= 1 / cos(zenithAngleInDeg)
    main_params = params.get('main', {})
    zenith_deg = float(main_params.get('zenithAngleInDeg', 0.0) or 0.0)
    cos_zenith = np.cos(np.deg2rad(zenith_deg))
    if cos_zenith <= 0:
        raise ValueError("Invalid zenithAngleInDeg: cos(zenithAngleInDeg) must be > 0")
    airmass = 1.0 / cos_zenith
    turb_heights_eff = turb_heights * airmass

    # Normalize CN² to sum to 1
    turb_cn2_norm = turb_cn2 / cn2_sum

    if verbose:
        print(f"\n{'='*60}")
        print(f"Computing Layer Weights from Atmospheric Profile")
        print(f"{'='*60}")
        print(f"  Zenith angle [deg]: {zenith_deg}")
        print(f"  Airmass: {airmass:.6f}")
        print(f"  Turbulence heights (original): {turb_heights}")
        print(f"  Turbulence heights (airmass-scaled): {turb_heights_eff}")
        print(f"  CN^2 values: {turb_cn2}")
        print(f"  Normalized CN^2: {turb_cn2_norm}")

    # Get layer heights
    layer_heights = []
    for comp_idx in component_indices:
        comp_key = f'{component_type}{comp_idx}'
        if comp_key not in params:
            raise ValueError(f"Component {comp_key} not found in configuration")

        layer_height = params[comp_key].get('height', 0.0)
        layer_heights.append(layer_height)

    layer_heights = np.asarray(layer_heights, dtype=float)

    if verbose:
        print(f"\n  Layer heights: {layer_heights}")

    # Associate each turbulence height with its nearest layer
    # For each turbulence height, find which layer it's closest to
    weights = np.zeros(len(layer_heights))

    for j, turb_h in enumerate(turb_heights_eff):
        # Find the layer closest to this turbulence height
        idx_nearest_layer = np.argmin(np.abs(layer_heights - turb_h))

        # Add this turbulence contribution to the nearest layer
        weights[idx_nearest_layer] += turb_cn2_norm[j]

    # Normalize weights to sum to 1 (should already be ~1, but ensure it)
    weights = weights / np.sum(weights)

    if verbose:
        print(f"\n  Final normalized weights: {weights}")
        print(f"{'='*60}\n")

    return weights


def compute_pseudoinverse_reconstructor(interaction_matrix, xp=np, 
                                        dtype=np.float32, verbose=False):
    """
    Compute a simple pseudo-inverse reconstructor.
    
    This method computes R = pinv(A) where A is the interaction matrix.
    It's particularly useful for NGS cases with few modes where full
    covariance computation would be overkill.
    
    Args:
        interaction_matrix (numpy.ndarray): Interaction matrix A relating modes to slopes
        xp (module, optional): Numerical library to use (e.g., numpy or cupy).
        dtype (data-type, optional): Data type for computations.
        verbose (bool, optional): Whether to print detailed information during computation.
        
    Returns:
        numpy.ndarray: Pseudo-inverse reconstructor matrix
    """
    if verbose:
        print("Computing pseudo-inverse reconstructor")
    
    A = to_xp(xp, interaction_matrix, dtype=dtype)
    
    if verbose:
        print(f"  Interaction matrix shape: {A.shape}")
        print(f"  Computing pinv(A)...")
    
    # Compute pseudo-inverse
    R_pinv = xp.linalg.pinv(A, rcond=1e-14)
    
    if verbose:
        print(f"  Reconstructor shape: {R_pinv.shape}")
        print("Pseudo-inverse reconstruction matrix computed")
    
    return cpuArray(R_pinv)


def compute_plate_scale_coeff(pupil_dm_array, pupil_dm_mask, ps_dm_array, ps_dm_mask,
                              pixel_pupil):
    """
    Coefficients c_k of the true plate-scale modes DM_ps,k - c_k DM_pup,k,
    which have no on-axis focus/astigmatism: c_k is the component of mode k
    of the plate-scale DM on mode k of the pupil DM, over the on-axis pupil.

    Same definition as specula.lib.platescale_coeff, used at run time by
    LinearCombination (it adds -c_k x_k on the pupil DM to the plate-scale
    command x_k): the central pixel_pupil x pixel_pupil region of each DM,
    the pupil DM mask as pupil, the mean over the pupil removed, and
    c_k = diag(pinv(P) Q), P and Q the (n_pixels, n_k) pupil and plate-scale
    DM modes.

    c_k must be computed on the modes as used in the IMs: SynIM normalizes
    them to unit RMS, so c_k = (rms_P / rms_Q) c_k,SPECULA (rms of the raw
    modes), the same as SPECULA for unit-RMS raw modes. The true plate-scale
    shape is the same: only the gain of the plate-scale command differs, as
    for any SynIM IM of modes that do not have unit RMS.

    Args:
        pupil_dm_array (numpy.ndarray): (ny, nx, n_k) modes of the pupil DM
            as used in the IMs (not cropped to the pupil).
        pupil_dm_mask (numpy.ndarray): (ny, nx) mask of the pupil DM.
        ps_dm_array (numpy.ndarray): (my, mx, n_k) the same modes of the
            plate-scale DM.
        ps_dm_mask (numpy.ndarray): (my, mx) mask of the plate-scale DM.
        pixel_pupil (int): pupil size in pixels.

    Returns:
        numpy.ndarray: (n_k,) coefficients c_k.
    """
    half_p = pixel_pupil // 2
    for name, mask in (('pupil', pupil_dm_mask), ('plate-scale', ps_dm_mask)):
        if min(np.shape(mask)) < 2 * half_p:
            raise ValueError(f"compute_plate_scale_coeff: the {name} DM mask"
                             f" {np.shape(mask)} is smaller than the pupil ({pixel_pupil} px)")

    def crop(a):
        cy, cx = a.shape[0] // 2, a.shape[1] // 2
        return a[cy - half_p:cy + half_p, cx - half_p:cx + half_p]

    pupil_dm_array = np.asarray(cpuArray(pupil_dm_array), dtype=np.float64)
    ps_dm_array = np.asarray(cpuArray(ps_dm_array), dtype=np.float64)
    pupil_dm_mask = np.asarray(cpuArray(pupil_dm_mask))
    ps_dm_mask = np.asarray(cpuArray(ps_dm_mask))
    if pupil_dm_array.shape[2] != ps_dm_array.shape[2]:
        raise ValueError(f"compute_plate_scale_coeff: {pupil_dm_array.shape[2]} pupil"
                         f" modes and {ps_dm_array.shape[2]} plate-scale modes")
    pup = crop(pupil_dm_mask) > 0.5
    # the modes are zero outside their DM mask (also the pupil DM: its mask is the pupil)
    p_modes = crop(pupil_dm_array * (pupil_dm_mask > 0.5)[:, :, None])[pup]     # (n_pix, n_k)
    q_modes = crop(ps_dm_array * (ps_dm_mask > 0.5)[:, :, None])[pup]          # (n_pix, n_k)
    p_modes = p_modes - p_modes.mean(axis=0)
    q_modes = q_modes - q_modes.mean(axis=0)
    return np.diag(np.linalg.pinv(p_modes) @ q_modes)


def compute_pinv_lo_reconstructor(interaction_matrix, star_positions,
                                  tt_modes, plate_scale_modes,
                                  active_wfs_mask=None, wfs_weights=None,
                                  n_slopes_per_wfs=None, slope_units=None,
                                  pupil_modes=None, plate_scale_coeff=None,
                                  plate_scale_tilts=None,
                                  dtype=np.float32, verbose=False):
    """
    Pseudo-inverse LO reconstructor that only reconstructs the modes the
    active NGSs of a 3-NGS system can see.

    Modes (the IM columns): tip-tilt, the 3 plate-scale modes (focus and
    astigmatisms of an altitude DM) and, optionally, the 3 pupil modes
    (focus and astigmatisms of the pupil DM).

    Without pupil modes each WFS must have 1 subaperture (2 slopes), a pupil
    focus/astigmatism gives no tilt and the columns are used as they are.
    With pupil modes (some WFSs with more subapertures, e.g. a 2x2 SH, see
    the focus/astigmatisms of the pupil) the columns are those of the
    physical modes, T being the change of basis:

    - pupil mode k: total on-axis focus/astigmatism, a_pup,k (pupil DM);
    - plate-scale mode k: the true plate scale, without on-axis
      focus/astigmatism, a_ps,k - c_k a_pup,k (plate-scale DM mode minus c_k
      times the pupil DM mode, see compute_plate_scale_coeff).

    Being quadratic, a true plate-scale mode has no curvature on any NGS
    footprint: it gives only tilts t0_k + G_k p (p: field position), while
    the curvature seen by a WFS with more subapertures is that of the pupil
    modes only. The modes kept with the active NGSs are:

    - tip-tilt: always;
    - plate scale: all with 3 NGSs; with 2 NGSs only the cylinder whose
      curvature is along the line joining the two stars (the combination c
      with sum_k c_k G_k u_perp = 0, u_perp perpendicular to that line: the
      curvature perpendicular to the line is not seen and the saddle along
      the line moves the stars like a field rotation); none with 1 NGS;
    - pupil modes: all if an active WFS has more than one subaperture,
      none otherwise.

    The other modes are set to zero. With B the kept modes (columns of the
    identity, or c on the plate-scale modes) and W the diagonal of the slope
    weights, the weighted least squares give

        R = B pinv(W^1/2 A_active T B) W^1/2.

    R gives the physical coefficients (rows in the order of the IM columns):
    the plate-scale rows are the true plate-scale commands, the pupil rows
    the total on-axis focus/astigmatism.

    Slope weights: wfs_weights[i] on every slope (normalized slope units) of
    WFS i, chosen by the user (default 1: plain pseudo-inverse); only their
    ratios matter. This is not an MMSE: no noise model is applied (e.g. a
    WFS with more subapertures or another field of view is not re-weighted).

    G_k is fitted from the tilts (mean of the slopes of each WFS, times
    slope_units) of the plate-scale modes on the 3 NGSs (not aligned), so
    the cylinder does not depend on the normalization of the modes. These
    tilts must be in one frame for the 3 NGSs: plate_scale_tilts (e.g. from
    reference WFSs without rotation, see
    ParamsManager.compute_reference_tilts); by default the true plate-scale
    columns of the IM, which is right only if the 3 WFSs have the same slope
    axes. R always uses the IM itself.

    Args:
        interaction_matrix (numpy.ndarray): IM of all the NGS WFSs
            (n_slopes_total, n_modes), WFS blocks in the order of
            star_positions, each block all the x then all the y slopes.
        star_positions (array-like): (n_wfs, 2) field positions x, y of the
            NGSs (any unit).
        tt_modes (list of int): the 2 tip-tilt columns of the IM.
        plate_scale_modes (list of int): the 3 plate-scale columns of the IM.
        active_wfs_mask (list of bool, optional): active NGSs (default: all).
        wfs_weights (list of float, optional): one weight > 0 per NGS, on each
            of its slopes (default: all 1).
        n_slopes_per_wfs (list of int, optional): slopes of each WFS
            (default: 2 each).
        slope_units (list of float, optional): arcsec per slope unit of each
            WFS, used only to compare the tilts of the NGSs in the cylinder
            fit (default: all 1).
        pupil_modes (list of int, optional): the 3 pupil columns of the IM,
            paired with plate_scale_modes (default: none).
        plate_scale_coeff (array-like, optional): the 3 c_k (needed with
            pupil_modes).
        plate_scale_tilts (numpy.ndarray, optional): (n_slopes_total, 3)
            slopes of the true plate-scale modes (with pupil_modes:
            a_ps,k - c_k a_pup,k) on the NGSs in one frame, used only to
            define the cylinder (default: from the IM).
        dtype (data-type, optional): dtype of the returned reconstructor.
        verbose (bool, optional): print the modes reconstructed.

    Returns:
        numpy.ndarray: reconstructor (n_modes, n_slopes_total), with zero
        columns for the inactive WFSs.
    """
    A = np.asarray(cpuArray(interaction_matrix), dtype=np.float64)
    pos = np.asarray(star_positions, dtype=np.float64)
    n_wfs = pos.shape[0]
    n_modes = A.shape[1]
    tt_modes = [int(m) for m in tt_modes]
    plate_scale_modes = [int(m) for m in plate_scale_modes]
    pupil_modes = [] if pupil_modes is None else [int(m) for m in pupil_modes]

    if n_wfs != 3:
        raise ValueError(f"pinv_lo is defined for 3 NGSs, got {n_wfs}")
    if n_slopes_per_wfs is None:
        n_slopes_per_wfs = [2] * n_wfs
    n_slopes = np.asarray(n_slopes_per_wfs, dtype=int)
    if n_slopes.shape != (n_wfs,) or np.any(n_slopes < 2) or np.any(n_slopes % 2):
        raise ValueError(f"n_slopes_per_wfs {n_slopes_per_wfs} must be {n_wfs} even"
                         f" values >= 2")
    if A.shape[0] != n_slopes.sum():
        raise ValueError(f"the IM has {A.shape[0]} rows, n_slopes_per_wfs"
                         f" {list(n_slopes)} sum to {n_slopes.sum()}")
    if slope_units is None:
        slope_units = [1.0] * n_wfs
    units = np.asarray(slope_units, dtype=np.float64)
    if units.shape != (n_wfs,) or np.any(units <= 0):
        raise ValueError(f"slope_units {slope_units} must be {n_wfs} values > 0")
    if len(tt_modes) != 2 or len(plate_scale_modes) != 3 or len(pupil_modes) not in (0, 3):
        raise ValueError(f"pinv_lo needs 2 tt_modes, 3 plate_scale_modes and 0 or 3"
                         f" pupil_modes, got {tt_modes}, {plate_scale_modes} and"
                         f" {pupil_modes}")
    if sorted(tt_modes + plate_scale_modes + pupil_modes) != list(range(n_modes)):
        raise ValueError(f"tt_modes {tt_modes}, plate_scale_modes {plate_scale_modes} and"
                         f" pupil_modes {pupil_modes} must cover each of the {n_modes} IM"
                         f" columns once")
    if not pupil_modes and np.any(n_slopes > 2):
        raise ValueError(f"WFSs with more than one subaperture (n_slopes_per_wfs"
                         f" {list(n_slopes)}) see the pupil focus/astigmatisms: set"
                         f" pupil_modes, or they are taken as plate scale")
    if pupil_modes and plate_scale_coeff is None:
        raise ValueError("pinv_lo with pupil_modes needs plate_scale_coeff")
    if active_wfs_mask is None:
        active_wfs_mask = [True] * n_wfs
    active = np.flatnonzero(np.asarray(active_wfs_mask, dtype=bool))
    if len(active_wfs_mask) != n_wfs or len(active) == 0:
        raise ValueError(f"active_wfs_mask {active_wfs_mask} does not fit {n_wfs} WFSs")
    if wfs_weights is None:
        wfs_weights = [1.0] * n_wfs
    weights = np.asarray(wfs_weights, dtype=np.float64)
    if weights.shape != (n_wfs,) or np.any(weights <= 0):
        raise ValueError(f"wfs_weights {wfs_weights} must be {n_wfs} values > 0"
                         f" (exclude a NGS with active_wfs_mask)")

    # T: physical modes -> DM modes (x_DM = T y), so that the column of the
    # true plate-scale mode k in A T is a_ps,k - c_k a_pup,k
    T = np.eye(n_modes)
    if pupil_modes:
        coeff = np.asarray(plate_scale_coeff, dtype=np.float64)
        if coeff.shape != (3,):
            raise ValueError(f"plate_scale_coeff must have 3 values, got {plate_scale_coeff}")
        T[pupil_modes, plate_scale_modes] = -coeff

    offsets = np.concatenate([[0], np.cumsum(n_slopes)])
    wfs_rows = [np.arange(offsets[i], offsets[i + 1]) for i in range(n_wfs)]

    kept = ["tip-tilt"]
    if len(active) == 3:
        B_ps = np.eye(3)
        kept.append("plate scale")
    elif len(active) == 2:
        # Fit tilt_i = t0_k + G_k p_i of each plate-scale mode on all the NGSs:
        # unknowns [t0x, t0y, G_xx, G_xy, G_yx, G_yy], two rows per NGS
        design = np.zeros((2 * n_wfs, 6))
        design[0::2, 0] = 1
        design[1::2, 1] = 1
        design[0::2, 2:4] = pos
        design[1::2, 4:6] = pos
        if np.linalg.matrix_rank(design) < 6:
            raise ValueError("pinv_lo with 2 active NGSs needs the 3 NGSs not aligned"
                             " to define the cylinder")
        if plate_scale_tilts is None:
            ref_ps = (A @ T)[:, plate_scale_modes]                   # (n_slopes_total, 3)
        else:
            ref_ps = np.asarray(cpuArray(plate_scale_tilts), dtype=np.float64)
            if ref_ps.shape != (A.shape[0], 3):
                raise ValueError(f"plate_scale_tilts must be ({A.shape[0]}, 3), got"
                                 f" {ref_ps.shape}")
        # tilt of each WFS (arcsec): mean of its x and of its y slopes
        tilts = np.zeros((2 * n_wfs, 3))
        for i, r in enumerate(wfs_rows):
            half = len(r) // 2
            tilts[2 * i] = ref_ps[r[:half]].mean(axis=0) * units[i]
            tilts[2 * i + 1] = ref_ps[r[half:]].mean(axis=0) * units[i]
        coeffs = np.linalg.lstsq(design, tilts, rcond=None)[0]                   # (6, 3)
        G = coeffs[2:].T.reshape(3, 2, 2)                                        # (k, 2, 2)

        baseline = pos[active[1]] - pos[active[0]]
        u_perp = np.array([-baseline[1], baseline[0]]) / np.linalg.norm(baseline)
        M = G @ u_perp                                    # (3, 2): G_k u_perp
        # c: null vector of the 2x3 matrix M.T (a single one if rank 2)
        _, s, vt = np.linalg.svd(M.T)
        if s[1] <= 1e-6 * s[0]:
            raise ValueError("pinv_lo: the plate-scale modes do not define a single"
                             " cylinder for this pair of NGSs")
        B_ps = vt[-1][:, None]
        kept.append("cylinder")
    else:
        B_ps = np.zeros((3, 0))
    see_pupil = bool(pupil_modes) and bool(np.any(n_slopes[active] > 2))
    if see_pupil:
        kept.append("pupil focus/astigmatisms")

    n_kept = 2 + B_ps.shape[1] + (3 if see_pupil else 0)
    B = np.zeros((n_modes, n_kept))
    B[tt_modes, [0, 1]] = 1
    B[plate_scale_modes, 2:2 + B_ps.shape[1]] = B_ps
    if see_pupil:
        B[pupil_modes, n_kept - 3 + np.arange(3)] = 1

    rows = np.concatenate([wfs_rows[i] for i in active])
    sqrt_w = np.sqrt(np.concatenate([np.full(n_slopes[i], weights[i])
                                     for i in active]))[:, None]   # W^1/2, (n_rows, 1)
    A_red = sqrt_w * (A[rows] @ T @ B)
    R = np.zeros((n_modes, A.shape[0]))
    R[:, rows] = (B @ np.linalg.pinv(A_red, rcond=max(A_red.shape) * np.finfo(np.float64).eps)) \
        * sqrt_w.T

    # condition number over the n_kept modes: infinite if there are fewer
    # slopes than modes (e.g. a WFS with 2 valid subapertures alone: 4 slopes,
    # 5 modes), which np.linalg.cond of the wide matrix would not show
    s_red = np.linalg.svd(A_red, compute_uv=False)
    cond = s_red[0] / s_red[-1] if len(s_red) == n_kept and s_red[-1] > 0 else np.inf
    if cond > 1e3:
        # e.g. 3 NGSs nearly aligned: the noise is amplified, nothing is cut
        warnings.warn(f"pinv_lo: active NGSs {list(active)}, condition number of the"
                      f" (weighted) interaction matrix {cond:.2e}: large noise"
                      f" propagation")
    if verbose:
        print(f"  pinv_lo: active NGSs {list(active)}: {' + '.join(kept)}"
              f" (condition number {cond:.2e})")

    return R.astype(dtype)


def _check_lo_columns(n_modes, tt_modes, plate_scale_modes, pupil_modes):
    """The 2 tip-tilt, 3 plate-scale and 0 or 3 pupil columns cover the n_modes
    IM columns once."""
    if len(tt_modes) != 2 or len(plate_scale_modes) != 3 or len(pupil_modes) not in (0, 3):
        raise ValueError(f"the LO model needs 2 tt_modes, 3 plate_scale_modes and 0 or 3"
                         f" pupil_modes, got {tt_modes}, {plate_scale_modes} and"
                         f" {pupil_modes}")
    if sorted(list(tt_modes) + list(plate_scale_modes) + list(pupil_modes)) \
            != list(range(n_modes)):
        raise ValueError(f"tt_modes {tt_modes}, plate_scale_modes {plate_scale_modes} and"
                         f" pupil_modes {pupil_modes} must cover each of the {n_modes}"
                         f" interaction-matrix columns once")


def assemble_lo_prior(n_modes, tt_modes, plate_scale_modes, C_tq,
                      C_layers, layer_weights, layer_heights, layer_diameters,
                      ps_height, ps_diameter, pupil_modes=None, plate_scale_coeff=None):
    """
    Prior covariance of the LO modes for the MMSE LO reconstructor (see
    compute_mmse_lo_reconstructor), in the physical basis y of pinv_lo
    (tip-tilt, true plate scale, pupil focus/astigmatisms), columns of the IM.

    - Tip-tilt t and pupil modes q: covariance of the pupil-DM modes with the
      total r0 (they depend on the integral of Cn2 only): C_tq.
    - True plate scale p: a quadratic mode of amplitude a_l of the layer l
      (height h_l, meta-pupil D_l) gives, in the direction theta, a tilt linear
      in theta equal to that of p = a_l (h_l/h_ps) (D_ps/D_l)^2, so
          C_pp = sum_l w_l (h_l/h_ps)^2 (D_ps/D_l)^4 C_l
      with C_l the covariance (total r0) of the plate-scale DM mode shapes on a
      disc of diameter D_l and w_l the Cn2 fraction of the layer: the weight is
      the moment of Cn2 h^2, with the meta-pupils and L0 of the layers.
    - Pupil-plate scale: the same a_l gives the on-axis pupil mode
      q_k = c_k (D_ps/D_l)^2 a_l,k (c_k: plate-scale coefficient, the pupil-DM
      coefficient of the plate-scale DM mode k), so
          C_qp[k, j] = sum_l w_l (h_l/h_ps) (D_ps/D_l)^4 c_k C_l[k, j]
    - Tip-tilt-plate scale: 0 (tilts are odd, focus/astigmatisms even, the
      footprints concentric).

    Parameters
    ----------
    n_modes : int
        Columns of the IM (= len(tt_modes + plate_scale_modes + pupil_modes)).
    tt_modes, plate_scale_modes : list of int
        IM columns of the 2 tip-tilt and 3 plate-scale modes.
    C_tq : ndarray
        (2 + n_pupil, 2 + n_pupil) covariance [nm^2] of the pupil-DM modes
        tt_modes + pupil_modes (in this order), total r0.
    C_layers : list of ndarray
        (3, 3) covariance [nm^2] per layer of the plate-scale mode shapes on a
        disc of the layer meta-pupil diameter, total r0.
    layer_weights, layer_heights, layer_diameters : array-like
        Cn2 fraction, height [m] and meta-pupil diameter [m] per layer.
    ps_height, ps_diameter : float
        Height [m] and meta-pupil diameter [m] of the plate-scale DM.
    pupil_modes : list of int, optional
        IM columns of the 3 pupil modes.
    plate_scale_coeff : array-like, optional
        c_k, needed with pupil_modes (see compute_plate_scale_coeff).

    Returns
    -------
    ndarray
        (n_modes, n_modes) prior covariance [nm^2], positive definite.
    """
    tt_modes = [int(m) for m in tt_modes]
    plate_scale_modes = [int(m) for m in plate_scale_modes]
    pupil_modes = [] if pupil_modes is None else [int(m) for m in pupil_modes]
    tq = tt_modes + pupil_modes
    C_tq = np.asarray(C_tq, dtype=np.float64)
    if C_tq.shape != (len(tq), len(tq)):
        raise ValueError(f"C_tq must be {len(tq)}x{len(tq)}, got {C_tq.shape}")
    if pupil_modes and plate_scale_coeff is None:
        raise ValueError("assemble_lo_prior with pupil_modes needs plate_scale_coeff")
    _check_lo_columns(n_modes, tt_modes, plate_scale_modes, pupil_modes)
    if ps_height <= 0:
        raise ValueError(f"the plate-scale DM must be in altitude, height {ps_height} m")
    if len(C_layers) == 0:
        raise ValueError("LO prior: no layer with Cn2 above the ground, no plate-scale"
                         " turbulence")

    w = np.asarray(layer_weights, dtype=np.float64)
    lever = np.asarray(layer_heights, dtype=np.float64) / ps_height       # h_l / h_ps
    scale = (ps_diameter / np.asarray(layer_diameters, dtype=np.float64)) ** 4
    C_l = np.asarray(C_layers, dtype=np.float64)                         # (n_layers, 3, 3)
    C_pp = np.sum((w * lever ** 2 * scale)[:, None, None] * C_l, axis=0)

    C = np.zeros((n_modes, n_modes))
    C[np.ix_(tq, tq)] = C_tq
    C[np.ix_(plate_scale_modes, plate_scale_modes)] = C_pp
    if pupil_modes:
        c = np.asarray(plate_scale_coeff, dtype=np.float64)
        C_qp = c[:, None] * np.sum((w * lever * scale)[:, None, None] * C_l, axis=0)
        C[np.ix_(pupil_modes, plate_scale_modes)] = C_qp
        C[np.ix_(plate_scale_modes, pupil_modes)] = C_qp.T

    # relative threshold: a zero block gives eigenvalues of rounding size
    # (+-eps * max eigenvalue), whose sign depends on the LAPACK build
    eig = np.linalg.eigvalsh(C)
    if eig[0] <= n_modes * np.finfo(np.float64).eps * eig[-1]:
        raise ValueError(f"LO prior not positive definite (eigenvalues {eig}): a mode"
                         f" without turbulence (e.g. no Cn2 above the ground for the"
                         f" plate scale)?")
    return C


def compute_mmse_lo_reconstructor(interaction_matrix, C_x, C_noise_inv,
                                  tt_modes, plate_scale_modes, pupil_modes=None,
                                  plate_scale_coeff=None, dtype=np.float32):
    """
    MMSE reconstructor of the LO modes in the physical basis y of pinv_lo:

        R = (M^T Cn^-1 M + Cx^-1)^-1 M^T Cn^-1,   M = A T

    with T the change of basis of pinv_lo (x_DM = T y: the column of the true
    plate-scale mode k is a_ps,k - c_k a_pup,k) and Cx the prior of
    assemble_lo_prior. Unlike pinv_lo there is no reduction of the modes with
    the active NGSs: the prior regularizes the modes they do not see.

    Parameters
    ----------
    interaction_matrix : ndarray
        (n_slopes, n_modes) IM of the active slopes, columns DM modes.
    C_x : ndarray
        (n_modes, n_modes) prior covariance [nm^2] (assemble_lo_prior).
    C_noise_inv : ndarray
        (n_slopes, n_slopes) inverse noise covariance of the active slopes.
    tt_modes, plate_scale_modes, pupil_modes, plate_scale_coeff
        As in compute_pinv_lo_reconstructor.
    dtype : data-type
        Output data type (the computation is in float64).

    Returns
    -------
    ndarray
        (n_modes, n_slopes) reconstructor, rows in the physical basis.
    """
    A = cpuArray(interaction_matrix).astype(np.float64)
    n_slopes, n_modes = A.shape
    pupil_modes = [] if pupil_modes is None else [int(m) for m in pupil_modes]
    _check_lo_columns(n_modes, [int(m) for m in tt_modes],
                      [int(m) for m in plate_scale_modes], pupil_modes)
    C_x = np.asarray(C_x, dtype=np.float64)
    Cn_inv = cpuArray(C_noise_inv).astype(np.float64)
    if C_x.shape != (n_modes, n_modes) or Cn_inv.shape != (n_slopes, n_slopes):
        raise ValueError(f"C_x {C_x.shape} and C_noise_inv {Cn_inv.shape} must be"
                         f" ({n_modes}, {n_modes}) and ({n_slopes}, {n_slopes})")
    if not np.all(np.isfinite(Cn_inv)):
        raise ValueError("C_noise_inv is not finite: a zero noise variance?")
    T = np.eye(n_modes)
    if pupil_modes:
        coeff = np.asarray(plate_scale_coeff, dtype=np.float64)
        if coeff.shape != (3,):
            raise ValueError(f"plate_scale_coeff must have 3 values, got {plate_scale_coeff}")
        T[list(pupil_modes), list(plate_scale_modes)] = -coeff
    M = A @ T                                                   # (n_slopes, n_modes)
    MtCn = M.T @ Cn_inv                                         # (n_modes, n_slopes)
    H = MtCn @ M + np.linalg.inv(C_x)
    return np.linalg.solve(H, MtCn).astype(dtype)


def compute_mmse_reconstructor(interaction_matrix, C_atm,
                              noise_variance=None, C_noise=None,
                              cinverse=False, xp=np, dtype=np.float32,
                              verbose=False, to_host=True):
    """
    Compute the Minimum Mean Square Error (MMSE) reconstructor.
    
    Args:
        interaction_matrix (numpy.ndarray): Interaction matrix A relating modes to slopes
        C_atm (numpy.ndarray): Covariance matrix of atmospheric modes (Cx)
        noise_variance (list, optional): List of noise variances per WFS. 
                                        Used to build C_noise if C_noise is None.
        C_noise (numpy.ndarray, optional): Covariance matrix of measurement noise (Cz).
                                         If None, it's built from noise_variance.
        cinverse (bool, optional): If True, C_atm and C_noise are already inverted.
        xp (module, optional): Numerical library to use (e.g., numpy or cupy).
        dtype (data-type, optional): Data type for computations.
        verbose (bool, optional): Whether to print detailed information during computation.
        to_host (bool, optional): If True (default), the reconstructor is returned
            as a numpy array. If False, it is returned as an xp array (on the GPU
            with xp=cupy), without copying it to the host. Inputs that are
            already xp arrays of the given dtype are used without copies.
        
    Returns:
        numpy.ndarray: MMSE reconstructor matrix (xp array if to_host is False)
    """
    if verbose:
        print("Starting MMSE reconstructor computation")

    # Setup matrices
    A = to_xp(xp, interaction_matrix, dtype=dtype)

    # Handle noise covariance matrix
    if C_noise is None and noise_variance is not None:
        # A has shape (n_slopes, n_modes)
        n_slopes_total = A.shape[0]
        n_wfs = len(noise_variance)
        n_slopes_per_wfs = n_slopes_total // n_wfs

        if verbose:
            print(f"Building noise covariance matrix for {n_wfs}"
                  f" WFSs with {n_slopes_per_wfs} slopes each")

        C_noise = xp.zeros((n_slopes_total, n_slopes_total), dtype=dtype)
        for i in range(n_wfs):
            # Set the diagonal elements for this WFS
            start_idx = i * n_slopes_per_wfs
            end_idx = (i + 1) * n_slopes_per_wfs
            C_noise[start_idx:end_idx, start_idx:end_idx] = \
                noise_variance[i] * xp.eye(n_slopes_per_wfs, dtype=dtype)
    elif C_noise is None and noise_variance is None:
        C_noise = xp.eye(A.shape[0], dtype=dtype)
    elif not cinverse or not hasattr(C_noise, 'shape'):
        C_noise = to_xp(xp, C_noise, dtype=dtype)
    # With cinverse, Cz^(-1) and Cx^(-1) stay where they are (e.g. on the
    # host): Cz^(-1) is copied to the device only if it is not sparse, and
    # Cx^(-1) a block of columns at a time when it is added to H

    if C_atm is None:
        raise ValueError("C_atm (atmospheric covariance matrix) must be provided")
    if not cinverse or not hasattr(C_atm, 'shape'):
        C_atm = to_xp(xp, C_atm, dtype=dtype)

    # Check dimensions
    if A.shape[1] != C_atm.shape[0]:
        raise ValueError(f"A ({A.shape}) and C_atm ({C_atm.shape}) must have compatible dimensions")

    if C_noise is not None and A.shape[0] != C_noise.shape[0]:
        raise ValueError(f"A ({A.shape}) and C_noise"
                         f" ({C_noise.shape}) must have compatible dimensions")

    # Compute covariance inverses if needed
    if not cinverse:
        # Check if matrices are diagonal
        if C_noise is not None:
            is_diag_noise = xp.all(xp.abs(xp.diag(xp.diag(C_noise)) - C_noise) < 1e-10)

            if is_diag_noise:
                if verbose:
                    print("C_noise is diagonal, using optimized inversion")
                C_noise_inv = xp.diag(1.0 / xp.diag(C_noise))
            else:
                if verbose:
                    print("Inverting C_noise matrix")
                try:
                    C_noise_inv = xp.linalg.inv(C_noise)
                except xp.linalg.LinAlgError:
                    if verbose:
                        print("Warning: C_noise inversion failed, using pseudo-inverse")
                    C_noise_inv = xp.linalg.pinv(C_noise)

        if verbose:
            print("Inverting C_atm matrix")
        try:
            C_atm_inv = xp.linalg.inv(C_atm)
        except:
            if verbose:
                print("Warning: Using pseudo-inverse")
            C_atm_inv = xp.linalg.pinv(C_atm)
    else:
        # Matrices are already inverted
        C_noise_inv = C_noise
        C_atm_inv = C_atm

    # The MMSE reconstructor is W = H^(-1) A' Cz^(-1), with
    # H = A' Cz^(-1) A + Cx^(-1). It is computed by solving H W = A' Cz^(-1)
    # in place (no explicit inverse): Cholesky when Cz^(-1) is symmetric
    # (H symmetric positive definite), LU otherwise. A sparse Cz^(-1) (a few
    # non-zeros per row, e.g. the elongated LGS noise model) is applied
    # without dense products.
    scalar_noise = isinstance(C_noise_inv, (int, float)) \
        or (hasattr(C_noise_inv, 'size') and C_noise_inv.size == 1)

    # X = Cz^(-1) A (n_slopes, n_modes) and the right-hand side
    # B = A' Cz^(-1) (n_modes, n_slopes), column-major
    if verbose:
        print("Computing X = Cz^(-1) A and A' Cz^(-1)")
    if scalar_noise:
        X = A * A.dtype.type(C_noise_inv.item() if hasattr(C_noise_inv, 'item') else C_noise_inv)
        B = X.T
        symmetric_noise = True
    else:
        sparse = _sparse_rows(C_noise_inv, xp, dtype=dtype)
        if sparse is not None:
            cols, vals, symmetric_noise = sparse
            if verbose:
                print(f"  Cz^(-1) is sparse: at most {cols.shape[1]} non-zeros per row"
                      f"{'' if symmetric_noise else ', not symmetric'}")
            X = _sparse_rows_matmul(cols, vals, A, xp)
            if symmetric_noise:
                B = X.T
            else:
                cols, vals, _ = _sparse_rows(C_noise_inv.T, xp, dtype=dtype)
                B = _sparse_rows_matmul(cols, vals, A, xp).T
            del cols, vals
        else:
            C_noise_inv = to_xp(xp, C_noise_inv, dtype=dtype)
            symmetric_noise = bool(xp.array_equal(C_noise_inv, C_noise_inv.T))
            X = xp.dot(C_noise_inv, A)
            B = X.T if symmetric_noise else xp.dot(C_noise_inv.T, A).T

    # H = A' Cz^(-1) A + Cx^(-1), column-major: H' = X' A + Cx^(-1)' in C order
    if verbose:
        print("Computing H = A' Cz^(-1) A + Cx^(-1)")
    # X' A is symmetric with a symmetric Cz^(-1): only its lower tiles are computed
    H_t = _symmetric_matmul(X.T, A, xp) if symmetric_noise else xp.dot(X.T, A)
    if not symmetric_noise:
        del X
    _add_transposed(H_t, C_atm_inv, xp, dtype)
    H = H_t.T
    del H_t

    # *** DIAGNOSTICS ***
    if verbose:
        print(f"\nH matrix:")
        print(f"  Shape: {H.shape}")
        print(f"  dtype: {H.dtype}")
        print(f"  Is finite: {xp.all(xp.isfinite(H))}")
        print(f"  Memory: {H.nbytes / 1024**3:.2f} GB")

    # Check for NaN/Inf
    if not xp.all(xp.isfinite(H)):
        raise ValueError("H contains NaN or Inf values!")

    # Solve H W = B, H and B overwritten. Cholesky is chosen from the symmetry
    # of Cz^(-1) only: potrf reads only the lower triangle of H, so a slightly
    # asymmetric H (e.g. from a float32 Cx^(-1), or the rounding of the
    # products) is implicitly symmetrized. This is fine for an H that is
    # symmetric positive definite up to rounding.
    if verbose:
        print(f"Computing W = H^(-1) A' Cz^(-1)"
              f" ({'Cholesky' if symmetric_noise else 'LU'} solve)")
    W_mmse = _solve_inplace(H, B, xp, positive_definite=symmetric_noise)

    if W_mmse is None:
        # H is numerically singular (or not positive definite): pseudo-inverse
        if verbose:
            print("    Factorization failed, using the pseudo-inverse of H")
        # H was overwritten by the factorization; B is unchanged
        H = xp.dot(A.T, B.T if symmetric_noise else xp.dot(to_xp(xp, C_noise_inv, dtype=dtype), A))
        _add_transposed(H.T, C_atm_inv, xp, dtype)
        try:
            H_inv = xp.linalg.inv(H) if symmetric_noise else xp.linalg.pinv(H, rcond=1e-14)
        except Exception:
            H_inv = xp.linalg.pinv(H, rcond=1e-14)
        del H
        W_mmse = xp.dot(H_inv, B)

    if verbose:
        print("MMSE reconstruction matrix computed")
        print(f"  Matrix shape: {W_mmse.shape}")

    return cpuArray(W_mmse) if to_host else W_mmse


def _add_transposed(out, matrix, xp, dtype, block_elements=2**26):
    """
    out += matrix.T, with matrix on the host or on the device: copied to the
    device a block of rows at a time, so that a host matrix (e.g. Cx^(-1),
    4.9 GB for MORFEO LGS) is never on the device whole.
    """
    step = max(1, block_elements // max(1, matrix.shape[1]))
    for start in range(0, matrix.shape[0], step):
        out[:, start:start + step] += to_xp(xp, matrix[start:start + step], dtype=dtype).T


def _sparse_rows(matrix, xp, max_nnz_per_row=8, dtype=None, block_elements=2**26):
    """
    Row-wise sparse form of a square matrix with at most max_nnz_per_row
    non-zeros per row (else None): (cols, vals, symmetric), with cols and
    vals of shape (n_rows, k), on the device of xp (vals in dtype, if given).
    Rows with fewer than k non-zeros are padded with zero values (column 0).
    The matrix may be on the host or on the device: it is read in blocks of
    rows, copied to the device one block at a time, so that a dense host
    matrix (e.g. the 37736 x 37736 LGS noise covariance, 5.7 GB) is never
    copied whole.
    """
    n = matrix.shape[0]
    step = max(1, block_elements // max(1, matrix.shape[1]))
    rows, cols, vals = [], [], []
    for start in range(0, n, step):
        block = to_xp(xp, matrix[start:start + step], dtype=dtype)
        if int(xp.count_nonzero(block, axis=1).max()) > max_nnz_per_row:
            return None
        r, c = xp.nonzero(block)          # row-major order
        rows.append(r + start)
        cols.append(c)
        vals.append(block[r, c])
        del block
    if n == 0 or sum(int(r.size) for r in rows) == 0:
        return None
    rows = xp.concatenate(rows)
    cols = xp.concatenate(cols)
    vals = xp.concatenate(vals)
    nnz_per_row = xp.bincount(rows, minlength=n)
    k = int(nnz_per_row.max())

    # symmetric: same pattern and values as the transpose
    key = rows.astype(xp.int64) * n + cols
    key_t = cols.astype(xp.int64) * n + rows
    order_t = xp.argsort(key_t)
    symmetric = bool(xp.array_equal(key, key_t[order_t])) and \
        bool(xp.array_equal(vals, vals[order_t]))

    row_start = xp.cumsum(nnz_per_row) - nnz_per_row
    pos = xp.arange(rows.size) - row_start[rows]
    ell_cols = xp.zeros((n, k), dtype=xp.int64)
    ell_vals = xp.zeros((n, k), dtype=vals.dtype)
    ell_cols[rows, pos] = cols
    ell_vals[rows, pos] = vals
    return ell_cols, ell_vals, symmetric


def _sparse_rows_matmul(cols, vals, dense, xp, block_elements=2**26):
    """
    matrix @ dense for a matrix in the row-wise sparse form of _sparse_rows:
    each output row is a combination of k rows of dense. Computed in blocks
    of rows (temporaries of about block_elements elements).
    """
    n_rows, k = cols.shape
    out = xp.empty((n_rows, dense.shape[1]), dtype=xp.result_type(vals, dense))
    block = max(1, block_elements // max(1, dense.shape[1]))
    for start in range(0, n_rows, block):
        stop = min(start + block, n_rows)
        out_block = out[start:stop]
        xp.multiply(dense[cols[start:stop, 0]], vals[start:stop, 0:1], out=out_block)
        for j in range(1, k):
            out_block += dense[cols[start:stop, j]] * vals[start:stop, j:j + 1]
    return out


def _symmetric_matmul(a, b, xp, n_tiles=8):
    """
    a @ b for a result known to be symmetric (e.g. X' A with X = Cz^(-1) A):
    only the tiles on and below the diagonal are computed, one product per
    block row, and mirrored into the upper ones, so that the result is
    exactly symmetric. With 8 x 8 tiles this is 36 of 64 tiles of work: for
    the MORFEO LGS H (35015 x 35015 from 37736 slopes, float32, GPU) 1.7x
    faster than a single product, and as accurate (2.6e-6 against float64,
    4.6e-6 for the single product).
    """
    n = a.shape[0]
    n_tiles = min(n_tiles, n // 512)
    if n_tiles < 2:
        return xp.dot(a, b)
    out = xp.empty((n, n), dtype=xp.result_type(a, b))
    bounds = [i * n // n_tiles for i in range(n_tiles + 1)]
    for lo, hi in zip(bounds[:-1], bounds[1:]):
        xp.matmul(a[lo:hi], b[:, :hi], out=out[lo:hi, :hi])
    for lo, hi in zip(bounds[:-1], bounds[1:]):
        out[lo:hi, hi:] = out[hi:, lo:hi].T
        diag = out[lo:hi, lo:hi]
        diag[...] = xp.tril(diag) + xp.tril(diag, -1).T
    return out


def invert_spd(A, xp=np):
    """
    Inverse of a symmetric positive definite matrix with a Cholesky
    factorization (only the lower triangle of A is read), on the device of xp.
    Falls back to the pseudo-inverse, with a RuntimeWarning, if the
    factorization fails (A singular or not positive definite). A is not
    modified.

    Much faster than pinv (an SVD), also on GPUs with slow float64, and more
    accurate for covariance matrices: their condition number comes mostly from
    the different variances of the modes, which the Cholesky factorization
    handles well.
    """
    A = to_xp(xp, A)
    n = A.shape[0]
    inv = _solve_inplace(xp.array(A, order='F', copy=True),
                         xp.eye(n, dtype=A.dtype, order='F'), xp, positive_definite=True)
    if inv is None:
        import warnings
        # for a covariance this is a symptom: e.g. a null block (zero weight)
        # gives the inverse 0, i.e. an infinite prior variance
        warnings.warn(f"invert_spd: Cholesky factorization failed for a {n}x{n} matrix"
                      f" (max |A| = {float(xp.abs(A).max()):.3e}): using the pseudo-inverse",
                      RuntimeWarning, stacklevel=2)
        return xp.linalg.pinv(A)
    return inv


def _solve_inplace(H, B, xp, positive_definite):
    """
    Solve H W = B in place: H (F-contiguous, n x n) is overwritten by its
    Cholesky (positive_definite) or LU factors, and B (F-contiguous,
    n x n_rhs) by the solution, which is returned. Returns None, with B
    unchanged, if the factorization fails (H singular, or not positive
    definite).
    """
    if not (H.flags.f_contiguous and B.flags.f_contiguous) or B.dtype != H.dtype:
        raise ValueError("H and B must be F-contiguous, with the same dtype")
    if xp is np:
        import scipy.linalg
        try:
            return scipy.linalg.solve(H, B, assume_a='pos' if positive_definite else 'gen',
                                      overwrite_a=True, overwrite_b=True, check_finite=False)
        except np.linalg.LinAlgError:
            return None

    from cupy.cuda import device
    from cupy_backends.cuda.libs import cublas, cusolver
    if H.dtype == np.float32:
        prefix = 's'
    elif H.dtype == np.float64:
        prefix = 'd'
    else:
        raise ValueError(f"Unsupported dtype for the solve: {H.dtype}")

    n = H.shape[0]
    n_rhs = B.shape[1]
    handle = device.get_cusolver_handle()
    info = xp.zeros(1, dtype=np.int32)
    if positive_definite:
        uplo = cublas.CUBLAS_FILL_MODE_LOWER
        work_size = getattr(cusolver, prefix + 'potrf_bufferSize')(handle, uplo, n, H.data.ptr, n)
        work = xp.empty(work_size, dtype=H.dtype)
        getattr(cusolver, prefix + 'potrf')(handle, uplo, n, H.data.ptr, n, work.data.ptr,
                                            work_size, info.data.ptr)
        del work
        if int(info.get()[0]) != 0:
            return None
        getattr(cusolver, prefix + 'potrs')(handle, uplo, n, n_rhs, H.data.ptr, n,
                                            B.data.ptr, n, info.data.ptr)
    else:
        work_size = getattr(cusolver, prefix + 'getrf_bufferSize')(handle, n, n, H.data.ptr, n)
        work = xp.empty(work_size, dtype=H.dtype)
        ipiv = xp.empty(n, dtype=np.int32)
        getattr(cusolver, prefix + 'getrf')(handle, n, n, H.data.ptr, n, work.data.ptr,
                                            ipiv.data.ptr, info.data.ptr)
        del work
        if int(info.get()[0]) != 0:
            return None
        getattr(cusolver, prefix + 'getrs')(handle, cublas.CUBLAS_OP_N, n, n_rhs, H.data.ptr, n,
                                            ipiv.data.ptr, B.data.ptr, n, info.data.ptr)
    if int(info.get()[0]) != 0:
        raise RuntimeError(f"Solve failed (info = {int(info.get()[0])})")
    return B


def update_component_calibration_metadata(component_config=None,
                                          ifunc_tag=None,
                                          m2c_tag=None,
                                          meta_pupil_pixels=None,
                                          pixel_pitch=None,
                                          ifunc_nmodes_raw=None,
                                          m2c_nmodes=None):
    """Build and optionally persist generated calibration metadata."""
    if meta_pupil_pixels is None:
        raise ValueError("meta_pupil_pixels is required")
    if pixel_pitch is None:
        raise ValueError("pixel_pitch is required")

    metadata = {
        'meta_pupil_pixels': int(meta_pupil_pixels),
        'pixel_pitch_m': float(pixel_pitch),
        'meta_pupil_diameter_m': float(meta_pupil_pixels) * float(pixel_pitch),
    }

    if ifunc_nmodes_raw is not None:
        metadata['ifunc_nmodes_raw'] = int(ifunc_nmodes_raw)
    if m2c_nmodes is not None:
        metadata['m2c_nmodes'] = int(m2c_nmodes)

    effective_nmodes = m2c_nmodes if m2c_nmodes is not None else ifunc_nmodes_raw
    if effective_nmodes is not None:
        metadata['effective_nmodes'] = int(effective_nmodes)

    if component_config is not None:
        if ifunc_tag is not None:
            component_config['ifunc_object'] = ifunc_tag
        if m2c_tag is not None:
            component_config['m2c_object'] = m2c_tag
        if 'effective_nmodes' in metadata:
            component_config['nmodes'] = metadata['effective_nmodes']
        component_config['generated_metadata'] = metadata

    return metadata


def compute_influence_functions_and_modalbases(
    root_dir,
    pixel_pupil,
    pixel_pitch,
    dm_altitudes,
    dm_nacts,
    layer_altitudes,
    layer_nacts,
    fov_arcsec=160,
    n_petals=6,
    obsratio=0.283,
    r0=0.15,
    L0=25.0,
    overwrite=False,
    verbose=False,
    return_pupil_mask=True
):
    """
    Compute influence functions and modal bases for DMs and atmospheric layers.
    
    This is a general-purpose function that can be used in workflows or standalone.
    It generates:
    - Pupil mask with spider (optional petals)
    - Influence functions for DMs at specified altitudes
    - Influence functions for atmospheric layers
    - Modal bases (KL modes) and M2C matrices
    - Inverse modal base for ground layer (altitude 0)
    
    Args:
        root_dir (str or Path): Root directory for saving calibration files
        pixel_pupil (int): Number of pixels across pupil diameter
        pixel_pitch (float): Pixel size in meters
        dm_altitudes (list): List of DM altitudes in meters
        dm_nacts (list): List of number of actuators for each DM
        layer_altitudes (list): List of atmospheric layer altitudes in meters
        layer_nacts (list): List of number of actuators for each layer
        fov_arcsec (float, optional): Field of view in arcseconds. Default: 160
        n_petals (int, optional): Number of spider petals. Default: 6
        obsratio (float, optional): Central obstruction ratio. Default: 0.283
        r0 (float, optional): Fried parameter in meters. Default: 0.15
        L0 (float, optional): Outer scale in meters. Default: 25.0
        overwrite (bool, optional): Whether to overwrite existing files. Default: False
        verbose (bool, optional): Whether to print detailed information. Default: False
        return_pupil_mask (bool, optional): Whether to return the pupil mask. Default: True
        
    Returns:
        dict: Dictionary with:
            - 'pupil_mask_tag': Tag for the saved pupil mask
            - 'pupil_mask': Pupil mask array (if return_pupil_mask=True)
            - 'ifunc_tags': Dict mapping component names to ifunc tags
            - 'm2c_tags': Dict mapping component names to m2c tags
            - 'ifunc_inv_tag': Tag for the inverse basis (ground layer)
            - 'dm_indices': List of DM indices
            - 'layer_indices': List of layer indices
            
    Example:
        >>> result = compute_influence_functions_and_modalbases(
        ...     root_dir='/path/to/calib',
        ...     pixel_pupil=160,
        ...     pixel_pitch=0.2406,
        ...     dm_altitudes=[600, 6500, 17500],
        ...     dm_nacts=[41, 37, 37],
        ...     layer_altitudes=[0, 2000, 4500, 11000, 15000, 18000, 22000],
        ...     layer_nacts=[41, 41, 41, 37, 37, 37, 37]
        ... )
        >>> print(result['ifunc_tags'])
        >>> print(result['m2c_tags'])
    """
    # Convert root_dir to Path
    root_dir = Path(root_dir)

    # Calculate telescope diameter
    telescope_diameter = pixel_pupil * pixel_pitch

    if verbose:
        print(f"\n{'='*70}")
        print(f"COMPUTING INFLUENCE FUNCTIONS AND MODAL BASES")
        print(f"{'='*70}")
        print(f"  Root directory: {root_dir}")
        print(f"  Pupil: {pixel_pupil} px x {pixel_pitch:.4f} m = {telescope_diameter:.2f} m")
        print(f"  FOV: {fov_arcsec} arcsec")
        print(f"  Obstruction ratio: {obsratio}")
        print(f"  Spider petals: {n_petals}")
        print(f"  r0: {r0} m, L0: {L0} m")
        print(f"{'='*70}\n")

    # Validate inputs
    if len(dm_altitudes) != len(dm_nacts):
        raise ValueError(f"dm_altitudes ({len(dm_altitudes)}) and dm_nacts ({len(dm_nacts)}) "
                        f"must have the same length")

    if len(layer_altitudes) != len(layer_nacts):
        raise ValueError(f"layer_altitudes ({len(layer_altitudes)}) and layer_nacts"
                        f" ({len(layer_nacts)}) must have the same length")

    # Combine all altitudes and actuator counts
    all_altitudes = dm_altitudes + layer_altitudes
    all_nacts = dm_nacts + layer_nacts
    component_types = ['dm'] * len(dm_altitudes) + ['layer'] * len(layer_altitudes)
    component_indices = list(range(1, len(dm_altitudes) + 1)) + \
                       list(range(1, len(layer_altitudes) + 1))

    # Calculate meta pupil sizes
    ARCSEC2RAD = np.pi / (180.0 * 3600.0)
    meta_pupil_size_m = fov_arcsec * ARCSEC2RAD * np.array(all_altitudes) + telescope_diameter
    meta_pupil_size_px = (np.ceil(meta_pupil_size_m / pixel_pitch / 2) * 2).astype(int)

    if verbose:
        print(f"Meta pupil sizes:")
        print(f"  In meters: {meta_pupil_size_m}")
        print(f"  In pixels: {meta_pupil_size_px}")

    # ==================== CREATE PUPIL MASK ====================
    if verbose:
        print(f"\n{'='*70}")
        print(f"1. Creating Pupil Mask")
        print(f"{'='*70}")

    mask_name = f"mask_{pixel_pupil}px_{n_petals}petals"
    mask_path = root_dir / "pupilstop" / f"{mask_name}.fits"

    simul_params = SimulParams(
        pixel_pupil=int(pixel_pupil),
        pixel_pitch=float(pixel_pitch)
    )

    if mask_path.exists() and not overwrite:
        # restore mask
        pupilstop_obj = Pupilstop.restore(mask_path)
        pupil_mask = pupilstop_obj.get_value()
    else:
        pupil_mask = make_mask(
            int(pixel_pupil),
            obsratio=obsratio,
            diaratio=1.0,
            xp=specula_np,
            spider=True,
            spider_width=1,
            n_petals=n_petals
        )

        # Save pupil mask
        pupilstop_obj = Pupilstop(simul_params, input_mask=pupil_mask)

        mask_path.parent.mkdir(parents=True, exist_ok=True)
        pupilstop_obj.save(str(mask_path), overwrite=overwrite)

        if verbose:
            print(f"  Saved pupil mask: {mask_name}")
            print(f"    Valid pixels: {np.sum(pupil_mask > 0.5)}")

    # ==================== COMPUTE INFLUENCE FUNCTIONS ====================
    if verbose:
        print(f"\n{'='*70}")
        print(f"2. Computing Influence Functions and Modal Bases")
        print(f"{'='*70}")

    ifunc_tags = {}
    m2c_tags = {}
    component_metadata = {}
    ifunc_inv_tag = None

    for i, (alt, nact, comp_type, comp_idx) in enumerate(
        zip(all_altitudes, all_nacts, component_types, component_indices)
    ):
        meta_px = int(meta_pupil_size_px[i])

        # Build base name
        base_name = f"base_{meta_px}px_{nact}acts"
        mask_for_ifunc = None

        # Add petals only for ground layer (altitude 0)
        if alt == 0:
            base_name += f"_{n_petals}petals"
            mask_for_ifunc = specula_xp.asarray(pupil_mask, dtype=specula_xp.float32)

        comp_name = f"{comp_type}{comp_idx}"

        # Check if already exists
        ifunc_path = root_dir / "ifunc" / f"{base_name}.fits"

        if ifunc_path.exists() and not overwrite:
            if verbose:
                print(f"\n  {comp_name} (altitude {alt} m, {nact} actuators):")
                print(f"    {base_name} (already exists)")

            # Look for M2C file first, then fallback to IFunc
            n_modes = None
            m2c_name = None
            ifunc_obj = IFunc.restore(str(ifunc_path))
            ifunc_nmodes_raw = int(ifunc_obj.influence_function.shape[0])

            # Look for M2C files matching this base name
            m2c_dir = root_dir / "m2c"
            if m2c_dir.exists():
                import glob
                # Pattern: base_XXpx_YYacts_ZZZZmodes.fits or
                # base_XXpx_YYacts_Npetals_ZZZZmodes.fits
                pattern = str(m2c_dir / f"{base_name}_*modes.fits")
                matching_m2c = glob.glob(pattern)

                if matching_m2c:
                    # Extract n_modes from filename
                    m2c_file = Path(matching_m2c[0])
                    m2c_name = m2c_file.stem

                    # Parse filename: ..._1260modes.fits
                    import re
                    match = re.search(r'_(\d+)modes\.fits$', m2c_file.name)
                    if match:
                        n_modes = int(match.group(1))
                        if verbose:
                            print(f"    Found M2C: {m2c_file.name} ({n_modes} modes)")

            # Fallback: load IFunc if M2C not found
            if n_modes is None:
                if verbose:
                    print(f"    M2C not found, loading IFunc to determine n_modes")
                n_modes = ifunc_nmodes_raw
                m2c_name = f"{base_name}_{n_modes}modes"
                if verbose:
                    print(f"    IFunc shape: {ifunc_obj.influence_function.shape},"
                          f" using {n_modes} modes")

            component_metadata[comp_name] = update_component_calibration_metadata(
                meta_pupil_pixels=meta_px,
                pixel_pitch=pixel_pitch,
                ifunc_nmodes_raw=ifunc_nmodes_raw,
                m2c_nmodes=n_modes
            )

            # Store correct tags
            ifunc_tags[comp_name] = base_name
            m2c_tags[comp_name] = m2c_name

            # For ground layer, check if inverse exists
            if alt == 0:
                inv_name = f"{base_name}_{n_modes}modes_inv"
                inv_path = root_dir / "ifunc" / f"{inv_name}.fits"
                if inv_path.exists():
                    ifunc_inv_tag = inv_name
                    if verbose:
                        print(f"    Found inverse: {inv_name}")

            if verbose:
                print(f"    ifunc: {base_name}")
                print(f"    m2c: {m2c_name} ({n_modes} modes)")

            continue

        if verbose:
            print(f"\n  {comp_name} (altitude {alt} m, {nact} actuators):")
            print(f"    Computing {base_name}...")

        # Compute influence functions
        influence_functions, meta_pupil_mask, _, _ = compute_zonal_ifunc(
            dim=meta_px,
            n_act=nact,
            circ_geom=True,
            angle_offset=0,
            mask=mask_for_ifunc,
            xp=specula_xp,
            dtype=specula_xp.float32
        )

        if verbose:
            print(f"    Influence functions shape: {influence_functions.shape}")

        # Calculate modal base
        kl_basis, m2c, singular_values = make_modal_base_from_ifs_fft(
            pupil_mask=meta_pupil_mask,
            diameter=telescope_diameter,
            influence_functions=influence_functions,
            r0=r0,
            L0=L0,
            zern_modes=5,
            oversampling=2,
            if_max_condition_number=1e4,
            xp=specula_xp,
            dtype=specula_xp.float32,
            verbose=False
        )

        n_modes = kl_basis.shape[0]
        ifunc_nmodes_raw = influence_functions.shape[0]

        if verbose:
            print(f"    Modal base: {n_modes} modes")

        # Save ifunc
        ifunc_path.parent.mkdir(parents=True, exist_ok=True)
        IFunc(ifunc=influence_functions, mask=meta_pupil_mask).save(
            str(ifunc_path),
            overwrite=overwrite
        )

        # Save m2c
        m2c_name = f"{base_name}_{n_modes}modes"
        m2c_path = root_dir / "m2c" / f"{m2c_name}.fits"
        m2c_path.parent.mkdir(parents=True, exist_ok=True)
        M2C(m2c=m2c).save(
            str(m2c_path),
            overwrite=overwrite
        )

        ifunc_tags[comp_name] = base_name
        m2c_tags[comp_name] = m2c_name
        component_metadata[comp_name] = update_component_calibration_metadata(
            meta_pupil_pixels=meta_px,
            pixel_pitch=pixel_pitch,
            ifunc_nmodes_raw=ifunc_nmodes_raw,
            m2c_nmodes=n_modes
        )

        # For ground layer, also save inverse
        if alt == 0:
            kl_basis_inv = np.linalg.pinv(cpuArray(kl_basis))
            inv_name = f"{base_name}_{n_modes}modes_inv"

            inv_path = root_dir / "ifunc" / f"{inv_name}.fits"
            IFuncInv(ifunc_inv=kl_basis_inv, mask=pupil_mask).save(
                str(inv_path),
                overwrite=overwrite
            )
            ifunc_inv_tag = inv_name

            if verbose:
                print(f"    Saved: {base_name}")
                print(f"    Saved: {m2c_name}")
                print(f"    Saved inverse: {inv_name}")
        else:
            if verbose:
                print(f"    Saved: {base_name}")
                print(f"    Saved: {m2c_name}")

    # ==================== SUMMARY ====================
    if verbose:
        print(f"\n{'='*70}")
        print(f"COMPUTATION COMPLETE")
        print(f"{'='*70}")
        print(f"  Generated {len(ifunc_tags)} influence function sets")

        # Show what keys were generated
        dm_keys = [k for k in ifunc_tags.keys() if k.startswith('dm')]
        layer_keys = [k for k in ifunc_tags.keys() if k.startswith('layer')]
        print(f"  DM keys: {dm_keys}")
        print(f"  Layer keys: {layer_keys}")

        if ifunc_inv_tag:
            print(f"  Inverse basis: {ifunc_inv_tag}")
        print(f"{'='*70}\n")

    # ==================== RETURN RESULTS ====================
    result = {
        'pupil_mask_tag': mask_name,
        'ifunc_tags': ifunc_tags,
        'm2c_tags': m2c_tags,
        'component_metadata': component_metadata,
        'ifunc_inv_tag': ifunc_inv_tag,
        'dm_indices': list(range(1, len(dm_altitudes) + 1)),
        'layer_indices': list(range(1, len(layer_altitudes) + 1))
    }

    if return_pupil_mask:
        result['pupil_mask'] = pupil_mask

    return result


def generate_filter_matrix_from_intmat(
    intmat,
    n_modes,
    n_modes_filtered,
    cut_modes=0,
    w_vec=None,
    smooth_tt=True,
    verbose=False
):
    """
    Generate a filter matrix from an interaction matrix.
    
    Creates a filtmat that can be used to filter specific modes (typically tip, tilt, focus)
    from WFS slopes. The filtmat contains both the interaction matrix subset and the
    corresponding reconstruction matrix.
    
    Args:
        intmat (numpy.ndarray or Intmat): Interaction matrix [n_slopes, n_modes_total]
                                          or SPECULA Intmat object
        n_modes (int): Number of modes to use for reconstruction
        n_modes_filtered (int): Number of modes to filter out (e.g., 3 for tip/tilt/focus)
        cut_modes (int, optional): Number of singular values to cut in SVD. Default: 0
        w_vec (numpy.ndarray, optional): Not supported, must be None (NotImplementedError otherwise).
        smooth_tt (bool, optional): Whether to smooth tip/tilt slopes by replacing with median.
                                   Default: True
        verbose (bool, optional): Whether to print detailed information. Default: False
        
    Returns:
        tuple: (intmat_subset, recmat_subset)
            - intmat_subset: Interaction matrix for filtered modes [n_slopes, n_modes_filtered]
            - recmat_subset: Reconstruction matrix for filtered modes [n_modes_filtered, n_slopes]
            
    Example:
        >>> from specula.data_objects.intmat import Intmat
        >>> intmat_obj = Intmat.restore('intmat.fits')
        >>> im_filt, rec_filt = generate_filter_matrix_from_intmat(
        ...     intmat_obj, n_modes=1000, n_modes_filtered=3
        ... )
        >>> print(f"Filter IM: {im_filt.shape}, Filter rec: {rec_filt.shape}")
    """

    # Handle Intmat object
    if isinstance(intmat, Intmat):
        intmat_obj = intmat
        intmat_array = cpuArray(intmat_obj.intmat)
    else:
        intmat_array = cpuArray(intmat)
        # Create temporary Intmat object for generate_rec
        intmat_obj = Intmat(intmat=intmat_array)

    if verbose:
        print(f"Generating filter matrix:")
        print(f"  Original intmat shape: {intmat_array.shape}")
        print(f"  Using {n_modes} modes for reconstruction")
        print(f"  Filtering {n_modes_filtered} modes")

    # SPECULA never applied w_vec, and removed it from Intmat.generate_rec() (SPECULA #873)
    if w_vec is not None:
        raise NotImplementedError("w_vec is not supported by Intmat.generate_rec()")

    # Generate reconstruction matrix using the first n_modes
    recmat_obj = intmat_obj.generate_rec(
        nmodes=n_modes,
        cut_modes=cut_modes,
    )

    if verbose:
        print(f"  Generated recmat shape: {recmat_obj.recmat.shape}")

    # Extract subset of interaction matrix (first n_modes_filtered columns)
    # Shape: [n_slopes, n_modes_filtered]
    intmat_subset = intmat_array[:, :n_modes_filtered].copy()

    # Smooth tip/tilt values if requested
    if smooth_tt and n_modes_filtered >= 2:
        n_slopes = intmat_subset.shape[0]
        n_slopes_per_axis = n_slopes // 2

        # Smooth first two modes (tip and tilt)
        # X slopes (first half) and Y slopes (second half) are smoothed separately
        for i in range(min(2, n_modes_filtered)):
            # X slopes
            intmat_subset[:n_slopes_per_axis, i] = np.median(
                intmat_subset[:n_slopes_per_axis, i]
            )
            # Y slopes
            intmat_subset[n_slopes_per_axis:, i] = np.median(
                intmat_subset[n_slopes_per_axis:, i]
            )

        if verbose:
            print(f"  Smoothed tip/tilt slopes using median values")

    # Extract subset of reconstruction matrix (first n_modes_filtered rows)
    # Shape: [n_modes_filtered, n_slopes]
    recmat_subset = cpuArray(recmat_obj.recmat[:n_modes_filtered, :], force_copy=True)

    if verbose:
        print(f"  Filter intmat shape: {intmat_subset.shape}")
        print(f"  Filter recmat shape: {recmat_subset.shape}")
        print(f"  Intmat range: [{intmat_subset.min():.3e}, {intmat_subset.max():.3e}]")
        print(f"  Recmat range: [{recmat_subset.min():.3e}, {recmat_subset.max():.3e}]")

    return intmat_subset, recmat_subset


def save_filter_matrix(
    intmat_subset,
    recmat_subset,
    output_filename,
    overwrite=False,
    verbose=False
):
    """
    Save the filtering matrix (filtmat) in FITS format.
    Replicates the PASSATA/IDL format.
    
    The filtmat is saved as a 3D FITS array with shape [2, n_slopes, n_modes]:
    - filtmat[0, :, :] = intmat_subset (interaction matrix for filtered modes)
    - filtmat[1, :, :] = recmat_subset.T (transposed reconstruction matrix)
    
    Args:
        intmat_subset (numpy.ndarray): Interaction matrix [n_slopes, n_modes_filtered]
        recmat_subset (numpy.ndarray): Reconstruction matrix [n_modes_filtered, n_slopes]
        output_filename (str or Path): FITS output filename
        overwrite (bool, optional): Whether to overwrite existing file. Default: False
        verbose (bool, optional): Whether to print detailed information. Default: False
        
    Example:
        >>> im_filt, rec_filt = generate_filter_matrix_from_intmat(...)
        >>> save_filter_matrix(im_filt, rec_filt, 'filtmat_lgs1.fits', overwrite=True)
    """

    # Convert to numpy if needed
    im = cpuArray(intmat_subset)
    rm = cpuArray(recmat_subset)

    nslopes, n_modes = im.shape

    # Check dimensions
    if rm.shape != (n_modes, nslopes):
        raise ValueError(f"Shape mismatch: intmat {im.shape}, recmat {rm.shape}")

    # Create 3D array: [2, nslopes, n_modes]
    # Axis 0: 0=intmat, 1=transposed recmat
    filtmat = np.zeros((2, nslopes, n_modes), dtype=im.dtype)

    # Fill the filtmat as in IDL
    filtmat[0, :, :] = im                # intmat
    filtmat[1, :, :] = rm.T              # transposed recmat [nslopes, n_modes]

    if verbose:
        print(f"Saving filter matrix:")
        print(f"  Filtmat shape: {filtmat.shape}")
        print(f"  Intmat min/max: {im.min():.3e}/{im.max():.3e}")
        print(f"  Recmat transposed min/max: {rm.T.min():.3e}/{rm.T.max():.3e}")

    # Check if file exists
    if os.path.exists(output_filename) and not overwrite:
        raise FileExistsError(f"{output_filename} already exists. Set overwrite=True to overwrite.")

    # Save to FITS
    hdu = fits.PrimaryHDU(filtmat)
    hdu.header['NMODES'] = n_modes
    hdu.header['NSLOPES'] = nslopes
    hdu.header['COMMENT'] = 'Filtmat: [0,:,:]=intmat, [1,:,:]=recmat.T'

    hdu.writeto(output_filename, overwrite=overwrite)

    if verbose:
        print(f"  Saved to {output_filename}")


def load_filter_matrix(filename, verbose=False):
    """
    Load a filter matrix from FITS file.
    
    Args:
        filename (str or Path): Path to FITS filtmat file
        verbose (bool, optional): Whether to print detailed information. Default: False
        
    Returns:
        tuple: (intmat_subset, recmat_subset)
            - intmat_subset: Interaction matrix [n_slopes, n_modes_filtered]
            - recmat_subset: Reconstruction matrix [n_modes_filtered, n_slopes]
            
    Example:
        >>> im_filt, rec_filt = load_filter_matrix('filtmat_lgs1.fits')
        >>> print(f"Loaded filter: IM {im_filt.shape}, Rec {rec_filt.shape}")
    """
    if verbose:
        print(f"Loading filter matrix from {filename}")

    with fits.open(filename) as hdul:
        filtmat = hdul[0].data

        if verbose:
            print(f"  Filtmat shape: {filtmat.shape}")
            if 'NMODES' in hdul[0].header:
                print(f"  N modes: {hdul[0].header['NMODES']}")
            if 'NSLOPES' in hdul[0].header:
                print(f"  N slopes: {hdul[0].header['NSLOPES']}")

        # Extract intmat and recmat
        intmat_subset = filtmat[0, :, :].copy()       # [n_slopes, n_modes]
        recmat_subset = filtmat[1, :, :].T.copy()     # [n_modes, n_slopes]

        if verbose:
            print(f"  Intmat shape: {intmat_subset.shape}")
            print(f"  Recmat shape: {recmat_subset.shape}")

    return intmat_subset, recmat_subset


def generate_filter_matrix_from_intmat_file(
    intmat_filename,
    n_modes,
    n_modes_filtered,
    output_filename,
    cut_modes=0,
    w_vec=None,
    smooth_tt=True,
    overwrite=False,
    verbose=False
):
    """
    Convenience function to load an intmat from file, generate filter matrix, and save it.
    
    This is a high-level wrapper that combines:
    1. Loading interaction matrix from FITS file
    2. Generating filter matrix
    3. Saving filter matrix to FITS file
    
    Args:
        intmat_filename (str or Path): Path to interaction matrix FITS file
        n_modes (int): Number of modes to use for reconstruction
        n_modes_filtered (int): Number of modes to filter (e.g., 3 for tip/tilt/focus)
        output_filename (str or Path): Path for output filtmat FITS file
        cut_modes (int, optional): Number of singular values to cut. Default: 0
        w_vec (numpy.ndarray, optional): Not supported, must be None (NotImplementedError otherwise).
        smooth_tt (bool, optional): Whether to smooth tip/tilt. Default: True
        overwrite (bool, optional): Whether to overwrite existing output file. Default: False
        verbose (bool, optional): Whether to print detailed information. Default: False
        
    Example:
        >>> generate_filter_matrix_from_intmat_file(
        ...     'intmat_lgs1_layer0.fits',
        ...     n_modes=1000,
        ...     n_modes_filtered=3,
        ...     output_filename='filtmat_lgs1.fits',
        ...     overwrite=True,
        ...     verbose=True
        ... )
    """
    if verbose:
        print(f"\n{'='*70}")
        print(f"GENERATING FILTER MATRIX FROM INTMAT FILE")
        print(f"{'='*70}")
        print(f"  Input: {intmat_filename}")
        print(f"  Output: {output_filename}")
        print(f"  N modes: {n_modes}")
        print(f"  N modes filtered: {n_modes_filtered}")
        print(f"{'='*70}\n")

    # Load intmat
    if verbose:
        print("1. Loading interaction matrix...")
    intmat_obj = Intmat.restore(str(intmat_filename))

    if verbose:
        print(f"   Loaded intmat shape: {intmat_obj.intmat.shape}")

    # Generate filter matrix
    if verbose:
        print("\n2. Generating filter matrix...")
    intmat_subset, recmat_subset = generate_filter_matrix_from_intmat(
        intmat_obj,
        n_modes=n_modes,
        n_modes_filtered=n_modes_filtered,
        cut_modes=cut_modes,
        w_vec=w_vec,
        smooth_tt=smooth_tt,
        verbose=verbose
    )

    # Save filter matrix
    if verbose:
        print("\n3. Saving filter matrix...")
    save_filter_matrix(
        intmat_subset,
        recmat_subset,
        output_filename,
        overwrite=overwrite,
        verbose=verbose
    )

    if verbose:
        print(f"\n{'='*70}")
        print(f"FILTER MATRIX GENERATION COMPLETE")
        print(f"{'='*70}\n")

    return intmat_subset, recmat_subset


def apply_spider_to_noise_covariance(
    pm,
    C_noise_inv=None,
    wfs_type='lgs',
    alpha=10.0,
    dilation_px=0.0,
    smooth_sigma_px=0.0,
    spider_angles_deg=None,
    spider_width_px=None,
    radial_range=None,
    active_wfs_mask=None,
    normalize_per_arm=False,
    weight_threshold=1e-3,
    in_place=False,
    return_diagnostics=False,
    display=False,
    display_save_path=None,
    verbose=False,
):
    """
    Build (if not provided) and modify the full inverse noise covariance matrix
    ``C_noise_inv`` to down-weight slopes perpendicular to the spider arms
    (e.g. to mitigate Low Wind Effect steps across the spider).

    The resulting matrix can be passed directly as ``C_noise=...`` to
    ``pm.compute_tomographic_reconstructor(...)``.

    Note:
        Because the LWE phase step is common to all WFSs on the pupil (up to WFS
        rotation), modeling it as independent directional noise per WFS lets the
        MMSE reconstructor average across ``n_wfs`` WFSs, effectively scaling the
        penalty by ``~1 / n_wfs`` compared to a single WFS. Choose ``alpha``
        accordingly (e.g. ``alpha ~ 10-100`` for 6 LGS WFSs).

    Args:
        pm (ParamsManager): Initialized ``ParamsManager`` instance.
        C_noise_inv (ndarray, optional): Pre-computed inverse noise covariance
            matrix from ``pm.build_noise_covariance(...)``. If ``None``, it is
            computed automatically via ``pm.build_noise_covariance``.
        wfs_type (str): WFS type (``'lgs'``, ``'ngs'``, ``'ref'``).
        alpha (float): Dimensionless penalty factor for the directional variance
            added perpendicular to each spider arm (relative to each WFS's base
            noise variance).
        dilation_px (float): Flat plateau half-width in pupil pixels around each
            spider arm (0.0 = strictly subapertures crossed by the spider).
        smooth_sigma_px (float): Gaussian roll-off sigma in pupil pixels beyond
            ``dilation_px`` (0.0 = strictly subapertures crossed by the spider).
        spider_angles_deg (sequence of float, optional): Explicit radial arm
            angles in degrees ``[0, 360)`` in ``pm.pup_mask``. If ``None``,
            detected automatically via ``detect_spider_arms_azimuthal``.
        spider_width_px (float, optional): Explicit arm width in pixels when
            ``spider_angles_deg`` is provided.
        radial_range (tuple of float or None): Fractional radial interval
            ``(f_min, f_max)`` within ``[r_in, r_out]`` used for azimuthal
            spider detection (or ``None`` for automatic radial plateau estimation).
        active_wfs_mask (sequence of bool, optional): Active WFS mask.
        normalize_per_arm (bool): Normalize per-arm subaperture weights to max 1.
            Default is False so coarse WFSs (e.g. 1x1, 8x8) are not inflated.
        weight_threshold (float): Minimum subaperture weight to apply update.
        in_place (bool): If True and ``C_noise_inv`` is provided, update in place.
        return_diagnostics (bool): If True, return ``(C_noise_inv_mod, diag_dict)``.
        display (bool or str): If True, display a figure with the weighted
            subapertures and variance-increase directions (normal vectors) for
            all active WFSs. Pass ``'first'`` to display only the first WFS.
        display_save_path (str, optional): If provided (with ``display``), save
            the figure to this path instead of calling ``plt.show()``.
        verbose (bool): Print summary diagnostics per WFS.

    Returns:
        ndarray or tuple: Modified ``C_noise_inv`` (or
        ``(C_noise_inv, diagnostics)`` if ``return_diagnostics=True``).
    """
    wfs_list_full = [wfs for wfs in pm.wfs_list if wfs_type in wfs['name']]
    if active_wfs_mask is not None:
        if len(active_wfs_mask) != len(wfs_list_full):
            raise ValueError(
                f"active_wfs_mask length ({len(active_wfs_mask)}) does not match "
                f"number of {wfs_type.upper()} WFS ({len(wfs_list_full)})"
            )
        active_indices = [i for i, mask in enumerate(active_wfs_mask) if mask]
    else:
        active_indices = list(range(len(wfs_list_full)))

    n_slopes_list = []
    wfs_params_list = []
    for original_idx in active_indices:
        actual_wfs_idx = int(wfs_list_full[original_idx]['index'])
        wfs_params_i = pm.get_wfs_params(wfs_type, actual_wfs_idx, xp_local=np)
        if wfs_params_i['idx_valid_sa'] is not None:
            n_slopes_this_wfs = len(wfs_params_i['idx_valid_sa']) * 2
        else:
            n_slopes_this_wfs = wfs_params_i['wfs_nsubaps'] ** 2 * 2
        n_slopes_list.append(n_slopes_this_wfs)
        wfs_params_list.append((actual_wfs_idx, wfs_params_i))

    n_slopes_total = sum(n_slopes_list)

    if C_noise_inv is None:
        if wfs_type == 'lgs':
            recon_params = pm.lgs_recon_params
        elif wfs_type == 'ngs':
            recon_params = pm.ngs_recon_params
        elif wfs_type == 'ref':
            recon_params = pm.ref_recon_params
        else:
            raise ValueError(f"Invalid wfs_type: {wfs_type}")

        C_noise_inv = pm.build_noise_covariance(
            wfs_type=wfs_type,
            n_wfs=len(active_indices),
            n_slopes_total=n_slopes_total,
            use_elongation=recon_params['noise_elong_model'],
            active_wfs_mask=active_wfs_mask,
            verbose=verbose,
        )
        in_place = True

    out = C_noise_inv if in_place else C_noise_inv.copy()
    if out.shape != (n_slopes_total, n_slopes_total):
        raise ValueError(
            f"C_noise_inv shape {out.shape} does not match expected "
            f"({n_slopes_total}, {n_slopes_total})"
        )

    # Detect spider arms once on pm.pup_mask when using automatic detection
    arms_geometry = None
    if spider_angles_deg is None and n_slopes_total > 0:
        arms_geometry = detect_spider_arms_azimuthal(
            pm.pup_mask, radial_range=radial_range
        )
        if not arms_geometry[0]:
            import warnings
            warnings.warn(
                "No spider arms detected in pm.pup_mask; "
                "C_noise_inv will be returned unchanged.",
                RuntimeWarning,
                stacklevel=2,
            )

    wfs_diagnostics = []
    start_idx = 0
    for i, (actual_wfs_idx, wfs_params_i) in enumerate(wfs_params_list):
        n_slopes_wfs = n_slopes_list[i]
        end_idx = start_idx + n_slopes_wfs
        if n_slopes_wfs == 0:
            wfs_diagnostics.append({
                'wfs_index': actual_wfs_idx,
                'wfs_rotation': wfs_params_i['wfs_rotation'],
                'wfs_nsubaps': wfs_params_i['wfs_nsubaps'],
                'idx_valid_sa': wfs_params_i['idx_valid_sa'],
                'n_subaps_valid': 0,
                'arms_info': [],
            })
            continue

        arms_info = compute_spider_subaperture_weights_and_normals(
            pup_mask=pm.pup_mask,
            wfs_nsubaps=wfs_params_i['wfs_nsubaps'],
            wfs_rotation=wfs_params_i['wfs_rotation'],
            wfs_translation=wfs_params_i['wfs_translation'],
            wfs_magnification=wfs_params_i['wfs_magnification'],
            wfs_anamorphosis_90=wfs_params_i.get('wfs_anamorphosis_90', 1.0),
            wfs_anamorphosis_45=wfs_params_i.get('wfs_anamorphosis_45', 1.0),
            idx_valid_sa=wfs_params_i['idx_valid_sa'],
            dilation_px=dilation_px,
            smooth_sigma_px=smooth_sigma_px,
            spider_angles_deg=spider_angles_deg,
            spider_width_px=spider_width_px,
            radial_range=radial_range,
            arms_geometry=arms_geometry,
            normalize_per_arm=normalize_per_arm,
            specula_convention=True,
        )

        block_view = out[start_idx:end_idx, start_idx:end_idx]
        update_wfs_noise_cov_inv_for_spider(
            block_view,
            arms_info=arms_info,
            alpha=alpha,
            sigma_noise2_base=None,
            weight_threshold=weight_threshold,
            in_place=True,
        )

        if verbose:
            max_w = np.zeros(n_slopes_wfs // 2, dtype=np.float64)
            for arm in arms_info:
                max_w = np.maximum(max_w, arm['weights'])
            n_affected = int(np.count_nonzero(max_w > weight_threshold))
            angles_str = ", ".join(f"{arm['angle_deg']:.1f}deg" for arm in arms_info)
            print(
                f"  WFS {actual_wfs_idx} (rot={wfs_params_i['wfs_rotation']} deg): "
                f"{len(arms_info)} arms [{angles_str}], "
                f"{n_affected}/{n_slopes_wfs // 2} subaps weighted (alpha={alpha})"
            )

        wfs_diagnostics.append({
            'wfs_index': actual_wfs_idx,
            'wfs_rotation': wfs_params_i['wfs_rotation'],
            'wfs_nsubaps': wfs_params_i['wfs_nsubaps'],
            'idx_valid_sa': wfs_params_i['idx_valid_sa'],
            'n_subaps_valid': n_slopes_wfs // 2,
            'arms_info': arms_info,
        })
        start_idx = end_idx

    if display:
        _plot_spider_diagnostics(
            wfs_diagnostics,
            alpha=alpha,
            dilation_px=dilation_px,
            smooth_sigma_px=smooth_sigma_px,
            only_first=(display == 'first'),
            save_path=display_save_path,
        )

    if return_diagnostics:
        return out, {'wfs': wfs_diagnostics, 'alpha': alpha,
                     'dilation_px': dilation_px, 'smooth_sigma_px': smooth_sigma_px}
    return out


def _plot_spider_diagnostics(
    wfs_diagnostics,
    alpha,
    dilation_px,
    smooth_sigma_px,
    only_first=False,
    save_path=None,
):
    """Plot weighted subapertures and normal directions for WFSs."""
    import matplotlib.pyplot as plt
    from synim.geometry import _valid_sa_indices

    items = wfs_diagnostics[:1] if only_first else wfs_diagnostics
    n_wfs = len(items)
    if n_wfs == 0:
        return

    ncols = min(3, n_wfs)
    nrows = int(np.ceil(n_wfs / ncols))
    fig, axes = plt.subplots(
        nrows, ncols, figsize=(5.0 * ncols, 4.5 * nrows), squeeze=False
    )

    for idx, wfs_info in enumerate(items):
        ax = axes[idx // ncols, idx % ncols]
        arms = wfs_info['arms_info']
        n_sub = int(wfs_info['wfs_nsubaps'])
        if not arms:
            ax.set_title(f"WFS {wfs_info['wfs_index']} (no arms)")
            continue

        w_map = np.zeros((n_sub, n_sub), dtype=np.float64)
        for arm in arms:
            w_map = np.maximum(w_map, arm['weights_2d'])

        # Mask out invalid subapertures so the pupil boundary is visible
        valid_idx = _valid_sa_indices(wfs_info.get('idx_valid_sa'), n_sub, True)
        if valid_idx is not None:
            valid_mask = np.zeros(n_sub * n_sub, dtype=bool)
            valid_mask[valid_idx] = True
            valid_mask = valid_mask.reshape(n_sub, n_sub)
            w_disp = np.where(valid_mask, w_map, np.nan)
        else:
            w_disp = w_map

        cmap = plt.get_cmap('inferno').with_extremes(bad='#e6e6e6')
        im_plot = ax.imshow(w_disp, origin='lower', cmap=cmap, vmin=0.0, vmax=1.0)
        plt.colorbar(im_plot, ax=ax, fraction=0.046, pad=0.04)

        # Draw bidirectional arrows along the variance-increase direction (normal)
        arrow_len = max(2.5, 0.08 * n_sub)
        for arm in arms:
            w2d = arm['weights_2d']
            if valid_idx is not None:
                w2d = np.where(valid_mask, w2d, 0.0)
            max_w = float(np.max(w2d)) if w2d.size else 0.0
            if max_w <= 0:
                continue
            rr, cc = np.where(w2d > 0.5 * max_w)
            if rr.size > 0:
                r0, c0 = float(np.mean(rr)), float(np.mean(cc))
                n0, n1 = arm['normal']  # (n_row, n_col) for specula_convention=True
                ax.annotate(
                    '', xy=(c0 + arrow_len * n1, r0 + arrow_len * n0),
                    xytext=(c0 - arrow_len * n1, r0 - arrow_len * n0),
                    arrowprops=dict(arrowstyle='<->', color='cyan', lw=1.6),
                )

        ax.set_title(f"WFS {wfs_info['wfs_index']} (rot={wfs_info['wfs_rotation']} deg)")
        ax.set_xlabel("Subap col (slope block 1)")
        ax.set_ylabel("Subap row (slope block 0)")

    for idx in range(n_wfs, nrows * ncols):
        axes[idx // ncols, idx % ncols].axis('off')

    fig.suptitle(
        f"Spider LWE weights & variance-increase directions "
        f"(alpha={alpha:g}, dilation={dilation_px:g}px, sigma={smooth_sigma_px:g}px)"
    )
    plt.tight_layout()
    if save_path is not None:
        plt.savefig(save_path, dpi=150)
        plt.close(fig)
    else:
        plt.show()


# Update __all__ at the end
__all__ = [
    'parse_params_file',
    'is_simple_config',
    'extract_wfs_list',
    'extract_dm_list',
    'extract_layer_list',
    'extract_opt_list',
    'validate_opt_sources',
    'load_pupilstop',
    'check_base_mask_matches_pupil',
    'count_component_modes',
    'load_influence_functions',
    'find_slopec_key',
    'find_subapdata',
    'extract_projection_params',
    'extract_source_coordinates',
    'extract_source_height',
    'extract_source_info',
    'determine_source_type',
    'wfs_fov_from_config',
    'build_source_filename_part',
    'build_pupil_filename_part',
    'build_wfs_filename_part',
    'build_component_filename_part',
    'get_tag_or_object',
    'generate_im_filename',
    'generate_pm_filename',
    'generate_pm_filenames',
    'generate_cov_filename',
    'compute_layer_weights_from_turbulence',
    'compute_mmse_reconstructor',
    'compute_pinv_lo_reconstructor',
    'assemble_lo_prior',
    'compute_mmse_lo_reconstructor',
    'compute_plate_scale_coeff',
    'invert_spd',
    'update_component_calibration_metadata',
    'compute_influence_functions_and_modalbases',
    'generate_filter_matrix_from_intmat',
    'save_filter_matrix',
    'load_filter_matrix',
    'generate_filter_matrix_from_intmat_file',
    'detect_spider_arms_azimuthal',
    'compute_spider_subaperture_weights_and_normals',
    'update_wfs_noise_cov_inv_for_spider',
    'apply_spider_to_noise_covariance',
]