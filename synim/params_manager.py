import os
import warnings
import re
import inspect
import numpy as np
import matplotlib.pyplot as plt
from astropy.io import fits

import synim as _synim
_synim._require_init(__name__)
# *** Import xp, cpuArray, to_xp, float_dtype ***
from synim import (
    xp, cpuArray, to_xp, int_dtype, float_dtype, cpu_float_dtype,
    default_target_device_idx, global_precision
)

import synim.synim as synim
import synim.synpm as synpm

# Import all utility functions from params_utils
from synim.utils import *
from synim.params_utils import *
from synim.resource_monitor import ResourceMonitor, _NullMonitor

try:
    import specula
except ImportError as exc:
    raise ImportError(
        "ParamsManager requires SPECULA.\n"
        "Install it with: pip install specula\n"
        "or from: https://github.com/ArcetriAdaptiveOptics/SPECULA"
    ) from exc

# Initialize SPECULA with the SynIM configuration only if the caller has not done it already
if specula.xp is None:
    specula.init(device_idx=_synim.default_target_device_idx,
                 precision=_synim.global_precision)

from specula.calib_manager import CalibManager
from specula.data_objects.intmat import Intmat
from specula.data_objects.recmat import Recmat
from specula.lib.modal_base_generator import compute_ifs_covmat
from specula.lib.calc_noise_cov_elong import calc_noise_cov_elong

def _im_from_arrays(im_arrays, im_filename):
    """Interaction matrix from compute_interaction_matrices(in_memory=True)."""
    if im_filename not in im_arrays:
        raise KeyError(f"Interaction matrix {im_filename} not in im_arrays: compute it"
                       " with compute_interaction_matrices(in_memory=True)")
    return im_arrays[im_filename]


def _release_gpu_memory():
    """
    Return to the GPU the blocks of the cupy memory pool that are not in use
    (no effect on CPU). cupy keeps the freed blocks for reuse, but blocks
    left by a component often do not fit the arrays of the next one (the
    grids have different sizes), so without this the pool grows by
    fragmentation well beyond the memory actually in use.
    """
    if xp is not np:
        xp.get_default_memory_pool().free_all_blocks()


def _parse_sigma2(value):
    """sigma2inNm2 of the yml: a scalar (all the WFSs of the type) or one value per WFS."""
    if isinstance(value, (list, tuple, np.ndarray)):
        return [float(v) for v in value]
    return float(value)


def _sigma2_per_wfs(sigma2_in_nm2, n_wfs, wfs_type):
    """One sigma2 [nm^2] per WFS of the type, as a numpy array."""
    if np.isscalar(sigma2_in_nm2):
        return np.full(n_wfs, float(sigma2_in_nm2))
    sigma2 = np.asarray(sigma2_in_nm2, dtype=float)
    if sigma2.shape != (n_wfs,):
        raise ValueError(f"reconstruction.{wfs_type}.sigma2inNm2 has {sigma2.size} values"
                         f" for {n_wfs} {wfs_type.upper()} WFSs")
    return sigma2


def _pupil_filename(rec_filename):
    """File name of the pupil-mode rows of a pinv_lo reconstructor: _pupil
    before the active-WFS suffix _v<mask>, which stays the last one."""
    root, ext = os.path.splitext(rec_filename)
    match = re.search(r'_v[01]+$', root)
    if match:
        return f"{root[:match.start()]}_pupil{match.group()}{ext}"
    return f"{root}_pupil{ext}"


def _format_sigma2(sigma2_in_nm2, fmt=".2e", sep=", "):
    """sigma2 (scalar or one value per WFS) as a string."""
    if np.isscalar(sigma2_in_nm2):
        return format(float(sigma2_in_nm2), fmt)
    return sep.join(format(float(v), fmt) for v in sigma2_in_nm2)


RECONSTRUCTOR_METHODS = ('mmse', 'pinv', 'pinv_lo')


def _check_recon_method_keys(wfs_type, params):
    """
    Check that the keys of a 'reconstruction' sub-section are used by its
    reconstructor_method and lo_tt_plate_scale: a key without effect would be
    misleading, so it is an error (MMSE noise keys with pinv/pinv_lo, mode
    lists without the LO model, NGS weights without pinv).
    'pinv_lo' is a deprecated alias of 'pinv' with lo_tt_plate_scale: true.
    """
    method = params['reconstructor_method']
    if method is not None and method not in RECONSTRUCTOR_METHODS:
        raise ValueError(f"reconstruction.{wfs_type}.reconstructor_method must be one of"
                         f" {RECONSTRUCTOR_METHODS}, got '{method}'")
    lo_flag = params.get('lo_tt_plate_scale', False)
    if not isinstance(lo_flag, bool):
        raise ValueError(f"reconstruction.{wfs_type}.lo_tt_plate_scale must be true or"
                         f" false, got {lo_flag!r}")
    if method == 'pinv_lo':
        warnings.warn(f"reconstruction.{wfs_type}.reconstructor_method 'pinv_lo' is"
                      f" deprecated: use 'pinv' with lo_tt_plate_scale: true",
                      DeprecationWarning)
    lo = lo_flag or method == 'pinv_lo'
    if lo:
        if params['tt_modes'] is None or params['plate_scale_modes'] is None:
            raise ValueError(f"reconstruction.{wfs_type}: the LO model (lo_tt_plate_scale"
                             f" or 'pinv_lo') needs tt_modes and plate_scale_modes")
        if method in (None, 'mmse') and params['n_low_modes_zero_filt'] != 0:
            raise ValueError(f"reconstruction.{wfs_type}.n_low_modes_zero_filt has no"
                             f" effect with lo_tt_plate_scale: remove it")
    if params.get('wfs_weights') is not None and not (lo and method in ('pinv', 'pinv_lo')):
        raise ValueError(f"reconstruction.{wfs_type}.wfs_weights is used only with"
                         f" reconstructor_method 'pinv' and lo_tt_plate_scale (with"
                         f" 'mmse' the weights come from the noise): remove it")
    if method in ('pinv', 'pinv_lo'):
        # (yml key, parsed value, value is neutral)
        mmse_keys = [
            # a scalar or one value per WFS
            ('sigma2inNm2', params['sigma2_in_nm2'],
             bool(np.all(np.asarray(params['sigma2_in_nm2'], dtype=float) <= 0))),
            ('noise_elong_model', params['noise_elong_model'], not params['noise_elong_model']),
            ('naThicknessInM', params['naThicknessInM'], params['naThicknessInM'] == 0),
            ('tGparameter', params['tGparameter'], params['tGparameter'] == 0),
            ('n_low_modes_zero_filt', params['n_low_modes_zero_filt'],
             params['n_low_modes_zero_filt'] == 0),
        ]
        for key, value, neutral in mmse_keys:
            if not neutral:
                raise ValueError(f"reconstruction.{wfs_type}.{key} = {value} has no effect"
                                 f" with reconstructor_method '{method}' (MMSE only):"
                                 f" remove it")
    lo_keys = [k for k in ('tt_modes', 'plate_scale_modes', 'pupil_modes')
               if params.get(k) is not None]
    if not lo and lo_keys:
        raise ValueError(f"reconstruction.{wfs_type}.{lo_keys} are used only with"
                         f" lo_tt_plate_scale: true: remove them")


def _effective_method(method, lo_tt_plate_scale):
    """
    Internal method name: 'mmse', 'pinv', 'pinv_lo' (pinv with the LO model)
    or 'mmse_lo' (MMSE with the LO model).
    """
    if not lo_tt_plate_scale or method == 'pinv_lo':
        return method
    return {'pinv': 'pinv_lo', 'mmse': 'mmse_lo'}[method]


def _resolve_reconstructor_method(arg_method, yml_method, wfs_type):
    """
    Reconstructor method from the argument of compute_tomographic_reconstructor
    and from reconstruction.<wfs_type>.reconstructor_method of the yml: the yml
    wins when set (its keys are checked for that method, e.g. no noise keys for
    pinv/pinv_lo), the argument cannot contradict it; 'pinv_lo' needs keys that
    the yml accepts only with 'pinv_lo', so it must be set in the yml.
    """
    if arg_method is not None and arg_method not in RECONSTRUCTOR_METHODS:
        raise ValueError(f"reconstructor_method must be one of {RECONSTRUCTOR_METHODS},"
                         f" got '{arg_method}'")
    if yml_method is not None:
        if arg_method is not None and arg_method != yml_method:
            raise ValueError(f"reconstructor_method '{arg_method}' contradicts"
                             f" reconstruction.{wfs_type}.reconstructor_method"
                             f" '{yml_method}' of the yml")
        return yml_method
    if arg_method == 'pinv_lo':
        raise ValueError(f"reconstructor_method 'pinv_lo' must be set in the yml"
                         f" (reconstruction.{wfs_type}), with tt_modes and"
                         f" plate_scale_modes")
    return arg_method or 'mmse'


class ParamsManager:
    """
    Class for managing parameters needed to compute interaction matrices
    for all combinations of DMs and WFSs without redundant loading.
    """

    _monitor = _NullMonitor()  # class-level fallback when __init__ is bypassed

    def __init__(self, params_file, root_dir=None, verbose=False, monitor=False,
                 require_subapdata_file=True):
        """
        Initialize the manager and load all common parameters.

        Args:
            params_file (str or dict): Path to YAML configuration file or dictionary
            root_dir (str, optional): Root directory to override in params
            verbose (bool): Whether to print detailed information
            require_subapdata_file (bool): If True, missing subapdata files raise an error.
        """
        # Load configuration
        self.params_file = params_file
        if isinstance(params_file, str):
            self.params = parse_params_file(params_file)
        else:
            self.params = params_file

        self.verbose = verbose

        if isinstance(monitor, ResourceMonitor):
            self._monitor = monitor
        elif monitor:
            self._monitor = ResourceMonitor()
        else:
            self._monitor = _NullMonitor()

        self.target_device_idx = default_target_device_idx
        self.precision = global_precision
        self.require_subapdata_file = require_subapdata_file

        # Set root_dir if provided
        if root_dir:
            if 'main' in self.params:
                self.params['main']['root_dir'] = root_dir
                if verbose:
                    print(f"Root directory set to: {self.params['main']['root_dir']}")

        # initialize im_dir, pm_dir, rec_dir, cov_dir
        self.im_dir = self.params['main']['root_dir'] + '/synim/'
        self.pm_dir = self.params['main']['root_dir'] + '/synpm/'
        self.rec_dir = self.params['main']['root_dir'] + '/synrec/'
        self.cov_dir = self.params['main']['root_dir'] + '/covariance/'

        # Initialize the CalibManager
        self.main_params = self.params['main']
        self.cm = CalibManager(self.main_params['root_dir'])

        # Extract common parameters
        self.pixel_pupil = self.main_params['pixel_pupil']
        self.pixel_pitch = self.main_params['pixel_pitch']
        self.pup_diam_m = self.pixel_pupil * self.pixel_pitch

        # Determine configuration type
        self.is_simple_config = is_simple_config(self.params)

        # Load all WFS and DM configurations
        self.wfs_list = extract_wfs_list(self.params)
        self.dm_list = extract_dm_list(self.params)

        # As in SPECULA (DM nmodes=None): a component without nmodes uses all its modes
        self._set_default_nmodes()

        # *** Extract and cache projection/reconstructor params ***
        self._extract_advanced_params()

        if self.verbose:
            print(f"Found {len(self.wfs_list)} WFS(s) and {len(self.dm_list)} DM(s)")
            for wfs in self.wfs_list:
                print(f"  WFS: {wfs['name']} (type: {wfs['type']}, index: {wfs['index']})")
            for dm in self.dm_list:
                print(f"  DM: {dm['name']} (index: {dm['index']})")
           # Validate optical sources if present
            validate_opt_sources(self.params, verbose=True)

        # Pre-load pupil mask
        self.pup_mask = self._load_pupil_mask()

        # Cache for DM and WFS parameters (loaded on demand)
        self.dm_cache = {}  # Key: dm_index, Value: dict with dm_array, dm_mask, etc.
        self.wfs_cache = {}  # Key: (wfs_type, wfs_index), Value: dict with wfs params
        # Offline slopes filter matrices, read once: Key: (path, array module)
        self._filtmat_cache = {}

    def _set_default_nmodes(self):
        """
        Set 'nmodes' to the total number of modes of the files (influence function,
        or M2C if present) for the DM/layer components that do not specify it.

        Done once here, so that every later use of 'nmodes' (interaction and
        projection matrices, cached file names, mode slicing) sees the same explicit
        value, as if it were written in the configuration. Components without
        influence function files (e.g. generated from type_str) are not changed.
        Note: self.params is modified in place.
        """
        components = [dm['name'] for dm in self.dm_list]
        components += [layer['name'] for layer in extract_layer_list(self.params)]
        for key in components:
            config = self.params[key]
            if not isinstance(config, dict) or 'nmodes' in config:
                continue
            n_modes = count_component_modes(self.cm, config, full_config=self.params)
            if n_modes is None:
                continue
            config['nmodes'] = n_modes
            if self.verbose:
                print(f"  {key}: nmodes not specified, using all {n_modes} modes")

    def set_require_subapdata_file(self, value):
        """Set whether missing subapdata files should raise an error."""
        self.require_subapdata_file = bool(value)

    def _load_pupil_mask(self):
        """
        Load or create the pupil mask.
        
        Returns:
            numpy.ndarray: Pupil mask array
        """
        pup_mask = None
        pupilstop_params = None
        if 'pupilstop' in self.params:
            pupilstop_params = self.params['pupilstop']
            if self.verbose:
                print("Found 'pupilstop' in params")
        elif 'pupil_stop' in self.params:
            pupilstop_params = self.params['pupil_stop']
            if self.verbose:
                print("Found 'pupil_stop' in params")
        if pupilstop_params is None:
            raise ValueError("Pupilstop parameters not found in configuration")
        pup_mask = load_pupilstop(self.cm, pupilstop_params, self.pixel_pupil, self.pixel_pitch,
                                verbose=self.verbose)

        # If no pupilstop defined, create a default circular pupil
        if pup_mask is None:
            simul_params = SimulParams(pixel_pupil=self.pixel_pupil, pixel_pitch=self.pixel_pitch)
            pupilstop = Pupilstop(
                simul_params,
                mask_diam=1.0,
                obs_diam=0.0,
                target_device_idx=-1,
                precision=0
            )
            pup_mask = pupilstop.A

        # *** Convert to xp with float_dtype ***
        pup_mask = to_xp(xp, pup_mask, dtype=float_dtype)

        if self.verbose:
            print('---> valid pixels: ', int(np.sum(pup_mask > 0.5)))

        return pup_mask


    def _extract_advanced_params(self):
        """
        Extract and cache advanced parameters for projection and reconstruction.
        
        This method consolidates all parameter extraction logic in one place,
        determining the source of parameters based on priority:
        1. YAML modern format (projection/reconstructor sections)
        2. IDL legacy format (modalrec1 section)
        3. Defaults
        
        Sets the following attributes:
        - self.projection_params: dict or None
        - self.proj_reg_factor: float
        """

        # ==================== PROJECTION PARAMETERS ====================
        # Priority 1: Try new YAML 'projection' section
        self.projection_params = extract_projection_params(self.params)

        if self.projection_params is not None:
            # Use reg_factor from projection section
            self.proj_reg_factor = float(self.projection_params['reg_factor'])

            if self.verbose:
                print(f"\nFound 'projection' section:")
                print(f"  Optical sources: {len(self.projection_params['opt_sources'])}")
                print(f"  reg_factor: {self.proj_reg_factor}")
                if 'ifunc_inverse_tag' in self.projection_params:
                    print(f"  ifunc_inverse_tag: {self.projection_params['ifunc_inverse_tag']}")
        else:
            # Priority 2: Try IDL-style 'modalrec1.proj_regFactor'
            modalrec1 = self.params.get('modalrec1', {})
            proj_reg_factor_val = modalrec1.get('proj_regFactor', None)
            if proj_reg_factor_val is not None:
                self.proj_reg_factor = float(proj_reg_factor_val)
            else:
                self.proj_reg_factor = None

            if self.proj_reg_factor is None:
                # Priority 3: Default
                self.proj_reg_factor = 1e-8

                if self.verbose:
                    print(f"\nWARNING: No projection parameters found, using defaults:")
                    print(f"  reg_factor: {self.proj_reg_factor}")
            else:
                if self.verbose:
                    print(f"\nUsing IDL-style projection parameters:")
                    print(f"  reg_factor from modalrec1.proj_regFactor: {self.proj_reg_factor}")

        # ==================== RECONSTRUCTOR PARAMETERS ====================
        self.ngs_n_modes_dm = []
        self.ngs_n_modes_layer = []
        self.ref_n_modes_dm = []
        self.ref_n_modes_layer = []

        # Try YAML format first (reconstruction section)
        if 'reconstruction' in self.params:
            recon_section = self.params['reconstruction']
            top_level = [k for k in ('reconstructor_method', 'lo_tt_plate_scale', 'tt_modes',
                                     'plate_scale_modes', 'pupil_modes', 'wfs_weights')
                         if k in recon_section]
            if top_level:
                raise ValueError(f"reconstruction.{top_level} must be in the lgs/ngs/ref"
                                 f" sub-section")

            # Default values (top-level, backward compatible)
            if 'sigma2inNm2' in recon_section and 'lgs' not in recon_section \
                and 'ngs' not in recon_section and 'ref' not in recon_section:

                print('A single general section is set for reconstruction noise parameters.'
                      ' It will be applied to all WFS types (LGS, NGS, REF).')
                default_sigma2      = float(recon_section.get('sigma2inNm2', 0.0))
                default_elong       = recon_section.get('noise_elong_model', False)
                default_na_thick    = float(recon_section.get('naThicknessInM', 0.0))
                default_tg          = float(recon_section.get('tGparameter', 0.0))
                default_n_low       = int(recon_section.get('n_low_modes_zero_filt', 0))
                self.lgs_recon_params = {'sigma2_in_nm2': default_sigma2,
                                        'noise_elong_model': default_elong,
                                        'naThicknessInM': default_na_thick,
                                        'tGparameter': default_tg,
                                        'n_low_modes_zero_filt': default_n_low}
                self.ngs_recon_params = {'sigma2_in_nm2': default_sigma2,
                                        'noise_elong_model': None,
                                        'naThicknessInM': None,
                                        'tGparameter': None,
                                        'n_low_modes_zero_filt': default_n_low}
                self.ref_recon_params = {'sigma2_in_nm2': default_sigma2,
                                        'noise_elong_model': None,
                                        'naThicknessInM': None,
                                        'tGparameter': None,
                                        'n_low_modes_zero_filt': default_n_low}

            else:

                def _get_wfs_recon_params(wfs_type):
                    """Get reconstruction noise params for a specific WFS type."""
                    sub = recon_section.get(wfs_type, {})
                    params = {
                        'sigma2_in_nm2':    _parse_sigma2(sub.get('sigma2inNm2', 0.0)),
                        'noise_elong_model': sub.get('noise_elong_model', False),
                        'naThicknessInM':   float(sub.get('naThicknessInM', 0.0)),
                        'tGparameter':      float(sub.get('tGparameter', 0.0)),
                        'n_low_modes_zero_filt': int(sub.get('n_low_modes_zero_filt', 0)),
                        'reconstructor_method': sub.get('reconstructor_method', None),
                        'lo_tt_plate_scale': sub.get('lo_tt_plate_scale', False),
                        'tt_modes': sub.get('tt_modes', None),
                        'plate_scale_modes': sub.get('plate_scale_modes', None),
                        'pupil_modes': sub.get('pupil_modes', None),
                        'wfs_weights': sub.get('wfs_weights', None),
                    }
                    _check_recon_method_keys(wfs_type, params)
                    return params

                self.lgs_recon_params = _get_wfs_recon_params('lgs')
                self.ngs_recon_params = _get_wfs_recon_params('ngs')
                self.ref_recon_params = _get_wfs_recon_params('ref')

            # Extract NGS and REF mode configurations ***
            self.ngs_n_modes_dm = recon_section.get('ngs_n_modes_dm', [])
            self.ngs_n_modes_layer = recon_section.get('ngs_n_modes_layer', [])
            self.ref_n_modes_dm = recon_section.get('ref_n_modes_dm', [])
            self.ref_n_modes_layer = recon_section.get('ref_n_modes_layer', [])

            if self.verbose:
                print(f"  Using YAML 'reconstruction' section")
                for wt in ['lgs', 'ngs', 'ref']:
                    p = getattr(self, f'{wt}_recon_params')
                    print(f"  [{wt.upper()}] sigma2={_format_sigma2(p['sigma2_in_nm2'])},"
                          f" elong={p['noise_elong_model']},"
                          f" naThick={p['naThicknessInM']},"
                          f" tG={p['tGparameter']}")

        # Fallback to IDL-style modalrec1
        elif 'modalrec1' in self.params:
            modalrec1 = self.params['modalrec1']
            self.sigma2_in_nm2 = float(modalrec1.get('sigma2inNm2', 2e4))
            self.noise_elong_model = modalrec1.get('noiseCovTallon', None)
            self.naThicknessInM = float(modalrec1.get('naThicknessInM', 10.0))
            self.tGparameter = float(modalrec1.get('tGparameter', 0.0))

            if self.verbose:
                print(f"  Using IDL 'modalrec1' section")
                print(f"  sigma2_in_nm2: {self.sigma2_in_nm2}")
                print(f"  noise_elong_model: {self.noise_elong_model}")
                print(f"  naThicknessInM: {self.naThicknessInM}")
                print(f"  tGparameter: {self.tGparameter}")

        # Default fallback
        else:
            self.sigma2_in_nm2 = 2e4
            self.noise_elong_model = False
            self.naThicknessInM = 10.0
            self.tGparameter = 0.0

            if self.verbose:
                for wt in ['lgs', 'ngs', 'ref']:
                    if hasattr(self, f'{wt}_recon_params'):
                        p = getattr(self, f'{wt}_recon_params')
                        print(f"  [{wt.upper()}] sigma2={_format_sigma2(p['sigma2_in_nm2'])},"
                            f" elong={p['noise_elong_model']},"
                            f" naThick={p['naThicknessInM']},"
                            f" tG={p['tGparameter']}")


    def _get_recon_params(self, wfs_type):
        """
        Get reconstruction noise parameters for a specific WFS type,
        with fallback to general scalar attributes.
        
        Priority:
        1. {wfs_type}_recon_params (from YAML 'reconstruction' section)
        2. Scalar attributes (from IDL 'modalrec1' or defaults)
        
        Args:
            wfs_type (str): WFS type ('lgs', 'ngs', 'ref')
            
        Returns:
            dict: Reconstruction parameters with keys:
                - 'sigma2_in_nm2'
                - 'noise_elong_model'
                - 'naThicknessInM'
                - 'tGparameter'
        """
        return getattr(self, f'{wfs_type}_recon_params', {
            'sigma2_in_nm2':    getattr(self, 'sigma2_in_nm2',    2e4),
            'noise_elong_model': getattr(self, 'noise_elong_model', False),
            'naThicknessInM':   getattr(self, 'naThicknessInM',   10000.0),
            'tGparameter':      getattr(self, 'tGparameter',       0.0),
            'n_low_modes_zero_filt': 0,
        })


    def _has_offline_slopes_filter_config(self, wfs_type, wfs_index):
        """Return True when an offline slopes filter is configured for this WFS."""
        if wfs_type == 'lgs':
            slopec_key = f'slopec_lgs{wfs_index}'
            if slopec_key not in self.params:
                slopec_key = f'slopec{wfs_index}'
        elif wfs_type == 'ngs':
            slopec_key = f'slopec_ngs{wfs_index}'
        elif wfs_type == 'ref':
            slopec_key = f'slopec_ref{wfs_index}'
        else:
            return False

        if slopec_key not in self.params:
            return False

        slopec_params = self.params[slopec_key]

        # Inline filtering is already applied in SPECULA and does not match the offline path.
        if 'filtName' in slopec_params:
            return False

        return ('filtmat_tag' in slopec_params) or ('filtmat_data' in slopec_params)


    def _get_low_modes_cut_if_applicable(self, wfs_type, apply_filter,
                                         active_wfs_mask=None, verbose=False):
        """
        Return configured low-mode cut when it is valid for this run.

        The cut is only allowed when slopes filtering is active and at least one
        selected WFS has an offline filter configuration.
        """
        recon_params = self._get_recon_params(wfs_type)
        n_cut = int(recon_params.get('n_low_modes_zero_filt', 0) or 0)

        if n_cut < 0:
            raise ValueError("n_low_modes_zero_filt must be >= 0")
        if n_cut == 0:
            return 0

        if not apply_filter:
            raise ValueError(
                "n_low_modes_zero_filt can be used only when apply_filter=True"
            )

        wfs_list_full = [wfs for wfs in self.wfs_list if wfs_type in wfs['name']]
        if active_wfs_mask is not None:
            wfs_list = [wfs for i, wfs in enumerate(wfs_list_full) if active_wfs_mask[i]]
        else:
            wfs_list = wfs_list_full

        has_offline_filter = False
        for i, _ in enumerate(wfs_list):
            if self._has_offline_slopes_filter_config(wfs_type, i + 1):
                has_offline_filter = True
                break

        if not has_offline_filter:
            raise ValueError(
                "n_low_modes_zero_filt is set, but no offline slope filter "
                "(filtmat_tag/filtmat_data) is configured for selected WFSs"
            )

        if verbose:
            print(
                f"Applying low-mode cut due to filtered slopes: drop absolute modes < {n_cut}"
            )

        return n_cut


    @staticmethod
    def _split_mode_columns_by_absolute_index(mode_indices, n_low_modes_cut):
        """Return (keep_cols, drop_cols) using absolute mode indices in mode_indices."""
        keep_cols = []
        drop_cols = []
        col = 0
        for comp_modes in mode_indices:
            for abs_mode in comp_modes:
                if abs_mode < n_low_modes_cut:
                    drop_cols.append(col)
                else:
                    keep_cols.append(col)
                col += 1
        return np.array(keep_cols, dtype=int), np.array(drop_cols, dtype=int)


    @staticmethod
    def _restore_reconstructor_with_zero_rows(rec_reduced, keep_cols, n_full_modes):
        """Expand a reduced reconstructor to full mode size, filling dropped rows with zero."""
        rec_full = np.zeros((n_full_modes, rec_reduced.shape[1]), dtype=rec_reduced.dtype)
        rec_full[keep_cols, :] = rec_reduced
        return rec_full


    def _apply_low_mode_cut_to_mmse_inputs(self, im_full, C_atm_full_inv, mode_indices,
                                           n_low_modes_cut, verbose=False):
        """
        Apply optional low-mode cut to MMSE inputs.

        Returns reduced matrices plus keep/drop column indices so the final
        reconstructor can be expanded back with zero rows for compatibility.
        """
        im_for_mmse = im_full
        C_atm_for_mmse = C_atm_full_inv
        keep_mode_cols = np.arange(im_full.shape[1], dtype=int)
        drop_mode_cols = np.array([], dtype=int)

        if n_low_modes_cut > 0:
            keep_mode_cols, drop_mode_cols = self._split_mode_columns_by_absolute_index(
                mode_indices,
                n_low_modes_cut,
            )
            if keep_mode_cols.size == 0:
                raise ValueError(
                    "Low-mode cut removed all reconstruction modes; reduce "
                    "n_low_modes_zero_filt"
                )

            im_for_mmse = im_full[:, keep_mode_cols]
            C_atm_for_mmse = C_atm_full_inv[np.ix_(keep_mode_cols, keep_mode_cols)]

            if verbose:
                print(
                    f"  Applied low-mode cut before MMSE: kept {keep_mode_cols.size}/"
                    f"{im_full.shape[1]} modes"
                )
                print(f"  (Dropped {drop_mode_cols.size} mode rows to be restored as zero)")
                print()

        return im_for_mmse, C_atm_for_mmse, keep_mode_cols, drop_mode_cols


    def _resolve_component_key(self, component_type, comp_idx):
        """Resolve component key with dm/dm1 fallback."""
        key = f'{component_type}{comp_idx}'
        if key not in self.params:
            if component_type == 'dm' and comp_idx == 1 and 'dm' in self.params:
                return 'dm'
            raise ValueError(f"Component {key} not found in configuration")
        return key


    def _get_component_generated_metadata(self, component_key):
        """Return persisted workflow metadata for a component, if available."""
        component_config = self.params.get(component_key, {})
        metadata = component_config.get('generated_metadata', {})
        return metadata if isinstance(metadata, dict) else {}


    def _count_wfs(self, wfs_type):
        out = self.count_mcao_stars()
        return out.get(f'n_{wfs_type}', 0)


    def _scale_guide_star_height_with_zenith(self, gs_height):
        """Scale finite GS height by airmass derived from zenith angle."""
        if not np.isfinite(gs_height):
            return gs_height

        zenith_angle_deg = self.params.get('main', {}).get('zenithAngleInDeg', 0.0)
        cos_zenith = np.cos(np.deg2rad(float(zenith_angle_deg or 0.0)))
        if cos_zenith <= 0:
            raise ValueError(
                "Invalid zenithAngleInDeg: cos(zenithAngleInDeg) must be > 0"
            )
        return float(gs_height) / cos_zenith


    def _zenith_suffix(self, wfs_type):
        """Return '_za<angle>deg' only for LGS (finite sources) when zenith angle != 0."""
        if wfs_type != 'lgs':
            return ""
        zenith_angle_deg = self.params.get('main', {}).get('zenithAngleInDeg', 0.0)
        if not zenith_angle_deg:
            return ""
        return f"_za{zenith_angle_deg:.1f}deg"


    def count_mcao_stars(self):
        """
        Count the number of LGS, NGS, reference stars, DMs, optimisation optics,
        science stars and layers in the parameter configuration, similar to
        count_mcao_stars of IDL.

            Returns:
        dict: Dictionary with counts.
        """
        def count_keys_with_prefix(params, prefix):
            # Count keys starting with prefix and followed by a number
            return len([k for k in params.keys() if re.match(rf"{prefix}\d+$", k)])

        params = self.params

        out = {}
        out['n_lgs'] = count_keys_with_prefix(params, 'source_lgs')
        out['n_ngs'] = count_keys_with_prefix(params, 'source_ngs')
        out['n_ref'] = count_keys_with_prefix(params, 'source_ref')

        if 'source_opt1' in params:
            out['n_opt'] = count_keys_with_prefix(params, 'source_opt')
            out['n_gs'] = out['n_lgs'] + out['n_ngs'] + out['n_opt']
        else:
            out['n_opt'] = 0
            out['n_gs'] = out['n_lgs'] + out['n_ngs']

        if 'dm1' in params:
            out['n_dm'] = count_keys_with_prefix(params, 'dm')
        else:
            out['n_dm'] = 1

        if 'science_source1' in params:
            out['n_star'] = count_keys_with_prefix(params, 'science_source')
        else:
            out['n_star'] = 0

        if 'layer1' in params:
            out['n_rec_layer'] = count_keys_with_prefix(params, 'layer')
        else:
            out['n_rec_layer'] = 0

        return out

    def get_component_params(self,
                             component_idx,
                             is_layer=False,
                             cut_start_mode=False,
                             n_modes_to_use=None,
                             xp_local=xp,
                             float_dtype_local=float_dtype,
                             use_cache=True):
        """
        Get DM or layer parameters, loading from cache if available.

        Args:
            component_idx (int): Index of the DM or layer to load
            is_layer (bool): Whether to load a layer instead of a DM
            cut_start_mode (bool): Whether to select modes from start_mode to start_mode+n_modes
            n_modes_to_use (int, optional): Number of modes to use starting from start_mode.
                                        If None, uses all available modes after start_mode.
            xp_local: array module to use (numpy or cupy). The 3D array read
                from an influence function file is built directly with it.
            float_dtype_local: data type for arrays (e.g., float_dtype or cpu_float_dtype)
            use_cache (bool): if False, the cache is neither read nor written
                (e.g. for large arrays on GPU that are used only once)

        Returns:
            dict: DM or layer parameters
        """
        component_type = "layer" if is_layer else "dm"

        # Create cache key that includes n_modes_to_use
        cache_key_base = f"{component_type}_{component_idx}"
        if cut_start_mode:
            cache_key = f"{cache_key_base}_cut"
        else:
            cache_key = cache_key_base
        if n_modes_to_use is not None:
            cache_key += f"_{n_modes_to_use}"

        if use_cache and cache_key in self.dm_cache:
            return self.dm_cache[cache_key]

        # Try with index first (dm1, dm2, layer1, layer2...)
        component_key = f"{component_type}{component_idx}"

        if component_key not in self.params:
            if component_type == "dm" and component_idx == 1 and "dm" in self.params:
                component_key = "dm"
            else:
                raise ValueError(f"{component_type.capitalize()} {component_idx} not found")

        component_params = self.params[component_key]

        dm_array, dm_mask = load_influence_functions(
            self.cm, component_params, self.pixel_pupil, verbose=self.verbose,
            full_config=self.params, xp_local=xp_local, float_dtype_local=float_dtype_local
        )

        # *** Select modes from start_mode to start_mode+n_modes ***
        if cut_start_mode or n_modes_to_use is not None:
            if 'start_mode' in component_params:
                start_mode = component_params['start_mode']
            else:
                start_mode = 0
            total_modes = dm_array.shape[2]

            if n_modes_to_use is not None:
                # Use specified number of modes starting from start_mode
                end_mode = start_mode + n_modes_to_use
                if end_mode > total_modes:
                    end_mode = total_modes
                    if self.verbose:
                        print(f"  Warning: Requested {n_modes_to_use} modes from {start_mode},"
                            f" but only {total_modes - start_mode} available")

                dm_array = dm_array[:, :, start_mode:end_mode]

                if self.verbose:
                    print(f"  *** AFTER CUT: dm_array.shape = {dm_array.shape} ***")
                    print(f"  Selected modes [{start_mode}:{end_mode}] "
                        f"({end_mode - start_mode} modes out of {total_modes})")
            else:
                # Use all modes after start_mode (old behavior)
                dm_array = dm_array[:, :, start_mode:]

                if self.verbose:
                    print(f"  Selected modes from {start_mode} onwards "
                        f"({total_modes - start_mode} modes)")

        # Convert to xp with float_dtype
        dm_array = to_xp(xp_local, dm_array, dtype=float_dtype_local)
        dm_mask = to_xp(xp_local, dm_mask, dtype=float_dtype_local)
        # A slice of the mode axis is a view: stored in the cache as it is, it
        # would keep the whole original array in memory. Store a compact copy.
        if not dm_array.flags.c_contiguous:
            dm_array = xp_local.ascontiguousarray(dm_array)

        result = {
            'dm_array': dm_array,
            'dm_mask': dm_mask,
            'dm_height': component_params.get('height', 0.0),
            'dm_rotation': component_params.get('rotation', 0.0),
            'component_key': component_key
        }
        if use_cache:
            self.dm_cache[cache_key] = result

        return result

    def get_wfs_params(self, wfs_type=None, wfs_index=None,
                       xp_local=xp):
        """
        Get WFS parameters for a specific WFS.
        
        Args:
            wfs_type (str, optional): Type of WFS ('sh', 'pyr') or source type ('lgs', 'ngs', 'ref')
            wfs_index (int, optional): Index of the WFS (1-based)
            xp_local: array module to use (numpy or cupy)
            
        Returns:
            dict: WFS parameters
        """
        # Create a cache key
        cache_key = (wfs_type, wfs_index)

        # Check if already loaded in cache
        if cache_key in self.wfs_cache:
            return self.wfs_cache[cache_key]

        # WFS selection logic
        selected_wfs = None
        source_type = None

        if self.verbose:
            print("WFS -- Looking for WFS parameters...")

        # Simple SCAO configuration case
        if self.is_simple_config:
            if self.verbose:
                print("     Simple SCAO configuration detected")
            if len(self.wfs_list) > 0:
                selected_wfs = self.wfs_list[0]
                source_type = 'ngs'  # Default for simple configs
                if self.verbose:
                    print(f"     Using WFS: {selected_wfs['name']} of type {selected_wfs['type']}")
            else:
                raise ValueError("No WFS configuration found in the configuration file.")
        else:
            # Complex MCAO configuration
            if self.verbose:
                print("     Complex MCAO configuration detected")

            # Case 1: wfs_type specifies the sensor type ('sh', 'pyr')
            if wfs_type in ['sh', 'pyr']:
                if self.verbose:
                    print(f"     Looking for WFS of type: {wfs_type}")
                matching_wfs = [wfs for wfs in self.wfs_list if wfs['type'] == wfs_type]

                if wfs_index is not None:
                    # Try to find specific index
                    for wfs in matching_wfs:
                        if wfs['index'] == str(wfs_index):
                            selected_wfs = wfs
                            if self.verbose:
                                print(f"     Found WFS with specified index: {wfs['name']}")
                            break

                # If no specific index found, use the first one
                if selected_wfs is None and matching_wfs:
                    selected_wfs = matching_wfs[0]
                    if self.verbose:
                        print(f"     Using first WFS of type {wfs_type}: {selected_wfs['name']}")

            # Case 2: wfs_type specifies the source type ('lgs', 'ngs', 'ref')
            elif wfs_type in ['lgs', 'ngs', 'ref']:
                source_type = wfs_type
                if self.verbose:
                    print(f"     Looking for WFS associated with {wfs_type} source")

                # Pattern for WFS names corresponding to the source type
                pattern = f"sh_{source_type}"
                matching_wfs = [wfs for wfs in self.wfs_list if pattern in wfs['name']]

                if wfs_index is not None:
                    # Try to find specific index within the source type
                    target_name = f"{pattern}{wfs_index}"
                    for wfs in matching_wfs:
                        if wfs['name'] == target_name:
                            selected_wfs = wfs
                            if self.verbose:
                                print(f"     Found WFS with specified index: {wfs['name']}")
                            break

                # If no specific index found, use the first one
                if selected_wfs is None and matching_wfs:
                    selected_wfs = matching_wfs[0]
                    if self.verbose:
                        print(f"     Using first WFS for {wfs_type}: {selected_wfs['name']}")

            # Case 3: Only wfs_index is specified (no wfs_type)
            elif wfs_index is not None:
                if self.verbose:
                    print(f"     Looking for WFS with index: {wfs_index}")
                for wfs in self.wfs_list:
                    if wfs['index'] == str(wfs_index):
                        selected_wfs = wfs
                        if self.verbose:
                            print(f"     Found WFS with specified index: {wfs['name']}")
                        break

            # Case 4: No specific criteria, use the first available WFS
            if selected_wfs is None and self.wfs_list:
                selected_wfs = self.wfs_list[0]
                if self.verbose:
                    print(f"     Using first available WFS: {selected_wfs['name']}")

        # If no WFS found, raise error
        if selected_wfs is None:
            raise ValueError("No matching WFS configuration found in the configuration file.")

        wfs_key = selected_wfs['name']
        wfs_params = selected_wfs['config']
        wfs_type_detected = selected_wfs['type']

        # Determine source type from WFS name if not already set
        if source_type is None:
            source_type = determine_source_type(wfs_key)

        if self.verbose:
            print(f"     Source type determined: {source_type}")

        # Extract WFS parameters
        wfs_rotation = wfs_params.get('rotation', wfs_params.get('rotAnglePhInDeg', 0.0))
        x_shift = wfs_params.get('xShiftPhInPixel', 0.0)
        y_shift = wfs_params.get('yShiftPhInPixel', 0.0)
        wfs_translation = wfs_params.get('translation', [x_shift, y_shift])
        wfs_magnification = wfs_params.get('magnification', 1.0)
        wfs_anamorphosis_90 = wfs_params.get('anamorph90', 1.0)
        wfs_anamorphosis_45 = wfs_params.get('anamorph45', 1.0)
        wfs_fov_arcsec = wfs_fov_from_config(wfs_params)

        if wfs_type_detected == 'sh':
            # Shack-Hartmann specific parameters
            wfs_nsubaps = wfs_params.get('subap_on_diameter', 0)
        else:
            # Pyramid specific parameters
            wfs_nsubaps = wfs_params.get('pup_diam', 0)

        # SynIM builds slopes as two blocks (all the subapertures of one axis,
        # then all of the other) in the interaction matrices, the noise
        # covariance and the illumination weights: interleaved slopes would
        # be silently in the wrong order
        slopec_key = find_slopec_key(wfs_key, self.params)
        if slopec_key is not None and self.params[slopec_key].get('interleave', False):
            raise NotImplementedError(
                f"{slopec_key}: interleaved slopes (interleave: true) are not"
                f" supported by SynIM, which orders the slopes of {wfs_key} as"
                f" two blocks (one axis, then the other)")

        # Load SubapData for valid subapertures
        idx_valid_sa = find_subapdata(
            self.cm,
            wfs_params,
            wfs_key,
            self.params,
            verbose=self.verbose,
            require_file=self.require_subapdata_file,
        )

        # *** Convert to xp if not None ***
        if idx_valid_sa is not None:
            idx_valid_sa = to_xp(xp_local, idx_valid_sa)

        # Guide star parameters
        # Try to get height from source or use typical GS height
        gs_height = None

        # Check if there's a specific source for this WFS and try to get height
        source_match = re.search(r'(' + source_type + r'\d+)', wfs_key)
        if source_match:
            source_key = f'source_{source_match.group(1)}'
            if source_key in self.params:
                gs_height = self.params[source_key].get('height', None)
        else:
            source_keys = ['source_'+source_type, 'source_wfs', 'on_axis_source']
            for source_key in source_keys:
                if source_key in self.params:
                    gs_height = self.params[source_key].get('height', None)
                    if gs_height is not None:
                        break

        # If still no height, use default
        if gs_height is None and source_type == 'lgs':
            # Default LGS height in meters
            gs_height = 90000.0
        elif gs_height is None:
            # NGS and REF are at infinite distance
            gs_height = float('inf')

        # Get source polar coordinates
        gs_pol_coo = extract_source_coordinates(self.params, wfs_key)

        # Create dictionary with WFS parameters
        wfs_data = {
            'wfs_key': wfs_key,
            'wfs_type': wfs_type_detected,
            'wfs_nsubaps': wfs_nsubaps,
            'wfs_rotation': wfs_rotation,
            'wfs_translation': wfs_translation,
            'wfs_magnification': wfs_magnification,
            'wfs_anamorphosis_90': wfs_anamorphosis_90,
            'wfs_anamorphosis_45': wfs_anamorphosis_45,
            'wfs_fov_arcsec': wfs_fov_arcsec,
            'gs_pol_coo': gs_pol_coo,
            'gs_height': gs_height,
            'idx_valid_sa': idx_valid_sa,
            'source_type': source_type
        }

        # Cache for future use
        self.wfs_cache[cache_key] = wfs_data

        return wfs_data

    def prepare_interaction_matrix_params(self, wfs_type=None, wfs_index=None,
                                        dm_index=None, layer_index=None):
        """
        Prepare parameters for computing an interaction matrix.
        
        Args:
            wfs_type (str, optional): Type of WFS ('sh', 'pyr') or source type ('lgs', 'ngs', 'ref')
            wfs_index (int, optional): Index of the WFS (1-based)
            dm_index (int, optional): Index of the DM (1-based)
            layer_index (int, optional): Index of the Layer (1-based)
            
        Returns:
            dict: Parameters ready to be passed to synim.interaction_matrix
        """
        # Check that only one of dm_index or layer_index is specified
        if dm_index is not None and layer_index is not None:
            raise ValueError("Cannot specify both dm_index and layer_index")

        if dm_index is None and layer_index is None:
            raise ValueError("Must specify either dm_index or layer_index")

        # Get DM or Layer parameters
        if dm_index is not None:
            component_params = self.get_component_params(dm_index,
                                                         xp_local=np,
                                                         float_dtype_local=cpu_float_dtype)
            component_key = component_params['component_key']
        else:
            component_params = self.get_component_params(layer_index, is_layer=True,
                                                         xp_local=np,
                                                         float_dtype_local=cpu_float_dtype)
            component_key = component_params['component_key']

        # Get WFS parameters
        wfs_params = self.get_wfs_params(wfs_type, wfs_index,
                                         xp_local=np)
        gs_height_scaled = self._scale_guide_star_height_with_zenith(
            wfs_params['gs_height']
        )

        # Combine them into a single dictionary with all needed parameters
        params = {
            'pup_diam_m': self.pup_diam_m,
            'pup_mask': self.pup_mask,
            'dm_array': component_params['dm_array'],
            'dm_mask': component_params['dm_mask'],
            'dm_height': component_params['dm_height'],
            'dm_rotation': component_params['dm_rotation'],
            'wfs_key': wfs_params['wfs_key'],
            'wfs_type': wfs_params['wfs_type'],
            'wfs_nsubaps': wfs_params['wfs_nsubaps'],
            'wfs_rotation': wfs_params['wfs_rotation'],
            'wfs_translation': wfs_params['wfs_translation'],
            'wfs_magnification': wfs_params['wfs_magnification'],
            'wfs_fov_arcsec': wfs_params['wfs_fov_arcsec'],
            'gs_pol_coo': wfs_params['gs_pol_coo'],
            'gs_height': gs_height_scaled,
            'idx_valid_sa': wfs_params['idx_valid_sa'],
            'dm_key': component_key if dm_index is not None else None,
            'layer_key': component_key if layer_index is not None else None,
            'component_key': component_key,
            'source_type': wfs_params['source_type']
        }

        return params

    def compute_interaction_matrix(self, wfs_type=None, wfs_index=None, dm_index=None,
                                   layer_index=None, slope_method='derivatives',
                                   verbose=None, display=False):
        """
        Compute an interaction matrix for a specific WFS-DM/Layer combination.

        Args:
            wfs_type (str, optional): Type of WFS ('sh', 'pyr') or source type ('lgs', 'ngs', 'ref')
            wfs_index (int, optional): Index of the WFS (1-based)
            dm_index (int, optional): Index of the DM (1-based)
            layer_index (int, optional): Index of the Layer (1-based)
            slope_method (str): Method for slope calculation ('derivatives', 'telsum')
            verbose (bool, optional): Override the class's verbose setting
            display (bool): Whether to display plots

        Returns:
            numpy.ndarray: Computed interaction matrix
        """
        # Check that only one of dm_index or layer_index is specified
        if dm_index is not None and layer_index is not None:
            raise ValueError("Cannot specify both dm_index and layer_index")

        if dm_index is None and layer_index is None:
            raise ValueError("Must specify either dm_index or layer_index")

        # Use class verbose setting if not overridden
        verbose_flag = self.verbose if verbose is None else verbose

        # Prepare parameters
        params = self.prepare_interaction_matrix_params(wfs_type, wfs_index, dm_index, layer_index)

        component_name = params['dm_key'] if dm_index is not None else params['layer_key']

        if verbose_flag:
            print("Computing interaction matrix with parameters:")
            print(f"      WFS: {params['wfs_key']}, Component: {component_name}")
            print(f"      WFS type: {params['wfs_type']}, nsubaps: {params['wfs_nsubaps']}")
            print(f"      Guide star: {params['gs_pol_coo']} at height {params['gs_height']} m")

        # Calculate the interaction matrix
        im = synim.interaction_matrix(
            pup_diam_m=params['pup_diam_m'],
            pup_mask=to_xp(xp, params['pup_mask'], dtype=float_dtype),
            dm_array=to_xp(xp, params['dm_array'], dtype=float_dtype),
            dm_mask=to_xp(xp, params['dm_mask'], dtype=float_dtype),
            dm_height=params['dm_height'],
            gs_pol_coo=params['gs_pol_coo'],
            gs_height=params['gs_height'],
            slope_method=slope_method,
            dm_rotation=params['dm_rotation'],
            wfs_nsubaps=params['wfs_nsubaps'],
            wfs_rotation=params['wfs_rotation'],
            wfs_translation=params['wfs_translation'],
            wfs_mag_global=params['wfs_magnification'],
            wfs_fov_arcsec=params['wfs_fov_arcsec'],
            idx_valid_sa=to_xp(xp, params['idx_valid_sa'], dtype=int_dtype),
            verbose=verbose_flag,
            display=display
        )

        # *** Convert to CPU for saving ***
        im = cpuArray(im)

        return im

    def compute_interaction_matrices(self, output_im_dir, output_rec_dir,
                                     wfs_type=None, component_type=None,
                                     slope_method='derivatives',
                                     overwrite=False, verbose=None,
                                     display=False, in_memory=False):
        """
        Compute and save interaction matrices for all combinations of WFSs and DMs/Layers.
        Uses multi-WFS optimization when possible.
        
        Args:
            output_im_dir (str): Output directory for saved matrices
            output_rec_dir (str): Output directory for reconstruction matrices
            wfs_type (str, optional): Type of WFS ('ngs', 'lgs', 'ref') to use
            component_type (str, optional): Type of component ('dm' or 'layer'). If None, compute for all.
            slope_method (str): Method for slope calculation ('derivatives', 'telsum')
            overwrite (bool, optional): Whether to overwrite existing files
            verbose (bool, optional): Override the class's verbose setting
            display (bool, optional): Whether to display plots
            in_memory (bool, optional): If True, nothing is read from or written
                to disk: all the interaction matrices are computed and returned
                as arrays (on the compute device), keyed by the filename they
                would have on disk, for assemble_interaction_matrices(im_arrays=...).
                output_im_dir and output_rec_dir are not used.
            
        Returns:
            dict: Dictionary mapping WFS-Component pairs to saved interaction matrix
                paths, or, with in_memory, interaction matrix filenames to arrays
        """
        saved_matrices = {}
        if not in_memory:
            os.makedirs(output_im_dir, exist_ok=True)
            os.makedirs(output_rec_dir, exist_ok=True)

        verbose_flag = self.verbose if verbose is None else verbose

        self._monitor.start_section("compute_interaction_matrices")

        # Filter WFS list by type if specified
        if wfs_type is not None:
            filtered_wfs_list = [wfs for wfs in self.wfs_list if wfs_type in wfs['name']]
        else:
            filtered_wfs_list = self.wfs_list

        # Combine DM and layer in a single components list
        components = []

        # Add DMs if requested (or if component_type is None)
        if component_type is None or component_type == 'dm':
            for dm in self.dm_list:
                components.append({
                    'type': 'dm',
                    'index': int(dm['index']),
                    'name': dm['name']
                })

        # Add layers if requested (or if component_type is None)
        if component_type is None or component_type == 'layer':
            for layer in extract_layer_list(self.params):
                components.append({
                    'type': 'layer',
                    'index': int(layer['index']),
                    'name': layer['name']
                })

        if verbose_flag:
            print(f"Computing interaction matrices for {len(filtered_wfs_list)} WFS(s) "
                f"and {len(components)} component(s)")
            for wfs in filtered_wfs_list:
                print(f"  WFS: {wfs['name']} (type: {wfs['type']}, index: {wfs['index']})")
            for comp in components:
                print(f"  {comp['type'].upper()}: {comp['name']} (index: {comp['index']})")

        # ==================== PROCESS EACH COMPONENT ====================
        for component in components:
            comp_idx = component['index']
            comp_name = component['name']
            comp_type = component['type']

            if verbose_flag:
                print(f"\n{'='*60}")
                print(f"Loading {comp_type.upper()} {comp_name} (index {comp_idx})")
                print(f"{'='*60}")

            # Load component parameters once. On GPU the 3D array is built
            # directly on the device (the 2D influence functions are already
            # there when SPECULA uses the same GPU, otherwise only the compact
            # 2D array is transferred) and it is not cached: each component
            # is used only once here, and the GPU arrays of all the components
            # would not fit in memory.
            on_gpu = xp is not np
            component_params = self.get_component_params(
                comp_idx,
                is_layer=(comp_type == 'layer'),
                cut_start_mode=False,
                xp_local=xp if on_gpu else np,
                float_dtype_local=float_dtype if on_gpu else cpu_float_dtype,
                use_cache=not on_gpu
            )
            # The temporary arrays of the loading (2D influence functions, M2C
            # product) have other sizes than those of the IM computation
            _release_gpu_memory()

            if verbose_flag:
                print(f"  Component array shape: {component_params['dm_array'].shape}")
                print(f"  Component height: {component_params['dm_height']}")
                print(f"  Component rotation: {component_params['dm_rotation']}")

            # ========== BUILD WFS CONFIGURATIONS FOR MULTI-WFS ==========
            wfs_configs = []
            wfs_to_compute = []  # Track which WFS need computation

            for wfs in filtered_wfs_list:
                wfs_idx = int(wfs['index'])
                wfs_name = wfs['name']
                source_type = determine_source_type(wfs_name)

                # Generate filename
                im_filename = generate_im_filename(
                    self.params,
                    wfs_type=source_type,
                    wfs_index=wfs_idx,
                    dm_index=comp_idx if comp_type == 'dm' else None,
                    layer_index=comp_idx if comp_type == 'layer' else None,
                    slope_method=slope_method,
                )

                im_path = None if in_memory else os.path.join(output_im_dir, im_filename)

                # Check if file exists
                if not in_memory and os.path.exists(im_path) and not overwrite:
                    if verbose_flag:
                        print(f"  File already exists: {im_filename}")
                    saved_matrices[f"{wfs_name}_{comp_name}"] = im_path
                    continue
                else:
                    if verbose_flag and not in_memory:
                        if os.path.exists(im_path):
                            print(f"  Overwriting existing file: {im_filename}")
                        else:
                            print(f"  Will compute and save: {im_filename}")

                # Get WFS parameters
                wfs_params = self.get_wfs_params(source_type, wfs_idx,
                                                 xp_local=np)
                gs_height_scaled = self._scale_guide_star_height_with_zenith(
                    wfs_params['gs_height']
                )

                # Add to configurations for multi-WFS computation
                wfs_configs.append({
                    'nsubaps': wfs_params['wfs_nsubaps'],
                    'rotation': wfs_params['wfs_rotation'],
                    'translation': wfs_params['wfs_translation'],
                    'magnification': wfs_params['wfs_magnification'],
                    'fov_arcsec': wfs_params['wfs_fov_arcsec'],
                    'idx_valid_sa': wfs_params['idx_valid_sa'],
                    'gs_pol_coo': wfs_params['gs_pol_coo'],
                    'gs_height': gs_height_scaled,
                    'name': wfs_name
                })

                wfs_to_compute.append({
                    'name': wfs_name,
                    'index': wfs_idx,
                    'source_type': source_type,
                    'filename': im_filename,
                    'path': im_path,
                    'params': wfs_params
                })

            # ========== COMPUTE INTERACTION MATRICES ==========
            if len(wfs_configs) > 0:
                if verbose_flag:
                    print(f"\n  Computing {len(wfs_configs)} interaction"
                          f" matrices using multi-WFS...")

                # Use multi-WFS computation
                im_dict, derivatives_info = synim.interaction_matrices_multi_wfs(
                    pup_diam_m=self.pup_diam_m,
                    pup_mask=to_xp(xp, self.pup_mask, dtype=float_dtype),
                    dm_array=to_xp(xp, component_params['dm_array'], dtype=float_dtype),
                    dm_mask=to_xp(xp, component_params['dm_mask'], dtype=float_dtype),
                    dm_height=component_params['dm_height'],
                    dm_rotation=component_params['dm_rotation'],
                    wfs_configs=wfs_configs,
                    verbose=verbose_flag,
                    slope_method=slope_method,
                    specula_convention=True,
                    im_on_cpu=not in_memory,
                    minimize_memory=True
                )

                if verbose_flag:
                    print(f"  Used {derivatives_info['workflow'].upper()} workflow")

                # Save each computed interaction matrix
                for wfs_info in wfs_to_compute:
                    wfs_name = wfs_info['name']
                    im = im_dict[wfs_name]

                    if in_memory:
                        # Kept on the compute device, keyed by its filename
                        saved_matrices[wfs_info['filename']] = im
                        continue

                    # *** Convert to CPU for transpose and saving ***
                    im = cpuArray(im)

                    if verbose_flag:
                        print(f"  Saving {wfs_name}: {wfs_info['filename']}")
                        print(f"    IM shape: {im.shape}")

                    # Display if requested
                    if display:
                        plt.figure(figsize=(10, 8))
                        plt.imshow(im, cmap='viridis')
                        plt.colorbar()
                        plt.title(f"IM: {wfs_name} - {comp_name}")
                        plt.tight_layout()
                        plt.show()

                    # Save interaction matrix
                    config_name = (os.path.basename(self.params_file).split('.')[0]
                                if isinstance(self.params_file, str) else "config")
                    pupdata_tag = f"{config_name}_{wfs_info['params']['wfs_type']}"
                    pupdata_tag += f"_{wfs_info['params']['wfs_nsubaps']}"

                    intmat_obj = Intmat(
                        im,
                        pupdata_tag=pupdata_tag,
                        norm_factor=1.0
                    )
                    intmat_obj.save(wfs_info['path'])

                    saved_matrices[f"{wfs_name}_{comp_name}"] = wfs_info['path']

            # Release this component (on GPU it is not cached) before loading the next one
            del component_params
            _release_gpu_memory()

        if verbose_flag:
            print(f"\n{'='*60}")
            print(f"Completed: {len(saved_matrices)} interaction matrices computed/loaded")
            print(f"{'='*60}\n")

        self._monitor.end_section()
        return saved_matrices


    def assemble_interaction_matrices(self, wfs_type='ngs', output_im_dir=None,
                                    component_type='dm', save=False,
                                    apply_filter=True, active_wfs_mask=None,
                                    slope_method='derivatives', im_arrays=None,
                                    to_host=True):
        """
        Assemble interaction matrices for a specific type of WFS into
        a single full interaction matrix.

        NOTE: This method applies filtering AFTER loading from disk,
        ensuring consistent treatment of both computed and pre-existing matrices.

        Args:
            wfs_type (str): The type of WFS to assemble matrices for ('ngs', 'lgs', 'ref')
            output_im_dir (str, optional): Directory where IM files are stored
            component_type (str): Type of component to assemble ('dm' or 'layer')
            save (bool): Whether to save the assembled matrix to disk
            active_wfs_mask (list of bool, optional): Mask to select active WFSs for assembly.
                If None, all WFSs of the specified type are included.
            apply_filter (bool): Whether to apply filtmat_tag filtering if present
            im_arrays (dict, optional): Interaction matrices in memory, keyed by
                filename, as returned by compute_interaction_matrices(in_memory=True):
                used instead of the files in output_im_dir
            to_host (bool, optional): If True (default), the assembled matrix is a
                numpy array; if False it stays on the compute device (xp array)

        Returns:
            tuple: (im_full, n_slopes_per_wfs, mode_indices, component_indices) -
                Assembled matrix and associated parameters
        """
        self._monitor.start_section("assemble_interaction_matrices")

        # Set up output directory
        if output_im_dir is None and im_arrays is None:
            raise ValueError("output_im_dir must be specified.")

        # Validate component_type
        if component_type not in ['dm', 'layer']:
            raise ValueError("component_type must be either 'dm' or 'layer'")

        # Count WFSs of the specified type in the configuration
        wfs_list_full = [wfs for wfs in self.wfs_list if wfs_type in wfs['name']]
        if active_wfs_mask is not None:
            wfs_list = [wfs for i, wfs in enumerate(wfs_list_full) if active_wfs_mask[i]]
        else:
            wfs_list = wfs_list_full

        n_wfs = len(wfs_list)

        if self.verbose:
            print(f"Found {n_wfs} {wfs_type.upper()} WFSs")

        # Get the number of slopes per WFS (from idx_valid_sa)
        n_tot_slopes = 0
        n_slopes_list = []
        for wfs in wfs_list:
            wfs_params = self.get_wfs_params(wfs_type, int(wfs['index']),
                                             xp_local=np)
            if wfs_params['idx_valid_sa'] is not None:
                # Each valid subaperture produces X and Y slopes
                n_slopes_this_wfs = len(wfs_params['idx_valid_sa']) * 2
            else:
                print(f"Warning: idx_valid_sa is None for WFS {wfs['name']},"
                      f" setting n_slopes to 0")
                n_slopes_this_wfs = 0
            n_slopes_list.append(n_slopes_this_wfs)
            n_tot_slopes += n_slopes_this_wfs

        n_slopes_per_wfs = n_tot_slopes // n_wfs

        if self.verbose:
            print(f"Each WFS has {n_slopes_per_wfs} slopes")

        # Get component list based on type
        if component_type == 'dm':
            component_list = self.dm_list
        else:
            component_list = extract_layer_list(self.params)

        # Component indices and start modes based on config
        component_indices = []
        component_start_modes = []
        mode_indices = []
        total_modes = 0

        # Check for reconstruction section based on WFS type ***
        use_reconstruction_modes = False
        reconstruction_n_modes = []

        if wfs_type in ['ngs', 'ref']:
            # Try to get modes from reconstruction section
            if wfs_type == 'ngs':
                if component_type == 'dm':
                    reconstruction_n_modes = self.ngs_n_modes_dm
                else:  # layer
                    reconstruction_n_modes = self.ngs_n_modes_layer
            else:  # ref
                if component_type == 'dm':
                    reconstruction_n_modes = self.ref_n_modes_dm
                else:  # layer
                    reconstruction_n_modes = self.ref_n_modes_layer

            if reconstruction_n_modes:
                use_reconstruction_modes = True
                if self.verbose:
                    print(f"Using {wfs_type.upper()} mode configuration"
                          f" from reconstruction section")
                    print(f"  {component_type.upper()} modes: {reconstruction_n_modes}")

        # Check if modal_combination exists for this WFS type and component type
        modal_key = f'modes_{wfs_type}_{component_type}'
        has_modal_combination = ('modal_combination' in self.params and
                                modal_key in self.params['modal_combination'])

        if use_reconstruction_modes:
            # Use reconstruction section for NGS/REF
            for i, n_modes in enumerate(reconstruction_n_modes):
                # *** SKIP components with 0 modes ***
                if n_modes == 0:
                    if self.verbose:
                        print(f"  Skipping component {i+1}: 0 modes requested")
                    continue

                if i < len(component_list):
                    comp = component_list[i]
                    comp_idx = int(comp['index'])

                    comp_config = self.params[comp['name']]
                    start_mode = comp_config.get('start_mode', 0)
                    component_start_modes.append(start_mode)
                    component_indices.append(comp_idx)

                    # Modes from start_mode to n_modes
                    modes = list(range(start_mode, start_mode + n_modes))
                    mode_indices.append(modes)
                    total_modes += len(modes)

                    if self.verbose:
                        print(f"  Component {comp_idx}: {n_modes} modes from {start_mode}")

        elif has_modal_combination:
            if self.verbose:
                print(f"Using modal_combination for {component_type}s")

            modes_config = self.params['modal_combination'][modal_key]
            for i, n_modes in enumerate(modes_config):
                # *** SKIP components with 0 modes ***
                if n_modes == 0:
                    if self.verbose:
                        print(f"  Skipping component {i+1}: 0 modes in modal_combination")
                    continue

                if n_modes > 0:
                    # Check for start_mode in component config
                    comp_key = f'{component_type}{i+1}'
                    if comp_key in self.params and 'start_mode' in self.params[comp_key]:
                        comp_start_mode = self.params[comp_key]['start_mode']
                    else:
                        comp_start_mode = 0

                    n_modes_effective = n_modes - comp_start_mode
                    component_start_modes.append(comp_start_mode)
                    component_indices.append(i + 1)
                    mode_indices.append(
                        list(range(comp_start_mode, comp_start_mode + n_modes_effective))
                    )
                    total_modes += n_modes_effective
        else:
            # Default: use all components with all modes
            if self.verbose:
                print(f"No modal_combination found, using all {component_type}s with all modes")

            for comp in component_list:
                comp_idx = int(comp['index'])
                comp_key = self._resolve_component_key(component_type, comp_idx)

                comp_config = self.params[comp_key]

                # Get total modes from config
                n_modes = comp_config.get('nmodes', None)
                if n_modes is None:
                    raise ValueError(f"nmodes not specified for {comp_key}")

                # Check for start_mode
                if 'start_mode' in comp_config:
                    comp_start_mode = comp_config['start_mode']
                else:
                    comp_start_mode = 0

                n_modes_effective = n_modes - comp_start_mode

                component_start_modes.append(comp_start_mode)
                component_indices.append(comp_idx)
                mode_indices.append(
                    list(range(comp_start_mode, comp_start_mode + n_modes_effective))
                )
                total_modes += n_modes_effective

        n_tot_modes = total_modes  # Total number of modes

        if self.verbose:
            print(f"Total modes: {n_tot_modes}, Total slopes: {n_tot_slopes}")
            print(f"{component_type.upper()} indices for {wfs_type}: {component_indices}")
            print(f"{component_type.upper()} start modes: {component_start_modes}")

        # *** DETERMINE DTYPE FROM FIRST IM ***
        # Load first IM to get dtype
        first_wfs_idx = int(wfs_list[0]['index'])
        first_comp_idx = component_indices[0]
        first_im_filename = generate_im_filename(
            self.params,
            wfs_type=wfs_type,
            wfs_index=first_wfs_idx,
            dm_index=first_comp_idx if component_type == 'dm' else None,
            layer_index=first_comp_idx if component_type == 'layer' else None,
            slope_method=slope_method,
        )
        if im_arrays is not None:
            im_dtype = _im_from_arrays(im_arrays, first_im_filename).dtype
        else:
            first_im_path = os.path.join(output_im_dir, first_im_filename)
            first_intmat_obj = Intmat.restore(first_im_path)
            im_dtype = first_intmat_obj.intmat.dtype

        # Create the full interaction matrix
        im_full = (np if to_host else xp).zeros((n_tot_slopes, n_tot_modes), dtype=im_dtype)

        # ==================== ASSEMBLE MATRICES ====================
        # Load and assemble the interaction matrices
        for ii, wfs in enumerate(wfs_list):
            wfs_idx = int(wfs['index'])
            for jj, comp_ind in enumerate(component_indices):
                # Get the appropriate mode indices for this component
                mode_idx = mode_indices[jj] # absolute mode indices
                comp_start_mode = component_start_modes[jj]  # start_mode offset

                # Generate and load the interaction matrix file
                im_filename = generate_im_filename(
                    self.params,
                    wfs_type=wfs_type,
                    wfs_index=wfs_idx,
                    dm_index=comp_ind if component_type == 'dm' else None,
                    layer_index=comp_ind if component_type == 'layer' else None,
                    slope_method=slope_method,
                )
                if self.verbose:
                    print(f"--> Indices: WFS {ii+1}, Component {comp_ind}")
                    print(f"--> Loading IM: {im_filename}")

                # Load the interaction matrix (from memory, or from its file)
                if im_arrays is not None:
                    im = _im_from_arrays(im_arrays, im_filename)
                else:
                    im_path = os.path.join(output_im_dir, im_filename)
                    im = Intmat.restore(im_path).intmat

                if self.verbose:
                    print(f"    IM shape: {im.shape}")

                # Filter and select the modes on the compute device (SPECULA may
                # already have restored the IM there, in-memory IMs are already
                # there): only the final block is copied to the host
                im = to_xp(xp, im)

                # *** APPLY FILTER HERE (after loading) ***
                if apply_filter:
                    im = self._apply_slopes_filter(
                        im,
                        wfs_type,
                        wfs_idx,
                        verbose=self.verbose
                    )

                # Convert absolute mode indices to relative
                n_modes_available = im.shape[1]

                # mode_idx contains absolute indices [start_mode, start_mode+1, ...]
                # IM contains all modes [0, 1, 2, ...]
                # We need to extract [start_mode:start_mode+n_eff] from IM

                # Calculate relative mode indices (which start from 0)
                relative_mode_idx = [mi for mi in mode_idx if mi < n_modes_available]

                if len(relative_mode_idx) == 0:
                    if self.verbose:
                        print(f"    Warning: No valid modes for WFS {ii+1}, Component {comp_ind}")
                    continue

                # Calculate starting column in full IM (absolute indices)
                # but extract from im using relative indices
                start_col_in_full = sum(len(mode_indices[k]) for k in range(jj))
                n_modes_this_comp = len(relative_mode_idx)

                # Fill the appropriate section of the full interaction matrix
                if ii == 0:
                    idx_start = 0
                else:
                    idx_start = sum(n_slopes_list[:ii])

                # A contiguous range of modes (the usual case) is a slice, not a
                # gather of columns
                if relative_mode_idx == list(range(relative_mode_idx[0],
                                                   relative_mode_idx[-1] + 1)):
                    mode_sel = slice(relative_mode_idx[0], relative_mode_idx[-1] + 1)
                else:
                    mode_sel = relative_mode_idx

                try:
                    im_full[idx_start:idx_start+n_slopes_list[ii],
                        start_col_in_full:start_col_in_full+n_modes_this_comp] = \
                        (cpuArray(im[:, mode_sel]) if to_host else im[:, mode_sel])
                except Exception as e:
                    print(f"Error assembling IM for WFS {ii+1}, Component {comp_ind}: {e}")
                    print(f"  IM shape: {im.shape}")
                    print(f"  relative_mode_idx: {relative_mode_idx}")
                    print(f"  Filling im_full[{idx_start}:{idx_start+n_slopes_list[ii]}, "
                        f"{start_col_in_full}:{start_col_in_full+n_modes_this_comp}]")
                    raise

        # Display summary
        if self.verbose:
            print(f"\nAssembled interaction matrix shape: {im_full.shape}")

        # Save the full interaction matrix if requested
        if save:
            filter_suffix = "_filtered" if apply_filter else ""
            zenith_suffix = self._zenith_suffix(wfs_type)
            output_filename = f"im_full_{wfs_type}_{component_type}{zenith_suffix}{filter_suffix}.npy"
            np.save(os.path.join(output_im_dir, output_filename), cpuArray(im_full))
            if self.verbose:
                print(f"Saved full interaction matrix to {output_filename}")

        self._monitor.end_section()
        return im_full, n_slopes_per_wfs, mode_indices, component_indices


    def _apply_slopes_filter(self, im, wfs_type, wfs_index, verbose=False):
        """
        Apply slopes filtering to interaction matrix if filtmat_tag is present.
        
        Implements the offline TT filtering as in IDL:
        1. Load filtmat with shape (n_modes, n_slopes, 2)
        2. filt_int_mat = filtmat[:,:,0].T
        3. filt_rec_mat = filtmat[:,:,1]
        4. m = im @ filt_rec_mat
        5. im0 = m @ filt_int_mat
        6. im_filtered = im - im0
        
        Args:
            im (np.ndarray): Interaction matrix (n_slopes, n_modes)
            wfs_type (str): WFS type ('lgs', 'ngs', 'ref')
            wfs_index (int): WFS index (1-based)
            verbose (bool): Whether to print information
            
        Returns:
            np.ndarray: Filtered interaction matrix
        """
        # Determine slopec key
        if wfs_type == 'lgs':
            slopec_key = f'slopec_lgs{wfs_index}'
            if slopec_key not in self.params:
                  slopec_key = f'slopec{wfs_index}'
        elif wfs_type == 'ngs':
            slopec_key = f'slopec_ngs{wfs_index}'
        elif wfs_type == 'ref':
            slopec_key = f'slopec_ref{wfs_index}'
        else:
            if verbose:
                print(f"  Unknown WFS type: {wfs_type}, cannot apply filter.")
            return im  # No filtering

        # Check if filtmat_tag exists
        if slopec_key not in self.params:
            raise ValueError(f"No slopec parameters found for {wfs_type} WFS {wfs_index}")

        slopec_params = self.params[slopec_key]

        if 'filtmat_tag' not in slopec_params:
            if 'filtmat_data' not in slopec_params:
                if verbose:
                    print(f"  No filtmat_tag or filtmat_data in slopec parameters for key:"
                          f" {slopec_key}")
                return im
            else:
                filtmat_key = 'filtmat_data'
        else:
            filtmat_key = 'filtmat_tag'

        # Check if filtName is present (inline filtering, already applied)
        if 'filtName' in slopec_params:
            if verbose:
                print(f"  Filter already applied inline (filtName present)")
            return im

        filtmat_tag = slopec_params[filtmat_key]

        if verbose:
            print(f"  Applying offline slopes filter: {filtmat_tag}")

        # Load filter matrix from CalibManager
        # if filtmat directory exists, use it, otherwise use default data directory
        filtmat_dir = os.path.join(self.cm.root_dir, 'filtmat')
        if os.path.exists(filtmat_dir):
            filtmat_path = os.path.join(filtmat_dir, f'{filtmat_tag}.fits')
        else:
            filtmat_path = os.path.join(self.cm.root_dir, 'data', f'{filtmat_tag}.fits')

        if not os.path.exists(filtmat_path):
            if verbose:
                print(f"    Warning: Filter file not found: {filtmat_path}")
            return im

        # The filter matrices are read once per file and kept, with the dtype
        # of the file (native byte order), on the array module of the IM
        array_module = np if isinstance(im, np.ndarray) else xp
        cache = self._filtmat_cache
        cache_key = (filtmat_path, array_module.__name__)
        if cache_key not in cache:
            with fits.open(filtmat_path) as hdul:
                filtmat = hdul[0].data  # Shape: (2, n_slopes, n_modes)
            cache[cache_key] = array_module.asarray(filtmat.astype(filtmat.dtype.newbyteorder('=')))
        filtmat = cache[cache_key]

        debug_verbose = False
        if debug_verbose:
            print(f"    Loaded filtmat shape: {filtmat.shape}")

        # Extract filter components
        # IDL convention: filtmat[*,*,0] is intmat, filtmat[*,*,1] is recmat
        filt_int_mat = filtmat[0, :, :]  # (n_slopes, n_modes)
        filt_rec_mat = filtmat[1, :, :].T  # (n_modes, n_slopes)

        if debug_verbose:
            print(f"    filt_int_mat shape: {filt_int_mat.shape}")
            print(f"    filt_rec_mat shape: {filt_rec_mat.shape}")
            print(f"    IM shape before filtering: {im.shape}")


        m = filt_rec_mat @ im  # (n_filter_modes, n_dm_modes)
        im0 = filt_int_mat @ m   # (n_slopes, n_dm_modes)
        im_filtered = im - im0

        if debug_verbose:
            print(f"    IM shape after filtering: {im_filtered.shape}")
            rms_before = np.sqrt(np.mean(im**2))
            rms_after = np.sqrt(np.mean(im_filtered**2))
            print(f"    RMS before: {rms_before:.4e}, after: {rms_after:.4e}")
            print(f"    Filtered power: {100*(1-rms_after/rms_before):.2f}%")

        return im_filtered


    def _load_base_inv_array(self, verbose):
        """Extract base_inv_array loading logic."""

        # Build (ifunc_tag, m2c_tag) from various config sources
        inv_params = None

        if self.projection_params and 'ifunc_inverse_tag' in self.projection_params:
            inv_params = {'ifunc_tag': self.projection_params['ifunc_inverse_tag']}
        elif 'modal_analysis' in self.params:
            inv_params = self.params['modal_analysis']
        else:
            # Try modalrec1 then modalrec
            for rec_key in ('modalrec1', 'modalrec'):
                rec = self.params.get(rec_key, {})
                if 'tag_ifunc4proj' in rec:
                    inv_params = {
                        'ifunc_tag': f"{rec['tag_ifunc4proj']}_inv",
                        **({'m2c_tag': rec['tag_m2c4proj']} if 'tag_m2c4proj' in rec else {})
                    }
                    if verbose:
                        print(f"Loading from {rec_key}.tag_ifunc4proj")
                    break

        if inv_params is None:
            raise ValueError("No valid base_inv_array found in configuration")

        # projection_params is None without a 'projection' section (fallback paths above)
        nmodes = self.projection_params['nmodes'] if self.projection_params else None
        if nmodes is not None:
            # new dict: do not modify self.params['modal_analysis']
            inv_params = {**inv_params, 'nmodes': nmodes}

        base_inv_array, base_mask = load_influence_functions(
            self.cm, inv_params, self.pixel_pupil,
            verbose=verbose, is_inverse_basis=True, full_config=self.params
        )
        # A 2D basis (n_modes, n_valid_pixels) is mapped onto the pupil mask pixels
        # in order: a basis built on another pupil with the same number of valid
        # pixels would pass silently. A 3D basis (e.g. generated Zernike) is
        # defined on the full frame and is not concerned.
        if base_inv_array.ndim == 2:
            check_base_mask_matches_pupil(base_mask, self.pup_mask)

        return to_xp(xp, base_inv_array, dtype=float_dtype)


    def _save_projection_matrix(self, pm, source_info, comp_name, saved_matrices, verbose):
        """Save projection matrix helper."""
        if verbose:
            print(f"    Saving {source_info['name']}: {source_info['filename']}")
            print(f"    PM shape: {pm.shape}")

        plot_debug = False
        if plot_debug:
            plt.figure(figsize=(10, 8))
            plt.imshow(cpuArray(pm), cmap='viridis')
            plt.colorbar()
            plt.title(f"PM: {source_info['name']} - {comp_name}")
            plt.tight_layout()
            plt.show()

        config_name = (os.path.basename(self.params_file).split('.')[0]
                    if isinstance(self.params_file, str) else "config")
        pupdata_tag = f"{config_name}_opt{source_info['index']}"

        pm_obj = Intmat(pm, pupdata_tag=pupdata_tag, norm_factor=1.0,
                        target_device_idx=None, precision=None)
        pm_obj.save(source_info['path'])
        saved_matrices[f"{source_info['name']}_{comp_name}"] = source_info['path']


    def compute_projection_matrices(self, output_dir=None, overwrite=False,
                                    verbose=None):
        """
        Compute and save projection matrices for all combinations of optical sources and DMs/layers.
        Uses multi-base optimization when possible.
        
        Args:
            output_dir (str, optional): Output directory for saved matrices
            overwrite (bool, optional): Whether to overwrite existing files
            verbose (bool, optional): Override the class's verbose setting

        Returns:
            dict: Dictionary mapping Source-Component pairs to saved projection matrix paths
        """
        saved_matrices = {}

        # Set up directories
        if output_dir is None:
            raise ValueError("output_dir must be specified.")

        os.makedirs(output_dir, exist_ok=True)

        # Use verbose flag from instance if not overridden
        verbose_flag = self.verbose if verbose is None else verbose

        self._monitor.start_section("compute_projection_matrices")

        # ==================== GET COMPONENTS ====================
        components = []
        for dm in self.dm_list:
            components.append({'type': 'dm',
                               'index': int(dm['index']),
                               'name': dm['name']})
        for layer in extract_layer_list(self.params):
            components.append({'type': 'layer',
                               'index': int(layer['index']),
                               'name': layer['name']})

        # ==================== GET OPTICAL SOURCES ====================
        opt_sources = extract_opt_list(self.params)

        if verbose_flag:
            print(f"Computing PMs for {len(opt_sources)} sources x {len(components)} components")

        # ==================== CHECK WHICH FILES NEED COMPUTATION ====================
        # First pass: check which files exist to avoid loading base unnecessarily
        all_files_exist = True
        sources_needing_computation = []

        for component in components:
            comp_idx = component['index']
            comp_type = component['type']

            for source in opt_sources:
                source_idx = source['index']

                pm_filename = generate_pm_filename(
                    self.params, opt_index=source_idx,
                    dm_index=comp_idx if comp_type == 'dm' else None,
                    layer_index=comp_idx if comp_type == 'layer' else None
                )
                pm_path = os.path.join(output_dir, pm_filename)

                if not os.path.exists(pm_path) or overwrite:
                    all_files_exist = False
                    sources_needing_computation.append({
                        'component': component,
                        'source': source
                    })

                    if verbose_flag:
                        status = "will overwrite" if os.path.exists(pm_path) else "missing"
                        print(f"  {pm_filename}: {status}")
                else:
                    # File exists and not overwriting - add to saved_matrices
                    saved_matrices[f"{source['name']}_{component['name']}"] = pm_path

        # ==================== EARLY EXIT IF ALL FILES EXIST ====================
        if all_files_exist and not overwrite:
            if verbose_flag:
                print(f"\nAll {len(saved_matrices)} projection matrices already exist")
                print(f"  Set overwrite=True to recompute")
            self._monitor.end_section()
            return saved_matrices

        # ==================== LOAD BASE (ONLY IF NEEDED) ====================
        if verbose_flag:
            print(f"\n  Loading base inverse array (needed for"
                  f" {len(sources_needing_computation)} computations)...")

        base_inv_array = self._load_base_inv_array(verbose_flag)

        # ==================== PROCESS EACH COMPONENT ====================
        for component in components:
            comp_idx = component['index']
            comp_name = component['name']
            comp_type = component['type']

            if verbose_flag:
                print(f"\n{'='*60}")
                print(f"Processing {comp_type.upper()} {comp_name} (index {comp_idx})")
                print(f"{'='*60}")

            # Load component ONCE
            component_params = self.get_component_params(
                comp_idx, is_layer=(comp_type == 'layer'), cut_start_mode=True,
                xp_local=np, float_dtype_local=cpu_float_dtype
            )

            # ==================== CHECK ALL SOURCES ====================
            sources_to_compute = []
            for source in opt_sources:
                source_name = source['name']
                source_idx = source['index']
                source_config = source['config']

                pm_filename = generate_pm_filename(
                    self.params, opt_index=source_idx,
                    dm_index=comp_idx if comp_type == 'dm' else None,
                    layer_index=comp_idx if comp_type == 'layer' else None
                )
                pm_path = os.path.join(output_dir, pm_filename)

                if os.path.exists(pm_path) and not overwrite:
                    if verbose_flag:
                        print(f"  Exists: {pm_filename}")
                    continue

                if 'polar_coordinate' in source_config:
                    gs_pol_coo = source_config.get('polar_coordinate')
                elif 'polar_coordinates' in source_config:
                    gs_pol_coo = source_config.get('polar_coordinates')
                else:
                    raise ValueError(f"No polar coordinates found for source {source_name}")

                sources_to_compute.append({
                    'name': source_name,
                    'index': source_idx,
                    'filename': pm_filename,
                    'path': pm_path,
                    'gs_pol_coo': gs_pol_coo,
                    'gs_height': source_config.get('height', float('inf'))
                })

            if not sources_to_compute:
                continue

            # ==================== COMPUTE PROJECTION MATRICES ====================
            # *** REMOVE the all_gs_same optimization - not applicable here ***

            if verbose_flag:
                print(f"\n  Computing {len(sources_to_compute)} PMs individually")

            for source_info in sources_to_compute:
                if verbose_flag:
                    print(f"\n  Processing {source_info['name']}:")

                # Transpose ONCE using ORIGINAL pupil mask
                base_inv_array_transposed = synpm.transpose_base_array_for_specula(
                    to_xp(xp, base_inv_array, dtype=float_dtype),
                    to_xp(xp, self.pup_mask, dtype=float_dtype),
                    verbose=verbose_flag
                )

                pm = synpm.projection_matrix(
                    pup_diam_m=self.pup_diam_m,
                    pup_mask=to_xp(xp, self.pup_mask, dtype=float_dtype),
                    dm_array=to_xp(xp, component_params['dm_array'], dtype=float_dtype),
                    dm_mask=to_xp(xp, component_params['dm_mask'], dtype=float_dtype),
                    base_inv_array=base_inv_array_transposed,
                    dm_height=component_params['dm_height'],
                    dm_rotation=component_params['dm_rotation'],
                    base_rotation=0.0,
                    base_translation=(0.0, 0.0),
                    base_magnification=(1.0, 1.0),
                    gs_pol_coo=source_info['gs_pol_coo'],
                    gs_height=source_info['gs_height'],
                    verbose=verbose_flag,
                    specula_convention=True
                )

                pm = cpuArray(pm)

                self._save_projection_matrix(
                    pm, source_info, comp_name, saved_matrices, verbose_flag
                )

        if verbose_flag:
            print(f"\n{'='*60}")
            print(f"Completed: {len(saved_matrices)} projection matrices")
            print(f"{'='*60}\n")

        self._monitor.end_section()
        return saved_matrices


    def compute_projection_matrix(self, reg_factor=1e-8, output_dir=None, save=False):
        """
        Assemble 4D projection matrices from individual PM files and
        calculate the final projection matrix using the full DM and layer matrices.
        
        Optimized version: loads each DM/layer only once and iterates over optical sources.
        
        Args:
            reg_factor (float, optional): Regularization factor for the pseudoinverse calculation.
                Default is 1e-8.
            output_dir (str, optional): Directory where PM files are stored and where
                assembled matrices will be saved.
            save (bool): Whether to save the assembled matrices to disk
        
        Returns:
            popt (numpy.ndarray): Final projection matrix (n_dm_modes, n_layer_modes)
            pm_full_dm (numpy.ndarray): Full DM projection matrix 
                (n_opt_sources, n_dm_modes, n_pupil_modes)
            pm_full_layer (numpy.ndarray): Full Layer projection matrix 
                (n_opt_sources, n_layer_modes, n_pupil_modes)
        """

        # Set up output directory
        if output_dir is None:
            raise ValueError("output_dir must be specified.")

        os.makedirs(output_dir, exist_ok=True)

        # Extract all necessary lists
        opt_sources = extract_opt_list(self.params)
        dm_list = extract_dm_list(self.params)
        layer_list = extract_layer_list(self.params)

        # check if list are None or empty
        if opt_sources is None or len(opt_sources) == 0:
            raise ValueError("No optical sources found in configuration.")
        if (dm_list is None or len(dm_list) == 0):
            raise ValueError("No DMs found in configuration.")
        if (layer_list is None or len(layer_list) == 0):
            raise ValueError("No layers found in configuration.")

        n_opt = len(opt_sources)
        n_dm = len(dm_list)
        n_layer = len(layer_list)

        if self.verbose:
            print(f"Found {n_opt} optical sources, {n_dm} DMs, and {n_layer} layers")

        # Extract weights
        weights_array = np.array([src['config'].get('weight', 1.0) for src in opt_sources])

        # Initialize output arrays (we'll determine size from first PM loaded)
        pm_full_dm = None
        pm_full_layer = None

        # ==================== PROCESS DMs ====================
        if n_dm > 0:
            if self.verbose:
                print("\n=== Processing DM Projection Matrices ===")

            for jj, dm in enumerate(dm_list):
                dm_index = dm['index']
                dm_name = dm['name']

                if self.verbose:
                    print(f"\nLoading PMs for {dm_name} (index {dm_index})...")

                # Load PMs for all optical sources for this DM
                dm_pms_list = []

                for ii, opt_source in enumerate(opt_sources):
                    opt_index = opt_source['index']

                    pm_filename = generate_pm_filename(
                        self.params, opt_index=opt_index, dm_index=dm_index
                    )

                    if pm_filename is None:
                        raise ValueError(f"Could not generate filename"
                                         f" for opt{opt_index}, dm{dm_index}")

                    pm_path = os.path.join(output_dir, pm_filename)

                    if not os.path.exists(pm_path):
                        raise FileNotFoundError(f"File {pm_path} does not exist")

                    if self.verbose:
                        print(f"  Loading opt{opt_index}: {pm_filename}")

                    intmat_obj = Intmat.restore(pm_path)
                    dm_pms_list.append(cpuArray(intmat_obj.intmat))

                # Stack all optical sources for this DM
                # dm_pms_list[i] has shape (n_dm_modes_i, n_pupil_modes)
                # We stack along axis 0 to get (n_opt, n_dm_modes_i, n_pupil_modes)
                dm_stack = np.stack(dm_pms_list, axis=0)

                if self.verbose:
                    print(f"  Stacked PM shape for {dm_name}: {dm_stack.shape}")

                # Concatenate along DM modes (axis 1)
                if pm_full_dm is None:
                    pm_full_dm = dm_stack
                else:
                    pm_full_dm = np.concatenate((pm_full_dm, dm_stack), axis=1)

                if self.verbose:
                    print(f"  Current pm_full_dm shape: {pm_full_dm.shape}")

        # ==================== PROCESS LAYERS ====================
        if n_layer > 0:
            if self.verbose:
                print("\n=== Processing Layer Projection Matrices ===")

            for jj, layer in enumerate(layer_list):
                layer_index = layer['index']
                layer_name = layer['name']

                if self.verbose:
                    print(f"\nLoading PMs for {layer_name} (index {layer_index})...")

                # Load PMs for all optical sources for this layer
                layer_pms_list = []

                for ii, opt_source in enumerate(opt_sources):
                    opt_index = opt_source['index']

                    pm_filename = generate_pm_filename(
                        self.params, opt_index=opt_index, layer_index=layer_index
                    )

                    if pm_filename is None:
                        if self.verbose:
                            print(f"  Warning: Could not generate filename"
                                  f" for opt{opt_index}, layer{layer_index}")
                        # Create zero matrix as placeholder
                        if layer_pms_list:
                            layer_pms_list.append(np.zeros_like(layer_pms_list[0]))
                        continue

                    pm_path = os.path.join(output_dir, pm_filename)

                    if not os.path.exists(pm_path):
                        if self.verbose:
                            print(f"  Warning: File {pm_path} does not exist, using zeros")
                        if layer_pms_list:
                            layer_pms_list.append(np.zeros_like(layer_pms_list[0]))
                        continue

                    if self.verbose:
                        print(f"  Loading opt{opt_index}: {pm_filename}")

                    intmat_obj = Intmat.restore(pm_path)
                    layer_pms_list.append(cpuArray(intmat_obj.intmat))

                # Stack all optical sources for this layer
                layer_stack = np.stack(layer_pms_list, axis=0)

                if self.verbose:
                    print(f"  Stacked PM shape for {layer_name}: {layer_stack.shape}")

                # Concatenate along layer modes (axis 1)
                if pm_full_layer is None:
                    pm_full_layer = layer_stack
                else:
                    pm_full_layer = np.concatenate((pm_full_layer, layer_stack), axis=1)

                if self.verbose:
                    print(f"  Current pm_full_layer shape: {pm_full_layer.shape}")

        # Display summary information
        if self.verbose:
            print("\n=== Final 3D Projection Matrices ===")
            if pm_full_dm is not None:
                print(f"DM projection matrix shape: {pm_full_dm.shape} "
                    f"(n_opt_sources, n_dm_modes, n_pupil_modes)")
            if pm_full_layer is not None:
                print(f"Layer projection matrix shape: {pm_full_layer.shape} "
                    f"(n_opt_sources, n_layer_modes, n_pupil_modes)")

        # Save the matrices if requested
        if save:
            if pm_full_dm is not None:
                dm_output_filename = "pm_full_dm.npy"
                np.save(os.path.join(output_dir, dm_output_filename), cpuArray(pm_full_dm))
                if self.verbose:
                    print(f"Saved DM projection matrix to {dm_output_filename}")

            if pm_full_layer is not None:
                layer_output_filename = "pm_full_layer.npy"
                np.save(os.path.join(output_dir, layer_output_filename), cpuArray(pm_full_layer))
                if self.verbose:
                    print(f"Saved Layer projection matrix to {layer_output_filename}")

        # ==================== COMPUTE OPTIMAL PROJECTION ====================
        if self.verbose:
            print("\n=== Computing Optimal Projection Matrix ===")

        # Weighted combination
        tpdm_pdm = np.zeros((pm_full_dm.shape[1], pm_full_dm.shape[1]), dtype=cpu_float_dtype)
        tpdm_pl = np.zeros((pm_full_dm.shape[1], pm_full_layer.shape[1]), dtype=cpu_float_dtype)

        total_weight = np.sum(weights_array)

        for i in range(n_opt):
            pdm_i = pm_full_dm[i, :, :]      # shape: (n_dm_modes, n_pupil_modes)
            pl_i = pm_full_layer[i, :, :]    # shape: (n_layer_modes, n_pupil_modes)
            w = weights_array[i] / total_weight

            tpdm_pdm += pdm_i @ pdm_i.T * w
            tpdm_pl += pdm_i @ pl_i.T * w

            if self.verbose:
                print(f"  Processed opt{opt_sources[i]['index']} with weight {w:.3f}")

        # Pseudoinverse with regularization
        if self.verbose:
            print(f"\nApplying regularization (reg_factor={reg_factor})")
            print(f"Shape of tpdm_pdm: {tpdm_pdm.shape}")
            print(f"Shape of tpdm_pl: {tpdm_pl.shape}")

        eps = 1e-14
        tpdm_pdm_inv = np.linalg.pinv(
            tpdm_pdm + reg_factor * np.eye(tpdm_pdm.shape[0]),
            rcond=eps
        )
        p_opt = tpdm_pdm_inv @ tpdm_pl

        if self.verbose:
            print(f"Final projection matrix shape: {p_opt.shape} "
                f"(n_dm_modes, n_layer_modes)")
            print("=== Computation Complete ===\n")

        return p_opt, pm_full_dm, pm_full_layer

    def compute_reference_tilts(self, wfs_type, component_type, mode_indices,
                                component_indices, columns, slope_method='derivatives'):
        """
        Tilts of some columns of the assembled IM (see assemble_interaction_matrices)
        on the guide-star directions of the WFSs of a type, seen by a reference
        WFS: the subapertures of each WFS, without rotation, translation and
        magnification. The tilts then depend only on the guide-star positions and
        on the DMs (or layers), in one frame for all the WFSs.

        Args:
            wfs_type (str): WFS type ('ngs', 'lgs', 'ref').
            component_type (str): 'dm' or 'layer'.
            mode_indices (list of list of int): absolute mode indices per component,
                as returned by assemble_interaction_matrices.
            component_indices (list of int): component indices, as returned by
                assemble_interaction_matrices.
            columns (list of int): columns of the assembled IM.
            slope_method (str): slope computation method.

        Returns:
            numpy.ndarray: (n_slopes_total, len(columns)), the WFS blocks in the order
            of the assembled IM.
        """
        # assembled column -> (component position, absolute mode index)
        col_map = [(jj, mode) for jj, modes in enumerate(mode_indices) for mode in modes]
        wfs_list_full = [wfs for wfs in self.wfs_list if wfs_type in wfs['name']]
        blocks = []
        for wfs in wfs_list_full:
            block = None
            for jj, comp_idx in enumerate(component_indices):
                # columns of this component, and their modes
                cols = [c for c, col in enumerate(columns) if col_map[col][0] == jj]
                if not cols:
                    continue
                modes = [col_map[columns[c]][1] for c in cols]
                params = self.prepare_interaction_matrix_params(
                    wfs_type, int(wfs['index']),
                    dm_index=comp_idx if component_type == 'dm' else None,
                    layer_index=comp_idx if component_type == 'layer' else None)
                im = synim.interaction_matrix(
                    pup_diam_m=params['pup_diam_m'],
                    pup_mask=to_xp(xp, params['pup_mask'], dtype=float_dtype),
                    dm_array=to_xp(xp, params['dm_array'][:, :, modes], dtype=float_dtype),
                    dm_mask=to_xp(xp, params['dm_mask'], dtype=float_dtype),
                    dm_height=params['dm_height'],
                    gs_pol_coo=params['gs_pol_coo'],
                    gs_height=params['gs_height'],
                    slope_method=slope_method,
                    dm_rotation=params['dm_rotation'],
                    wfs_nsubaps=params['wfs_nsubaps'],
                    wfs_rotation=0.0,
                    wfs_translation=[0.0, 0.0],
                    wfs_mag_global=1.0,
                    wfs_fov_arcsec=params['wfs_fov_arcsec'],
                    idx_valid_sa=to_xp(xp, params['idx_valid_sa'], dtype=int_dtype),
                    verbose=False,
                )
                im = cpuArray(im)
                if block is None:
                    block = np.zeros((im.shape[0], len(columns)), dtype=im.dtype)
                block[:, cols] = im
            blocks.append(block)
        return np.concatenate(blocks, axis=0)


    def save_assembled_interaction_matrix(self, wfs_type='lgs', component_type='dm',
                                        output_dir=None, overwrite=False,
                                        apply_filter=True, slope_method='derivatives',
                                        active_wfs_mask=None, verbose=None):
        """
        Assemble and save the full interaction matrix for a specific WFS type and component type.
        
        This is useful for:
        - Debugging reconstructor computation
        - Reusing assembled IMs without recomputing
        - Comparing filtered vs unfiltered IMs
        
        Args:
            wfs_type (str): Type of WFS ('lgs', 'ngs', 'ref')
            component_type (str): Type of component ('dm' or 'layer')
            output_dir (str, optional): Directory to save the assembled IM
            overwrite (bool): Whether to overwrite existing file
            apply_filter (bool): Whether to apply filtmat_tag filtering
            active_wfs_mask (list of bool, optional): Mask indicating active WFSs to include in assembly
            verbose (bool, optional): Override the class's verbose setting
            
        Returns:
            str: Path to saved file
        """
        verbose_flag = self.verbose if verbose is None else verbose

        if output_dir is None:
            output_dir = self.im_dir

        os.makedirs(output_dir, exist_ok=True)

        # Generate filename
        config_name = (os.path.basename(self.params_file).split('.')[0]
                    if isinstance(self.params_file, str) else "config")
        filter_suffix = "_filtered" if apply_filter else ""
        slope_suffix = f"_{slope_method}" if slope_method != 'derivatives' else ""
        zenith_suffix = self._zenith_suffix(wfs_type)
        output_filename = f"im_full_{config_name}_{wfs_type}_to_{component_type}" \
                          f"{zenith_suffix}{filter_suffix}{slope_suffix}.fits"
        output_path = os.path.join(output_dir, output_filename)

        # Check if file exists
        if os.path.exists(output_path) and not overwrite:
            if verbose_flag:
                print(f"Assembled IM already exists: {output_filename}")
            return output_path

        if verbose_flag:
            print(f"\n{'='*60}")
            print(f"Assembling and Saving Interaction Matrix")
            print(f"{'='*60}")
            print(f"  WFS type: {wfs_type}")
            print(f"  Component type: {component_type}")
            print(f"  Apply filter: {apply_filter}")
            print(f"  Slope method: {slope_method}")
            print(f"  Output: {output_filename}")
            print(f"{'='*60}\n")

        # Assemble the IM
        im_full, n_slopes_per_wfs, mode_indices, component_indices = \
            self.assemble_interaction_matrices(
                wfs_type=wfs_type,
                output_im_dir=self.im_dir,
                component_type=component_type,
                active_wfs_mask=active_wfs_mask,
                save=False,  # Don't save as .npy, we'll save as FITS
                apply_filter=apply_filter,
                slope_method=slope_method,
            )

        if verbose_flag:
            print(f"\n  Assembled IM shape: {im_full.shape}")
            print(f"  Components: {component_indices}")
            print(f"  Modes per component: {[len(mi) for mi in mode_indices]}")

        # Save as Intmat (SPECULA format)
        pupdata_tag = f"{config_name}_{wfs_type}_{component_type}"

        intmat_obj = Intmat(
            intmat=im_full,
            pupdata_tag=pupdata_tag,
            norm_factor=1.0,
            target_device_idx=self.target_device_idx \
                if hasattr(self, 'target_device_idx') else None,
            precision=self.precision if hasattr(self, 'precision') else None
        )

        intmat_obj.save(output_path, overwrite=True)

        if verbose_flag:
            print(f"\n  Saved to: {output_filename}")
            print(f"{'='*60}\n")

        return output_path


    def compute_tomographic_reconstructor(self, r0, L0,
                                        wfs_type='lgs', component_type='layer',
                                        noise_variance=None,
                                        C_noise=None,
                                        slope_method='derivatives',
                                        reconstructor_method=None,
                                        output_dir=None,
                                        save=False, overwrite=False,
                                        skip_existing=False,
                                        skip_gpu_covariance=False,
                                        active_wfs_mask=None,
                                        save_inverse_covariances=False,
                                        inverse_cov_output_dir=None,
                                        inverse_cov_prefix=None,
                                        verbose=None,
                                        in_memory_ims=False,
                                        mmse_on_device=None):
        """
        Compute full tomographic reconstructor from interaction matrices and covariances.
        
        This method integrates:
        1. Interaction matrix assembly (computed on-the-fly, not saved)
        2. Covariance matrix computation/loading (cached to disk) - skipped for 'pinv' method
        3. Reconstructor calculation (MMSE or pseudo-inverse)
        
        Args:
            r0 (float): Fried parameter in meters
            L0 (float): Outer scale in meters
            wfs_type (str): Type of WFS ('lgs', 'ngs', 'ref')
            component_type (str): Type of component ('dm' or 'layer')
            noise_variance (float or array, optional): Noise variance per WFS (only for MMSE)
            C_noise (np.ndarray, optional): Full noise covariance matrix (only for MMSE)
            slope_method (str): Method for slope computation ('derivatives', 'telsum')
            reconstructor_method (str, optional): Reconstructor type ('mmse', 'pinv'
                or 'pinv_lo'). None (default): reconstruction.<wfs_type>.reconstructor_method
                of the yml, 'mmse' if not set there. If the yml sets it, the argument
                must be None or the same; 'pinv_lo' must be set in the yml.
                'mmse': Minimum Mean Square Error using atmospheric and noise covariances
                'pinv': Simple pseudo-inverse of interaction matrix (useful for NGS with few modes)
                'pinv_lo': deprecated alias of 'pinv' with lo_tt_plate_scale.
                With reconstruction.<wfs_type>.lo_tt_plate_scale: true (component_type
                'dm', tt_modes, plate_scale_modes, optional pupil_modes in the yml) the
                rows are tip-tilt + true plate scale (+ pupil focus/astigmatisms, split
                to a second reconstructor, file name + '_pupil'):
                - with 'pinv': pseudo-inverse of the modes the active NGSs see
                  (tip-tilt with 1 NGS, tip-tilt + cylinder with 2, all with >= 3),
                  optional wfs_weights, see compute_pinv_lo_reconstructor; the
                  cylinder (2 active NGSs) is defined by the tilts of reference WFSs
                  without rotation, see compute_reference_tilts;
                - with 'mmse': MMSE with the LO prior of compute_lo_prior (no mode
                  reduction: the prior regularizes what the active NGSs do not
                  see) and the noise of sigma2inNm2, see
                  compute_mmse_lo_reconstructor.
            output_dir (str, optional): Directory for saving results
            save (bool): Whether to save the reconstructor
            overwrite (bool): Whether to overwrite existing files
            skip_existing (bool): If True, with save=True, and the reconstructor file
                already exists in output_dir, nothing is computed: the result has
                'skipped' True and the file name, the matrices are None (the
                reconstructor is not loaded). The file name does not encode every
                parameter (e.g. mode selection, guide-star positions): a file made
                with other parameters but the same name is kept. Ignored when
                overwrite is True. On a skip, inverse covariance files are neither
                checked nor written.
            skip_gpu_covariance (bool): Whether to skip GPU acceleration for covariance computation (MMSE only)
            active_wfs_mask (list of bool, optional): Mask indicating active WFSs
                (multirate look-up table). The reconstructor is computed from the
                slopes of the active WFSs only and keeps the full width, with zero
                columns for the inactive WFSs. The noise covariance must be block
                diagonal per WFS (true for the built-in noise models; a C_noise
                given with correlations between WFSs raises).
            save_inverse_covariances (bool): Whether to save inverse covariance matrices for debug/comparison (MMSE only)
            inverse_cov_output_dir (str, optional): Directory for inverse covariance debug files (MMSE only)
            inverse_cov_prefix (str, optional): Prefix for inverse covariance debug filenames (MMSE only)
            verbose (bool, optional): Override the class's verbose setting
            in_memory_ims (bool, optional): If True, the interaction matrices are
                kept in memory (on the compute device) and not written to / read
                from self.im_dir (existing files are then not reused)
            mmse_on_device (bool, optional): If True (MMSE only), the interaction
                matrix is assembled and the MMSE computed on the compute device
                (xp); the noise covariance and, with the low-mode cut, the full
                interaction matrix stay on the host, so that only the arrays the
                MMSE uses are on the device. The reconstructor and the matrices in
                the result are numpy arrays in both cases. None (default): True
                when SynIM runs on a GPU, False on the CPU. On GPU it is much
                faster than the CPU MMSE, but it needs GPU memory (~21 GB peak for
                MORFEO LGS), and in float32 it is less accurate: for MORFEO LGS the
                relative error of the reconstructor against float64 is ~7e-4 on
                the GPU and ~1e-4 on the CPU. False keeps the CPU MMSE (e.g. to
                compare with reconstructors computed before, or on a GPU with
                less memory).

        Returns:
            dict: Dictionary with:
                - 'reconstructor': Reconstructor matrix (MMSE or pseudo-inverse)
                - 'im_full': Full interaction matrix
                - 'C_atm_full': Full atmospheric covariance matrix (None for pinv)
                - 'C_noise': Noise covariance matrix, all the WFSs (None for pinv)
                - 'mode_indices': Mode indices per component
                - 'component_indices': Component indices
                - 'n_slopes_per_wfs': Number of slopes per WFS
                - 'rec_filename': Filename if saved
                - 'reconstructor_pupil': LO model with pupil_modes: the pupil rows
                  (on-axis focus, astigmatisms), else None
                - 'rec_pupil_path': path of the saved pupil reconstructor, else None
                - 'reconstructor_method': Method used ('mmse', 'pinv', 'pinv_lo' or
                  'mmse_lo'; the last two with lo_tt_plate_scale)
                - 'skipped': True if the file existed and skip_existing was set
        """
        verbose_flag = self.verbose if verbose is None else verbose
        if mmse_on_device is None:
            mmse_on_device = xp is not np

        reconstructor_method = _resolve_reconstructor_method(
            reconstructor_method,
            self._get_recon_params(wfs_type).get('reconstructor_method'),
            wfs_type)
        # 'pinv_lo' / 'mmse_lo': pinv / MMSE with the LO model (lo_tt_plate_scale)
        reconstructor_method = _effective_method(
            reconstructor_method,
            self._get_recon_params(wfs_type).get('lo_tt_plate_scale', False))
        lo_model = reconstructor_method in ('pinv_lo', 'mmse_lo')
        if lo_model and component_type != 'dm':
            # on layers the LO modes would need a projection on the DMs, which
            # the LO model does not have
            raise ValueError(f"lo_tt_plate_scale needs component_type 'dm',"
                             f" got '{component_type}'")

        if skip_existing and save and not overwrite:
            if output_dir is None:
                raise ValueError("output_dir must be specified when save=True")
            rec_filename = self._reconstructor_filename(
                r0, L0, wfs_type, component_type, slope_method, reconstructor_method,
                noise_variance, C_noise, active_wfs_mask)
            rec_path = os.path.join(output_dir, rec_filename)
            rec_pupil_path = None
            if lo_model and self._get_recon_params(wfs_type).get('pupil_modes') is not None:
                rec_pupil_path = os.path.join(output_dir, _pupil_filename(rec_filename))
            if os.path.exists(rec_path) and \
                    (rec_pupil_path is None or os.path.exists(rec_pupil_path)):
                if verbose_flag:
                    print(f"Reconstructor already exists, skipped: {rec_path}")
                return {
                    'reconstructor_pupil': None, 'rec_pupil_path': rec_pupil_path,
                    'reconstructor': None, 'im_full': None, 'C_atm_full': None,
                    'C_noise': None, 'mode_indices': None, 'component_indices': None,
                    'n_slopes_per_wfs': None, 'n_wfs': None,
                    'rec_filename': rec_filename, 'rec_path': rec_path,
                    'inverse_cov_files': None,
                    'reconstructor_method': reconstructor_method,
                    'r0': r0, 'L0': L0, 'skipped': True,
                }

        if verbose_flag:
            print(f"\n{'='*70}")
            print(f"COMPUTING TOMOGRAPHIC RECONSTRUCTOR")
            print(f"{'='*70}")
            print(f"  WFS type: {wfs_type}")
            print(f"  Component type: {component_type}")
            print(f"  Reconstructor method: {reconstructor_method.upper()}")
            print(f"  r0: {r0} m, L0: {L0} m")
            print(f"{'='*70}\n")

        # ==================== STEP 1: Compute IMs on-the-fly ====================
        if verbose_flag:
            print(f"STEP 1: Computing Interaction Matrices (on-the-fly)")
            print(f"-" * 70)

        # Compute IMs without saving permanently
        ims = self.compute_interaction_matrices(
            output_im_dir=self.im_dir,
            output_rec_dir=self.rec_dir,
            wfs_type=wfs_type,
            component_type=component_type,
            slope_method=slope_method,
            overwrite=overwrite,
            verbose=verbose_flag,
            display=False,
            in_memory=in_memory_ims
        )

        # Assemble full IM
        im_full, n_slopes_per_wfs, mode_indices, component_indices = \
            self.assemble_interaction_matrices(
                wfs_type=wfs_type,
                output_im_dir=self.im_dir,
                component_type=component_type,
                save=False,  # Don't save assembled IM
                slope_method=slope_method,
                im_arrays=ims if in_memory_ims else None,
                to_host=not (mmse_on_device and reconstructor_method == 'mmse')
            )
        del ims

        # Temp dir is automatically cleaned up here

        if verbose_flag:
            print(f"  IM assembled: {im_full.shape}")
            print(f"  Components: {component_indices}")
            print(f"  Modes: {[len(mi) for mi in mode_indices]}")
            print()

        # Multirate LUT: the IM keeps all the WFSs, so that the reconstructor has one
        # column block per WFS; only the slopes of the active WFSs are used, the
        # blocks of the inactive ones are zero (pinv_lo selects them itself)
        active_rows = None if reconstructor_method == 'pinv_lo' else \
            self._active_slope_rows(wfs_type, active_wfs_mask, im_full.shape[0])

        # Initialize variables that may not be set for pinv
        C_atm_full_inv = None
        C_atm_for_mmse = None
        C_noise_inv = None
        n_low_modes_cut = 0
        keep_mode_cols = None
        drop_mode_cols = None
        im_for_recon = im_full
        inverse_cov_files = None
        C_noise_from_input = False

        # ==================== STEP 2: Compute/Load Covariances (MMSE only) ====================
        if reconstructor_method == 'mmse':
            if verbose_flag:
                print(f"STEP 2: Computing/Loading Covariance Matrices")
                print(f"-" * 70)

            cov_result = self.compute_covariance_matrices(
                r0=r0,
                L0=L0,
                component_type=component_type,
                output_dir=self.cov_dir,
                overwrite=overwrite,
                skip_gpu_covariance=skip_gpu_covariance,
                verbose=verbose_flag
            )

            # Assemble covariance for selected modes
            C_atm_full_inv = self.assemble_covariance_matrix(
                C_atm_blocks=cov_result['C_atm_blocks'],
                component_indices=cov_result['component_indices'],
                mode_indices=mode_indices,
                component_type=component_type,
                verbose=verbose_flag,
                return_inverse=True
            )

            if verbose_flag:
                print(f"  Covariance assembled: {C_atm_full_inv.shape}")
                print()

            # Optional low-order mode cut for filtered slopes.
            n_low_modes_cut = self._get_low_modes_cut_if_applicable(
                wfs_type=wfs_type,
                apply_filter=True,
                active_wfs_mask=active_wfs_mask,
                verbose=verbose_flag,
            )
            im_for_recon, C_atm_for_mmse, keep_mode_cols, drop_mode_cols = \
                self._apply_low_mode_cut_to_mmse_inputs(
                    im_full=im_full,
                    C_atm_full_inv=C_atm_full_inv,
                    mode_indices=mode_indices,
                    n_low_modes_cut=n_low_modes_cut,
                    verbose=verbose_flag,
                )
            if mmse_on_device and im_for_recon is not im_full:
                # the MMSE uses the reduced matrix: the full one waits on the host
                im_full = cpuArray(im_full)
        elif reconstructor_method == 'mmse_lo':
            if verbose_flag:
                print(f"STEP 2: LO prior covariance (tip-tilt, plate scale, pupil modes)")
                print(f"-" * 70)
            recon_params = self._get_recon_params(wfs_type)
            # as pinv_lo: a WFS with more than one subaperture sees the pupil modes,
            # which without pupil_modes would be taken as plate scale
            n_slopes_list = [0 if p['idx_valid_sa'] is None else 2 * len(p['idx_valid_sa'])
                             for p in (self.get_wfs_params(wfs_type, int(wfs['index']),
                                                           xp_local=np)
                                       for wfs in self.wfs_list if wfs_type in wfs['name'])]
            if recon_params.get('pupil_modes') is None and max(n_slopes_list) > 2:
                raise ValueError(f"WFS slopes {n_slopes_list}: a WFS with more than one"
                                 f" subaperture sees the pupil focus/astigmatisms, set"
                                 f" reconstruction.{wfs_type}.pupil_modes")
            if recon_params.get('pupil_modes') is not None and max(n_slopes_list) <= 2:
                warnings.warn(f"reconstruction.{wfs_type}.pupil_modes: all the WFSs have"
                              f" one subaperture, the pupil modes are not seen (their"
                              f" rows are the prior regression on the plate scale)")
            if noise_variance is None and C_noise is None and \
                    np.any(np.asarray(recon_params['sigma2_in_nm2'], dtype=float) <= 0):
                raise ValueError(f"MMSE with lo_tt_plate_scale needs"
                                 f" reconstruction.{wfs_type}.sigma2inNm2 > 0, got"
                                 f" {recon_params['sigma2_in_nm2']}")
            C_lo_prior, plate_scale_coeff = self.compute_lo_prior(
                r0, L0, wfs_type, mode_indices, component_indices, verbose=verbose_flag)
            # returned and exported (save_inverse_covariances) as the MMSE prior
            C_atm_full_inv = C_atm_for_mmse = \
                np.linalg.inv(C_lo_prior).astype(cpu_float_dtype)
        else:
            # For pinv, skip covariance computation
            if verbose_flag:
                print(f"STEP 2: Skipping covariance computation (not needed for pseudo-inverse)")
                print()

        # ==================== STEP 3: Build Noise Covariance (MMSE only) ====================
        if reconstructor_method in ('mmse', 'mmse_lo'):
            if verbose_flag:
                print(f"STEP 3: Building Noise Covariance Matrix")
                print(f"-" * 70)

            if C_noise is not None:
                C_noise_from_input = True
            else:
                C_noise_from_input = False

            if wfs_type == 'lgs':
                recon_params = self.lgs_recon_params
            elif wfs_type == 'ngs':
                recon_params = self.ngs_recon_params
            elif wfs_type == 'ref':
                recon_params = self.ref_recon_params
            else:
                raise ValueError(f"Invalid wfs_type: {wfs_type}")

            # *** USE CENTRALIZED METHOD ***
            noise_cov_result = self.build_noise_covariance(
                wfs_type=wfs_type,
                n_wfs=None,  # Auto-detect
                n_slopes_total=im_full.shape[0],
                noise_variance=noise_variance,
                C_noise=C_noise,
                use_elongation=recon_params['noise_elong_model'],
                # all the WFSs: the active slopes are selected below (the noise
                # covariance is block diagonal per WFS, so selecting rows and
                # columns of its inverse is exact)
                active_wfs_mask=None,
                return_diagnostics=save_inverse_covariances,
                verbose=verbose_flag
            )

            if save_inverse_covariances:
                C_noise_inv, noise_cov_diag = noise_cov_result
            else:
                C_noise_inv = noise_cov_result
                noise_cov_diag = None

            # Optional debug export for IDL/SynIM comparisons.
            if save_inverse_covariances:
                debug_dir = inverse_cov_output_dir or output_dir or self.rec_dir
                os.makedirs(debug_dir, exist_ok=True)

                if inverse_cov_prefix is None:
                    config_name = (os.path.basename(self.params_file).split('.')[0]
                                   if isinstance(self.params_file, str) else "config")
                    inverse_cov_prefix = (
                        f"{config_name}_{wfs_type}_{component_type}_r0{r0:.3f}_L0{L0:.1f}"
                    )

                c_atm_inv_filename = f"C_atm_inv_{inverse_cov_prefix}.fits"
                c_noise_inv_filename = f"C_noise_inv_{inverse_cov_prefix}.fits"
                illumination_filename = f"illumination_concat_{inverse_cov_prefix}.fits"
                c_atm_inv_path = os.path.join(debug_dir, c_atm_inv_filename)
                c_noise_inv_path = os.path.join(debug_dir, c_noise_inv_filename)
                illumination_path = os.path.join(debug_dir, illumination_filename)

                fits.writeto(c_atm_inv_path, cpuArray(C_atm_for_mmse), overwrite=True)
                fits.writeto(c_noise_inv_path, cpuArray(C_noise_inv), overwrite=True)
                if noise_cov_diag is not None and noise_cov_diag.get('illumination_concat') is not None:
                    fits.writeto(
                        illumination_path,
                        cpuArray(noise_cov_diag['illumination_concat']),
                        overwrite=True,
                    )

                inverse_cov_files = {
                    'C_atm_inv': c_atm_inv_path,
                    'C_noise_inv': c_noise_inv_path,
                }
                if noise_cov_diag is not None and noise_cov_diag.get('illumination_concat') is not None:
                    inverse_cov_files['illumination_concat'] = illumination_path

                if verbose_flag:
                    print("  Inverse covariance matrices saved:")
                    print(f"    - {c_atm_inv_filename}")
                    print(f"    - {c_noise_inv_filename}")
                    if noise_cov_diag is not None and noise_cov_diag.get('illumination_concat') is not None:
                        print(f"    - {illumination_filename}")
        else:
            # For pinv, skip noise covariance
            if verbose_flag:
                print(f"STEP 3: Skipping noise covariance (not needed for pseudo-inverse)")

        print()

        # ==================== STEP 4: Compute Reconstructor ====================
        if verbose_flag:
            step_title = {'mmse': "MMSE Reconstructor",
                          'pinv': "Pseudo-Inverse Reconstructor",
                          'pinv_lo': "LO Pseudo-Inverse Reconstructor",
                          'mmse_lo': "LO MMSE Reconstructor"}[reconstructor_method]
            print(f"STEP 4: Computing {step_title}")
            print(f"-" * 70)

        C_noise_inv_full = C_noise_inv
        if active_rows is not None:
            rows = active_rows if isinstance(im_for_recon, np.ndarray) \
                else xp.asarray(active_rows)
            im_for_recon = im_for_recon[rows]
            if C_noise_inv is not None:
                n_slopes_total = im_full.shape[0]
                if C_noise_inv.shape != (n_slopes_total, n_slopes_total):
                    raise ValueError(f"With active_wfs_mask the noise covariance must cover"
                                     f" all the WFSs: {C_noise_inv.shape}, {n_slopes_total}"
                                     f" slopes")
                # Selecting rows and columns of the inverse is exact only without
                # noise correlations between active and inactive WFSs
                inactive_rows = np.setdiff1d(np.arange(n_slopes_total), active_rows)
                if np.any(cpuArray(C_noise_inv[np.ix_(active_rows, inactive_rows)]) != 0):
                    raise ValueError("With active_wfs_mask the noise covariance must not"
                                     " correlate active and inactive WFSs")
                C_noise_inv = C_noise_inv[np.ix_(active_rows, active_rows)]

        section_name = {'mmse': "compute_mmse_reconstructor",
                        'pinv': "compute_pseudoinverse_reconstructor",
                        'pinv_lo': "compute_pinv_lo_reconstructor",
                        'mmse_lo': "compute_mmse_lo_reconstructor"}[reconstructor_method]
        self._monitor.start_section(section_name)

        if reconstructor_method == 'mmse':
            # Check: all must be cpu_float_dtype (regardless of endianness)
            expected_dtype = np.dtype(cpu_float_dtype)
            for name, arr in [('im_full', im_for_recon),
                              ('C_atm_full', C_atm_for_mmse),
                              ('C_noise', C_noise_inv)]:
                arr_dtype = np.dtype(arr.dtype)
                if not (arr_dtype.kind == expected_dtype.kind and
                        arr_dtype.itemsize == expected_dtype.itemsize):
                    msg = (f"Data type mismatch for {name}: got {arr_dtype}, "
                        f"expected {expected_dtype} (any endianness)")
                    if verbose_flag:
                        print("WARNING:", msg)
                    else:
                        raise TypeError(msg)

            reconstructor_reduced = compute_mmse_reconstructor(
                im_for_recon,
                C_atm_for_mmse,
                noise_variance=None,  # Already in C_noise
                C_noise=C_noise_inv,
                cinverse=True,
                xp=xp if mmse_on_device else np,
                dtype=cpu_float_dtype,
                verbose=verbose_flag
            )
            del im_for_recon
            im_full = cpuArray(im_full)
        elif reconstructor_method == 'mmse_lo':
            recon_params = self._get_recon_params(wfs_type)
            reconstructor_reduced = compute_mmse_lo_reconstructor(
                im_for_recon, C_lo_prior, C_noise_inv,
                tt_modes=recon_params['tt_modes'],
                plate_scale_modes=recon_params['plate_scale_modes'],
                pupil_modes=recon_params.get('pupil_modes'),
                plate_scale_coeff=plate_scale_coeff,
                dtype=cpu_float_dtype)
        elif reconstructor_method == 'pinv_lo':
            recon_params = self._get_recon_params(wfs_type)
            if recon_params.get('tt_modes') is None or recon_params.get('plate_scale_modes') is None:
                raise ValueError(f"reconstructor_method 'pinv_lo' needs"
                                 f" reconstruction.{wfs_type}.tt_modes and plate_scale_modes"
                                 f" in the yml")
            pupil_modes = recon_params.get('pupil_modes')
            ps_modes = recon_params['plate_scale_modes']
            wfs_list_full = [wfs for wfs in self.wfs_list if wfs_type in wfs['name']]
            # NGS field positions (x, y) in the order of the IM blocks, from the
            # same polar coordinates the IMs use; slopes per WFS and arcsec per
            # slope unit (SynIM slopes are tilts over half the subaperture FoV)
            star_positions = []
            n_slopes_list = []
            slope_units = []
            for wfs in wfs_list_full:
                wfs_params = self.get_wfs_params(wfs_type, int(wfs['index']), xp_local=np)
                r, theta = wfs_params['gs_pol_coo']
                star_positions.append([r * np.cos(np.deg2rad(theta)),
                                       r * np.sin(np.deg2rad(theta))])
                n_slopes_list.append(0 if wfs_params['idx_valid_sa'] is None
                                     else len(wfs_params['idx_valid_sa']) * 2)
                slope_units.append(0.5 * wfs_params['wfs_fov_arcsec'])
            plate_scale_coeff = None
            if pupil_modes is not None and max(n_slopes_list) <= 2:
                warnings.warn(f"reconstruction.{wfs_type}.pupil_modes: all the WFSs have"
                              f" one subaperture, the pupil modes are not seen and their"
                              f" reconstructor is zero")
            if pupil_modes is not None:
                plate_scale_coeff = self._plate_scale_coeff(
                    mode_indices, component_indices, pupil_modes, ps_modes)
                if verbose_flag:
                    print(f"  plate-scale coefficients c_k: {plate_scale_coeff}")
            plate_scale_tilts = None
            if active_wfs_mask is not None and sum(bool(m) for m in active_wfs_mask) == 2:
                # cylinder from the geometry only: slopes seen by reference WFSs,
                # of the true plate-scale modes a_ps,k - c_k a_pup,k
                columns = list(ps_modes) + (list(pupil_modes) if pupil_modes else [])
                ref = self.compute_reference_tilts(
                    wfs_type, component_type, mode_indices, component_indices,
                    columns=columns, slope_method=slope_method)
                plate_scale_tilts = ref[:, :3]
                if pupil_modes is not None:
                    plate_scale_tilts = plate_scale_tilts - ref[:, 3:] * plate_scale_coeff
            reconstructor_reduced = compute_pinv_lo_reconstructor(
                cpuArray(im_for_recon),
                star_positions,
                tt_modes=recon_params['tt_modes'],
                plate_scale_modes=ps_modes,
                active_wfs_mask=active_wfs_mask,
                wfs_weights=recon_params.get('wfs_weights'),
                n_slopes_per_wfs=n_slopes_list,
                slope_units=slope_units,
                pupil_modes=pupil_modes,
                plate_scale_coeff=plate_scale_coeff,
                plate_scale_tilts=plate_scale_tilts,
                dtype=cpu_float_dtype,
                verbose=verbose_flag
            )
        else:
            # Compute pseudo-inverse reconstructor
            from synim.params_utils import compute_pseudoinverse_reconstructor
            reconstructor_reduced = compute_pseudoinverse_reconstructor(
                im_for_recon,
                xp=np,
                dtype=cpu_float_dtype,
                verbose=verbose_flag
            )

        self._monitor.end_section()

        if n_low_modes_cut > 0:
            reconstructor = self._restore_reconstructor_with_zero_rows(
                rec_reduced=reconstructor_reduced,
                keep_cols=keep_mode_cols,
                n_full_modes=im_full.shape[1],
            )
        else:
            reconstructor = reconstructor_reduced

        if active_rows is not None:
            reconstructor_active = reconstructor
            reconstructor = np.zeros((reconstructor_active.shape[0], im_full.shape[0]),
                                     dtype=reconstructor_active.dtype)
            reconstructor[:, active_rows] = reconstructor_active

        # LO model: rows tip-tilt then plate scale (the order of SPECULA
        # LinearCombination), whatever the order of the DMs in the IM; with pupil
        # modes their rows (on-axis focus/astigmatisms) go to a second reconstructor
        reconstructor_pupil = None
        if lo_model:
            recon_params = self._get_recon_params(wfs_type)
            if recon_params.get('pupil_modes') is not None:
                reconstructor_pupil = reconstructor[list(recon_params['pupil_modes'])]
            reconstructor = reconstructor[list(recon_params['tt_modes'])
                                          + list(recon_params['plate_scale_modes'])]

        if verbose_flag:
            print(f"  Reconstructor computed: {reconstructor.shape}")
            if reconstructor_pupil is not None:
                print(f"  Pupil-mode reconstructor: {reconstructor_pupil.shape}")
            print()

        # ==================== STEP 5: Save if requested ====================
        rec_filename = None
        rec_path = None
        rec_pupil_path = None

        if save:
            if output_dir is None:
                raise ValueError("output_dir must be specified when save=True")

            os.makedirs(output_dir, exist_ok=True)

            if verbose_flag:
                print(f"STEP 5: Saving Reconstructor")
                print(f"-" * 70)

            rec_filename = self._reconstructor_filename(
                r0, L0, wfs_type, component_type, slope_method, reconstructor_method,
                noise_variance, C_noise, active_wfs_mask)
            rec_path = os.path.join(output_dir, rec_filename)

            # Save as Recmat (SPECULA format)
            recmat_obj = Recmat(
                recmat=reconstructor,
                norm_factor=1.0
            )
            recmat_obj.save(rec_path, overwrite=True)
            if reconstructor_pupil is not None:
                rec_pupil_path = os.path.join(output_dir, _pupil_filename(rec_filename))
                Recmat(recmat=reconstructor_pupil, norm_factor=1.0).save(
                    rec_pupil_path, overwrite=True)

            if verbose_flag:
                print(f"  Saved: {rec_filename}")
                if reconstructor_pupil is not None:
                    print(f"  Saved: {os.path.basename(rec_pupil_path)}")
                print()

        # ==================== Summary ====================
        if verbose_flag:
            print(f"{'='*70}")
            print(f"TOMOGRAPHIC RECONSTRUCTOR COMPLETE")
            print(f"{'='*70}")
            print(f"  Reconstructor shape: {reconstructor.shape}")
            print(f"  (n_modes, n_slopes) = ({reconstructor.shape[0]}, {reconstructor.shape[1]})")
            if save:
                print(f"  Saved to: {rec_filename}")
            print(f"{'='*70}\n")

        return {
            'reconstructor': reconstructor,
            'im_full': im_full,
            'C_atm_full': C_atm_full_inv,
            'C_noise': C_noise_inv_full,
            'mode_indices': mode_indices,
            'component_indices': component_indices,
            'n_slopes_per_wfs': n_slopes_per_wfs,
            'n_wfs': n_wfs if 'n_wfs' in locals() else None,
            'rec_filename': rec_filename,
            'rec_path': rec_path,
            'reconstructor_pupil': reconstructor_pupil,
            'rec_pupil_path': rec_pupil_path,
            'inverse_cov_files': inverse_cov_files,
            'reconstructor_method': reconstructor_method,
            'r0': r0,
            'L0': L0,
            'skipped': False,
        }

    def _meta_pupil_diameter(self, component_key, mask_pixels=None):
        """
        Meta-pupil diameter [m] of a DM or layer, as in compute_covariance_matrices:
        generated metadata, else mask pixels x pixel_pitch. Without mask_pixels:
        npixels with type_str, else the mask size from the header of the
        influence-function FITS file (the influence functions, several GB for a
        layer, are not read).
        """
        metadata = self._get_component_generated_metadata(component_key)
        if 'meta_pupil_diameter_m' in metadata:
            return float(metadata['meta_pupil_diameter_m'])
        component_params = self.params[component_key]
        if mask_pixels is None:
            if 'meta_pupil_pixels' in metadata:
                mask_pixels = int(metadata['meta_pupil_pixels'])
            elif 'type_str' in component_params:
                # as load_influence_functions
                mask_pixels = int(component_params.get('npixels', self.pixel_pupil))
            else:
                ifunc_tag = get_tag_or_object(component_params, 'ifunc',
                                              full_config=self.params)
                if ifunc_tag is None:
                    raise ValueError(f"{component_key}: no ifunc_object to read the"
                                     f" meta-pupil size from")
                path = self.cm.filename('ifunc', ifunc_tag)
                if os.path.splitext(path)[1].lower() != '.fits':
                    raise ValueError(f"{component_key}: meta-pupil size from {path}: only"
                                     f" FITS files are read, set generated_metadata"
                                     f" meta_pupil_pixels")
                # header only: the mask follows the influence functions (IFunc.save)
                with fits.open(path, memmap=True) as hdul:
                    try:
                        header = hdul['MASK_INF_FUNC'].header
                    except KeyError:
                        header = hdul[2].header
                    mask_pixels = int(header['NAXIS1'])
        return mask_pixels * self.pixel_pitch

    def compute_lo_prior(self, r0, L0, wfs_type, mode_indices, component_indices,
                         verbose=False):
        """
        Prior covariance [nm^2] of the LO modes (tip-tilt, true plate scale,
        pupil focus/astigmatisms) for the MMSE LO reconstructor, see
        assemble_lo_prior. Tip-tilt and pupil modes: covariance of the pupil-DM
        modes with the total r0. Plate scale: sum over the reconstruction layers
        (layer<i> of the yml, Cn2 weights as the layer MMSE) of the covariance of
        the plate-scale DM mode shapes on the layer meta-pupil, weighted by
        (h_l/h_ps)^2 (D_ps/D_l)^4. Only the few LO modes are used: the
        covariances take seconds and are not cached.

        The layer meta-pupils must be sized on the field of the system (as the
        SynIM workflow does): the plate scale of a layer is modelled as a global
        quadratic over its meta-pupil, whose variance, for D_l >> L0, decreases
        as D_l^-2, so the weight decreases as D_l^-6; an oversized meta-pupil
        underestimates the plate-scale prior.

        Args:
            r0, L0 (float): Fried parameter and outer scale [m]
            wfs_type (str): WFS type of reconstruction.<wfs_type> (tt_modes,
                plate_scale_modes, pupil_modes)
            mode_indices, component_indices: as from assemble_interaction_matrices
            verbose (bool): print the prior RMS

        Returns:
            tuple: (prior covariance (n_modes, n_modes), plate-scale coefficients
            c_k or None without pupil_modes)
        """
        recon_params = self._get_recon_params(wfs_type)
        tt_modes = [int(m) for m in recon_params['tt_modes']]
        ps_modes = [int(m) for m in recon_params['plate_scale_modes']]
        pupil_modes = [int(m) for m in (recon_params.get('pupil_modes') or [])]
        col_map = [(jj, mode) for jj, modes in enumerate(mode_indices) for mode in modes]
        n_modes = len(col_map)
        if sorted(tt_modes + ps_modes + pupil_modes) != list(range(n_modes)):
            raise ValueError(f"tt_modes {tt_modes}, plate_scale_modes {ps_modes} and"
                             f" pupil_modes {pupil_modes} must cover each of the {n_modes}"
                             f" columns of the interaction matrix once")
        tq = [col_map[c] for c in tt_modes + pupil_modes]
        ps = [col_map[c] for c in ps_modes]
        if len({jj for jj, _ in tq}) != 1 or len({jj for jj, _ in ps}) != 1 \
                or tq[0][0] == ps[0][0]:
            raise ValueError("tt_modes (and pupil_modes) must be on one DM and"
                             " plate_scale_modes on another one")
        if [m for _, m in tq] != [0, 1] + ([2, 3, 4] if pupil_modes else []) \
                or [m for _, m in ps] != [2, 3, 4]:
            raise ValueError(f"the LO prior needs tip-tilt = modes [0, 1] and pupil and"
                             f" plate-scale modes = modes [2, 3, 4] of their DMs, got"
                             f" {[m for _, m in tq]} and {[m for _, m in ps]}")
        plate_scale_coeff = None
        if pupil_modes:
            plate_scale_coeff = self._plate_scale_coeff(
                mode_indices, component_indices, pupil_modes, ps_modes)

        to_nm2 = (500 / 2 / np.pi) ** 2      # compute_ifs_covmat: rad^2 at 500 nm

        def modes_2d(component_idx, modes):
            dm = self.get_component_params(component_idx, xp_local=np,
                                           float_dtype_local=cpu_float_dtype)
            mask = cpuArray(dm['dm_mask'])
            arr = cpuArray(dm['dm_array'])                       # (pix, pix, n_modes)
            return dm, mask, arr[mask > 0][:, modes].T.astype(np.float64)

        pup_idx = component_indices[tq[0][0]]
        _, pup_mask, pup_modes = modes_2d(pup_idx, [m for _, m in tq])
        D_pup = self._meta_pupil_diameter(self._resolve_component_key('dm', pup_idx),
                                          pup_mask.shape[0])
        C_tq = compute_ifs_covmat(pup_mask, D_pup, pup_modes, r0, L0,
                                  xp=np, dtype=np.float64) * to_nm2

        ps_idx = component_indices[ps[0][0]]
        ps_dm, ps_mask, ps_shapes = modes_2d(ps_idx, [2, 3, 4])
        h_ps = float(ps_dm['dm_height'])
        D_ps = self._meta_pupil_diameter(self._resolve_component_key('dm', ps_idx),
                                         ps_mask.shape[0])
        if h_ps <= 0:
            raise ValueError(f"the plate-scale DM must be in altitude, height {h_ps} m")

        layers = extract_layer_list(self.params)
        if not layers:
            raise ValueError("the LO prior needs the reconstruction layers (layer<i>) of the"
                             " yml for the Cn2 heights")
        weights = compute_layer_weights_from_turbulence(
            self.params, [int(lay['index']) for lay in layers], component_type='layer')
        heights, diameters, C_layers, used_weights = [], [], [], []
        for lay, w in zip(layers, weights):
            if w <= 0 or float(lay['config'].get('height', 0.0)) == 0:
                # no Cn2, or no lever arm: no plate scale
                continue
            D_l = self._meta_pupil_diameter(lay['name'])
            heights.append(float(lay['config'].get('height', 0.0)))
            diameters.append(D_l)
            used_weights.append(w)
            # plate-scale DM mode shapes on a disc of the layer meta-pupil diameter
            C_layers.append(compute_ifs_covmat(ps_mask, D_l, ps_shapes, r0, L0,
                                               xp=np, dtype=np.float64) * to_nm2)

        C_x = assemble_lo_prior(
            n_modes, tt_modes, ps_modes, C_tq, C_layers, used_weights, heights,
            diameters, h_ps, D_ps, pupil_modes=pupil_modes,
            plate_scale_coeff=plate_scale_coeff)
        if verbose:
            print(f"  LO prior RMS [nm]: tip-tilt"
                  f" {np.sqrt(np.diag(C_x)[tt_modes]).round(1)}, plate scale"
                  f" {np.sqrt(np.diag(C_x)[ps_modes]).round(1)}"
                  + (f", pupil {np.sqrt(np.diag(C_x)[pupil_modes]).round(1)}"
                     if pupil_modes else ""))
            print(f"  layers: heights {heights} m, Cn2 weights"
                  f" {np.round(used_weights, 3).tolist()}, meta-pupils"
                  f" {np.round(diameters, 1).tolist()} m")
        return C_x, plate_scale_coeff

    def _plate_scale_coeff(self, mode_indices, component_indices, pupil_modes,
                           plate_scale_modes):
        """
        c_k of the true plate-scale modes (see compute_plate_scale_coeff) for
        columns of the assembled IM: the pupil columns on one DM, the
        plate-scale ones on another, the same absolute modes in the same order.
        """
        col_map = [(jj, mode) for jj, modes in enumerate(mode_indices) for mode in modes]
        bad = [c for c in list(pupil_modes) + list(plate_scale_modes)
               if not 0 <= c < len(col_map)]
        if bad:
            raise ValueError(f"pupil_modes / plate_scale_modes {bad}: the interaction"
                             f" matrix has {len(col_map)} columns")
        pup = [col_map[c] for c in pupil_modes]
        ps = [col_map[c] for c in plate_scale_modes]
        if len({jj for jj, _ in pup}) != 1 or len({jj for jj, _ in ps}) != 1 \
                or pup[0][0] == ps[0][0]:
            raise ValueError(f"pupil_modes {list(pupil_modes)} must be on one DM and"
                             f" plate_scale_modes {list(plate_scale_modes)} on another one")
        if [m for _, m in pup] != [m for _, m in ps]:
            raise ValueError(f"pupil_modes and plate_scale_modes must be the same DM modes"
                             f" in the same order, got {[m for _, m in pup]} and"
                             f" {[m for _, m in ps]}")
        modes = [m for _, m in pup]
        if modes != [2, 3, 4]:
            # SPECULA platescale_coeff and LinearCombination use modes 2-4
            raise ValueError(f"pupil_modes and plate_scale_modes must be the DM modes"
                             f" [2, 3, 4] (focus and astigmatisms), got {modes}")
        pup_dm = self.get_component_params(component_indices[pup[0][0]], xp_local=np,
                                           float_dtype_local=cpu_float_dtype)
        ps_dm = self.get_component_params(component_indices[ps[0][0]], xp_local=np,
                                          float_dtype_local=cpu_float_dtype)
        return compute_plate_scale_coeff(
            cpuArray(pup_dm['dm_array'])[:, :, modes], pup_dm['dm_mask'],
            cpuArray(ps_dm['dm_array'])[:, :, modes], ps_dm['dm_mask'],
            self.pixel_pupil)

    def _reconstructor_filename(self, r0, L0, wfs_type, component_type, slope_method,
                                reconstructor_method, noise_variance=None, C_noise=None,
                                active_wfs_mask=None):
        """File name (with .fits) of the reconstructor saved by
        compute_tomographic_reconstructor."""
        config_name = (os.path.basename(self.params_file).split('.')[0]
                       if isinstance(self.params_file, str) else "config")
        recon_params = self._get_recon_params(wfs_type)

        zenith_suffix = self._zenith_suffix(wfs_type)
        slope_suffix = f"_{slope_method}" if slope_method != 'derivatives' else ""
        method_suffix = {'mmse': "", 'pinv': "_pinv", 'pinv_lo': "_pinvlo",
                         'mmse_lo': "_lo"}[reconstructor_method]
        if reconstructor_method in ('pinv_lo', 'mmse_lo') and \
                recon_params.get('pupil_modes') is not None:
            method_suffix += "_pup"
        if reconstructor_method == 'pinv_lo':
            wfs_weights = recon_params.get('wfs_weights')
            if wfs_weights is not None:
                method_suffix += "_w" + "-".join(f"{w:.3g}" for w in wfs_weights)
        rec_filename = (f"rec_{config_name}_{wfs_type}_{component_type}_"
                        f"r0{r0:.3f}_L0{L0:.1f}{zenith_suffix}{slope_suffix}{method_suffix}")

        # Add noise parameters only for MMSE
        if reconstructor_method in ('mmse', 'mmse_lo'):
            if C_noise is not None:
                rec_filename += "_Cnoise"
            elif noise_variance is None:
                sigma2_in_nm2 = recon_params['sigma2_in_nm2']
                rec_filename += f"_var{_format_sigma2(sigma2_in_nm2, '.3f', '-')}nm2"
            else:
                rec_filename += f"_var{noise_variance:.3f}uSl2"
            if recon_params['noise_elong_model']:
                naThicknessInM = recon_params.get('naThicknessInM', None)
                tGparameter = recon_params.get('tGparameter', None)
                rec_filename += "_el"
                if naThicknessInM is not None and naThicknessInM > 0:
                    rec_filename += f"_Na{naThicknessInM/1000:.1f}km"
                if tGparameter is not None and tGparameter > 0:
                    rec_filename += f"_tg{tGparameter:.2f}"

        # Binary suffix of the active WFSs (multirate LUT)
        if active_wfs_mask is not None:
            binary_str = "".join(["1" if m else "0" for m in active_wfs_mask])
            rec_filename += f"_v{binary_str}"

        return rec_filename + ".fits"

    def _active_slope_rows(self, wfs_type, active_wfs_mask, n_slopes_total):
        """
        Rows of the assembled IM (all the WFSs of the type) of the active WFSs,
        or None when all the WFSs are active.
        """
        if active_wfs_mask is None or all(active_wfs_mask):
            return None
        wfs_list_full = [wfs for wfs in self.wfs_list if wfs_type in wfs['name']]
        if len(active_wfs_mask) != len(wfs_list_full):
            raise ValueError(f"active_wfs_mask {list(active_wfs_mask)} does not fit the"
                             f" {len(wfs_list_full)} {wfs_type.upper()} WFSs")
        if not any(active_wfs_mask):
            raise ValueError("active_wfs_mask: no active WFS")
        # slopes per WFS, as in assemble_interaction_matrices
        n_slopes_list = []
        for wfs in wfs_list_full:
            idx_valid_sa = self.get_wfs_params(wfs_type, int(wfs['index']),
                                               xp_local=np)['idx_valid_sa']
            n_slopes_list.append(0 if idx_valid_sa is None else len(idx_valid_sa) * 2)
        if sum(n_slopes_list) != n_slopes_total:
            raise ValueError(f"{sum(n_slopes_list)} slopes of the {wfs_type.upper()} WFSs,"
                             f" {n_slopes_total} rows in the interaction matrix")
        offsets = np.concatenate([[0], np.cumsum(n_slopes_list)])
        return np.concatenate([np.arange(offsets[i], offsets[i + 1])
                               for i, active in enumerate(active_wfs_mask) if active])

    def compute_multirate_reconstructors(self, r0, L0,
                                         wfs_type='ngs', component_type='dm',
                                         **kwargs):
        """
        Computes all 2^N - 1 reconstruction matrices for multirate dynamic scheduling.
        Generates binary suffixes (e.g., _v101) representing the active WFS tuple.
        Each matrix is computed from the active WFSs only and has the full width
        (all the WFS slopes), with zero columns for the inactive WFSs, as used by
        SPECULA ModalrecMultirate. Use MMSE or pinv_lo: with 'pinv' a subset of
        WFSs can leave modes unseen (e.g. plate scale with 1 NGS), which the
        pseudo-inverse does not cut (pinv_lo keeps only the modes seen).
        """
        wfs_list = [wfs for wfs in self.wfs_list if wfs_type in wfs['name']]
        n_sensors = len(wfs_list)

        results = {}
        # Iterate from 1 to 2^N - 1 (skip 0 which means no sensors)
        for i in range(1, 2**n_sensors):
            # Create boolean mask (e.g. 5 -> '101' -> [True, False, True])
            binary_str = format(i, f'0{n_sensors}b')
            active_mask = [char == '1' for char in binary_str]

            print(f"\n{'#'*70}")
            print(f"COMPUTING LUT MATRIX {i}/{2**n_sensors - 1} | VALIDITY: {binary_str}")
            print(f"{'#'*70}")

            res = self.compute_tomographic_reconstructor(
                r0=r0, L0=L0,
                wfs_type=wfs_type, component_type=component_type,
                active_wfs_mask=active_mask,
                **kwargs
            )
            results[tuple(active_mask)] = res

        return results


    def _load_source_pms(self, output_dir, opt_index, comp_type, comp_list, comp_avail,
                         n_pupil_modes=None):
        """
        Projection matrices of one optical source for all the DMs or all the
        layers, read from their files in output_dir and concatenated along the
        mode axis, in the order of comp_list.

        Args:
            output_dir (str): directory of the PM files
            opt_index (int): index of the optical source
            comp_type (str): 'dm' or 'layer'
            comp_list (list): components, as from extract_dm_list / extract_layer_list
            comp_avail (list): number of modes of each component in its PM file
            n_pupil_modes (int, optional): used for the zero blocks of missing
                layer files

        Returns:
            numpy.ndarray: (sum(comp_avail), n_pupil_modes)

        A missing DM file raises FileNotFoundError; a missing layer file is
        replaced by zeros (with a warning if verbose), as in
        compute_projection_matrix.
        """
        blocks = []
        for comp, avail in zip(comp_list, comp_avail):
            comp_index = comp['index']
            pm_filename = generate_pm_filename(
                self.params, opt_index=opt_index,
                dm_index=comp_index if comp_type == 'dm' else None,
                layer_index=comp_index if comp_type == 'layer' else None
            )
            pm_path = None if pm_filename is None else os.path.join(output_dir, pm_filename)

            if pm_path is None or not os.path.exists(pm_path):
                if comp_type == 'dm':
                    raise FileNotFoundError(f"PM file for opt{opt_index}, dm{comp_index}"
                                            f" not found: {pm_path}")
                if n_pupil_modes is None:
                    raise FileNotFoundError(f"PM file for opt{opt_index}, layer{comp_index}"
                                            f" not found: {pm_path}")
                if self.verbose:
                    print(f"  Warning: PM file for opt{opt_index}, layer{comp_index}"
                          f" not found ({pm_path}), using zeros")
                blocks.append(np.zeros((avail, n_pupil_modes), dtype=cpu_float_dtype))
                continue

            if self.verbose:
                print(f"  Loading opt{opt_index}: {pm_filename}")
            pm = cpuArray(Intmat.restore(pm_path).intmat)
            if pm.shape[0] != avail:
                raise ValueError(f"{pm_filename}: {pm.shape[0]} modes, expected {avail}"
                                 f" (nmodes - start_mode of {comp_type}{comp_index})")
            blocks.append(pm)

        return np.concatenate(blocks, axis=0)

    def compute_tomographic_projection_matrix(self, output_dir=None, save=False,
                                            wfs_type='lgs', verbose=None):
        """
        Compute the tomographic projection matrix following optimal MCAO logic.
        
        Implements the standard MCAO projection:
            P_opt = (P_DM^T @ P_DM + reg_factor*I)^(-1) @ P_DM^T @ P_Layer
        
        This method optimally slices the massive projection matrices by extracting
        only the modes defined in the configuration (e.g., ref_n_modes_layer).
        It bypasses filtered low-order modes (e.g., Tip, Tilt, Focus) during the heavy
        matrix multiplications, and finally restores zero-columns where needed to match 
        the exact dimensions expected by the Real-Time Computer reconstructor.
        
        Args:
            output_dir (str, optional): Directory to store/load PM files.
            save (bool): Whether to save the final tomographic projection matrix to disk.
            wfs_type (str): WFS type ('lgs', 'ngs', 'ref') used to fetch specific
                mode truncation configurations.
            verbose (bool, optional): Override the class's verbose setting.
        
        The PM files of the optical sources are read and used one source at a
        time, so that the PMs of all the sources are never held in memory
        together.

        Returns:
            tuple: (p_opt, pm_full_dm, pm_full_layer, info)
                - p_opt: Final projection matrix (n_dm_modes_target, n_layer_modes_target)
                - pm_full_dm: DM projection matrix of the first optical source,
                  all the DM modes, shape (1, n_dm_modes, n_pupil_modes)
                - pm_full_layer: Layer projection matrix of the first optical
                  source, all the layer modes, shape (1, n_layer_modes, n_pupil_modes)
                - info: dict with computation metadata
        """

        verbose_flag = self.verbose if verbose is None else verbose

        self._monitor.start_section("compute_tomographic_projection_matrix")

        if wfs_type not in ['lgs', 'ngs', 'ref']:
            raise ValueError(f"Invalid wfs_type: {wfs_type}")

        # Use cached regularization factor from initialization
        reg_factor = self.proj_reg_factor

        if verbose_flag:
            print(f"\n{'='*60}")
            print(f"Computing Tomographic Projection Matrix")
            print(f"{'='*60}")
            print(f"  WFS type: {wfs_type.upper()}")
            print(f"  Regularization factor: {reg_factor}")
            print(f"{'='*60}\n")

        if output_dir is None:
            raise ValueError("output_dir must be specified.")

        dm_list = extract_dm_list(self.params)
        layer_list = extract_layer_list(self.params)
        if not dm_list:
            raise ValueError("No DMs found in configuration.")
        if not layer_list:
            raise ValueError("No layers found in configuration.")

        # ==================== 2. EXTRACT TRUNCATION LIMITS ====================
        # Fetch the desired target modes from the YAML configuration
        # Example: ref_n_modes_dm = [50, 45, 48], ref_n_modes_layer = [50, 50, ...]
        truncate_dm_cfg = getattr(self, f"{wfs_type}_n_modes_dm", [])
        truncate_layer_cfg = getattr(self, f"{wfs_type}_n_modes_layer", [])

        # Fetch how many low modes are zero-filtered (e.g., 3 for TTF)
        recon_params = self._get_recon_params(wfs_type)
        n_low_modes_cut = int(recon_params.get('n_low_modes_zero_filt', 0) or 0)

        if verbose_flag:
            print(f"\n  Applying mode truncation for {wfs_type.upper()}:")
            print(f"    Target DM modes per component: {truncate_dm_cfg}")
            print(f"    Target Layer modes per component: {truncate_layer_cfg}")
            if n_low_modes_cut > 0:
                print(f"    Low mode filter active: absolute modes < {n_low_modes_cut}"
                      f" will be skipped in math and padded with zeros.")

        # ==================== 3. SLICE DM PROJECTION MATRIX ====================
        keep_dm_cols = []
        curr_offset = 0
        n_dm_modes_target = 0
        dm_avail = []   # modes of each DM in its PM files

        # Iterate over physically defined DMs
        for i, dm in enumerate(dm_list):
            dm_key = self._resolve_component_key('dm', int(dm['index']))
            avail = self.params[dm_key].get('nmodes') - self.params[dm_key].get('start_mode', 0)
            dm_avail.append(avail)

            # If the configuration list is shorter than physical DMs, extra DMs are ignored (keep=0)
            if truncate_dm_cfg:
                keep = truncate_dm_cfg[i] if i < len(truncate_dm_cfg) else 0
            else:
                keep = avail
                
            if keep > 0:
                keep = min(keep, avail) # Prevent Out-of-Bounds
                keep_dm_cols.extend(range(curr_offset, curr_offset + keep))
                n_dm_modes_target += keep
                
            curr_offset += avail

        keep_dm_cols = np.array(keep_dm_cols, dtype=int)


        # ==================== 4. SLICE LAYER PROJECTION MATRIX ====================
        keep_layer_cols_from_full = []
        map_to_target_cols = []

        curr_full_offset = 0
        curr_target_offset = 0
        n_layer_modes_target = 0
        layer_avail = []   # modes of each layer in its PM files

        # Iterate over physically defined Layers
        for i, layer in enumerate(layer_list):
            layer_key = self._resolve_component_key('layer', int(layer['index']))
            start_mode = self.params[layer_key].get('start_mode', 0)
            avail = self.params[layer_key].get('nmodes') - start_mode
            layer_avail.append(avail)

            # If the configuration list is shorter than physical layers, ignore the rest
            if truncate_layer_cfg:
                keep = truncate_layer_cfg[i] if i < len(truncate_layer_cfg) else 0
            else:
                keep = avail
                
            if keep > 0:
                keep = min(keep, avail)
                n_layer_modes_target += keep

                for local_idx in range(keep):
                    abs_idx = start_mode + local_idx
                    # Keep the mode for heavy calculations ONLY if it's NOT a filtered low-mode
                    if abs_idx >= n_low_modes_cut:
                        # Index in the giant original matrix
                        keep_layer_cols_from_full.append(curr_full_offset + local_idx)
                        # Index in the final compact projection matrix 
                        map_to_target_cols.append(curr_target_offset + local_idx)
                
                curr_target_offset += keep
                
            curr_full_offset += avail

        keep_layer_cols_from_full = np.array(keep_layer_cols_from_full, dtype=int)
        n_layer_modes_full = curr_full_offset

        if len(keep_layer_cols_from_full) == 0 or len(keep_dm_cols) == 0:
             raise ValueError("Mode truncation removed all valid modes from DMs or Layers.")

        if verbose_flag:
            print(f"  DM modes kept: {len(keep_dm_cols)} of {curr_offset}")
            print(f"  Layer modes kept: {len(keep_layer_cols_from_full)} of {n_layer_modes_full}")


        # ==================== 5. EXTRACT OPTICAL SOURCE WEIGHTS ====================
        opt_sources = extract_opt_list(self.params)
        weights_array = np.array([src['config'].get('weight', 1.0) for src in opt_sources])

        n_opt = len(opt_sources)
        total_weight = np.sum(weights_array)

        if n_opt == 0:
            raise ValueError("No optical sources found. Cannot compute projection matrix.")


        # ==================== 6. COMPUTE WEIGHTED COMBINATION ====================
        # One optical source at a time: its DM and layer PMs are read, the
        # target columns are selected and the weighted products are
        # accumulated. The PMs of all the sources are
        # never stacked (they would take tens of GB).
        # The sums and the pseudo-inverse are always computed in float64:
        # tpdm_pdm + reg_factor I is ill-conditioned (MORFEO LGS: cond ~4e4,
        # with a large part of p_opt in its weakest directions), so float32
        # products give p_opt errors up to ~6e-2 on GPU and ~6e-4 on CPU.
        # They are computed on the CPU: on GPUs with slow float64 (e.g. RTX
        # PRO) it takes about the same time, and the GPU memory stays free.
        if verbose_flag:
            print(f"\n{'='*60}")
            print(f"Computing Weighted Combination")
            print(f"{'='*60}")

        tpdm_pdm = np.zeros((len(keep_dm_cols), len(keep_dm_cols)), dtype=np.float64)
        tpdm_pl = np.zeros((len(keep_dm_cols), len(keep_layer_cols_from_full)),
                           dtype=np.float64)

        # Accumulate weighted contributions
        for i, opt_source in enumerate(opt_sources):
            opt_index = opt_source['index']
            pdm_full = self._load_source_pms(output_dir, opt_index, 'dm', dm_list, dm_avail)
            pl_full = self._load_source_pms(output_dir, opt_index, 'layer', layer_list,
                                            layer_avail, n_pupil_modes=pdm_full.shape[1])
            if i == 0:
                # first source only, as (1, n_modes, n_pupil_modes), for display
                n_pupil_modes = pdm_full.shape[1]
                pm_full_dm = pdm_full[np.newaxis]
                pm_full_layer = pl_full[np.newaxis]

            pdm_i = pdm_full[keep_dm_cols].astype(np.float64)
            pl_i = pl_full[keep_layer_cols_from_full].astype(np.float64)
            w = weights_array[i] / total_weight

            tpdm_pdm += pdm_i @ pdm_i.T * w
            tpdm_pl += pdm_i @ pl_i.T * w
            del pdm_full, pl_full, pdm_i, pl_i

            if verbose_flag:
                print(f"  Processed opt{opt_index} (weight={w:.3f})")

        n_dm_sliced_modes = tpdm_pdm.shape[0]

        if verbose_flag:
            print(f"\n  tpdm_pdm shape: {tpdm_pdm.shape} (P_DM^T @ P_DM)")
            print(f"  tpdm_pl shape: {tpdm_pl.shape} (P_DM^T @ P_Layer)")


        # ==================== 7. REGULARIZATION AND PSEUDOINVERSE ====================
        if verbose_flag:
            print(f"\n{'='*60}")
            print(f"Applying Tikhonov Regularization & Pseudoinverse")
            print(f"{'='*60}")

        # Add Tikhonov regularization factor
        tpdm_pdm_reg = tpdm_pdm + reg_factor * np.eye(n_dm_sliced_modes, dtype=np.float64)

        # Compute pseudoinverse
        rcond = 1e-14
        tpdm_pdm_inv = np.linalg.pinv(tpdm_pdm_reg, rcond=rcond)

        if verbose_flag:
            print(f"  Pseudoinverse computed successfully (rcond={rcond})")


        # ==================== 8. ASSEMBLE FINAL PROJECTION MATRIX ====================
        if verbose_flag:
            print(f"\n{'='*60}")
            print(f"Assembling Final Projection Matrix")
            print(f"{'='*60}")
            print(f"  P_opt = (P_DM^T @ P_DM + lambdaI)^(-1) @ P_DM^T @ P_Layer")

        # Compute the math on the compact/sliced arrays
        p_opt_reduced = tpdm_pdm_inv @ tpdm_pl

        # Create the final target matrix. 
        # Its dimensions match the exact output of the MMSE reconstructor.
        p_opt = np.zeros((n_dm_modes_target, n_layer_modes_target), dtype=p_opt_reduced.dtype)

        if n_low_modes_cut > 0:
            # Re-inject the reduced columns into their proper final positions.
            # The columns corresponding to low modes (e.g., TTF) will remain zeros.
            col_indices = np.array(map_to_target_cols)
            p_opt[:, col_indices] = p_opt_reduced
        else:
            # No zero-padding needed
            p_opt = p_opt_reduced
        # computed in float64, returned and saved with the library precision
        p_opt = p_opt.astype(cpu_float_dtype, copy=False)

        if verbose_flag:
            print(f"\n  Tomographic projection matrix successfully computed: {p_opt.shape}")
            print(f"    (n_dm_modes_target, n_layer_modes_target) = "
                  f"({n_dm_modes_target}, {n_layer_modes_target})")


        # ==================== 9. SAVE AND RETURN METADATA ====================
        rec_filename = None
        rec_path = None

        if save and output_dir is not None:
            os.makedirs(output_dir, exist_ok=True)

            if verbose_flag:
                print(f"\n{'='*60}")
                print(f"Saving Results")
                print(f"{'='*60}")

            # Create Recmat object for SPECULA FITS format
            recmat_obj = Recmat(
                recmat=p_opt,
                norm_factor=1.0,
                target_device_idx=self.target_device_idx \
                    if hasattr(self, 'target_device_idx') else None,
                precision=self.precision if hasattr(self, 'precision') else None
            )

            config_name = (os.path.basename(self.params_file).split('.')[0]
                        if isinstance(self.params_file, str) else "config")

            rec_filename = f"rec_{config_name}_tomographic_{wfs_type}_r{reg_factor:.0e}.fits"
            rec_path = os.path.join(output_dir, rec_filename)

            recmat_obj.save(rec_path, overwrite=True)

            if verbose_flag:
                print(f"  Saved tomographic projection matrix (SPECULA format):")
                print(f"    {rec_filename}")
                print(f"    Shape: {p_opt.shape} (n_dm_modes, n_layer_modes)")

            # Save debug NumPy arrays
            np.save(os.path.join(output_dir, "tpdm_pdm.npy"), cpuArray(tpdm_pdm))
            np.save(os.path.join(output_dir, "tpdm_pl.npy"), cpuArray(tpdm_pl))
            np.save(os.path.join(output_dir, "tpdm_pdm_reg.npy"), cpuArray(tpdm_pdm_reg))

            if verbose_flag:
                print(f"\n  Also saved debug matrices (NumPy format):")
                print(f"    - tpdm_pdm.npy, tpdm_pl.npy, tpdm_pdm_reg.npy")

        # Compile final info dictionary with metadata
        info = {
            'wfs_type': wfs_type,
            'n_opt_sources': n_opt,
            'n_dm_modes_target': n_dm_modes_target,
            'n_layer_modes_target': n_layer_modes_target,
            'n_layer_modes_full': n_layer_modes_full,
            'n_low_modes_zero_filt': n_low_modes_cut,
            'n_layer_modes_dropped': n_layer_modes_full - n_layer_modes_target,
            'n_pupil_modes': n_pupil_modes,
            'weights': weights_array,
            'reg_factor': reg_factor,
            'rcond': rcond,
            'rec_filename': rec_filename,
            'rec_path': rec_path
        }

        if verbose_flag:
            print(f"\n{'='*60}")
            print(f"Tomographic Projection Computation Complete")
            print(f"{'='*60}\n")

        self._monitor.end_section()
        return p_opt, pm_full_dm, pm_full_layer, info


    def resource_report(self):
        """Print peak CPU, RAM and GPU usage for each tracked section."""
        self._monitor.report()

    def list_wfs(self):
        """Return a list of all WFS names and types."""
        return [(wfs['name'], wfs['type'], wfs['index']) for wfs in self.wfs_list]


    def list_dm(self):
        """Return a list of all DM names and indices."""
        return [(dm['name'], dm['index']) for dm in self.dm_list]


    def get_source_info(self, wfs_name):
        """Return source info for a given WFS."""
        return extract_source_info(self.params, wfs_name)


    def generate_im_filename(self, wfs_type=None, wfs_index=None,
                            dm_index=None, layer_index=None,
                            slope_method='derivatives',
                            timestamp=False, verbose=False):
        """Generate the interaction matrix filename for a given WFS-DM/Layer combination."""
        return generate_im_filename(
            self.params,
            wfs_type=wfs_type,
            wfs_index=wfs_index,
            dm_index=dm_index,
            layer_index=layer_index,
            slope_method=slope_method,
            timestamp=timestamp,
            verbose=verbose
        )

    def compute_covariance_matrices(self, r0, L0, component_type='layer',
                                    output_dir=None, overwrite=False,
                                    skip_gpu_covariance=False,
                                    verbose=None):
        """
        Compute atmospheric covariance matrices for all components (DMs or layers).
        
        Implements smart caching similar to IDL's ifs_covmat:
        - Generates unique filename based on component parameters, r0, L0
        - Loads from disk if file exists (unless overwrite=True)
        - Computes and saves if file doesn't exist
        - Saves in FITS format (like IDL) for compatibility
        
        Args:
            r0 (float): Fried parameter in meters
            L0 (float): Outer scale in meters
            component_type (str): Type of component ('dm' or 'layer')
            output_dir (str, optional): Directory to save covariance matrices
            overwrite (bool): Whether to overwrite existing files
            skip_gpu_covariance (bool): If True, skip GPU-accelerated covariance computation
            verbose (bool, optional): Override the class's verbose setting
            
        Returns:
            dict: Dictionary with:
                - 'C_atm_blocks': List of covariance matrices for each component
                - 'component_indices': List of component indices
                - 'r0': Fried parameter used
                - 'L0': Outer scale used
                - 'wavelength_nm': wavelength in nm used for conversion
                - 'files': List of file paths (saved or loaded)
        """

        verbose_flag = self.verbose if verbose is None else verbose

        self._monitor.start_section("compute_covariance_matrices")

        # Validate component_type
        if component_type not in ['dm', 'layer']:
            raise ValueError("component_type must be either 'dm' or 'layer'")

        # Get wavelength for conversion nm -> rad^2
        wavelengthInNm = 500.0  # Default
        if 'pyramid' in self.params:
            wavelengthInNm = self.params['pyramid'].get('wavelengthInNm', 500.0)
        elif 'sh' in self.params:
            wavelengthInNm = self.params['sh'].get('wavelengthInNm', 500.0)
        elif 'sh1' in self.params:
            wavelengthInNm = self.params['sh1'].get('wavelengthInNm', 500.0)

        if verbose_flag:
            print(f"\n{'='*60}")
            print(f"Computing Covariance Matrices")
            print(f"{'='*60}")
            print(f"  r0 = {r0} m")
            print(f"  L0 = {L0} m")
            print(f"  Component type: {component_type}")
            print(f"  Wavelength: {wavelengthInNm} nm")
            print(f"{'='*60}\n")

        # Get component list
        if component_type == 'dm':
            component_list = self.dm_list
        else:
            component_list = extract_layer_list(self.params)

        # Set up output directory (use 'ifunc' subdirectory like IDL)
        if output_dir is None:
            output_dir = os.path.join(self.cm.root_dir, 'ifunc')
        os.makedirs(output_dir, exist_ok=True)

        component_indices = []
        C_atm_blocks = []
        cov_files = []

        # ==================== COMPUTE/LOAD EACH COMPONENT ====================
        for idx, comp in enumerate(component_list):
            comp_idx = int(comp['index'])
            component_indices.append(comp_idx)

            if verbose_flag:
                print(f"\n[{idx+1}/{len(component_list)}] Processing {component_type}{comp_idx}...")

            # Modes as a 2D array (n_modes, n_valid_pixels), ALL modes, on
            # the device of the covariance computation: no 3D array, nothing
            # cached (each component is used only once here)
            comp_key = self._resolve_component_key(component_type, comp_idx)
            on_gpu = not skip_gpu_covariance and xp is not np
            dm2d, dm_mask = load_influence_functions(
                self.cm, self.params[comp_key], self.pixel_pupil, verbose=self.verbose,
                full_config=self.params, as_2d=True,
                xp_local=xp if on_gpu else np,
                float_dtype_local=float_dtype if on_gpu else cpu_float_dtype
            )

            component_metadata = self._get_component_generated_metadata(comp_key)

            # Total modes available
            total_modes = dm2d.shape[0]
            pixel_dm = int(component_metadata.get('meta_pupil_pixels', dm_mask.shape[0]))
            meta_pupil_diameter = float(
                component_metadata.get('meta_pupil_diameter_m',
                                       pixel_dm * self.pixel_pitch)
            )

            if verbose_flag:
                print(f"  Total modes available: {total_modes}")
                print(f"  Pixel DM: {pixel_dm}, Meta pupil diameter: {meta_pupil_diameter:.2f} m")

            # ========== GENERATE FILENAME (EXACTLY LIKE IDL) ==========
            cov_filename, base_tag = generate_cov_filename(
                self.params[comp_key], meta_pupil_diameter, r0, L0,
                full_config=self.params
            )
            cov_path = os.path.join(output_dir, cov_filename)
            cov_files.append(cov_path)

            if verbose_flag:
                print(f"  Filename: {cov_filename}")

            # ========== CHECK IF FILE EXISTS ==========
            if os.path.exists(cov_path) and not overwrite:
                if verbose_flag:
                    print(f"  Loading existing: {cov_filename}")

                # Load from FITS
                with fits.open(cov_path) as hdul:
                    C_atm = hdul[0].data.copy()

                if verbose_flag:
                    print(f"    Shape: {C_atm.shape}")

                # Check that loaded covariance has correct shape
                if C_atm.shape[0] > total_modes or C_atm.shape[1] > total_modes:
                    C_atm = C_atm[:total_modes, :total_modes]
                elif C_atm.shape[0] < total_modes or C_atm.shape[1] < total_modes:
                    raise ValueError(
                        f"Loaded covariance matrix shape {C_atm.shape} does not match "
                        f"expected shape ({total_modes}, {total_modes}) for "
                        f"{component_type}{comp_idx}."
                    )

                C_atm_blocks.append(C_atm)
                continue

            # ========== COMPUTE COVARIANCE MATRIX ==========
            if verbose_flag:
                if os.path.exists(cov_path):
                    print(f"  WARNING: File exists but overwrite=True, recomputing...")
                else:
                    print(f"  File not found, computing...")

            if verbose_flag:
                print(f"  Computing covariance matrix...")

            # Compute covariance matrix
            if skip_gpu_covariance:

                # float64 is preferred for this computation,
                # but if there are more than 1m elements in the cube
                # switch to float32 to avoid memory issues
                n_elements = dm2d.shape[0] * dm2d.shape[1]
                cov_float_dtype = np.float64 if n_elements <= 1e6 else np.float32

                C_atm_rad2 = compute_ifs_covmat(
                    cpuArray(dm_mask),
                    meta_pupil_diameter,
                    dm2d,
                    r0,
                    L0,
                    xp=np,
                    dtype=cov_float_dtype,
                    oversampling=2
                )
            else:
                C_atm_rad2 = compute_ifs_covmat(
                    to_xp(xp, dm_mask, dtype=float_dtype),
                    meta_pupil_diameter,
                    to_xp(xp, dm2d, dtype=float_dtype),
                    r0,
                    L0,
                    xp=xp,
                    dtype=float_dtype,
                    oversampling=2
                )

                C_atm_rad2 = cpuArray(C_atm_rad2)

            if verbose_flag:
                print(f"  Covariance computed: {C_atm_rad2.shape}")
                print(f"    RMS (nm):"
                      f" {np.sqrt(np.diag(C_atm_rad2*(500 / 2 / np.pi)**2)).mean():.2f}")
                print(f"    RMS (rad): {np.sqrt(np.diag(C_atm_rad2)).mean():.4f}")

            # ========== SAVE TO FITS (LIKE IDL) ==========
            # IDL: writefits, fileNameCov, turb_covmat
            hdu = fits.PrimaryHDU(cpuArray(C_atm_rad2))
            hdu.header['R0'] = (r0, 'Fried parameter [m]')
            hdu.header['L0'] = (L0, 'Outer scale [m]')
            hdu.header['UNITS'] = ('rad^2', 'Covariance units')
            hdu.header['DIAMM'] = (meta_pupil_diameter, 'Meta pupil diameter [m]')
            hdu.header['WAVELNM'] = (wavelengthInNm, 'Wavelength [nm]')
            hdu.header['STARTMOD'] = (0, 'Covariance includes ALL modes from 0')
            hdu.header['TOTMODES'] = (total_modes, 'Total modes in covariance')
            hdu.header['COMPTAG'] = base_tag  # no comment: long tags exceed the 80-character card
            hdu.header['COMPTYPE'] = (component_type, 'Component type (dm/layer)')
            hdu.header['COMPIDX'] = (comp_idx, 'Component index')

            hdu.writeto(cov_path, overwrite=True)

            if verbose_flag:
                print(f"  Saved to FITS: {cov_filename}")

            C_atm_blocks.append(C_atm_rad2)

            # Release this component's modes before loading the next one:
            # the components have different sizes
            del dm2d, dm_mask
            _release_gpu_memory()

        if verbose_flag:
            print(f"\n{'='*60}")
            print(f"Covariance Computation Complete")
            print(f"{'='*60}")
            print(f"  Components processed: {len(C_atm_blocks)}")
            print(f"  Files in: {output_dir}")
            print(f"{'='*60}\n")

        self._monitor.end_section()
        return {
            'C_atm_blocks': C_atm_blocks,
            'component_indices': component_indices,
            'r0': r0,
            'L0': L0,
            'wavelength_nm': wavelengthInNm,
            'files': cov_files
        }


    def assemble_covariance_matrix(self, C_atm_blocks, component_indices,
                                    mode_indices=None,
                                    wfs_type=None, component_type='layer',
                                    verbose=None, return_inverse=False):
        """
        Assemble the full covariance matrix from individual blocks,
        extracting only the modes specified in mode_indices.
        
        Args:
            C_atm_blocks (list): List of covariance matrices for each component
            component_indices (list): List of component indices
            mode_indices (list, optional): List of mode index arrays for each component.
                                        If None, uses modal_combination.
            wfs_type (str, optional): WFS type for modal_combination lookup
            component_type (str): Type of component ('dm' or 'layer')
            verbose (bool, optional): Override the class's verbose setting
            return_inverse (bool, optional): Whether to return the inverse of the covariance matrix
            
        Returns:
            np.ndarray: Full covariance matrix with selected modes
        """
        verbose_flag = self.verbose if verbose is None else verbose

        self._monitor.start_section("assemble_covariance_matrix")

        # If mode_indices not provided, get from modal_combination
        if mode_indices is None:
            if wfs_type is None:
                raise ValueError("Either mode_indices or wfs_type must be provided")

            modal_key = f'modes_{wfs_type}_{component_type}'
            if ('modal_combination' not in self.params or
                modal_key not in self.params['modal_combination']):
                raise ValueError(f"modal_combination.{modal_key} not found in params")

            modes_config = self.params['modal_combination'][modal_key]
            mode_indices = []

            for i, (comp_idx, n_modes_cfg) in enumerate(zip(component_indices, modes_config)):
                if n_modes_cfg > 0:
                    # Get start_mode
                    comp_key = self._resolve_component_key(component_type, comp_idx)
                    if comp_key in self.params and 'start_mode' in self.params[comp_key]:
                        start_mode = self.params[comp_key]['start_mode']
                    else:
                        start_mode = 0

                    n_total = C_atm_blocks[i].shape[0]
                    mode_indices.append(list(range(start_mode, n_total)))
                else:
                    mode_indices.append([])

            if verbose_flag:
                print(f"Using modal_combination: {modal_key}")
                print(f"  Mode counts: {modes_config}")

        # ==================== COMPUTE WEIGHTS FROM ATMOSPHERIC PROFILE ====================
        weights = compute_layer_weights_from_turbulence(
            self.params,
            component_indices,
            component_type=component_type,
            verbose=verbose_flag
        )

        # A component with modes and no Cn2 (no turbulence height nearer to it
        # than to another component) has a null covariance block: its inverse
        # would be the pseudo-inverse 0, i.e. an infinite prior variance and an
        # unregularized MMSE on its modes.
        no_cn2 = [i for i, (mi, w) in enumerate(zip(mode_indices, weights))
                  if len(mi) > 0 and w <= 0]
        if no_cn2:
            comp_heights = [self.params.get(f'{component_type}{idx}', {}).get('height')
                            for idx in component_indices]
            main_params = self.params.get('main', {})
            airmass = 1.0 / np.cos(np.deg2rad(float(main_params.get('zenithAngleInDeg', 0.0)
                                                    or 0.0)))
            turb_heights = np.asarray(self.params['atmo']['heights'], dtype=float) * airmass
            names = [f'{component_type}{component_indices[i]}' for i in no_cn2]
            raise ValueError(
                f"No Cn2 weight for {names}: no turbulence layer is nearer to them than to"
                f" another {component_type}, so their covariance is null and the MMSE has no"
                f" prior on their modes.\n"
                f"  {component_type} heights [m]: {comp_heights}\n"
                f"  weights: {np.round(weights, 4).tolist()}\n"
                f"  turbulence heights (airmass-scaled) [m]: {np.round(turb_heights, 1).tolist()}\n"
                f"Use an atmo profile with turbulence near every reconstructed {component_type}"
                f" (e.g. the full Cn2 profile for the calibration, a reduced one via an override"
                f" for the simulation) or reconstruct on fewer {component_type}s.")

        # Calculate total modes
        total_modes = sum(len(mi) for mi in mode_indices)

        if verbose_flag:
            print(f"\nAssembling covariance matrix:")
            print(f"  Components: {component_indices}")
            print(f"  Modes per component: {[len(mi) for mi in mode_indices]}")
            print(f"  Total modes: {total_modes}")
            print(f"  Cn2 weights: {weights}")

        # Initialize full covariance matrix
        C_atm_full = np.zeros((total_modes, total_modes), dtype=cpu_float_dtype)

        # Conversion factor (nm to rad^2 at 500nm)
        conversion_factor = (500 / 2 / np.pi) ** 2

        # Fill the blocks
        current_idx = 0
        for i, (C_atm_block, modes, weight) in enumerate(zip(C_atm_blocks, mode_indices, weights)):
            if len(modes) == 0:
                continue

            # Extract the sub-block for selected modes
            # C_atm_block has shape (n_total_modes, n_total_modes)
            # We want to extract modes[i] × modes[j]
            valid_modes = [m for m in modes if m < C_atm_block.shape[0]]
            if len(valid_modes) == 0:
                if verbose_flag:
                    print(f"  Warning: No valid modes for component {i+1} (requested:"
                          f" {modes}, available: {C_atm_block.shape[0]}) -- skipping.")
                continue

            idx_modes = np.ix_(valid_modes, valid_modes)
            try:
                C_atm_sub = C_atm_block[idx_modes]
            except IndexError:
                print(f"Error extracting modes for component {i+1}:")
                print(f"  Available modes: {C_atm_block.shape[0]}")
                print(f"  Requested modes: {valid_modes}")
                raise

            # Place in full matrix
            idx_full = slice(current_idx, current_idx + len(valid_modes))
            if return_inverse:
                # Cholesky inverse on the compute device (pinv if it fails)
                C_atm_full[idx_full, idx_full] = cpuArray(
                    invert_spd(C_atm_sub * weight * conversion_factor, xp=xp))
            else:
                C_atm_full[idx_full, idx_full] = C_atm_sub * weight * conversion_factor

            if verbose_flag:
                print(f"  Component {i+1}: modes {valid_modes[0]}-{valid_modes[-1]} -> "
                    f"full matrix [{current_idx}:{current_idx + len(valid_modes)}]")

            current_idx += len(valid_modes)

        if verbose_flag:
            print(f"\n  Full covariance matrix assembled: {C_atm_full.shape}")

        self._monitor.end_section()
        return C_atm_full

    def _build_elongated_noise_covariance(self, wfs_type,
                                          verbose=False, to_host=True):
        """
        Build noise covariance matrix considering LGS spot elongation.
        
        Uses calc_noise_cov_elong from SPECULA to compute per-WFS covariance,
        then assembles into block-diagonal structure.
        
        Args:
            wfs_type (str): WFS type ('lgs')
            verbose (bool): Whether to print information
            to_host (bool): If False, the full matrix is assembled on the
                compute device (only the per-WFS blocks are copied there)

        Returns:
            np.ndarray: Full noise covariance matrix (inverse), xp array if
                to_host is False
        """

        params = self.params
        main_params = params['main']

        if wfs_type != 'lgs':
            raise ValueError(f"Invalid wfs_type: {wfs_type}")
        else:
            recon_params = self.lgs_recon_params

        # Get common parameters
        diameter_in_m = main_params['pixel_pupil'] * main_params['pixel_pitch']
        zenith_angle_in_deg = main_params.get('zenithAngleInDeg', 0.0)

        # Global parameters for LGS
        na_thickness_in_m = recon_params['naThicknessInM']
        t_g_parameter = recon_params['tGparameter']

        # Auto-detect number of WFS from configuration
        n_wfs = self._count_wfs(wfs_type)

        # Get actual number of slopes per WFS
        n_slopes_list = []
        for i in range(n_wfs):
            wfs_params_i = self.get_wfs_params(wfs_type, i+1, xp_local=np)
            if wfs_params_i['idx_valid_sa'] is not None:
                n_slopes_this_wfs = len(wfs_params_i['idx_valid_sa']) * 2
            else:
                n_slopes_this_wfs = wfs_params_i['wfs_nsubaps']**2 * 2
            n_slopes_list.append(n_slopes_this_wfs)

        # Initialize full covariance matrix with correct total size
        n_slopes_total = sum(n_slopes_list)
        xp_full = np if to_host else xp
        C_noise_inv_full = xp_full.zeros((n_slopes_total, n_slopes_total), dtype=cpu_float_dtype)

        for i in range(n_wfs):
            wfs_params = self.get_wfs_params(wfs_type, i+1, xp_local=np)

            # --- Get launcher info for this LGS ---
            h_in_m = None
            launcher_coord_in_m = None
            spot_size_arcsec = None
            launcher_absolute = False

            # Find the launcher reference from sh_lgsN
            wfs_key = f'sh_{wfs_type}{i+1}'
            if wfs_key in params:
                wfs_config = params[wfs_key]
                launcher_ref = wfs_config.get('laser_launch_tel_ref', None)
                # if not defined, try fallback launcherN
                if launcher_ref is None:
                    # fallback launcher reference
                    for fallback in (f'launcher{i+1}', f'launcherpos{i+1}', f'launcherPos{i+1}'):
                        if fallback in params:
                            launcher_ref = fallback
                            print(f"Warning: Using deprecated launcher reference"
                                  f" '{fallback}' for WFS {i+1}")
                            break
                    if launcher_ref is None:
                        raise ValueError(f"Launcher reference not defined for"
                                         f" WFS {i+1} ({wfs_type})")
                if launcher_ref and launcher_ref in params:
                    launcher = params[launcher_ref]
                    # Position
                    launcher_coord_in_m = launcher.get('tel_position', launcher.get('position'))
                    # Altitude (beacon focus)
                    h_in_m = launcher.get('beacon_focus', None)
                    # Spot size (arcsec)
                    spot_size_arcsec = launcher.get('spot_size', launcher.get('sizeArcsec', None))
                    # Position in the telescope frame (SPECULA LaserLaunchTelescope)
                    launcher_absolute = bool(launcher.get('absolute_coordinates', False))

            if launcher_coord_in_m is None:
                raise ValueError(f"Launcher position not defined for WFS {i+1} ({wfs_type})")

            if spot_size_arcsec is None:
                raise ValueError(f"Spot size not defined for WFS {i+1} ({wfs_type})")

            # Keep h_in_m as the zenith altitude. calc_noise_cov_elong()
            # applies the zenith/airmass correction internally.
            if h_in_m is None:
                h_in_m = 90000.0

            # Get WFS-specific parameters
            n_sub_aps = wfs_params['wfs_nsubaps']
            sub_aps_fov = wfs_params['wfs_fov_arcsec']
            idx_valid_sa = wfs_params['idx_valid_sa']

            # Get sigma2 in nm^2 (one per WFS; a scalar is the same for all)
            sigma2_nm2 = float(_sigma2_per_wfs(recon_params['sigma2_in_nm2'],
                                               n_wfs, wfs_type)[i])

            # Convert to slope units (same as diagonal model)
            wfs_config = params[f'sh_{wfs_type}{i+1}']
            sa_side_in_m = diameter_in_m / n_sub_aps
            subap_npx = wfs_config.get('subap_npx', wfs_config.get('sensor_npx'))
            sensor_fov = wfs_config['sensor_pxscale'] * subap_npx

            rad2arcsec = 3600. * 180. / np.pi
            sigma2_in_arcsec2 = sigma2_nm2 / (1./rad2arcsec * sa_side_in_m / 4. * 1e9)**2
            sigma_noise2 = sigma2_in_arcsec2 * 1./(sensor_fov/2.)**2

            # Convert idx_valid_sa to 1D indices
            if idx_valid_sa is not None and hasattr(idx_valid_sa, "ndim") \
                and idx_valid_sa.ndim == 2 and idx_valid_sa.shape[0] > 0:
                # Convert 2D indices to 1D
                sub_aps_index = np.ravel_multi_index(
                    (idx_valid_sa[:, 0], idx_valid_sa[:, 1]),
                    (n_sub_aps, n_sub_aps)
                )
            elif idx_valid_sa is not None:
                sub_aps_index = idx_valid_sa
            else:
                print(f"  WARNING: idx_valid_sa is None or empty for WFS {i+1}"
                      f" ({wfs_type}), using all subaps.")
                sub_aps_index = np.arange(n_sub_aps * n_sub_aps)

            sh_spot_fwhm = float(spot_size_arcsec)

            if verbose:
                print(f"\n  WFS {i+1}/{n_wfs}:")
                print(f"    N subapertures: {n_sub_aps}x{n_sub_aps}")
                print(f"    Valid subapertures: {len(sub_aps_index)}")
                print(f"    FOV: {sub_aps_fov:.2f} arcsec")
                print(f"    Spot FWHM: {sh_spot_fwhm:.2f} arcsec")
                print(f"    Noise variance: {sigma_noise2:.2e}")
                print(f"    Launcher position: {launcher_coord_in_m}")
                print(f"    LGS altitude: {h_in_m}")
                print(f"    Zenith angle: {zenith_angle_in_deg} deg")
                print(f"    Na layer thickness (FWHM): {na_thickness_in_m}")
                print(f"    tGparameter: {t_g_parameter}")

            # A launcher in the telescope frame is rotated into the frame of
            # this WFS, as the SPECULA SH does with its rotAnglePhInDeg.
            # Otherwise its position is already in the WFS frame.
            rotation_kwargs = {}
            if launcher_absolute:
                if 'wfs_rotation_in_deg' not in inspect.signature(calc_noise_cov_elong).parameters:
                    raise ValueError(
                        f"Launcher of WFS {i+1} ({wfs_type}) has absolute_coordinates: it needs"
                        " a SPECULA version whose calc_noise_cov_elong() accepts"
                        " wfs_rotation_in_deg (SPECULA #892)")
                rotation_kwargs['wfs_rotation_in_deg'] = float(
                    wfs_config.get('rotation', wfs_config.get('rotAnglePhInDeg', 0.0)))
                if verbose:
                    print(f"    Launcher in the telescope frame, WFS rotation:"
                          f" {rotation_kwargs['wfs_rotation_in_deg']} deg")

            # Call calc_noise_cov_elong
            try:
                C_noise_inv_wfs = calc_noise_cov_elong(
                    diameter_in_m=diameter_in_m,
                    zenith_angle_in_deg=zenith_angle_in_deg,
                    na_thickness_in_m=na_thickness_in_m,
                    launcher_coord_in_m=launcher_coord_in_m,
                    sub_aps_index=sub_aps_index,
                    n_sub_aps=n_sub_aps,
                    sub_aps_fov=sub_aps_fov,
                    sh_spot_fwhm=sh_spot_fwhm,
                    sigma_noise2=sigma_noise2,
                    t_g_parameter=t_g_parameter,
                    h_in_m=h_in_m,
                    user_pofile_xy=None,
                    theta=None,
                    only_diag=False,
                    eta_is_not_one=False,
                    display=False,
                    **rotation_kwargs
                )

                if verbose:
                    print(f"    Elongated covariance computed: {C_noise_inv_wfs.shape}")
                    print(f"    Condition number: {np.linalg.cond(C_noise_inv_wfs):.2e}")

            except Exception as e:
                raise RuntimeError(
                    f"calc_noise_cov_elong failed for WFS {i+1} ({wfs_type}): {e}"
                ) from e

            # Insert into full matrix (block diagonal)
            if i == 0:
                start_idx = 0
            else:
                start_idx = sum(n_slopes_list[:i])
            end_idx = start_idx + C_noise_inv_wfs.shape[0]

            C_noise_inv_full[start_idx:end_idx, start_idx:end_idx] = \
                C_noise_inv_wfs if to_host else to_xp(xp, C_noise_inv_wfs)

        if verbose:
            print(f"\n  Full elongated C_noise^(-1) assembled: {C_noise_inv_full.shape}")
            diag_full = cpuArray(C_noise_inv_full.diagonal())
            print(f"  Min/Max diagonal: {np.min(diag_full):.2e} / "
                f"{np.max(diag_full):.2e}")

        return C_noise_inv_full

    def build_noise_covariance(self, wfs_type='lgs', n_wfs=None,
                            n_slopes_total=None, noise_variance=None,
                            C_noise=None, use_elongation=False,
                            active_wfs_mask=None, return_diagnostics=False,
                            verbose=None, to_host=True):
        """
        Build noise covariance matrix with multiple strategies:
        1. Use provided C_noise (highest priority)
        2. Use provided noise_variance (scalar or array)
        3. Compute from sigma2_in_nm2 with illumination weighting
        4. Optionally use elongated spot model for LGS
        
        Args:
            wfs_type (str): Type of WFS ('lgs', 'ngs', 'ref')
            n_wfs (int, optional): Number of WFS. Auto-detected if None.
            n_slopes_total (int, optional): Total number of slopes in assembled IM
            noise_variance (float or array, optional): Noise variance per WFS
            C_noise (np.ndarray, optional): Pre-computed full noise covariance matrix
            use_elongation (bool): Whether to use elongated spot model for LGS
            active_wfs_mask (array-like, optional): Mask to indicate active WFS
            return_diagnostics (bool): If True, also return debug diagnostics dict
            verbose (bool, optional): Override the class's verbose setting
            to_host (bool, optional): If True (default), the matrix is a numpy
                array; if False it is on the compute device (xp array). With the
                elongation model it is then assembled there directly.

        Returns:
            np.ndarray or tuple: Noise covariance matrix (inverse, ready for MMSE),
                optionally ``(C_noise_inv, diagnostics)`` when ``return_diagnostics=True``
            
        Raises:
            ValueError: If insufficient information provided
        """
        verbose_flag = self.verbose if verbose is None else verbose

        self._monitor.start_section("build_noise_covariance")
        try:
            result = self._build_noise_covariance_impl(
                verbose_flag, wfs_type, n_wfs, n_slopes_total,
                noise_variance, C_noise, use_elongation,
                active_wfs_mask, return_diagnostics, to_host
            )
            if to_host:
                return result
            # the elongation model is already on the device: to_xp is a no-op there
            if return_diagnostics:
                return to_xp(xp, result[0]), result[1]
            return to_xp(xp, result)
        finally:
            self._monitor.end_section()

    def _build_noise_covariance_impl(
            self, verbose_flag, wfs_type, n_wfs, n_slopes_total,
            noise_variance, C_noise, use_elongation,
            active_wfs_mask, return_diagnostics, to_host=True):

        if verbose_flag:
            print(f"\n{'='*60}")
            print(f"Building Noise Covariance Matrix")
            print(f"{'='*60}")
            print(f"  WFS type: {wfs_type}")
            print(f"  Use elongation: {use_elongation}")

        # ==================== CASE 1: C_NOISE PROVIDED ====================
        if C_noise is not None:
            if verbose_flag:
                print(f"  Using provided C_noise: {C_noise.shape}")

            # Ensure correct dtype without unnecessary 5.7 GB copy if already matching
            C_noise = np.asarray(C_noise, dtype=cpu_float_dtype)

            if verbose_flag:
                print(f"{'='*60}\n")

            if return_diagnostics:
                return C_noise, {'illumination_concat': None}
            return C_noise

        # ==================== GET N_WFS AND N_SLOPES ====================
        wfs_list_full = [wfs for wfs in self.wfs_list if wfs_type in wfs['name']]
        if active_wfs_mask is not None:
            active_indices = [i for i, mask in enumerate(active_wfs_mask) if mask]
        else:
            active_indices = list(range(len(wfs_list_full)))

        if n_wfs is None:
            n_wfs = len(active_indices)

        if n_slopes_total is None:
            raise ValueError("n_slopes_total must be provided if C_noise is not given")
        n_slopes_total = int(n_slopes_total)
        if n_slopes_total <= 0:
            raise ValueError(f"n_slopes_total must be > 0, got {n_slopes_total}")

        if verbose_flag:
            print(f"  Number of {wfs_type.upper()} WFS: {n_wfs}")
            print(f"  Total slopes: {n_slopes_total}")

        # ==================== CASE 2: USER-PROVIDED NOISE_VARIANCE ====================
        if noise_variance is not None:
            if verbose_flag:
                print(f"  Using provided noise_variance")

            if np.isscalar(noise_variance):
                # Scalar variance: apply to all slopes
                C_noise_inv = np.eye(n_slopes_total, dtype=cpu_float_dtype) / noise_variance

                if verbose_flag:
                    print(f"    Scalar variance: {noise_variance:.2e}")
            else:
                # Array variance: one per slope
                noise_variance = np.array(noise_variance, dtype=cpu_float_dtype)

                if len(noise_variance) != n_slopes_total:
                    raise ValueError(f"Length of noise_variance ({len(noise_variance)}) "
                                f"does not match n_slopes ({n_slopes_total})")

                C_noise_inv = np.diag(1.0 / noise_variance)

                if verbose_flag:
                    print(f"    Array variance: min={np.min(noise_variance):.2e}, "
                        f"max={np.max(noise_variance):.2e}")

            if verbose_flag:
                print(f"  C_noise built: {C_noise_inv.shape}")
                print(f"{'='*60}\n")

            if return_diagnostics:
                return C_noise_inv, {'illumination_concat': None}
            return C_noise_inv

        # ==================== COMPUTE ILLUMINATION (ALWAYS NEEDED) ====================
        if verbose_flag:
            print(f"  Computing subaperture illumination...")

        n_slopes_list = []
        illumination_list = []

        for i, original_idx in enumerate(active_indices):
            actual_wfs_idx = int(wfs_list_full[original_idx]['index'])
            wfs_params_i = self.get_wfs_params(wfs_type, actual_wfs_idx, xp_local=np)

            if wfs_params_i['idx_valid_sa'] is not None:
                n_slopes_this_wfs = len(wfs_params_i['idx_valid_sa']) * 2
            else:
                n_slopes_this_wfs = 0

            n_slopes_list.append(n_slopes_this_wfs)

            if n_slopes_this_wfs > 0:
                # Pass idx_valid_sa in its native 2D [[col, row]] format with
                # specula_convention=True. The 1D conversion path indexes into
                # a row-major flattened array using col-major indices → wrong.
                illumination = synim.compute_subaperture_illumination(
                    pup_mask=self.pup_mask,
                    wfs_nsubaps=wfs_params_i['wfs_nsubaps'],
                    wfs_rotation=wfs_params_i['wfs_rotation'],
                    wfs_translation=wfs_params_i['wfs_translation'],
                    wfs_magnification=wfs_params_i['wfs_magnification'],
                    idx_valid_sa=wfs_params_i['idx_valid_sa'],
                    verbose=False,
                    specula_convention=True
                )
                # fill with 1e-6 to avoid division by zero
                illumination[illumination < 1e-6] = 1e-6
                # one weight per slope: the slopes of a WFS are two blocks,
                # all the subapertures of one axis and then all of the other
                # (as in the interaction matrices and calc_noise_cov_elong),
                # not interleaved, so the weights are tiled, not repeated
                illumination_list.append(np.tile(illumination, 2).astype(cpu_float_dtype))

                if verbose_flag:
                    print(f"    WFS {i+1}: {n_slopes_this_wfs} slopes, "
                        f"illumination [{np.min(illumination):.2f}, {np.max(illumination):.2f}]")
            else:
                illumination_list.append(np.array([], dtype=cpu_float_dtype))

        if illumination_list:
            illumination_concat = np.concatenate(illumination_list).astype(cpu_float_dtype)
        else:
            illumination_concat = np.array([], dtype=cpu_float_dtype)

        # ==================== CASE 3: ELONGATION MODEL (LGS) ====================
        use_elong = use_elongation and wfs_type == 'lgs'

        if use_elong:
            if verbose_flag:
                print(f"  Using elongated spot noise covariance model")

            # Get n_slopes_per_wfs for elongation computation
            n_slopes_list = []
            for i in range(n_wfs):
                wfs_params = self.get_wfs_params(wfs_type, i+1, xp_local=np)
                if wfs_params['idx_valid_sa'] is not None:
                    n_slopes = len(wfs_params['idx_valid_sa']) * 2
                else:
                    n_slopes = wfs_params['wfs_nsubaps']**2 * 2
                n_slopes_list.append(n_slopes)

            C_noise_inv = self._build_elongated_noise_covariance(
                wfs_type=wfs_type,
                verbose=verbose_flag,
                to_host=to_host
            )

            # scale by illumination: diag(illumination) @ C_noise_inv, as a
            # row scaling in place (same values, no dense n_slopes^3 product
            # and no second n_slopes x n_slopes array)
            illum = illumination_concat if to_host else to_xp(xp, illumination_concat)
            C_noise_inv *= illum[:, None]

            if verbose_flag:
                diag_vals = cpuArray(C_noise_inv.diagonal())
                non_zero = diag_vals[diag_vals > 0]
                if len(non_zero) > 0:
                    print(f"\n  Noise covariance (inverse) built: {C_noise_inv.shape}")
                    print(f"    Precision range: [{np.min(non_zero):.2e}, {np.max(non_zero):.2e}]")
                    print(f"    Variance range: [{1/np.max(non_zero):.2e}, {1/np.min(non_zero):.2e}]")
                print(f"{'='*60}\n")

            if return_diagnostics:
                return C_noise_inv, {'illumination_concat': illumination_concat}
            return C_noise_inv

        # ==================== CASE 4: DIAGONAL MODEL ====================
        if verbose_flag:
            print(f"\n  Using diagonal noise model with illumination weighting")

        # Subaperture size and field of view of each active WFS (they can differ,
        # e.g. 1x1 and 2x2 NGS WFSs)
        params = self.params
        sa_side_in_m = []
        sensor_fov = []
        for original_idx in active_indices:
            wfs_entry = wfs_list_full[original_idx]
            # the yml key (e.g. 'sh_ngs' for a single WFS), else sh_<type><index>
            wfs_key = wfs_entry['name'] if wfs_entry['name'] in params \
                else f"sh_{wfs_type}{int(wfs_entry['index'])}"
            wfs_params = params[wfs_key]
            sa_side_in_m.append(params['main']['pixel_pupil'] *
                                params['main']['pixel_pitch'] /
                                wfs_params['subap_on_diameter'])
            subap_npx = wfs_params.get('subap_npx', wfs_params.get('sensor_npx'))
            if subap_npx is None:
                raise KeyError(f"Neither 'subap_npx' nor 'sensor_npx' found "
                               f"in params['{wfs_key}']")
            sensor_fov.append(wfs_params['sensor_pxscale'] * subap_npx)
        sa_side_in_m = np.array(sa_side_in_m)
        sensor_fov = np.array(sensor_fov)
        rad2arcsec = 3600. * 180. / np.pi

        # Convert sigma2_in_nm2 to slope units
        if wfs_type == 'lgs':
            recon_params = self.lgs_recon_params
        elif wfs_type == 'ngs':
            recon_params = self.ngs_recon_params
        elif wfs_type == 'ref':
            recon_params = self.ref_recon_params
        else:
            raise ValueError(f"Invalid wfs_type: {wfs_type}")
        # one sigma2 per WFS of the type (a scalar is the same for all)
        sigma2_per_wfs = _sigma2_per_wfs(recon_params['sigma2_in_nm2'],
                                         len(wfs_list_full), wfs_type)[active_indices]

        sigma2_in_arcsec2 = sigma2_per_wfs / (1./rad2arcsec * sa_side_in_m / 4. * 1e9)**2
        sigma2_in_slope = sigma2_in_arcsec2 * 1./(sensor_fov/2.)**2

        # one value per slope: each WFS block has n_slopes_list[i] slopes
        base_noise_variance = np.repeat(sigma2_in_slope, n_slopes_list).astype(cpu_float_dtype)

        if verbose_flag:
            print(f"    sigma2_in_nm2: {_format_sigma2(recon_params['sigma2_in_nm2'])}")
            print(f"    Base noise variance (fully illuminated):"
                  f" {_format_sigma2(list(sigma2_in_slope))}")

        # Inverse of noise covariance matrix
        C_noise_inv = np.zeros((n_slopes_total, n_slopes_total), dtype=cpu_float_dtype)

        if illumination_list:
            if illumination_concat.size != n_slopes_total:
                # np.fill_diagonal would repeat a shorter vector
                raise ValueError(f"{illumination_concat.size} noise variances for"
                                 f" {n_slopes_total} slopes")
            final_noise_variance = base_noise_variance / illumination_concat
            # Assign directly to diagonal
            np.fill_diagonal(C_noise_inv, 1 / final_noise_variance)

        if verbose_flag:
            diag_vals = np.diag(C_noise_inv)
            non_zero = diag_vals[diag_vals > 0]
            if len(non_zero) > 0:
                print(f"\n  Noise covariance (inverse) built: {C_noise_inv.shape}")
                print(f"    Precision range: [{np.min(non_zero):.2e}, {np.max(non_zero):.2e}]")
                print(f"    Variance range: [{1/np.max(non_zero):.2e}, {1/np.min(non_zero):.2e}]")
            print(f"{'='*60}\n")

        if return_diagnostics:
            return C_noise_inv, {'illumination_concat': illumination_concat}
        return C_noise_inv
