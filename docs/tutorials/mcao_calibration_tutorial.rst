.. _morfeo_workflow:
.. _mcao_calibration_tutorial:

===========================================================================
Calibrating an MCAO System with SynIM: The MORFEO Methodology
===========================================================================

Introduction
============

Calibrating a Multi-Conjugate Adaptive Optics (MCAO) system for an Extremely Large Telescope (ELT) is one of the most challenging tasks in modern astronomy. MORFEO (Multi-conjugate Adaptive Optics Relay For ELT Observations) is a major scale-up from previous systems, with 12 wavefront sensors (WFSs), 3 deformable mirrors (DMs), and more than 6,000 controlled actuators.

This tutorial explains the calibration logic and the sequence of mathematical products required to close the loop with SynIM and SPECULA.

.. note::
   This is a **methodology tutorial**, not a usage guide for ``run_calib_workflow_morfeo.py``.
   That script can be used as a reference implementation of the same sequence, but the goal here is to let you implement your own calibration files/scripts for complex MCAO systems.

   The scripts below are kept self-contained, so they differ from the workflow in a few points:

   * they set the system parameters (pupil sampling, DM and layer altitudes, actuators, r0, L0) directly in the code, while the workflow reads all of them from the simulation YAML, using a SynIM-only ``calibration`` section for those that are not SPECULA parameters;
   * they leave some file names and YAML updates to you, while the workflow names the products, creates the ``rec/`` and ``im/`` links and writes the calibrated YAML.

   The calibration products and the order of the steps are the same.
   
   The slope computation method used in the examples and highly recommended for all ELT-scale systems is **'derivatives'**. 
   
   While SynIM supports dual slope-computation engines, they model the sensor physics differently:
   
   * **'derivatives' (Default & Recommended)**: Computes local gradients using finite differences and averages them over the subaperture. Thanks to SynIM strict sub-pixel geometric alignment during spatial resampling, this method natively absorbs the diffractive effects and cross-talk of real Shack-Hartmann sensors. It provides superior physical fidelity and resilience, especially for high-spatial-frequency modes.
   * **'telsum'**: Uses a boundary-driven telescoping sum to evaluate the exact phase difference strictly at the subaperture edges. While mathematically exact for purely geometric boundaries, it struggles to map the continuous diffractive reality of the physical wavefront sensor compared to the aligned numerical derivatives.
   
   Because of this, the 'derivatives' engine guarantees both a significantly more accurate slope estimation and a substantial computational speed-up on GPU.

1. Theoretical Framework: The Three WFS Groups
==============================================

To deliver high and uniform wavefront correction across the science field of view, MORFEO uses a split-tomography approach, dividing sensing into three WFS groups:

* **Laser Guide Star (LGS) WFSs:** Six Shack-Hartmann sensors on sodium return, used as the primary high-order turbulence sensors.
* **Low-Order (LO) WFSs (NGS):** Three infrared sensors on Natural Guide Stars, used for global low-order terms (tip, tilt, and average focus control).
* **Reference (REF) WFSs (NGS):** Three visible/near-infrared truth sensors, run at low bandwidth to detrend pseudo-static aberrations and compensate LGS sensing artifacts (for example truncation and NCPA effects).

The LGS Filtering Challenge
---------------------------
On an ELT, the conversion from sodium-layer altitude variation to focus aberration is very large. Sodium dynamics can dominate the atmospheric focus signal.

Because of this, **MORFEO uses LGS measurements only for modes above tip-tilt-focus**. Tip, tilt, and focus are filtered out of the LGS path, while NGS-based channels provide robust low-order estimation.

2. Preparing the SPECULA Configuration
======================================

Before generating matrices with SynIM, your base SPECULA YAML (for example ``params_morfeo_simplified.yml``) must include MCAO-specific calibration sections.

Virtual DMs (Atmospheric Layers)
--------------------------------
Tomographic reconstruction requires estimating turbulence at multiple altitudes. In SPECULA, these are represented as virtual DMs (``layer1``, ``layer2``, ...). SynIM uses them to generate altitude-specific interaction matrices.

.. code-block:: yaml

    # Example from params_morfeo_simplified.yml
    layer1:
      class: 'DM'
      simul_params_ref: 'main'
      height: 0

    layer2:
      class: 'DM'
      simul_params_ref: 'main'
      height: 2000
    
    # ... additional layers up to the maximum sensing altitude (e.g., 22000 m)

Influence Functions and Modal Bases
-----------------------------------
Before interaction-matrix generation, ensure each physical DM and each virtual layer has:

* an influence-function object,
* an ``m2c_object``,
* a consistent ``nmodes`` value.

Without this step, matrix dimensions in the later calibration chain can become inconsistent.

Reconstruction Parameters
-------------------------
Define the parameters needed for minimum-mean-square-error (MMSE) reconstructors, including noise models and mode selection for each loop.

.. code-block:: yaml

    reconstruction:
      lgs:
        sigma2inNm2: 2e4
        noise_elong_model: false
        naThicknessInM: 10000.0
        tGparameter: 0.5
      ngs:
        sigma2inNm2: 1e4
      ref:
        sigma2inNm2: 1.11e5
      
      # Modes to use for NGS reconstruction (tip-tilt/focus split on DMs)
      ngs_n_modes_dm:  [2, 0, 3]
      
      # Modes to use for REF reconstruction (truth sensing)
      ref_n_modes_dm:  [50, 45, 48]

In the ``lgs``, ``ngs`` and ``ref`` sub-sections, ``sigma2inNm2`` can also be
a list with one value per WFS of the type, in the WFS order (``sh_ngs1``,
``sh_ngs2``, ...), e.g. NGSs of different magnitudes:
``sigma2inNm2: [1e4, 1e4, 4e4]``; a scalar is the same for all the WFSs. It is
not used when ``noise_variance`` or ``C_noise`` are passed to
``compute_tomographic_reconstructor``.

Each sub-section can choose the reconstructor with ``reconstructor_method``:
``mmse`` (default) or ``pinv``, and the LO model with ``lo_tt_plate_scale``
(``false`` by default, see below). A key without effect for the chosen method
is an error: with ``pinv`` the MMSE noise keys (``sigma2inNm2``,
``noise_elong_model``, ``naThicknessInM``, ``tGparameter``,
``n_low_modes_zero_filt``) must be removed (or ``sigma2inNm2 <= 0``, all
the values for a list). ``pinv_lo`` is a deprecated alias of ``pinv`` with
``lo_tt_plate_scale: true`` (same reconstructor, same file names).

LO model (``lo_tt_plate_scale: true``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
It is for a 3-NGS LO loop with 2 tip-tilt and 3 plate-scale modes, and for its
multirate look-up table (``compute_multirate_reconstructors``). It needs DM
modes (``component_type="dm"``: on layers the modes would need a projection on
the DMs) and, with ``pinv``, exactly 3 WFSs, tip-tilt = modes 0, 1 of the pupil DM and
plate scale = modes 2, 3, 4 of the altitude DM. The reconstructor always has
5 rows, tip-tilt and plate scale, in the order SPECULA ``LinearCombination``
expects.

With ``pinv`` the reconstructor is a least-squares solution of what the active
NGSs see: tip-tilt with 1 NGS, tip-tilt and the cylinder that changes the
distance of the 2 stars with 2 NGSs (the other plate-scale modes, including the
saddle that moves the stars like a field rotation, are set to zero), all the
modes with 3 NGSs. The cylinder depends only on the NGS positions and on the
DMs: it is defined by the tilts that reference WFSs without rotation,
translation and magnification (computed by SynIM) see in the NGS directions.
The NGS weights (``wfs_weights``, > 0, default 1, only their ratios matter,
only with ``pinv``) weight the slopes of each WFS: a weighted least-squares
solution, not an MMSE (no noise model: e.g. with WFSs of different subapertures
or fields of view the weights are the user's choice).

With ``mmse`` the reconstructor is the MMSE estimate of the same modes, with
the noise of ``sigma2inNm2`` (one value per WFS if they differ) and a prior on
the LO modes; no mode is dropped with fewer active NGSs: the prior regularizes
what they do not see. The prior depends on the Cn2 profile only through
integrals: tip-tilt (and pupil modes) through the total r0 (covariance of the
pupil-DM modes), plate scale through the lever arm of the layers. A quadratic
mode a_l of a layer at height h_l with meta-pupil D_l gives the field-dependent
tilt of the plate scale p = a_l (h_l / h_ps) (D_ps / D_l)^2 of the altitude DM
(height h_ps, meta-pupil D_ps), so the plate-scale covariance is the sum over
the reconstruction layers (``layer<i>`` of the yml, with their Cn2 weights) of
(h_l / h_ps)^2 (D_ps / D_l)^4 times the covariance of the plate-scale DM modes
on a disc of diameter D_l (von Karman, L0 included): the layer meta-pupils
must be sized on the field of the system, as the SynIM workflow does (for
D_l >> L0 the weight decreases as D_l^-6, an oversized meta-pupil underestimates
the prior). Tip-tilt and plate scale are uncorrelated. ``sigma2inNm2`` must be
> 0. In closed loop on residual slopes (no pseudo-open loop) the
open-loop prior makes it a regularized least squares rather than the optimal
estimator.

.. code-block:: yaml

    reconstruction:
      ngs:
        reconstructor_method: pinv     # or mmse
        lo_tt_plate_scale: true
        tt_modes: [0, 1]               # columns of the NGS interaction matrix
        plate_scale_modes: [2, 3, 4]
        wfs_weights: [1.0, 1.0, 0.1]   # pinv only, optional, default all 1
        # sigma2inNm2: [1e4, 1e4, 4e4] # mmse only
      ngs_n_modes_dm:  [2, 0, 3]

With 1x1 WFSs only, pupil focus and astigmatisms give no tilt. A WFS with more
subapertures (e.g. a 2x2 Shack-Hartmann) sees them: then the pupil modes
(``pupil_modes``: focus and astigmatisms of the pupil DM, modes 2, 3, 4 as
the plate-scale ones of the altitude DM, as SPECULA ``LinearCombination``
expects) must be in the interaction matrix,
otherwise they would be taken as plate scale. The plate-scale columns are then
those of the true plate-scale modes, DM_ps,k - c_k DM_pup,k, with no on-axis
focus/astigmatism (c_k as in SPECULA ``platescale_coeff``, applied at run time
by ``LinearCombination``); they give only tilts, and the curvature seen by the
2x2 is that of the pupil modes. With ``mmse`` the prior correlates the pupil
modes with the plate scale (the same layer quadratic gives both). With ``pinv``
the pupil modes are reconstructed when an active WFS has more than one
subaperture. The reconstructor is split in two files: the tip-tilt and
plate-scale rows (``..._pinvlo_pup.fits``, ``..._lo_pup_var<...>nm2.fits``
with ``mmse``, for the LO loop) and the pupil rows, total on-axis focus and
astigmatisms (same name + ``_pupil``, e.g. for the focus loop). Both have the
slopes of all the NGS WFSs as columns; the pupil one has 3 rows, focus and the
two astigmatisms, in the order of ``pupil_modes``. In a multirate look-up table
the active-WFS suffix stays the last one (``..._pinvlo_pup_pupil_v101.fits``):

.. code-block:: yaml

    reconstruction:
      ngs:
        reconstructor_method: pinv
        lo_tt_plate_scale: true
        tt_modes: [0, 1]               # DM1 modes 0, 1
        pupil_modes: [2, 3, 4]         # DM1 modes 2, 3, 4
        plate_scale_modes: [5, 6, 7]   # DM3 modes 2, 3, 4
      ngs_n_modes_dm:  [5, 0, 3]

Projection Parameters
---------------------
The projection operator finds DM commands that maximize correction over the target field. Define regularization and optimization directions (with weights).

.. code-block:: yaml

    projection:
      reg_factor: 1e-4
      opt_sources:
        polar_coordinates: 
          - [0.0, 0.0]
          - [30.0, 0.0]
          # ... further coordinates for inner/outer rings
        weights: 
          - 0.5
          - 1.0
          # ... corresponding weights to prioritize specific regions

3. The SynIM Calibration Sequence
=================================

With YAML prepared, the SynIM calibration follows a fixed chain of products.
Each step is typically implemented as a short standalone script that you run once
before starting SPECULA simulations.

Where SPECULA Finds the Products
--------------------------------
SynIM saves interaction matrices in ``synim/``, reconstructors in ``synrec/`` and
projection matrices in ``synpm/`` under ``root_dir``. SPECULA, instead, loads each
calibration object from a fixed subdirectory of ``main.root_dir``:

* ``recmat_object`` and ``projmat_object`` from ``rec/``,
* ``intmat_object`` from ``im/``,
* ``filtmat_data`` from ``data/``.

Link the SynIM directories once, so that SPECULA can find their files:

.. code-block:: python

   import os

   root_dir = '/raid1/guido/PASSATA/MORFEOtest/'
   for specula_dir, synim_dir in [('rec', 'synrec'), ('rec', 'synpm'), ('im', 'synim')]:
       os.makedirs(os.path.join(root_dir, synim_dir), exist_ok=True)
       os.makedirs(os.path.join(root_dir, specula_dir), exist_ok=True)
       link = os.path.join(root_dir, specula_dir, synim_dir)
       if not os.path.exists(link):
           os.symlink(os.path.join(root_dir, synim_dir), link)

In the YAML, refer to a SynIM product through the link and without the ``.fits``
extension, for example ``recmat_object: 'synrec/rec_..._lgs_layer_...'``,
``projmat_object: 'synpm/rec_..._tomographic_lgs_r1e-04'`` and
``intmat_object: 'synim/im_full_..._lgs_to_dm_..._filtered'``.

Step 0: Influence Functions and Modal Bases
-------------------------------------------
Compute/assign influence functions and modal bases for:

* physical DMs,
* virtual atmospheric layers,
* (optionally) inverse modal basis used by downstream analysis/projection blocks.

This is a prerequisite for stable and dimensionally consistent IM/reconstructor generation.

Create a script ``step0_influence_functions.py``:

.. code-block:: python

   import specula
   specula.init(-1)  # -1 for CPU

   from specula.lib.make_mask import make_mask
   from specula.lib.compute_zonal_ifunc import compute_zonal_ifunc
   from specula.lib.modal_base_generator import make_modal_base_from_ifs_fft
   from specula.data_objects.ifunc import IFunc
   from specula.data_objects.ifunc_inv import IFuncInv
   from specula.data_objects.m2c import M2C
   from specula.data_objects.pupilstop import Pupilstop
   from specula.data_objects.simul_params import SimulParams
   from specula import np, xp, to_xp, cpuArray

   CALIB_DIR = '/raid1/guido/PASSATA/MORFEOtest/'   # must match main.root_dir in your YAML
   pupil_pixels = 160
   telescope_diameter_m = 38.5        # ELT diameter [m]
   pixel_size = telescope_diameter_m / pupil_pixels
   obsratio = 0.283
   n_petals = 6
   fov_arcsec = 160
   overwrite = True

   # DMs then virtual layers: (altitude [m], n_actuators)
   altitudes_m = [600, 6500, 17500,   0, 2000, 4500, 11000, 15000, 18000, 22000]
   nacts        = [ 41,   37,    37,  41,   41,   41,    37,    37,    37,    37]

   ARCSEC2RAD = np.pi / (180 * 3600)
   meta_size_m  = fov_arcsec * ARCSEC2RAD * np.array(altitudes_m) + telescope_diameter_m
   meta_size_px = (np.ceil(meta_size_m / pixel_size / 2) * 2).astype(int)

   # Pupil mask with petals (used as ground-layer mask).
   # None: analytic pupil from make_mask, saved as a new pupilstop.
   # A tag: an existing pupilstop in CALIB_DIR/pupilstop/ (e.g. a measured ELT pupil),
   # with pupil_pixels x pupil_pixels pixels.
   pupilstop_tag = None
   if pupilstop_tag is None:
       pupil_mask = make_mask(pupil_pixels, obsratio=obsratio, spider=True,
                              spider_width=1, n_petals=n_petals, xp=np)
       simul_params = SimulParams(pixel_pupil=pupil_pixels, pixel_pitch=pixel_size)
       Pupilstop(simul_params, input_mask=pupil_mask).save(
           f'{CALIB_DIR}/pupilstop/mask_{pupil_pixels}px_{n_petals}petals.fits')
   else:
       pupil_mask = cpuArray(Pupilstop.restore(
           f'{CALIB_DIR}/pupilstop/{pupilstop_tag}.fits').A)

   for alt, n_act, meta_px in zip(altitudes_m, nacts, meta_size_px):
       base_name = f"base_{meta_px}px_{n_act}acts"
       mask = None
       if alt == 0:
           base_name += f"_{n_petals}petals"
           mask = to_xp(xp, cpuArray(pupil_mask))

       influence_functions, meta_pupil_mask, _, _ = compute_zonal_ifunc(
           int(meta_px), n_act, circ_geom=True, angle_offset=0,
           mask=mask, xp=xp, dtype=xp.float32)

       kl_basis, m2c, _ = make_modal_base_from_ifs_fft(
           meta_pupil_mask, telescope_diameter_m, influence_functions,
           r0=0.15, L0=25.0, zern_modes=5, oversampling=2,
           if_max_condition_number=1e4, xp=xp, dtype=xp.float32, verbose=True)

       n_modes = kl_basis.shape[0]
       IFunc(ifunc=influence_functions, mask=meta_pupil_mask).save(
           f"{CALIB_DIR}/ifunc/{base_name}.fits", overwrite=overwrite)
       M2C(m2c=m2c).save(
           f"{CALIB_DIR}/m2c/{base_name}_{n_modes}modes.fits", overwrite=overwrite)

       if alt == 0:
           # Inverse modal basis: ground layer only — used by projection/analysis blocks
           kl_basis_inv = np.linalg.pinv(cpuArray(kl_basis))
           IFuncInv(ifunc_inv=kl_basis_inv, mask=pupil_mask).save(
               f"{CALIB_DIR}/ifunc/{base_name}_{n_modes}modes_inv.fits",
               overwrite=overwrite)

.. code-block:: bash

   python step0_influence_functions.py

After this step, update the ``ifunc_object``, ``m2c_object``, and ``nmodes`` fields for
every DM and layer entry in your YAML, and set ``pupilstop.tag`` and
``projection.ifunc_inverse_tag`` accordingly.

The pupilstop of the simulation, the ground-layer basis and the projection basis
must be defined on the same pupil. To calibrate with an existing pupil, e.g. a
measured ELT pupil, set ``pupilstop_tag`` above instead of using ``make_mask``.

For MORFEO, DM1 is M4: build its basis with the ELT segmented DM tutorial of SPECULA
(``zern_modes=5``) and remove DM1 from the lists above.

Command vector indices
~~~~~~~~~~~~~~~~~~~~~~
A few closed-loop entries of the YAML depend on the number of modes of the DMs, and
must be updated by hand when ``nmodes`` changes. The LGS command vector is the
concatenation of the commanded modes of the three DMs. A DM with ``start_mode: k``
does not command its first ``k`` modes, so it has ``nmodes - k`` commanded modes:

* ``N1 = dm1.nmodes`` (DM1 commands all its modes);
* ``N2 = dm2.nmodes - 5`` (``start_mode: 5``: tip, tilt, focus and the two
  astigmatisms are not commanded on DM2);
* ``N3 = dm3.nmodes - 2`` (``start_mode: 2``: tip and tilt are not commanded on DM3).

Then:

* ``slicer1``: ``[0, N1]``, ``slicer2``: ``[N1, N1 + N2]``, ``slicer3``:
  ``[N1 + N2, N1 + N2 + N3]``;
* ``modal_combination.plate_scale_idx``: ``N1 + N2``, the first commanded mode of
  DM3, i.e. its focus;
* ``iir_lgs.n_modes``: ``[3, N1 - 3 + N2, 3, N3 - 3]``, with gains ``[0, g, 0, g]``.
  The two blocks of 3 modes with zero gain are tip, tilt and focus of DM1 (driven by
  the NGS and REF loops) and focus and astigmatisms of DM3 (plate scale, driven by the
  NGS loop).

These indices assume that modes 0-4 of every DM basis are tip, tilt, focus and the
two astigmatisms (``zern_modes=5``): ``LinearCombination`` writes the NGS tip/tilt
into modes 0-1 and the focus into mode 2, and corrects the plate scale with modes
2-4 of DM1 and DM3.

For example, with ``dm1.nmodes: 4519`` and ``dm2.nmodes = dm3.nmodes = 1026``:
``N1 = 4519``, ``N2 = 1021``, ``N3 = 1024``, slicers ``[0, 4519]``,
``[4519, 5540]``, ``[5540, 6564]``, ``plate_scale_idx: 5540`` and
``n_modes: [3, 5537, 3, 1021]``.

Step A: Subaperture Calibration
-------------------------------
Calibrate subaperture geometry for all WFS families (LGS, NGS, REF). This defines
valid pixels and thresholds for slope extraction, and produces ``subapdata`` objects
to assign to slope processors.

SPECULA handles this step. Create a dedicated calibration YAML
(e.g. ``calib_morfeo_simplified_subaps.yml``) and run:

.. code-block:: bash

   specula params_morfeo_simplified.yml calib_morfeo_simplified_subaps.yml

After this step, update ``subapdata_object`` in every ``slopec_*`` section of your
YAML with the generated tags before proceeding.

Step B: Interaction Matrices (IMs)
----------------------------------
Compute separate interaction matrices for each control branch:

* **LGS IMs:** over all virtual layers (tomographic sensing volume).
* **NGS (LO) IMs:** directly on physical DMs (low-order control path).
* **REF IMs:** on the physical DMs; the focus reconstructor uses those of DM1 (Step D).

.. important::
   **Optimizing IM Computation with** ``component_type``
   
   To improve efficiency and avoid computing unnecessary matrices, use the ``component_type`` parameter:
   
   * For LGS tomographic reconstruction: use ``component_type='layer'`` (reconstructs on virtual atmospheric layers)
   * For NGS low-order control: use ``component_type='dm'`` (reconstructs directly on physical DMs)
   * For REF focus sensing: use ``component_type='dm'`` (the focus is commanded on DM1)
   
   If ``component_type`` is omitted (``None``), all IMs (both DM and layer) are computed, which may be wasteful.
   
   **Note:** LGS-to-DM IMs are needed later for projection matrices (Step E). If you use ``component_type='layer'``
   for LGS in this step, you'll need to compute LGS-to-DM IMs separately before Step E.

Create a script ``step2_compute_ims.py``:

.. code-block:: python

   import specula
   specula.init(device_idx=0, precision=1)
   import synim
   synim.init(device_idx=0, precision=1)
   from synim.params_manager import ParamsManager

   yaml_file = 'params_morfeo_simplified.yml'
   root_dir  = '/raid1/guido/PASSATA/MORFEOtest/'
   slope_method = 'derivatives'  # default method for slope extraction (the other option is 'telsum')

   params_mgr = ParamsManager(yaml_file, root_dir=root_dir, verbose=True)

   # LGS IMs — one per WFS × layer combination
   lgs_ims = params_mgr.compute_interaction_matrices(
       wfs_type='lgs',
       component_type='layer',  # Only layers for tomography
       output_im_dir=root_dir + 'synim/',
       output_rec_dir=root_dir + 'synrec/',
       slope_method=slope_method,
       overwrite=False, verbose=True, display=False)
   print(f"LGS: {len(lgs_ims)} IMs")

   # NGS (LO) IMs — one per WFS × DM
   ngs_ims = params_mgr.compute_interaction_matrices(
       wfs_type='ngs',
       component_type='dm',  # Only DMs for low-order control
       output_im_dir=root_dir + 'synim/',
       output_rec_dir=root_dir + 'synrec/',
       slope_method=slope_method,
       overwrite=False, verbose=True, display=False)
   print(f"NGS: {len(ngs_ims)} IMs")

   # REF IMs — physical DMs (focus / truth sensing, focus commanded on DM1)
   ref_ims = params_mgr.compute_interaction_matrices(
       wfs_type='ref',
       component_type='dm',  # DM1 for the focus reconstructor
       output_im_dir=root_dir + 'synim/',
       output_rec_dir=root_dir + 'synrec/',
       slope_method=slope_method,
       overwrite=False, verbose=True, display=False)
   print(f"REF: {len(ref_ims)} IMs")

.. code-block:: bash

   python step2_compute_ims.py

Step C: Filter Matrices for LGS
--------------------------------
For ELT-scale systems, LGS measurements must exclude tip-tilt-focus. Build filter
matrices from Layer 0 LGS IMs and apply them to LGS slope streams.

On smaller telescopes, filtering may be limited to tip-tilt only.

.. note::
   **RTC vs. Simulation Implementation**

   In a physical real-time computer (RTC), this filter is often embedded in the final
   command matrix. In SPECULA simulation, it is typically applied at slope level via
   ``filtmat_data`` in LGS slope objects.

MORFEO has six LGS WFSs at three unique rotation angles (6.2°, −6.2°, 14.2°), so
only three filter matrices are needed — one per unique configuration. Check the
``synim/`` directory for the exact Layer-0 IM filenames produced by Step B: they
contain the SH sampling and the rotation (e.g. ``SH40x40_fv6.9_np6_rot6.2``), not
the WFS name. Keep the SH sampling in the filter matrix name, so that different
sensors with the same rotation do not share a filter matrix.

Create a script ``step3_generate_filtmat.py``:

.. code-block:: python

   from synim.params_utils import generate_filter_matrix_from_intmat_file

   root_dir  = '/raid1/guido/PASSATA/MORFEOtest/'
   synim_dir = root_dir + 'synim/'
   out_dir   = root_dir + 'data/'

   n_modes          = 1000  # modes used for the filter projection
   n_modes_filtered = 3     # tip, tilt, focus

   # Map each unique rotation to its Layer-0 IM and desired output name.
   # Replace the IM filenames with the exact names produced by Step B.
   configs = [
       ('IM_syn_..._SH40x40_fv6.9_np6_rot6.2_layH0.0_....fits',
        'filtmat_IM_syn_SH40x40_fv6.9_np6_rot6.2_mn1000_3.fits'),
       ('IM_syn_..._SH40x40_fv6.9_np6_rot-6.2_layH0.0_....fits',
        'filtmat_IM_syn_SH40x40_fv6.9_np6_rot-6.2_mn1000_3.fits'),
       ('IM_syn_..._SH40x40_fv6.9_np6_rot14.2_layH0.0_....fits',
        'filtmat_IM_syn_SH40x40_fv6.9_np6_rot14.2_mn1000_3.fits'),
   ]

   for im_name, filtmat_name in configs:
       generate_filter_matrix_from_intmat_file(
           intmat_filename=synim_dir + im_name,
           n_modes=n_modes,
           n_modes_filtered=n_modes_filtered,
           output_filename=out_dir + filtmat_name,
           smooth_tt=True,
           overwrite=True,
           verbose=True)

.. code-block:: bash

   python step3_generate_filtmat.py

After this step, update ``filtmat_data`` in every ``slopec_lgs*`` section of your YAML
with the matching filtmat filename (without ``.fits``; SPECULA reads it from
``data/``) before computing reconstructors: SynIM uses it to filter the LGS
interaction matrices in Steps D and E.

Step D: Tomographic Reconstructors
------------------------------------
Using IMs and ``reconstruction`` parameters, compute reconstructors:

* **LGS Reconstructor:** filtered LGS slopes → virtual layers.
* **NGS Reconstructor:** LO slopes → physical DMs.
* **Focus Reconstructor:** built from the REF-to-DM1 IMs, stacking all REF channels
  and applying the pseudoinverse on the first DM1 modes. The focus estimate must be
  in the DM1 modal basis, because SPECULA's ``LinearCombination`` writes it into
  mode 2 of the command vector, which starts with the DM1 modes. A reconstructor
  built on the Layer-0 (pupil) basis estimates a different mode: on MORFEO it
  reconstructs only about 0.8-0.9 of a unit DM1 focus.

Create a script ``step4_compute_reconstructors.py``:

.. code-block:: python

   import numpy as np
   import specula
   specula.init(device_idx=0, precision=1)
   import synim
   synim.init(device_idx=0, precision=1)
   from synim.params_manager import ParamsManager
   from specula.data_objects.intmat import Intmat
   from specula.data_objects.recmat import Recmat

   yaml_file = 'params_morfeo_simplified.yml'
   root_dir  = '/raid1/guido/PASSATA/MORFEOtest/'
   rec_dir   = root_dir + 'synrec/'
   synim_dir = root_dir + 'synim/'
   r0, L0    = 0.15, 25.0
   slope_method = 'derivatives'  # default method for slope extraction (the other option is 'telsum')

   params_mgr = ParamsManager(yaml_file, root_dir=root_dir, verbose=True)

   # --- LGS tomographic reconstructor (filtered slopes → virtual layers) ---
   result_lgs = params_mgr.compute_tomographic_reconstructor(
       r0=r0, L0=L0,
       wfs_type='lgs', component_type='layer',
       noise_variance=None,   # computed automatically from detector parameters
       slope_method=slope_method,  # default method for slope extraction
       output_dir=rec_dir,
       save=True, verbose=True)
   print(f"LGS reconstructor: {result_lgs['reconstructor'].shape}")

   # --- NGS reconstructor (LO slopes → DMs) ---
   result_ngs = params_mgr.compute_tomographic_reconstructor(
       r0=r0, L0=L0,
       wfs_type='ngs', component_type='dm',
       noise_variance=None,
       output_dir=rec_dir,
       slope_method=slope_method,
       save=True, verbose=True)
   print(f"NGS reconstructor: {result_ngs['reconstructor'].shape}")

   # --- Focus reconstructor (REF slopes → focus modes, 3 WFSs stacked) ---
   # Replace the filenames with the exact REF-to-DM1 IMs produced by Step B,
   # one per REF WFS, in the order of the rec_focus slope inputs. DM1 is not
   # conjugated to the pupil (600 m), so the IMs differ with the guide star
   # direction (e.g. pd55.0a0, pd55.0a120, pd55.0a240) and all are needed.
   ref_im_names  = ['IM_syn_pd55.0a0_SH8x8_..._dmH600.0_....fits',
                    'IM_syn_pd55.0a120_SH8x8_..._dmH600.0_....fits',
                    'IM_syn_pd55.0a240_SH8x8_..._dmH600.0_....fits']
   n_focus_modes = 30

   stacked    = np.vstack([Intmat.restore(synim_dir + name).intmat
                           for name in ref_im_names])
   recmat_obj = Intmat(intmat=stacked).generate_rec(
       nmodes=n_focus_modes, cut_modes=0, interactive=False)
   Recmat(recmat=recmat_obj.recmat,
          norm_factor=recmat_obj.norm_factor).save(
       rec_dir + f'focus_recmat_dm1_nmodes{n_focus_modes}_nwfs{len(ref_im_names)}',
       overwrite=True)
   print(f"Focus recmat: {recmat_obj.recmat.shape}")

.. code-block:: bash

   python step4_compute_reconstructors.py

After this step, update ``recmat_object`` in your YAML (``tomo_polc_lgs``,
``tomo_ngs``, ``rec_focus``) with the filenames just produced, as
``'synrec/<name>'`` (see `Where SPECULA Finds the Products`_).

Step E: Projection Matrices
----------------------------
The final step maps layered turbulence estimates back to physical DMs. Compute
per DM-layer projection terms, then combine them into a single tomographic
projection matrix optimized on the field and weights defined in
``projection.opt_sources``.

.. important::
   **Projection matrices require LGS-to-DM interaction matrices**
   
   If you used ``component_type='layer'`` when computing LGS IMs in Step B (recommended for efficiency),
   you need to compute LGS-to-DM IMs before this step, as projection matrices map from layers to DMs
   and require the DM influence on LGS measurements.

Create a script ``step5_compute_projection.py``:

.. code-block:: python

   import os
   import specula
   specula.init(device_idx=0, precision=1)
   import synim
   synim.init(device_idx=0, precision=1)
   from synim.params_manager import ParamsManager

   yaml_file = 'params_morfeo_simplified.yml'
   root_dir  = '/raid1/guido/PASSATA/MORFEOtest/'
   pm_dir    = root_dir + 'synpm/'
   slope_method = 'derivatives'  # same method as in Steps B and D

   params_mgr = ParamsManager(yaml_file, root_dir=root_dir, verbose=True)

   # Compute LGS-to-DM IMs if not already computed in Step B
   # (Required if you used component_type='layer' for LGS in Step B)
   lgs_dm_ims = params_mgr.compute_interaction_matrices(
       wfs_type='lgs',
       component_type='dm',  # DMs for projection matrices
       output_im_dir=root_dir + 'synim/',
       output_rec_dir=root_dir + 'synrec/',
       slope_method=slope_method,
       overwrite=False, verbose=True, display=False)
   print(f"LGS-to-DM: {len(lgs_dm_ims)} IMs")

   # Assembled LGS-to-DM IM, tip-tilt-focus filtered like the LGS slopes, for
   # the POLC: ModalrecExplicitPolc computes intmat @ commands with the DM
   # modal commands. It is assembled from the LGS-to-DM IMs saved above.
   im_path = params_mgr.save_assembled_interaction_matrix(
       wfs_type='lgs', component_type='dm',
       output_dir=root_dir + 'synim/', overwrite=True,
       apply_filter=True, slope_method=slope_method, verbose=True)
   print(f"POLC intmat: {os.path.basename(im_path)}")

   # Individual per DM-layer projection matrices
   pm_paths = params_mgr.compute_projection_matrices(
       output_dir=pm_dir, overwrite=False)
   print(f"Computed {len(pm_paths)} projection matrices")

   # Combine into optimised tomographic projection matrix
   p_opt, _, _, info = params_mgr.compute_tomographic_projection_matrix(
       output_dir=pm_dir, save=True, verbose=True)

   print(f"Tomographic projection matrix: {p_opt.shape}")
   print(f"  Optical sources: {info['n_opt_sources']}")
   print(f"  Regularization:  {info['reg_factor']}")

.. code-block:: bash

   python step5_compute_projection.py

After this step, update ``tomo_polc_lgs`` in your YAML with the files just
produced: ``projmat_object`` as ``'synpm/<name>'`` and ``intmat_object`` as
``'synim/<name>'``.

Summary of Outputs
==================
A successful SynIM MCAO calibration provides:

1. Valid subaperture maps for all WFS families.
2. Interaction matrices for LGS tomography, NGS low-order path, and REF truth/focus path.
3. LGS filter matrices (tip-tilt-focus removal for ELT use case).
4. Reconstructors for LGS, NGS, and focus branches.
5. A tomographic projection matrix from virtual layers to physical DMs.

These products are the minimum set required to build and close a complete MCAO control chain in SPECULA.
