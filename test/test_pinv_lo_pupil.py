"""
pinv_lo with pupil modes (focus / astigmatisms of the pupil DM), 3 NGSs, one of
them a 2x2 Shack-Hartmann (the two others 1x1).

Setup of the physical tests (real SynIM interaction matrices, Zernike DM modes):
  - DM1 at 0 m, 64 px pupil (8 m), Noll-normalized Zernikes over the pupil;
  - DM3 at 13 km, 144 px meta-pupil (18 m), Noll-normalized over ITS disk;
  - NGSs at STAR_POS (55" polar, not aligned), infinite height, no rotation;
  - IM columns: DM1 tip, tilt | DM3 focus, astig0, astig45 | DM1 focus, astig0,
    astig45 (TT = [0, 1], plate scale = [2, 3, 4], pupil = [5, 6, 7]).

Physics:
  - the true plate-scale mode m_ps,k = DM3_k - c_k DM1_k (c_k = platescale_coeff)
    has no on-axis focus/astigmatism: being an exact quadratic it has no
    curvature on any NGS footprint, only tilts;
  - the physical modes x_phys are related to the DM commands by
    x_DM = T x_phys (DM3_k = y_k, DM1_k = p_k - c_k y_k), so the slopes are
    A T x_phys and the reconstructor must return x_phys.

Tolerances: the identities that hold for the matrices (left inverse, units,
weights) are checked to rounding (1e-9). The two physical checks depend on the
pixelized models (DM3 shifted by 28 px at 55" and 13 km, bilinear resampling):
the residual curvature of the true plate-scale modes on the 2x2 is 5e-7 - 1.2e-3
of that of the raw DM3 modes (limit set at 5e-3), and the cylinder / rejection
errors are ~1e-7 relative (limit 1e-5, i.e. 100x margin, still far below any
physical effect). Numbers measured when the tests were written, single-precision
IMs.
"""
import itertools
import os
import tempfile
import unittest
from functools import lru_cache
from types import SimpleNamespace
from unittest import mock

import numpy as np

import synim
import synim.synim as synim_core
from synim import cpu_float_dtype
from synim.params_manager import ParamsManager, _pupil_filename, _check_recon_method_keys
from synim.params_utils import compute_pinv_lo_reconstructor, compute_plate_scale_coeff

from .test_pinv_lo import (STAR_POS, PUP_DIAM_M, N_PUP, N_DM_ALT, FOV_ARCSEC, mask_for,
                           pair_frame, hessian_to_coeffs)

H_DM3_M = 13000.0
PITCH = PUP_DIAM_M / N_PUP
R_PUP = PUP_DIAM_M / 2
R_DM3 = N_DM_ALT * PITCH / 2            # meta-pupil radius: the disk inscribed in the array
TT, PS, PUP = [0, 1], [2, 3, 4], [5, 6, 7]
N_SUBAPS = [1, 1, 2]                    # the 2x2 is the third NGS
N_SLOPES = [2 * n * n for n in N_SUBAPS]            # 2, 2, 8
SLOPE_UNITS = [0.5 * FOV_ARCSEC] * 3
PAIRS = [(0, 1), (0, 2), (1, 2)]
# Hessian normalizations (phi_k = norm_k x quadratic of test_pinv_lo.HESSIANS)
# of the Noll Zernikes of DM3: sqrt3 (2 rho^2 - 1), sqrt6 rho^2 cos 2t, sqrt6 rho^2 sin 2t
NORMS = (2 * np.sqrt(3) / R_DM3 ** 2, np.sqrt(6) / R_DM3 ** 2, np.sqrt(6) / R_DM3 ** 2)


def _coords(n):
    x, y = np.meshgrid((np.arange(n) - (n - 1) / 2) * PITCH,
                       (np.arange(n) - (n - 1) / 2) * PITCH, indexing='xy')
    return x, y


def zernike_dm(n, radius):
    """(n, n, 5) Noll Zernikes tip, tilt, focus, astig0, astig45 over a disk, and its mask."""
    x, y = _coords(n)
    rho, th = np.hypot(x, y) / radius, np.arctan2(y, x)
    mask = (rho < 1).astype(float)
    modes = [2 * rho * np.cos(th), 2 * rho * np.sin(th), np.sqrt(3) * (2 * rho ** 2 - 1),
             np.sqrt(6) * rho ** 2 * np.cos(2 * th), np.sqrt(6) * rho ** 2 * np.sin(2 * th)]
    return np.stack(modes, axis=2) * mask[:, :, None], mask


DM1, MASK1 = zernike_dm(N_PUP, R_PUP)
DM3, MASK3 = zernike_dm(N_DM_ALT, R_DM3)


def polar_coo(p):
    return (float(np.hypot(*p)), float(np.rad2deg(np.arctan2(p[1], p[0]))))


def idx_valid(n_subaps):
    return np.array([[i, j] for i in range(n_subaps) for j in range(n_subaps)])


def sh_im(dm_array, dm_mask, dm_height, position, n_subaps):
    im = synim_core.interaction_matrix(
        pup_diam_m=PUP_DIAM_M, pup_mask=MASK1.astype(np.float32),
        dm_array=dm_array.astype(np.float32), dm_mask=dm_mask.astype(np.float32),
        dm_height=dm_height, dm_rotation=0.0, wfs_nsubaps=n_subaps,
        wfs_fov_arcsec=FOV_ARCSEC, gs_pol_coo=polar_coo(position), gs_height=np.inf,
        wfs_rotation=0.0, wfs_translation=[0.0, 0.0], wfs_mag_global=1.0,
        idx_valid_sa=idx_valid(n_subaps), slope_method='derivatives')
    return synim.cpuArray(im).astype(np.float64)


@lru_cache(maxsize=None)
def _wfs_block(star, n_subaps):
    """(2 n^2, 8): the IM of one WFS, columns TT | DM3 ps | DM1 pupil (see the header)."""
    i1 = sh_im(DM1, MASK1, 0.0, STAR_POS[star], n_subaps)
    i3 = sh_im(DM3[:, :, 2:], MASK3, H_DM3_M, STAR_POS[star], n_subaps)
    return np.hstack([i1[:, :2], i3, i1[:, 2:]])


def real_A(n_subaps=tuple(N_SUBAPS)):
    return np.vstack([_wfs_block(i, n) for i, n in enumerate(n_subaps)])


def coeff_c():
    return compute_plate_scale_coeff(DM1[:, :, 2:], MASK1, DM3[:, :, 2:], MASK3, N_PUP)


def change_of_basis(c):
    """T: physical modes -> DM commands, written from the physics (not from the library)."""
    T = np.eye(8)
    for k in range(3):
        T[PUP[k], PS[k]] = -c[k]       # DM1_k command = p_k - c_k y_k
    return T


def recon(A, mask=None, wfs_weights=None, n_slopes=None, units=None, tilts=None,
          pupil=True, dtype=np.float64):
    kw = dict(n_slopes_per_wfs=N_SLOPES if n_slopes is None else n_slopes,
              slope_units=SLOPE_UNITS if units is None else units)
    if pupil:
        kw.update(pupil_modes=PUP, plate_scale_coeff=coeff_c())
    return compute_pinv_lo_reconstructor(
        A, STAR_POS, TT, PS, mask, wfs_weights, plate_scale_tilts=tilts, dtype=dtype, **kw)


def true_ps_tilts(A, c):
    """Slopes of the true plate-scale modes DM3_k - c_k DM1_k."""
    return A[:, PS] - A[:, PUP] * c


def cylinder_x(pair, scale=0.3):
    """Physical coefficients of the cylinder along the baseline of the pair."""
    u, _ = pair_frame(STAR_POS, pair)
    return scale * hessian_to_coeffs(np.outer(u, u), NORMS)


# ---------------------------------------------------------------------------
# 1. compute_plate_scale_coeff
# ---------------------------------------------------------------------------
class TestPlateScaleCoeff(unittest.TestCase):

    def test_analytic_zernike_ratio(self):
        """Quadratics on the same pixels: after removing the mean, DM3_k = (D/D3)^2 DM1_k.

        The identity holds pixel by pixel, so only rounding is left (<1e-12).
        """
        c = coeff_c()
        self.assertEqual(c.shape, (3,))
        np.testing.assert_allclose(c, (PUP_DIAM_M / (2 * R_DM3)) ** 2, rtol=0, atol=1e-12)

    def test_input_dtype_and_cube_with_extra_modes_are_equivalent(self):
        c32 = compute_plate_scale_coeff(DM1[:, :, 2:].astype(np.float32), MASK1.astype(np.float32),
                                        DM3[:, :, 2:].astype(np.float32), MASK3.astype(np.float32),
                                        N_PUP)
        np.testing.assert_allclose(c32, coeff_c(), rtol=1e-5)

    def test_amplitude_normalization_scales_c(self):
        """Doubling the DM3 modes doubles c; doubling the pupil modes halves it."""
        c = coeff_c()
        c2 = compute_plate_scale_coeff(DM1[:, :, 2:], MASK1, 2 * DM3[:, :, 2:], MASK3, N_PUP)
        c3 = compute_plate_scale_coeff(2 * DM1[:, :, 2:], MASK1, DM3[:, :, 2:], MASK3, N_PUP)
        np.testing.assert_allclose(c2, 2 * c, rtol=1e-10)
        np.testing.assert_allclose(c3, c / 2, rtol=1e-10)

    def test_mode_count_mismatch_raises(self):
        with self.assertRaises(ValueError):
            compute_plate_scale_coeff(DM1[:, :, 2:], MASK1, DM3[:, :, 2:4], MASK3, N_PUP)

    def test_agrees_with_specula(self):
        try:
            from specula.lib.platescale_coeff import platescale_coeff
        except Exception as e:                                   # pragma: no cover
            self.skipTest(f"specula.lib.platescale_coeff not importable: {e}")

        def dm(arr, mask):
            return SimpleNamespace(m2c=None, ifunc=arr[mask > 0].T.copy(), mask=mask,
                                   selected_modes=list(range(arr.shape[2])))
        try:
            ref = np.asarray(platescale_coeff([dm(DM1, MASK1), dm(DM3, MASK3)], N_PUP))
        except TypeError as e:                                   # pragma: no cover
            self.skipTest(f"specula platescale_coeff signature differs: {e}")
        np.testing.assert_allclose(ref[0], coeff_c(), rtol=0, atol=1e-10)


# ---------------------------------------------------------------------------
# 2. pure tilts of the true plate-scale modes
# ---------------------------------------------------------------------------
class TestTruePlateScaleIsPureTilt(unittest.TestCase):

    @staticmethod
    def curvature(slopes_2x2):
        """Deviation of the 4 x slopes and of the 4 y slopes from their means."""
        s = np.asarray(slopes_2x2).reshape(2, 4)
        return np.abs(s - s.mean(axis=1, keepdims=True)).max()

    def test_no_curvature_on_the_2x2(self):
        """Measured compensated/raw deviation: focus 1.2e-3, astig0 3.6e-4, astig45 5e-7
        (any of the 3 star positions); limit 5e-3."""
        c = coeff_c()
        for star in range(3):
            blk = _wfs_block(star, 2)
            for k in range(3):
                raw = self.curvature(blk[:, PS[k]])
                comp = self.curvature(blk[:, PS[k]] - c[k] * blk[:, PUP[k]])
                with self.subTest(star=star, mode=k):
                    self.assertGreater(raw, 1e-6)           # the raw DM3 mode has curvature
                    self.assertLess(comp / raw, 5e-3)

    def test_pupil_modes_invisible_on_the_1x1(self):
        """Mean gradient of focus/astig over the symmetric pupil is zero (<1e-6 of the 2x2)."""
        A = real_A()
        ratio = np.abs(A[:4, PUP]).max() / np.abs(A[4:, PUP]).max()
        self.assertLess(ratio, 1e-6)

    def test_tilt_columns_agree_between_1x1_and_2x2(self):
        """TT: the mean of the 2x2 slopes equals the 1x1 slope (same FoV)."""
        for star in range(3):
            one, four = _wfs_block(star, 1), _wfs_block(star, 2)
            np.testing.assert_allclose(four[:4, 0].mean(), one[0, 0], rtol=1e-4)
            np.testing.assert_allclose(four[4:, 1].mean(), one[1, 1], rtol=1e-4)


# ---------------------------------------------------------------------------
# 3. all active
# ---------------------------------------------------------------------------
class TestAllActive(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.A = real_A()
        cls.c = coeff_c()
        cls.T = change_of_basis(cls.c)
        cls.R = recon(cls.A)

    def test_shape_and_no_zero_column(self):
        self.assertEqual(self.R.shape, (8, sum(N_SLOPES)))
        self.assertTrue(np.all(np.abs(self.R).sum(axis=0) > 0))

    def test_left_inverse_of_physical_im(self):
        np.testing.assert_allclose(self.R @ self.A @ self.T, np.eye(8), atol=1e-9)

    def test_inject_generic_physical_vector(self):
        x = np.random.RandomState(1).randn(8)
        np.testing.assert_allclose(self.R @ (self.A @ self.T @ x), x, atol=1e-9)

    def test_pure_pupil_focus_only_pupil_focus_row(self):
        x = np.zeros(8)
        x[PUP[0]] = 1
        s = self.A[:, PUP[0]]                       # DM1 focus alone: p_0 = 1, y_0 = 0
        np.testing.assert_allclose(self.R @ s, x, atol=1e-9)

    def test_raw_dm3_focus_is_plate_scale_plus_c_pupil_focus(self):
        """DM3 focus = m_ps + c DM1 focus: plate-scale row 1, pupil-focus row c."""
        for k in range(3):
            expected = np.zeros(8)
            expected[PS[k]] = 1
            expected[PUP[k]] = self.c[k]
            np.testing.assert_allclose(self.R @ self.A[:, PS[k]], expected, atol=1e-9)

    def test_true_plate_scale_slopes_give_unit_plate_scale_only(self):
        s = true_ps_tilts(self.A, self.c)
        for k in range(3):
            expected = np.zeros(8)
            expected[PS[k]] = 1
            np.testing.assert_allclose(self.R @ s[:, k], expected, atol=1e-9)

    def test_float32_output(self):
        R32 = recon(self.A, dtype=np.float32)
        self.assertEqual(R32.dtype, np.float32)
        np.testing.assert_allclose(R32, self.R, rtol=1e-4, atol=1e-4 * np.abs(self.R).max())


# ---------------------------------------------------------------------------
# 4. two / one active
# ---------------------------------------------------------------------------
class TestPartiallyActive(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.A = real_A()
        cls.c = coeff_c()
        cls.T = change_of_basis(cls.c)
        cls.offs = np.concatenate([[0], np.cumsum(N_SLOPES)])

    def cols(self, wfs):
        return np.arange(self.offs[wfs], self.offs[wfs + 1])

    def test_pairs_recover_tt_cylinder_and_pupil_if_2x2_in_pair(self):
        """Measured relative error of the reconstructed vector: 4e-8 - 2e-7 (limit 1e-5).

        Not exact rounding: the cylinder is fitted from the pixelized tilts and
        compared here with the analytic one (Hessian along the baseline).
        """
        for pair in PAIRS:
            R = recon(self.A, mask_for(pair))
            x = np.zeros(8)
            x[TT] = [0.5, -0.3]
            x[PS] = cylinder_x(pair)
            if 2 in pair:
                x[PUP] = [0.3, -0.2, 0.1]
            xr = R @ (self.A @ self.T @ x)
            with self.subTest(pair=pair):
                np.testing.assert_allclose(xr, x, atol=1e-5 * np.abs(x).max())

    def test_pupil_rows_exactly_zero_without_the_2x2(self):
        R = recon(self.A, mask_for((0, 1)))
        np.testing.assert_array_equal(R[PUP], 0)
        # and the 2x2 columns are zero too
        np.testing.assert_array_equal(R[:, self.cols(2)], 0)

    def test_pupil_rows_nonzero_with_the_2x2(self):
        for pair in ((0, 2), (1, 2)):
            R = recon(self.A, mask_for(pair))
            self.assertTrue(np.all(np.abs(R[PUP]).max(axis=1) > 0))

    def test_inactive_columns_exactly_zero(self):
        for pair in PAIRS:
            R = recon(self.A, mask_for(pair))
            k = ({0, 1, 2} - set(pair)).pop()
            np.testing.assert_array_equal(R[:, self.cols(k)], 0)

    def test_pair_plate_scale_rows_are_a_single_cylinder(self):
        """The 3 plate-scale rows are proportional to one vector (rank 1)."""
        for pair in PAIRS:
            R = recon(self.A, mask_for(pair))
            s = np.linalg.svd(R[PS], compute_uv=False)
            with self.subTest(pair=pair):
                self.assertLess(s[1], 1e-9 * s[0])

    def test_pair_rejects_perpendicular_cylinder_and_saddle(self):
        """Measured leakage into the plate-scale rows: <= 1.5e-7 of the injected amplitude (limit 1e-5)."""
        for pair in PAIRS:
            u, up = pair_frame(STAR_POS, pair)
            R = recon(self.A, mask_for(pair))
            for S in (np.outer(up, up), np.outer(u, up) + np.outer(up, u)):
                x = np.zeros(8)
                x[PS] = 0.3 * hessian_to_coeffs(S, NORMS)
                xr = R @ (self.A @ self.T @ x)
                with self.subTest(pair=pair):
                    self.assertLess(np.abs(xr[PS]).max(), 1e-5 * np.abs(x).max())

    def test_one_active_2x2_gives_tt_and_pupil(self):
        R = recon(self.A, mask_for([2]))
        np.testing.assert_array_equal(R[PS], 0)
        for j in (0, 1):
            np.testing.assert_array_equal(R[:, self.cols(j)], 0)
        x = np.zeros(8)
        x[TT] = [0.5, -0.3]
        x[PUP] = [0.3, -0.2, 0.1]
        np.testing.assert_allclose(R @ (self.A @ self.T @ x), x, atol=1e-9)

    def test_one_active_1x1_gives_tt_only(self):
        for j in (0, 1):
            R = recon(self.A, mask_for([j]))
            np.testing.assert_array_equal(R[PS], 0)
            np.testing.assert_array_equal(R[PUP], 0)
            x = np.zeros(8)
            x[TT] = [0.5, -0.3]
            np.testing.assert_allclose(R @ (self.A @ self.T @ x), x, atol=1e-9)

    def test_ignores_slopes_of_inactive_wfs(self):
        R = recon(self.A, mask_for((0, 2)))
        s = self.A @ self.T @ np.random.RandomState(2).randn(8)
        s2 = s.copy()
        s2[self.cols(1)] = 123.0
        np.testing.assert_allclose(R @ s, R @ s2, atol=1e-12)


# ---------------------------------------------------------------------------
# 5. units: only in the cylinder fit
# ---------------------------------------------------------------------------
class TestUnitInvariance(unittest.TestCase):
    """Rows of one WFS /s and its slope_units *s (a different FoV), its weight *s^2
    (the same weight in arcsec, the user's choice): same physical result."""

    @classmethod
    def setUpClass(cls):
        cls.A = real_A()
        cls.T = change_of_basis(coeff_c())
        cls.offs = np.concatenate([[0], np.cumsum(N_SLOPES)])

    def check(self, mask, wfs, s):
        rows = slice(self.offs[wfs], self.offs[wfs + 1])
        A2 = self.A.copy()
        A2[rows] /= s
        units2 = list(SLOPE_UNITS)
        units2[wfs] *= s
        weights2 = [1.0, 1.0, 1.0]
        weights2[wfs] = s ** 2
        R1 = recon(self.A, mask)
        R2 = recon(A2, mask, wfs_weights=weights2, units=units2)
        expected = R1.copy()
        expected[:, rows] *= s
        np.testing.assert_allclose(R2, expected, rtol=1e-8, atol=1e-10 * np.abs(expected).max())
        # reconstructed modes from the correspondingly scaled slopes are unchanged
        x = np.random.RandomState(4).randn(8)
        s1 = self.A @ self.T @ x
        s2 = A2 @ self.T @ x
        np.testing.assert_allclose(R2 @ s2, R1 @ s1, rtol=1e-8, atol=1e-10)

    def test_three_active(self):
        for wfs, s in itertools.product(range(3), (1.7, 0.6)):
            with self.subTest(wfs=wfs, s=s):
                self.check(None, wfs, s)

    def test_two_active_cylinder(self):
        """The cylinder fit uses the tilts in arcsec: it must not depend on the units."""
        for pair in PAIRS:
            for wfs, s in itertools.product(range(3), (1.7, 0.6)):
                with self.subTest(pair=pair, wfs=wfs, s=s):
                    self.check(mask_for(pair), wfs, s)

    def test_units_do_not_weight_the_slopes(self):
        """Without a cylinder (3 or 1 active) slope_units have no effect: no noise model."""
        for mask in (None, mask_for((2,)), mask_for((0,))):
            with self.subTest(mask=mask):
                np.testing.assert_array_equal(recon(self.A, mask, units=[1.5, 2.0, 2.5]),
                                              recon(self.A, mask, units=[1.0, 1.0, 1.0]))

    def test_without_units_the_cylinder_changes(self):
        """Control: ignoring the unit change gives a different reconstructor."""
        A2 = self.A.copy()
        A2[self.offs[2]:] /= 3.0
        R1 = recon(self.A, mask_for((1, 2)))
        R_wrong = recon(A2, mask_for((1, 2)), wfs_weights=[1, 1, 9])   # units not updated
        self.assertGreater(np.abs(R_wrong[:, self.offs[2]:] * 3.0 - R1[:, self.offs[2]:]).max(),
                           1e-3 * np.abs(R1).max())


# ---------------------------------------------------------------------------
# 6. weights: the user's wfs_weights only
# ---------------------------------------------------------------------------
class TestWeights(unittest.TestCase):

    UNITS = [1.5, 2.0, 2.5]                     # different units on purpose

    @classmethod
    def setUpClass(cls):
        cls.A = real_A()
        cls.T = change_of_basis(coeff_c())
        cls.M = cls.A @ cls.T

    def gls(self, w_per_wfs):
        W = np.diag(np.repeat(w_per_wfs, N_SLOPES).astype(float))
        return np.linalg.solve(self.M.T @ W @ self.M, self.M.T @ W)

    def test_default_is_plain_least_squares(self):
        """Default: equal weights on the normalized slopes, whatever n_sa and units."""
        R = recon(self.A, units=self.UNITS)
        expected = self.gls([1, 1, 1])
        np.testing.assert_allclose(R, expected, rtol=1e-7, atol=1e-9 * np.abs(expected).max())

    def test_wfs_weights_weight_the_slopes(self):
        R = recon(self.A, wfs_weights=[1, 1, 0.1], units=self.UNITS)
        expected = self.gls([1, 1, 0.1])
        np.testing.assert_allclose(R, expected, rtol=1e-7, atol=1e-9 * np.abs(expected).max())

    def test_user_weights_from_a_noise_model_give_the_blue(self):
        """With slope noise of variance (arcsec^2) prop. to n_sa, wfs_weights = u^2/n_sa
        (the user's choice) give the BLUE, never worse than the default on any mode."""
        n_sa = np.array(N_SLOPES) / 2
        Cn = np.diag(np.repeat(n_sa / np.array(self.UNITS) ** 2, N_SLOPES))
        w_blue = list(np.array(self.UNITS) ** 2 / n_sa)
        for mask in (None, mask_for((0, 2)), mask_for((1, 2)), mask_for((0, 1))):
            R_blue = recon(self.A, mask, wfs_weights=w_blue, units=self.UNITS)
            R_def = recon(self.A, mask, units=self.UNITS)
            v_blue = np.diag(R_blue @ Cn @ R_blue.T)
            v_def = np.diag(R_def @ Cn @ R_def.T)
            with self.subTest(mask=mask):
                # Gauss-Markov: Loewner order, hence on every diagonal element
                self.assertTrue(np.all(v_blue <= v_def * (1 + 1e-9)), (v_blue, v_def))


# ---------------------------------------------------------------------------
# 7. backward compatibility
# ---------------------------------------------------------------------------
class TestBackwardCompatibility(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        # 1x1 WFSs only, 5 columns: TT + DM3 plate scale (the old IM layout)
        cls.A = real_A((1, 1, 1))[:, :5]

    def old_call(self, mask=None, w=None):
        return compute_pinv_lo_reconstructor(self.A, STAR_POS, TT, PS, mask, w,
                                             dtype=np.float64)

    def test_explicit_new_defaults_identical(self):
        for mask in (None, mask_for((0, 1)), mask_for((1, 2)), mask_for([0])):
            new = compute_pinv_lo_reconstructor(
                self.A, STAR_POS, TT, PS, mask, n_slopes_per_wfs=[2, 2, 2],
                slope_units=[1, 1, 1], pupil_modes=None, plate_scale_coeff=None,
                dtype=np.float64)
            np.testing.assert_array_equal(new, self.old_call(mask))

    def test_uniform_units_do_not_change_R(self):
        for mask in (None, mask_for((0, 2))):
            new = compute_pinv_lo_reconstructor(
                self.A, STAR_POS, TT, PS, mask, slope_units=[2.0] * 3, dtype=np.float64)
            np.testing.assert_allclose(new, self.old_call(mask), rtol=1e-8,
                                       atol=1e-10 * np.abs(new).max())

    def test_three_active_is_pinv(self):
        np.testing.assert_allclose(self.old_call(), np.linalg.pinv(self.A), rtol=1e-6,
                                   atol=1e-8 * np.abs(self.old_call()).max())

    def test_weights_unchanged(self):
        w = [1.0, 0.3, 4.0]
        W = np.diag(np.repeat(w, 2))
        expected = np.linalg.solve(self.A.T @ W @ self.A, self.A.T @ W)
        np.testing.assert_allclose(self.old_call(w=w), expected, rtol=1e-7,
                                   atol=1e-9 * np.abs(expected).max())


# ---------------------------------------------------------------------------
# 8. errors
# ---------------------------------------------------------------------------
class TestErrors(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.A = real_A()
        cls.c = coeff_c()

    def call(self, A=None, **kw):
        args = dict(n_slopes_per_wfs=N_SLOPES, slope_units=SLOPE_UNITS, pupil_modes=PUP,
                    plate_scale_coeff=self.c)
        args.update(kw)
        return compute_pinv_lo_reconstructor(self.A if A is None else A, STAR_POS,
                                             args.pop('tt', TT), args.pop('ps', PS), **args)

    def test_reference_call_works(self):
        self.call()

    def test_2x2_without_pupil_modes(self):
        with self.assertRaises(ValueError):
            self.call(pupil_modes=None, plate_scale_coeff=None, A=self.A[:, :5])

    def test_pupil_modes_without_coeff(self):
        with self.assertRaises(ValueError):
            self.call(plate_scale_coeff=None)

    def test_wrong_coeff_shape(self):
        with self.assertRaises(ValueError):
            self.call(plate_scale_coeff=[0.2, 0.2])

    def test_columns_not_covered_once(self):
        with self.assertRaises(ValueError):
            self.call(pupil_modes=[4, 6, 7])                  # overlaps ps, 5 missing
        with self.assertRaises(ValueError):
            self.call(pupil_modes=[5, 6])                     # 2 pupil modes
        with self.assertRaises(ValueError):
            self.call(A=self.A[:, :7])                        # column 7 missing in the IM
        with self.assertRaises(ValueError):
            self.call(pupil_modes=[5, 6, 8])                  # 8 does not exist

    def test_slope_count_inconsistent_with_im(self):
        with self.assertRaises(ValueError):
            self.call(n_slopes_per_wfs=[2, 2, 4])

    def test_bad_n_slopes(self):
        for n in ([2, 2], [2, 2, 3], [0, 2, 8], [2, 2, 1]):
            with self.subTest(n=n), self.assertRaises(ValueError):
                self.call(n_slopes_per_wfs=n)

    def test_bad_slope_units(self):
        for u in ([2.0, 2.0], [2.0, 0.0, 2.0], [2.0, -1.0, 2.0]):
            with self.subTest(u=u), self.assertRaises(ValueError):
                self.call(slope_units=u)


# ---------------------------------------------------------------------------
# 9. ParamsManager
# ---------------------------------------------------------------------------
def _params(method, **kw):
    p = {'sigma2_in_nm2': 0.0, 'noise_elong_model': False, 'naThicknessInM': 0.0,
         'tGparameter': 0.0, 'n_low_modes_zero_filt': 0, 'reconstructor_method': method,
         'tt_modes': None, 'plate_scale_modes': None, 'pupil_modes': None,
         'wfs_weights': None}
    p.update(kw)
    return p


class TestPupilModesKey(unittest.TestCase):

    LO = dict(tt_modes=[0, 1], plate_scale_modes=[2, 3, 4])

    def test_ok_with_pinv_lo(self):
        _check_recon_method_keys('ngs', _params('pinv_lo', pupil_modes=[5, 6, 7], **self.LO))

    def test_rejected_without_pinv_lo(self):
        for method in (None, 'mmse', 'pinv'):
            with self.subTest(method=method), self.assertRaises(ValueError):
                _check_recon_method_keys('ngs', _params(method, pupil_modes=[5, 6, 7]))

    def test_top_level_raises(self):
        pm = ParamsManager.__new__(ParamsManager)
        pm.verbose = False
        pm.params = {'reconstruction': {'pupil_modes': [5, 6, 7]}}
        with self.assertRaises(ValueError):
            pm._extract_advanced_params()

    def test_sub_section_is_parsed(self):
        pm = ParamsManager.__new__(ParamsManager)
        pm.verbose = False
        pm.params = {'reconstruction': {'ngs': dict(
            reconstructor_method='pinv_lo', tt_modes=[0, 1], plate_scale_modes=[2, 3, 4],
            pupil_modes=[5, 6, 7])}}
        pm._extract_advanced_params()
        self.assertEqual(pm.ngs_recon_params['pupil_modes'], [5, 6, 7])
        self.assertIsNone(pm.lgs_recon_params['pupil_modes'])


def _dm_params(arr, mask):
    return {'dm_array': arr.astype(np.float32), 'dm_mask': mask.astype(np.float32)}


class TestPlateScaleCoeffMethod(unittest.TestCase):

    def make(self):
        pm = ParamsManager.__new__(ParamsManager)
        pm.pixel_pupil = N_PUP
        dms = {0: _dm_params(DM1, MASK1), 2: _dm_params(DM3, MASK3)}
        pm.get_component_params = lambda idx, **kw: dms[idx]
        return pm

    def test_equals_function_on_same_arrays(self):
        pm = self.make()
        # components: DM1 modes 0..4 -> columns 0..4, DM3 modes 2,3,4 -> columns 5..7
        got = pm._plate_scale_coeff([[0, 1, 2, 3, 4], [2, 3, 4]], [0, 2], [2, 3, 4], [5, 6, 7])
        expected = compute_plate_scale_coeff(
            DM1[:, :, 2:].astype(np.float32), MASK1, DM3[:, :, 2:].astype(np.float32), MASK3,
            N_PUP)
        np.testing.assert_allclose(got, expected, rtol=1e-12)
        np.testing.assert_allclose(got, (PUP_DIAM_M / (2 * R_DM3)) ** 2, atol=1e-6)

    def test_wrong_layouts_raise(self):
        pm = self.make()
        modes, comps = [[0, 1, 2, 3, 4], [2, 3, 4]], [0, 2]
        with self.assertRaises(ValueError):          # pupil columns across the two DMs
            pm._plate_scale_coeff(modes, comps, [3, 4, 5], [5, 6, 7])
        with self.assertRaises(ValueError):          # ps columns across the two DMs
            pm._plate_scale_coeff(modes, comps, [2, 3, 4], [4, 5, 6])
        with self.assertRaises(ValueError):          # both on the same DM
            pm._plate_scale_coeff(modes, comps, [0, 1, 2], [2, 3, 4])
        with self.assertRaises(ValueError):          # different modes / order
            pm._plate_scale_coeff([[0, 1, 2, 3, 4], [2, 4, 3]], comps, [2, 3, 4], [5, 6, 7])
        with self.assertRaises(ValueError):          # different modes
            pm._plate_scale_coeff([[0, 1, 2, 3, 4], [2, 3, 5]], comps, [2, 3, 4], [5, 6, 7])
        with self.assertRaises(ValueError):          # not the modes 2-4 of SPECULA
            pm._plate_scale_coeff([[0, 1, 3, 4, 5], [3, 4, 5]], comps, [2, 3, 4], [5, 6, 7])


# column layout of the assembled IM of the ParamsManager tests: component 0 (DM1,
# modes 0..4) then component 1 (DM3, modes 2..4): TT 0,1 | pupil 2,3,4 | plate scale 5,6,7
PM_TT, PM_PUP, PM_PS = [0, 1], [2, 3, 4], [5, 6, 7]
PM_ORDER = PM_TT + PM_PUP + PM_PS                    # real_A columns -> assembled columns
PM_COLS = [0, 1, 5, 6, 7, 2, 3, 4]                   # real_A column of each assembled column
CONFIG = 'params_morfeo_standard.yml'


class TestTomographicReconstructorPupil(unittest.TestCase):

    def setUp(self):
        self.A = real_A()[:, PM_COLS]                       # float64 reordered
        self.A32 = self.A.astype(cpu_float_dtype)
        self.c = coeff_c()
        self.pupil_modes = PM_PUP
        self.recon_params = {'reconstructor_method': 'pinv_lo', 'tt_modes': PM_TT,
                             'plate_scale_modes': PM_PS, 'pupil_modes': PM_PUP,
                             'wfs_weights': None, 'noise_elong_model': False}
        pm = ParamsManager.__new__(ParamsManager)
        pm.params_file = f'/some/dir/{CONFIG}'
        pm.im_dir = pm.rec_dir = pm.cov_dir = None
        pm.verbose = False
        pm.pixel_pupil = N_PUP
        pm.wfs_list = [{'name': f'sh_ngs{i + 1}', 'index': i + 1} for i in range(3)]
        pm.ngs_recon_params = self.recon_params
        self.pm = pm

        def get_wfs_params(wtype, idx, xp_local=np):
            return {'gs_pol_coo': list(polar_coo(STAR_POS[idx - 1])),
                    'idx_valid_sa': idx_valid(N_SUBAPS[idx - 1]),
                    'wfs_fov_arcsec': FOV_ARCSEC}
        pm.get_wfs_params = get_wfs_params
        dms = {0: _dm_params(DM1, MASK1), 2: _dm_params(DM3, MASK3)}
        self.ref_calls = []

        def reference_tilts(wfs_type, component_type, mode_indices, component_indices,
                            columns, slope_method='derivatives'):
            self.ref_calls.append(list(columns))
            return self.A[:, list(columns)].copy()           # unrotated WFSs: same slopes

        patches = [
            mock.patch.object(pm, 'compute_interaction_matrices', return_value={}, create=True),
            mock.patch.object(pm, 'assemble_interaction_matrices',
                              side_effect=lambda **kw: (self.A32.copy(), N_SLOPES,
                                                        [[0, 1, 2, 3, 4], [2, 3, 4]], [0, 2]),
                              create=True),
            mock.patch.object(pm, 'get_component_params',
                              side_effect=lambda idx, **kw: dms[idx], create=True),
            mock.patch.object(pm, 'compute_reference_tilts', side_effect=reference_tilts,
                              create=True),
        ]
        for p in patches:
            p.start()
            self.addCleanup(p.stop)
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = tmp.name
        self.compute_im = pm.compute_interaction_matrices

    def rec(self, **kw):
        kw.setdefault('output_dir', self.dir)
        return self.pm.compute_tomographic_reconstructor(
            r0=0.15, L0=25.0, wfs_type='ngs', component_type='dm', verbose=False, **kw)

    def direct(self, mask=None, weights=None):
        tilts = None
        if mask is not None and sum(mask) == 2:
            tilts = self.A[:, PM_PS] - self.A[:, PM_PUP] * self.c
        return compute_pinv_lo_reconstructor(
            self.A32, STAR_POS, PM_TT, PM_PS, mask, weights,
            n_slopes_per_wfs=N_SLOPES, slope_units=SLOPE_UNITS, pupil_modes=PM_PUP,
            plate_scale_coeff=self.c, plate_scale_tilts=tilts, dtype=cpu_float_dtype)

    def files(self):
        return sorted(os.listdir(self.dir))

    def test_split_rows_equal_direct_reconstructor(self):
        out = self.rec(save=False)
        full = self.direct()
        lo_rows = sorted(PM_TT + PM_PS)
        self.assertEqual(out['reconstructor'].shape, (5, sum(N_SLOPES)))
        self.assertEqual(out['reconstructor_pupil'].shape, (3, sum(N_SLOPES)))
        np.testing.assert_allclose(out['reconstructor'], full[lo_rows], rtol=1e-4,
                                   atol=1e-5 * np.abs(full).max())
        np.testing.assert_allclose(out['reconstructor_pupil'], full[sorted(PM_PUP)], rtol=1e-4,
                                   atol=1e-5 * np.abs(full).max())
        self.assertEqual(out['reconstructor_method'], 'pinv_lo')
        self.assertIsNone(out['rec_pupil_path'])           # nothing saved

    def test_masks_two_active_use_true_plate_scale_reference(self):
        for mask in ([True, False, True], [False, True, True], [True, True, False]):
            out = self.rec(save=False, active_wfs_mask=mask)
            full = self.direct(mask)
            with self.subTest(mask=mask):
                np.testing.assert_allclose(out['reconstructor'], full[sorted(PM_TT + PM_PS)],
                                           rtol=1e-4, atol=1e-5 * np.abs(full).max())
                np.testing.assert_allclose(out['reconstructor_pupil'], full[sorted(PM_PUP)],
                                           rtol=1e-4, atol=1e-5 * np.abs(full).max())
        # the reference tilts were asked for plate scale and pupil columns
        self.assertTrue(all(c == PM_PS + PM_PUP for c in self.ref_calls))
        self.assertEqual(len(self.ref_calls), 3)

    def test_warning_when_no_wfs_sees_the_pupil_modes(self):
        # all 1x1: the 2x2 block replaced by its mean x and y slopes
        A_1x1 = np.vstack([self.A[:4], self.A[4:8].mean(axis=0), self.A[8:].mean(axis=0)])
        self.pm.get_wfs_params = lambda wtype, idx, xp_local=np: {
            'gs_pol_coo': list(polar_coo(STAR_POS[idx - 1])),
            'idx_valid_sa': idx_valid(1), 'wfs_fov_arcsec': FOV_ARCSEC}
        with mock.patch.object(self.pm, 'assemble_interaction_matrices',
                               side_effect=lambda **kw: (A_1x1.astype(cpu_float_dtype),
                                                         [2, 2, 2],
                                                         [[0, 1, 2, 3, 4], [2, 3, 4]], [0, 2])):
            with self.assertWarnsRegex(UserWarning, "pupil modes are not seen"):
                out = self.rec(save=False)
        self.assertTrue(np.all(out['reconstructor_pupil'] == 0))

    def test_pupil_rows_zero_when_2x2_inactive(self):
        out = self.rec(save=False, active_wfs_mask=[True, True, False])
        np.testing.assert_array_equal(out['reconstructor_pupil'], 0)

    def test_files_saved_with_expected_names(self):
        out = self.rec(save=True)
        base = f'rec_params_morfeo_standard_ngs_dm_r00.150_L025.0_pinvlo_pup'
        self.assertEqual(out['rec_filename'], base + '.fits')
        self.assertEqual(self.files(), [base + '.fits', base + '_pupil.fits'])
        self.assertEqual(out['rec_path'], os.path.join(self.dir, base + '.fits'))
        self.assertEqual(out['rec_pupil_path'], os.path.join(self.dir, base + '_pupil.fits'))
        self.assertEqual(os.path.basename(out['rec_pupil_path']),
                         _pupil_filename(out['rec_filename']))
        from specula.data_objects.recmat import Recmat
        np.testing.assert_allclose(Recmat.restore(out['rec_path']).recmat, out['reconstructor'])
        np.testing.assert_allclose(Recmat.restore(out['rec_pupil_path']).recmat,
                                   out['reconstructor_pupil'])

    def test_names_with_weights_and_mask(self):
        self.recon_params['wfs_weights'] = [1.0, 1.0, 0.1]
        out = self.rec(save=True, active_wfs_mask=[True, False, True])
        base = 'rec_params_morfeo_standard_ngs_dm_r00.150_L025.0_pinvlo_pup_w1-1-0.1'
        # the active-WFS suffix _v<mask> stays the last one
        self.assertEqual(self.files(), [base + '_pupil_v101.fits', base + '_v101.fits'])
        self.assertEqual(out['rec_filename'], base + '_v101.fits')

    def test_pupil_filename_helper(self):
        self.assertEqual(_pupil_filename('a_b.fits'), 'a_b_pupil.fits')
        self.assertEqual(_pupil_filename('a_pinvlo_pup_v011.fits'), 'a_pinvlo_pup_pupil_v011.fits')

    def test_fewer_slopes_than_modes_warns(self):
        # the 2x2 alone with 2 valid subapertures: 4 slopes for TT + 3 pupil modes
        A = real_A()
        n_slopes = [2, 2, 4]
        rows = np.r_[0:4, 4:6, 8:10]                     # 2 x and 2 y slopes of the 2x2
        with self.assertWarnsRegex(UserWarning, "condition number"):
            compute_pinv_lo_reconstructor(
                A[rows], STAR_POS, TT, PS, active_wfs_mask=[False, False, True],
                n_slopes_per_wfs=n_slopes, pupil_modes=PUP, plate_scale_coeff=coeff_c())

    def test_mask_smaller_than_pupil_raises(self):
        with self.assertRaises(ValueError):
            compute_plate_scale_coeff(DM1[:, :, 2:], MASK1, DM3[:, :, 2:], MASK3,
                                      2 * max(MASK1.shape))

    def test_index_out_of_range_raises_value_error(self):
        pm = ParamsManager.__new__(ParamsManager)
        with self.assertRaises(ValueError):
            pm._plate_scale_coeff([[0, 1, 2, 3, 4], [2, 3, 4]], [0, 2], [2, 3, 4], [5, 6, 8])

    def test_skip_existing_needs_both_files(self):
        out1 = self.rec(save=True, skip_existing=True)
        self.assertFalse(out1['skipped'])
        self.compute_im.reset_mock()
        out2 = self.rec(save=True, skip_existing=True)
        self.assertTrue(out2['skipped'])
        self.assertIsNone(out2['reconstructor'])
        self.assertIsNone(out2['reconstructor_pupil'])
        self.assertEqual(out2['rec_pupil_path'], out1['rec_pupil_path'])
        self.compute_im.assert_not_called()
        # only one of the two files: recomputed, and the missing one is written again
        for victim in ('rec_path', 'rec_pupil_path'):
            os.remove(out1[victim])
            self.compute_im.reset_mock()
            out3 = self.rec(save=True, skip_existing=True)
            with self.subTest(missing=victim):
                self.assertFalse(out3['skipped'])
                self.compute_im.assert_called_once()
                self.assertTrue(os.path.isfile(out1['rec_path']))
                self.assertTrue(os.path.isfile(out1['rec_pupil_path']))

    def test_without_pupil_modes_nothing_changes(self):
        # 5-column IM of 1x1 WFSs, no pupil_modes
        A5 = real_A((1, 1, 1))[:, :5].astype(cpu_float_dtype)
        self.pm.assemble_interaction_matrices = mock.Mock(
            side_effect=lambda **kw: (A5.copy(), [2, 2, 2], [[0, 1, 2, 3, 4]], [0]))
        self.pm.get_wfs_params = lambda wtype, idx, xp_local=np: {
            'gs_pol_coo': list(polar_coo(STAR_POS[idx - 1])),
            'idx_valid_sa': idx_valid(1), 'wfs_fov_arcsec': FOV_ARCSEC}
        self.recon_params.update(pupil_modes=None, plate_scale_modes=PS, tt_modes=TT)
        out = self.rec(save=True, skip_existing=True)
        self.assertIsNone(out['reconstructor_pupil'])
        self.assertIsNone(out['rec_pupil_path'])
        self.assertNotIn('_pup', out['rec_filename'])
        self.assertTrue(out['rec_filename'].endswith('_pinvlo.fits'))
        self.assertEqual(self.files(), [out['rec_filename']])
        self.assertEqual(out['reconstructor'].shape, (5, 6))
        expected = compute_pinv_lo_reconstructor(A5, STAR_POS, TT, PS, dtype=cpu_float_dtype)
        np.testing.assert_allclose(out['reconstructor'], expected, rtol=1e-5,
                                   atol=1e-6 * np.abs(expected).max())
        # skip works with the single file
        out2 = self.rec(save=True, skip_existing=True)
        self.assertTrue(out2['skipped'])
        self.assertIsNone(out2['rec_pupil_path'])

    def test_wrong_layout_raises_before_reconstructing(self):
        self.recon_params['pupil_modes'] = [2, 3, 5]              # mixes the two DMs
        with self.assertRaises(ValueError):
            self.rec(save=False)


if __name__ == '__main__':
    unittest.main()
