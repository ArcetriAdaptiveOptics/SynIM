"""
MMSE LO reconstructor: tip-tilt + true plate scale (+ pupil focus/astigmatisms),
3 NGSs (the third a 2x2 Shack-Hartmann when pupil modes are used).

Model (see compute_mmse_lo_reconstructor, assemble_lo_prior): y = physical LO
modes, x_DM = T y (T = identity except T[pup_k, ps_k] = -c_k), slopes s = A T y + n,
prior Cx on y, noise Cn. The estimator is R = (M^T Cn^-1 M + Cx^-1)^-1 M^T Cn^-1,
M = A T, equivalently R = Cx M^T (M Cx M^T + Cn)^-1 (Woodbury).

Setup of the physical tests: the real SynIM interaction matrices (Zernike DMs,
columns TT | DM3 plate scale | DM1 pupil) of test_pinv_lo_pupil, see its header.

Tests with a physically predictable result:
  A. assemble_lo_prior: one layer at the plate-scale DM (h_l = h_ps, D_l = D_ps)
     gives C_pp = C_l; a quadratic mode at height h and diameter D is a plate
     scale p = (h/h_ps)(D_ps/D)^2 a, so C_pp scales as h^2 and D^-4; the layers add
     linearly with their Cn2 weights; no turbulence above the ground (no plate
     scale) is an error.
  B. compute_mmse_lo_reconstructor: Woodbury identity; with vanishing noise (or an
     infinitely broad prior) the MMSE tends to the weighted pseudo-inverse of
     pinv_lo; shrinkage of a mode by the prior of the modes that mimic it, checked
     against a scalar formula (Sherman-Morrison) written independently;
     regularization grows with the noise.
  C. The layer -> plate-scale mapping of the prior, with real SynIM IMs: the
     slopes of a Zernike focus/astigmatism on a layer at h_l, Noll-normalized on
     its own disk of radius R_l, equal p times those of the true plate-scale mode.
  D. Manager level: key checks, effective method, file names, and the
     end-to-end compute_tomographic_reconstructor with 'mmse_lo' (mocked IMs,
     prior and noise).

Tolerances: identities (Woodbury, linearity, scalings) to rounding (1e-9
relative, float64). Limits (pinv limits 1e-6, pixelized layer mapping) are given
with the residual measured when the tests were written (see the docstrings).
"""
import os
import tempfile
import unittest
import warnings
from unittest import mock

import numpy as np

import synim
from synim import cpu_float_dtype
from astropy.io import fits
from specula.data_objects.ifunc import IFunc
from specula.lib.modal_base_generator import compute_ifs_covmat
from synim.params_manager import (ParamsManager, _check_recon_method_keys,
                                  _effective_method, _pupil_filename)
from synim.params_utils import (assemble_lo_prior, compute_plate_scale_coeff, compute_mmse_lo_reconstructor,
                                compute_pinv_lo_reconstructor)

from .test_pinv_lo import STAR_POS, FOV_ARCSEC
from .test_pinv_lo_pupil import (TT, PS, PUP, N_SLOPES, SLOPE_UNITS, PITCH, R_DM3,
                                 R_PUP, H_DM3_M, N_PUP, MASK1, MASK3, DM1, DM3,
                                 _wfs_block, _params, real_A, coeff_c, change_of_basis,
                                 zernike_dm, sh_im, polar_coo, idx_valid, _dm_params,
                                 PM_COLS, PM_TT, PM_PS, PM_PUP)
from .test_rec_skip_existing import _make_pm

TOL = 1e-9
S_TT, S_PS, S_PUP = 1.0e4, 1.0e3, 1.0e3       # prior variances [nm^2] of the toy priors
N_VAR = 1.0e-5                                 # slope noise variance (slopes ~ 5e-5 / nm)


def random_spd(n, seed, scale=1.0):
    b = np.random.RandomState(seed).randn(n, n)
    return scale * (b @ b.T + n * np.eye(n))


def toy_prior(n_modes=8, seed=5):
    """A full SPD prior on the 8 physical modes, with tt-pupil-plate scale correlations."""
    return random_spd(n_modes, seed, scale=300.0)


def mask_rows(active, n_slopes=tuple(N_SLOPES)):
    offs = np.concatenate([[0], np.cumsum(n_slopes)])
    return np.concatenate([np.arange(offs[i], offs[i + 1]) for i in active])


# ---------------------------------------------------------------------------
# A. assemble_lo_prior
# ---------------------------------------------------------------------------
class TestAssembleLoPrior(unittest.TestCase):

    H_PS, D_PS = 13000.0, 18.0

    def setUp(self):
        self.C_l = random_spd(3, 1)
        self.C_l2 = random_spd(3, 2, scale=0.5)
        self.c = np.array([0.2, 0.3, 0.25])
        self.C_tq5 = random_spd(5, 3)
        self.C_tq2 = random_spd(2, 4)

    def build(self, C_layers, w, h, D, pupil=True, **kw):
        if pupil:
            args = dict(n_modes=8, tt_modes=TT, plate_scale_modes=PS, C_tq=self.C_tq5,
                        pupil_modes=PUP, plate_scale_coeff=self.c)
        else:
            args = dict(n_modes=5, tt_modes=TT, plate_scale_modes=PS, C_tq=self.C_tq2)
        args.update(kw)
        return assemble_lo_prior(C_layers=C_layers, layer_weights=w, layer_heights=h,
                                 layer_diameters=D, ps_height=self.H_PS,
                                 ps_diameter=self.D_PS, **args)

    def test_layer_at_the_plate_scale_dm(self):
        C = self.build([self.C_l], [1.0], [self.H_PS], [self.D_PS])
        np.testing.assert_allclose(C[np.ix_(PS, PS)], self.C_l, rtol=TOL)
        np.testing.assert_allclose(C[np.ix_(PUP, PS)], self.c[:, None] * self.C_l, rtol=TOL)
        np.testing.assert_allclose(C[np.ix_(PS, PUP)], (self.c[:, None] * self.C_l).T, rtol=TOL)
        np.testing.assert_allclose(C[np.ix_(TT + PUP, TT + PUP)], self.C_tq5, rtol=TOL)
        np.testing.assert_array_equal(C[np.ix_(TT, PS)], 0)          # tilts odd, ps even
        np.testing.assert_array_equal(C[np.ix_(PS, TT)], 0)
        np.testing.assert_allclose(C, C.T, rtol=0, atol=1e-12)
        self.assertGreater(np.linalg.eigvalsh(C)[0], 0)

    def test_without_pupil_modes(self):
        C = self.build([self.C_l], [1.0], [self.H_PS], [self.D_PS], pupil=False)
        self.assertEqual(C.shape, (5, 5))
        np.testing.assert_allclose(C[np.ix_(PS, PS)], self.C_l, rtol=TOL)
        np.testing.assert_allclose(C[np.ix_(TT, TT)], self.C_tq2, rtol=TOL)
        np.testing.assert_array_equal(C[np.ix_(TT, PS)], 0)

    def test_height_scaling(self):
        """h -> 2h: p doubles, C_pp x4 and C_qp x2."""
        C1 = self.build([self.C_l], [1.0], [self.H_PS], [self.D_PS])
        C2 = self.build([self.C_l], [1.0], [2 * self.H_PS], [self.D_PS])
        np.testing.assert_allclose(C2[np.ix_(PS, PS)], 4 * C1[np.ix_(PS, PS)], rtol=TOL)
        np.testing.assert_allclose(C2[np.ix_(PUP, PS)], 2 * C1[np.ix_(PUP, PS)], rtol=TOL)
        np.testing.assert_allclose(C2[np.ix_(TT + PUP, TT + PUP)], C1[np.ix_(TT + PUP, TT + PUP)],
                                   rtol=TOL)

    def test_diameter_scaling(self):
        """D -> 2D with the same C_l (same normalized shape): a x1/4, so C_pp and C_qp /16."""
        C1 = self.build([self.C_l], [1.0], [self.H_PS], [self.D_PS])
        C2 = self.build([self.C_l], [1.0], [self.H_PS], [2 * self.D_PS])
        np.testing.assert_allclose(C2[np.ix_(PS, PS)], C1[np.ix_(PS, PS)] / 16, rtol=TOL)
        np.testing.assert_allclose(C2[np.ix_(PUP, PS)], C1[np.ix_(PUP, PS)] / 16, rtol=TOL)

    def test_weights_are_linear(self):
        h, D = [6000.0, 20000.0], [14.0, 24.0]
        C = self.build([self.C_l, self.C_l2], [0.3, 0.7], h, D)
        ca = self.build([self.C_l], [1.0], h[:1], D[:1])
        cb = self.build([self.C_l2], [1.0], h[1:], D[1:])
        for idx in (np.ix_(PS, PS), np.ix_(PUP, PS)):
            np.testing.assert_allclose(C[idx], 0.3 * ca[idx] + 0.7 * cb[idx], rtol=TOL)

    def test_ground_layer_only_raises(self):
        with self.assertRaisesRegex(ValueError, "not positive definite"):
            self.build([self.C_l], [1.0], [0.0], [self.D_PS], pupil=False)

    def test_ground_layer_only_raises_with_pupil_modes(self):
        # C_pp = C_qp = 0: the plate-scale block is zero
        with self.assertRaises(ValueError):
            self.build([self.C_l], [1.0], [0.0], [self.D_PS])

    def test_ground_plus_altitude_is_ok(self):
        C = self.build([self.C_l, self.C_l2], [0.5, 0.5], [0.0, 10000.0], [18.0, 18.0])
        self.assertGreater(np.linalg.eigvalsh(C)[0], 0)

    def test_pupil_modes_without_coeff_raises(self):
        with self.assertRaises(ValueError):
            self.build([self.C_l], [1.0], [self.H_PS], [self.D_PS], plate_scale_coeff=None)

    def test_wrong_ctq_shape_raises(self):
        with self.assertRaises(ValueError):
            self.build([self.C_l], [1.0], [self.H_PS], [self.D_PS], C_tq=self.C_tq2)
        with self.assertRaises(ValueError):
            self.build([self.C_l], [1.0], [self.H_PS], [self.D_PS], pupil=False,
                       C_tq=self.C_tq5)


# ---------------------------------------------------------------------------
# B. compute_mmse_lo_reconstructor
# ---------------------------------------------------------------------------
class TestMmseLoReconstructor(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.A = real_A()
        cls.c = coeff_c()
        cls.T = change_of_basis(cls.c)
        cls.M = cls.A @ cls.T
        cls.Cx = toy_prior()

    def mmse(self, A, Cx, Cn_inv, pupil=True, dtype=np.float64):
        kw = dict(pupil_modes=PUP, plate_scale_coeff=self.c) if pupil else {}
        return compute_mmse_lo_reconstructor(A, Cx, Cn_inv, TT, PS, dtype=dtype, **kw)

    def noise_inv(self, factors, n_slopes=N_SLOPES, sigma2=N_VAR):
        return np.diag(1.0 / (sigma2 * np.repeat(factors, n_slopes)))

    def test_woodbury_all_active(self):
        Cn = np.diag(N_VAR * np.repeat([1.0, 2.0, 0.5], N_SLOPES))
        R = self.mmse(self.A, self.Cx, np.linalg.inv(Cn))
        expected = self.Cx @ self.M.T @ np.linalg.inv(self.M @ self.Cx @ self.M.T + Cn)
        self.assertEqual(R.dtype, np.float64)
        self.assertEqual(R.shape, (8, sum(N_SLOPES)))
        np.testing.assert_allclose(R, expected, rtol=TOL, atol=TOL * np.abs(expected).max())

    def test_woodbury_single_active_star(self):
        """Only the rows of the active star are passed: its R equals the Woodbury form."""
        for star in range(3):
            rows = mask_rows([star])
            Cn = N_VAR * np.eye(len(rows))
            Ms = self.M[rows]
            R = self.mmse(self.A[rows], self.Cx, np.linalg.inv(Cn))
            expected = self.Cx @ Ms.T @ np.linalg.inv(Ms @ self.Cx @ Ms.T + Cn)
            with self.subTest(star=star):
                np.testing.assert_allclose(R, expected, rtol=TOL,
                                           atol=TOL * np.abs(expected).max())

    def test_float32_output(self):
        Cn_inv = self.noise_inv([1, 1, 1])
        R32 = self.mmse(self.A, self.Cx, Cn_inv, dtype=np.float32)
        R64 = self.mmse(self.A, self.Cx, Cn_inv)
        self.assertEqual(R32.dtype, np.float32)
        np.testing.assert_allclose(R32, R64, rtol=1e-4, atol=1e-5 * np.abs(R64).max())

    def pinv_lo(self, weights):
        return compute_pinv_lo_reconstructor(
            self.A, STAR_POS, TT, PS, None, weights, n_slopes_per_wfs=N_SLOPES,
            slope_units=SLOPE_UNITS, pupil_modes=PUP, plate_scale_coeff=self.c,
            dtype=np.float64)

    def test_zero_noise_limit_is_weighted_pinv_lo(self):
        """Cn = sigma^2 diag(f_wfs), sigma -> 0 (slope noise 1e-14, ~1e-9 of the prior signal): R -> pinv_lo
        with wfs_weights = 1/f. Measured relative difference 2e-9 (limit 1e-6)."""
        f = np.array([1.0, 2.5, 0.4])
        sigma2 = 1e-14                                # slopes^2: far below any prior signal
        R = self.mmse(self.A, self.Cx, self.noise_inv(f, sigma2=sigma2))
        ref = self.pinv_lo(list(1.0 / f))
        rel = np.abs(R - ref).max() / np.abs(ref).max()
        self.assertLess(rel, 1e-6, rel)

    def test_broad_prior_limit_is_weighted_pinv_lo(self):
        """Cx x 1e10: measured relative difference 2e-10 (limit 1e-6)."""
        f = np.array([1.0, 2.5, 0.4])
        R = self.mmse(self.A, self.Cx * 1e10, self.noise_inv(f))
        ref = self.pinv_lo(list(1.0 / f))
        rel = np.abs(R - ref).max() / np.abs(ref).max()
        self.assertLess(rel, 1e-6, rel)

    def test_zero_noise_limit_1x1_without_pupil_modes(self):
        A5 = real_A((1, 1, 1))[:, :5]
        Cx = random_spd(5, 8, scale=300.0)
        R = compute_mmse_lo_reconstructor(A5, Cx, np.eye(6) / 1e-14, TT, PS, dtype=np.float64)
        ref = compute_pinv_lo_reconstructor(A5, STAR_POS, TT, PS, dtype=np.float64)
        np.testing.assert_allclose(R, ref, rtol=0, atol=1e-6 * np.abs(ref).max())

    def test_1x1_without_pupil_modes_woodbury(self):
        A5 = real_A((1, 1, 1))[:, :5]
        Cx = random_spd(5, 9, scale=300.0)
        Cn = N_VAR * np.eye(6)
        R = compute_mmse_lo_reconstructor(A5, Cx, np.linalg.inv(Cn), TT, PS, dtype=np.float64)
        expected = Cx @ A5.T @ np.linalg.inv(A5 @ Cx @ A5.T + Cn)
        np.testing.assert_allclose(R, expected, rtol=TOL, atol=TOL * np.abs(expected).max())

    def test_shrinkage_of_tip_with_one_1x1_star(self):
        """One 1x1 star (2 slopes), diagonal prior, no pupil modes.

        The tip gain is g = [Cx M^T (M Cx M^T + Cn)^-1 M][tip, tip]. Writing
        S = s_tt m m^T + N' (m: the tip column, N' = the tilt, plate-scale and
        noise covariances in slope space), Sherman-Morrison gives
            g = s_tt u / (1 + s_tt u) = s_tt / (s_tt + 1/u),  u = m^T N'^-1 m,
        i.e. the prior variance over itself plus the variance of the tip as seen
        through everything else (the off-axis tilt of the plate-scale modes is
        indistinguishable from a tip on one star). N' is a 2x2: solved explicitly.
        """
        star = 0
        A5 = real_A((1, 1, 1))[2 * star:2 * star + 2, :5]
        s = np.array([S_TT, S_TT, S_PS, S_PS, S_PS])
        R = compute_mmse_lo_reconstructor(A5, np.diag(s), np.eye(2) / N_VAR, TT, PS,
                                          dtype=np.float64)
        g_code = (R @ A5)[0, 0]

        m = A5[:, 0]
        N = N_VAR * np.eye(2) + s[1] * np.outer(A5[:, 1], A5[:, 1])
        for k in PS:
            N = N + s[k] * np.outer(A5[:, k], A5[:, k])
        det = N[0, 0] * N[1, 1] - N[0, 1] * N[1, 0]
        Ninv = np.array([[N[1, 1], -N[0, 1]], [-N[1, 0], N[0, 0]]]) / det
        u = m @ Ninv @ m
        g_formula = S_TT / (S_TT + 1.0 / u)
        np.testing.assert_allclose(g_code, g_formula, rtol=TOL)
        self.assertLess(g_code, 1.0)
        self.assertGreater(g_code, 0.0)
        # the plate-scale rows are not zero: the off-axis tilt of the star correlates
        # with the plate scale (expected physics, not a leak)
        self.assertGreater(np.abs(R[PS]).max(), 1e-3 * np.abs(R[TT]).max())
        # and a pure tip of 1 nm is partially attributed to the plate scale
        self.assertGreater(np.abs((R @ A5[:, 0])[PS]).max(), 1e-3)

    def test_shrinkage_tends_to_one_without_noise_and_plate_scale_prior(self):
        """No plate-scale variance (1e-12 of S_PS) and tiny noise: tip fully measured."""
        A5 = real_A((1, 1, 1))[:2, :5]
        s = np.array([S_TT, S_TT, 1e-12 * S_PS, 1e-12 * S_PS, 1e-12 * S_PS])
        R = compute_mmse_lo_reconstructor(A5, np.diag(s), np.eye(2) / 1e-16, TT, PS,
                                          dtype=np.float64)
        self.assertAlmostEqual((R @ A5)[0, 0], 1.0, places=6)

    def test_more_noise_more_regularization(self):
        """The norm of the plate-scale rows decreases monotonically with the noise and
        goes to 0 for a huge noise; same for the tip-tilt rows."""
        norms_ps, norms_tt = [], []
        for var in (1e-9, 1e-7, 1e-5, 1e-3, 1e-1, 1e3, 1e8):
            R = self.mmse(self.A, self.Cx, np.eye(self.A.shape[0]) / var)
            norms_ps.append(np.linalg.norm(R[PS]))
            norms_tt.append(np.linalg.norm(R[TT]))
        self.assertTrue(np.all(np.diff(norms_ps) < 0), norms_ps)
        self.assertTrue(np.all(np.diff(norms_tt) < 0), norms_tt)
        self.assertLess(norms_ps[-1], 1e-6 * norms_ps[0])
        self.assertLess(norms_tt[-1], 1e-6 * norms_tt[0])

    def test_pupil_modes_without_coeff_raises(self):
        with self.assertRaises(ValueError):
            compute_mmse_lo_reconstructor(self.A, self.Cx, np.eye(12), TT, PS, pupil_modes=PUP)

    def test_wrong_coeff_shape_raises(self):
        with self.assertRaises(ValueError):
            compute_mmse_lo_reconstructor(self.A, self.Cx, np.eye(12), TT, PS, pupil_modes=PUP,
                                          plate_scale_coeff=[0.2, 0.2])


# ---------------------------------------------------------------------------
# C. layer -> plate-scale mapping with real SynIM interaction matrices
# ---------------------------------------------------------------------------
def layer_slopes(height_m, radius_m, star):
    """(2, 3): 1x1 slopes in a star direction of focus, astig0, astig45 over a layer disc
    of radius radius_m (Noll-normalized over it) at height_m."""
    n = int(round(2 * radius_m / PITCH))
    arr, mask = zernike_dm(n, radius_m)
    return sh_im(arr[:, :, 2:], mask, height_m, STAR_POS[star], 1)


class TestLayerToPlateScaleMapping(unittest.TestCase):
    """A quadratic mode on a layer at h_l (radius R_l) gives, on a 1x1 WFS, tilts equal to
    p times those of the true plate-scale mode of the DM3 (h_ps, R_DM3),
    p = (h_l/h_ps)(R_DM3/R_l)^2: the factor of the prior of assemble_lo_prior.
    The 1x1 slopes see only the mean gradient (tilt linear in the star direction)."""

    # (height, radius): footprints (pupil radius 4 m + h theta, theta = 55") fit in the disc
    CASES = [(6000.0, 7.0), (20000.0, 12.0), (13000.0, R_DM3)]

    @classmethod
    def setUpClass(cls):
        c = coeff_c()
        cls.true_ps = [_wfs_block(s, 1)[:, PS] - c * _wfs_block(s, 1)[:, PUP]
                       for s in range(3)]

    def test_mapping_factor(self):
        """Measured max relative error over the 3 stars and 3 modes: 1.0e-6 (6 km, R 7 m),
        8e-7 (20 km, R 12 m), 1e-8 (13 km, R of DM3); limit 1e-4 (100x margin; the
        IMs are single precision and the shifts are exact pixel multiples or bilinear)."""
        for h, R in self.CASES:
            p = (h / H_DM3_M) * (R_DM3 / R) ** 2
            for star in range(3):
                got = layer_slopes(h, R, star)
                expected = p * self.true_ps[star]
                scale = np.abs(expected).max()
                for k in range(3):
                    err = np.abs(got[:, k] - expected[:, k]).max() / np.abs(expected[:, k]).max()
                    with self.subTest(h=h, R=R, star=star, mode=k):
                        self.assertGreater(np.abs(expected[:, k]).max(), 1e-3 * scale)
                        self.assertLess(err, 1e-4, err)

    def test_control_wrong_factors_are_rejected(self):
        """The test has resolving power: p without the height factor, or with D^-1
        instead of D^-2, is off by far more than the tolerance (focus, star 0)."""
        h, R = 20000.0, 12.0
        got = layer_slopes(h, R, 0)[:, 0]
        e = self.true_ps[0][:, 0]
        for p in ((R_DM3 / R) ** 2, (h / H_DM3_M) * (R_DM3 / R)):
            self.assertGreater(np.abs(got - p * e).max() / np.abs(got).max(), 0.1)


# ---------------------------------------------------------------------------
# D. manager / yml level
# ---------------------------------------------------------------------------
LO = dict(tt_modes=[0, 1], plate_scale_modes=[2, 3, 4])


class TestCheckKeys(unittest.TestCase):

    def check(self, method, **kw):
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', DeprecationWarning)
            _check_recon_method_keys('ngs', _params(method, **kw))

    def test_lo_flag_must_be_bool(self):
        for bad in (1, 'true', None, 0.0):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                self.check('mmse', lo_tt_plate_scale=bad, **LO)

    def test_modes_without_lo_model_rejected(self):
        for method in ('mmse', 'pinv', None):
            with self.subTest(method=method), self.assertRaises(ValueError):
                self.check(method, lo_tt_plate_scale=False, **LO)
            with self.subTest(method=method, pupil=True), self.assertRaises(ValueError):
                self.check(method, pupil_modes=[5, 6, 7])

    def test_lo_without_modes_rejected(self):
        for method in ('mmse', 'pinv'):
            with self.subTest(method=method), self.assertRaises(ValueError):
                self.check(method, lo_tt_plate_scale=True)
            with self.subTest(method=method, only_tt=True), self.assertRaises(ValueError):
                self.check(method, lo_tt_plate_scale=True, tt_modes=[0, 1])
            with self.subTest(method=method, only_ps=True), self.assertRaises(ValueError):
                self.check(method, lo_tt_plate_scale=True, plate_scale_modes=[2, 3, 4])

    def test_pinv_lo_is_deprecated_alias(self):
        with self.assertWarns(DeprecationWarning):
            _check_recon_method_keys('ngs', _params('pinv_lo', **LO))
        with self.assertWarns(DeprecationWarning), self.assertRaises(ValueError):
            _check_recon_method_keys('ngs', _params('pinv_lo'))       # still needs the modes

    def test_pinv_with_lo_accepted_without_warning(self):
        with warnings.catch_warnings():
            warnings.simplefilter('error')
            _check_recon_method_keys('ngs', _params('pinv', lo_tt_plate_scale=True,
                                                    wfs_weights=[1.0, 1.0, 0.1],
                                                    pupil_modes=[5, 6, 7], **LO))

    def test_mmse_with_lo_accepted(self):
        with warnings.catch_warnings():
            warnings.simplefilter('error')
            _check_recon_method_keys('ngs', _params('mmse', lo_tt_plate_scale=True,
                                                    sigma2_in_nm2=100.0,
                                                    pupil_modes=[5, 6, 7], **LO))

    def test_mmse_with_lo_rejects_wfs_weights(self):
        with self.assertRaises(ValueError):
            self.check('mmse', lo_tt_plate_scale=True, wfs_weights=[1.0, 1.0, 1.0], **LO)

    def test_mmse_with_lo_rejects_n_low_modes_zero_filt(self):
        with self.assertRaises(ValueError):
            self.check('mmse', lo_tt_plate_scale=True, n_low_modes_zero_filt=2, **LO)

    def test_wfs_weights_need_pinv_with_lo(self):
        with self.assertRaises(ValueError):
            self.check('pinv', lo_tt_plate_scale=False, wfs_weights=[1.0, 1.0, 1.0])
        with self.assertRaises(ValueError):
            self.check('mmse', wfs_weights=[1.0, 1.0, 1.0])

    def test_plain_methods_unchanged(self):
        for method in ('mmse', 'pinv', None):
            self.check(method)


class TestEffectiveMethod(unittest.TestCase):

    def test_table(self):
        table = {('pinv', True): 'pinv_lo', ('mmse', True): 'mmse_lo',
                 ('pinv_lo', False): 'pinv_lo', ('mmse', False): 'mmse',
                 ('pinv', False): 'pinv', ('pinv_lo', True): 'pinv_lo'}
        for (method, flag), expected in table.items():
            with self.subTest(method=method, flag=flag):
                self.assertEqual(_effective_method(method, flag), expected)


class TestFilename(unittest.TestCase):

    BASE = dict(sigma2_in_nm2=100.0, noise_elong_model=False, naThicknessInM=0.0,
                tGparameter=0.0, wfs_weights=None, pupil_modes=None)

    def name(self, method, mask=None, **kw):
        params = dict(self.BASE)
        params.update(kw)
        pm = _make_pm(params)
        return pm._reconstructor_filename(0.15, 25.0, 'ngs', 'dm', 'derivatives', method,
                                          active_wfs_mask=mask)

    def test_mmse_lo_with_pupil_modes(self):
        n = self.name('mmse_lo', pupil_modes=[5, 6, 7])
        self.assertIn('_lo_pup_var', n)
        self.assertNotIn('_pinvlo', n)
        self.assertTrue(n.endswith('nm2.fits'))

    def test_mmse_lo_without_pupil_modes(self):
        n = self.name('mmse_lo')
        self.assertIn('_lo_var', n)
        self.assertNotIn('_pup', n)

    def test_mmse_lo_differs_from_mmse(self):
        self.assertNotEqual(self.name('mmse_lo'), self.name('mmse'))

    def test_mmse_lo_mask_is_last_suffix_and_noise_before_it(self):
        n = self.name('mmse_lo', mask=[True, False, True], pupil_modes=[5, 6, 7])
        self.assertTrue(n.endswith('nm2_v101.fits'), n)
        self.assertLess(n.index('_lo_pup'), n.index('_var'))

    def test_pinv_with_lo_flag_equals_pinv_lo(self):
        """The yml 'pinv' + lo_tt_plate_scale resolves to 'pinv_lo' before the file name,
        so the names are those of the deprecated 'pinv_lo' (existing files stay valid)."""
        kw = dict(pupil_modes=[5, 6, 7], wfs_weights=[1.0, 1.0, 0.1])
        n_old = self.name('pinv_lo', mask=[True, True, False], **kw)
        n_new = self.name(_effective_method('pinv', True), mask=[True, True, False], **kw)
        self.assertEqual(n_old, n_new)
        self.assertIn('_pinvlo_pup_w1-1-0.1', n_new)


class TestTomographicReconstructorMmseLo(unittest.TestCase):
    """compute_tomographic_reconstructor with lo_tt_plate_scale + 'mmse': mocked IMs (the
    real SynIM ones, columns in the assembled order TT | pupil | plate scale), prior and
    noise; checks the plumbing (row split, active WFSs, file names, internal call)."""

    CONFIG = 'params_morfeo_standard.yml'

    def setUp(self):
        self.A = real_A()[:, PM_COLS]                       # float64, assembled order
        self.A32 = self.A.astype(cpu_float_dtype)
        self.c = coeff_c()
        # prior and noise in the assembled order (TT | pupil | ps)
        self.Cx = toy_prior()
        self.Cn_inv = np.diag(1.0 / (N_VAR * np.repeat([1.0, 2.0, 0.5], N_SLOPES)))
        self.recon_params = {
            'reconstructor_method': 'mmse', 'lo_tt_plate_scale': True, 'tt_modes': PM_TT,
            'plate_scale_modes': PM_PS, 'pupil_modes': PM_PUP, 'wfs_weights': None,
            'noise_elong_model': False, 'sigma2_in_nm2': 100.0, 'naThicknessInM': 0.0,
            'tGparameter': 0.0, 'n_low_modes_zero_filt': 0}
        pm = ParamsManager.__new__(ParamsManager)
        pm.params_file = f'/some/dir/{self.CONFIG}'
        pm.im_dir = pm.rec_dir = pm.cov_dir = None
        pm.verbose = False
        pm.pixel_pupil = N_PUP
        pm.wfs_list = [{'name': f'sh_ngs{i + 1}', 'index': i + 1} for i in range(3)]
        pm.ngs_recon_params = self.recon_params
        pm.get_wfs_params = lambda wtype, idx, xp_local=np: {
            'gs_pol_coo': list(polar_coo(STAR_POS[idx - 1])),
            'idx_valid_sa': idx_valid([1, 1, 2][idx - 1]), 'wfs_fov_arcsec': FOV_ARCSEC}
        self.pm = pm
        self.prior_calls = []

        def lo_prior(r0, L0, wfs_type, mode_indices, component_indices, verbose=False):
            self.prior_calls.append((r0, L0, wfs_type))
            return self.Cx, self.c

        patches = [
            mock.patch.object(pm, 'compute_interaction_matrices', return_value={}, create=True),
            mock.patch.object(pm, 'assemble_interaction_matrices',
                              side_effect=lambda **kw: (self.A32.copy(), N_SLOPES,
                                                        [[0, 1, 2, 3, 4], [2, 3, 4]], [0, 2]),
                              create=True),
            mock.patch.object(pm, 'compute_lo_prior', side_effect=lo_prior, create=True),
            mock.patch.object(pm, 'build_noise_covariance',
                              side_effect=lambda **kw: self.Cn_inv.astype(cpu_float_dtype),
                              create=True),
        ]
        for p in patches:
            p.start()
            self.addCleanup(p.stop)
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = tmp.name

    def rec(self, **kw):
        kw.setdefault('output_dir', self.dir)
        return self.pm.compute_tomographic_reconstructor(
            r0=0.15, L0=25.0, wfs_type='ngs', component_type='dm', verbose=False, **kw)

    def direct(self, rows=None):
        A = self.A32 if rows is None else self.A32[rows]
        Cn_inv = self.Cn_inv if rows is None else self.Cn_inv[np.ix_(rows, rows)]
        return compute_mmse_lo_reconstructor(
            A, self.Cx, Cn_inv.astype(cpu_float_dtype), PM_TT, PM_PS, PM_PUP, self.c,
            dtype=cpu_float_dtype)

    def test_split_rows_equal_direct_call(self):
        out = self.rec(save=False)
        full = self.direct()
        lo_rows = sorted(PM_TT + PM_PS)
        self.assertEqual(out['reconstructor'].shape, (5, sum(N_SLOPES)))
        self.assertEqual(out['reconstructor_pupil'].shape, (3, sum(N_SLOPES)))
        atol = 1e-5 * np.abs(full).max()
        np.testing.assert_allclose(out['reconstructor'], full[lo_rows], rtol=1e-4, atol=atol)
        np.testing.assert_allclose(out['reconstructor_pupil'], full[sorted(PM_PUP)],
                                   rtol=1e-4, atol=atol)
        self.assertEqual(out['reconstructor_method'], 'mmse_lo')
        self.assertEqual(self.prior_calls, [(0.15, 25.0, 'ngs')])

    def test_matches_float64_formula(self):
        """Independent of the library: Woodbury form with the physical-basis columns."""
        out = self.rec(save=False)
        # assembled order TT | pupil | ps -> physical M = A T (pupil_k col -= c_k ps_k col)
        T = np.eye(8)
        for k in range(3):
            T[PM_PUP[k], PM_PS[k]] = -self.c[k]
        M = self.A @ T
        Cn = np.linalg.inv(self.Cn_inv)
        R = self.Cx @ M.T @ np.linalg.inv(M @ self.Cx @ M.T + Cn)
        np.testing.assert_allclose(out['reconstructor'], R[sorted(PM_TT + PM_PS)],
                                   rtol=1e-3, atol=1e-4 * np.abs(R).max())
        np.testing.assert_allclose(out['reconstructor_pupil'], R[sorted(PM_PUP)],
                                   rtol=1e-3, atol=1e-4 * np.abs(R).max())

    def test_active_mask_selects_slopes_and_zeroes_inactive_columns(self):
        for active in ((0, 2), (1, 2), (0, 1)):
            mask = [i in active for i in range(3)]
            rows = mask_rows(active)
            out = self.rec(save=False, active_wfs_mask=mask)
            direct = self.direct(rows)
            full = np.zeros((8, sum(N_SLOPES)), dtype=direct.dtype)
            full[:, rows] = direct
            with self.subTest(active=active):
                atol = 1e-5 * np.abs(full).max()
                np.testing.assert_allclose(out['reconstructor'], full[sorted(PM_TT + PM_PS)],
                                           rtol=1e-4, atol=atol)
                np.testing.assert_allclose(out['reconstructor_pupil'], full[sorted(PM_PUP)],
                                           rtol=1e-4, atol=atol)
                inactive = np.setdiff1d(np.arange(sum(N_SLOPES)), rows)
                np.testing.assert_array_equal(out['reconstructor'][:, inactive], 0)

    def test_files_saved_with_expected_names(self):
        out = self.rec(save=True)
        base = 'rec_params_morfeo_standard_ngs_dm_r00.150_L025.0_lo_pup_var100.000nm2'
        self.assertEqual(out['rec_filename'], base + '.fits')
        self.assertEqual(sorted(os.listdir(self.dir)), [base + '.fits', base + '_pupil.fits'])
        self.assertEqual(os.path.basename(out['rec_pupil_path']),
                         _pupil_filename(out['rec_filename']))
        from specula.data_objects.recmat import Recmat
        np.testing.assert_allclose(Recmat.restore(out['rec_path']).recmat, out['reconstructor'])
        np.testing.assert_allclose(Recmat.restore(out['rec_pupil_path']).recmat,
                                   out['reconstructor_pupil'])

    def test_skip_existing_needs_both_files(self):
        out1 = self.rec(save=True, skip_existing=True)
        self.assertFalse(out1['skipped'])
        out2 = self.rec(save=True, skip_existing=True)
        self.assertTrue(out2['skipped'])
        os.remove(out1['rec_pupil_path'])
        self.assertFalse(self.rec(save=True, skip_existing=True)['skipped'])

    def test_layer_component_type_raises(self):
        with self.assertRaises(ValueError):
            self.pm.compute_tomographic_reconstructor(
                r0=0.15, L0=25.0, wfs_type='ngs', component_type='layer', save=False,
                verbose=False)

    def test_deprecated_pinv_lo_still_gives_pinv_lo(self):
        """'pinv_lo' (and 'pinv' + lo flag) does not touch the prior."""
        self.recon_params.update(reconstructor_method='pinv', sigma2_in_nm2=0.0)
        with mock.patch.object(self.pm, '_plate_scale_coeff', return_value=self.c, create=True):
            out = self.rec(save=False)
        self.assertEqual(out['reconstructor_method'], 'pinv_lo')
        self.assertEqual(self.prior_calls, [])


    # ---- item 3 of the LO model: checks of the manager before the reconstructor ----
    def test_2x2_without_pupil_modes_raises(self):
        self.recon_params['pupil_modes'] = None
        with self.assertRaisesRegex(ValueError, "pupil_modes"):
            self.rec(save=False)

    def test_pupil_modes_with_all_1x1_warns(self):
        self.pm.get_wfs_params = lambda wtype, idx, xp_local=np: {
            'gs_pol_coo': list(polar_coo(STAR_POS[idx - 1])),
            'idx_valid_sa': idx_valid(1), 'wfs_fov_arcsec': FOV_ARCSEC}
        with self.assertWarnsRegex(UserWarning, "one subaperture"):
            self.rec(save=False)

    def test_pupil_modes_with_a_2x2_does_not_warn(self):
        with warnings.catch_warnings():
            warnings.simplefilter('error')
            self.rec(save=False)

    def test_non_positive_sigma2_raises(self):
        for sigma2 in (0.0, -1.0, [100.0, 0.0, 50.0], [100.0, -5.0, 50.0]):
            self.recon_params['sigma2_in_nm2'] = sigma2
            with self.subTest(sigma2=sigma2), self.assertRaisesRegex(ValueError, "sigma2inNm2"):
                self.rec(save=False)

    def test_zero_sigma2_is_fine_with_explicit_noise(self):
        self.recon_params['sigma2_in_nm2'] = 0.0
        out = self.rec(save=False, C_noise=np.eye(sum(N_SLOPES)))
        self.assertEqual(out['reconstructor'].shape, (5, sum(N_SLOPES)))
        self.recon_params['sigma2_in_nm2'] = [100.0, 0.0, 50.0]
        out = self.rec(save=False, noise_variance=[1e-5, 1e-5, 1e-5])
        self.assertEqual(out['reconstructor'].shape, (5, sum(N_SLOPES)))

    def test_C_atm_full_is_the_inverse_of_the_prior(self):
        out = self.rec(save=False)
        C = out['C_atm_full']
        self.assertIsNotNone(C)
        self.assertEqual(C.shape, (8, 8))
        self.assertTrue(np.all(np.isfinite(C)))
        np.testing.assert_allclose(C, np.linalg.inv(self.Cx), rtol=1e-4,
                                   atol=1e-5 * np.abs(C).max())
        np.testing.assert_allclose(C @ self.Cx, np.eye(8), atol=1e-4)



# ---------------------------------------------------------------------------
# E. Validation of the pure functions
# ---------------------------------------------------------------------------
class TestLoValidation(unittest.TestCase):

    H_PS, D_PS = 13000.0, 18.0

    def setUp(self):
        self.C_l = random_spd(3, 1)
        self.C_tq = random_spd(5, 3)
        self.c = np.array([0.2, 0.3, 0.25])
        self.A = real_A()[:, PM_COLS]
        self.Cx = toy_prior()
        self.Cn_inv = np.diag(1.0 / (N_VAR * np.repeat([1.0, 2.0, 0.5], N_SLOPES)))

    def prior(self, n_modes=8, tt=PM_TT, ps=PM_PS, pup=PM_PUP, **kw):
        args = dict(n_modes=n_modes, tt_modes=tt, plate_scale_modes=ps, C_tq=self.C_tq,
                    C_layers=[self.C_l], layer_weights=[1.0], layer_heights=[self.H_PS],
                    layer_diameters=[self.D_PS], ps_height=self.H_PS, ps_diameter=self.D_PS,
                    pupil_modes=pup, plate_scale_coeff=self.c)
        if pup is None:
            args['C_tq'] = self.C_tq[:2, :2]
            args['plate_scale_coeff'] = None
        args.update(kw)
        return assemble_lo_prior(**args)

    def mmse(self, A=None, Cx=None, Cn_inv=None, tt=PM_TT, ps=PM_PS, pup=PM_PUP):
        return compute_mmse_lo_reconstructor(
            self.A if A is None else A, self.Cx if Cx is None else Cx,
            self.Cn_inv if Cn_inv is None else Cn_inv, tt, ps, pup, self.c,
            dtype=np.float64)

    def test_reference_calls_are_valid(self):
        self.assertEqual(self.prior().shape, (8, 8))
        self.assertEqual(self.mmse().shape, (8, sum(N_SLOPES)))

    def test_wrong_number_of_columns_per_group(self):
        cases = {
            'one tt': dict(tt=[0], pup=[1, 2, 3], ps=PM_PS),
            'three tt': dict(tt=[0, 1, 2], pup=[3, 4, 5], ps=[6, 7, 8]),
            'two ps': dict(tt=PM_TT, pup=PM_PUP, ps=[5, 6]),
            'four ps': dict(tt=PM_TT, pup=[2, 3, 4], ps=[5, 6, 7, 8]),
            'two pupil': dict(tt=PM_TT, pup=[2, 3], ps=PM_PS),
            'four pupil': dict(tt=PM_TT, pup=[2, 3, 4, 8], ps=PM_PS),
        }
        for name, kw in cases.items():
            with self.subTest(name=name, fn='mmse'), self.assertRaises(ValueError):
                self.mmse(**kw)
            with self.subTest(name=name, fn='prior'), self.assertRaises(ValueError):
                self.prior(C_tq=np.eye(len(kw['tt']) + len(kw['pup'])), **kw)

    def test_columns_must_cover_the_im_once(self):
        cases = {
            'duplicate': dict(tt=[0, 1], pup=[2, 3, 4], ps=[5, 6, 6]),
            'overlap tt/ps': dict(tt=[0, 1], pup=[2, 3, 4], ps=[1, 6, 7]),
            'missing column': dict(tt=[0, 1], pup=[2, 3, 4], ps=[5, 6, 8]),
            'negative': dict(tt=[0, 1], pup=[2, 3, 4], ps=[5, 6, -1]),
        }
        for name, kw in cases.items():
            with self.subTest(name=name, fn='mmse'), self.assertRaisesRegex(ValueError, "once"):
                self.mmse(**kw)
            with self.subTest(name=name, fn='prior'), self.assertRaisesRegex(ValueError, "once"):
                self.prior(**kw)

    def test_columns_must_cover_the_im_once_without_pupil(self):
        A5 = real_A((1, 1, 1))[:, [0, 1, 2, 3, 4]]
        Cx = toy_prior(5)
        Cn_inv = np.eye(6) / N_VAR
        out = compute_mmse_lo_reconstructor(A5, Cx, Cn_inv, [0, 1], [2, 3, 4], None, None,
                                            dtype=np.float64)
        self.assertEqual(out.shape, (5, 6))
        for tt, ps in (([0, 1], [2, 3, 3]), ([0, 1], [2, 3, 5]), ([0, 2], [2, 3, 4])):
            with self.subTest(tt=tt, ps=ps), self.assertRaises(ValueError):
                compute_mmse_lo_reconstructor(A5, Cx, Cn_inv, tt, ps, None, None)

    def test_n_modes_must_match_the_columns(self):
        with self.assertRaises(ValueError):
            self.prior(n_modes=9)
        with self.assertRaises(ValueError):
            self.prior(n_modes=7)

    def test_column_order_is_free(self):
        """Any order of the columns is accepted (the rows follow the columns)."""
        C = self.prior(tt=[7, 6], pup=[0, 1, 2], ps=[3, 4, 5])
        self.assertEqual(C.shape, (8, 8))

    def test_plate_scale_dm_in_altitude(self):
        for h in (0.0, -1000.0):
            with self.subTest(h=h), self.assertRaisesRegex(ValueError, "altitude"):
                self.prior(ps_height=h)

    def test_no_layer_above_the_ground(self):
        with self.assertRaisesRegex(ValueError, "no layer with Cn2 above the ground"):
            self.prior(C_layers=[], layer_weights=[], layer_heights=[], layer_diameters=[])
        with self.assertRaisesRegex(ValueError, "no layer with Cn2 above the ground"):
            self.prior(n_modes=5, ps=[2, 3, 4], pup=None, C_layers=[], layer_weights=[],
                       layer_heights=[], layer_diameters=[])

    def test_wrong_Cx_shape(self):
        for shape in ((7, 7), (9, 9), (8, 7), (8, 9)):
            with self.subTest(shape=shape), self.assertRaises(ValueError):
                self.mmse(Cx=np.eye(9)[:shape[0], :shape[1]])

    def test_wrong_noise_inv_shape(self):
        n = sum(N_SLOPES)
        for shape in ((n - 1, n - 1), (n + 1, n + 1), (n, n - 1)):
            with self.subTest(shape=shape), self.assertRaises(ValueError):
                self.mmse(Cn_inv=np.ones(shape))

    def test_non_finite_noise_inv(self):
        for bad in (np.inf, -np.inf, np.nan):
            Cn_inv = self.Cn_inv.copy()
            Cn_inv[3, 3] = bad
            with self.subTest(bad=bad), self.assertRaisesRegex(ValueError, "not finite"):
                self.mmse(Cn_inv=Cn_inv)

    def test_zero_noise_variance_gives_a_clear_error(self):
        """What a caller doing 1/0 would pass: an inf in the inverse."""
        with np.errstate(divide='ignore'):
            Cn_inv = np.diag(1.0 / np.zeros(sum(N_SLOPES)))
        with self.assertRaisesRegex(ValueError, "zero noise variance"):
            self.mmse(Cn_inv=Cn_inv)


# ---------------------------------------------------------------------------
# A. ParamsManager._meta_pupil_diameter
# ---------------------------------------------------------------------------
class TestMetaPupilDiameter(unittest.TestCase):

    PITCH_M = 0.125

    def make(self, params):
        pm = ParamsManager.__new__(ParamsManager)
        pm.params = params
        pm.pixel_pitch = self.PITCH_M
        pm.pixel_pupil = 64
        pm.cm = mock.Mock()
        return pm

    def write_ifunc(self, mask_size=24, n_modes=7, name='ifunc.fits'):
        y, x = np.mgrid[:mask_size, :mask_size]
        c = (mask_size - 1) / 2
        mask = (np.hypot(x - c, y - c) < mask_size / 2 - 1).astype(np.float32)
        ifunc = np.random.RandomState(0).randn(n_modes, int(mask.sum())).astype(np.float32)
        path = os.path.join(self.dir, name)
        IFunc(ifunc, mask=mask).save(path, overwrite=True)
        return path

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = tmp.name

    def test_generated_metadata_diameter_wins(self):
        pm = self.make({'dm3': {'type_str': 'zernike', 'npixels': 10,
                                'generated_metadata': {'meta_pupil_diameter_m': 17.5,
                                                       'meta_pupil_pixels': 99}}})
        self.assertEqual(pm._meta_pupil_diameter('dm3'), 17.5)
        self.assertEqual(pm._meta_pupil_diameter('dm3', mask_pixels=33), 17.5)

    def test_mask_pixels_times_pixel_pitch(self):
        pm = self.make({'dm3': {'generated_metadata': {'meta_pupil_pixels': 99}}})
        self.assertAlmostEqual(pm._meta_pupil_diameter('dm3', mask_pixels=144), 18.0, places=12)
        pm.cm.filename.assert_not_called()

    def test_metadata_pixels_without_mask_pixels(self):
        pm = self.make({'layer2': {'generated_metadata': {'meta_pupil_pixels': 100.0}}})
        self.assertAlmostEqual(pm._meta_pupil_diameter('layer2'), 12.5, places=12)

    def test_type_str_with_npixels(self):
        pm = self.make({'dm1': {'type_str': 'zernike', 'npixels': 40}})
        self.assertAlmostEqual(pm._meta_pupil_diameter('dm1'), 40 * self.PITCH_M, places=12)

    def test_type_str_without_npixels_uses_pixel_pupil(self):
        pm = self.make({'dm1': {'type_str': 'zernike'}})
        self.assertAlmostEqual(pm._meta_pupil_diameter('dm1'), 64 * self.PITCH_M, places=12)
        pm.cm.filename.assert_not_called()

    def test_reads_the_mask_size_from_the_fits_file(self):
        path = self.write_ifunc(mask_size=24, n_modes=7)
        pm = self.make({'layer1': {'ifunc_object': 'my_ifunc'}})
        pm.cm.filename.return_value = path
        self.assertAlmostEqual(pm._meta_pupil_diameter('layer1'), 24 * self.PITCH_M, places=12)
        pm.cm.filename.assert_called_once_with('ifunc', 'my_ifunc')

    def test_ifunc_tag_key(self):
        path = self.write_ifunc(mask_size=24)
        pm = self.make({'layer1': {'ifunc_tag': 'tag1'}})
        pm.cm.filename.return_value = path
        self.assertAlmostEqual(pm._meta_pupil_diameter('layer1'), 3.0, places=12)
        pm.cm.filename.assert_called_once_with('ifunc', 'tag1')

    def test_influence_function_hdu_is_not_read(self):
        """The influence-function HDU has NAXIS1 = n_modes = 7 and NAXIS2 = the number of
        valid pixels; the mask (24) must be returned, and no data array is loaded."""
        path = self.write_ifunc(mask_size=24, n_modes=7)
        with fits.open(path) as h:
            self.assertEqual(h['INFLUENCE_FUNCTION'].header['NAXIS1'], 7)
            self.assertEqual(h['MASK_INF_FUNC'].header['NAXIS1'], 24)
        pm = self.make({'layer1': {'ifunc_object': 'my_ifunc'}})
        pm.cm.filename.return_value = path
        with mock.patch.object(IFunc, 'restore', side_effect=AssertionError('data read')), \
                mock.patch.object(fits.hdu.image._ImageBaseHDU, 'data',
                                  new_callable=mock.PropertyMock,
                                  side_effect=AssertionError('HDU data read')):
            d = pm._meta_pupil_diameter('layer1')
        self.assertAlmostEqual(d, 24 * self.PITCH_M, places=12)
        self.assertNotAlmostEqual(d, 7 * self.PITCH_M, places=6)

    def test_mask_hdu_by_index_without_the_name(self):
        path = os.path.join(self.dir, 'noname.fits')
        fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(np.zeros((50, 5), np.float32)),
                      fits.ImageHDU(np.zeros((30, 30), np.float32))]).writeto(path)
        pm = self.make({'layer1': {'ifunc_object': 'x'}})
        pm.cm.filename.return_value = path
        self.assertAlmostEqual(pm._meta_pupil_diameter('layer1'), 30 * self.PITCH_M, places=12)

    def test_non_fits_file_raises(self):
        for name in ('ifunc.npy', 'ifunc.h5', 'ifunc'):
            pm = self.make({'layer1': {'ifunc_object': 'x'}})
            pm.cm.filename.return_value = os.path.join(self.dir, name)   # does not exist
            with self.subTest(name=name), self.assertRaisesRegex(ValueError, "FITS"):
                pm._meta_pupil_diameter('layer1')

    def test_no_ifunc_raises(self):
        pm = self.make({'layer1': {'height': 5000.0}})
        with self.assertRaisesRegex(ValueError, "no ifunc_object"):
            pm._meta_pupil_diameter('layer1')

    def test_missing_fits_file_raises(self):
        pm = self.make({'layer1': {'ifunc_object': 'x'}})
        pm.cm.filename.return_value = os.path.join(self.dir, 'missing.fits')
        with self.assertRaises(OSError):
            pm._meta_pupil_diameter('layer1')


# ---------------------------------------------------------------------------
# B. ParamsManager.compute_lo_prior
# ---------------------------------------------------------------------------
R0_LO, L0_LO = 0.15, 25.0
TO_NM2 = (500 / 2 / np.pi) ** 2
DM1F, DM3F = DM1.astype(np.float32), DM3.astype(np.float32)
MASK1F, MASK3F = MASK1.astype(np.float32), MASK3.astype(np.float32)
D_PUP_M, D_PS_M = N_PUP * PITCH, DM3.shape[0] * PITCH            # 8 m, 18 m
_COV_CACHE = {}


def direct_cov(which, diameter, modes):
    """specula compute_ifs_covmat [nm^2] of the Zernike modes of DM1 / DM3 on a disc of the
    given diameter, total r0: the reference of the LO prior (not from the library under
    test)."""
    key = (which, float(diameter), tuple(modes))
    if key not in _COV_CACHE:
        arr, mask = (DM1F, MASK1F) if which == 'dm1' else (DM3F, MASK3F)
        shapes = arr[mask > 0][:, list(modes)].T.astype(np.float64)
        _COV_CACHE[key] = compute_ifs_covmat(mask, diameter, shapes, R0_LO, L0_LO,
                                             xp=np, dtype=np.float64) * TO_NM2
    return _COV_CACHE[key]


class TestComputeLoPrior(unittest.TestCase):

    def make(self, layers, cn2_heights, cn2, pupil=True, dm3_height=H_DM3_M, order='tt_first',
             wrap=True):
        """layers: list of (height, diameter or None). A layer without a diameter has no
        meta-pupil information: looking it up raises."""
        params = {'main': {'zenithAngleInDeg': 0.0},
                  'atmo': {'heights': list(cn2_heights), 'Cn2': list(cn2)},
                  'dm1': {}, 'dm3': {}}
        for i, (h, D) in enumerate(layers, start=1):
            params[f'layer{i}'] = {'height': h}
            if D is not None:
                params[f'layer{i}']['generated_metadata'] = {'meta_pupil_diameter_m': D}
        pm = ParamsManager.__new__(ParamsManager)
        pm.params = params
        pm.pixel_pupil = N_PUP
        pm.pixel_pitch = PITCH
        pm.cm = mock.Mock()
        dms = {1: dict(dm_array=DM1F, dm_mask=MASK1F, dm_height=0.0),
               3: dict(dm_array=DM3F, dm_mask=MASK3F, dm_height=dm3_height)}
        pm.get_component_params = lambda idx, **kw: dms[idx]
        if pupil:
            recon = dict(tt_modes=PM_TT, plate_scale_modes=PM_PS, pupil_modes=PM_PUP)
            layout = ([[0, 1, 2, 3, 4], [2, 3, 4]], [1, 3])
        else:
            recon = dict(tt_modes=[0, 1], plate_scale_modes=[2, 3, 4], pupil_modes=None)
            layout = ([[0, 1], [2, 3, 4]], [1, 3])
        pm._get_recon_params = lambda wfs_type: recon
        self.meta_calls = []
        real = pm._meta_pupil_diameter

        def spy(key, mask_pixels=None):
            self.meta_calls.append(key)
            return real(key, mask_pixels)
        pm._meta_pupil_diameter = spy
        return pm, layout

    def prior(self, pm, layout, recon=None, **kw):
        modes, comps = layout
        return pm.compute_lo_prior(R0_LO, L0_LO, 'ngs', modes, comps, **kw)

    # ---- the pupil-DM block (tip-tilt and pupil modes), total r0 ----
    def test_tt_pupil_block_is_the_covariance_of_the_pupil_dm_with_total_r0(self):
        pm, layout = self.make([(13000.0, D_PS_M)], [13000.0], [1.0])
        C, c = self.prior(pm, layout)
        ref = direct_cov('dm1', D_PUP_M, range(5))
        idx = np.ix_(PM_TT + PM_PUP, PM_TT + PM_PUP)
        np.testing.assert_allclose(C[idx], ref, rtol=1e-9, atol=1e-9 * np.abs(ref).max())
        # tilts are the largest term of Kolmogorov: sanity of the magnitude (nm^2)
        self.assertGreater(ref[0, 0], ref[2, 2])
        self.assertGreater(ref[2, 2], 0)

    def test_tt_pupil_block_does_not_depend_on_the_cn2_split(self):
        blocks = []
        for cn2 in ([0.3, 0.7], [0.8, 0.2]):
            pm, layout = self.make([(5000.0, 14.0), (13000.0, D_PS_M)], [5000.0, 13000.0], cn2)
            C, _ = self.prior(pm, layout)
            blocks.append(C[np.ix_(PM_TT + PM_PUP, PM_TT + PM_PUP)])
        np.testing.assert_array_equal(blocks[0], blocks[1])
        ref = direct_cov('dm1', D_PUP_M, range(5))
        np.testing.assert_allclose(blocks[0], ref, rtol=1e-9, atol=1e-9 * np.abs(ref).max())

    # ---- the plate-scale block ----
    def test_layer_at_the_plate_scale_dm_gives_the_dm_covariance(self):
        pm, layout = self.make([(13000.0, D_PS_M)], [13000.0], [1.0])
        C, c = self.prior(pm, layout)
        ref = direct_cov('dm3', D_PS_M, [2, 3, 4])
        np.testing.assert_allclose(C[np.ix_(PM_PS, PM_PS)], ref, rtol=1e-9,
                                   atol=1e-9 * np.abs(ref).max())
        np.testing.assert_allclose(C[np.ix_(PM_PUP, PM_PS)], c[:, None] * ref, rtol=1e-9,
                                   atol=1e-9 * np.abs(ref).max())
        np.testing.assert_array_equal(C[np.ix_(PM_TT, PM_PS)], 0)
        np.testing.assert_allclose(C, C.T, rtol=0, atol=1e-9 * np.abs(C).max())
        self.assertGreater(np.linalg.eigvalsh(C)[0], 0)

    def test_returned_plate_scale_coeff(self):
        pm, layout = self.make([(13000.0, D_PS_M)], [13000.0], [1.0])
        _, c = self.prior(pm, layout)
        expected = compute_plate_scale_coeff(DM1F[:, :, 2:], MASK1F, DM3F[:, :, 2:], MASK3F,
                                             N_PUP)
        np.testing.assert_allclose(c, expected, rtol=1e-12)
        np.testing.assert_allclose(c, (D_PUP_M / D_PS_M) ** 2, atol=1e-6)   # (8/18)^2

    def test_no_pupil_modes_returns_no_coeff_and_a_5x5_prior(self):
        pm, layout = self.make([(13000.0, D_PS_M)], [13000.0], [1.0], pupil=False)
        C, c = self.prior(pm, layout)
        self.assertIsNone(c)
        self.assertEqual(C.shape, (5, 5))
        np.testing.assert_allclose(C[:2, :2], direct_cov('dm1', D_PUP_M, [0, 1]), rtol=1e-9)
        np.testing.assert_allclose(C[2:, 2:], direct_cov('dm3', D_PS_M, [2, 3, 4]), rtol=1e-9)

    def test_layer_scaling_with_height_and_diameter(self):
        """p = (h/h_ps)(D_ps/D_l)^2 a: C_pp = w (h/h_ps)^2 (D_ps/D_l)^4 C(D_l)."""
        h, D = 6500.0, 20.0
        pm, layout = self.make([(h, D)], [h], [1.0])
        C, c = self.prior(pm, layout)
        ref = (h / H_DM3_M) ** 2 * (D_PS_M / D) ** 4 * direct_cov('dm3', D, [2, 3, 4])
        np.testing.assert_allclose(C[np.ix_(PM_PS, PM_PS)], ref, rtol=1e-9,
                                   atol=1e-9 * np.abs(ref).max())
        ref_qp = c[:, None] * (h / H_DM3_M) * (D_PS_M / D) ** 4 * direct_cov('dm3', D, [2, 3, 4])
        np.testing.assert_allclose(C[np.ix_(PM_PUP, PM_PS)], ref_qp, rtol=1e-9,
                                   atol=1e-9 * np.abs(ref_qp).max())
        np.testing.assert_allclose(C[np.ix_(PM_PS, PM_PUP)], ref_qp.T, rtol=1e-9,
                                   atol=1e-9 * np.abs(ref_qp).max())

    def test_two_layers_add_with_their_cn2_weights(self):
        (h1, D1, w1), (h2, D2, w2) = (6500.0, 20.0, 0.3), (13000.0, 18.0, 0.7)
        pm, layout = self.make([(h1, D1), (h2, D2)], [h1, h2], [w1, w2])
        C, c = self.prior(pm, layout)
        C3 = direct_cov('dm3', D1, [2, 3, 4]), direct_cov('dm3', D2, [2, 3, 4])
        ref_pp = sum(w * (h / H_DM3_M) ** 2 * (D_PS_M / D) ** 4 * Cl
                     for w, h, D, Cl in ((w1, h1, D1, C3[0]), (w2, h2, D2, C3[1])))
        ref_qp = c[:, None] * sum(w * (h / H_DM3_M) * (D_PS_M / D) ** 4 * Cl
                                  for w, h, D, Cl in ((w1, h1, D1, C3[0]), (w2, h2, D2, C3[1])))
        np.testing.assert_allclose(C[np.ix_(PM_PS, PM_PS)], ref_pp, rtol=1e-9,
                                   atol=1e-9 * np.abs(ref_pp).max())
        np.testing.assert_allclose(C[np.ix_(PM_PUP, PM_PS)], ref_qp, rtol=1e-9,
                                   atol=1e-9 * np.abs(ref_qp).max())

    def test_ground_layer_is_not_evaluated_and_removes_its_weight(self):
        """Ground layer (no lever arm) with 40% of Cn2: C_pp x 0.6, ground not looked up."""
        pm0, layout = self.make([(13000.0, D_PS_M)], [13000.0], [1.0])
        C_alone, _ = self.prior(pm0, layout)
        # layer1: ground, no meta-pupil information at all (a lookup would raise)
        pm, layout = self.make([(0.0, None), (13000.0, D_PS_M)], [0.0, 13000.0], [0.4, 0.6])
        C, _ = self.prior(pm, layout)
        self.assertNotIn('layer1', self.meta_calls)
        self.assertIn('layer2', self.meta_calls)
        sl = np.ix_(PM_PS, PM_PS)
        np.testing.assert_allclose(C[sl], 0.6 * C_alone[sl], rtol=1e-9)
        sl = np.ix_(PM_PUP, PM_PS)
        np.testing.assert_allclose(C[sl], 0.6 * C_alone[sl], rtol=1e-9)
        sl = np.ix_(PM_TT + PM_PUP, PM_TT + PM_PUP)
        np.testing.assert_array_equal(C[sl], C_alone[sl])

    def test_zero_cn2_layer_is_not_evaluated(self):
        pm, layout = self.make([(0.0, None), (5000.0, None), (13000.0, D_PS_M)],
                               [0.0, 5000.0, 13000.0], [0.4, 0.0, 0.6])
        C, _ = self.prior(pm, layout)
        self.assertEqual(self.meta_calls.count('layer2'), 0)
        self.assertEqual(self.meta_calls.count('layer1'), 0)

    def test_plate_scale_prior_scales_linearly_with_the_altitude_weight(self):
        ref = None
        for w in (0.2, 0.5, 1.0):
            pm, layout = self.make([(0.0, None), (13000.0, D_PS_M)], [0.0, 13000.0],
                                   [1.0 - w, w] if w < 1 else [0.0, 1.0])
            C, _ = self.prior(pm, layout)
            if ref is None:
                ref = C[np.ix_(PM_PS, PM_PS)] / w
            np.testing.assert_allclose(C[np.ix_(PM_PS, PM_PS)], w * ref, rtol=1e-9)

    def test_dm_order_in_the_im_is_free(self):
        """Plate-scale DM before the pupil DM in the IM (columns ps | tt | pupil)."""
        pm, layout = self.make([(13000.0, D_PS_M)], [13000.0], [1.0])
        C_can, c = self.prior(pm, layout)
        perm = [5, 6, 7, 0, 1, 2, 3, 4]          # new column j = canonical column perm[j]
        recon = dict(tt_modes=[3, 4], plate_scale_modes=[0, 1, 2], pupil_modes=[5, 6, 7])
        pm._get_recon_params = lambda wfs_type: recon
        C, c2 = pm.compute_lo_prior(R0_LO, L0_LO, 'ngs', [[2, 3, 4], [0, 1, 2, 3, 4]], [3, 1])
        np.testing.assert_allclose(C, C_can[np.ix_(perm, perm)], rtol=1e-9,
                                   atol=1e-9 * np.abs(C_can).max())
        np.testing.assert_allclose(c2, c, rtol=1e-12)

    def test_pupil_modes_order_is_not_free(self):
        """pupil_modes [7, 5, 6] would pair the columns with other ps modes."""
        pm, layout = self.make([(13000.0, D_PS_M)], [13000.0], [1.0])
        recon = dict(tt_modes=PM_TT, plate_scale_modes=PM_PS, pupil_modes=[4, 2, 3])
        pm._get_recon_params = lambda wfs_type: recon
        with self.assertRaises(ValueError):
            self.prior(pm, layout)

    # ---- error cases ----
    def test_wrong_mode_layouts_raise(self):
        pm, _ = self.make([(13000.0, D_PS_M)], [13000.0], [1.0], pupil=False)
        recon = dict(tt_modes=[0, 1], plate_scale_modes=[2, 3, 4], pupil_modes=None)
        pm._get_recon_params = lambda wfs_type: recon
        cases = {
            'tt not modes 0,1': ([[1, 2], [2, 3, 4]], [1, 3], r"modes \[0, 1\]"),
            'tt in the wrong order': ([[1, 0], [2, 3, 4]], [1, 3], r"modes \[0, 1\]"),
            'ps not modes 2,3,4': ([[0, 1], [3, 4, 5]], [1, 3], r"modes \[0, 1\]"),
            'ps in the wrong order': ([[0, 1], [2, 4, 3]], [1, 3], r"modes \[0, 1\]"),
            'tt and ps on the same DM': ([[0, 1, 2, 3, 4]], [1], "one DM"),
            'columns not covered': ([[0, 1], [2, 3, 4, 5]], [1, 3], "once"),
        }
        for name, (modes, comps, msg) in cases.items():
            with self.subTest(name=name), self.assertRaisesRegex(ValueError, msg):
                pm.compute_lo_prior(R0_LO, L0_LO, 'ngs', modes, comps)

    def test_tt_split_across_two_dms_raises(self):
        pm, _ = self.make([(13000.0, D_PS_M)], [13000.0], [1.0], pupil=False)
        with self.assertRaisesRegex(ValueError, "one DM"):
            pm.compute_lo_prior(R0_LO, L0_LO, 'ngs', [[0], [1], [2, 3, 4]], [1, 3, 3])

    def test_no_layers_raises(self):
        pm, layout = self.make([], [13000.0], [1.0])
        with self.assertRaisesRegex(ValueError, "layer"):
            self.prior(pm, layout)

    def test_only_a_ground_layer_raises(self):
        pm, layout = self.make([(0.0, None)], [0.0], [1.0])
        with self.assertRaisesRegex(ValueError, "no layer with Cn2 above the ground"):
            self.prior(pm, layout)

    def test_only_zero_cn2_above_the_ground_raises(self):
        pm, layout = self.make([(0.0, None), (13000.0, None)], [0.0, 13000.0], [1.0, 0.0])
        with self.assertRaisesRegex(ValueError, "no layer with Cn2 above the ground"):
            self.prior(pm, layout)

    def test_plate_scale_dm_on_the_ground_raises(self):
        pm, layout = self.make([(13000.0, D_PS_M)], [13000.0], [1.0], dm3_height=0.0)
        with self.assertRaisesRegex(ValueError, "altitude"):
            self.prior(pm, layout)


# ---------------------------------------------------------------------------
# D. Order of the rows of the LO reconstructors
# ---------------------------------------------------------------------------
class TestLoRowOrder(unittest.TestCase):
    """Rows of the main reconstructor: tip-tilt then plate scale, in the order of tt_modes
    + plate_scale_modes (not sorted by column); pupil rows in the order of pupil_modes.

    The IM is the canonical one (TT | PS | PUP, real SynIM) with its columns permuted
    (plate-scale DM first, pupil modes shuffled): the physical rows must equal those
    of the canonical layout whatever the layout. The manager is used with a mocked
    compute_lo_prior (the layout of compute_lo_prior has its own test:
    TestComputeLoPrior.test_dm_order_in_the_im_is_free) returning the permuted prior."""

    # new column j = canonical column PERM[j] (canonical: TT 0,1 | PS 2,3,4 | PUP 5,6,7)
    # ps [0,1,2] | tt [3,4] | pupil [5,6,7] with pupil_modes = [7, 5, 6]: column 7 is the
    # focus (canonical 5), 5 the astig0 (canonical 6), 6 the astig45 (canonical 7)
    PERM = [2, 3, 4, 0, 1, 6, 7, 5]
    TT_NEW, PS_NEW, PUP_NEW = [3, 4], [0, 1, 2], [7, 5, 6]

    def setUp(self):
        self.c = coeff_c()
        self.Cx_can = toy_prior()
        self.Cn_inv = np.diag(1.0 / (N_VAR * np.repeat([1.0, 2.0, 0.5], N_SLOPES)))
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = tmp.name

    def manager(self, A, n_subaps, recon_params, Cx):
        pm = ParamsManager.__new__(ParamsManager)
        pm.params_file = '/some/dir/params_morfeo_standard.yml'
        pm.im_dir = pm.rec_dir = pm.cov_dir = None
        pm.verbose = False
        pm.pixel_pupil = N_PUP
        pm.wfs_list = [{'name': f'sh_ngs{i + 1}', 'index': i + 1} for i in range(3)]
        pm.ngs_recon_params = recon_params
        pm.get_wfs_params = lambda wtype, idx, xp_local=np: {
            'gs_pol_coo': list(polar_coo(STAR_POS[idx - 1])),
            'idx_valid_sa': idx_valid(n_subaps[idx - 1]), 'wfs_fov_arcsec': FOV_ARCSEC}
        n_slopes = [2 * n * n for n in n_subaps]
        for p in (
                mock.patch.object(pm, 'compute_interaction_matrices', return_value={},
                                  create=True),
                mock.patch.object(pm, 'assemble_interaction_matrices',
                                  side_effect=lambda **kw: (A.copy(), n_slopes, [[0], [1]],
                                                            [0, 1]), create=True),
                mock.patch.object(pm, 'compute_lo_prior', return_value=(Cx, self.c),
                                  create=True),
                mock.patch.object(pm, '_plate_scale_coeff', return_value=self.c, create=True),
                mock.patch.object(pm, 'build_noise_covariance',
                                  side_effect=lambda **kw: self.noise_inv(n_subaps),
                                  create=True)):
            p.start()
            self.addCleanup(p.stop)
        return pm

    def noise_inv(self, n_subaps):
        n_slopes = [2 * n * n for n in n_subaps]
        return np.diag(1.0 / (N_VAR * np.repeat([1.0, 2.0, 0.5], n_slopes))
                       ).astype(cpu_float_dtype)

    def recon_params(self, method, tt, ps, pup):
        return {'reconstructor_method': method, 'lo_tt_plate_scale': True, 'tt_modes': tt,
                'plate_scale_modes': ps, 'pupil_modes': pup, 'wfs_weights': None,
                'noise_elong_model': False, 'sigma2_in_nm2': 100.0, 'naThicknessInM': 0.0,
                'tGparameter': 0.0, 'n_low_modes_zero_filt': 0}

    def run_manager(self, pm):
        return pm.compute_tomographic_reconstructor(
            r0=0.15, L0=25.0, wfs_type='ngs', component_type='dm', verbose=False,
            save=False, output_dir=self.dir)

    def canonical(self, method, n_subaps, pupil):
        """Rows [TT, PS] (and PUP) of the reconstructor in the canonical column layout."""
        A = real_A(n_subaps).astype(cpu_float_dtype)
        if not pupil:
            A = A[:, :5]
        n_slopes = [2 * n * n for n in n_subaps]
        pup = PUP if pupil else None
        coeff = self.c if pupil else None
        if method == 'pinv':
            R = compute_pinv_lo_reconstructor(
                A, STAR_POS, TT, PS, n_slopes_per_wfs=n_slopes, slope_units=SLOPE_UNITS,
                pupil_modes=pup, plate_scale_coeff=coeff, dtype=np.float64)
        else:
            n_modes = 8 if pupil else 5
            R = compute_mmse_lo_reconstructor(
                A[:, :n_modes], self.Cx_can[:n_modes, :n_modes] if not pupil else self.Cx_can,
                self.noise_inv(n_subaps).astype(np.float64), TT, PS, pup, coeff,
                dtype=np.float64)
        return R

    def check(self, method, pupil):
        n_subaps = (1, 1, 2) if pupil else (1, 1, 1)
        A_can = real_A(n_subaps)
        if pupil:
            perm, tt, ps, pup = self.PERM, self.TT_NEW, self.PS_NEW, self.PUP_NEW
            Cx = self.Cx_can[np.ix_(perm, perm)]
        else:
            # columns ps | tt (no pupil modes)
            perm, tt, ps, pup = [2, 3, 4, 0, 1], [3, 4], [0, 1, 2], None
            C5 = toy_prior(5)
            self.Cx_can = np.pad(C5, ((0, 3), (0, 3)))          # canonical 8x8 not used
            Cx = C5[np.ix_(perm, perm)]
        A = A_can[:, perm].astype(cpu_float_dtype)
        recon = self.recon_params('pinv' if method == 'pinv' else 'mmse', tt, ps, pup)
        pm = self.manager(A, n_subaps, recon, Cx)
        out = self.run_manager(pm)
        self.assertEqual(out['reconstructor_method'], 'pinv_lo' if method == 'pinv' else 'mmse_lo')
        if method == 'mmse' and not pupil:
            R_can = compute_mmse_lo_reconstructor(
                real_A(n_subaps).astype(cpu_float_dtype)[:, :5], toy_prior(5),
                self.noise_inv(n_subaps).astype(np.float64), TT, PS, None, None,
                dtype=np.float64)
        else:
            R_can = self.canonical(method, n_subaps, pupil)
        atol = 1e-5 * np.abs(R_can).max()
        # main rows: tip-tilt, then plate scale (canonical rows 0..4)
        np.testing.assert_allclose(out['reconstructor'], R_can[:5], rtol=1e-4, atol=atol)
        if pupil:
            # pupil rows in the order of pupil_modes = [focus, astig0, astig45]
            np.testing.assert_allclose(out['reconstructor_pupil'], R_can[5:], rtol=1e-4,
                                       atol=atol)
        else:
            self.assertIsNone(out['reconstructor_pupil'])
        return out, R_can

    def test_pinv_lo_with_pupil_modes(self):
        out, R_can = self.check('pinv', pupil=True)
        # the rows of the pupil focus and of the astigmatisms are not interchangeable
        self.assertGreater(np.abs(R_can[5] - R_can[6]).max(), 1e-3 * np.abs(R_can).max())

    def test_mmse_lo_with_pupil_modes(self):
        out, R_can = self.check('mmse', pupil=True)
        self.assertGreater(np.abs(R_can[5] - R_can[6]).max(), 1e-3 * np.abs(R_can).max())

    def test_pinv_lo_without_pupil_modes(self):
        self.check('pinv', pupil=False)

    def test_mmse_lo_without_pupil_modes(self):
        self.check('mmse', pupil=False)

    def test_main_rows_are_not_sorted_by_column(self):
        """With tt_modes = [3, 4] and ps = [0, 1, 2] sorting the columns would give
        plate scale first: the tip-tilt rows (0, 1) must see a tilt, not a focus."""
        out, R_can = self.check('pinv', pupil=True)
        sorted_rows = np.vstack([R_can[2:5], R_can[:2]])
        self.assertFalse(np.allclose(out['reconstructor'], sorted_rows, atol=1e-6))


if __name__ == '__main__':
    unittest.main()
