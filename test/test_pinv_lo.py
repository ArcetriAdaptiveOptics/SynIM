import itertools
import unittest

from unittest import mock

import numpy as np

import synim
import synim.synim as synim_core
from synim.params_manager import ParamsManager
from synim.params_utils import compute_pinv_lo_reconstructor
from synim.params_manager import _check_recon_method_keys, _resolve_reconstructor_method

H_FOCUS = np.array([[1.0, 0.0], [0.0, 1.0]])
H_AST0 = np.array([[1.0, 0.0], [0.0, -1.0]])
H_AST45 = np.array([[0.0, 1.0], [1.0, 0.0]])
HESSIANS = [H_FOCUS, H_AST0, H_AST45]

MORFEO_TT, MORFEO_PS = [0, 1], [2, 3, 4]
PERMUTED_TT, PERMUTED_PS = [3, 0], [4, 1, 2]


def polar(r, angles_deg):
    a = np.deg2rad(angles_deg)
    return np.column_stack([r * np.cos(a), r * np.sin(a)])


def rot(deg):
    a = np.deg2rad(deg)
    return np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])


Q_IDENT = np.eye(2)
Q_ROTFLIP = 2.5 * np.array([[0.0, 1.0], [1.0, 0.0]]) @ rot(30)
GEOMETRIES = {
    'morfeo': polar(55.0, [0, 120, 240]),
    'irregular': np.array([[10.0, 5.0], [-40.0, 20.0], [15.0, -50.0]]),
}
NORMS = (0.7, 1.3, 2.1)
H_SCALE = 0.3


def offsets(seed=3):
    return np.random.RandomState(seed).uniform(-0.2, 0.2, size=(3, 2))


def build_A(pos, Q=Q_IDENT, norms=NORMS, g=None, h=H_SCALE,
            tt_modes=MORFEO_TT, ps_modes=MORFEO_PS):
    """IM (2 n_wfs, 5): tilt of star i = Q (g_k + h norm_k H_k p_i) for the plate-scale mode k."""
    g = offsets() if g is None else g
    A = np.zeros((2 * len(pos), 5))
    for j, e in enumerate(np.eye(2)):
        A[:, tt_modes[j]] = np.tile(Q @ e, len(pos))
    for k in range(3):
        tilts = (Q @ (g[k][:, None] + h * norms[k] * HESSIANS[k] @ pos.T)).T  # (n_wfs, 2)
        A[:, ps_modes[k]] = tilts.ravel()
    return A


def x_from_parts(tt, ps, tt_modes=MORFEO_TT, ps_modes=MORFEO_PS):
    x = np.zeros(5)
    x[tt_modes] = tt
    x[ps_modes] = ps
    return x


def hessian_to_coeffs(S, norms=NORMS):
    """Plate-scale coefficients c_k such that sum_k c_k norm_k H_k = S (S symmetric)."""
    phys = np.array([(S[0, 0] + S[1, 1]) / 2, (S[0, 0] - S[1, 1]) / 2, S[0, 1]])
    return phys / np.asarray(norms)


def coeffs_to_hessian(c, norms=NORMS):
    return sum(c[k] * norms[k] * HESSIANS[k] for k in range(3))


def pair_frame(pos, pair):
    d = pos[pair[1]] - pos[pair[0]]
    u = d / np.linalg.norm(d)
    return u, np.array([-u[1], u[0]])


def mask_for(active, n=3):
    return [i in active for i in range(n)]


class TestPinvLoAllActive(unittest.TestCase):

    def test_equals_pinv_and_identity(self):
        for pos in GEOMETRIES.values():
            for Q in (Q_IDENT, Q_ROTFLIP):
                A = build_A(pos, Q)
                for mask in (None, [True] * 3):
                    R = compute_pinv_lo_reconstructor(A, pos, MORFEO_TT, MORFEO_PS, mask)
                    np.testing.assert_allclose(R, np.linalg.pinv(A), rtol=1e-4,
                                               atol=1e-5 * np.abs(R).max())
                    np.testing.assert_allclose(R @ A, np.eye(5), atol=1e-4)

    def test_permuted_columns(self):
        pos = GEOMETRIES['irregular']
        A = build_A(pos, Q_ROTFLIP, tt_modes=PERMUTED_TT, ps_modes=PERMUTED_PS)
        R = compute_pinv_lo_reconstructor(A, pos, PERMUTED_TT, PERMUTED_PS)
        np.testing.assert_allclose(R @ A, np.eye(5), atol=1e-4)

    def test_dtype_and_shape(self):
        pos = GEOMETRIES['morfeo']
        A = build_A(pos)
        R = compute_pinv_lo_reconstructor(A, pos, MORFEO_TT, MORFEO_PS)
        self.assertEqual(R.dtype, np.float32)
        self.assertEqual(R.shape, (5, 6))
        R64 = compute_pinv_lo_reconstructor(A, pos, MORFEO_TT, MORFEO_PS, dtype=np.float64)
        self.assertEqual(R64.dtype, np.float64)


class TestPinvLoOneActive(unittest.TestCase):

    def cases(self):
        for name, pos in GEOMETRIES.items():
            for Q in (Q_IDENT, Q_ROTFLIP):
                for tt, ps in ((MORFEO_TT, MORFEO_PS), (PERMUTED_TT, PERMUTED_PS)):
                    for i in range(3):
                        A = build_A(pos, Q, tt_modes=tt, ps_modes=ps)
                        R = compute_pinv_lo_reconstructor(
                            A, pos, tt, ps, mask_for([i]), dtype=np.float64)
                        yield pos, A, R, tt, ps, i

    def test_plate_scale_rows_zero(self):
        for pos, A, R, tt, ps, i in self.cases():
            np.testing.assert_array_equal(R[ps], 0)

    def test_inactive_columns_zero(self):
        for pos, A, R, tt, ps, i in self.cases():
            for j in range(3):
                if j != i:
                    np.testing.assert_array_equal(R[:, 2 * j:2 * j + 2], 0)

    def test_pure_tip_tilt_recovered(self):
        for pos, A, R, tt, ps, i in self.cases():
            x = x_from_parts([0.37, -1.2], [0, 0, 0], tt, ps)
            np.testing.assert_allclose(R @ (A @ x), x, atol=1e-6)

    def test_pure_plate_scale_reproduces_active_slopes(self):
        for pos, A, R, tt, ps, i in self.cases():
            x = x_from_parts([0, 0], [0.4, -0.9, 1.1], tt, ps)
            s = A @ x
            xr = R @ s
            np.testing.assert_allclose(xr[ps], 0, atol=1e-12)
            np.testing.assert_allclose((A @ xr)[2 * i:2 * i + 2], s[2 * i:2 * i + 2],
                                       atol=1e-6)

    def test_ignores_inactive_slopes(self):
        pos = GEOMETRIES['morfeo']
        A = build_A(pos)
        R = compute_pinv_lo_reconstructor(A, pos, MORFEO_TT, MORFEO_PS, [False, True, False])
        s = A @ x_from_parts([1, 2], [0.1, 0.2, 0.3])
        s2 = s.copy()
        s2[[0, 1, 4, 5]] = [50, -3, 7, 9]
        np.testing.assert_allclose(R @ s, R @ s2, atol=1e-6)


class TestPinvLoTwoActive(unittest.TestCase):

    PAIRS = [(0, 1), (0, 2), (1, 2)]

    def cases(self):
        for pos in GEOMETRIES.values():
            for Q in (Q_IDENT, Q_ROTFLIP):
                for tt, ps in ((MORFEO_TT, MORFEO_PS), (PERMUTED_TT, PERMUTED_PS)):
                    for pair in self.PAIRS:
                        A = build_A(pos, Q, tt_modes=tt, ps_modes=ps)
                        R = compute_pinv_lo_reconstructor(
                            A, pos, tt, ps, mask_for(pair), dtype=np.float64)
                        yield pos, Q, A, R, tt, ps, pair

    @staticmethod
    def rows(pair):
        return [2 * pair[0], 2 * pair[0] + 1, 2 * pair[1], 2 * pair[1] + 1]

    def test_cylinder_along_baseline_recovered(self):
        for pos, Q, A, R, tt, ps, pair in self.cases():
            u, _ = pair_frame(pos, pair)
            c = hessian_to_coeffs(np.outer(u, u))
            x = x_from_parts([0.5, -0.3], c, tt, ps)
            np.testing.assert_allclose(R @ (A @ x), x, atol=1e-6)

    def test_cylinder_perpendicular_not_in_plate_scale(self):
        for pos, Q, A, R, tt, ps, pair in self.cases():
            _, up = pair_frame(pos, pair)
            x = x_from_parts([0, 0], hessian_to_coeffs(np.outer(up, up)), tt, ps)
            s = A @ x
            xr = R @ s
            np.testing.assert_allclose(xr[ps], 0, atol=1e-6)
            r = self.rows(pair)
            np.testing.assert_allclose((A @ xr)[r], s[r], atol=1e-6)

    def test_saddle_rejected(self):
        for pos, Q, A, R, tt, ps, pair in self.cases():
            u, up = pair_frame(pos, pair)
            S = np.outer(u, up) + np.outer(up, u)
            x = x_from_parts([0, 0], hessian_to_coeffs(S), tt, ps)
            np.testing.assert_allclose((R @ (A @ x))[ps], 0, atol=1e-6)

    def test_field_rotation_rejected(self):
        omega = 0.05
        J = np.array([[0.0, -1.0], [1.0, 0.0]])
        for pos, Q, A, R, tt, ps, pair in self.cases():
            s = np.zeros(6)
            s[[0, 1, 2, 3, 4, 5]] = np.random.RandomState(0).randn(6)  # inactive: junk
            for i in pair:
                s[2 * i:2 * i + 2] = Q @ (omega * J @ pos[i])
            np.testing.assert_allclose((R @ s)[ps], 0, atol=1e-6)

    def test_independent_of_Q_and_normalization(self):
        """The reconstructed physical Hessian is the same for any Q and mode normalization."""
        norm_sets = [NORMS, (1.0, 1.0, 1.0), (3.0, 0.2, 5.0)]
        for pos in GEOMETRIES.values():
            for pair in self.PAIRS:
                u, _ = pair_frame(pos, pair)
                S = np.outer(u, u)
                for Q, norms in itertools.product((Q_IDENT, Q_ROTFLIP), norm_sets):
                    A = build_A(pos, Q, norms=norms)
                    R = compute_pinv_lo_reconstructor(
                        A, pos, MORFEO_TT, MORFEO_PS, mask_for(pair), dtype=np.float64)
                    # physical field: tilt = Q h S p (+ a common tilt, absorbed by TT)
                    s = (Q @ (H_SCALE * S @ pos.T)).T.ravel() + np.tile([0.2, -0.1], 3)
                    xr = R @ s
                    np.testing.assert_allclose(coeffs_to_hessian(xr[MORFEO_PS], norms), S,
                                               atol=1e-6)

    def test_inactive_columns_zero_and_shape(self):
        for pos, Q, A, R, tt, ps, pair in self.cases():
            self.assertEqual(R.shape, (5, 6))
            k = ({0, 1, 2} - set(pair)).pop()
            np.testing.assert_array_equal(R[:, 2 * k:2 * k + 2], 0)

    def test_default_dtype_float32(self):
        pos = GEOMETRIES['morfeo']
        R = compute_pinv_lo_reconstructor(build_A(pos), pos, MORFEO_TT, MORFEO_PS,
                                          [True, True, False])
        self.assertEqual(R.dtype, np.float32)


class TestPinvLoErrors(unittest.TestCase):

    def setUp(self):
        self.pos = GEOMETRIES['morfeo']
        self.A = build_A(self.pos)

    def test_wrong_row_count(self):
        with self.assertRaises(ValueError):
            compute_pinv_lo_reconstructor(self.A[:5], self.pos, MORFEO_TT, MORFEO_PS)

    def test_wrong_mode_list_lengths(self):
        with self.assertRaises(ValueError):
            compute_pinv_lo_reconstructor(self.A, self.pos, [0, 1, 2], [3, 4])
        with self.assertRaises(ValueError):
            compute_pinv_lo_reconstructor(self.A, self.pos, [0], [1, 2, 3])

    def test_modes_overlap_or_missing(self):
        with self.assertRaises(ValueError):
            compute_pinv_lo_reconstructor(self.A, self.pos, [0, 1], [1, 3, 4])  # overlap
        with self.assertRaises(ValueError):
            compute_pinv_lo_reconstructor(self.A, self.pos, [0, 1], [2, 3, 7])  # missing 4

    def test_two_active_collinear(self):
        pos = np.array([[0.0, 0.0], [10.0, 5.0], [-20.0, -10.0]])
        A = build_A(pos)
        for pair in ((0, 1), (0, 2), (1, 2)):
            with self.assertRaises(ValueError):
                compute_pinv_lo_reconstructor(A, pos, MORFEO_TT, MORFEO_PS, mask_for(pair))

    def test_collinear_all_active_warns(self):
        # 3 aligned NGSs: the plate scale is not fully seen, the pseudo-inverse
        # cuts nothing and amplifies the noise: a warning, not an error
        pos = np.array([[0.0, 0.0], [10.0, 5.0], [-20.0, -10.0]])
        A = build_A(pos)
        with self.assertWarns(UserWarning):
            compute_pinv_lo_reconstructor(A, pos, MORFEO_TT, MORFEO_PS)

    def test_well_conditioned_no_warning(self):
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            compute_pinv_lo_reconstructor(self.A, self.pos, MORFEO_TT, MORFEO_PS)

    def test_bad_active_mask(self):
        with self.assertRaises(ValueError):
            compute_pinv_lo_reconstructor(self.A, self.pos, MORFEO_TT, MORFEO_PS,
                                          [False] * 3)
        with self.assertRaises(ValueError):
            compute_pinv_lo_reconstructor(self.A, self.pos, MORFEO_TT, MORFEO_PS,
                                          [True, True])


WEIGHT_SETS = ([1.0, 0.3, 4.0], [5.0, 1.0, 0.2])


def lo(A, pos, mask=None, w=None, tt=MORFEO_TT, ps=MORFEO_PS, dtype=np.float64):
    return compute_pinv_lo_reconstructor(A, pos, tt, ps, mask, w, dtype=dtype)


class TestPinvLoWeights(unittest.TestCase):

    def test_three_active_equals_weighted_ls_and_left_inverse(self):
        for pos in GEOMETRIES.values():
            for Q in (Q_IDENT, Q_ROTFLIP):
                A = build_A(pos, Q)
                for w in WEIGHT_SETS:
                    W = np.diag(np.repeat(w, 2))
                    expected = np.linalg.solve(A.T @ W @ A, A.T @ W)
                    R = lo(A, pos, w=w, dtype=np.float32)
                    self.assertEqual(R.dtype, np.float32)
                    np.testing.assert_allclose(R, expected, rtol=1e-4,
                                               atol=1e-5 * np.abs(expected).max())
                    np.testing.assert_allclose(R @ A, np.eye(5), atol=1e-4)

    def test_scale_invariance_and_equal_weights(self):
        for pos in GEOMETRIES.values():
            A = build_A(pos, Q_ROTFLIP)
            for mask in (None, [True, True, False], [False, True, True], [True, False, False]):
                w = np.array(WEIGHT_SETS[0])
                np.testing.assert_allclose(lo(A, pos, mask, 7.5 * w), lo(A, pos, mask, w),
                                           rtol=1e-8, atol=1e-10)
                np.testing.assert_allclose(lo(A, pos, mask, [2.0, 2.0, 2.0]),
                                           lo(A, pos, mask), rtol=1e-8, atol=1e-10)

    def test_default_is_unit_weights(self):
        pos = GEOMETRIES['irregular']
        A = build_A(pos)
        np.testing.assert_array_equal(lo(A, pos, w=[1, 1, 1]), lo(A, pos, w=None))

    def test_one_active_independent_of_weights(self):
        for pos in GEOMETRIES.values():
            for Q in (Q_IDENT, Q_ROTFLIP):
                A = build_A(pos, Q)
                for i in range(3):
                    R0 = lo(A, pos, mask_for([i]))
                    for w in WEIGHT_SETS:
                        np.testing.assert_allclose(lo(A, pos, mask_for([i]), w), R0,
                                                   rtol=1e-8, atol=1e-10)

    def test_two_active_consistent_inputs_with_weights(self):
        for pos in GEOMETRIES.values():
            for Q in (Q_IDENT, Q_ROTFLIP):
                A = build_A(pos, Q)
                for pair in TestPinvLoTwoActive.PAIRS:
                    rows = TestPinvLoTwoActive.rows(pair)
                    u, up = pair_frame(pos, pair)
                    for w in WEIGHT_SETS:
                        R = lo(A, pos, mask_for(pair), w)
                        # TT + baseline cylinder: recovered exactly
                        x = x_from_parts([0.5, -0.3], hessian_to_coeffs(np.outer(u, u)))
                        np.testing.assert_allclose(R @ (A @ x), x, atol=1e-6)
                        # perpendicular cylinder: no plate scale, active slopes reproduced
                        s = A @ x_from_parts([0, 0], hessian_to_coeffs(np.outer(up, up)))
                        xr = R @ s
                        np.testing.assert_allclose(xr[MORFEO_PS], 0, atol=1e-6)
                        np.testing.assert_allclose((A @ xr)[rows], s[rows], atol=1e-6)
                        # saddle: rejected
                        S = np.outer(u, up) + np.outer(up, u)
                        s = A @ x_from_parts([0, 0], hessian_to_coeffs(S))
                        np.testing.assert_allclose((R @ s)[MORFEO_PS], 0, atol=1e-6)
                        # rigid field rotation (junk on the inactive star)
                        s = np.random.RandomState(0).randn(6)
                        J = np.array([[0.0, -1.0], [1.0, 0.0]])
                        for i in pair:
                            s[2 * i:2 * i + 2] = Q @ (0.05 * J @ pos[i])
                        np.testing.assert_allclose((R @ s)[MORFEO_PS], 0, atol=1e-6)

    def tt_errors(self, pos, Q, delta):
        A = build_A(pos, Q)
        a = np.array([0.4, -0.7])
        s = A @ x_from_parts(a, [0, 0, 0])
        s[4:6] += delta
        errs = []
        for w3 in (1.0, 0.3, 0.1, 0.01):
            R = lo(A, pos, w=[1.0, 1.0, w3])
            errs.append(np.linalg.norm((R @ s)[MORFEO_TT] - a))
        return errs

    def test_downweighting_noisy_star_reduces_tt_error(self):
        J = np.array([[0.0, -1.0], [1.0, 0.0]])
        for pos in GEOMETRIES.values():
            for Q in (Q_IDENT, Q_ROTFLIP):
                deltas = {'rotation_star3': Q @ (0.05 * J @ pos[2]),
                          'offset_star3': np.array([1.0, 0.5])}
                for name, d in deltas.items():
                    with self.subTest(delta=name, Q=Q.tolist()):
                        errs = self.tt_errors(pos, Q, d)
                        self.assertGreater(errs[0], 0)
                        self.assertTrue(np.all(np.diff(errs) < 0), errs)

    def test_downweighting_strongly_reduces_error_morfeo_rotation(self):
        # Holds for this geometry; for the irregular one the error only drops to ~35%
        pos = GEOMETRIES['morfeo']
        for Q in (Q_IDENT, Q_ROTFLIP):
            d = Q @ (0.05 * np.array([[0.0, -1.0], [1.0, 0.0]]) @ pos[2])
            errs = self.tt_errors(pos, Q, d)
            self.assertLess(errs[-1], 0.1 * errs[0])


class TestPinvLoWeightErrors(unittest.TestCase):

    def setUp(self):
        self.pos = GEOMETRIES['morfeo']
        self.A = build_A(self.pos)

    def test_bad_weights(self):
        for w in ([1.0, 1.0], [1.0] * 4, [1.0, 0.0, 1.0], [1.0, -1.0, 1.0], [[1.0] * 3]):
            with self.subTest(w=w), self.assertRaises(ValueError):
                lo(self.A, self.pos, w=w)

    def test_zero_weight_error_also_for_inactive_star(self):
        with self.assertRaises(ValueError):
            lo(self.A, self.pos, [True, True, False], [1.0, 1.0, 0.0])

    def test_n_wfs_not_three(self):
        for n in (2, 4):
            pos = polar(55.0, np.linspace(0, 360, n, endpoint=False) + 10)
            A = np.random.RandomState(1).randn(2 * n, 5)
            for mask in (None, [True] * n):
                with self.subTest(n=n), self.assertRaises(ValueError):
                    lo(A, pos, mask)


def recon_params(method=None, sigma2=0.0, elong=False, na=0.0, tg=0.0, nlow=0,
                 tt=None, ps=None, wts=None):
    return {'sigma2_in_nm2': sigma2, 'noise_elong_model': elong, 'naThicknessInM': na,
            'tGparameter': tg, 'n_low_modes_zero_filt': nlow, 'reconstructor_method': method,
            'tt_modes': tt, 'plate_scale_modes': ps, 'wfs_weights': wts}


class TestCheckReconMethodKeys(unittest.TestCase):

    def check(self, **kw):
        _check_recon_method_keys('sh', recon_params(**kw))

    def test_mmse_ok(self):
        self.check(method=None, sigma2=10.0)
        self.check(method='mmse', sigma2=10.0)
        self.check(method='mmse')

    def test_unknown_method(self):
        with self.assertRaises(ValueError):
            self.check(method='foo')

    def test_pinv_and_pinv_lo_reject_mmse_keys(self):
        bad = [dict(sigma2=1.0), dict(elong=True), dict(na=1e4), dict(tg=0.5), dict(nlow=2)]
        for method in ('pinv', 'pinv_lo'):
            extra = dict(tt=[0, 1], ps=[2, 3, 4]) if method == 'pinv_lo' else {}
            for kw in bad:
                with self.subTest(method=method, kw=kw), self.assertRaises(ValueError):
                    self.check(method=method, **kw, **extra)

    def test_pinv_lo_ok(self):
        for sigma2 in (0.0, -1.0):
            self.check(method='pinv_lo', sigma2=sigma2, tt=[0, 1], ps=[2, 3, 4])

    def test_pinv_ok_neutral(self):
        self.check(method='pinv')

    def test_pinv_lo_missing_lists(self):
        for kw in (dict(tt=[0, 1]), dict(ps=[2, 3, 4]), {}):
            with self.subTest(kw=kw), self.assertRaises(ValueError):
                self.check(method='pinv_lo', **kw)

    def test_wfs_weights_ok_with_pinv_lo(self):
        self.check(method='pinv_lo', tt=[0, 1], ps=[2, 3, 4], wts=[1.0, 0.3, 4.0])

    def test_wfs_weights_rejected_without_pinv_lo(self):
        for method in ('mmse', 'pinv', None):
            with self.subTest(method=method), self.assertRaises(ValueError):
                self.check(method=method, wts=[1.0, 0.3, 4.0])

    def test_mode_lists_rejected_without_pinv_lo(self):
        for method in ('mmse', 'pinv', None):
            for kw in (dict(tt=[0, 1]), dict(ps=[2, 3, 4]),
                       dict(tt=[0, 1], ps=[2, 3, 4])):
                with self.subTest(method=method, kw=kw), self.assertRaises(ValueError):
                    self.check(method=method, **kw)


# ---------------------------------------------------------------------------
# Integration tests with real SynIM interaction matrices (1x1 SH, 3 NGSs)
#
# Convention found in SynIM (specula_convention=True): the slope x axis and the
# x of gs_pol_coo = (r, theta), x = r cos(theta), y = r sin(theta), are the
# axis 1 (columns) of the DM array; y is the axis 0 (rows). With the DM phase
# written as phi(x, y) with x = column coordinate, the tilt of the star at p is
# proportional to the gradient of phi at the metapupil shifted by p, so the
# plate-scale mode k gives the tilt  h * H_k p  (H_k: Hessian of the mode),
# with the same H_k as H_FOCUS, H_AST0, H_AST45 above.
# ---------------------------------------------------------------------------
PUP_DIAM_M = 8.0
N_PUP = 64
N_DM_ALT = 144          # 64 px + 2 x 32 px (shift at 55" and 15 km) + margin
H_ALT_M = 15000.0
FOV_ARCSEC = 4.0
STAR_POS = polar(55.0, [0, 120, 240])
GEOM_NORMS = (0.02, 0.05, 0.03)     # arbitrary mode normalizations
ROTATIONS = (0.0, 40.0, 90.0)


def _pupil_mask():
    yy, xx = np.mgrid[:N_PUP, :N_PUP]
    r = np.hypot(xx - (N_PUP - 1) / 2, yy - (N_PUP - 1) / 2)
    return (r < N_PUP / 2).astype(np.float32)


def _dm_coords(n):
    """Coordinates in m, centred on the DM: x along axis 1 (columns), y along axis 0."""
    pitch = PUP_DIAM_M / N_PUP
    x, y = np.meshgrid((np.arange(n) - (n - 1) / 2) * pitch,
                       (np.arange(n) - (n - 1) / 2) * pitch, indexing='xy')
    return x, y


def ground_modes():
    x, y = _dm_coords(N_PUP)
    return np.stack([x, y], axis=2).astype(np.float32)


def altitude_modes(norms=GEOM_NORMS):
    x, y = _dm_coords(N_DM_ALT)
    return np.stack([norms[0] * (x ** 2 + y ** 2), norms[1] * (x ** 2 - y ** 2),
                     norms[2] * 2 * x * y], axis=2).astype(np.float32)


def sh_im(dm_array, dm_mask, dm_height, pol_coo, wfs_rotation=0.0):
    """IM (2, n_modes) of a 1x1 SH on an infinite-height star."""
    im = synim_core.interaction_matrix(
        pup_diam_m=PUP_DIAM_M, pup_mask=_pupil_mask(), dm_array=dm_array,
        dm_mask=dm_mask, dm_height=dm_height, dm_rotation=0.0, wfs_nsubaps=1,
        wfs_fov_arcsec=FOV_ARCSEC, gs_pol_coo=pol_coo, gs_height=np.inf,
        wfs_rotation=wfs_rotation, wfs_translation=[0.0, 0.0], wfs_mag_global=1.0,
        idx_valid_sa=np.array([[0, 0]]), slope_method='derivatives')
    return synim.cpuArray(im).astype(np.float64)


def real_im(rotations, positions=STAR_POS):
    """(6, 5): ground tip, tilt (columns 0, 1) + altitude focus, astig0, astig45 (2, 3, 4)."""
    blocks = []
    for p, rot_deg in zip(positions, rotations):
        pol = (float(np.hypot(*p)), float(np.rad2deg(np.arctan2(p[1], p[0]))))
        ground = sh_im(ground_modes(), np.ones((N_PUP, N_PUP), np.float32), 0.0, pol, rot_deg)
        alt = sh_im(altitude_modes(), np.ones((N_DM_ALT, N_DM_ALT), np.float32),
                    H_ALT_M, pol, rot_deg)
        blocks.append(np.hstack([ground, alt]))
    return np.vstack(blocks)


class TestPinvLoPlateScaleTilts(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.A = real_im(ROTATIONS)
        cls.T = real_im((0.0, 0.0, 0.0))[:, MORFEO_PS]
        cls.A0 = real_im((0.0, 0.0, 0.0))

    def recon(self, pair, A=None, tilts='T'):
        A = self.A if A is None else A
        tilts = self.T if tilts == 'T' else tilts
        return compute_pinv_lo_reconstructor(
            A, STAR_POS, MORFEO_TT, MORFEO_PS, mask_for(pair),
            plate_scale_tilts=tilts, dtype=np.float64)

    def test_reference_tilts_follow_hessian_model(self):
        """Without rotation the tilt of mode k on the star at p is c * norm_k H_k p, c > 0."""
        # x, y of gs_pol_coo are the axes 1 and 0 of the DM array (see above)
        for k in range(3):
            tilts = self.T[:, k].reshape(3, 2)
            expected = GEOM_NORMS[k] * (HESSIANS[k] @ STAR_POS.T).T
            ratio = np.linalg.lstsq(expected.ravel()[:, None], tilts.ravel(), rcond=None)[0][0]
            np.testing.assert_allclose(tilts, ratio * expected, atol=0.02 * np.abs(tilts).max())
            self.assertGreater(ratio, 0)

    def test_rotated_wfs_differ_from_reference(self):
        # the 40 and 90 deg WFS blocks of the plate-scale columns are rotated
        self.assertGreater(np.abs(self.A[2:, MORFEO_PS] - self.T[2:]).max(),
                           0.5 * np.abs(self.T).max())
        np.testing.assert_allclose(self.A[:2, MORFEO_PS], self.T[:2], atol=1e-6)

    def test_pair_cylinder_with_reference_tilts(self):
        for pair in TestPinvLoTwoActive.PAIRS:
            u, up = pair_frame(STAR_POS, pair)
            R = self.recon(pair)
            tol = 1e-4
            # cylinder along the baseline (+ tip-tilt): recovered
            x = x_from_parts([0.5, -0.3], hessian_to_coeffs(np.outer(u, u), GEOM_NORMS))
            np.testing.assert_allclose(R @ (self.A @ x), x, atol=tol * np.abs(x).max())
            # perpendicular cylinder and saddle: no plate scale
            for S in (np.outer(up, up), np.outer(u, up) + np.outer(up, u)):
                xs = x_from_parts([0, 0], hessian_to_coeffs(S, GEOM_NORMS))
                s = self.A @ xs
                # leakage ~1e-3: the rotated WFS resamples the phase (bilinear)
                self.assertLess(np.abs((R @ s)[MORFEO_PS]).max(), 5e-3 * np.abs(xs).max())

    def test_pair_hessian_is_uu_for_any_input(self):
        """The reconstructed plate-scale Hessian of a generic field is along u u^T."""
        rng = np.random.RandomState(5)
        for pair in TestPinvLoTwoActive.PAIRS:
            u, up = pair_frame(STAR_POS, pair)
            R = self.recon(pair)
            xr = R @ (self.A @ rng.randn(5) * 0.3)
            S = coeffs_to_hessian(xr[MORFEO_PS], GEOM_NORMS)
            self.assertLess(abs(up @ S @ up), 1e-4 * np.abs(S).max())
            self.assertLess(abs(u @ S @ up), 1e-4 * np.abs(S).max())

    def test_without_reference_tilts_cylinder_is_wrong(self):
        """Documents why the reference is needed: rotated slope axes spoil G_k."""
        for pair in TestPinvLoTwoActive.PAIRS:
            u, _ = pair_frame(STAR_POS, pair)
            x = x_from_parts([0, 0], hessian_to_coeffs(np.outer(u, u), GEOM_NORMS))
            s = self.A @ x
            good = (self.recon(pair) @ s)[MORFEO_PS]
            bad = (compute_pinv_lo_reconstructor(
                self.A, STAR_POS, MORFEO_TT, MORFEO_PS, mask_for(pair), dtype=np.float64)
                @ s)[MORFEO_PS]
            err = np.linalg.norm(bad - x[MORFEO_PS]) / np.linalg.norm(x[MORFEO_PS])
            print(f"pair {pair}: cylinder error without reference {err:.3f}, "
                  f"with reference {np.linalg.norm(good - x[MORFEO_PS]) / np.linalg.norm(x[MORFEO_PS]):.1e}")
            self.assertGreater(err, 0.1)

    def test_same_R_without_rotation(self):
        for pair in TestPinvLoTwoActive.PAIRS:
            R_ref = compute_pinv_lo_reconstructor(
                self.A0, STAR_POS, MORFEO_TT, MORFEO_PS, mask_for(pair),
                plate_scale_tilts=self.T, dtype=np.float64)
            R_none = compute_pinv_lo_reconstructor(
                self.A0, STAR_POS, MORFEO_TT, MORFEO_PS, mask_for(pair), dtype=np.float64)
            np.testing.assert_allclose(R_ref, R_none, rtol=1e-8, atol=1e-10)

    def test_bad_tilts_shape(self):
        with self.assertRaises(ValueError):
            self.recon((0, 1), tilts=self.T[:4])


class TestComputeReferenceTilts(unittest.TestCase):

    N_MODES = 5
    ROT_IN_PARAMS = 33.0

    @classmethod
    def setUpClass(cls):
        # 5 absolute modes of one DM: tip, tilt, then focus, astig0, astig45; the DM is
        # at altitude for all of them, only the column selection and slicing are checked
        x, y = _dm_coords(N_DM_ALT)
        cls.dm_array = np.stack(
            [x, y, GEOM_NORMS[0] * (x ** 2 + y ** 2), GEOM_NORMS[1] * (x ** 2 - y ** 2),
             GEOM_NORMS[2] * 2 * x * y], axis=2).astype(np.float32)
        cls.dm_mask = np.ones((N_DM_ALT, N_DM_ALT), np.float32)

    def make_manager(self):
        pm = ParamsManager.__new__(ParamsManager)
        pm.wfs_list = [{'name': f'ngs{i + 1}', 'index': i} for i in range(3)]
        pm.wfs_list.append({'name': 'lgs1', 'index': 0})     # must be ignored
        self.calls = []

        def prepare(wfs_type, wfs_index, dm_index=None, layer_index=None):
            self.calls.append((wfs_type, wfs_index, dm_index, layer_index))
            p = STAR_POS[wfs_index]
            return dict(
                pup_diam_m=PUP_DIAM_M, pup_mask=_pupil_mask(), dm_array=self.dm_array,
                dm_mask=self.dm_mask, dm_height=H_ALT_M,
                gs_pol_coo=(float(np.hypot(*p)), float(np.rad2deg(np.arctan2(p[1], p[0])))),
                gs_height=np.inf, dm_rotation=0.0, wfs_nsubaps=1,
                wfs_fov_arcsec=FOV_ARCSEC, idx_valid_sa=np.array([[0, 0]]),
                wfs_rotation=self.ROT_IN_PARAMS, wfs_translation=[5.0, -3.0],
                wfs_mag_global=1.1)

        pm.prepare_interaction_matrix_params = prepare
        return pm

    def direct(self, wfs_index, modes):
        p = STAR_POS[wfs_index]
        pol = (float(np.hypot(*p)), float(np.rad2deg(np.arctan2(p[1], p[0]))))
        return sh_im(self.dm_array[:, :, modes], self.dm_mask, H_ALT_M, pol, 0.0)

    def test_shape_and_equals_unrotated_direct_im(self):
        pm = self.make_manager()
        T = pm.compute_reference_tilts('ngs', 'dm', [[2, 3, 4]], [0], [0, 1, 2])
        self.assertEqual(T.shape, (6, 3))
        expected = np.vstack([self.direct(i, [2, 3, 4]) for i in range(3)])
        np.testing.assert_allclose(T, expected, rtol=1e-5, atol=1e-9)
        # the rotation of the params (here 33 deg) is ignored
        rotated = sh_im(self.dm_array[:, :, [2, 3, 4]], self.dm_mask, H_ALT_M,
                        (55.0, 0.0), self.ROT_IN_PARAMS)
        self.assertGreater(np.abs(rotated - T[:2]).max(), 0.1 * np.abs(T).max())
        # only the NGS WFSs, one call each, for the 'dm' component 0
        self.assertEqual(self.calls, [('ngs', i, 0, None) for i in range(3)])

    def test_column_selection_over_several_components(self):
        pm = self.make_manager()
        # assembled IM: DM 0 -> absolute modes [0, 1] (columns 0, 1),
        # DM 1 -> modes [2, 3, 4] (columns 2, 3, 4)
        T = pm.compute_reference_tilts('ngs', 'dm', [[0, 1], [2, 3, 4]], [1, 2], [2, 3, 4])
        self.assertEqual(T.shape, (6, 3))
        expected = np.vstack([self.direct(i, [2, 3, 4]) for i in range(3)])
        np.testing.assert_allclose(T, expected, rtol=1e-5, atol=1e-9)
        # only the component of the selected columns is computed, with its own index
        self.assertEqual(self.calls, [('ngs', i, 2, None) for i in range(3)])

    def test_columns_unsorted_and_mixed_components(self):
        pm = self.make_manager()
        T = pm.compute_reference_tilts('ngs', 'dm', [[0, 1], [2, 3, 4]], [1, 2], [4, 0, 2])
        for i in range(3):
            np.testing.assert_allclose(
                T[2 * i:2 * i + 2, 0], self.direct(i, [4])[:, 0], rtol=1e-5, atol=1e-9)
            np.testing.assert_allclose(
                T[2 * i:2 * i + 2, 1], self.direct(i, [0])[:, 0], rtol=1e-5, atol=1e-9)
            np.testing.assert_allclose(
                T[2 * i:2 * i + 2, 2], self.direct(i, [2])[:, 0], rtol=1e-5, atol=1e-9)

    def test_dm_array_sliced_to_requested_modes(self):
        pm = self.make_manager()
        shapes = []
        real = synim_core.interaction_matrix

        def spy(**kw):
            shapes.append(tuple(kw['dm_array'].shape))
            return real(**kw)

        with mock.patch.object(synim_core, 'interaction_matrix', side_effect=spy):
            pm.compute_reference_tilts('ngs', 'dm', [[0, 1], [2, 3, 4]], [1, 2], [3, 4])
        self.assertEqual(shapes, [(N_DM_ALT, N_DM_ALT, 2)] * 3)

    def test_reference_tilts_feed_pinv_lo(self):
        """Tilts from the manager (no rotation) define the same cylinder as the direct ones."""
        pm = self.make_manager()
        T = pm.compute_reference_tilts('ngs', 'dm', [[2, 3, 4]], [0], [0, 1, 2])
        A = real_im(ROTATIONS)
        for pair in TestPinvLoTwoActive.PAIRS:
            R1 = compute_pinv_lo_reconstructor(A, STAR_POS, MORFEO_TT, MORFEO_PS,
                                               mask_for(pair), plate_scale_tilts=T,
                                               dtype=np.float64)
            R2 = compute_pinv_lo_reconstructor(A, STAR_POS, MORFEO_TT, MORFEO_PS,
                                               mask_for(pair),
                                               plate_scale_tilts=real_im((0, 0, 0))[:, 2:],
                                               dtype=np.float64)
            np.testing.assert_allclose(R1, R2, rtol=1e-4, atol=1e-6 * np.abs(R2).max())




class TestCheckReconMethodKeysSigma2List(unittest.TestCase):
    """sigma2inNm2 as one value per WFS (MMSE): neutral for pinv_lo only if all <= 0."""

    def _params(self, sigma2):
        return {'sigma2_in_nm2': sigma2, 'noise_elong_model': False, 'naThicknessInM': 0.0,
                'tGparameter': 0.0, 'n_low_modes_zero_filt': 0,
                'reconstructor_method': 'pinv_lo', 'tt_modes': [0, 1],
                'plate_scale_modes': [2, 3, 4], 'wfs_weights': None}

    def test_list(self):
        _check_recon_method_keys('ngs', self._params([0.0, -1.0, 0.0]))
        with self.assertRaises(ValueError):
            _check_recon_method_keys('ngs', self._params([0.0, 1e4, 0.0]))


class TestPinvLoComponentType(unittest.TestCase):
    """pinv_lo gives DM commands: on layers it would need a projection, so it raises."""

    def test_layer_raises_before_computing(self):
        pm = ParamsManager.__new__(ParamsManager)
        pm.verbose = False
        pm.ngs_recon_params = {'reconstructor_method': 'pinv_lo', 'tt_modes': [0, 1],
                               'plate_scale_modes': [2, 3, 4], 'wfs_weights': None}
        with mock.patch.object(ParamsManager, 'compute_interaction_matrices') as cim:
            with self.assertRaises(ValueError):
                pm.compute_tomographic_reconstructor(r0=0.15, L0=25.0, wfs_type='ngs',
                                                     component_type='layer')
            cim.assert_not_called()


class TestResolveReconstructorMethod(unittest.TestCase):
    """Argument of compute_tomographic_reconstructor vs yml reconstructor_method."""

    def test_defaults_and_argument_without_yml(self):
        self.assertEqual(_resolve_reconstructor_method(None, None, 'ngs'), 'mmse')
        self.assertEqual(_resolve_reconstructor_method('pinv', None, 'ngs'), 'pinv')
        self.assertEqual(_resolve_reconstructor_method('mmse', None, 'ngs'), 'mmse')

    def test_yml_wins_and_cannot_be_contradicted(self):
        for yml in ('mmse', 'pinv', 'pinv_lo'):
            self.assertEqual(_resolve_reconstructor_method(None, yml, 'ngs'), yml)
            self.assertEqual(_resolve_reconstructor_method(yml, yml, 'ngs'), yml)
        with self.assertRaises(ValueError):
            _resolve_reconstructor_method('mmse', 'pinv_lo', 'ngs')
        with self.assertRaises(ValueError):
            _resolve_reconstructor_method('pinv', 'mmse', 'ngs')

    def test_pinv_lo_only_from_yml(self):
        with self.assertRaises(ValueError):
            _resolve_reconstructor_method('pinv_lo', None, 'ngs')

    def test_unknown_method(self):
        with self.assertRaises(ValueError):
            _resolve_reconstructor_method('svd', None, 'ngs')

if __name__ == '__main__':
    unittest.main()
