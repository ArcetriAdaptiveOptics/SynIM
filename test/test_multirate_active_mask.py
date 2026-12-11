"""
Multirate LUT: the active_wfs_mask of compute_tomographic_reconstructor must
select the slopes of the active WFSs.

Checked (no heavy IM computation: the steps that need the optics are replaced
by small synthetic matrices):
  - ParamsManager._active_slope_rows: contiguous row blocks of the active WFSs,
    None when everything is active, errors for bad masks / slope counts;
  - MMSE with a mask equals (A_a^T N_a A_a + C^-1)^-1 A_a^T N_a on the active
    rows only, placed in the active columns, with zero columns for the inactive
    WFSs (SPECULA ModalrecMultirate format);
  - different masks give different reconstructors (the old bug: all equal to
    the all-active one); None and all-True give the full MMSE;
  - 'pinv' with a mask equals pinv(A_active) in the active columns;
  - the noise covariance is built for all the WFSs (active_wfs_mask=None);
  - sigma2inNm2 as a list, one value per WFS: parsing, formatting, and the
    diagonal noise model (variance of the slopes of WFS i scales as sigma2_i,
    a shorter vector raises instead of being repeated by fill_diagonal).
"""
import unittest
from unittest import mock

import numpy as np

# SynIM (and SPECULA) are initialized by test/__init__.py, on CPU or GPU
import synim
import synim.synim as synim_mod  # the module referenced as `synim` in params_manager
from synim import cpu_float_dtype
from synim.params_manager import (ParamsManager, _format_sigma2, _parse_sigma2,
                                  _sigma2_per_wfs)

N_VALID = [1, 4, 2]                      # valid subapertures per WFS
N_SLOPES = [2 * n for n in N_VALID]      # 2, 8, 4
N_TOT = sum(N_SLOPES)                    # 14
N_MODES = 5
SIGMA2 = [1.0, 4.0, 9.0]                 # different noise per WFS (slope units)
OFFSETS = np.concatenate([[0], np.cumsum(N_SLOPES)])


def _rows(*wfs_idx):
    return np.concatenate([np.arange(OFFSETS[i], OFFSETS[i + 1]) for i in wfs_idx])


def _make_pm(n_valid=N_VALID, wfs_type='ngs'):
    """Minimal ParamsManager (no __init__) with mocked WFS parameters."""
    pm = ParamsManager.__new__(ParamsManager)
    pm.im_dir = pm.rec_dir = pm.cov_dir = None
    pm.wfs_list = [{'name': f'sh_{wfs_type}{i+1}', 'index': i + 1}
                   for i in range(len(n_valid))]

    def get_wfs_params(wtype, idx, xp_local=np):
        n = n_valid[idx - 1]
        return {'idx_valid_sa': None if n is None else np.arange(n * 2).reshape(n, 2),
                'wfs_nsubaps': 4, 'wfs_rotation': 0.0, 'wfs_fov_arcsec': 2.0,
                'wfs_translation': (0.0, 0.0), 'wfs_magnification': 1.0}

    pm.get_wfs_params = get_wfs_params
    return pm


class TestActiveSlopeRows(unittest.TestCase):

    def setUp(self):
        self.pm = _make_pm()

    def test_blocks_for_each_mask(self):
        cases = {
            (True, False, True): _rows(0, 2),
            (False, True, False): _rows(1),
            (False, False, True): _rows(2),
            (True, True, False): _rows(0, 1),
            (False, True, True): _rows(1, 2),
        }
        for mask, expected in cases.items():
            with self.subTest(mask=mask):
                rows = self.pm._active_slope_rows('ngs', mask, N_TOT)
                np.testing.assert_array_equal(rows, expected)

    def test_none_for_none_and_all_true(self):
        self.assertIsNone(self.pm._active_slope_rows('ngs', None, N_TOT))
        self.assertIsNone(self.pm._active_slope_rows('ngs', (True, True, True), N_TOT))

    def test_wrong_mask_length(self):
        with self.assertRaises(ValueError):
            self.pm._active_slope_rows('ngs', (True, False), N_TOT)

    def test_all_false(self):
        with self.assertRaises(ValueError):
            self.pm._active_slope_rows('ngs', (False, False, False), N_TOT)

    def test_slope_count_mismatch(self):
        with self.assertRaises(ValueError):
            self.pm._active_slope_rows('ngs', (True, False, True), N_TOT + 2)

    def test_wfs_without_valid_subaps_has_no_rows(self):
        pm = _make_pm([1, None, 2])
        rows = pm._active_slope_rows('ngs', (True, True, False), 6)
        np.testing.assert_array_equal(rows, np.arange(2))
        rows = pm._active_slope_rows('ngs', (False, True, True), 6)
        np.testing.assert_array_equal(rows, np.arange(2, 6))


def _synthetic_problem(seed=0):
    rng = np.random.default_rng(seed)
    A = rng.standard_normal((N_TOT, N_MODES))
    B = rng.standard_normal((N_MODES, N_MODES))
    Cinv = B @ B.T / N_MODES + np.eye(N_MODES)          # SPD
    Ninv = np.diag(np.repeat([1.0 / s for s in SIGMA2], N_SLOPES))  # per-WFS noise
    return A, Cinv, Ninv


def _mmse(A, Cinv, Ninv):
    return np.linalg.solve(A.T @ Ninv @ A + Cinv, A.T @ Ninv)


class TestTomographicReconstructorMask(unittest.TestCase):

    def setUp(self):
        self.A, self.Cinv, self.Ninv = _synthetic_problem()
        self.pm = _make_pm()
        self.pm.ngs_recon_params = {'sigma2_in_nm2': 1.0, 'noise_elong_model': False}
        A = self.A.astype(cpu_float_dtype)
        Cinv = self.Cinv.astype(cpu_float_dtype)
        Ninv = self.Ninv.astype(cpu_float_dtype)
        mode_indices = [list(range(N_MODES))]
        self.build_noise = mock.Mock(side_effect=lambda **kw: Ninv.copy())
        patches = [
            mock.patch.object(self.pm, 'compute_interaction_matrices',
                              return_value={}, create=True),
            mock.patch.object(self.pm, 'assemble_interaction_matrices',
                              side_effect=lambda **kw: (A.copy(), N_SLOPES, mode_indices, [0]),
                              create=True),
            mock.patch.object(self.pm, 'compute_covariance_matrices',
                              return_value={'C_atm_blocks': None, 'component_indices': [0]},
                              create=True),
            mock.patch.object(self.pm, 'assemble_covariance_matrix',
                              side_effect=lambda **kw: Cinv.copy(), create=True),
            mock.patch.object(self.pm, '_get_low_modes_cut_if_applicable',
                              return_value=0, create=True),
            mock.patch.object(self.pm, 'build_noise_covariance', self.build_noise,
                              create=True),
        ]
        for p in patches:
            p.start()
            self.addCleanup(p.stop)

    def _rec(self, mask, method='mmse'):
        out = self.pm.compute_tomographic_reconstructor(
            r0=0.15, L0=25.0, wfs_type='ngs', component_type='dm',
            reconstructor_method=method, active_wfs_mask=mask,
            mmse_on_device=False, verbose=False)
        return np.asarray(out['reconstructor'], dtype=np.float64)

    def _assert_close(self, got, expected):
        np.testing.assert_allclose(got, expected, rtol=2e-3,
                                   atol=2e-3 * np.abs(expected).max())

    def test_mmse_subset_matches_direct_formula(self):
        for mask in [(True, False, True), (False, True, False), (True, True, False)]:
            with self.subTest(mask=mask):
                rows = _rows(*[i for i, m in enumerate(mask) if m])
                rec_a = _mmse(self.A[rows], self.Cinv, self.Ninv[np.ix_(rows, rows)])
                expected = np.zeros((N_MODES, N_TOT))
                expected[:, rows] = rec_a
                rec = self._rec(mask)
                self.assertEqual(rec.shape, (N_MODES, N_TOT))
                self._assert_close(rec, expected)
                inactive = np.setdiff1d(np.arange(N_TOT), rows)
                np.testing.assert_array_equal(rec[:, inactive], 0.0)

    def test_all_active_and_none_give_full_mmse(self):
        expected = _mmse(self.A, self.Cinv, self.Ninv)
        self._assert_close(self._rec(None), expected)
        self._assert_close(self._rec((True, True, True)), expected)

    def test_different_masks_give_different_matrices(self):
        full = self._rec((True, True, True))
        recs = {m: self._rec(m) for m in [(True, False, True), (False, True, True),
                                          (True, True, False)]}
        for m, rec in recs.items():
            self.assertGreater(np.abs(rec - full).max(), 1e-2 * np.abs(full).max(), m)
        keys = list(recs)
        for i in range(len(keys)):
            for j in range(i + 1, len(keys)):
                self.assertGreater(np.abs(recs[keys[i]] - recs[keys[j]]).max(),
                                   1e-2 * np.abs(full).max())

    def test_pinv_with_mask(self):
        mask = (True, False, True)
        rows = _rows(0, 2)
        expected = np.zeros((N_MODES, N_TOT))
        expected[:, rows] = np.linalg.pinv(self.A[rows])
        rec = self._rec(mask, method='pinv')
        self._assert_close(rec, expected)
        np.testing.assert_array_equal(rec[:, _rows(1)], 0.0)

    def test_pinv_all_active(self):
        self._assert_close(self._rec(None, 'pinv'), np.linalg.pinv(self.A))

    def test_noise_covariance_built_for_all_wfs(self):
        self._rec((True, False, True))
        self.assertEqual(self.build_noise.call_count, 1)
        self.assertIsNone(self.build_noise.call_args.kwargs['active_wfs_mask'])
        self.assertEqual(self.build_noise.call_args.kwargs['n_slopes_total'], N_TOT)

    def test_pinv_does_not_build_noise(self):
        self._rec((True, False, True), 'pinv')
        self.build_noise.assert_not_called()

    def test_bad_mask_raises(self):
        with self.assertRaises(ValueError):
            self._rec((True, False))
        with self.assertRaises(ValueError):
            self._rec((False, False, False))


class TestMaskWithLowModeCutAndNoise(unittest.TestCase):
    """Low-order mode cut + mask, noise covariance checks with a partial mask."""

    def setUp(self):
        self.A, self.Cinv, self.Ninv = _synthetic_problem(seed=3)
        self.pm = _make_pm()
        self.pm.ngs_recon_params = {'sigma2_in_nm2': 1.0, 'noise_elong_model': False}
        self.n_cut = 0
        self.mode_indices = [list(range(N_MODES))]
        self.noise = self.Ninv                  # what build_noise_covariance returns
        self.real_build = ParamsManager.build_noise_covariance
        self.use_real_build = False
        self.build_noise = mock.Mock(side_effect=self._build)
        A = self.A.astype(cpu_float_dtype)
        Cinv = self.Cinv.astype(cpu_float_dtype)
        patches = [
            mock.patch.object(self.pm, 'compute_interaction_matrices',
                              return_value={}, create=True),
            mock.patch.object(self.pm, 'assemble_interaction_matrices',
                              side_effect=lambda **kw: (A.copy(), N_SLOPES,
                                                        self.mode_indices, [0]),
                              create=True),
            mock.patch.object(self.pm, 'compute_covariance_matrices',
                              return_value={'C_atm_blocks': None, 'component_indices': [0]},
                              create=True),
            mock.patch.object(self.pm, 'assemble_covariance_matrix',
                              side_effect=lambda **kw: Cinv.copy(), create=True),
            mock.patch.object(self.pm, '_get_low_modes_cut_if_applicable',
                              side_effect=lambda **kw: self.n_cut, create=True),
            mock.patch.object(self.pm, 'build_noise_covariance', self.build_noise,
                              create=True),
        ]
        for p in patches:
            p.start()
            self.addCleanup(p.stop)

    def _build(self, **kw):
        if self.use_real_build:
            return self.real_build(self.pm, **kw)
        return np.array(self.noise, dtype=cpu_float_dtype)

    def _call(self, mask, **kw):
        return self.pm.compute_tomographic_reconstructor(
            r0=0.15, L0=25.0, wfs_type='ngs', component_type='dm',
            reconstructor_method='mmse', active_wfs_mask=mask,
            mmse_on_device=False, verbose=False, **kw)

    @staticmethod
    def _expected(A, Cinv, Ninv, rows, keep):
        a = A[np.ix_(rows, keep)]
        n = Ninv[np.ix_(rows, rows)]
        rec_a = np.linalg.solve(a.T @ n @ a + Cinv[np.ix_(keep, keep)], a.T @ n)
        exp = np.zeros((A.shape[1], A.shape[0]))
        exp[np.ix_(keep, rows)] = rec_a
        return exp

    # ---- 1. low-order mode cut + mask ----
    def test_low_mode_cut_with_mask(self):
        # (mode_indices, n_cut, kept columns): the cut uses absolute mode indices
        cases = [([list(range(N_MODES))], 2, [2, 3, 4]),
                 ([[0, 1, 2], [0, 5]], 2, [2, 4])]
        for mode_indices, n_cut, keep in cases:
            for mask in [(True, False, True), (False, True, False), (True, True, False)]:
                with self.subTest(mode_indices=mode_indices, mask=mask):
                    self.mode_indices, self.n_cut = mode_indices, n_cut
                    rows = _rows(*[i for i, m in enumerate(mask) if m])
                    rec = np.asarray(self._call(mask)['reconstructor'], dtype=np.float64)
                    self.assertEqual(rec.shape, (N_MODES, N_TOT))
                    exp = self._expected(self.A, self.Cinv, self.Ninv, rows, np.array(keep))
                    np.testing.assert_allclose(rec, exp, rtol=2e-3,
                                               atol=2e-3 * np.abs(exp).max())
                    cut = np.setdiff1d(np.arange(N_MODES), keep)
                    np.testing.assert_array_equal(rec[cut, :], 0.0)
                    inactive = np.setdiff1d(np.arange(N_TOT), rows)
                    np.testing.assert_array_equal(rec[:, inactive], 0.0)

    def test_low_mode_cut_all_active_unchanged_by_mask_path(self):
        self.n_cut = 2
        keep = np.array([2, 3, 4])
        exp = self._expected(self.A, self.Cinv, self.Ninv, np.arange(N_TOT), keep)
        for mask in (None, (True, True, True)):
            rec = np.asarray(self._call(mask)['reconstructor'], dtype=np.float64)
            np.testing.assert_allclose(rec, exp, rtol=2e-3, atol=2e-3 * np.abs(exp).max())

    def test_low_mode_cut_removing_all_modes_raises(self):
        self.n_cut = 100
        with self.assertRaises(ValueError):
            self._call((True, False, True))

    # ---- 2. noise correlated between active and inactive WFS ----
    def test_correlated_active_inactive_noise_raises(self):
        noise = self.Ninv.copy()
        # WFS 0 (active) <-> WFS 1 (inactive), symmetric
        noise[OFFSETS[0], OFFSETS[1]] = noise[OFFSETS[1], OFFSETS[0]] = 0.1
        self.noise = noise
        with self.assertRaises(ValueError) as cm:
            self._call((True, False, True))
        self.assertIn('correlate', str(cm.exception))

    def test_correlated_noise_given_as_C_noise_raises(self):
        noise = self.Ninv.copy()
        noise[OFFSETS[2], OFFSETS[1]] = noise[OFFSETS[1], OFFSETS[2]] = 0.1
        self.use_real_build = True
        with self.assertRaises(ValueError):
            self._call((True, False, True), C_noise=noise)

    def test_correlation_among_active_wfs_only_is_fine(self):
        # active WFS 0 and 2 correlated, WFS 1 inactive and uncorrelated: exact
        noise = self.Ninv.copy()
        noise[OFFSETS[0], OFFSETS[2]] = noise[OFFSETS[2], OFFSETS[0]] = 0.05
        self.noise = noise
        rows = _rows(0, 2)
        rec = np.asarray(self._call((True, False, True))['reconstructor'], dtype=np.float64)
        exp = self._expected(self.A, self.Cinv, noise, rows, np.arange(N_MODES))
        np.testing.assert_allclose(rec, exp, rtol=2e-3, atol=2e-3 * np.abs(exp).max())

    def test_block_diagonal_noise_with_intra_wfs_correlation_is_fine(self):
        noise = self.Ninv.copy()
        noise[OFFSETS[1], OFFSETS[1] + 1] = noise[OFFSETS[1] + 1, OFFSETS[1]] = 0.05
        self.noise = noise
        rows = _rows(1)
        rec = np.asarray(self._call((False, True, False))['reconstructor'], dtype=np.float64)
        exp = self._expected(self.A, self.Cinv, noise, rows, np.arange(N_MODES))
        np.testing.assert_allclose(rec, exp, rtol=2e-3, atol=2e-3 * np.abs(exp).max())

    def test_correlated_noise_all_active_is_fine(self):
        noise = self.Ninv.copy()
        noise[OFFSETS[0], OFFSETS[1]] = noise[OFFSETS[1], OFFSETS[0]] = 0.1
        self.noise = noise
        rec = np.asarray(self._call((True, True, True))['reconstructor'], dtype=np.float64)
        exp = _mmse(self.A, self.Cinv, noise)
        np.testing.assert_allclose(rec, exp, rtol=2e-3, atol=2e-3 * np.abs(exp).max())

    # ---- 3. noise with the wrong size ----
    def test_noise_sized_for_active_wfs_only_raises_valueerror(self):
        rows = _rows(0, 2)
        self.noise = self.Ninv[np.ix_(rows, rows)]
        with self.assertRaises(ValueError) as cm:
            self._call((True, False, True))
        msg = str(cm.exception)
        self.assertIn('all the WFSs', msg)
        self.assertIn(str(self.noise.shape), msg)

    def test_noise_sized_for_active_wfs_only_as_C_noise_raises_valueerror(self):
        rows = _rows(0, 2)
        self.use_real_build = True
        with self.assertRaises(ValueError):
            self._call((True, False, True), C_noise=self.Ninv[np.ix_(rows, rows)])

    def test_noise_too_large_raises_valueerror(self):
        self.noise = np.eye(N_TOT + 2)
        with self.assertRaises(ValueError):
            self._call((True, False, True))

    # ---- 4. result['C_noise'] is the full inverse noise covariance ----
    def test_result_C_noise_is_full_with_partial_mask(self):
        for mask in [(True, False, True), (False, True, False), (True, True, True), None]:
            with self.subTest(mask=mask):
                out = self._call(mask)
                c = np.asarray(out['C_noise'])
                self.assertEqual(c.shape, (N_TOT, N_TOT))
                np.testing.assert_allclose(c, self.Ninv.astype(cpu_float_dtype))
                self.assertEqual(out['reconstructor'].shape, (N_MODES, N_TOT))

    def test_result_C_noise_equals_builder_output(self):
        self.noise = self.Ninv * 3.0
        out = self._call((True, False, True))
        built = np.array(self.noise, dtype=cpu_float_dtype)
        np.testing.assert_array_equal(np.asarray(out['C_noise']), built)

    def test_result_C_noise_none_for_pinv(self):
        out = self.pm.compute_tomographic_reconstructor(
            r0=0.15, L0=25.0, wfs_type='ngs', component_type='dm',
            reconstructor_method='pinv', active_wfs_mask=(True, False, True),
            mmse_on_device=False, verbose=False)
        self.assertIsNone(out['C_noise'])


class TestPinvLoWithMask(unittest.TestCase):
    """pinv_lo selects the active NGSs itself: the IM must reach it with all the WFSs."""

    def setUp(self):
        from synim.params_utils import compute_pinv_lo_reconstructor
        self.compute_pinv_lo = compute_pinv_lo_reconstructor
        polar = [(55.0, 0.0), (55.0, 120.0), (55.0, 240.0)]
        self.pos = np.array([[r * np.cos(np.deg2rad(t)), r * np.sin(np.deg2rad(t))]
                             for r, t in polar])
        # tilt model: TT uniform, plate-scale mode k -> H_k p (focus, astig0, astig45)
        hess = [np.eye(2), np.diag([1.0, -1.0]), np.array([[0.0, 1.0], [1.0, 0.0]])]
        A = np.zeros((6, 5))
        A[0::2, 0] = 1
        A[1::2, 1] = 1
        for k, H in enumerate(hess):
            A[:, 2 + k] = (self.pos @ H.T).ravel() * 0.01
        self.A = A
        pm = _make_pm(n_valid=[1, 1, 1])
        base = pm.get_wfs_params

        def get_wfs_params(wtype, idx, xp_local=np):
            out = base(wtype, idx, xp_local)
            out['gs_pol_coo'] = list(polar[idx - 1])
            return out

        pm.get_wfs_params = get_wfs_params
        pm.ngs_recon_params = {'reconstructor_method': 'pinv_lo', 'tt_modes': [0, 1],
                               'plate_scale_modes': [2, 3, 4], 'wfs_weights': None}
        self.pm = pm
        A32 = A.astype(cpu_float_dtype)
        patches = [
            mock.patch.object(pm, 'compute_interaction_matrices', return_value={},
                              create=True),
            mock.patch.object(pm, 'assemble_interaction_matrices',
                              side_effect=lambda **kw: (A32.copy(), 2, [[0, 1], [2, 3, 4]],
                                                        [1, 3]), create=True),
            mock.patch.object(pm, 'compute_reference_tilts',
                              side_effect=lambda *a, **kw: A[:, 2:5].copy(), create=True),
        ]
        for p in patches:
            p.start()
            self.addCleanup(p.stop)

    def test_mask_reaches_pinv_lo_with_all_wfs(self):
        for mask in [(True, False, True), (False, True, False), (True, True, True)]:
            with self.subTest(mask=mask):
                out = self.pm.compute_tomographic_reconstructor(
                    r0=0.15, L0=25.0, wfs_type='ngs', component_type='dm',
                    active_wfs_mask=list(mask), verbose=False)
                expected = self.compute_pinv_lo(
                    self.A, self.pos, [0, 1], [2, 3, 4], active_wfs_mask=list(mask),
                    plate_scale_tilts=self.A[:, 2:5])
                self.assertEqual(out['reconstructor'].shape, (5, 6))
                np.testing.assert_allclose(out['reconstructor'], expected, rtol=1e-4,
                                           atol=1e-4 * np.abs(expected).max())


class TestSigma2Helpers(unittest.TestCase):

    def test_parse(self):
        v = _parse_sigma2(3)
        self.assertIsInstance(v, float)
        self.assertEqual(v, 3.0)
        self.assertEqual(_parse_sigma2('2.5'), 2.5)
        for seq in ([1, 2.5], (1, 2.5), np.array([1, 2.5])):
            out = _parse_sigma2(seq)
            self.assertIsInstance(out, list)
            self.assertEqual(out, [1.0, 2.5])
            self.assertTrue(all(isinstance(x, float) for x in out))

    def test_per_wfs(self):
        np.testing.assert_array_equal(_sigma2_per_wfs(2.0, 3, 'ngs'), [2.0, 2.0, 2.0])
        out = _sigma2_per_wfs([1.0, 2.0, 3.0], 3, 'ngs')
        self.assertIsInstance(out, np.ndarray)
        np.testing.assert_array_equal(out, [1.0, 2.0, 3.0])

    def test_per_wfs_wrong_length(self):
        for bad in ([1.0, 2.0], [1.0, 2.0, 3.0, 4.0], []):
            with self.subTest(bad=bad):
                with self.assertRaises(ValueError):
                    _sigma2_per_wfs(bad, 3, 'ngs')

    def test_format(self):
        self.assertEqual(_format_sigma2(1.5), '1.50e+00')
        self.assertEqual(_format_sigma2([1.0, 2.5]), '1.00e+00, 2.50e+00')
        self.assertEqual(_format_sigma2(1.5, '.3f', '-'), '1.500')
        self.assertEqual(_format_sigma2([1.0, 2.5, 3.0], '.3f', '-'), '1.000-2.500-3.000')


def _make_noise_pm(sigma2, n_valid=N_VALID):
    pm = _make_pm(n_valid)
    pm.pup_mask = np.ones((4, 4))
    pm.params = {
        'main': {'pixel_pupil': 8, 'pixel_pitch': 0.1},
    }
    for i in range(len(n_valid)):
        pm.params[f'sh_ngs{i + 1}'] = {'subap_on_diameter': 4, 'subap_npx': 6,
                                       'sensor_pxscale': 0.5}
    pm.ngs_recon_params = {'sigma2_in_nm2': sigma2, 'noise_elong_model': False}
    return pm


def _diag_noise_inv(pm, n_slopes_total=N_TOT):
    with mock.patch.object(
            synim_mod, 'compute_subaperture_illumination',
            side_effect=lambda **kw: np.ones(len(kw['idx_valid_sa']))):
        return pm.build_noise_covariance(wfs_type='ngs', n_slopes_total=n_slopes_total,
                                         use_elongation=False, verbose=False)


class TestDiagonalNoiseSigma2List(unittest.TestCase):

    def test_variance_scales_per_wfs(self):
        s = [1.0, 2.0, 5.0]
        d = np.diag(_diag_noise_inv(_make_noise_pm(s)))
        # precision of WFS i is proportional to 1/s_i: constant inside a block
        prec = [d[OFFSETS[i]:OFFSETS[i + 1]] for i in range(3)]
        for i in range(3):
            np.testing.assert_allclose(prec[i], prec[i][0], rtol=1e-6)
        for i in range(3):
            for j in range(3):
                # variance_j / variance_i = s_j / s_i = precision_i / precision_j
                self.assertAlmostEqual(prec[i][0] / prec[j][0], s[j] / s[i], places=5)

    def test_geometry_of_each_wfs(self):
        # same sigma2 in nm^2: the tilt variance in arcsec^2 scales as 1/d^2
        # (d subaperture side), in slope units as 1/(d^2 (FoV/2)^2).
        # WFS 2: 2x larger subapertures (variance /4); WFS 3: FoV x2 (variance /4)
        pm = _make_noise_pm(1.0)
        pm.params['sh_ngs2']['subap_on_diameter'] = 2
        pm.params['sh_ngs3']['sensor_pxscale'] = 1.0
        d = np.diag(_diag_noise_inv(pm))
        prec = [d[OFFSETS[i]] for i in range(3)]          # 1/variance
        self.assertAlmostEqual(prec[1] / prec[0], 4.0, places=4)
        self.assertAlmostEqual(prec[2] / prec[0], 4.0, places=4)

    def test_single_unnumbered_wfs_key(self):
        # a single WFS with the yml key 'sh_ngs' (no number), as in params_aof.yml
        pm = _make_noise_pm(1.0, n_valid=[N_VALID[0]])
        pm.wfs_list = [{'name': 'sh_ngs', 'index': '1'}]
        pm.params['sh_ngs'] = pm.params.pop('sh_ngs1')
        c = _diag_noise_inv(pm, n_slopes_total=N_SLOPES[0])
        self.assertEqual(c.shape, (N_SLOPES[0], N_SLOPES[0]))

    def test_scalar_equals_repeated_list(self):
        c_scalar = _diag_noise_inv(_make_noise_pm(3.0))
        c_list = _diag_noise_inv(_make_noise_pm([3.0, 3.0, 3.0]))
        np.testing.assert_array_equal(c_scalar, c_list)

    def test_off_diagonal_is_zero(self):
        c = _diag_noise_inv(_make_noise_pm([1.0, 2.0, 5.0]))
        np.testing.assert_array_equal(c, np.diag(np.diag(c)))

    def test_active_subset_uses_the_right_sigma2(self):
        # the active-mask path of the builder (not used by the reconstructor
        # any more) must pick sigma2 of the active WFSs, not the first ones
        pm = _make_noise_pm([1.0, 2.0, 5.0])
        with mock.patch.object(
                synim_mod, 'compute_subaperture_illumination',
                side_effect=lambda **kw: np.ones(len(kw['idx_valid_sa']))):
            c = pm.build_noise_covariance(wfs_type='ngs', n_slopes_total=N_SLOPES[0] + N_SLOPES[2],
                                          active_wfs_mask=(True, False, True),
                                          use_elongation=False, verbose=False)
        d = np.diag(c)
        self.assertAlmostEqual(d[0] / d[-1], 5.0, places=4)

    def test_list_of_wrong_length_raises(self):
        with self.assertRaises(ValueError):
            _diag_noise_inv(_make_noise_pm([1.0, 2.0]))

    def test_variance_vector_shorter_than_slopes_raises(self):
        # more slopes in the IM than slopes of the WFSs: fill_diagonal would
        # have repeated the shorter vector
        with self.assertRaises(ValueError):
            _diag_noise_inv(_make_noise_pm([1.0, 2.0, 5.0]), n_slopes_total=N_TOT + 2)


if __name__ == '__main__':
    unittest.main()
