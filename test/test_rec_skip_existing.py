"""
compute_tomographic_reconstructor: file-name helper and skip_existing.

Checked (mocked pipeline, no optics; small synthetic matrices):
  - ParamsManager._reconstructor_filename reproduces the names of the old inline
    code (real MORFEO names, every suffix, suffix order), also against a literal
    copy of the old STEP 5 logic;
  - skip_existing=True with save=True and an existing file returns at once
    ('skipped' True, matrices None) without computing anything; the file is
    untouched;
  - first call computes and saves; skip_existing=False (default) overwrites;
    save=False never skips; a different mask/method has another name, no skip;
  - save=True, skip_existing=True, output_dir None raises ValueError.
"""
import os
import tempfile
import unittest
from unittest import mock

import numpy as np

import synim  # noqa: F401  (initialized by test/__init__.py)
from synim import cpu_float_dtype
from synim.params_manager import ParamsManager, _format_sigma2

N_SLOPES = [2, 8, 4]
N_TOT = sum(N_SLOPES)
N_MODES = 5
CONFIG = 'params_morfeo_standard.yml'


def _make_pm(recon_params, zenith=''):
    pm = ParamsManager.__new__(ParamsManager)
    pm.params_file = f'/some/dir/{CONFIG}'
    pm._get_recon_params = lambda wfs_type: recon_params
    pm._zenith_suffix = lambda wfs_type: zenith
    return pm


def _old_filename(pm, r0, L0, wfs_type, component_type, slope_method,
                  reconstructor_method, noise_variance, C_noise, active_wfs_mask,
                  recon_params):
    """Literal copy of the STEP 5 block of HEAD (before the refactor)."""
    C_noise_from_input = C_noise is not None
    config_name = (os.path.basename(pm.params_file).split('.')[0]
                   if isinstance(pm.params_file, str) else "config")
    zenith_suffix = pm._zenith_suffix(wfs_type)
    slope_suffix = f"_{slope_method}" if slope_method != 'derivatives' else ""
    method_suffix = {'mmse': "", 'pinv': "_pinv", 'pinv_lo': "_pinvlo"}[reconstructor_method]
    if reconstructor_method == 'pinv_lo':
        wfs_weights = recon_params.get('wfs_weights')
        if wfs_weights is not None:
            method_suffix += "_w" + "-".join(f"{w:.3g}" for w in wfs_weights)
    rec_filename = (f"rec_{config_name}_{wfs_type}_{component_type}_"
                    f"r0{r0:.3f}_L0{L0:.1f}{zenith_suffix}{slope_suffix}{method_suffix}")
    if reconstructor_method == 'mmse':
        if C_noise_from_input:
            rec_filename += "_Cnoise"
        else:
            if noise_variance is None:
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
    if active_wfs_mask is not None:
        rec_filename += "_v" + "".join(["1" if m else "0" for m in active_wfs_mask])
    return rec_filename + ".fits"


class TestReconstructorFilename(unittest.TestCase):

    def _name(self, recon_params, wfs_type='ngs', zenith='', component='dm',
              slope='derivatives', method='mmse', **kw):
        pm = _make_pm(recon_params, zenith)
        new = pm._reconstructor_filename(0.156, 25.0, wfs_type, component, slope,
                                         method, **kw)
        old = _old_filename(pm, 0.156, 25.0, wfs_type, component, slope, method,
                            kw.get('noise_variance'), kw.get('C_noise'),
                            kw.get('active_wfs_mask'), recon_params)
        self.assertEqual(new, old)
        return new

    def test_real_lgs_mmse(self):
        p = {'sigma2_in_nm2': 1400, 'noise_elong_model': False}
        self.assertEqual(
            self._name(p, 'lgs', '_za30.0deg', 'layer'),
            'rec_params_morfeo_standard_lgs_layer_r00.156_L025.0_za30.0deg_var1400.000nm2.fits')

    def test_real_ngs_mmse(self):
        p = {'sigma2_in_nm2': 1e4, 'noise_elong_model': False}
        self.assertEqual(self._name(p),
                         'rec_params_morfeo_standard_ngs_dm_r00.156_L025.0_var10000.000nm2.fits')

    def test_pinv_lo_without_and_with_weights(self):
        base = 'rec_params_morfeo_standard_ngs_dm_r00.156_L025.0_pinvlo'
        self.assertEqual(self._name({'wfs_weights': None, 'noise_elong_model': False},
                                    method='pinv_lo'), base + '.fits')
        self.assertEqual(self._name({'wfs_weights': [1.0, 1.0, 0.1],
                                     'noise_elong_model': False}, method='pinv_lo'),
                         base + '_w1-1-0.1.fits')

    def test_pinv(self):
        self.assertEqual(self._name({'noise_elong_model': False}, method='pinv'),
                         'rec_params_morfeo_standard_ngs_dm_r00.156_L025.0_pinv.fits')

    def test_pinv_ignores_noise_arguments(self):
        p = {'sigma2_in_nm2': 1e4, 'noise_elong_model': True, 'naThicknessInM': 1e4}
        self.assertEqual(self._name(p, method='pinv', noise_variance=0.5,
                                    C_noise=np.eye(2)),
                         'rec_params_morfeo_standard_ngs_dm_r00.156_L025.0_pinv.fits')

    def test_cnoise(self):
        p = {'sigma2_in_nm2': 1e4, 'noise_elong_model': False}
        self.assertEqual(self._name(p, C_noise=np.eye(3)),
                         'rec_params_morfeo_standard_ngs_dm_r00.156_L025.0_Cnoise.fits')

    def test_noise_variance_in_slope_units(self):
        p = {'sigma2_in_nm2': 1e4, 'noise_elong_model': False}
        self.assertTrue(self._name(p, noise_variance=0.5).endswith('_L025.0_var0.500uSl2.fits'))

    def test_sigma2_list(self):
        p = {'sigma2_in_nm2': [1e4, 2e4], 'noise_elong_model': False}
        self.assertTrue(self._name(p).endswith('_var10000.000-20000.000nm2.fits'))

    def test_elongation(self):
        p = {'sigma2_in_nm2': 1e4, 'noise_elong_model': True,
             'naThicknessInM': 10000, 'tGparameter': 0.5}
        self.assertTrue(self._name(p).endswith('_var10000.000nm2_el_Na10.0km_tg0.50.fits'))

    def test_elongation_without_na_and_tg(self):
        p = {'sigma2_in_nm2': 1e4, 'noise_elong_model': True,
             'naThicknessInM': 0, 'tGparameter': None}
        self.assertTrue(self._name(p).endswith('_var10000.000nm2_el.fits'))

    def test_slope_method_before_method_suffix(self):
        p = {'sigma2_in_nm2': 1e4, 'noise_elong_model': False}
        self.assertEqual(self._name(p, slope='telsum'),
                         'rec_params_morfeo_standard_ngs_dm_r00.156_L025.0_telsum_var10000.000nm2.fits')
        self.assertEqual(self._name(p, slope='telsum', method='pinv'),
                         'rec_params_morfeo_standard_ngs_dm_r00.156_L025.0_telsum_pinv.fits')

    def test_mask_suffix_at_the_end(self):
        p = {'sigma2_in_nm2': 1e4, 'noise_elong_model': True,
             'naThicknessInM': 10000, 'tGparameter': 0.5}
        self.assertTrue(self._name(p, active_wfs_mask=[True, False, True])
                        .endswith('_tg0.50_v101.fits'))
        self.assertTrue(self._name({'noise_elong_model': False}, method='pinv',
                                   active_wfs_mask=[False, True, True])
                        .endswith('_pinv_v011.fits'))

    def test_all_options_order(self):
        p = {'sigma2_in_nm2': [1e4, 2e4], 'noise_elong_model': True,
             'naThicknessInM': 10000, 'tGparameter': 0.5}
        self.assertEqual(
            self._name(p, 'lgs', '_za30.0deg', 'layer', slope='telsum',
                       active_wfs_mask=[True, False, True]),
            'rec_params_morfeo_standard_lgs_layer_r00.156_L025.0_za30.0deg_telsum'
            '_var10000.000-20000.000nm2_el_Na10.0km_tg0.50_v101.fits')

    def test_non_string_params_file(self):
        pm = _make_pm({'noise_elong_model': False})
        pm.params_file = None
        self.assertTrue(pm._reconstructor_filename(
            0.15, 25.0, 'ngs', 'dm', 'derivatives', 'pinv').startswith('rec_config_ngs_dm_'))


class TestSkipExisting(unittest.TestCase):

    def setUp(self):
        rng = np.random.default_rng(0)
        A = rng.standard_normal((N_TOT, N_MODES)).astype(cpu_float_dtype)
        B = rng.standard_normal((N_MODES, N_MODES))
        Cinv = (B @ B.T / N_MODES + np.eye(N_MODES)).astype(cpu_float_dtype)
        Ninv = np.eye(N_TOT, dtype=cpu_float_dtype)
        mode_indices = [list(range(N_MODES))]

        self.pm = ParamsManager.__new__(ParamsManager)
        self.pm.params_file = f'/some/dir/{CONFIG}'
        self.pm.im_dir = self.pm.rec_dir = self.pm.cov_dir = None
        self.pm.verbose = False
        self.pm.wfs_list = [{'name': f'sh_ngs{i+1}', 'index': i + 1} for i in range(3)]
        n_valid = [n // 2 for n in N_SLOPES]
        self.pm.get_wfs_params = lambda wtype, idx, xp_local=np: {
            'idx_valid_sa': np.arange(n_valid[idx - 1] * 2).reshape(n_valid[idx - 1], 2),
            'wfs_nsubaps': 4, 'wfs_rotation': 0.0,
            'wfs_translation': (0.0, 0.0), 'wfs_magnification': 1.0}
        self.pm.ngs_recon_params = {'sigma2_in_nm2': 1.0, 'noise_elong_model': False}
        self.compute_im = mock.Mock(return_value={})
        self.assemble_im = mock.Mock(
            side_effect=lambda **kw: (A.copy(), N_SLOPES, mode_indices, [0]))
        patches = [
            mock.patch.object(self.pm, 'compute_interaction_matrices', self.compute_im,
                              create=True),
            mock.patch.object(self.pm, 'assemble_interaction_matrices', self.assemble_im,
                              create=True),
            mock.patch.object(self.pm, 'compute_covariance_matrices',
                              return_value={'C_atm_blocks': None, 'component_indices': [0]},
                              create=True),
            mock.patch.object(self.pm, 'assemble_covariance_matrix',
                              side_effect=lambda **kw: Cinv.copy(), create=True),
            mock.patch.object(self.pm, '_get_low_modes_cut_if_applicable',
                              return_value=0, create=True),
            mock.patch.object(self.pm, 'build_noise_covariance',
                              side_effect=lambda **kw: Ninv.copy(), create=True),
        ]
        for p in patches:
            p.start()
            self.addCleanup(p.stop)
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = tmp.name

    def _rec(self, method='mmse', mask=None, **kw):
        kw.setdefault('output_dir', self.dir)
        kw.setdefault('save', True)
        return self.pm.compute_tomographic_reconstructor(
            r0=0.15, L0=25.0, wfs_type='ngs', component_type='dm',
            reconstructor_method=method, active_wfs_mask=mask,
            mmse_on_device=False, verbose=False, **kw)

    def _reset_mocks(self):
        self.compute_im.reset_mock()
        self.assemble_im.reset_mock()

    def _files(self):
        return sorted(os.listdir(self.dir))

    def _check_skip(self, method):
        out1 = self._rec(method, skip_existing=True)
        self.assertFalse(out1['skipped'])
        self.assertIsNotNone(out1['reconstructor'])
        self.assertTrue(os.path.isfile(out1['rec_path']))
        self.assertEqual(self._files(), [out1['rec_filename']])
        with open(out1['rec_path'], 'rb') as f:
            content = f.read()
        mtime = os.stat(out1['rec_path']).st_mtime_ns
        self._reset_mocks()

        out2 = self._rec(method, skip_existing=True)
        self.assertTrue(out2['skipped'])
        self.assertIsNone(out2['reconstructor'])
        for key in ('im_full', 'C_atm_full', 'C_noise', 'mode_indices',
                    'component_indices', 'n_slopes_per_wfs'):
            self.assertIsNone(out2[key], key)
        self.assertEqual(out2['rec_filename'], out1['rec_filename'])
        self.assertEqual(out2['rec_path'], out1['rec_path'])
        self.assertEqual(out2['reconstructor_method'], method)
        self.compute_im.assert_not_called()
        self.assemble_im.assert_not_called()
        self.assertEqual(os.stat(out1['rec_path']).st_mtime_ns, mtime)
        with open(out1['rec_path'], 'rb') as f:
            self.assertEqual(f.read(), content)

    def test_skip_mmse(self):
        self._check_skip('mmse')

    def test_skip_pinv(self):
        self._check_skip('pinv')

    def test_default_recomputes_and_overwrites(self):
        for method in ('mmse', 'pinv'):
            with self.subTest(method=method):
                out1 = self._rec(method)
                self.assertFalse(out1['skipped'])
                with open(out1['rec_path'], 'wb') as f:
                    f.write(b'stale')
                self._reset_mocks()
                out2 = self._rec(method)  # skip_existing=False by default
                self.assertFalse(out2['skipped'])
                self.assertIsNotNone(out2['reconstructor'])
                self.assemble_im.assert_called_once()
                self.assertNotEqual(os.path.getsize(out2['rec_path']), len(b'stale'))

    def test_overwrite_wins_over_skip_existing(self):
        out1 = self._rec('mmse')
        with open(out1['rec_path'], 'wb') as f:
            f.write(b'stale')
        self._reset_mocks()
        out2 = self._rec('mmse', skip_existing=True, overwrite=True)
        self.assertFalse(out2['skipped'])
        self.assertIsNotNone(out2['reconstructor'])
        self.assemble_im.assert_called_once()
        self.assertNotEqual(os.path.getsize(out2['rec_path']), len(b'stale'))

    def test_save_false_never_skips(self):
        out1 = self._rec('mmse')
        self._reset_mocks()
        out2 = self._rec('mmse', save=False, skip_existing=True)
        self.assertFalse(out2['skipped'])
        self.assertIsNotNone(out2['reconstructor'])
        self.assemble_im.assert_called_once()
        self.assertEqual(self._files(), [out1['rec_filename']])

    def test_save_false_without_output_dir_is_fine(self):
        out = self._rec('pinv', save=False, skip_existing=True, output_dir=None)
        self.assertFalse(out['skipped'])

    def test_different_mask_or_method_is_not_skipped(self):
        out_full = self._rec('mmse', skip_existing=True)
        names = {out_full['rec_filename']}
        for method, mask in [('mmse', (True, False, True)), ('pinv', None),
                             ('pinv', (True, False, True))]:
            with self.subTest(method=method, mask=mask):
                self._reset_mocks()
                out = self._rec(method, mask, skip_existing=True)
                self.assertFalse(out['skipped'])
                self.assertNotIn(out['rec_filename'], names)
                names.add(out['rec_filename'])
                self.assemble_im.assert_called_once()
        self.assertEqual(self._files(), sorted(names))
        # and now each of them is skipped
        self._reset_mocks()
        self.assertTrue(self._rec('mmse', (True, False, True), skip_existing=True)['skipped'])
        self.assemble_im.assert_not_called()

    def test_output_dir_none_raises(self):
        with self.assertRaises(ValueError):
            self._rec('mmse', skip_existing=True, output_dir=None)
        self.compute_im.assert_not_called()

    def test_skipped_key_false_when_not_requested(self):
        self.assertFalse(self._rec('pinv', save=False)['skipped'])


if __name__ == '__main__':
    unittest.main()
