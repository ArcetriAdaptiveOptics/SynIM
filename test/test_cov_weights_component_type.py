"""
Cn2 weights of the covariance blocks follow the component type.

Bug: compute_tomographic_reconstructor(component_type='dm') did not pass
component_type to assemble_covariance_matrix, which defaulted to 'layer', so the
Cn2 weights of the DM-based MMSE reconstructor were computed from the heights of
params['layer1'], params['layer2'], ... instead of params['dm1'], params['dm2'], ...

Tests: (1) assemble_covariance_matrix(return_inverse=True) with the real weight
computation gives the hand-computed weights for 'dm' and for 'layer';
(2) compute_tomographic_reconstructor forwards component_type to it.
"""
import unittest
from unittest import mock

import numpy as np

from synim import cpu_float_dtype
from synim.params_manager import ParamsManager

CONVERSION = (500 / 2 / np.pi) ** 2

# Turbulence layers [m] and Cn2; each one goes to the NEAREST component.
# DMs at [0, 3000, 15000]: 12000 and 20000 both go to the DM at 15000.
DM_WEIGHTS = [0.5, 0.2, 0.3]
# Layers at [0, 8000, 20000]: 0 and 3000 both go to the layer at 0.
LAYER_WEIGHTS = [0.7, 0.2, 0.1]


def _params():
    return {
        'main': {'zenithAngleInDeg': 0},
        'atmo': {'heights': [0, 3000, 12000, 20000], 'Cn2': [0.5, 0.2, 0.2, 0.1]},
        'dm1': {'height': 0}, 'dm2': {'height': 3000}, 'dm3': {'height': 15000},
        'layer1': {'height': 0}, 'layer2': {'height': 8000}, 'layer3': {'height': 20000},
    }


def _graded_spd(n, seed):
    """SPD matrix with variances spread over 4 decades, like a modal covariance."""
    rng = np.random.default_rng(seed)
    b = rng.standard_normal((n, n))
    c = b @ b.T / n + np.eye(n)
    d = np.logspace(0, -2, n)
    return c * d[:, None] * d[None, :]


class TestCovarianceWeights(unittest.TestCase):

    def _check(self, component_type, weights):
        pm = ParamsManager.__new__(ParamsManager)
        pm.verbose = False
        pm.params = _params()
        blocks = [_graded_spd(10, 1), _graded_spd(8, 2), _graded_spd(6, 3)]
        modes = [list(range(1, 10)), list(range(8)), list(range(2, 6))]
        inv = pm.assemble_covariance_matrix(
            blocks, [1, 2, 3], mode_indices=modes, component_type=component_type,
            return_inverse=True)
        n = sum(len(m) for m in modes)
        expected = np.zeros((n, n))
        o = 0
        for block, m, w in zip(blocks, modes, weights):
            k = len(m)
            expected[o:o + k, o:o + k] = np.linalg.inv(block[np.ix_(m, m)] * w * CONVERSION)
            o += k
        np.testing.assert_allclose(np.asarray(inv, dtype=np.float64), expected, rtol=1e-6,
                                   atol=1e-6 * np.abs(expected).max())

    def test_dm_weights(self):
        self._check('dm', DM_WEIGHTS)

    def test_layer_weights(self):
        self._check('layer', LAYER_WEIGHTS)


class TestTomographicReconstructorForwardsComponentType(unittest.TestCase):

    def _called_with(self, component_type):
        n_slopes, n_modes = 30, 10
        rng = np.random.default_rng(5)
        im = rng.standard_normal((n_slopes, n_modes)).astype(cpu_float_dtype)
        b = rng.standard_normal((n_modes, n_modes))
        c_atm_inv = (b @ b.T / n_modes + np.eye(n_modes)).astype(cpu_float_dtype)
        c_noise_inv = np.eye(n_slopes, dtype=cpu_float_dtype)
        pm = ParamsManager.__new__(ParamsManager)
        pm.verbose = False
        pm.im_dir = pm.rec_dir = pm.cov_dir = None
        pm.lgs_recon_params = {'noise_elong_model': True}
        mocks = {
            'compute_interaction_matrices': mock.Mock(return_value={}),
            'assemble_interaction_matrices': mock.Mock(
                return_value=(im, [n_slopes], [list(range(n_modes))], [1])),
            'compute_covariance_matrices': mock.Mock(
                return_value={'C_atm_blocks': None, 'component_indices': None}),
            'assemble_covariance_matrix': mock.Mock(return_value=c_atm_inv),
            'build_noise_covariance': mock.Mock(return_value=c_noise_inv),
            '_get_low_modes_cut_if_applicable': mock.Mock(return_value=0),
        }
        for name, m in mocks.items():
            setattr(pm, name, m)
        pm.compute_tomographic_reconstructor(r0=0.15, L0=25.0, wfs_type='lgs',
                                             component_type=component_type,
                                             mmse_on_device=False)
        # .get: on the unfixed code the kwarg is missing and the test must fail
        # on the assertion, not with a KeyError
        return mocks['assemble_covariance_matrix'].call_args.kwargs.get('component_type')

    def test_dm(self):
        self.assertEqual(self._called_with('dm'), 'dm')

    def test_layer(self):
        self.assertEqual(self._called_with('layer'), 'layer')


if __name__ == '__main__':
    unittest.main()
