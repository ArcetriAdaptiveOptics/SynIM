"""
Guard against reconstruction components with modes but no Cn2 weight in
ParamsManager.assemble_covariance_matrix, and the RuntimeWarning of invert_spd
when it falls back to the pseudo-inverse.

Why: the Cn2 weight of a component is the Cn2 of the turbulence layers nearer
to it than to any other component. A coarse atmo profile on a finer set of
reconstruction layers (MORFEO calibration: 3 turbulence layers, 9 layers)
leaves most components with weight 0, i.e. a null covariance block. Its
inverse was silently the pseudo-inverse 0, an infinite prior variance and a
broken reconstructor. Components with no selected modes may have weight 0
(e.g. no modes on one DM): that must keep working.

Expected values are computed by hand (see the comments in each test).
"""
import unittest
import warnings

import numpy as np

import synim
from synim.params_manager import ParamsManager
from synim.params_utils import invert_spd

CONVERSION = (500 / 2 / np.pi) ** 2
LAYER_HEIGHTS = [0, 600, 2000, 4500, 6500, 10000, 13500, 17500, 22000]


def _graded_spd(n, seed):
    """SPD matrix with variances spread over 4 decades, like a modal covariance."""
    rng = np.random.default_rng(seed)
    b = rng.standard_normal((n, n))
    c = b @ b.T / n + np.eye(n)
    d = np.logspace(0, -2, n)
    return c * d[:, None] * d[None, :]


def _bare_pm(params):
    pm = ParamsManager.__new__(ParamsManager)
    pm.verbose = False
    pm.params = params
    return pm


def _layer_params(zenith, atmo_heights, cn2):
    params = {'main': {'zenithAngleInDeg': zenith},
              'atmo': {'heights': atmo_heights, 'Cn2': cn2}}
    for i, h in enumerate(LAYER_HEIGHTS, start=1):
        params[f'layer{i}'] = {'height': h}
    return params


class TestZeroCn2WeightRaises(unittest.TestCase):

    def setUp(self):
        # MORFEO-like: 3 turbulence layers at zenith 30 deg (airmass 1.1547)
        # -> 0, 7505, 20207 m. Nearest of the 9 layers: 0 -> layer1,
        # 7505 -> layer5 (6500; |1005| < |2495| from 10000), 20207 -> layer9
        # (22000; |1793| < |2707| from 17500). Hence weights
        # [0.795, 0, 0, 0, 0.112, 0, 0, 0, 0.093]: layers 2,3,4,6,7,8 are null.
        self.pm = _bare_pm(_layer_params(30, [0, 6500, 17500], [0.795, 0.112, 0.093]))
        self.blocks = [_graded_spd(4, s) for s in range(9)]
        self.modes = [[0, 1, 2]] * 9
        self.indices = list(range(1, 10))

    def _assemble(self, **kwargs):
        return self.pm.assemble_covariance_matrix(
            self.blocks, self.indices, mode_indices=self.modes, **kwargs)

    def test_raises_naming_null_components(self):
        with self.assertRaises(ValueError) as ctx:
            self._assemble(return_inverse=True)
        msg = str(ctx.exception)
        # the names are in the first sentence, before the lists of heights
        head = msg.split('\n')[0]
        for name in ['layer2', 'layer3', 'layer4', 'layer6', 'layer7', 'layer8']:
            self.assertIn(name, head)
        for name in ['layer1', 'layer5', 'layer9']:
            self.assertNotIn(name, head)
        # the diagnostics list the airmass-scaled turbulence heights
        self.assertIn('7505', msg)
        self.assertIn('20207', msg)

    def test_raises_also_without_inverse(self):
        with self.assertRaises(ValueError):
            self._assemble(return_inverse=False)


class TestZeroCn2WeightAllowed(unittest.TestCase):

    def test_turbulence_near_every_layer(self):
        # zenith 0, one turbulence layer on each of the 9 layers: weights are
        # Cn2 / sum(Cn2) = [9, 8, ..., 1] / 45, all > 0
        cn2 = [9, 8, 7, 6, 5, 4, 3, 2, 1]
        pm = _bare_pm(_layer_params(0, LAYER_HEIGHTS, cn2))
        weights = np.array(cn2) / 45.0
        blocks = [_graded_spd(4, 10 + s) for s in range(9)]
        modes = [[0, 1, 2]] * 9
        inv = pm.assemble_covariance_matrix(blocks, list(range(1, 10)),
                                            mode_indices=modes, return_inverse=True)
        self.assertEqual(inv.shape, (27, 27))
        expected = np.zeros((27, 27))
        for i, (b, w) in enumerate(zip(blocks, weights)):
            sl = slice(3 * i, 3 * i + 3)
            expected[sl, sl] = np.linalg.inv(b[:3, :3] * w * CONVERSION)
        np.testing.assert_allclose(np.asarray(inv, dtype=np.float64), expected, rtol=1e-6,
                                   atol=1e-6 * np.abs(expected).max())

    def test_zero_modes_on_zero_weight_component(self):
        # DMs at 600, 6500, 17500 m, zenith 0, turbulence at 0 and 17500 m:
        # 0 -> dm1 (600), 17500 -> dm3, so weights [0.8, 0, 0.2]. dm2 has no
        # modes selected, hence no error.
        params = {'main': {'zenithAngleInDeg': 0},
                  'atmo': {'heights': [0, 17500], 'Cn2': [0.8, 0.2]}}
        for i, h in enumerate([600, 6500, 17500], start=1):
            params[f'dm{i}'] = {'height': h}
        pm = _bare_pm(params)
        blocks = [_graded_spd(4, 20), _graded_spd(4, 21), _graded_spd(4, 22)]
        modes = [[0, 1], [], [0, 1, 2]]
        weights = [0.8, 0.2]
        for return_inverse in (True, False):
            res = pm.assemble_covariance_matrix(blocks, [1, 2, 3], mode_indices=modes,
                                                component_type='dm',
                                                return_inverse=return_inverse)
            self.assertEqual(res.shape, (5, 5))
            expected = np.zeros((5, 5))
            for b, m, w, o in [(blocks[0], [0, 1], weights[0], 0),
                               (blocks[2], [0, 1, 2], weights[1], 2)]:
                sub = b[np.ix_(m, m)] * w * CONVERSION
                if return_inverse:
                    sub = np.linalg.inv(sub)
                expected[o:o + len(m), o:o + len(m)] = sub
            np.testing.assert_allclose(np.asarray(res, dtype=np.float64), expected,
                                       rtol=1e-6, atol=1e-6 * np.abs(expected).max())


class TestInvertSpdWarning(unittest.TestCase):

    def test_rank_deficient_warns_and_returns_pinv(self):
        xp = synim.xp
        b = np.random.default_rng(3).standard_normal((30, 10))
        a = b @ b.T  # rank 10: not positive definite
        with self.assertWarns(RuntimeWarning):
            inv = synim.cpuArray(invert_spd(xp.asarray(a), xp=xp))
        expected = np.linalg.pinv(a)
        np.testing.assert_allclose(inv, expected, rtol=1e-6,
                                   atol=1e-6 * np.abs(expected).max())

    def test_null_matrix_warns(self):
        # the failure mode of a zero-weight block
        with self.assertWarns(RuntimeWarning):
            inv = invert_spd(np.zeros((3, 3)), xp=synim.xp)
        np.testing.assert_array_equal(synim.cpuArray(inv), np.zeros((3, 3)))

    def test_spd_does_not_warn(self):
        a = _graded_spd(20, 2)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            invert_spd(a, xp=synim.xp)
        self.assertEqual([w for w in caught if issubclass(w.category, RuntimeWarning)], [])


if __name__ == '__main__':
    unittest.main()
