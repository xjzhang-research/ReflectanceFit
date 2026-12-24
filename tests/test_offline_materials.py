"""Offline checks using public constants and generated spectra only."""
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

from materials import PRESETS, load_material, stack_indices
from main import prepare_model, solve
from optics import reflectance


class OfflineMaterials(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        self.w = np.linspace(400, 800, 201)

    def nk(self, name):
        return load_material(self.w, PRESETS[name], self.base)

    def test_tables_and_limits(self):
        with patch('socket.socket.connect', side_effect=AssertionError('network')):
            for name in PRESETS:
                nk = self.nk(name)
                self.assertTrue(np.all(np.isfinite(nk) & (nk.real > 0) & (nk.imag >= 0)))
            np.testing.assert_array_equal(self.nk('Si'), self.nk('BareSi'))
            self.assertAlmostEqual(self.nk('BareSi')[50], 4.294 + .044165j)
            self.assertAlmostEqual(self.nk('SiO')[50], 1.999 + .02915j)
            self.assertAlmostEqual(self.nk('H2O')[50], 1.335 + 1e-9j)
            self.assertAlmostEqual(self.nk('SiN')[50].real, 2.06, delta=.02)
            self.assertAlmostEqual(self.nk('SiO2')[50].real, 1.4623, places=4)
            with self.assertRaisesRegex(ValueError, 'Offline'):
                load_material(self.w, dict(type='ri_database', dataset='main/X/nk/missing.yml'), self.base)
            for name in PRESETS:
                with self.assertRaises(ValueError):
                    load_material([100], PRESETS[name], self.base)
            self.assertFalse(list(self.base.iterdir()))

    def test_poly_estimate(self):
        for fraction, name in [(0, 'aSi'), (1, 'Si')]:
            spec = dict(PRESETS['PolySi_EMA'], crystalline_fraction=fraction)
            np.testing.assert_allclose(load_material(self.w, spec, self.base), self.nk(name), atol=1e-12)
        with self.assertRaises(ValueError):
            load_material(self.w, dict(spec, crystalline_fraction=1.2), self.base)

    def test_inactive_materials(self):
        cfg = dict(substrate='SiO2', layers=[], materials=PRESETS)
        self.assertEqual(set(stack_indices(cfg, np.array([2000.]), self.base)), {'SiO2'})

    def test_synthetic_single_layers(self):
        for name in ('SiO2', 'SiO', 'SiN', 'H2O', 'PolySi_EMA', 'aSi'):
            with self.subTest(name=name):
                cfg = dict(materials=PRESETS, substrate='BareSi', angle_deg=30,
                           layers=[dict(material=name, thickness_nm=55, bounds_nm=[40, 80])],
                           data=dict(mode='absolute_reflectance'),
                           optimizer=dict(global_search=False, random_starts=0, profile_step_nm=2))
                y = reflectance(self.w, [(self.nk(name), 60.5)], self.nk('Si'), 30)
                result, _, _ = solve(cfg, *prepare_model(cfg, self.w, self.base), y)
                self.assertTrue(result.success)
                self.assertAlmostEqual(result.x[0], 60.5, places=4)
