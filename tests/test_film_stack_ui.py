"""Desktop regression checks with synthetic optical constants only."""
from pathlib import Path
import tempfile
import time
import tkinter as tk
import unittest
from unittest.mock import patch

import numpy as np

from app import FitApp
from film_stack_ui import MaterialDialog
from main import prepare_model, solve
from optics import reflectance
from materials import load_material


class StackTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.root = tk.Tk()
        cls.root.withdraw()
        cls.app = FitApp(cls.root)
        cls.errors = []
        cls.root.report_callback_exception = lambda _, exc, tb: cls.errors.append(exc)
        cls.addClassCleanup(cls.app.close)

    def setUp(self):
        self.errors.clear()
        self.app.load_path((Path(__file__).resolve().parents[1]/'config_single.json'))
        self.s = self.app.editor.stack
        self.s.library['Si'] = dict(type='constant', n=3.85, k=.02)
        self.root.update()

    def tearDown(self):
        self.root.update()
        self.assertFalse(self.errors)

    def texts(self):
        self.root.update()
        canvas = self.s.preview
        return [canvas.itemcget(j,'text') for j in sorted(canvas.find_all(), key=lambda i: canvas.coords(i)[1::-1]) if canvas.type(j)=='text']

    def test_coating_stack_save_and_fit(self):
        s = self.s
        dialog = MaterialDialog(s)
        dialog.name.set('Coating')
        dialog.inputs['n'].set('1.55')
        dialog.apply()
        self.assertIn('Coating',s.material_box['values'])
        s.add_menu.invoke('Coating')
        self.assertEqual(self.texts()[2:6],['1   Coating','10 nm  ·  Fixed','2   SiO2','400 nm  ·  Fit'])
        s.current.bulk.fit.set(True)
        s.current.bulk.values[2].set('50')
        s.select(1)
        s.current.bulk.fit.set(False)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'stack.json'
            with patch('app.filedialog.asksaveasfilename',return_value=str(path)):
                self.app.save()
            cfg = self.app.config()
            self.app.load_path(path)
            self.assertEqual(cfg,self.app.config())
        self.assertEqual(self.app.layer['values'],('1 · Coating','2 · SiO2'))
        w = np.linspace(420,780,141)
        cfg['data']['mode']='absolute_reflectance'
        model, names, initial, lo, hi = prepare_model(cfg,w,Path('.'))
        self.assertEqual(names,['d_1_Coating_nm'])
        oxide = load_material(w,cfg['materials']['SiO2'],Path('.'))
        y = reflectance(w,[(1.55,17.2),(oxide,400)],3.85+.02j,cfg['angle_deg'])
        result,_,_ = solve(cfg,model,names,initial,lo,hi,y)
        self.assertAlmostEqual(result.x[0],17.2,places=5)

    def test_file_plot_and_rename(self):
        s = self.s
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'synthetic.csv'
            path.write_text('wavelength_nm,n,k\n400,3,0.2\n800,2.5,0.1\n')
            d = MaterialDialog(s)
            d.name.set('TestFilm')
            d.kind.set('CSV / Excel')
            d.fields()
            d.inputs['path'].set(str(path))
            d.plot()
            limit = time.monotonic()+5
            while not d.figure.axes and time.monotonic()<limit:
                self.root.update()
                time.sleep(.02)
            self.assertEqual(len(d.figure.axes),2)
            np.testing.assert_allclose(d.figure.axes[1].lines[0].get_ydata()[[0,-1]],[.2,.1])
            d.apply()
            s.material_box.set('TestFilm')
            self.assertIn('1   TestFilm',self.texts())
            self.assertEqual(self.app.config()['layers'][0]['material'],'TestFilm')
            s.cfg['baseline_layers']=[dict(material='TestFilm',thickness_nm=1)]
            s.set_material('TestFilm','Poly',s.library['TestFilm'])
            self.assertEqual(s.current.name.get(),'Poly')
            self.assertEqual(s.cfg['baseline_layers'][0]['material'],'Poly')
            with self.assertRaises(ValueError):
                s.remove_material('Poly')
            s.current.name.set('SiO2')
            s.cfg['baseline_layers']=[]
            s.remove_material('Poly')
            self.assertNotIn('Poly',s.library)

    def test_order_ema_and_surface(self):
        s = self.s
        s.add('Si')
        s.current.bulk.values[0].set('9.75')
        s.down.invoke()
        self.assertIn('9.75 nm  ·  Fixed',self.texts())
        s.current.enabled.set(True)
        s.current.ema.values[0].set('2')
        self.assertIn('EMA  1 / 2',self.texts())
        self.assertEqual(self.app.config()['layers'][1]['interface_ema']['value_nm'],2)
        with patch('film_stack_ui.messagebox.askyesno',return_value=False):
            s.move(-1)
        self.assertEqual(s.selected,1)
        with patch('film_stack_ui.messagebox.askyesno',return_value=True):
            s.move(-1)
        self.assertFalse(any('interface_ema' in l for l in self.app.config()['layers']))
        s.surface[0].set(True)
        s.surface[2].set('2')
        self.assertIn('Surface EMA',self.texts())
        s.surface[1].set('gaussian')
        self.assertIn('Gaussian σ',self.texts())
        s.delete()
        s.delete()
        self.assertEqual(len(self.app.config()['layers']),1)

    def test_offline_choices(self):
        s = self.s
        for name in ('BareSi','SiO','SiO2','SiN','PolySi_EMA','H2O','aSi'):
            self.assertIn(name, s.material_box['values'])
        s.material_box.set('PolySi_EMA')
        d = MaterialDialog(s, 'PolySi_EMA')
        d.inputs['crystalline_fraction'].set('0.75')
        d.apply()
        s.substrate.set('BareSi')
        cfg = self.app.config()
        self.assertEqual(cfg['materials']['PolySi_EMA']['crystalline_fraction'], .75)
        self.assertEqual(cfg['materials']['Si']['type'], 'constant')
        self.assertNotIn('H2O', cfg['materials'])
        self.app.display(cfg)
        self.root.update()
        self.assertEqual(self.app.editor.stack.current.name.get(), 'PolySi_EMA')
        self.assertEqual(cfg, self.app.config())

    def test_series_and_reference(self):
        self.app.load_path((Path(__file__).resolve().parents[1]/'config_series.json'))
        s = self.app.editor.stack
        s.follow.set(False)
        s.update_reference()
        s.substrate.set('SiO2')
        s.add('Si')
        self.root.update()
        cfg = self.app.config()
        self.assertEqual(cfg['baseline_substrate'],'Si')
        self.assertEqual(cfg['substrate'],'SiO2')
        self.assertTrue(cfg['time_series'])
        self.app.display(cfg)
        self.assertEqual(cfg,self.app.config())


if __name__=='__main__':
    unittest.main()
