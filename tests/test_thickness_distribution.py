"""Regression tests for lateral thickness averaging. No experiment files needed."""
import contextlib
from copy import deepcopy
import io
import json
from pathlib import Path
import tempfile
import tkinter as tk
import unittest

import numpy as np
import pandas as pd
from scipy.integrate import quad_vec

from app import FitApp
from fit_diagnostics import Snapshot, parameters
from main import fit, prepare_model
from optics import reflectance
from thickness_distribution import SIGMA, average
from thickness_evolution import history
from time_series import fit_series


class SpreadChecks(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.base = Path(temp.name)
        self.w = np.linspace(410, 790, 81)
        self.sub = 3.8 + .02j
        self.cfg = c = json.loads((Path(__file__).resolve().parents[1]/'config_single.json').read_text('utf-8-sig'))
        c.update(angle_deg=30, materials={'Si':dict(type='constant', n=3.8, k=.02),
            'film':dict(type='constant', n=1.45), 'oxide':dict(type='constant', n=1.51)},
            layers=[dict(material='film', thickness_nm=450, bounds_nm=[0,1600],fit=True),
                    dict(material='oxide',thickness_nm=180,fit=False,bounds_nm=[0,500])],
            thickness_distribution=dict(enabled=True,mode='gaussian',sigma_nm=20,
                                        fit=True,bounds_nm=[0,80]),
            roughness=dict(mode='none'),scale=dict(fit=False,value=1),
            optimizer=dict(global_search=False,random_starts=0),
            output_directory=str(self.base/'results'),save_plot=False)
        self.dist=c['thickness_distribution']
        self.b=np.linspace(500,1100,len(self.w))
        ref=reflectance(self.w,[],self.sub,30)
        self.y=self.b*self.direct(980,35)/ref
        pd.DataFrame({'Wavelength':self.w,'bare_si':self.b,'sample':self.y,'dark':0.,
                      't1':self.y,'bad':-self.y,'t2':self.y}).to_csv(self.base/'s.csv',index=False)
        for kind in ('sample','baseline'):
            c['data'][kind].update(path=str(self.base/'s.csv'),exposure_ms=1)

    def direct(self, centre, sigma, pol='unpolarized'):
        def f(z):
            d=max(0.,centre+sigma*z)
            r=reflectance(self.w,[(1.45,d),(1.51,180)],self.sub,30,pol)
            return np.r_[r,1.]*np.exp(-z*z/2)
        y,_=quad_vec(f,max(-9,-centre/sigma),9,epsabs=1e-11)
        return y[:-1]/y[-1]

    def test_direct_integral_and_truncation(self):
        for mu,sigma,pol in [(980,35,'s'),(980,55,'p'),(0,40,'unpolarized'),(20,50,'s')]:
            pred=average(self.w,[(1.45,mu),(1.51,180)],self.sub,30,pol,sigma)
            np.testing.assert_allclose(pred,self.direct(mu,sigma,pol),atol=1e-9,rtol=1e-8)

    def test_fixed_zero_disabled_and_cache(self):
        self.cfg['optimizer']['cache_thickness_profile']=True
        self.dist.update(fit=False,sigma_nm=0)
        def model():
            return prepare_model(self.cfg,self.w,self.base,self.b)
        zero,names,*_=model()
        self.assertEqual(names,['d_1_film_nm'])
        self.dist.update(sigma_nm=35)
        fixed=model()[0]
        self.assertNotEqual(zero.profile_cache_key,fixed.profile_cache_key)
        np.testing.assert_allclose(fixed([980]),self.y)
        self.dist.update(enabled=False,fit=True)
        np.testing.assert_array_equal(zero([450]),model()[0]([450]))
        del self.cfg['thickness_distribution']
        np.testing.assert_array_equal(zero([450]),model()[0]([450]))

    def test_validation(self):
        self.dist['sigma_nm']=-1
        with self.assertRaises(ValueError):
            prepare_model(self.cfg,self.w,self.base,self.b)
        self.dist.update(sigma_nm=15)
        self.cfg['roughness']['mode']='gaussian'
        with self.assertRaisesRegex(ValueError,'Surface Roughness'):
            prepare_model(self.cfg,self.w,self.base,self.b)

    def test_fit_scan_comparison(self):
        with contextlib.redirect_stdout(io.StringIO()):
            report,path=fit(self.cfg,self.base,False)
        s=Snapshot(path,self.base)
        np.testing.assert_allclose(s.p,[980,35],rtol=0,atol=1e-5)
        self.assertEqual(s.names,['d_1_film_nm',SIGMA])
        self.assertAlmostEqual(report['thickness_distribution']['sigma_nm'],35,places=5)
        self.assertIn(SIGMA,[row[0] for row in parameters(self.cfg,report)])
        for profile in (True,False):
            df=s.scan(0,[975,s.p[0]],profile,lambda *_:None)
            self.assertAlmostEqual(df.RMSE[1],report['rmse_intensity'],places=6)
            self.assertAlmostEqual(df[SIGMA][1],35,places=5)
        curves,rows,_=s.comparison(0,False,[980.])
        np.testing.assert_allclose(curves['R_980.0'],self.direct(980,35),atol=1e-8)
        self.assertAlmostEqual(rows[SIGMA][0],35,places=5)

    def test_fixed_and_free_series(self):
        self.cfg['data']['mode']='ratio'
        self.cfg['time_series']=dict(format='wide',path=str(self.base/'s.csv'),
            wavelength_column='Wavelength',time_columns={'t1':1,'bad':2,'t2':3},warm_start=True)
        self.cfg['layers'][0].update(thickness_nm=980,fit=False)
        for free in [True,False]:
            self.dist.update(fit=free,sigma_nm=20 if free else 35)
            with contextlib.redirect_stdout(io.StringIO()):
                summary,path=fit_series(self.cfg,self.base,False)
            _,rows=history(path)
            self.assertTrue(np.isnan(summary[SIGMA][1]))
            self.assertIsNone(rows[1][SIGMA])
            for i in [0,2]:
                self.assertAlmostEqual(rows[i][SIGMA],35,places=4)

    def test_ui_toggle_save_load(self):
        root=tk.Tk()
        root.withdraw()
        gui=FitApp(root)
        self.addCleanup(gui.close)
        gui.display(deepcopy(self.cfg))
        editor=gui.editor
        root.update()
        self.assertTrue(editor.distribution_on.get())
        self.assertIn('spread',editor.stack.caption.cget('text'))
        editor.surface_on.set(True)
        self.assertFalse(editor.distribution_on.get())
        editor.distribution_on.set(True)
        self.assertFalse(editor.surface_on.get())
        editor.sigma.set('32')
        editor.sigma_fit.set(False)
        cfg=gui.config()
        gui.display(cfg)
        self.assertEqual(gui.config(),cfg)
        self.assertEqual(cfg['thickness_distribution']['sigma_nm'],32)
        self.assertFalse(cfg['thickness_distribution']['fit'])
        self.assertEqual(cfg['roughness']['mode'],'none')
        gui.evolution.reset(cfg)
        gui.evolution.rebuild()
        self.assertIn(SIGMA,gui.evolution.lines)
        root.update_idletasks()
