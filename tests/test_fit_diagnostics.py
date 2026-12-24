"""Synthetic input only. python -m unittest -v test_fit_diagnostics"""
import contextlib
import io
import json
from pathlib import Path
import tempfile
import time
import unittest
from unittest.mock import patch
import numpy as np
import pandas as pd
from main import fit, observations, prepare_model
from optics import reflectance, bruggeman, build_films
from fit_diagnostics import Snapshot

ROOT=Path(__file__).resolve().parents[1]


class Cases(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base=Path(tmp.name)
        self.cfg=c=json.loads((ROOT/'config_single.json').read_text(encoding='utf-8-sig'))
        c.update(materials={'Si':dict(type='constant',n=3.85,k=.02),
                            'SiO2':dict(type='constant',n=1.46)},
                 output_directory=str(self.base/'out'),save_plot=False)
        self.w=w=np.linspace(390,810,85)
        self.b=b=np.linspace(300,500,len(w))
        b[3]=0
        self.r0=reflectance(w,[],3.85+.02j,30)
        self.r=reflectance(w,[(1.46,350.3)],3.85+.02j,30)
        path=self.base/'input.csv'
        pd.DataFrame(dict(Wavelength=w,bare_si=b*3+7,dark=7,sample=2*b*self.r/self.r0+7)).to_csv(path,index=False)
        c['data']['baseline'].update(path=str(path),exposure_ms=3)
        c['data']['sample'].update(path=str(path),exposure_ms=2)
        c['layers'][0].update(thickness_nm=370,bounds_nm=[320,440])

    def snapshot(self):
        with contextlib.redirect_stdout(io.StringIO()):
            report,out=fit(self.cfg,self.base,False)
        return Snapshot(out,self.base)

    def test_fixed(self):
        s=self.snapshot()
        self.assertAlmostEqual(s.p[0],350.3,places=7)
        with patch('fit_diagnostics.solve',side_effect=AssertionError):
            for profile in [False,True]:
                df=s.scan(0,s.p,profile,lambda msg:None)
                self.assertEqual(df.RMSE[0],s.report['rmse_intensity'])
            curves,rows,_=s.comparison(.1,False,[200.,s.p[0]])
            self.assertEqual(rows.Objective_MSE[1],s.report['objective_mse'])
            np.testing.assert_allclose(curves['R_200.0'],reflectance(s.w,[(1.46,200)],3.85+.02j,30))
            self.assertEqual(curves.R_exp.isna().sum(),1)
            self.assertTrue(np.isnan(curves.R_exp.iloc[1]))
            np.testing.assert_allclose(curves.R_exp[curves.valid],self.r[2:-2][curves.valid],atol=1e-12)
            self.assertEqual(len(s.comparison(.1,True)[0]),85)

    def test_calibrated(self):
        self.cfg['data']['mode']='reflectance'
        with self.assertRaisesRegex(ValueError,'Confirm'):
            observations(self.cfg,self.base)
        self.cfg['data']['reference_confirmed']=True
        s=self.snapshot()
        self.assertEqual(len(s.w),80)
        np.testing.assert_allclose(s.y,np.delete(self.r[2:-2],1))
        self.assertAlmostEqual(s.p[0],350.3,places=7)

    def test_rough_profile(self):
        r=self.cfg['roughness']
        r.update(mode='ema',value_nm=3)
        self.assertEqual(self.snapshot().names,['d_1_SiO2_nm'])
        r.update(fit=True,bounds_nm=[1,6])
        s=self.snapshot()
        self.assertTrue(1<=s.p[1]<=6)
        with patch('fit_diagnostics.solve',side_effect=AssertionError):
            a=s.scan(0,[348.],False,lambda msg:None)
        b=s.scan(0,[348.],True,lambda msg:None)
        self.assertLess(b.RMSE[0],a.RMSE[0])
        self.assertTrue(1<=b.roughness_nm[0]<=6)
        self.assertNotEqual(b.roughness_nm[0],a.roughness_nm[0])
        self.cfg['layers'][0]['fit']=False
        self.assertEqual(self.snapshot().names,['roughness_nm'])
        r['fit']=False
        self.assertEqual(self.snapshot().names,[])

    def test_interface(self):
        c=self.cfg
        c['layers'].append(dict(material='Si',thickness_nm=10,fit=False,
                                 interface_ema=dict(enabled=True,value_nm=3,fit=True,bounds_nm=[0,5])))
        model,names,x,*_=prepare_model(c,self.w,self.base,self.b)
        self.assertEqual(names[-1],'interface_2_nm')
        ref=reflectance(self.w,[(1.46,370),(bruggeman(3.85+.02j,1.46,.5),3),(3.85+.02j,10)],3.85+.02j,30)
        np.testing.assert_allclose(model(x,components=True)[0],ref)

    def test_no_dark(self):
        p=self.base/'input.csv'
        pd.read_csv(p).drop(columns=['dark']).to_csv(p,index=False)
        for role in ['sample','baseline']:
            self.cfg['data'][role].pop('dark_column')
        self.assertTrue(self.snapshot().report['optimizer_converged'])

    def test_legacy(self):
        from generate_demo import single
        with contextlib.redirect_stdout(io.StringIO()):
            single(self.base)
        p=self.base/'config_demo.json'
        cfg=json.loads(p.read_text(encoding='utf-8-sig'))
        cfg.update(output_directory=str(self.base),save_plot=False)
        for mode,expected,loss in [('ema',137.00040142435273,0.00031222678496062),
                                   ('none',138.30265524612642,0.0004308102693915404)]:
            cfg['roughness']['mode']=mode
            with contextlib.redirect_stdout(io.StringIO()):
                report,_=fit(cfg,p.parent,False)
            self.assertAlmostEqual(report['parameters']['d_1_SiO2_nm'],expected,places=6)
            self.assertAlmostEqual(report['rmse_ratio'],loss,places=10)

    def test_gui(self):
        import app
        r=app.tk.Tk()
        r.withdraw()
        a=app.FitApp(r)
        self.addCleanup(a.close)
        errors=[]
        r.report_callback_exception=lambda t,e,tb:errors.append(e)
        series=a.config()
        series['time_series'].update(dark_time_range_s=[0,1],apply_dark_to_baseline=True)
        a.display(series)
        def widgets(parent):
            for child in parent.winfo_children():
                yield child
                yield from widgets(child)
        for widget in widgets(a.editor.panel):
            if isinstance(widget,app.ttk.Combobox) and widget.get()=='Time interval':
                widget.set('None / corrected')
        updated=a.config()
        self.assertNotIn('dark_time_range_s',updated['time_series'])
        for item in [updated['time_series'],updated['data']['sample'],updated['data']['baseline']]:
            self.assertNotIn('dark_column',item)
        a.display(self.cfg)
        a.ref.set('200')
        a.ds.set('200, 350, 500')
        saved=a.config()
        a.display(saved)
        self.assertEqual(saved,a.config())
        def pump(timeout=40,cancel=False):
            start=time.monotonic()
            ticks=[]
            timer=None
            def tick():
                nonlocal timer
                ticks.append(time.monotonic())
                if a.task:
                    timer=r.after(25,tick)
            tick()
            while a.task:
                r.update()
                if errors:
                    raise errors[0]
                if cancel and (time.monotonic()-start>3 or 'Scan 1/' in a.status.get()):
                    a.stop()
                self.assertLess(time.monotonic()-start,timeout)
                time.sleep(.01)
            if timer:
                r.after_cancel(timer)
            self.assertGreater(len(ticks),3)
            if errors:
                raise errors[0]
        a.run()
        pump()
        self.assertIn(1,a.files,a.log.get('1.0','end')[-800:])
        a.grid[2].set('0.002')
        a.start('scan')
        pump(cancel=True)
        self.assertNotIn(2,a.files)
        a.grid[2].set('25')
        a.start('scan')
        pump()
        a.start('compare')
        pump()
        self.assertEqual(set(a.files),{0,1,2,3},a.log.get('1.0','end')[-800:])
        self.assertEqual(len(a.metrics.get_children()),3)
        self.assertTrue(all(fig.axes for fig,_,_ in a.plots[:4]))
        self.assertFalse(a.evolution.rows)  # a single fit has no time axis
        self.cfg['optimizer'].update(global_search=True,global_iterations=10000,random_starts=10000)
        a.display(self.cfg)
        a.run()
        r.after(3000,a.stop)
        pump()
        self.assertIsNone(a.folder)

