"""Temporal constraints: optical I/O, sparse MAP, irregular samples, GUI round trip."""
from contextlib import redirect_stdout
from io import StringIO
from itertools import product
from pathlib import Path
from types import SimpleNamespace
import json
import tempfile
import unittest

import numpy as np
import pandas as pd

from temporal_settings import configure
from temporal_solver import joint, sequential, path_indices, penalties
from time_series import fit_series
from thickness_evolution import history
from tests import test_time_series


def frame(values):
    a=np.array(values,float)
    return SimpleNamespace(model=lambda x:x,y=a,pool=a[None,:],loss=np.zeros(1))


class SolverTests(unittest.TestCase):
    def test_irregular_dynamic_program(self):
        rng=np.random.default_rng(31)
        t=np.array([0.,1.,1.6,5.,7.25])
        pools=[rng.normal(size=(n,5)) for n in [2,3,2,4,3]]
        costs=[rng.random(len(a)) for a in pools]
        rules=[dict(relation='linear',rate='auto',q=0.4,initial=0.6,initial_sd=0.1),
               dict(relation='smooth',q=2),dict(relation='random_walk',q=0.5),
               dict(relation='linear',q=0.3,rate=-2.),dict(relation='linear',q=0.6,rate='auto')]
        idx=np.arange(25).reshape(5,5)
        P,b,_=penalties(t,rules,idx,{0:25,4:26},27)
        def score(path):
            a=np.stack([pool[j] for pool,j in zip(pools,path)])
            v=(a[0]-a[-1])/(t[-1]-t[0])
            z=P@np.r_[a.ravel(),v[0],v[4]]+b
            return z@z+sum(c[i] for c,i in zip(costs,path))
        self.assertEqual(tuple(path_indices(t,pools,costs,rules)),
                         min(product(*(range(len(a)) for a in pools)),key=score))

    def test_sparse_trajectory_and_shared(self):
        t=np.array([0.,1.,3.5,7.])
        data=[frame([100-3*h,1+0.01*i,2.5,5*h]) for i,h in enumerate(t)]
        rules=[dict(relation='linear',rate='auto',q=0.5),dict(relation='shared'),
               dict(relation='random_walk',q=1.),dict(relation='smooth',q=2.)]
        x,p,v,info=joint(t,data,rules,1.,np.zeros(4),np.full(4,150.))
        np.testing.assert_allclose(x[:,1],1.015)
        self.assertAlmostEqual(v[0],3.,places=5)
        self.assertLess(sum(p),1e-6)
        self.assertEqual(info['unknowns'],14)
        y,_,rates,_=sequential(t,data,rules,1.,np.zeros(4),np.full(4,150.))
        np.testing.assert_allclose(y[:,1],1.)
        self.assertAlmostEqual(rates[0],3.,places=5)

    def test_initial_prior_and_strength(self):
        t=np.array([0.,1.,2.])
        data=[frame([a]) for a in [10,20,10]]
        for fn in (joint,sequential):
            def fit(q):
                return fn(t,data,[dict(relation='random_walk',q=q,initial=9.,initial_sd=0.1)],
                          1.,np.zeros(1),np.full(1,30.))[0]
            self.assertLess(fit(.1)[1,0],fit(100)[1,0])
            self.assertLess(fit(100)[0,0],9.1)

    def test_windows_and_shared(self):
        t=np.linspace(0,9,10)
        rules=[dict(relation='linear',rate='auto',q=1),dict(relation='shared'),dict(relation='smooth',q=1)]
        data=[frame([100-2*h,1+h*.01,3+.1*h]) for h in t]
        for d in data:
            d.pool=d.pool+0.3
        x,_,v,info=joint(t,data,rules,1.,np.zeros(3),np.full(3,150.),window=4)
        self.assertTrue(info['approximate'])
        np.testing.assert_allclose(x[:,1],1.045,atol=1.e-4)
        self.assertAlmostEqual(v[0],2.,places=2)

    def test_single_frame_and_shared(self):
        for t in [np.array([0.]),np.array([1.,3.])]:
            x,*_=joint(t,[frame([5.]) for _ in t],[dict(relation='shared')],1.,np.zeros(1),np.ones(1)*10)
            np.testing.assert_allclose(x,5.)

    def test_long_candidate_sequence(self):
        t=np.cumsum(np.resize([.1,.3,1.],1200))
        pools=[np.array([[300-.2*h],[420+(-1)**i*30]]) for i,h in enumerate(t)]
        path=path_indices(t,pools,[np.array([1.,0.]) for _ in t],[dict(relation='linear',q=1.)])
        self.assertEqual(path,[0]*len(t))
        # Exercise sparse optimization too, using a cheap linear sensor.
        data=[frame([300-.2*h]) for h in t]
        x,_,rates,info=joint(t,data,[dict(relation='linear',q=1.)],1.,np.zeros(1),np.array([500.]))
        self.assertAlmostEqual(rates[0],.2,places=6)
        self.assertEqual(info['unknowns'],1201)


class IntegrationTests(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base=Path(tmp.name)
        _,self.cfg=test_time_series.TimeSeriesChecks().setup_data(self.base)
        self.cfg['time_series']['temporal']=dict(mode='joint',noise=.01,axis='cycle',
                parameters={'d_1_oxide_nm':dict(relation='linear',q=1.,rate='auto')})

    def test_raw_series_gap_and_history(self):
        from fit_diagnostics import Snapshot
        for mode in ('joint','sequential'):
            self.cfg['time_series']['temporal']['mode']=mode
            with redirect_stdout(StringIO()):
                rows,out=fit_series(self.cfg,self.base,False)
            self.assertEqual(rows.status.tolist(),['success','failed','success'])
            np.testing.assert_allclose(rows.d_1_oxide_nm.iloc[[0,2]],[137,133],atol=1e-4)
            report=json.loads((out/'series_result.json').read_text())
            self.assertAlmostEqual(report['temporal']['rates']['d_1_oxide_nm'],2.,places=4)
            self.assertTrue(np.isnan(rows.d_1_oxide_nm.iloc[1]))
            _,records=history(out)
            self.assertEqual(records[0]['Axis_unit'],'cycle')
            Snapshot(records[0]['result_directory'],self.base)

    def test_all_fixed(self):
        self.cfg['time_series']['temporal']['parameters']['d_1_oxide_nm']=dict(relation='fixed')
        with redirect_stdout(StringIO()):
            rows,out=fit_series(self.cfg,self.base,False)
        self.assertEqual(rows.d_1_oxide_nm.iloc[2],137.)

    def test_axes_and_gaps(self):
        from time_series import header_seconds
        spec={'temporal':{'axis':'min'},'time_multiplier_to_seconds':1/60}
        self.assertEqual(header_seconds('120 s',spec),2.)
        self.assertEqual(header_seconds(120,spec),2.)
        spec['temporal']['axis']='cycle'
        with self.assertRaises(ValueError):
            header_seconds('120 s',spec)

    def test_bad_priors(self):
        rule=self.cfg['time_series']['temporal']['parameters']['d_1_oxide_nm']
        for value in (0,-1,'nan',None):
            rule['q']=value
            with self.assertRaises(ValueError):
                configure(self.cfg)

    def test_dialog(self):
        import tkinter as tk
        from temporal_ui import TemporalDialog
        root=tk.Tk()
        root.withdraw()
        self.addCleanup(root.destroy)
        before=json.dumps(self.cfg)
        result=[]
        win=TemporalDialog(root,self.cfg,result.append)
        root.update()
        v,w=win.rows['d_1_oxide_nm']
        self.assertEqual(win.mode.get(),'Joint MAP')
        self.assertEqual(win.axis.get(),'Cycles')
        v[0].set('Random walk')
        self.assertTrue(w[2].instate(['disabled']))
        v[1].set('0')
        win.apply()
        self.assertIn('positive',win.error.cget('text'))
        v[1].set('3.5')
        v[4].set('1.2')
        win.mode.set('Sequential MAP')
        win.apply()
        self.assertEqual(before,json.dumps(self.cfg))
        self.assertEqual(result[0]['time_series']['temporal']['parameters']['d_1_oxide_nm']['q'],3.5)


    def test_app_worker_and_history(self):
        import app,time
        from temporal_ui import open_dialog
        root=app.tk.Tk()
        root.withdraw()
        gui=app.FitApp(root)
        self.addCleanup(gui.close)
        errors=[]
        root.report_callback_exception=lambda t,e,tb: errors.append(e)
        gui.base=self.base
        gui.display(self.cfg)
        dlg=open_dialog(gui.editor)
        root.update()
        dlg.apply()
        self.assertEqual(gui.config()['time_series']['temporal']['mode'],'joint')
        def wait():
            start=time.monotonic()
            while gui.task:
                root.update()
                if errors:
                    raise errors[0]
                self.assertLess(time.monotonic()-start,60)
                time.sleep(.02)
            if errors:
                raise errors[0]
            self.assertEqual(len(gui.evolution.rows),3,gui.log.get('1.0','end')[-1200:])
            self.assertIn('cycle',gui.frame.get())
            self.assertEqual(gui.evolution.fig.axes[-1].get_xlabel(),'Cycle')
        gui.run()
        wait()
        self.assertAlmostEqual(gui.evolution.rows[0]['rate_d_1_oxide_nm'],2.,places=3)
        gui.start('history',gui.output)
        wait()
        gui.inspect_point(2,gui.evolution.rows[2])
        self.assertAlmostEqual(gui.values['d_1_oxide_nm'],133.,places=3)
