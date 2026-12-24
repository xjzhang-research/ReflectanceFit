"""Integration checks for streaming, saved results, cursor, and export."""
from pathlib import Path
from types import SimpleNamespace
import tempfile
import time
import unittest
from unittest.mock import patch
import numpy as np
import pandas as pd
import app
from tests import test_time_series
from thickness_evolution import history


class EvolutionChecks(unittest.TestCase):
    def test_series_gui(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        base=Path(tmp.name)
        _,cfg=test_time_series.TimeSeriesChecks().setup_data(base)
        cfg['time_series']['time_columns'].update(t0=3.5,bad=7.25,t2=55)
        cfg['roughness']=dict(mode='ema',fit=False,value_nm=2)
        cfg['layers'][0]['bounds_nm']=[136.99,137.01]
        cfg['layers'].append(dict(material='oxide',fit=False,thickness_nm=1))
        root=app.tk.Tk()
        root.withdraw()
        gui=app.FitApp(root)
        self.addCleanup(gui.close)
        errors=[]
        root.report_callback_exception=lambda t,e,tb:errors.append(e)
        gui.base=base
        gui.display(cfg)
        ev=gui.evolution
        def pump():
            start=time.monotonic()
            while gui.task:
                root.update()
                if errors:
                    raise errors[0]
                self.assertLess(time.monotonic()-start,45)
                time.sleep(.01)
            if errors:
                raise errors[0]
            self.assertEqual(len(ev.rows),3,gui.log.get('1.0','end')[-900:])
        # One Tk update may consume all frames and the completion event.
        # Check each streaming callback while the worker is still registered.
        progress=[]
        append=ev.append
        def receive(record):
            self.assertIsNotNone(gui.task)
            append(record)
            progress.append(len(ev.rows))
        with patch.object(ev,'append',side_effect=receive):
            gui.run()
            pump()
        self.assertEqual(progress,[1,2,3])
        self.assertEqual(gui.tabs.index('current'),4)
        self.assertEqual(len(ev.axes),3)
        np.testing.assert_array_equal(ev.times,[3.5,7.25,55])
        self.assertTrue(np.isnan(ev.lines['d_1_oxide_nm'][0].get_ydata()[1]))
        self.assertTrue(ev.rows[2]['Boundary_Hit'])
        self.assertEqual(ev.rows[0]['EMA_Roughness_nm'],2)
        self.assertEqual(len(ev.failed[0].get_xdata()),1)
        self.assertEqual(ev.rows[0]['d_2_oxide_nm'],1)
        ev.visible['d_2_oxide_nm'].set(False)
        ev.reference.set('134')
        ev.limits={'Time (s)':(0,60)}
        ev.rebuild()
        self.assertNotIn('d_2_oxide_nm',ev.lines)
        self.assertEqual(ev.fig.axes[-1].get_xlim(),(0,60))
        for ext in ['png','pdf','csv']:
            path=base/('evolution.'+ext)
            with patch.object(app.filedialog,'asksaveasfilename',return_value=str(path)):
                (gui.csv_export if ext=='csv' else gui.figure_export)()
            self.assertGreater(path.stat().st_size,100)
        table=pd.read_csv(path)
        self.assertTrue(pd.isna(table.Thickness_nm[1]))
        self.assertAlmostEqual(table.Objective_Value[2],table.RMSE[2]**2)
        self.assertEqual(table.d_2_oxide_nm[2],1)
        event=SimpleNamespace(xdata=55,button=1,inaxes=ev.fig.axes[0])
        ev.click(event)
        self.assertIn('55.0 s',gui.frame.get())
        self.assertIn('RMSE',ev.info.get())
        self.assertEqual(gui.tabs.index('current'),0)
        self.assertEqual(len(gui.plots[0][0].axes),2)
        self.assertIsNone(gui.task)
        old=gui.output
        files=list(old.rglob('fit_result.json'))
        gui.start('history',old)
        pump()
        self.assertEqual(files,list(old.rglob('fit_result.json')))
        self.assertEqual(ev.rows,history(old)[1])

