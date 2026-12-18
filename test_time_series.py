import contextlib
from io import StringIO
import json
from pathlib import Path
import tempfile
import unittest
import numpy as np
import pandas as pd
from numpy.testing import assert_allclose
from optics import reflectance
from time_series import series_frames,fit_series
from app import absolute_config


class TimeSeriesChecks(unittest.TestCase):
    def setup_data(self,base):
        w=np.linspace(400,800,41)
        r0=reflectance(w,[],3.85+0.02j)
        frame=pd.DataFrame({'wavelength_nm':w,'bare_si':10000*r0,'t0':10000*reflectance(w,[(1.46,137)],3.85+0.02j),'bad':-np.ones(len(w)),'t2':10000*reflectance(w,[(1.46,133)],3.85+0.02j)})
        frame.to_csv(base/'spectra.csv',index=False)
        cfg={'data':{'baseline':{'path':'spectra.csv','intensity_column':'bare_si'},'sample':{'path':'unused.csv'}},'materials':{'Si':{'type':'constant','n':3.85,'k':0.02},'oxide':{'type':'constant','n':1.46}},'substrate':'Si','layers':[{'material':'oxide','thickness_nm':137,'bounds_nm':[100,180]}],'roughness':{'mode':'none'},'optimizer':{'global_search':False,'random_starts':0},'time_series':{'path':'spectra.csv','format':'wide','time_columns':{'t2':2,'bad':1,'t0':0}}}
        return frame,cfg

    def test_batch_recovery_and_failed_frame_gap(self):
        with tempfile.TemporaryDirectory() as td:
            base=Path(td);_,cfg=self.setup_data(base)
            with contextlib.redirect_stdout(StringIO()):summary,out=fit_series(cfg,base,show=False)
            assert_allclose(summary.time_s,[0,1,2])
            self.assertEqual(summary.status.tolist(),['success','failed','success'])
            assert_allclose(summary.loc[[0,2],'d_1_oxide_nm'],[137,133],atol=1e-5)
            self.assertTrue(np.isnan(summary.loc[1,'d_1_oxide_nm']))
            self.assertTrue((out/'fit.png').is_file())
            self.assertEqual(len(pd.read_excel(out/'thickness_vs_time.xlsx')),3)

    def test_long_manifest_and_absolute_paths(self):
        with tempfile.TemporaryDirectory() as td:
            base=Path(td);df,cfg=self.setup_data(base)
            pd.concat([df.assign(time_s=t,intensity=df[col]) for t,col in [(2,'t2'),(0,'t0')]]).to_csv(base/'long.csv',index=False)
            cfg['time_series']={'path':'long.csv','format':'long'}
            frames=series_frames(cfg,base)
            self.assertEqual([f[0] for f in frames],[0,2])
            self.assertEqual(len(frames[0][1]),41)
            pd.DataFrame({'time_s':[2,0],'path':['spectra.csv','spectra.csv']}).to_csv(base/'manifest.csv',index=False)
            cfg['time_series']={'path':'manifest.csv','format':'manifest'}
            frames=series_frames(cfg,base)
            self.assertEqual(Path(frames[0][2]['path']),base/'spectra.csv')
            saved=absolute_config(cfg,base)
            self.assertEqual(Path(saved['time_series']['path']),base/'manifest.csv')
            self.assertEqual(cfg['time_series']['path'],'manifest.csv')

    def test_numeric_excel_headers_and_compact_frames(self):
        with tempfile.TemporaryDirectory() as td:
            base=Path(td)
            pd.DataFrame({'Wavelength':[400,500,600],'bare_si':[10]*3,'dark':[0]*3,0.5:[2]*3,1.0:[3]*3}).to_excel(base/'numeric.xlsx',index=False)
            cfg={'data':{'sample':{}},'time_series':{'path':'numeric.xlsx','format':'wide','wavelength_column':'Wavelength','dark_column':'dark','auto_numeric_time_columns':True}}
            frames=series_frames(cfg,base)
            assert_allclose([f[0] for f in frames],[0.5,1])
            self.assertEqual(frames[0][1].shape,(3,3))
            cfg['time_series'].update(auto_numeric_time_columns=False,time_columns={'0.5':0.5,'1.0':1})
            self.assertEqual(len(series_frames(cfg,base)),2)

    def test_30deg_etch_with_measured_dark(self):
        with tempfile.TemporaryDirectory() as td:
            base=Path(td);w=np.linspace(450,700,101)
            dark=20+3*np.sin(w/70)
            si=3.85+0.02j
            df=pd.DataFrame({'Wavelength':w,'bare_si':15000*reflectance(w,[],si,30)+dark,'dark':0,0.5:dark,1:dark,1.5:dark})
            truth={2:400,3:240,4:80}
            for t,d in truth.items():df[t]=15000*reflectance(w,[(1.46,d)],si,30)+dark
            df.to_excel(base/'etch.xlsx',sheet_name='Sheet1',index=False)
            cfg={'data':{'baseline':{'path':'etch.xlsx','sheet':'Sheet1','wavelength_column':'Wavelength','intensity_column':'bare_si'},'sample':{'path':'etch.xlsx','wavelength_column':'Wavelength'}},'materials':{'Si':{'type':'constant','n':3.85,'k':0.02},'oxide':{'type':'constant','n':1.46}},'substrate':'Si','angle_deg':30,'layers':[{'material':'oxide','thickness_nm':400,'bounds_nm':[1,1000]}],'roughness':{'mode':'none'},'optimizer':{'global_search':False,'random_starts':0,'profile_step_nm':2},'time_series':{'path':'etch.xlsx','sheet':'Sheet1','format':'wide','wavelength_column':'Wavelength','auto_numeric_time_columns':True,'dark_time_range_s':[0,1.5],'apply_dark_to_baseline':True,'fit_time_range_s':[2,4],'process_check':{'kind':'etch','initial_thickness_nm':400}}}
            with contextlib.redirect_stdout(StringIO()):summary,out=fit_series(cfg,base,show=False)
            assert_allclose(summary.time_s,list(truth))
            assert_allclose(summary.d_1_oxide_nm,list(truth.values()),atol=1e-5)
            self.assertFalse(summary.exceeds_initial_thickness.any())
            self.assertFalse(summary.increases_from_previous_frame.any())
            self.assertTrue((out/'estimated_dark.csv').is_file())

    def test_intensity_series_output_and_baseline(self):
        with tempfile.TemporaryDirectory() as td:
            base=Path(td);_,cfg=self.setup_data(base)
            cfg['data']['mode']='intensity'
            cfg['angle_deg']=0
            cfg['optimizer'].update(profile_step_nm=2,cache_thickness_profile=True)
            cfg['time_series']['time_columns']={'t0':0,'t2':2}
            with contextlib.redirect_stdout(StringIO()):summary,out=fit_series(cfg,base,show=False)
            self.assertEqual(summary.status.tolist(),['success','success'])
            assert_allclose(summary.d_1_oxide_nm,[137,133],atol=1e-5)
            self.assertIn('rmse_intensity',summary)
            self.assertNotIn('rmse_ratio',summary)
            self.assertTrue((summary.rmse_intensity<1e-6).all())
            self.assertTrue((summary.r_squared>0.999999).all())

    def test_duplicate_time_rejected(self):
        with tempfile.TemporaryDirectory() as td:
            base=Path(td);_,cfg=self.setup_data(base)
            cfg['time_series']['time_columns']={'t0':0,'t2':0}
            with self.assertRaisesRegex(ValueError,'unique'):series_frames(cfg,base)


if __name__=='__main__':unittest.main()
