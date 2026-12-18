"""Meaningful regression checks for shared diagnostics, not optimizer tests."""
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase, mock
import json
import unittest
import numpy as np
import pandas as pd
from optics import reflectance
from diagnostics import parser, load_data, run


class DiagnosticChecks(TestCase):
    def data(self, root):
        w=np.linspace(400,800,41)
        dark=20+np.sin(w/30)
        response=np.full(len(w),10000.)
        response[-5:]=0  # Truly unilluminated wavelengths must be excluded.
        frame=pd.DataFrame({'Wavelength':w,'bare_si':dark+response*reflectance(w,[],3.85+.02j,30),'dark':dark,.5:dark-.3,1:dark,1.5:dark+.3})
        for t,d in [(11,400),(12,300),(13,200)]:
            frame[t]=dark+response*reflectance(w,[(1.46,d)],3.85+.02j,30)
        source=root/'new_measurement.xlsx'
        with pd.ExcelWriter(source) as writer:
            pd.DataFrame({'not_spectral':[1]}).to_excel(writer,sheet_name='First',index=False)
            frame.to_excel(writer,sheet_name='Spectra',index=False)
        cfg={'data':{'mode':'intensity','sample':{'wavelength_column':'Wavelength'},'baseline':{'intensity_column':'bare_si'}},'materials':{'Si':{'type':'constant','n':3.85,'k':.02},'oxide':{'type':'constant','n':1.46}},'substrate':'Si','angle_deg':30,'layers':[{'material':'oxide','thickness_nm':400,'fit':True,'bounds_nm':[1,1000]}]}
        config=root/'settings.json';config.write_text(json.dumps(cfg))
        args=parser().parse_args(['--time-zero','10','--input',str(source),'--config',str(config),'--dark-range','.5','1.5','--time-range','0','4','--thickness-step','100','--theory-step','100','--output',str(root/'output')])
        return frame,args

    def test_all_outputs_without_optimizer(self):
        with TemporaryDirectory() as td:
            frame,args=self.data(Path(td))
            with mock.patch('main.least_squares',side_effect=AssertionError('Optimizer must not run')), mock.patch('main.differential_evolution',side_effect=AssertionError('Optimizer must not run')):
                out=run(args)
            meta=json.loads((out/'settings.json').read_text())
            self.assertEqual(meta['sheet'],'Spectra')
            self.assertEqual(meta['time_points'],3)
            self.assertEqual(meta['excluded_wavelengths'],5)
            z=np.load(out/'01_loss_map/loss_map.npz')
            np.testing.assert_allclose(z['time_s'],[1,2,3])
            np.testing.assert_allclose(z['thickness_nm'][np.argmin(z['rmse'],axis=0)],[400,300,200])
            z.close()
            z=np.load(out/'02_spectrum_maps/spectrum_maps.npz')
            self.assertTrue(np.isnan(z['normalized_intensity'][-5:]).all())
            np.testing.assert_allclose(z['raw_intensity'][:,0],frame[11])
            np.testing.assert_allclose(z['theoretical_ratio'][:,0],1,atol=1e-12)
            z.close()
            for path in ['01_loss_map/loss_map.png','02_spectrum_maps/three_spectrum_maps.pdf','03_fixed_wavelengths/fixed_wavelength_comparison.png','03_fixed_wavelengths/theoretical_reflectance.csv']:
                self.assertTrue((out/path).is_file(),path)

    def test_supplied_dark_column_and_clear_empty_time_error(self):
        with TemporaryDirectory() as td:
            _,args=self.data(Path(td))
            args.use_dark_column=True
            data=load_data(args)
            self.assertEqual(data['metadata']['dark_spectra_count'],0)
            self.assertEqual(len(data['metadata']['warnings']),1)
            args.time_range=(100,200)
            with self.assertRaisesRegex(ValueError,'Fewer than two time points'):
                load_data(args)


if __name__=='__main__':
    unittest.main()
