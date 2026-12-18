"""Create 60-degree synthetic single and time-series examples."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from materials import load_material
from optics import reflectance, build_films
ROOT=Path(__file__).resolve().parent

def generate():
    cfg=json.loads((ROOT/'config_demo.json').read_text(encoding='utf-8'))
    cfg.update(angle_deg=60,polarization='unpolarized')
    w=np.linspace(400,800,201)
    indices={n:load_material(w,s,ROOT) for n,s in cfg['materials'].items()}
    response=40000*np.exp(-((w-580)/220)**2)
    r0=reflectance(w,[],indices[cfg['substrate']],60,'unpolarized')
    data={'wavelength_nm':w,'bare_si':response*r0+80,'dark':np.full(len(w),80)}
    mapping={}
    for i,t in enumerate(np.linspace(0,15,7)):
        films=build_films(w,[{'material':'SiO2','thickness_nm':137-2*t}],indices,cfg['roughness'],3)
        rs=reflectance(w,films,indices[cfg['substrate']],60,'unpolarized')
        data[f'sample_{i:03d}']=response*rs+80
        mapping[f'sample_{i:03d}']=float(t)
    data['sample']=data['sample_000']
    folder=ROOT/'example_data';folder.mkdir(exist_ok=True)
    frame=pd.DataFrame(data)
    frame.to_csv(folder/'synthetic_oblique.csv',index=False)
    frame.to_excel(folder/'synthetic_oblique.xlsx',index=False)
    for role in ('baseline','sample'):cfg['data'][role]['path']='example_data/synthetic_oblique.xlsx'
    cfg['description']='SYNTHETIC 60 degree incidence from surface normal; unpolarized; truth d=137 nm, EMA=3 nm. DEMO optical constants.'
    (ROOT/'config_oblique_demo.json').write_text(json.dumps(cfg,indent=2),encoding='utf-8')
    cfg['time_series']={'path':'example_data/synthetic_oblique.xlsx','format':'wide','dark_column':'dark','time_columns':mapping,'warm_start':False,'continue_on_error':True}
    cfg['description']='SYNTHETIC 60 degree time series: d(t)=137-2t nm; EMA=3 nm.'
    (ROOT/'config_oblique_time_demo.json').write_text(json.dumps(cfg,indent=2),encoding='utf-8')

if __name__=='__main__':generate()
