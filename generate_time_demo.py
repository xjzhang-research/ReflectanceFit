"""Generate synthetic thickness evolution: d(t)=137-2t nm, t in seconds."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from materials import load_material
from optics import reflectance,build_films

ROOT=Path(__file__).resolve().parent


def generate():
    target=ROOT/'example_data'/'synthetic_time_series.xlsx'
    config_path=ROOT/'config_time_demo.json'
    if target.exists() or config_path.exists():
        raise FileExistsError('Time demo already exists; refusing to overwrite edits')
    cfg=json.loads((ROOT/'config_demo.json').read_text(encoding='utf-8'))
    w=np.linspace(400,800,201)
    indices={name:load_material(w,spec,ROOT) for name,spec in cfg['materials'].items()}
    r0=reflectance(w,[],indices[cfg['substrate']],cfg.get('angle_deg',0),cfg.get('polarization','unpolarized'))
    response=40000*np.exp(-((w-580)/220)**2)
    data={'wavelength_nm':w,'bare_si':response*r0+80,'dark':np.full(len(w),80)}
    rng=np.random.default_rng(12);mapping={}
    times=np.linspace(0,15,7)
    for index,t in enumerate(times):
        layer=[{'material':'SiO2','thickness_nm':137-2*t}]
        rs=reflectance(w,build_films(w,layer,indices,cfg['roughness'],3),indices[cfg['substrate']],cfg.get('angle_deg',0),cfg.get('polarization','unpolarized'))
        column=f'sample_{index:03d}'
        data[column]=response*rs*(1+rng.normal(0,0.0003,len(w)))+80
        mapping[column]=float(t)
    frame=pd.DataFrame(data)
    target.parent.mkdir(exist_ok=True)
    frame.to_excel(target,index=False)
    frame.to_csv(target.with_suffix('.csv'),index=False)
    pd.DataFrame({'time_s':times,'true_bulk_thickness_nm':137-2*times}).to_csv(target.parent/'time_demo_truth.csv',index=False)
    cfg['description']='SYNTHETIC TIME SERIES: d(t)=137-2*t nm, fixed 3 nm EMA. DEMO n,k are not experimental constants.'
    cfg['data']['baseline']['path']='example_data/synthetic_time_series.xlsx'
    cfg['time_series']={'path':'example_data/synthetic_time_series.xlsx','sheet':0,'format':'wide','wavelength_column':'wavelength_nm','dark_column':'dark','time_columns':mapping,'warm_start':False,'continue_on_error':True}
    cfg['optimizer'].update(global_iterations=35,random_starts=2)
    config_path.write_text(json.dumps(cfg,indent=2,ensure_ascii=False),encoding='utf-8')
    print('Created config_time_demo.json: 7 frames, true bulk thickness 137 → 107 nm in 15 s.')


if __name__=='__main__':generate()
