"""Generate clearly synthetic spectra and editable example configurations."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from materials import load_material
from optics import reflectance,build_films




def single(ROOT):
    data=ROOT/'example_data';data.mkdir(exist_ok=True)
    w=np.linspace(400,800,201)
    materials={'Si_DEMO':{'type':'constant','n':3.85,'k':0.02},'SiO2':{'type':'silica_malitson'},'SiN_DEMO':{'type':'constant','n':2.02,'k':0},'Poly_DEMO':{'type':'constant','n':3.7,'k':0.1}}
    cfg={'description':'SYNTHETIC DEMO ONLY. Si n,k constants are placeholders, not experimental material data.','data':{'baseline':{'path':'example_data/synthetic_spectra.csv','intensity_column':'bare_si','dark_column':'dark'},'sample':{'path':'example_data/synthetic_spectra.csv','intensity_column':'sample','dark_column':'dark'},'wavelength_range_nm':[400,800]},'materials':materials,'substrate':'Si_DEMO','angle_deg':0,'polarization':'unpolarized','layers':[{'material':'SiO2','thickness_nm':100,'fit':True,'bounds_nm':[20,300]}],'roughness':{'mode':'ema','value_nm':3,'fit':False,'bounds_nm':[0,10],'solid_fraction':0.5},'scale':{'fit':False,'value':1,'bounds':[0.9,1.1]},'optimizer':{'global_search':True,'random_starts':6,'seed':42}}
    indices={n:load_material(w,s,ROOT) for n,s in materials.items()}
    layers=[{'material':'SiO2','thickness_nm':137.0}]
    r0=reflectance(w,[],indices['Si_DEMO'],cfg['angle_deg'],cfg['polarization'])
    rs=reflectance(w,build_films(w,layers,indices,cfg['roughness'],3),indices['Si_DEMO'],cfg['angle_deg'],cfg['polarization'])
    response=40000*np.exp(-((w-580)/220)**2);dark=np.full(len(w),80.)
    rng=np.random.default_rng(4)
    frame=pd.DataFrame({'wavelength_nm':w,'bare_si':response*r0+dark,'sample':response*rs*(1+rng.normal(0,0.0005,len(w)))+dark,'dark':dark})
    targets=[data/'synthetic_spectra.csv',ROOT/'config_demo.json',ROOT/'config_multilayer.json',data/'nk_template.csv']
    if any(p.exists() for p in targets):
        raise FileExistsError('Demo files already exist; refusing to overwrite edits')
    frame.to_csv(targets[0],index=False)
    targets[1].write_text(json.dumps(cfg,indent=2,ensure_ascii=False),encoding='utf-8')
    cfg['description']='MULTILAYER TEMPLATE: replace data and optical constants before interpreting results.'
    cfg['layers']=[{'material':'SiO2','thickness_nm':70,'fit':True,'bounds_nm':[20,200]},{'material':'SiN_DEMO','thickness_nm':100,'fit':True,'bounds_nm':[10,300]},{'material':'Poly_DEMO','thickness_nm':40,'fit':False,'bounds_nm':[1,150]}]
    targets[2].write_text(json.dumps(cfg,indent=2,ensure_ascii=False),encoding='utf-8')
    pd.DataFrame({'wavelength_nm':w,'n':np.full(len(w),1.46),'k':np.zeros(len(w))}).to_csv(targets[3],index=False)
    try:frame.to_excel(data/'synthetic_spectra.xlsx',index=False)
    except ImportError:print('Excel demo skipped: install openpyxl; CSV demo is available.')
    print('Synthetic truth: SiO2 bulk d=137 nm + fixed 3 nm EMA overlayer. ')


def series(ROOT):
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


def oblique(ROOT):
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


def generate(output=None):
    """Create an isolated example set without touching existing inputs."""
    root = Path(output) if output is not None else Path(__file__).resolve().parent / 'synthetic_demo'
    root.mkdir(parents=True, exist_ok=False)
    single(root)
    series(root)
    oblique(root)
    print(f'Generated single, time-series and oblique examples in {root}')


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, help='New directory for generated examples')
    generate(parser.parse_args().output)
