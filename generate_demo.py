"""Generate clearly synthetic spectra and editable example configurations."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from materials import load_material
from optics import reflectance,build_films

ROOT=Path(__file__).resolve().parent


def generate():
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
    print('Synthetic truth: SiO2 bulk d=137 nm + fixed 3 nm EMA overlayer. Run main.py next.')


if __name__=='__main__':generate()
