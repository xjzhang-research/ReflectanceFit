"""Known n,k from constants, local Excel/CSV, or explicit RI.info datasets."""
from io import StringIO
from pathlib import Path
from urllib.request import urlopen, Request
import hashlib
import json
import numpy as np
import pandas as pd


def table(path, sheet=0):
    path = Path(path)
    if path.suffix.lower() in ('.xlsx','.xls'):
        return pd.read_excel(path,sheet_name=sheet)
    return pd.read_csv(path,sep=None,engine='python',comment='#')


def interpolate(w, data):
    needed = ['wavelength_nm','n','k']
    if not set(needed)<=set(data.columns):
        raise ValueError(f'n,k table requires {needed}')
    a = data[needed].to_numpy(float)
    if not np.isfinite(a).all() or np.any(a[:,0]<=0) or np.any(a[:,1]<=0) or np.any(a[:,2]<0):
        raise ValueError('Invalid passive optical constants')
    a = a[np.argsort(a[:,0])]
    if len(a)<2 or np.any(np.diff(a[:,0])<=0):
        raise ValueError('n,k wavelengths must be unique and contain at least 2 rows')
    if min(w)<a[0,0] or max(w)>a[-1,0]:
        raise ValueError(f'n,k data cover {a[0,0]}–{a[-1,0]} nm; extrapolation disabled')
    return np.interp(w,a[:,0],a[:,1])+1j*np.interp(w,a[:,0],a[:,2])


def fetch_ri(dataset, cache_dir):
    """Explicit tabulated n,k dataset, e.g. main/Si/nk/Green-2008.yml.

    Only optical constants are downloaded; measured spectra stay local.
    Cache first response so repeated fits do not silently change source data.
    """
    if '..' in dataset or not dataset.endswith('.yml') or not dataset.startswith(('main/','other/','organic/')):
        raise ValueError('Use a database/data-relative .yml path')
    cache = Path(cache_dir)
    cache.mkdir(parents=True,exist_ok=True)
    key = hashlib.sha256(dataset.encode()).hexdigest()[:16]
    csv = cache / (key+'.csv')
    if csv.exists():
        return table(csv)
    import yaml
    url = 'https://raw.githubusercontent.com/polyanskiy/refractiveindex.info-database/main/database/data/'+dataset
    raw = urlopen(Request(url,headers={'User-Agent':'ReflectanceFit/0.1'}),timeout=30).read()
    doc = yaml.safe_load(raw)
    nk = next((x for x in doc.get('DATA',[]) if x['type']=='tabulated nk'),None)
    if nk is None:
        raise ValueError('This downloader supports tabulated nk only. Use local CSV or built-in silica for formula datasets.')
    a = np.loadtxt(StringIO(nk['data']))
    frame = pd.DataFrame({'wavelength_nm':a[:,0]*1000,'n':a[:,1],'k':a[:,2]})
    frame.to_csv(csv,index=False)
    (cache/(key+'.source.json')).write_text(json.dumps({'url':url,'sha256':hashlib.sha256(raw).hexdigest(),'references':doc.get('REFERENCES','')},indent=2),encoding='utf-8')
    return frame


def load_material(w, spec, base):
    kind = spec['type']
    if kind=='constant':
        n,k = float(spec['n']),float(spec.get('k',0))
        if n<=0 or k<0:
            raise ValueError('Require n>0, k>=0')
        return np.full(len(w),n+1j*k)
    if kind=='file':
        return interpolate(w,table(base/spec['path'],spec.get('sheet',0)))
    if kind=='ri_database':
        return interpolate(w,fetch_ri(spec['dataset'],base/'nk_cache'))
    if kind=='silica_malitson':
        u = np.asarray(w)/1000
        if min(u)<0.21 or max(u)>3.71:
            raise ValueError('Built-in Malitson restricted to 210–3710 nm')
        eps = 1+sum(b*u*u/(u*u-c*c) for b,c in [(0.6961663,0.0684043),(0.4079426,0.1162414),(0.8974794,9.896161)])
        return np.sqrt(eps).astype(complex)
    raise ValueError(f'Unknown material type: {kind}')
