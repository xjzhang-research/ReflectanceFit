"""Offline optical constants. See optical_data/README.md for provenance and limits."""
from functools import lru_cache
from pathlib import Path
import hashlib

import numpy as np
import pandas as pd

from optics import bruggeman


DATA = Path(__file__).resolve().parent / 'optical_data'
TABLES = {
    'main/Si/nk/Green-2008.yml': 'Green-2008.csv',
    'main/Si/nk/Pierce.yml': 'Pierce.csv',
    'main/SiO/nk/Hass.yml': 'Hass.csv',
    'main/H2O/nk/Hale.yml': 'Hale.csv',
}
PRESETS = {
    'Si': dict(type='ri_database', dataset='main/Si/nk/Green-2008.yml'),
    'BareSi': dict(type='ri_database', dataset='main/Si/nk/Green-2008.yml'),
    'SiO2': dict(type='silica_malitson'),
    'SiO': dict(type='ri_database', dataset='main/SiO/nk/Hass.yml'),
    'SiN': dict(type='nitride_luke'),
    'PolySi_EMA': dict(type='polysi_ema', crystalline_fraction=0.90),
    'aSi': dict(type='ri_database', dataset='main/Si/nk/Pierce.yml'),
    'H2O': dict(type='ri_database', dataset='main/H2O/nk/Hale.yml'),
}


def local_path(path):
    raw = str(path).replace(chr(92), '/')
    if raw.startswith('//') or '://' in raw or raw.lower().startswith(('http:', 'https:', 'ftp:', 'file:')):
        raise ValueError('Select a local file, not a URL or network share.')
    return Path(path)


def table(path, sheet=0):
    path = local_path(path)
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


@lru_cache(maxsize=len(TABLES))
def _bundled(dataset):
    # Only exact allowlisted identifiers resolve to distributed files.
    return table(DATA / TABLES[dataset])


def fetch_ri(dataset, cache_dir):
    """Resolve legacy RI identifiers locally. Never download a missing table."""
    if dataset in TABLES:
        return _bundled(dataset).copy()
    if '..' in dataset or not dataset.endswith('.yml') or not dataset.startswith(('main/', 'other/', 'organic/')):
        raise ValueError('Use a database/data-relative .yml identifier')
    key = hashlib.sha256(dataset.encode()).hexdigest()[:16]
    csv = local_path(cache_dir) / (key + '.csv')
    if csv.is_file():
        return table(csv)
    raise ValueError(f'Offline: {dataset} is not bundled or cached. Select a preset or local n,k CSV / Excel.')


def stack_indices(cfg, w, base):
    """Only active sample and reference materials constrain the spectral range."""
    names = {cfg['substrate'], cfg.get('baseline_substrate', cfg['substrate'])}
    for key in ('layers', 'baseline_layers'):
        names.update(layer['material'] for layer in cfg.get(key, []))
    missing = names.difference(cfg['materials'])
    if missing:
        raise ValueError('Undefined materials: ' + ', '.join(sorted(missing)))
    result = {}
    for name in sorted(names):
        try:
            result[name] = load_material(w, cfg['materials'][name], base)
        except (ValueError, OSError) as exc:
            raise ValueError(f'{name}: {exc}') from exc
    return result


def load_material(w, spec, base):
    kind = spec['type']
    if kind=='constant':
        n,k = float(spec['n']),float(spec.get('k',0))
        if not np.isfinite([n,k]).all() or n<=0 or k<0:
            raise ValueError('Require n>0, k>=0')
        return np.full(len(w),n+1j*k)
    if kind=='file':
        return interpolate(w,table(base/local_path(spec['path']),spec.get('sheet',0)))
    if kind=='ri_database':
        return interpolate(w,fetch_ri(spec['dataset'],base/'nk_cache'))
    if kind=='polysi_ema':
        # A volume mixture throughout the film, independent of surface EMA.
        f = float(spec['crystalline_fraction'])
        if not 0 <= f <= 1:
            raise ValueError('PolySi EMA crystalline fraction must be in [0, 1]')
        return bruggeman(load_material(w, PRESETS['Si'], base),
                         load_material(w, PRESETS['aSi'], base), f)
    if kind=='nitride_luke':
        u = np.asarray(w)/1000
        if min(u)<0.310 or max(u)>5.504:
            raise ValueError('Si3N4 Luke restricted to 310–5504 nm')
        eps = 1 + 3.0249*u*u/(u*u-0.1353406**2) + 40314*u*u/(u*u-1239.842**2)
        return np.sqrt(eps).astype(complex)
    if kind=='silica_malitson':
        u = np.asarray(w)/1000
        if min(u)<0.21 or max(u)>3.71:
            raise ValueError('Built-in Malitson restricted to 210–3710 nm')
        eps = 1+sum(b*u*u/(u*u-c*c) for b,c in [(0.6961663,0.0684043),(0.4079426,0.1162414),(0.8974794,9.896161)])
        return np.sqrt(eps).astype(complex)
    raise ValueError(f'Unknown material type: {kind}')
