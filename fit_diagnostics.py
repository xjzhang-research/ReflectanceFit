"""Diagnostics on a single fit snapshot. The optical forward path lives in main."""
import json
from copy import deepcopy
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.signal import find_peaks

from main import observations, prepare_model, solve, valid_reference


def layer_key(cfg, i):
    return f"d_{i+1}_{cfg['layers'][i]['material']}_nm"


def parameters(cfg, report):
    rows = []
    def add(key, item, field, bounds, default=False):
        v = item[field]
        low, high = item.get(bounds, ('-', '-'))
        free = item.get('fit', default)
        rows.append([key,v,report['parameters'].get(key,v),low,high,
                     'Free' if free else 'Fixed','HIT' if key in report.get('boundary_hits',[]) else ''])
    for i, layer in enumerate(cfg['layers']):
        add(layer_key(cfg,i),layer,'thickness_nm','bounds_nm',True)
        r = layer.get('interface_ema',{})
        if i and r.get('enabled'):
            add(f'interface_{i+1}_nm',r,'value_nm','bounds_nm')
    r = cfg.get('roughness',{})
    if r.get('mode','none') != 'none':
        add('roughness_nm',dict({'value_nm':0},**r),'value_nm','bounds_nm')
    dist=cfg.get('thickness_distribution',{})
    if dist.get('enabled'):
        add('thickness_sigma_nm',dict({'sigma_nm':0},**dist),'sigma_nm','bounds_nm')
    add('intensity_scale',dict({'value':1},**cfg.get('scale',{})),'value','bounds')
    return rows


def exclusions(w, valid):
    ids = np.flatnonzero(~valid)
    groups = np.split(ids,np.where(np.diff(ids)>1)[0]+1) if ids.size else []
    spans = [f'{w[g[0]]:.8g}–{w[g[-1]]:.8g}' for g in groups]
    return f'Excluded {len(ids)}/{len(w)} points' + (' (nm): '+', '.join(spans) if spans else '')


def mse(error):
    return float(np.mean(np.square(error)))


class Snapshot:
    def __init__(self, folder, base):
        self.folder = Path(folder)
        cfg = self.cfg = json.loads((self.folder/'config_used.json').read_text(encoding='utf8'))
        self.report = json.loads((self.folder/'fit_result.json').read_text(encoding='utf8'))
        self.mode = self.report['fitting_mode']
        self.base = Path(base)
        self.w,self.y,self.b = observations(cfg,self.base,True)
        self.model,self.names,_,self.lo,self.hi = prepare_model(cfg,self.w,self.base,self.b)
        self.p = np.array([self.report['parameters'][k] for k in self.names])
        self.values = {row[0]:row[2] for row in parameters(cfg,self.report)}
        saved = pd.read_csv(self.folder/'fit_spectrum.csv',dtype=str).astype(float)
        if not np.array_equal(self.w,saved.iloc[:,0]) or not np.array_equal(self.y,saved.iloc[:,1]) or not np.allclose(
                self.model(self.p),saved.iloc[:,2],rtol=1e-11,atol=1e-13):
            raise ValueError("Data or model changed since fit. Run Fit again.")

    def comparison(self, threshold, full=False, candidates=(), layer=0):
        # Reopen corrected signals on the overlap, including points masked in the fit.
        cfg = deepcopy(self.cfg)
        data = cfg['data']
        absolute = self.mode == 'absolute_reflectance'
        if full:
            data.pop('wavelength_range_nm',None)
        if not absolute:
            data['mode']='intensity'
        w,s,b = observations(cfg,self.base,True)
        if len(candidates):
            mask = np.isin(w,self.w)
            w,s = w[mask],s[mask]
            if b is not None:
                b=b[mask]
        model = prepare_model(cfg,w,self.base,b)[0]
        rs,r0,a = model(self.p,components=True)
        valid = np.ones(len(w),bool) if absolute else valid_reference(b,threshold)
        exp = s.copy() if absolute else np.divide(s,b,out=np.full_like(s,np.nan),where=valid)*r0
        result = {'wavelength_nm':w,'R_exp':exp,'R_reference':r0 if not absolute else np.nan,
                  'R_model':rs,'R_prediction':a*rs,'R_residual':a*rs-exp,'valid':valid}
        if not absolute:
            result.update(I_exp=s,I_reference=b)
        rows = []
        for d in candidates:
            override=(layer,d)
            r,_,scale=model(self.p,override,True)
            y=model(self.p,override)
            label=str(d)
            result['R_'+label]=scale*r
            if not absolute:
                result['I_'+label]=y
            result['residual_'+label]=self.model(self.p,override)-self.y
            rows.append(dict(Thickness=d,Roughness=self.values.get('roughness_nm',0),
                             Intensity_RMSE=np.sqrt(mse(y-s)) if not absolute else np.nan,
                             Reflectance_RMSE=np.sqrt(mse(scale*r[valid]-exp[valid])) if valid.any() else np.nan,
                             Objective_MSE=mse(result['residual_'+label])))
        if 'thickness_sigma_nm' in self.values:
            for row in rows:
                row['thickness_sigma_nm']=self.values['thickness_sigma_nm']
        return pd.DataFrame(result),pd.DataFrame(rows),exclusions(w,valid)

    def scan(self, layer, grid, profile, progress=print):
        key = layer_key(self.cfg,layer)
        selected = [i for i,k in enumerate(self.names) if k != key]
        names = [self.names[i] for i in selected]
        lo,hi = self.lo[selected],self.hi[selected]
        rows = []
        for j,d in enumerate(grid):
            if j % max(1,len(grid)//100)==0:
                progress(f'Scan {j+1}/{len(grid)}')
            p=self.p.copy()
            def predict(x):
                p[selected]=x
                return self.model(p,(layer,d))
            optimize=bool(profile and names)
            x=self.p[selected]
            error=''
            try:
                if optimize:
                    best,_,_=solve(self.cfg,predict,names,x,lo,hi,self.y)
                    x=best.x
                loss=mse(predict(x)-self.y)
                if not np.isfinite(loss):
                    raise ValueError('Non-finite objective')
            except (RuntimeError,ValueError,FloatingPointError) as exc:
                loss=np.nan
                error=str(exc)
            hits=[k for k,h in zip(names,np.minimum((x-lo)/(hi-lo),(hi-x)/(hi-lo))<0.001) if h]
            values={k:v for k,v in self.values.items() if k!=key}
            values.update(zip(names,x))
            rows.append(dict(Thickness=d,RMSE=np.sqrt(loss),Objective_MSE=loss,
                             Optimization_Success=False if error else (True if optimize else 'N/A (direct)'),
                             Boundary_Hit=','.join(hits),Error=error,**values))
        df=pd.DataFrame(rows)
        if not df.RMSE.notna().any():
            raise ValueError(rows[0]['Error'])
        df['Local_minimum']=False
        df.loc[find_peaks(-df.RMSE.to_numpy())[0],'Local_minimum']=True
        df['Scan_minimum']=df.index==df.RMSE.idxmin()
        return df

