"""Run in VS Code, or: python main.py config_series.json"""
import argparse
import hashlib
from copy import deepcopy
from datetime import datetime
import json
import re
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import least_squares, differential_evolution
from materials import table, stack_indices
from optics import build_films, reflectance
import thickness_distribution as spread

ROOT = Path(__file__).resolve().parent
_PROFILE_CACHE = {}


class SpectrumColumnError(ValueError):
    """A configured spectrum column is missing or ambiguous."""


def read_spectrum(spec, base):
    path = (Path(base) / spec['path']).resolve()
    sheet = spec.get('sheet', 0)
    df = table(path, sheet)
    original = list(df.columns)
    df.columns = [re.sub(r'^[\s\ufeff]+|[\s\ufeff]+$', '', col)
                  if isinstance(col, str) else col for col in original]
    wave = spec.get('wavelength_column', 'wavelength_nm')
    intensity = spec.get('intensity_column', 'intensity')
    dark_col = spec.get('dark_column')
    required = {'wavelength_column': wave, 'intensity_column': intensity}
    if dark_col:
        required['dark_column'] = dark_col
    problems = []
    for key, name in required.items():
        count = list(df.columns).count(name)
        if count != 1:
            reason = '未找到' if count == 0 else '清理后重名'
            problems.append(f'{key}={name!r}（{reason}）')
    if problems:
        sheet_info = repr(sheet) if path.suffix.lower() in ('.xls', '.xlsx') else '不适用（CSV）'
        fields = ', '.join(f'{k}={v!r}' for k, v in required.items())
        raise SpectrumColumnError(
            f"光谱列名错误：{'、'.join(problems)}\n"
            f"文件：{path}\nSheet：{sheet_info}\n"
            f"JSON 列名（含默认值）：{fields}\n实际列名：{original!r}\n"
            f"清理后的列名：{list(df.columns)!r}\n"
            "请核对文件、Sheet 及 JSON 列名（区分大小写）。未自动替换任何列。"
        )
    x = df[wave].to_numpy(float)
    y = df[intensity].to_numpy(float)
    if dark_col:
        y = y-df[dark_col].to_numpy(float)
    y = y-float(spec.get('dark_constant',0))
    exposure=float(spec.get('exposure_ms',1))
    if not np.isfinite(exposure) or exposure<=0:
        raise ValueError('exposure_ms must be positive and finite')
    y /= exposure
    if len(x)<3 or not np.isfinite(x).all() or not np.isfinite(y).all() or np.any(x<=0):
        raise ValueError('Spectrum must contain at least 3 finite rows and positive wavelengths')
    order = np.argsort(x)
    x,y = x[order],y[order]
    if np.any(np.diff(x)<=0):
        raise ValueError('Duplicate spectrum wavelengths; average replicates explicitly first')
    return x,y


def observations(cfg, base, return_baseline=False):
    w, s = read_spectrum(cfg['data']['sample'], base)
    mode = cfg['data'].get('mode', 'ratio')

    def pack(w, y, baseline):
        if return_baseline:
            return w, y, baseline
        return w, y

    # 绝对反射率模式
    if mode == 'absolute_reflectance':
        window = cfg['data'].get(
            'wavelength_range_nm', [min(w), max(w)]
        )

        keep = (w >= window[0]) & (w <= window[1])

        if keep.sum() < 10 or np.any(s[keep] < 0):
            raise ValueError('Invalid absolute reflectance data')

        return pack(w[keep], s[keep], None)

    # 检查拟合模式
    if mode not in ('ratio', 'intensity', 'reflectance'):
        raise ValueError('Invalid data.mode')

    # 读取 Bare Si 光谱
    wb, b = read_spectrum(cfg['data']['baseline'], base)

    # 确定共同波长范围
    window = cfg['data'].get(
        'wavelength_range_nm',
        [max(min(w), min(wb)), min(max(w), max(wb))]
    )

    keep = (
        (w >= max(window[0], min(wb)))
        & (w <= min(window[1], max(wb)))
    )

    w, s = w[keep], s[keep]

    if len(w) < 10:
        raise ValueError(
            'Fewer than 10 overlapping wavelength points'
        )

    # 将 Bare Si 插值到 Sample 的波长坐标
    b = np.interp(w, wb, b)
    if mode == 'reflectance':
        return pack(*calibrated(cfg,w,s,b,base))

    # 新增：直接光强拟合模式
    if mode == 'intensity':
        if not return_baseline:
            raise ValueError(
                'Intensity mode requires return_baseline=True'
            )

        return pack(w, s, b)

    # 保留原来的 Ratio 模式
    threshold = float(
        cfg['data'].get('min_baseline_intensity', 1e-9)
    )

    if np.any(b <= threshold) or np.any(s < 0):
        raise ValueError(
            'Nonpositive/weak baseline or negative sample'
        )

    return pack(w, s / b, b)


def reference(cfg, w, indices):
    r0 = reflectance(w,build_films(w,cfg.get('baseline_layers',[]),indices,{'mode':'none'},0),indices[cfg.get('baseline_substrate',cfg['substrate'])],cfg.get('angle_deg',0),cfg.get('polarization','unpolarized'))
    return r0


def valid_reference(b, threshold):
    threshold = float(threshold)
    if not np.isfinite(threshold) or threshold < 0:
        raise ValueError("Reference threshold must be finite and non-negative")
    return np.isfinite(b) & (b > max(threshold, 1e-12))


def calibrated(cfg, w, s, b, base):
    if not cfg['data'].get('reference_confirmed'):
        raise ValueError("Confirm matched response, dark, exposure and reference model first")
    mask = valid_reference(b, cfg['data'].get('min_baseline_intensity', 1e-9))
    if mask.sum() < 10:
        raise ValueError(f"Only {mask.sum()} valid reference points of {len(b)} (need 10)")
    w = w[mask]
    indices = stack_indices(cfg, w, base)
    return w, s[mask] / b[mask] * reference(cfg,w,indices), b[mask]


def prepare_model(cfg, w, base, baseline=None):
    indices = stack_indices(cfg, w, base)
    rough = cfg.get('roughness',{'mode':'none'})
    r0 = reference(cfg,w,indices)
    if cfg.get('data',{}).get('mode','ratio')=='absolute_reflectance':r0=np.ones_like(w)
    if np.any(r0<1e-10):
        raise ValueError('Modeled reference reflectance is too small')
    names, initial, low, high = [],[],[],[]
    def parameter(name,spec,value_key,bounds_key):
        value = float(spec[value_key])
        lo,hi = map(float,spec[bounds_key])
        if not np.isfinite([lo,hi,value]).all() or not 0<=lo<hi or not lo<=value<=hi:
            raise ValueError(f'Invalid bounds/initial value: {name}')
        names.append(name);initial.append(value);low.append(lo);high.append(hi)
    for i,layer in enumerate(cfg['layers']):
        if layer.get('fit',True):
            parameter(f'd_{i+1}_{layer["material"]}_nm',layer,'thickness_nm','bounds_nm')
    for i,layer in enumerate(cfg['layers'][1:], 2):
        interface = layer.get('interface_ema', {})
        if interface.get('enabled') and interface.get('fit'):
            parameter(f'interface_{i}_nm',interface,'value_nm','bounds_nm')
    if rough.get('mode','none')!='none' and rough.get('fit',False):
        parameter('roughness_nm',rough,'value_nm','bounds_nm')
    distribution = deepcopy(spread.settings(cfg))
    if distribution and distribution.get('fit'):
        parameter(spread.SIGMA,distribution,'sigma_nm','bounds_nm')
    scale = cfg.get('scale',{'fit':False,'value':1})
    if scale.get('fit',False):
        parameter('intensity_scale',scale,'value','bounds')

    if rough.get('mode')=='gaussian':
        max_sigma = rough['bounds_nm'][1] if rough.get('fit') else rough['value_nm']
        min_d = cfg['layers'][0]['bounds_nm'][0] if cfg['layers'][0].get('fit',True) else cfg['layers'][0]['thickness_nm']
        if min_d<3*max_sigma:
            raise ValueError('For Gaussian grading, top-film lower bound must be >= 3 * maximum sigma')
    def model(p, override=None, components=False):
        layers = deepcopy(cfg['layers'])
        cursor = 0
        for layer in layers:
            if layer.get('fit',True):
                layer['thickness_nm']=float(p[cursor]);cursor+=1
        if override is not None:
            index, thickness = override
            layers[index]['thickness_nm'] = thickness
        for layer in layers[1:]:
            interface = layer.get('interface_ema', {})
            if interface.get('enabled') and interface.get('fit'):
                interface['value_nm']=float(p[cursor]);cursor+=1
        rv = rough.get('value_nm',0)
        if rough.get('mode','none')!='none' and rough.get('fit',False):
            rv=float(p[cursor]);cursor+=1
        sigma = 0.
        if distribution:
            sigma = distribution.get('sigma_nm',0.)
            if distribution.get('fit'):
                sigma=float(p[cursor]);cursor+=1
        a=float(p[cursor]) if scale.get('fit',False) else scale.get('value',1)
        films=build_films(w,layers,indices,rough,rv)
        args=(w, films, indices[cfg['substrate']], cfg.get('angle_deg',0),
              cfg.get('polarization','unpolarized'))
        rs = spread.average(*args,float(sigma)) if distribution else reflectance(*args)

        if components:
            return rs, r0, a
        if cfg.get('data',{}).get('mode') == 'reflectance':
            return a * rs
        prediction = a * rs / r0

        if cfg.get('data',{}).get('mode') == 'intensity':
            if baseline is None:
                raise ValueError('Bare Si baseline is required')

            prediction = baseline * prediction

        return prediction
    model.spread_seed = (len(names)==2 and names[0].startswith('d_1_') and names[1]==spread.SIGMA)
    if cfg.get('optimizer',{}).get('cache_thickness_profile',False):
        # Hash actual optical arrays and baseline, not just file names.
        digest=hashlib.sha256()
        for array in [np.asarray(w),np.asarray(r0)]+[np.asarray(indices[k]) for k in sorted(indices)]+([] if baseline is None else [np.asarray(baseline)]):
            digest.update(str(array.shape).encode());digest.update(array.dtype.str.encode());digest.update(array.tobytes())
        digest.update(json.dumps({k:cfg.get(k) for k in ('layers','roughness','thickness_distribution','scale','angle_deg','polarization')},sort_keys=True).encode())
        digest.update(cfg.get('data',{}).get('mode','ratio').encode())
        model.profile_cache_key=digest.hexdigest()
    return model,names,np.array(initial),np.array(low),np.array(high)


def solve(cfg,model,names,x0,lo,hi,y,progress=None):
    # Unweighted ratio residuals. No uncertainty weights are invented.
    if not names:
        from scipy.optimize import OptimizeResult
        r=OptimizeResult(x=x0,fun=model(x0)-y,success=True,message="Fixed model: no optimization",
                         jac=np.empty((len(y),0)))
        return r,[r],[r]
    def residual(p):
        return model(p)-y
    opt=cfg.get('optimizer',{})
    seed=int(opt.get('seed',42));rng=np.random.default_rng(seed)
    starts=[x0]
    if getattr(model,'spread_seed',False):
        if progress: progress('Thickness distribution: searching for centre and width')
        spread_start = spread.grid_seed(model,lo,hi,y)
        if spread_start is not None:
            starts.append(spread_start)
    if spread.SIGMA in names:
        # A symmetric average can have zero slope with respect to σ at zero.
        j=names.index(spread.SIGMA)
        if x0[j] == 0:
            extra=x0.copy()
            extra[j]=(lo[j]+hi[j])/2
            starts.append(extra)
    if opt.get('global_search',True):
        if progress: progress("Differential evolution")
        global_result=differential_evolution(lambda p:np.mean(residual(p)**2),list(zip(lo,hi)),seed=seed,maxiter=opt.get('global_iterations',60),popsize=10,polish=False)
        starts.append(global_result.x)
    starts += [rng.uniform(lo,hi) for _ in range(int(opt.get('random_starts',6)))]
    # A 1-D thickness profile exposes all grid-resolved interference minima.
    # This supplements random/DE starts; it does not impose a thickness trend.
    if len(x0)==1 and names[0].startswith("d_") and opt.get('profile_step_nm') is not None:
        from scipy.signal import find_peaks
        step=float(opt['profile_step_nm'])
        if not np.isfinite(step) or step<=0:raise ValueError('profile_step_nm must be positive')
        count=int(np.ceil((hi[0]-lo[0])/step))+1
        if count>20001:raise ValueError('Thickness profile is too large; increase profile_step_nm')
        grid=np.linspace(lo[0],hi[0],count)
        cache_key=(getattr(model,'profile_cache_key',None),grid.tobytes())
        predictions=_PROFILE_CACHE.get(cache_key) if cache_key[0] else None
        if predictions is None:
            if progress: progress(f"Thickness search: {count} points")
            predictions=np.array([model([v]) for v in grid])
            if cache_key[0]:
                if len(_PROFILE_CACHE)>=2:_PROFILE_CACHE.clear()
                _PROFILE_CACHE[cache_key]=predictions
        loss=np.mean((predictions-y)**2,axis=1)
        minima=list(find_peaks(-loss)[0])+[int(loss.argmin()),0,len(grid)-1]
        starts += [np.array([grid[i]]) for i in sorted(set(minima))]
    candidates=[]
    for number,start in enumerate(starts,1):
        if progress: progress(f"Least squares {number}/{len(starts)}")
        result=least_squares(residual,start,bounds=(lo,hi),x_scale=hi-lo,max_nfev=3000,ftol=1e-11,xtol=1e-11,gtol=1e-11)
        candidates.append(result)
    successful=[r for r in candidates if r.success and np.isfinite(r.fun).all()]
    if not successful:
        raise RuntimeError('No fit converged; increase evaluations or inspect bounds/data')
    best=min(successful,key=lambda r:np.mean(r.fun**2))
    return best,successful,candidates


def fit(cfg,base,show=True,progress=None):
    base=Path(base)
    w, y, baseline = observations(
    cfg, base, return_baseline=True
    )

    model, names, x0, lo, hi = prepare_model(
    cfg, w, base, baseline=baseline
    )
        # Define output quantity
    mode = cfg['data'].get('mode', 'ratio')

    quantity = {
        'ratio': 'ratio',
        'intensity': 'intensity',
        'reflectance': 'reflectance',
        'absolute_reflectance': 'reflectance'
    }[mode]

    ylabel = {
        'ratio': 'Intensity ratio',
        'intensity': 'CCD intensity / exposure',
        'reflectance': 'reflectance',
        'absolute_reflectance': 'Reflectance'
    }[mode]
    if len(y)<=len(names):
        raise ValueError('More observations than fit parameters required')
    best,successful,candidates=solve(cfg,model,names,x0,lo,hi,y,progress)
    from fit_output import save_fit
    return save_fit(cfg,base,show,w,y,model,names,lo,hi,best,successful,candidates,quantity,ylabel)


if __name__=='__main__':
    import sys
    if len(sys.argv) == 1:
        from app import FitApp, tk
        root = tk.Tk()
        FitApp(root)
        root.mainloop()
        sys.exit(0)
    parser=argparse.ArgumentParser(description='Fit film thickness to sample / Bare Si spectra')
    parser.add_argument('config',nargs='?',default=str(ROOT/'config_series.json'))
    parser.add_argument('--no-show',action='store_true')
    args=parser.parse_args();path=Path(args.config).resolve()
    if not path.exists():
        raise SystemExit('Supply an existing JSON configuration file.')
    cfg=json.loads(path.read_text(encoding='utf-8-sig'))
    try:
        if 'time_series' in cfg:
            from time_series import fit_series
            fit_series(cfg,path.parent,show=not args.no_show)
        else:
            fit(cfg,path.parent,show=not args.no_show)
    except SpectrumColumnError as exc:
        raise SystemExit(str(exc)) from None
