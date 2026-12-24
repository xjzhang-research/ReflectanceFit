"""Reusable CCD diagnostics. Run this file to select data, or use --input.

No optimizer is called. Core physics comes from main.py and optics.py.
"""
from copy import deepcopy
from datetime import datetime
from pathlib import Path
import argparse
import hashlib
import json
import re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from materials import table, stack_indices
from optics import reflectance
from main import prepare_model

ROOT = Path(__file__).resolve().parent

# 常用设置：换实验时请核对时间零点、暗场区间；这里不是自动推断的工艺时序。
DEFAULT_TIME_ZERO = 0.0
DEFAULT_TIME_RANGE = None
DEFAULT_DARK_RANGE = None  # 原始记录时间，未减去 time_zero
DEFAULT_WAVE_RANGE = (400.0, 800.0)
DEFAULT_FIXED_WAVES = (430.0, 500.0, 550.0, 600.0, 650.0)
GROUPS = ('loss', 'spectra', 'fixed')


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input', help='Excel/CSV/TSV; omitted: open file chooser')
    p.add_argument('--config', default=str(ROOT/'config_series.json'))
    p.add_argument('--sheet', default=None, help='Sheet name or zero-based index; omitted: detect spectral sheet')
    p.add_argument('--baseline', help='Separate Bare Si file; default: column in input file, then config baseline file')
    p.add_argument('--baseline-sheet', default=None)
    p.add_argument('--wavelength-column', default=None)
    p.add_argument('--baseline-column', default=None)
    p.add_argument('--time-zero', '--etch-start', dest='time_zero', type=float, default=DEFAULT_TIME_ZERO)
    p.add_argument('--time-range', nargs=2, type=float, default=DEFAULT_TIME_RANGE, metavar=('START','STOP'))
    p.add_argument('--time-multiplier', type=float, default=None, help='Convert numeric time headers to seconds')
    p.add_argument('--dark-range', nargs=2, type=float, default=DEFAULT_DARK_RANGE, metavar=('START','STOP'))
    p.add_argument('--use-dark-column', action='store_true', help='Use supplied dark column instead of estimating from time interval')
    p.add_argument('--dark-column', default='dark')
    p.add_argument('--dark-noise-multiplier', type=float, default=10)
    p.add_argument('--min-baseline-fraction', type=float, default=.01)
    p.add_argument('--wavelength-range', nargs=2, type=float, default=DEFAULT_WAVE_RANGE)
    p.add_argument('--thickness-range', nargs=2, type=float, default=(0,800))
    p.add_argument('--thickness-step', '--step', dest='thickness_step', type=float, default=1)
    p.add_argument('--wavelengths', nargs='+', type=float, default=DEFAULT_FIXED_WAVES)
    p.add_argument('--decreasing-thickness', nargs=2, type=float, default=(400,100))
    p.add_argument('--theory-step', type=float, default=.25)
    p.add_argument('--angle', type=float, default=None, help='Override configuration incidence angle from surface normal')
    p.add_argument('--layer-index', type=int, default=1, help='Scan this layer; other layer thicknesses stay fixed')
    p.add_argument('--groups', nargs='+', choices=GROUPS, default=list(GROUPS))
    p.add_argument('--output', help='Output parent directory; a new dataset-specific folder is always created')
    return p


def sheet_value(value):
    return int(value) if isinstance(value, str) and value.isdecimal() else value


def read_table(path, sheet, required):
    """Detect the sheet by headers; never assume the first sheet is spectral data."""
    path = Path(path)
    if path.suffix.lower() not in ('.xlsx', '.xls'):
        return table(path), None
    if sheet is not None:
        sheet = sheet_value(sheet)
        return table(path, sheet), sheet
    with pd.ExcelFile(path) as book:
        for name in book.sheet_names:
            headers = pd.read_excel(book, sheet_name=name, nrows=0).columns
            if set(required) <= set(headers):
                return pd.read_excel(book, sheet_name=name), name
    raise ValueError(f'No sheet contains required columns {required}; use --sheet / --wavelength-column')


def grid(start, stop, step):
    if not np.isfinite([start, stop, step]).all() or step <= 0 or start < 0 or stop < 0 or start == stop:
        raise ValueError('Grid requires finite different nonnegative bounds and positive step')
    count = int(np.ceil(abs(stop-start)/step))+1
    if count > 20001:
        raise ValueError('Too many thickness values; increase the thickness step')
    return np.linspace(start, stop, count)


def load_data(args):
    config_path = Path(args.config).resolve()
    cfg = json.loads(config_path.read_text(encoding='utf-8-sig'))
    cfg = deepcopy(cfg)
    if args.angle is not None:
        cfg['angle_deg'] = args.angle
    if not 0 <= cfg.get('angle_deg', 0) < 90:
        raise ValueError('Incidence angle must be in [0,90) degrees')
    if cfg['data'].get('mode', 'ratio') not in ('intensity','ratio'):
        raise ValueError('These CCD diagnostics require intensity or ratio mode and a measured Bare Si reference')
    for spec in cfg['materials'].values():
        if spec.get('type') == 'file':
            spec['path'] = str((config_path.parent/spec['path']).resolve())
    wave_col = args.wavelength_column or cfg['data']['sample'].get('wavelength_column','Wavelength')
    base_col = args.baseline_column or cfg['data']['baseline'].get('intensity_column','bare_si')
    df, sheet = read_table(args.input, args.sheet, [wave_col])
    if wave_col not in df:
        raise ValueError(f'Missing wavelength column {wave_col}; available headers: {list(df.columns[:8])}')
    w = df[wave_col].to_numpy(float)
    if len(w) < 3 or not np.isfinite(w).all() or (w<=0).any():
        raise ValueError('Wavelengths must be finite positive numbers')
    order = np.argsort(w); w = w[order]; df = df.iloc[order].reset_index(drop=True)
    if (np.diff(w)<=0).any():
        raise ValueError('Duplicate wavelengths; resolve replicate rows first')
    multiplier = args.time_multiplier if args.time_multiplier is not None else cfg.get('time_series',{}).get('time_multiplier_to_seconds',1)
    if not np.isfinite(multiplier) or multiplier <= 0:
        raise ValueError('Time multiplier must be positive')
    excluded = {wave_col, base_col, args.dark_column, 'dark', '_estimated_dark'}
    pairs = []
    for col in df:
        if col in excluded: continue
        try: t = float(col)*multiplier
        except (ValueError,TypeError): continue
        if not np.isfinite(t): raise ValueError('Nonfinite time header')
        pairs.append((t,col))
    pairs.sort(key=lambda x:x[0])
    if not pairs or len(set(t for t,c in pairs)) != len(pairs):
        raise ValueError('Wide table requires unique numeric time headers, e.g. 0.5,1,1.5')
    if args.time_range is None:
        args.time_range=(pairs[0][0]-args.time_zero,pairs[-1][0]-args.time_zero)
    if args.dark_range is None: args.use_dark_column=True
    low, high = args.time_range
    if low >= high: raise ValueError('Time range must increase')
    selected = [(t,c) for t,c in pairs if low <= t-args.time_zero <= high]
    if len(selected)<2: raise ValueError('Fewer than two time points in range; check --time-zero / --time-range')
    if args.use_dark_column:
        if args.dark_column not in df: raise ValueError('Missing supplied dark column')
        dark = df[args.dark_column].to_numpy(float)
        noise = np.zeros_like(w)
        dark_count = 0
    else:
        dl,dh = args.dark_range
        if dl > dh: raise ValueError('Dark reference range must increase')
        cols = [c for t,c in pairs if dl <= t <= dh]
        if len(cols)<2: raise ValueError('Need at least two dark spectra; set --dark-range or --use-dark-column')
        a = df[cols].to_numpy(float)
        if not np.isfinite(a).all(): raise ValueError('Nonfinite samples in dark interval')
        dark = np.median(a,axis=1)
        noise = 1.4826*np.median(abs(a-dark[:,None]),axis=1)
        dark_count = len(cols)
    if not np.isfinite(dark).all(): raise ValueError('Dark reference is nonfinite')
    bs = cfg['data']['baseline']; ss = cfg['data']['sample']
    es,eb = float(ss.get('exposure_ms',1)),float(bs.get('exposure_ms',1))
    if not np.isfinite([es,eb]).all() or min(es,eb)<=0: raise ValueError('Exposure must be positive')
    if args.baseline or base_col not in df:
        bp = Path(args.baseline).resolve() if args.baseline else (config_path.parent/bs['path']).resolve()
        if not bp.is_file(): raise ValueError(f'No in-file {base_col} and baseline file not found: {bp}')
        base_df,base_sheet = read_table(bp,args.baseline_sheet,[bs.get('wavelength_column',wave_col),base_col])
        bw = base_df[bs.get('wavelength_column',wave_col)].to_numpy(float)
        bi = base_df[base_col].to_numpy(float); ix=np.argsort(bw); bw,bi=bw[ix],bi[ix]
        if not np.isfinite(bw).all() or not np.isfinite(bi).all() or (np.diff(bw)<=0).any(): raise ValueError('Invalid baseline wavelengths/data')
        if w.min()<bw.min() or w.max()>bw.max(): raise ValueError('Baseline does not cover sample wavelengths; extrapolation disabled')
        baseline_raw=np.interp(w,bw,bi)
        baseline_source=str(bp)
    else:
        baseline_raw=df[base_col].to_numpy(float); baseline_source=str(Path(args.input).resolve());base_sheet=sheet
    wl,wh=args.wavelength_range
    if wl>=wh: raise ValueError('Wavelength range must increase')
    keep=(w>=wl)&(w<=wh)
    if keep.sum()<10: raise ValueError('Fewer than ten wavelengths in selected range')
    raw_all=df[[c for t,c in selected]].to_numpy(float)
    b_all=(baseline_raw-dark-float(bs.get('dark_constant',0)))/eb
    sample_all=(raw_all-dark[:,None]-float(ss.get('dark_constant',0)))/es
    w,raw,b,y,noise_rate=w[keep],raw_all[keep],b_all[keep],sample_all[keep],noise[keep]/eb
    if not np.isfinite(b).all() or np.max(b)<=0: raise ValueError('No finite positive Bare Si signal after dark subtraction')
    if not 0<=args.min_baseline_fraction<1 or args.dark_noise_multiplier<0: raise ValueError('Invalid normalization thresholds')
    threshold=np.maximum(args.min_baseline_fraction*np.max(b),args.dark_noise_multiplier*noise_rate)
    valid=(b>0)&(b>=threshold)
    if valid.sum()<2: raise ValueError('No usable wavelengths after baseline mask; review raw baseline and thresholds')
    norm=np.full_like(y,np.nan);norm[valid]=y[valid]/b[valid,None];norm[~np.isfinite(norm)]=np.nan
    layer=args.layer_index-1
    if not 0<=layer<len(cfg['layers']): raise ValueError('Invalid --layer-index')
    cfg['roughness']={'mode':'none'};cfg['scale']={'value':1,'fit':False}
    if cfg.get('thickness_distribution',{}).get('enabled'):
        cfg['thickness_distribution']['fit']=False  # fixed σ for diagnostic grids
    for i,spec in enumerate(cfg['layers']):spec['fit']=(i==layer)
    dgrid=grid(*args.thickness_range,args.thickness_step)
    cfg['layers'][layer].update(bounds_nm=[float(dgrid.min()),float(dgrid.max())],thickness_nm=float(np.mean(dgrid)))
    fixed=np.asarray(args.wavelengths,float)
    if not np.isfinite(fixed).all() or np.any(fixed<w.min()) or np.any(fixed>w.max()):
        raise ValueError('Fixed wavelengths must be within selected measured wavelength range; change --wavelengths / --wavelength-range')
    metadata={'source':str(Path(args.input).resolve()),'sheet':sheet,'baseline_source':baseline_source,'baseline_sheet':base_sheet,'time_zero_recorded_s':args.time_zero,'time_range_relative_s':list(args.time_range),'dark_estimator':'supplied column' if args.use_dark_column else 'median per wavelength','dark_range_recorded_s':None if args.use_dark_column else list(args.dark_range),'dark_spectra_count':dark_count,'dark_noise_estimator':None if args.use_dark_column else '1.4826*MAD','dark_applied_to_both':True,'same_gain_and_valid_dark_for_baseline_assumed':True,'mode':cfg['data'].get('mode','ratio'),'angle_deg':cfg.get('angle_deg',0),'polarization':cfg.get('polarization','unpolarized'),'roughness':'none','optimization_used':False,'scanned_layer':args.layer_index,'baseline_min_fraction':args.min_baseline_fraction,'baseline_noise_multiplier':args.dark_noise_multiplier,'kept_wavelengths':int(valid.sum()),'excluded_wavelengths':int((~valid).sum()),'wavelength_range_nm':list(args.wavelength_range),'time_points':len(selected),'warnings':['Dark noise sigma is unavailable; fraction threshold only.'] if args.use_dark_column else []}
    return dict(cfg=cfg,base=ROOT,w=w,raw=raw,y=y,b=b,normalized=norm,valid=valid,threshold=threshold,noise=noise_rate,dark=dark[keep],times=np.array([t-args.time_zero for t,c in selected]),recorded=np.array([t for t,c in selected]),thickness=dgrid,layer=layer,metadata=metadata)


def save_fig(fig, folder, name):
    fig.tight_layout()
    fig.savefig(folder/(name+'.png'),dpi=180)
    fig.savefig(folder/(name+'.pdf'))
    plt.close(fig)


def physics(data, wavelengths, thickness, quantity='ratio'):
    cfg=data['cfg']
    if cfg.get('thickness_distribution',{}).get('enabled'):
        model=prepare_model(cfg,wavelengths,ROOT)[0]
        values=[]
        for d in thickness:
            r, ref, _ = model([d],components=True)
            values.append(r/ref if quantity=='ratio' else r)
        return np.asarray(values).T
    indices=stack_indices(cfg, wavelengths, ROOT)
    sub=indices[cfg['substrate']]; angle=cfg.get('angle_deg',0);pol=cfg.get('polarization','unpolarized')
    out=[]
    for d in thickness:
        films=[(indices[s['material']],float(d) if i==data['layer'] else s['thickness_nm']) for i,s in enumerate(cfg['layers'])]
        out.append(reflectance(wavelengths,films,sub,angle,pol))
    out=np.asarray(out).T
    if quantity=='ratio':
        ref=reflectance(wavelengths,[(indices[s['material']],s['thickness_nm']) for s in cfg.get('baseline_layers',[])],indices[cfg.get('baseline_substrate',cfg['substrate'])],angle,pol)
        if np.any(ref<1e-10): raise ValueError('Theoretical baseline reflectance is too small')
        out=out/ref[:,None]
    return out


def loss_map(data,args,folder):
    folder.mkdir();cfg=data['cfg'];w=data['w'];mode=cfg['data'].get('mode','ratio')
    keep=np.ones(len(w),bool) if mode=='intensity' else data['valid']
    y=data['y'][keep] if mode=='intensity' else data['normalized'][keep]
    model,*_=prepare_model(cfg,w[keep],ROOT,baseline=data['b'][keep] if mode=='intensity' else None)
    pred=np.asarray([model([d]) for d in data['thickness']])
    valid=np.isfinite(y).all(axis=0)
    if not valid.any(): raise ValueError('No fully finite spectra for RMSE map')
    mse=np.mean(pred**2,axis=1)[:,None]+np.mean(y[:,valid]**2,axis=0)[None,:]-2*pred@y[:,valid]/len(w[keep])
    rmse=np.full((len(pred),y.shape[1]),np.nan);rmse[:,valid]=np.sqrt(np.maximum(mse,0))
    j=int(np.flatnonzero(valid)[0]);i=len(pred)//2
    np.testing.assert_allclose(rmse[i,j],np.sqrt(np.mean((pred[i]-y[:,j])**2)),rtol=1e-9,atol=1e-6)
    np.savez_compressed(folder/'loss_map.npz',time_s=data['times'],thickness_nm=data['thickness'],rmse=rmse)
    unit='CCD intensity / exposure' if mode=='intensity' else 'intensity ratio'
    fig,ax=plt.subplots(figsize=(11,5.6));mesh=ax.pcolormesh(data['times'],data['thickness'],rmse,shading='nearest',cmap='viridis',vmin=0,rasterized=True)
    ax.set(xlabel='Time from specified zero (s)',ylabel='Thickness (nm)',xlim=tuple(args.time_range),ylim=(data['thickness'].min(),data['thickness'].max()),title='Time-Thickness Loss Map | '+Path(args.input).stem)
    fig.colorbar(mesh,ax=ax).set_label('RMSE ('+unit+')');save_fig(fig,folder,'loss_map')
    minimum=np.full(len(valid),np.nan);minimum[valid]=data['thickness'][np.argmin(rmse[:,valid],axis=0)]
    pd.DataFrame({'time_s':data['times'],'recorded_time_s':data['recorded'],'minimum_on_grid_nm':minimum}).to_csv(folder/'grid_minima.csv',index=False)


def spectrum_maps(data,args,folder):
    folder.mkdir();theory=physics(data,data['w'],data['thickness'])
    cmap=plt.get_cmap('viridis').with_extremes(bad='#d9d9d9')
    finite=data['normalized'][np.isfinite(data['normalized'])]
    if not len(finite):raise ValueError('No finite normalized observations')
    norm=Normalize(vmin=min(0,float(finite.min())),vmax=max(float(finite.max()),float(theory.max())))
    entries=[('Raw Intensity Map',data['times'],data['raw'],'Time from specified zero (s)',r'$I_{CCD}$',None,'raw_intensity_map'),('Normalized Spectrum Map',data['times'],data['normalized'],'Time from specified zero (s)',r'$(I_s-D_s)/(I_b-D_b)$',norm,'normalized_spectrum_map'),('Theoretical Spectrum Map',data['thickness'],theory,'Thickness (nm)',r'$R_s/R_b$',norm,'theoretical_spectrum_map')]
    def draw(ax,e):
        title,x,z,xlabel,label,n,_=e
        mesh=ax.pcolormesh(x,data['w'],np.ma.masked_invalid(z),shading='nearest',cmap=cmap,norm=n,rasterized=True)
        ax.set(title=title,xlabel=xlabel,ylabel='Wavelength (nm)',xlim=(data['thickness'].min(),data['thickness'].max()) if e[-1]=='theoretical_spectrum_map' else tuple(args.time_range),ylim=tuple(args.wavelength_range));return mesh,label
    for e in entries:
        fig,ax=plt.subplots(figsize=(11,5));m,label=draw(ax,e);fig.colorbar(m,ax=ax).set_label(label);save_fig(fig,folder,e[-1])
    fig,axes=plt.subplots(3,1,figsize=(12,12))
    for ax,e in zip(axes,entries):m,label=draw(ax,e);fig.colorbar(m,ax=ax).set_label(label)
    fig.suptitle(Path(args.input).stem+' | gray = excluded weak-reference wavelengths',fontsize=11);save_fig(fig,folder,'three_spectrum_maps')
    np.savez_compressed(folder/'spectrum_maps.npz',time_s=data['times'],wavelength_nm=data['w'],thickness_nm=data['thickness'],raw_intensity=data['raw'],normalized_intensity=data['normalized'],theoretical_ratio=theory)
    pd.DataFrame({'wavelength_nm':data['w'],'dark':data['dark'],'bare_si_corrected':data['b'],'dark_noise_sigma':data['noise'],'required_baseline':data['threshold'],'kept':data['valid']}).to_csv(folder/'normalization_mask.csv',index=False)


def fixed_wavelengths(data,args,folder):
    folder.mkdir();targets=np.asarray(args.wavelengths,float);idx=[int(np.argmin(abs(data['w']-x))) for x in targets];actual=data['w'][idx]
    raw=data['raw'][idx];ds=grid(*args.decreasing_thickness,args.theory_step)
    if ds[0]<=ds[-1]:raise ValueError('--decreasing-thickness must give start > end')
    theory=physics(data,targets,ds,quantity='absolute')
    exp=pd.DataFrame({'time_s':data['times'],'recorded_time_s':data['recorded']});calc=pd.DataFrame({'thickness_nm':ds})
    fig,axes=plt.subplots(len(targets),2,figsize=(13,max(4,2.5*len(targets))),squeeze=False)
    for i,target in enumerate(targets):
        exp[f'I_raw_near_{target:g}nm']=raw[i];calc[f'R_{target:g}nm']=theory[i]
        a,b=axes[i];a.plot(data['times'],raw[i],lw=1);a.set(title=f'{target:g} nm (CCD {actual[i]:.3f} nm)',ylabel='Raw CCD intensity',xlim=tuple(args.time_range))
        b.plot(ds,theory[i],lw=1.2);b.set(title=f'{target:g} nm | optics.py',xlim=(ds[0],ds[-1]),ylabel='Absolute reflectance R')
        for ax in (a,b):ax.grid(alpha=.2)
    axes[-1,0].set_xlabel('Time from specified zero (s)');axes[-1,1].set_xlabel('Thickness (nm), decreasing')
    fig.suptitle(Path(args.input).stem+' | No assumed time-to-thickness mapping',fontsize=11);save_fig(fig,folder,'fixed_wavelength_comparison')
    exp.to_csv(folder/'experimental_raw_traces.csv',index=False);calc.to_csv(folder/'theoretical_reflectance.csv',index=False)
    pd.DataFrame({'requested_nm':targets,'actual_CCD_nm':actual,'difference_nm':actual-targets}).to_csv(folder/'selected_wavelengths.csv',index=False)


def run(args):
    data=load_data(args)
    parent=Path(args.output).resolve() if args.output else ROOT/'results'
    name=re.sub(r'[^A-Za-z0-9_.-]+','_',Path(args.input).stem)
    out=parent/('diagnostics_'+name+'_'+datetime.now().strftime('%Y%m%d_%H%M%S_%f'));out.mkdir(parents=True)
    meta=data['metadata'];meta['arguments']=vars(args)
    meta['source_hashes']={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in ('main.py','optics.py','materials.py','diagnostics.py')}
    (out/'settings.json').write_text(json.dumps(meta,indent=2,ensure_ascii=False),encoding='utf-8')
    (out/'config_used.json').write_text(json.dumps(data['cfg'],indent=2,ensure_ascii=False),encoding='utf-8')
    functions={'loss':loss_map,'spectra':spectrum_maps,'fixed':fixed_wavelengths}
    folders={'loss':'01_loss_map','spectra':'02_spectrum_maps','fixed':'03_fixed_wavelengths'}
    for group in args.groups:
        print('Generating '+group+' diagnostics...',flush=True);functions[group](data,args,out/folders[group])
    (out/'README.txt').write_text('No fitting/optimizer. Inputs and assumptions: settings.json. Raw intensity is not dark-subtracted. Normalized spectra use corrected signals and exclude weak BareSi wavelengths (gray). Theory uses fixed n,k/angle, scale1 and no roughness. Theory thickness is independent of experiment time. Existing source data are unchanged.\n',encoding='utf-8')
    print('Results: '+str(out),flush=True)
    return out


def main(groups=None):
    args=parser().parse_args()
    if groups is not None:args.groups=list(groups)
    if not args.input:
        import tkinter as tk
        from tkinter import filedialog
        root=tk.Tk();root.withdraw()
        args.input=filedialog.askopenfilename(title='选择要诊断的时间序列数据',initialdir=ROOT/'example_data',filetypes=[('Spectra','*.xlsx *.xls *.csv *.txt *.tsv')])
        root.destroy()
        if not args.input:return
    run(args)


if __name__=='__main__':
    main()
