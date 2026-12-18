"""Independent fits of time-resolved reflectance spectra (no temporal smoothing)."""
from copy import deepcopy
from datetime import datetime
import json
import re
from pathlib import Path
import numpy as np
import pandas as pd
from materials import table


def header_seconds(column, spec):
    # Explicit seconds already carry a unit. Legacy bare numeric headers use the multiplier.
    if isinstance(column,str):
        match=re.fullmatch(r'\s*([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?)\s*[sS]\s*',column)
        if match:
            return float(match.group(1))
    return float(column)*float(spec.get('time_multiplier_to_seconds',1))


def series_frames(cfg,base,prepared_data=None):
    """Return time-sorted (seconds, sample DataFrame, sample spec, baseline override)."""
    spec=cfg['time_series'];path=(Path(base)/spec['path']).resolve()
    data=table(path,spec.get('sheet',0)) if prepared_data is None else prepared_data
    fmt=spec.get('format','wide');frames=[]
    defaults=deepcopy(cfg['data']['sample'])
    defaults.update({k:spec[k] for k in ('wavelength_column','dark_column','dark_constant','exposure_ms') if k in spec})
    if fmt=='wide':
        mapping=spec.get('time_columns',{})
        if spec.get('auto_numeric_time_columns',False):
            mapping={}
            excluded={defaults.get('wavelength_column','wavelength_nm'),defaults.get('dark_column'),'bare_si'}
            for column in data.columns:
                if column in excluded:continue
                try:t=header_seconds(column,spec)
                except (ValueError,TypeError):continue
                mapping[column]=t
        if not mapping:raise ValueError('wide format requires time_columns: {"column_name": seconds, ...}')
        for column,t in mapping.items():
            if column not in data:
                matches=[c for c in data.columns if str(c)==str(column)]
                if not matches:
                    for c in data.columns:
                        try:
                            if float(c)==float(column):matches.append(c)
                        except (ValueError,TypeError):pass
                if len(matches)!=1:raise ValueError(f'Missing spectrum column: {column}; check time_columns or use auto_numeric_time_columns')
                column=matches[0]
            sample=deepcopy(defaults);sample['intensity_column']=column
            columns=list(dict.fromkeys([sample.get('wavelength_column','wavelength_nm'),column]+([sample['dark_column']] if sample.get('dark_column') else [])))
            missing=[c for c in columns if c not in data]
            if missing:raise ValueError(f'Missing columns {missing}; available headers: {list(data.columns[:8])}')
            compact=data.loc[:,columns].copy()
            compact.columns=compact.columns.map(str)
            for key in ('intensity_column','wavelength_column','dark_column'):
                if key in sample:sample[key]=str(sample[key])
            frames.append((float(t),compact,sample,None))
    elif fmt=='long':
        time_col=spec.get('time_column','time_s')
        times=pd.to_numeric(data[time_col],errors='raise').to_numpy(float)
        if not np.isfinite(times).all():raise ValueError('Time values must be finite seconds')
        sample=deepcopy(defaults);sample['intensity_column']=spec.get('intensity_column','intensity')
        for t in np.unique(times):
            frames.append((float(t),data.loc[times==t].copy(),deepcopy(sample),None))
    elif fmt=='manifest':
        for _,row in data.iterrows():
            p=(path.parent/str(row['path'])).resolve()
            sample=deepcopy(defaults);sample['path']=str(p)
            baseline=None
            if 'baseline_path' in row and pd.notna(row['baseline_path']):
                baseline=str((path.parent/str(row['baseline_path'])).resolve())
            frames.append((float(row['time_s']),None,sample,baseline))
    else:raise ValueError('time_series.format must be wide, long, or manifest')
    if 'fit_time_range_s' in spec:
        start,stop=map(float,spec['fit_time_range_s'])
        if start>stop:raise ValueError('Invalid fit_time_range_s')
        frames=[f for f in frames if start<=f[0]<=stop]
    if not frames:raise ValueError('No spectra in time series')
    times=np.array([f[0] for f in frames])
    if not np.isfinite(times).all() or len(np.unique(times))!=len(times):
        raise ValueError('Time points must be unique finite seconds')
    return sorted(frames,key=lambda f:f[0])


def fit_series(cfg,base,show=True,on_frame=None):
    from main import fit
    base=Path(base);cfg=deepcopy(cfg)
    output=Path(cfg.get('output_directory','results'))
    if not output.is_absolute():output=base/output
    out=output/('series_'+datetime.now().strftime('%Y%m%d_%H%M%S_%f'))
    out.mkdir(parents=True)
    (out/'config_used.json').write_text(json.dumps(cfg,ensure_ascii=False,indent=2),encoding='utf-8')
    inputs=out/'frame_inputs';inputs.mkdir()
    prepared=None
    ts=cfg['time_series']
    if 'dark_time_range_s' in ts:
        if ts.get('format','wide')!='wide':raise ValueError('dark_time_range_s currently requires wide format')
        source=(base/ts['path']).resolve()
        prepared=table(source,ts.get('sheet',0))
        low,high=map(float,ts['dark_time_range_s'])
        if low>high:raise ValueError('Invalid dark_time_range_s')
        dark_cols=[]
        for col in prepared.columns:
            try:t=header_seconds(col,ts)
            except (TypeError,ValueError):continue
            if low<=t<=high:dark_cols.append(col)
        if not dark_cols:raise ValueError('No spectra in dark reference interval')
        dark=prepared[dark_cols].median(axis=1,skipna=False)
        if not np.isfinite(dark).all():raise ValueError('Nonfinite dark reference')
        prepared['_estimated_dark']=dark
        ts['dark_column']='_estimated_dark'
        pd.DataFrame({'wavelength':prepared[ts.get('wavelength_column','wavelength_nm')],'dark':dark}).to_csv(out/'estimated_dark.csv',index=False)
        if ts.get('apply_dark_to_baseline',False):
            bs=cfg['data']['baseline']
            if (base/bs['path']).resolve()!=source or bs.get('sheet',0)!=ts.get('sheet',0):
                raise ValueError('Automatic baseline dark correction requires the same workbook and sheet')
            wave=bs.get('wavelength_column','wavelength_nm')
            bp=inputs/'baseline_with_estimated_dark.csv'
            prepared[[wave,bs.get('intensity_column','intensity'),'_estimated_dark']].to_csv(bp,index=False)
            bs.update(path=str(bp.resolve()),dark_column='_estimated_dark')
            bs.pop('sheet',None)
        (out/'dark_reference.json').write_text(json.dumps({'time_range_s':[low,high],'spectra_count':len(dark_cols),'estimator':'per-wavelength median','applied_to_baseline':ts.get('apply_dark_to_baseline',False)},indent=2))
    frames=series_frames(cfg,base,prepared)

    # Snapshot the fixed baseline once, after dark/exposure correction.
    # Avoid reopening a potentially huge Excel workbook for every time point.
    baseline_spec=None
    if cfg['data'].get('mode','ratio') in ('ratio','intensity','reflectance') and all(f[3] is None for f in frames):
        from main import read_spectrum
        wb,ib=read_spectrum(cfg['data']['baseline'],base)
        bp=inputs/'baseline_corrected.csv'
        pd.DataFrame({'wavelength_nm':wb,'intensity':ib}).to_csv(bp,index=False)
        baseline_spec={'path':str(bp.resolve()),'wavelength_column':'wavelength_nm','intensity_column':'intensity'}
    quantity={'ratio':'ratio','intensity':'intensity','absolute_reflectance':'reflectance','reflectance':'reflectance'}[cfg['data'].get('mode','ratio')]
    metric='rmse_'+quantity
    rows=[];previous=None
    warm=cfg['time_series'].get('warm_start',False)
    for index,(time,data,sample,baseline) in enumerate(frames):
        print(f'Frame {index+1}/{len(frames)} | time={time:g} s',flush=True)
        frame_cfg=deepcopy(cfg);frame_cfg.pop('time_series',None)
        frame_cfg['data']['sample']=sample
        frame_cfg['output_directory']=str(out/f'frame_{index:04d}')
        every=max(1,int(cfg['time_series'].get('save_frame_plot_every',1)))
        frame_cfg['save_plot']=(index%every==0 or index==len(frames)-1)
        if baseline_spec is not None:frame_cfg['data']['baseline']=deepcopy(baseline_spec)
        if baseline:frame_cfg['data']['baseline']['path']=baseline
        if data is not None:
            frame_path=inputs/f'frame_{index:04d}.csv'
            data.to_csv(frame_path,index=False)
            sample['path']=str(frame_path);sample.pop('sheet',None)
        if warm and previous:
            for i,layer in enumerate(frame_cfg['layers']):
                key=f'd_{i+1}_{layer["material"]}_nm'
                if key in previous:layer['thickness_nm']=previous[key]
                if f'interface_{i+1}_nm' in previous:
                    layer['interface_ema']['value_nm']=previous[f'interface_{i+1}_nm']
            if 'roughness_nm' in previous:frame_cfg['roughness']['value_nm']=previous['roughness_nm']
            if 'intensity_scale' in previous:frame_cfg['scale']['value']=previous['intensity_scale']
        row={'time_s':time,'status':'failed','error':'',metric:np.nan,'result_directory':''}
        # Predeclare thickness columns so failed frames remain explicit gaps.
        for i,layer in enumerate(cfg['layers']):row[f'd_{i+1}_{layer["material"]}_nm']=np.nan
        row['total_bulk_thickness_nm']=np.nan
        try:
            report,folder=fit(frame_cfg,base,show=False)
            previous=report['parameters']
            row.update(previous);row.update(status='success',result_directory=str(folder))
            row[metric]=report[metric]
            row['objective_mse']=report['objective_mse']
            row['optimization_success']=report['optimizer_converged']
            row['boundary_parameters']=', '.join(report['boundary_hits'])
            row['r_squared']=report.get('r_squared')
            row['nrmse_range']=report.get('nrmse_range')
            row['warnings']=' | '.join(report['warnings'])
            for i,layer in enumerate(cfg['layers']):
                key=f'd_{i+1}_{layer["material"]}_nm'
                row[key]=previous.get(key,layer['thickness_nm'])
            row['total_bulk_thickness_nm']=sum(row[f'd_{i+1}_{layer["material"]}_nm'] for i,layer in enumerate(cfg['layers']))
        except Exception as exc:
            row['error']=str(exc);print(f'Frame failed: {exc}',flush=True)
            previous=None
            if not cfg['time_series'].get('continue_on_error',True):
                rows.append(row)
                pd.DataFrame(rows).to_csv(out/'thickness_vs_time.csv',index=False)
                if on_frame:
                    on_frame(row)
                raise
        rows.append(row)
        # Checkpoint each frame so Stop does not discard completed results.
        pd.DataFrame(rows).to_csv(out/'thickness_vs_time.csv',index=False)
        if on_frame:
            on_frame(row)
    summary=pd.DataFrame(rows)
    # Process checks are explicit flags, not hidden smoothing or forced solutions.
    process=cfg['time_series'].get('process_check',{})
    if process.get('kind')=='etch':
        initial=float(process['initial_thickness_nm'])
        tolerance=float(process.get('initial_tolerance_nm',20))
        summary['exceeds_initial_thickness']=summary['total_bulk_thickness_nm']>initial+tolerance
        delta=summary['total_bulk_thickness_nm'].diff()
        summary['increases_from_previous_frame']=delta>float(process.get('increase_tolerance_nm',2))
    summary.to_csv(out/'thickness_vs_time.csv',index=False)
    summary.to_excel(out/'thickness_vs_time.xlsx',index=False)
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(2,1,sharex=True,figsize=(9,6),gridspec_kw={'height_ratios':[3,1]})
    for i,layer in enumerate(cfg['layers']):
        column=f'd_{i+1}_{layer["material"]}_nm'
        axes[0].plot(summary.time_s,summary[column],'o-',label=f'Layer {i+1}: {layer["material"]}')
    axes[0].set(ylabel='Bulk film thickness (nm)',title='Independent fits of time-resolved spectra')
    axes[0].legend();axes[0].grid(alpha=0.2)
    axes[1].plot(summary.time_s,summary[metric],'o-')
    axes[1].set(xlabel='Time (s)',ylabel=f'{quantity.title()} RMSE');axes[1].grid(alpha=0.2)
    fig.tight_layout();fig.savefig(out/'fit.png',dpi=180)
    count=int((summary.status=='success').sum())
    meta={'successful_frames':count,'total_frames':len(frames),'time_unit':'s','independent_fits':True,'warm_start':warm,'note':'No temporal smoothing or uniqueness guarantee. Failed frames are gaps. Bulk thickness excludes added EMA overlayer.'}
    (out/'series_result.json').write_text(json.dumps(meta,indent=2),encoding='utf-8')
    print(f'Series complete: {count}/{len(frames)} successful',flush=True)
    print(f'Results: {out}',flush=True)
    if show:plt.show()
    else:plt.close(fig)
    if count==0:raise RuntimeError(f'All frames failed. See {out}/thickness_vs_time.csv')
    return summary,out
