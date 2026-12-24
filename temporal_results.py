"""Read frozen candidate spectra and publish the actual MAP solution."""
from pathlib import Path
from types import SimpleNamespace
import json
import numpy as np
import pandas as pd
from scipy.optimize import OptimizeResult

from main import observations, prepare_model
from temporal_settings import options, unit
from temporal_solver import joint, sequential
from fit_output import save_fit, save_series


def load_frame(folder, base, metric):
    cfg=json.loads((folder/'config_used.json').read_text(encoding='utf8'))
    w,y,b=observations(cfg,base,return_baseline=True)
    model,names,x0,lo,hi=prepare_model(cfg,w,base,b)
    table=pd.read_csv(folder/'all_starts.csv')
    table=table[table.success & np.isfinite(table[metric])].sort_values(metric)
    if table.empty:
        raise ValueError('No usable candidate in '+str(folder))
    # Collapse repeated solutions before dynamic programming.
    keep=~table[names].round(5).duplicated() if names else np.ones(len(table),bool)
    table=table[keep]
    pool=np.clip(table[names].to_numpy(float),lo,hi)
    loss=table[metric].to_numpy(float)**2*len(y)
    original=json.loads((folder/'fit_result.json').read_text(encoding='utf8'))['parameters']
    selected=[original[k] for k in names]
    saved=pd.read_csv(folder/'fit_spectrum.csv',dtype=str).astype(float)
    if (not np.array_equal(saved.iloc[:,0],w) or not np.array_equal(saved.iloc[:,1],y)
            or not np.allclose(model(selected),saved.iloc[:,2],rtol=1e-7,atol=1e-9)):
        raise ValueError('Spectra or model changed during the candidate pass. Rerun the series.')
    return SimpleNamespace(cfg=cfg,w=w,y=y,model=model,names=names,lo=lo,hi=hi,pool=pool,loss=loss)


def spectral_result(d,p,mode):
    pred=d.model(p)
    jac=np.empty((len(pred),len(p)))
    for j,value in enumerate(p):
        h=np.sqrt(np.finfo(float).eps)*max(1,abs(value))
        step=min(h,d.hi[j]-value) if d.hi[j]-value>=value-d.lo[j] else -min(h,value-d.lo[j])
        test=p.copy()
        test[j]+=step
        jac[:,j]=(d.model(test)-pred)/(test[j]-value)
    return OptimizeResult(x=p,fun=pred-d.y,jac=jac,success=True,message=mode.title()+' MAP solution')


def refine(cfg,base,out,summary,show=False,on_frame=None):
    opt=options(cfg)
    noise=opt['noise']
    mode=opt['mode']
    metric=next(k for k in summary if k.startswith('rmse_'))
    quantity=metric[5:]
    good=summary.index[summary.status=='success'].tolist()
    if not good:
        raise ValueError('No successful candidate frames')
    data=[load_frame(Path(summary.at[i,'result_directory']),base,metric) for i in good]
    first=data[0]
    names=first.names
    if any(d.names!=names or not np.array_equal(d.lo,first.lo) or not np.array_equal(d.hi,first.hi) for d in data):
        raise ValueError('Temporal fits require the same parameter definitions for all frames.')
    t=summary.loc[good,'time_s'].to_numpy(float)
    rules=[opt['parameters'][key] for key in names]
    if names:
        solve=joint if mode=='joint' else sequential
        kws={'window':opt.get('window',0)} if mode=='joint' else {}
        values,penalties,rates,meta=solve(t,data,rules,noise,first.lo,first.hi,**kws)
    else:
        values,penalties,rates,meta=np.empty((len(t),0)),np.zeros(len(t)),{},dict(note='All parameters fixed')
    meta.update(mode=mode,spectral_sd=noise,axis_unit=unit(cfg),
                rates={names[j]:v for j,v in rates.items()},
                rate_convention='Positive = decrease per axis unit. Negative = growth.',
                rules=opt['parameters'],valid_frames=len(data),missing_frames=len(summary)-len(data))
    rows=summary.to_dict('records')
    for row in rows:
        row.pop('exceeds_initial_thickness',None)
        row.pop('increases_from_previous_frame',None)
    data_total=0.
    for i,(idx,d,p,penalty) in enumerate(zip(good,data,values,penalties)):
        row=rows[idx]
        d.cfg['output_directory']=str((out/f'frame_{idx:04d}').resolve())
        result=spectral_result(d,p,mode)
        data_cost=float(np.dot(result.fun,result.fun)/noise**2)
        data_total+=data_cost
        context=dict(mode=mode,spectral_score=data_cost,prior_score=float(penalty),rates=meta['rates'],
                     axis_unit=unit(cfg),coordinate=float(t[i]),candidate_folder=row['result_directory'])
        report,folder=save_fit(d.cfg,base,False,d.w,d.y,d.model,names,d.lo,d.hi,
                               result,[result],[result],quantity,quantity.title(),context)
        row.update({'candidate_'+k:row[k] for k in names+[metric]})
        row.update(report['parameters'])
        row.update(status='success',result_directory=str(folder),objective_mse=report['objective_mse'],
                   r_squared=report['r_squared'],nrmse_range=report['nrmse_range'],
                   boundary_parameters=', '.join(report['boundary_hits']),warnings=' | '.join(report['warnings']),
                   spectral_score=data_cost,prior_score=float(penalty),optimization_success=True)
        row[metric]=report[metric]
        row['total_bulk_thickness_nm']=sum(row[f"d_{j}_{l['material']}_nm"] for j,l in enumerate(cfg['layers'],1))
        for k,v in meta['rates'].items():
            row['rate_'+k]=v
    meta.update(spectral_score=data_total,prior_score=float(sum(penalties)),total_score=data_total+float(sum(penalties)))
    if on_frame:
        for row in rows:
            on_frame(row)
    print(f"{mode.title()} MAP / spectral {data_total:.4f} / prior {sum(penalties):.4f} / rates {meta['rates']}",flush=True)
    return save_series(cfg,pd.DataFrame(rows),out,quantity,show,meta)

