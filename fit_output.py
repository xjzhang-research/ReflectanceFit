"""Common spectral and series reports for all fit modes."""
import json
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
import thickness_distribution as spread


def save_fit(cfg,base,show,w,y,model,names,lo,hi,best,successful,candidates,quantity,ylabel,temporal=None):
    mode = cfg['data'].get('mode','ratio')
    pred=model(best.x)
    singular=np.linalg.svd(best.jac*(hi-lo),compute_uv=False)
    condition=float(singular[0]/singular[-1]) if singular.size and singular[-1]>0 else None
    notices=[
        'Prototype: best fit is not evidence of unique thickness.',
        'Assumes isotropic coherent films, semi-infinite Si, identical measurement response, linear detector and corrected dark signal.',
        'Only explicitly enabled roughness is modeled; diffuse scattering, backside reflection, bandwidth and angular spread are not included.',
    ]
    if names and (condition is None or condition>1e4):
        notices.append('Ill-conditioned scaled Jacobian: parameters may be strongly correlated.')
    if any(np.minimum((best.x-lo)/(hi-lo),(hi-best.x)/(hi-lo))<0.001):
        notices.append('At least one fit parameter is near a bound.')
    if cfg.get('scale',{}).get('fit'):
        notices.append('Fitted intensity scale can correlate with thickness/roughness.')
    output_root=Path(cfg.get('output_directory','results'))
    if not output_root.is_absolute():
        output_root=base/output_root
    out=output_root/datetime.now().strftime('%Y%m%d_%H%M%S_%f')
    out.mkdir(parents=True)
    report = {
        'optimizer_converged': bool(best.success) if names else None,
        'objective': 'unweighted mean squared error; residual = prediction - measured',
        'termination': str(best.message),
        'points': len(w),
        'actual_range_nm': [float(w.min()),float(w.max())],
        'objective_mse': float(np.mean(best.fun**2)),
        'boundary_hits': [n for n,h in zip(names,np.minimum((best.x-lo)/(hi-lo),(hi-best.x)/(hi-lo))<0.001) if h],
        'measurement_validated': False,
        'fitting_mode': mode,
        'angle_deg': float(cfg.get('angle_deg', 0)),
        'polarization': cfg.get('polarization', 'unpolarized'),

        'parameters': dict(zip(names, map(float, best.x))),
        'r_squared': float(1-np.sum((pred-y)**2)/np.sum((y-y.mean())**2)) if np.sum((y-y.mean())**2)>0 else None,
        'nrmse_range': float(np.sqrt(np.mean((pred-y)**2))/np.ptp(y)) if np.ptp(y)>0 else None,

        f'rmse_{quantity}': float(
            np.sqrt(np.mean((pred - y)**2))
        ),

        'scaled_jacobian_singular_values': singular.tolist(),
        'scaled_condition_number': condition,
        'successful_fits': len(successful),
        'attempted_fits': len(candidates),
        'warnings': notices
    }
    if temporal is not None:
        report.update(temporal=temporal,objective='Temporal MAP. Per-frame objective_mse is spectral MSE only.')
        report['warnings'].append('Jacobian diagnostics are spectral and local to this frame.')
    dist = spread.settings(cfg)
    if dist:
        sigma = float(report['parameters'].get(spread.SIGMA,dist.get('sigma_nm',0)))
        top = cfg['layers'][0]
        mu = float(report['parameters'].get('d_1_'+top['material']+'_nm',top['thickness_nm']))
        report['thickness_distribution'] = dict(layer=1,mode='gaussian',centre_nm=mu,
            sigma_nm=sigma, averaging='incoherent reflectance', support='nonnegative')
        if mu < 3*sigma:
            notices.append('Truncated at d=0: Gaussian centre and sigma differ from actual mean and SD.')
    (out/'fit_result.json').write_text(json.dumps(report,indent=2,ensure_ascii=False,allow_nan=False),encoding='utf-8')
    (out/'config_used.json').write_text(json.dumps(cfg,indent=2,ensure_ascii=False),encoding='utf-8')
    pd.DataFrame({
        'wavelength_nm': w,
        f'measured_{quantity}': y,
        f'fitted_{quantity}': pred,
        f'residual_{quantity}': pred - y
    }).to_csv(
        out / 'fit_spectrum.csv',
        index=False
    )
    pd.DataFrame([
        {
            **dict(zip(names, r.x)),
            f'rmse_{quantity}': np.sqrt(
                np.mean(r.fun**2)
            ),
            'success': r.success
        }
        for r in candidates
    ]).to_csv(
        out / 'all_starts.csv',
        index=False
    )
    if not cfg.get('save_plot',True):
        if not temporal:
            print(json.dumps(report,indent=2,ensure_ascii=False))
            print(f'Results: {out}')
        return report,out
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(2,1,sharex=True,figsize=(9,6),gridspec_kw={'height_ratios':[3,1]})
    axes[0].plot(
        w, y, '.', ms=3,
        label='Measured spectrum'
    )

    axes[0].plot(
        w, pred, '-',
        label='Multilayer fit'
    )

    axes[0].set_ylabel(ylabel)
    axes[0].legend()
    axes[0].set_title(' | '.join(f'{n}={v:.4g}' for n,v in report['parameters'].items()))
    axes[1].plot(w,pred-y);axes[1].axhline(0,color='gray',lw=0.7)
    axes[1].set(
        xlabel='Wavelength (nm)',
        ylabel=f'Residual ({quantity})'
    )
    fig.tight_layout();fig.savefig(out/'fit.png',dpi=180)
    print(json.dumps(report,indent=2,ensure_ascii=False));print(f'Results: {out}')
    if show:plt.show()
    else:plt.close(fig)
    return report,out


def save_series(cfg, summary, out, quantity, show, temporal=None):
    from temporal_settings import axis_label, unit
    metric='rmse_'+quantity
    warm=cfg['time_series'].get('warm_start',False)
    # Process checks are explicit flags, not hidden smoothing or forced solutions.
    process=cfg['time_series'].get('process_check',{})
    if process.get('kind')=='etch':
        initial=float(process['initial_thickness_nm'])
        tolerance=float(process.get('initial_tolerance_nm',20))
        summary['exceeds_initial_thickness']=summary['total_bulk_thickness_nm']>initial+tolerance
        delta=summary['total_bulk_thickness_nm'].diff()
        summary['increases_from_previous_frame']=delta>float(process.get('increase_tolerance_nm',2))
    if unit(cfg)!='s':
        summary['axis_value']=summary.time_s
        summary['axis_unit']=unit(cfg)
    summary.to_csv(out/'thickness_vs_time.csv',index=False)
    if temporal:
        with pd.ExcelWriter(out/'thickness_vs_time.xlsx',engine='openpyxl') as book:
            summary.to_excel(book,sheet_name='Series',index=False,freeze_panes=(1,1))
            details=[dict(parameter=k,**v,estimated_rate=temporal['rates'].get(k))
                     for k,v in temporal['rules'].items()]
            pd.DataFrame(details).to_excel(book,sheet_name='Relationships',index=False)
            pd.DataFrame([{k:v for k,v in temporal.items() if not isinstance(v,(list,dict))}]).to_excel(
                book,sheet_name='MAP',index=False)
            if temporal.get('attempts'):
                pd.DataFrame(temporal['attempts']).to_excel(book,sheet_name='Starts',index=False)
            for sheet in book.sheets.values():
                for column in sheet.columns:
                    sheet.column_dimensions[column[0].column_letter].width=min(48,max(14,len(str(column[0].value))+3))
    else:
        summary.to_excel(out/'thickness_vs_time.xlsx',index=False)
    import matplotlib.pyplot as plt
    spread_on='thickness_sigma_nm' in summary.columns
    ratios=[3,1,1] if spread_on else [3,1]
    fig,axes=plt.subplots(len(ratios),1,sharex=True,figsize=(9,8 if spread_on else 6),
                          gridspec_kw={'height_ratios':ratios})
    for i,layer in enumerate(cfg['layers']):
        column=f'd_{i+1}_{layer["material"]}_nm'
        axes[0].plot(summary.time_s,summary[column],'o-',label=f'Layer {i+1}: {layer["material"]}')
        candidate='candidate_'+column
        if temporal and candidate in summary:
            diff=(summary[candidate]-summary[column]).abs()>0.1
            if diff.any():
                axes[0].plot(summary.loc[diff,'time_s'],summary.loc[diff,candidate],'x',ms=8,mew=2,color='#ae3b16',label=f'Layer {i+1} spectral choice')
    axes[0].set(ylabel='Bulk film thickness (nm)',title=(temporal['mode'].title()+' MAP' if temporal else 'Independent fits of time-resolved spectra'))
    axes[0].legend();axes[0].grid(alpha=0.2)
    axes[1].plot(summary.time_s,summary[metric],'o-')
    if temporal and 'candidate_'+metric in summary:
        axes[1].plot(summary.time_s,summary['candidate_'+metric],'x',color='#ae3b16',label='Spectral choice')
        axes[1].legend()
    axes[1].set(ylabel=f'{quantity.title()} RMSE');axes[1].grid(alpha=0.2)
    if spread_on:
        axes[2].plot(summary.time_s,summary.thickness_sigma_nm,'o-',color='#00796b')
        axes[2].set_ylabel('Spread σ (nm)')
        axes[2].grid(alpha=.2)
    axes[-1].set_xlabel(axis_label(cfg))
    fig.tight_layout();fig.savefig(out/'fit.png',dpi=180)
    count=int((summary.status=='success').sum())
    meta={'successful_frames':count,'total_frames':len(summary),'time_unit':unit(cfg),'independent_fits':True,'warm_start':warm,'note':'No temporal smoothing or uniqueness guarantee. Failed frames are gaps. Bulk thickness excludes added EMA overlayer.'}
    if temporal:
        meta.update(independent_fits=False, temporal=temporal,
                    note='RMSE is spectral only. Prior penalties and normalized spectral scores are reported separately. No guarantee of uniqueness.')
    (out/'series_result.json').write_text(json.dumps(meta,indent=2),encoding='utf-8')
    print(f'Series complete: {count}/{len(summary)} successful',flush=True)
    print(f'Results: {out}',flush=True)
    if show:plt.show()
    else:plt.close(fig)
    if count==0:raise RuntimeError(f'All frames failed. See {out}/thickness_vs_time.csv')
    return summary,out
