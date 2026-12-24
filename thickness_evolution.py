"""Read-only time-series visualization. No optimizer or optical calculations."""
import json
import math
from pathlib import Path
import tkinter as tk
from tkinter import ttk, filedialog
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from temporal_settings import axis_label, unit, options


def keys(cfg):
    return [f"d_{i}_{layer['material']}_nm" for i,layer in enumerate(cfg['layers'],1)]


def point(cfg,row):
    ok=row['status']=='success'
    mode=cfg.get('roughness',{}).get('mode','none')
    cols=keys(cfg)
    metric=next(k for k in row if k.startswith('rmse_'))
    result={'Time_s':float(row['time_s']),'Thickness_nm':None,'EMA_Roughness_nm':None,
            'RMSE':None,'Objective_Value':None,'Optimization_Success':False,
            'Boundary_Hit':None,'Boundary_Parameters':'','Error':row.get('error',''),
            'Objective':cfg['data'].get('mode','ratio'),'result_directory':row.get('result_directory','')}
    result['Axis_unit']=unit(cfg)
    if ok and 'prior_score' in row:
        result.update(Prior_score=float(row['prior_score']),Spectral_score=float(row['spectral_score']))
        for key,value in row.items():
            if key.startswith(('rate_', 'candidate_')) and value!='':
                result[key]=float(value)
    result.update(dict.fromkeys(cols))
    dist=cfg.get('thickness_distribution',{})
    if dist.get('enabled'):
        result['thickness_sigma_nm']=float(row.get('thickness_sigma_nm',dist.get('sigma_nm',0))) if ok else None
    if mode=='gaussian':
        result['Gaussian_sigma_nm']=None
    for i,l in enumerate(cfg['layers'][1:],2):
        if l.get('interface_ema',{}).get('enabled'):
            result[f'interface_{i}_nm']=None
    if not ok:
        return result
    result.update({k:float(row[k]) for k in cols})
    rmse=float(row[metric])
    result.update(Thickness_nm=result[cols[0]],RMSE=rmse,Objective_Value=rmse**2,Optimization_Success=True)
    for i,l in enumerate(cfg['layers'][1:],2):
        k=f'interface_{i}_nm'
        if k in result:
            result[k]=float(row.get(k,l['interface_ema']['value_nm']))
    if mode in ('ema','gaussian'):
        field='EMA_Roughness_nm' if mode=='ema' else 'Gaussian_sigma_nm'
        result[field]=float(row.get('roughness_nm',cfg['roughness'].get('value_nm',0)))
    if 'boundary_parameters' in row:
        hits=row['boundary_parameters']
        result['Boundary_Parameters']=hits
        result['Boundary_Hit']=bool(hits)
        result['Optimization_Success']=row.get('optimization_success',True)
        result['Objective_Value']=float(row.get('objective_mse',rmse**2))
    else:
        # Legacy summaries stored detailed diagnostics only in each fit folder.
        report=Path(result['result_directory'])/'fit_result.json'
        if result['result_directory'] and report.is_file():
            r=json.loads(report.read_text(encoding='utf8'))
            result['Objective_Value']=r.get('objective_mse',rmse**2)
            result['Optimization_Success']=r.get('optimizer_converged',True)
            if 'boundary_hits' in r:
                result['Boundary_Parameters']=', '.join(r['boundary_hits'])
                result['Boundary_Hit']=bool(r['boundary_hits'])
        if result['Boundary_Hit'] is None and 'warnings' in row:
            result['Boundary_Hit']='near a bound' in str(row['warnings'])
    return result


def history(root):
    root=Path(root)
    cfg=json.loads((root/'config_used.json').read_text(encoding='utf-8-sig'))
    df=pd.read_csv(root/'thickness_vs_time.csv',keep_default_na=False,dtype=str)
    rows=[]
    for row in df.to_dict('records'):
        if row.get('optimization_success') in ('True','False',''):
            row['optimization_success']={'True':True,'False':False,'':None}[row['optimization_success']]
        if row.get('result_directory'):
            folder=Path(row['result_directory'])
            local=root/folder.parent.name/folder.name
            if local.is_dir():
                row['result_directory']=str(local)
        rows.append(point(cfg,row))
    return cfg,sorted(rows,key=lambda r:r['Time_s'])


def fmt(value):
    return '—' if value is None else f'{value:.8g}'


class Evolution:
    def __init__(self,app,bar):
        self.app=app
        self.fig,self.canvas,self.nav=app.plots[4]
        self.pending=None
        self.menu=ttk.Menubutton(bar,text='Layers ▾')
        self.menu.pack(side='left')
        self.layers=tk.Menu(self.menu,tearoff=False)
        self.menu.configure(menu=self.layers)
        ttk.Label(bar,text='  Reference (nm)').pack(side='left')
        self.reference=tk.StringVar()
        ttk.Entry(bar,width=9,textvariable=self.reference).pack(side='left')
        ttk.Button(bar,text='Apply',command=self.rebuild).pack(side='left')
        ttk.Button(bar,text='Axis ranges…',command=self.ranges).pack(side='left')
        ttk.Button(bar,text='Auto',command=self.auto).pack(side='left')
        self.info=tk.StringVar()
        ttk.Label(bar.master,textvariable=self.info,style='Section.TLabel',wraplength=840,padding=4).pack(
            before=self.canvas.get_tk_widget(),fill='x')
        self.canvas.mpl_connect('motion_notify_event',self.hover)
        self.canvas.mpl_connect('button_press_event',self.click)
        self.reset()

    def reset(self,cfg=None):
        if self.pending:
            self.app.root.after_cancel(self.pending)
        self.pending=None
        self.rows=[]
        self.times=np.array([])
        self.cfg=cfg
        self.limits={}
        self.reference.set('')
        self.axes={}
        self.layers.delete(0,'end')
        self.app.blank(4)
        self.info.set('Run a series or use Open Series Results to view a saved run.')
        if cfg is None:
            return
        self.visible={}
        for key in keys(cfg):
            v=tk.BooleanVar(value=True)
            self.visible[key]=v
            self.layers.add_checkbutton(label=key,variable=v,command=self.rebuild)
        self.rebuild()

    def append(self,record):
        self.rows.append(record)
        self.app.files[4]=True
        if self.pending is None:
            self.pending=self.app.root.after(300,self.refresh)

    def rebuild(self):
        if self.cfg is None:
            return
        ref=self.reference.get().strip()
        if ref and (not math.isfinite(float(ref)) or float(ref)<0):
            raise ValueError('Reference must be a finite nonnegative thickness')
        self.fig.clear()
        self.nav.update()
        mode=self.cfg.get('roughness',{}).get('mode','none')
        fields={'Film Thickness (nm)':[k for k,v in self.visible.items() if v.get()],'RMSE':['RMSE']}
        if mode=='ema':
            fields['EMA thickness (nm)']=['EMA_Roughness_nm']
        elif mode=='gaussian':
            fields['Grading σ (nm)']=['Gaussian_sigma_nm']
        if self.cfg.get('thickness_distribution',{}).get('enabled'):
            fields['Spread σ (nm)']=['thickness_sigma_nm']
        for i,l in enumerate(self.cfg['layers'][1:],2):
            if l.get('interface_ema',{}).get('enabled'):
                fields.setdefault('EMA thickness (nm)',[]).append(f'interface_{i}_nm')
        axes=self.fig.subplots(len(fields),1,sharex=True,gridspec_kw={'height_ratios':[2]+[1]*(len(fields)-1)})
        self.axes=dict(zip(fields,axes))
        self.lines={}
        self.candidate_lines={}
        self.failed=[]
        self.count=self.fig.suptitle('',fontsize=10)
        for (label,columns),ax in zip(fields.items(),axes):
            ax.set_ylabel(label,fontsize=9)
            ax.grid(alpha=.22)
            for k in columns:
                color=f'C{keys(self.cfg).index(k)%10}' if k in self.visible else None
                curve,=ax.plot([],[],'o-',ms=3,lw=1.2,label=k,color=color)
                hit,=ax.plot([],[],'D',ms=6,color='#dc7300',mec='#823900',zorder=4)
                self.lines[k]=(curve,hit)
                if k in self.visible and options(self.cfg).get('mode') in ('joint','sequential'):
                    alt,=ax.plot([],[],marker='x',ls='',ms=7,mew=1.5,color='#b24516')
                    self.candidate_lines[k]=alt
            failed,=ax.plot([],[],'x',transform=ax.get_xaxis_transform(),color='#be163c',ms=7,mew=2)
            self.failed.append(failed)
            if len(columns)>1 and ax!=axes[0]:
                ax.legend(fontsize=8)
        if ref:
            axes[0].axhline(float(ref),ls='--',color='#7345ae',label=f'Ref {ref} nm')
        markers=[Line2D([],[],ls='',marker=m,color=c,label=l) for m,c,l in
                 [('D','#dc7300','Boundary'),('x','#be163c','Failed · no value')]]
        if self.candidate_lines:
            markers.append(Line2D([],[],ls='',marker='x',color='#b24516',label='Spectral choice (>0.1 nm change)'))
        axes[0].legend(handles=axes[0].get_legend_handles_labels()[0]+markers,fontsize=8,ncol=3)
        axes[-1].set_xlabel(axis_label(self.cfg))
        self.refresh()

    def refresh(self):
        if self.pending:
            self.app.root.after_cancel(self.pending)
            self.pending=None
        if not self.rows:
            return
        df=pd.DataFrame(self.rows)
        self.times=t=df.Time_s.to_numpy(float)
        fail=df.Optimization_Success.eq(False).to_numpy()
        hit=df.Boundary_Hit.eq(True).to_numpy()
        for k,(curve,boundary) in self.lines.items():
            y=df[k].to_numpy(float)
            curve.set_data(t,y)
            boundary.set_data(t[hit],y[hit])
        for k,line in self.candidate_lines.items():
            if 'candidate_'+k in df:
                alt=df['candidate_'+k].to_numpy(float)
                changed=np.abs(alt-df[k].to_numpy(float))>0.1
                line.set_data(t[changed],alt[changed])
        for line in self.failed:
            line.set_data(t[fail],np.full(fail.sum(),.05))
        for name,ax in self.axes.items():
            ax.relim()
            ax.autoscale_view()
            if name in self.limits:
                ax.set_ylim(*self.limits[name])
            if axis_label(self.cfg) in self.limits:
                ax.set_xlim(*self.limits[axis_label(self.cfg)])
        mode=options(self.cfg).get('mode','independent')
        prefix=mode.title()+' MAP   ·   ' if mode in ('sequential','joint') else ''
        self.count.set_text(prefix+f"{len(t)} frames   /   {fail.sum()} failed   /   {hit.sum()} boundary   ·   {df.Objective.iloc[0]} · MSE")
        rates=[f"{name[5:]} = {df[name].dropna().iloc[0]:.5g} / {unit(self.cfg)}" for name in df if name.startswith('rate_') and df[name].notna().any()]
        self.info.set(('Loss rates (+ decrease)   '+ '   |   '.join(rates)) if rates else 'Hover for values · click a successful time to inspect its saved spectrum')
        self.canvas.draw_idle()

    def auto(self):
        self.limits={}
        self.rebuild()

    def ranges(self):
        if not self.axes:
            return
        win=tk.Toplevel(self.app.root)
        win.title('Axis ranges · blank for auto')
        fields={}
        for i,k in enumerate([axis_label(self.cfg),*self.axes]):
            ttk.Label(win,text=k).grid(row=i,column=0,padx=8,pady=4)
            fields[k]=[tk.StringVar(value=v) for v in self.limits.get(k,('',''))]
            for j,var in enumerate(fields[k],1):
                ttk.Entry(win,textvariable=var,width=11).grid(row=i,column=j,padx=4)
        def apply():
            bounds={}
            for k,(lo,hi) in fields.items():
                if lo.get() or hi.get():
                    a,b=float(lo.get()),float(hi.get())
                    if not math.isfinite(a) or not math.isfinite(b) or a>=b:
                        raise ValueError(f'Invalid min/max: {k}')
                    bounds[k]=(a,b)
            self.limits=bounds
            self.rebuild()
            win.destroy()
        ttk.Button(win,text='Apply min / max',command=apply).grid(row=len(fields),column=1,columnspan=2)

    def hover(self,event):
        if event.inaxes not in self.axes.values() or event.xdata is None or not len(self.times):
            return
        i=int(np.argmin(abs(self.times-event.xdata)))
        row=self.rows[i]
        fields=list(self.lines)
        if 'EMA_Roughness_nm' not in fields and 'Gaussian_sigma_nm' not in fields:
            fields.append('EMA_Roughness_nm')
        values=[f"{row['Time_s']} {unit(self.cfg)}"]+[f'{k}: {fmt(row[k])}' for k in fields]
        if 'Prior_score' in row:
            values.append('Prior score '+fmt(row['Prior_score']))
            for key in self.candidate_lines:
                if 'candidate_'+key in row and abs(row['candidate_'+key]-row[key])>0.1:
                    values.append(f'Spectral {key} = {fmt(row["candidate_"+key])}')
        if row['Error']:
            values.append('Failed: '+row['Error'][:130])
        if row['Boundary_Hit']:
            values.append('Boundary '+row['Boundary_Parameters'])
        self.info.set('   |   '.join(values))
        return i

    def click(self,event):
        if event.button!=1 or self.nav.mode:
            return
        i=self.hover(event)
        if i is None:
            return
        row=self.rows[i]
        if row['Optimization_Success'] is False:
            return
        self.app.inspect_point(i,row)

    def export(self):
        name=filedialog.asksaveasfilename(initialfile='thickness_evolution.csv',defaultextension='.csv',
                                         filetypes=[('CSV','*.csv')])
        if name:
            df=pd.DataFrame(self.rows).drop(columns='result_directory')
            if unit(self.cfg)!='s':
                df=df.rename(columns={'Time_s':'Axis_value'})
            df.to_csv(name,index=False,mode='x',encoding='utf-8-sig')

