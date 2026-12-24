from datetime import datetime
from pathlib import Path
import json
import os
import queue
import shutil
import subprocess
import sys
import threading
import tkinter as tk
from tkinter import ttk, filedialog, messagebox
from tkinter.scrolledtext import ScrolledText
from copy import deepcopy
import pandas as pd
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from matplotlib.figure import Figure
from fit_settings import Settings, line, button
from fit_diagnostics import parameters, layer_key
from thickness_evolution import Evolution
from temporal_ui import open_dialog
from materials import local_path

ROOT=Path(__file__).resolve().parent


def absolute_config(cfg, base):
    cfg=deepcopy(cfg)
    for spec in [*cfg['data'].values(),*cfg['materials'].values(),cfg.get('time_series')]:
        if isinstance(spec,dict) and spec.get('path'):
            spec['path']=str((base/local_path(spec['path'])).resolve())
    cfg['output_directory']=str((base/local_path(cfg.get('output_directory','results'))).resolve())
    return cfg


def box(parent, text, initial, width=8, choices=None):
    if text:
        ttk.Label(parent,text=text).pack(side='left',padx=(5,2))
    v=tk.StringVar(value=initial)
    widget=(ttk.Entry(parent,textvariable=v,width=width) if choices is None else
            ttk.Combobox(parent,textvariable=v,width=width,state='readonly',values=choices))
    widget.pack(side='left',padx=2)
    return v


def table(parent, labels):
    wrap=ttk.Frame(parent)
    wrap.pack(fill='both',expand=True)
    tree=ttk.Treeview(wrap,columns=labels,show='headings',height=4)
    for i,label in enumerate(labels):
        tree.heading(label,text=label)
        tree.column(label,width=170 if not i else 110,anchor='center')
    bar=ttk.Scrollbar(wrap,command=tree.yview)
    bar.pack(side='right',fill='y')
    tree.configure(yscrollcommand=bar.set)
    tree.pack(fill='both',expand=True)
    tree.tag_configure('hit',foreground='#942400',background='#ffdfc4')
    return tree


def fmt(x):
    return f'{x:.8g}' if isinstance(x,float) else str(x)


class FitApp:
    def __init__(self,root):
        self.root=root
        root.title('Reflectance Fit   /   Spectral analysis')
        root.geometry(f'{min(1530,root.winfo_screenwidth()-35)}x{min(970,root.winfo_screenheight()-90)}')
        root.report_callback_exception=lambda cls,e,t: messagebox.showerror('Reflectance Fit',str(e),parent=root)
        root.protocol('WM_DELETE_WINDOW',self.close)
        style=ttk.Style()
        style.theme_use('clam')
        style.configure('.',font=('Segoe UI',10),background='#f5f8fa',foreground='#142f45',
                        fieldbackground='white',selectbackground='#006861',selectforeground='white')
        style.configure('Section.TLabel',background='#dcebea',foreground='#005650',font=('Segoe UI',10,'bold'))
        style.configure('TButton',padding=(7,4))
        style.configure('Run.TButton',background='#006862',foreground='white')
        style.map('Run.TButton',background=[('active','#00524c')])
        style.configure('TNotebook.Tab',padding=(9,6))
        style.map('TNotebook.Tab',background=[('selected','#d4eae9')])
        self.events=queue.Queue()
        self.task=None
        self.folder=None
        self.base=ROOT
        self.frames={}
        self.scans={}
        self.files={}
        bar=line(root)
        button(bar,'Load Configuration',self.load)
        button(bar,'Save Configuration',self.save)
        button(bar,'Single',lambda:self.load_path(ROOT/'config_single.json'))
        button(bar,'Series',lambda:self.load_path(ROOT/'config_series.json'))
        button(bar,'Open Series Results',self.open_series)
        button(bar,'Film Stack',self.show_stack)
        button(bar,'JSON',lambda:self.editor.edit())
        bar=line(root)
        button(bar,'Run Fit',self.run).configure(style='Run.TButton')
        button(bar,'Cancel',self.stop)
        button(bar,'Temporal settings',lambda:open_dialog(self.editor))
        button(bar,'Export Figure',self.figure_export)
        button(bar,'Export CSV',self.csv_export)
        button(bar,'Results',lambda:os.startfile(self.output) if self.folder else None)
        button(bar,'Help',self.help)
        status=line(root)
        self.progress=ttk.Progressbar(status,mode='indeterminate',length=110)
        self.progress.pack(side='left',padx=8)
        self.status=tk.StringVar()
        ttk.Label(status,textvariable=self.status).pack(side='left')
        main=ttk.Panedwindow(root,orient='horizontal')
        main.pack(fill='both',expand=True)
        left=ttk.Frame(main)
        main.add(left,weight=0)
        self.editor=Settings(left)
        self.editor.get_base=lambda:self.base
        self.editor.on_stack=self.stack_changed
        self.editor.on_apply=self.display
        self.editor.on_config=self.config
        self.editor.is_running=lambda: self.task is not None
        right=ttk.Frame(main,padding=5)
        main.add(right,weight=1)
        row=line(right)
        self.frame=ttk.Combobox(row,state='readonly',width=15)
        self.frame.pack(side='left')
        self.frame.bind('<<ComboboxSelected>>',self.select_frame)
        ttk.Label(row,text='   Scan / compare layer ').pack(side='left')
        self.layer=ttk.Combobox(row,state='readonly',width=16)
        self.layer.pack(side='left')
        self.layer.bind('<<ComboboxSelected>>',self.layer_changed)
        self.ref=box(row,'Reference nm','',9)
        self.summary=tk.StringVar()
        ttk.Label(right,textvariable=self.summary,style='Section.TLabel',padding=5,wraplength=900).pack(fill='x')
        split=ttk.Panedwindow(right,orient='vertical')
        split.pack(fill='both',expand=True)
        self.tabs=ttk.Notebook(split)
        split.add(self.tabs,weight=4)
        self.plots=[]
        self.controls=[]
        for title in ['Intensity Fit','Reflectance Comparison','Thickness RMSE Scan','Fixed Thickness Comparison','Thickness Evolution']:
            page=ttk.Frame(self.tabs)
            self.tabs.add(page,text=title)
            self.controls.append(line(page))
            fig=Figure(figsize=(7,3.2),dpi=100,layout='constrained')
            canvas=FigureCanvasTkAgg(fig,master=page)
            nav=NavigationToolbar2Tk(canvas,page,pack_toolbar=False)
            nav.pack(side='bottom',fill='x')
            canvas.get_tk_widget().pack(fill='both',expand=True)
            self.plots.append((fig,canvas,nav))
        bar=self.controls[0]
        self.reslim=box(bar,'Residual ± (blank = auto)','')
        button(bar,'Apply',self.plot_fit)
        button(bar,'Run Fit',self.run)
        bar=self.controls[1]
        self.threshold=box(bar,'Display ref. min','1e-9')
        self.span=box(bar,'Range','Fit',10,['Fit','Full overlap'])
        button(bar,'Update R',lambda:self.start('reflect'))
        self.note=tk.StringVar()
        ttk.Label(bar.master,textvariable=self.note,wraplength=800,foreground='#884211').pack(before=self.plots[1][1].get_tk_widget(),fill='x')
        bar=self.controls[2]
        self.grid=[box(bar,k,v,7) for k,v in [('Min nm',100),('Max',700),('Step',0.5)]]
        self.mode=box(bar,'','Fixed',7,['Fixed','Profile'])
        self.axis=box(bar,'','Linear',7,['Linear','Log'])
        row=ttk.Frame(bar.master)
        row.pack(before=self.plots[2][1].get_tk_widget(),fill='x')
        button(row,'Run Thickness Scan',lambda:self.start('scan'))
        button(row,'Cancel Scan',self.stop)
        button(row,'Redraw / reference',self.plot_scan)
        bar=self.controls[3]
        self.ds=box(bar,'nm','',23)
        button(bar,'+ Fitted',lambda:self.add_d(self.current_d()))
        button(bar,'+ Reference',lambda:self.add_d(float(self.ref.get())))
        self.view=box(bar,'','Intensity',12,['Intensity','Reflectance','Residual'])
        row=ttk.Frame(bar.master)
        row.pack(before=self.plots[3][1].get_tk_widget(),fill='x')
        button(row,'Compare Fixed Thickness',lambda:self.start('compare'))
        ttk.Label(row,text='Edit comma-separated list above · R mask from Comparison tab').pack(side='left')
        self.fixed=tk.StringVar()
        ttk.Label(bar.master,textvariable=self.fixed,wraplength=850).pack(before=self.plots[3][1].get_tk_widget(),fill='x')
        self.bottom=ttk.Notebook(split)
        split.add(self.bottom,weight=1)
        pages=[]
        for title in ['Fit Results Table','Candidate metrics','Log / exclusions','Fit snapshot JSON']:
            page=ttk.Frame(self.bottom)
            self.bottom.add(page,text=title)
            pages.append(page)
        self.results=table(pages[0],['Parameter','Initial','Result','Lower','Upper','State','Boundary'])
        self.metrics=table(pages[1],['Thickness nm','Surface nm','I RMSE','R RMSE','Objective MSE','Spread σ nm'])
        self.log=ScrolledText(pages[2],height=6,wrap='word',font=('Consolas',10))
        self.log.pack(fill='both',expand=True)
        self.details=ScrolledText(pages[3],height=6,font=('Consolas',10),state='disabled')
        self.details.pack(fill='both',expand=True)
        self.evolution=Evolution(self,self.controls[4])
        self.load_path(ROOT/'config_series.json')
        self.poll_timer=root.after(80,self.poll)

    def show_stack(self):
        self.root.update_idletasks()
        editor=self.editor
        editor.canvas.yview_moveto(max(0,editor.stack.winfo_y()-46)/max(1,editor.panel.winfo_height()))
        editor.stack.material_box.focus_set()

    def stack_changed(self,force=False):
        # Diagnostics must stay bound to the fitted snapshot until the next fit.
        if not force and (self.folder or self.task or self.evolution.rows):
            return
        labels=[f'{i+1} · {film.name.get()}' for i,film in enumerate(self.editor.stack.films)]
        if tuple(labels)!=tuple(self.layer.cget('values')):
            index=self.layer.current()
            self.layer.configure(values=labels)
            self.layer.current(max(0,min(index,len(labels)-1)))

    def help(self):
        win=tk.Toplevel(self.root)
        win.title('Reflectance Fit · 操作说明')
        content=ScrolledText(win,font=('Microsoft YaHei UI',10),wrap='word',width=90,height=32)
        content.pack(fill='both',expand=True)
        for name in ['README.md','docs/README_temporal.md','docs/README_distribution.md',
                     'docs/README_fit_diagnostics.md','docs/README_diagnostics.md']:
            content.insert('end',(ROOT/name).read_text(encoding='utf-8-sig')+'\n\n')
        content.configure(state='disabled')

    def load_path(self,path):
        cfg=json.loads(path.read_text(encoding='utf-8-sig'))
        self.base=path.parent
        self.display(cfg)
        self.status.set(f'{path.name}    /    Select sample and reference files before fitting.')

    def display(self,cfg):
        self.editor.display(cfg)
        d=cfg.get('diagnostics',{})
        for k,v in self.options().items():
            v.set(d.get(k,self.defaults()[k]))
        self.threshold.set(d.get('display_threshold',cfg['data'].get('min_baseline_intensity',1e-9)))
        self.editor.fit_threshold.trace_add('write',lambda *_:self.threshold.set(self.editor.fit_threshold.get()))
        self.layer.configure(values=[f"{i+1} · {l['material']}" for i,l in enumerate(cfg['layers'])])
        self.layer.current(max(0,min(int(d.get('layer',0)),len(cfg['layers'])-1)))
        self.clear()
        self.status.set('Configuration loaded')

    def options(self):
        return dict(reference_nm=self.ref,minimum=self.grid[0],maximum=self.grid[1],step=self.grid[2],
                    scale=self.axis,scan=self.mode,candidates=self.ds,view=self.view,range=self.span,
                    residual=self.reslim,display_threshold=self.threshold)

    def defaults(self):
        return dict(reference_nm='',minimum='100',maximum='700',step='0.5',scale='Linear',scan='Fixed',
                    candidates='',view='Intensity',range='Fit',residual='',display_threshold='1e-9')

    def config(self):
        cfg=absolute_config(self.editor.config(),self.base)
        index=max(0,min(self.layer.current(),len(cfg['layers'])-1))
        cfg.setdefault('diagnostics',{}).update({k:v.get() for k,v in self.options().items()},layer=index)
        return cfg

    def load(self):
        name=filedialog.askopenfilename(initialdir=self.base,filetypes=[('JSON','*.json')])
        if name:
            self.load_path(Path(name))

    def save(self):
        cfg=self.config()
        name=filedialog.asksaveasfilename(initialdir=self.base,defaultextension='.json',filetypes=[('JSON','*.json')])
        if name:
            if Path(name).suffix.lower()!='.json':
                raise ValueError('Use .json')
            Path(name).write_text(json.dumps(cfg,ensure_ascii=False,indent=2),encoding='utf8')
            self.status.set('Saved '+name)

    def clear(self):
        self.stop()
        self.folder=None
        self.frames={}
        self.frame.configure(values=[])
        self.frame.set('')
        self.summary.set('Run Fit to create a snapshot. Diagnostics use that snapshot until the next fit.')
        self.note.set('')
        self.files.clear()
        self.evolution.reset()
        self.results.delete(*self.results.get_children())
        self.details.configure(state='normal')
        self.details.delete('1.0','end')
        self.details.configure(state='disabled')
        self.layer_changed()
        for i in (0,1):
            self.blank(i)

    def blank(self,i):
        fig,canvas,nav=self.plots[i]
        fig.clear()
        nav.update()
        canvas.draw_idle()
        self.files.pop(i,None)

    def layer_changed(self,event=None):
        self.scans.clear()
        self.metrics.delete(*self.metrics.get_children())
        for i in (2,3):
            self.blank(i)
        self.fixed.set('')
        if self.folder:
            key=layer_key(self.snapshot,self.layer.current())
            self.fixed.set('Held at fit: '+', '.join(f'{k}={fmt(v)}' for k,v in self.values.items() if k!=key))

    def current_d(self):
        if not self.folder:
            raise ValueError('Run Fit first')
        return self.values[layer_key(self.snapshot,self.layer.current())]

    def add_d(self,value):
        self.ds.set((self.ds.get().strip(', ') + ', '+str(value)).strip(', '))

    def run(self):
        self.start('fit')

    def open_series(self):
        path=filedialog.askopenfilename(initialdir=ROOT/'results',title='Open saved thickness_vs_time.csv',
                                        filetypes=[('Series summary','thickness_vs_time.csv')])
        if path:
            self.start('history',Path(path).parent)

    def start(self,action,history_root=None):
        if self.task:
            raise ValueError('Cancel or wait for the running task')
        if action not in ('fit','history') and not self.folder:
            raise ValueError('Run Fit first')
        job=dict(action=action,id=action+'_'+datetime.now().strftime('%Y%m%d_%H%M%S_%f'),
                 base=str(ROOT),layer=self.layer.current())
        if action=='history':
            job['folder']=str(history_root)
            self.clear()
            self.tabs.select(4)
        elif action=='fit':
            self.stack_changed(force=True)
            job['layer']=self.layer.current()
            job['cfg']=self.config()
            if 'time_series' in job['cfg']:
                from temporal_settings import configure, specs
                resolved=configure(job['cfg'])
                before=[obj.get('fit',default) for _,obj,_,default in specs(job['cfg'])]
                after=[obj.get('fit',default) for _,obj,_,default in specs(resolved)]
                if before!=after:
                    raise ValueError('Fit flags changed. Review Temporal settings and click Apply before running MAP.')
                job['cfg']=resolved
            reference=self.evolution.reference.get()
            self.clear()
            if 'time_series' in job['cfg']:
                self.evolution.reset(job['cfg'])
                self.evolution.reference.set(reference)
                self.evolution.rebuild()
                self.tabs.select(4)
            else:
                self.tabs.select(0)
        else:
            job.update(folder=str(self.folder),threshold=float(self.threshold.get()),full=self.span.get()!='Fit',
                       objective=self.objective,frame=self.frame.get(),reference_nm=self.ref.get())
            if action=='scan':
                job.update(range=[float(v.get()) for v in self.grid],profile=self.mode.get()=='Profile')
                if self.ref.get():
                    float(self.ref.get())
            if action=='compare':
                job.update(candidates=list(dict.fromkeys(float(x) for x in self.ds.get().replace('，',',').split(',') if x.strip())),
                           view=self.view.get())
                if self.snapshot['data'].get('mode')=='absolute_reflectance' and job['view']=='Intensity':
                    raise ValueError('Absolute input has no intensity. Choose Reflectance or Residual.')
            if action=='compare':
                self.blank(3)
                self.metrics.delete(*self.metrics.get_children())
            elif action=='reflect':
                self.blank(1)
                self.note.set('Computing reference correction…')
            self.tabs.select({'reflect':1,'scan':2,'compare':3}[action])
        path=ROOT/'run_configs'/(job['id']+'.job')
        path.parent.mkdir(exist_ok=True)
        path.write_text(json.dumps(job,allow_nan=False),encoding='utf8')
        if action=='fit':
            path.with_suffix('.json').write_text(json.dumps(job['cfg'],indent=2,ensure_ascii=False),encoding='utf8')
        proc=subprocess.Popen([sys.executable,'-u',str(ROOT/'fit_worker.py'),str(path)],cwd=ROOT,
                stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,encoding='utf8',errors='replace',
                env=dict(os.environ,PYTHONUTF8='1',MPLBACKEND='Agg'),creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
        self.task=proc
        self.status.set('Running: '+action)
        self.progress.start()
        self.layer.configure(state='disabled')
        self.frame.configure(state='disabled')
        self.log.insert('end','\n'+job['id']+'\n')
        def read():
            for msg in proc.stdout:
                self.events.put((proc,msg))
            proc.stdout.close()
            code=proc.wait()
            done=path.with_suffix('.done')
            try:
                payload=json.loads(done.read_text(encoding='utf8')) if code==0 else None
                self.events.put((proc,(job,payload)))
            finally:
                for file in [path,done]:
                    file.unlink(missing_ok=True)
        threading.Thread(target=read,daemon=True).start()

    def stop(self):
        if self.task and self.task.poll() is None:
            self.task.terminate()
            self.status.set('Cancelled · partial files may remain')
            if 1 not in self.files:
                self.note.set('No current comparison. Use Update R.')
        self.task=None
        self.progress.stop()
        self.layer.configure(state='readonly')
        self.frame.configure(state='readonly')

    def close(self):
        self.root.after_cancel(self.poll_timer)
        if self.evolution.pending:
            self.root.after_cancel(self.evolution.pending)
        self.stop()
        self.root.update_idletasks()
        self.root.destroy()

    def poll(self):
        self.poll_timer=self.root.after(80,self.poll)
        for _ in range(100):
            try:
                proc,item=self.events.get_nowait()
            except queue.Empty:
                break
            if proc is not self.task:
                continue
            if isinstance(item,str):
                if item.startswith('@EVOLUTION '):
                    self.evolution.append(json.loads(item.split(' ',1)[1]))
                    continue
                self.log.insert('end',item)
                self.log.see('end')
                self.status.set(item.strip()[:105])
            else:
                self.stop()
                job,result=item
                if not result:
                    self.status.set('Task failed · see log')
                    if 1 not in self.files:
                        self.note.set('No current comparison. Check the log.')
                    self.bottom.select(2)
                else:
                    self.finish(job,result)

    def finish(self,job,result):
        action=job['action']
        self.status.set('Completed: '+action+'    /    Diagnostics use the last fit snapshot')
        if action=='history' or (action=='fit' and 'time_series' in job['cfg']):
            self.output=Path(result['root'])
            if action=='history':
                self.evolution.reset(result['cfg'])
                for row in result['rows']:
                    self.evolution.append(row)
            self.evolution.refresh()
            self.frames={self.frame_name(i,r):r['result_directory'] for i,r in enumerate(self.evolution.rows)
                         if r['result_directory'] and r['Optimization_Success'] is not False}
            self.frame.configure(values=list(self.frames))
            if self.frames:
                selected=self.frame.get()
                self.frame.current(list(self.frames).index(selected) if selected in self.frames else 0)
                self.folder=Path(self.frames[self.frame.get()])
                if (self.folder/'fit_spectrum.csv').is_file():
                    self.select_frame(preview=True)
                else:
                    self.folder=None
            self.tabs.select(4)
            self.status.set(f'Series: {self.output.name}   ·   {len(self.frames)}/{len(self.evolution.rows)} saved spectra   ·   Click a point for its spectrum')
            return
        if action=='fit':
            self.output=Path(result['root'])
            self.frames=result['frames']
            self.frame.configure(values=list(self.frames))
            self.frame.current(0)
            self.select_frame()
            return
        dest=Path(result['dest'])
        (dest/'settings.json').write_text(json.dumps(job,indent=2),encoding='utf8')
        if action=='scan':
            name='Profile' if job['profile'] else 'Fixed'
            self.files[2]=dest/'scan.csv'
            self.scans[name]=pd.read_csv(self.files[2])
            self.plot_scan()
        elif action=='compare':
            self.files[3]=dest/'curves.csv'
            self.plot_candidates(job,dest)
        else:
            self.files[1]=dest/'curves.csv'
            self.plot_reflect(job,result['note'])

    @staticmethod
    def frame_name(i,row):
        return f"{row['Time_s']} {row.get('Axis_unit','s')}  [{i+1}]"

    def inspect_point(self,i,row):
        if self.task and self.layer.instate(['disabled']) and self.frame.cget('values'):
            self.evolution.info.set('Finish or cancel the current diagnostic before changing frames.')
            return
        folder=Path(row['result_directory'])
        if not row['result_directory'] or not (folder/'fit_spectrum.csv').is_file():
            self.evolution.info.set('Saved frame spectrum unavailable · '+str(folder))
            return
        name=self.frame_name(i,row)
        self.frames[name]=str(folder)
        self.frame.set(name)
        self.select_frame(preview=True)

    def select_frame(self,event=None,preview=False):
        self.folder=Path(self.frames[self.frame.get()])
        self.snapshot=cfg=json.loads((self.folder/'config_used.json').read_text(encoding='utf8'))
        self.report=r=json.loads((self.folder/'fit_result.json').read_text(encoding='utf8'))
        self.objective=r['fitting_mode']
        self.files[0]=self.folder/'fit_spectrum.csv'
        self.results.delete(*self.results.get_children())
        self.values={}
        rows=parameters(cfg,r)
        if not (self.folder/'parameter_table.csv').exists() and not self.evolution.rows:
            pd.DataFrame(rows,columns=['Parameter','Initial','Result','Lower','Upper','State','Boundary']).to_csv(
                self.folder/'parameter_table.csv',index=False)
        if self.evolution.rows:
            self.layer.configure(values=[f"{i+1} · {l['material']}" for i,l in enumerate(cfg['layers'])])
            if self.layer.current()<0:
                self.layer.current(0)
        r.setdefault('boundary_hits',[])
        r.setdefault('termination','Saved result')
        if 'actual_range_nm' not in r:
            wave=pd.read_csv(self.files[0]).iloc[:,0]
            r.update(actual_range_nm=[wave.min(),wave.max()],points=len(wave))
        r.setdefault('nrmse_range',None)
        rough=cfg.get('roughness',{}).get('mode','none')
        for row in rows:
            self.values[row[0]]=row[2]
            if row[0]=='roughness_nm':
                row[0]='EMA thickness nm' if rough=='ema' else 'Grading σ nm'
            if row[0]=='thickness_sigma_nm':
                row[0]='Spread σ nm'
            self.results.insert('','end',values=list(map(fmt,row)),tags=('hit',) if row[-1] else ())
        self.layer_changed()
        self.blank(1)
        self.note.set('')
        self.bottom.select(0)
        self.details.configure(state='normal')
        self.details.delete('1.0','end')
        self.details.insert('1.0',json.dumps([cfg,r],indent=2,ensure_ascii=False))
        self.details.configure(state='disabled')
        bulk=sum(self.values[layer_key(cfg,i)] for i in range(len(cfg['layers'])))
        surface=self.values.get('roughness_nm',0)
        total=bulk+sum(v for k,v in self.values.items() if k.startswith('interface_'))+surface*(3 if rough=='gaussian' else 1)
        rmse=next(v for k,v in r.items() if k.startswith('rmse_'))
        a,b=r['actual_range_nm']
        success='fixed only' if r['optimizer_converged'] is None else str(r['optimizer_converged'])
        label=f"{rough} {surface:.6g} nm"
        if 'thickness_sigma_nm' in self.values:
            sigma=self.values['thickness_sigma_nm']
            label=f"Spread σ {sigma:.6g} nm"
            if self.values[layer_key(cfg,0)] < 3*sigma:
                label+=' (truncated at 0)'
        self.summary.set(f"{self.objective}   ·   {a:g}–{b:g} nm   /   {r['points']} points   ·   RMSE {rmse:.6g}   ·   NRMSE (range) {fmt(r['nrmse_range'])}   ·   Success {success}   ·   Bounds: {', '.join(r['boundary_hits']) or 'clear'}\n"
                         f"Bulk Σ {bulk:.6g} nm   ·   {label}   ·   Stack {total:.6g} nm   |   {r['termination']}")
        self.plot_fit()
        if not preview:
            self.start('reflect')
        else:
            self.note.set('Saved spectrum · click Update R for reference comparison.')
        self.tabs.select(0)

    def axes(self,i,title,pair=True):
        fig,canvas,nav=self.plots[i]
        fig.clear()
        nav.update()
        if 'thickness_sigma_nm' in self.values:
            title += ' · Thickness distribution'
        fig.suptitle(f'{title}   /   Objective: {self.objective} · unweighted MSE',fontsize=11)
        if pair:
            a,b=fig.subplots(2,1,sharex=True,gridspec_kw={'height_ratios':[2,1]})
            b.axhline(0,color='#637786',lw=0.8)
            b.set_ylabel('Model − measured')
            b.set_xlabel('Wavelength (nm)')
            return a,b
        return fig.subplots()

    def render(self,i):
        fig,canvas,nav=self.plots[i]
        for ax in fig.axes:
            ax.grid(alpha=0.2)
            if ax.get_legend_handles_labels()[1]:
                ax.legend(fontsize=8,loc='best',framealpha=.93)
        canvas.draw_idle()

    def plot_fit(self):
        if 0 not in self.files:
            return
        df=pd.read_csv(self.files[0])
        a,b=self.axes(0,'Fit · '+self.frame.get())
        x,y,z,e=[df[c] for c in df]
        a.plot(x,y,'.',ms=3,label='Measured',color='#187b84')
        a.plot(x,z,lw=1.4,label='Fitted',color='#cd512b')
        a.set_ylabel({'ratio':'Intensity ratio','intensity':'CCD counts / ms'}.get(self.objective,'Reflectance'))
        b.plot(x,e,color='#135679',lw=1)
        if self.reslim.get():
            limit=float(self.reslim.get())
            if limit<=0:
                raise ValueError('Use positive residual limit')
            b.set_ylim(-limit,limit)
        self.render(0)

    def rlabel(self):
        return ('Reflectance' if self.objective=='absolute_reflectance' or
                self.snapshot['data'].get('reference_confirmed') else 'Estimated R · calibration unconfirmed')

    def plot_reflect(self,job,note):
        df=pd.read_csv(self.files[1])
        self.note.set(f"Reference > {max(job['threshold'],1e-12):g} counts/ms · "+note[:125]+'   /   Details in log'
                      if self.objective!='absolute_reflectance' else 'Already calibrated input · no reference division')
        a,b=self.axes(1,'Full overlap' if job['full'] else 'Fit window')
        w=df.wavelength_nm
        a.plot(w,df.R_exp,'.',ms=4,label=self.rlabel())
        a.plot(w,df.R_model,label='Optical theory')
        if self.values['intensity_scale']!=1:
            a.plot(w,df.R_prediction,'--',label='Scaled prediction')
        b.plot(w,df.R_residual)
        b.set_ylabel('Scaled theory − exp.')
        a.set_ylabel('R')
        self.render(1)

    def plot_scan(self):
        if not self.scans:
            return
        a=self.axes(2,self.layer.get()+'   /   sampled minima',False)
        for name,df in self.scans.items():
            curve,=a.plot(df.Thickness,df.RMSE,label=name)
            other=df[df.Local_minimum & ~df.Scan_minimum]
            a.scatter(other.Thickness,other.RMSE,facecolors='none',edgecolors=curve.get_color(),label=name+' local')
            row=df.loc[df.RMSE.idxmin()]
            a.scatter(row.Thickness,row.RMSE,marker='*',s=110,color=curve.get_color(),
                      label=f'{name} grid min {row.Thickness:.7g} nm')
        a.axvline(self.current_d(),ls='--',color='#172945',label=f'Fit {self.current_d():.7g} nm')
        if self.ref.get():
            a.axvline(float(self.ref.get()),ls=':',color='#b72353',label='Reference '+self.ref.get()+' nm')
        a.set(xlabel='Physical film thickness (nm)',ylabel='RMSE',yscale=self.axis.get().lower())
        self.render(2)

    def plot_candidates(self,job,dest):
        df=pd.read_csv(self.files[3])
        mode=job['view']
        a=self.axes(3,self.layer.get()+'   /   '+mode,False)
        w=df.wavelength_nm
        pre={'Intensity':'I','Reflectance':'R','Residual':'residual'}[mode]
        if mode!='Residual':
            a.plot(w,df[pre+'_exp'],'.',ms=3,color='#213343',label='Measured' if pre=='I' else self.rlabel())
        else:
            a.axhline(0,color='#637786',lw=0.8)
        for d in job['candidates']:
            a.plot(w,df[pre+'_'+str(d)],label=f'{d:.8g} nm')
        a.set(xlabel='Wavelength (nm)',ylabel={'Intensity':'CCD counts / ms','Reflectance':'R (scaled prediction)',
                                               'Residual':'Objective residual · model − measured'}[mode])
        self.metrics.delete(*self.metrics.get_children())
        for row in pd.read_csv(dest/'candidates.csv').itertuples(index=False,name=None):
            self.metrics.insert('','end',values=list(map(fmt,row)))
        self.bottom.select(1)
        self.render(3)

    def figure_export(self):
        i=self.tabs.index('current')
        if i==4 and self.evolution.rows:
            self.evolution.refresh()
        if i not in self.files:
            return
        name=filedialog.asksaveasfilename(defaultextension='.png',filetypes=[('PNG','*.png'),('PDF','*.pdf'),('SVG','*.svg')])
        if name and Path(name).suffix.lower() in ('.png','.pdf','.svg'):
            if Path(name).exists():
                raise ValueError('Choose a new filename to avoid overwriting existing files.')
            self.plots[i][0].savefig(name,dpi=300,bbox_inches='tight')

    def csv_export(self):
        i=self.tabs.index('current')
        if i not in self.files:
            return
        if i==4:
            return self.evolution.export()
        src=self.files[i]
        if i==3 and messagebox.askyesno('Export','Export candidate metrics? No exports spectral curves.'):
            src=src.with_name('candidates.csv')
        name=filedialog.asksaveasfilename(defaultextension='.csv',initialfile=src.name,filetypes=[('CSV','*.csv')])
        if name:
            with Path(name).open('xb') as out,src.open('rb') as inp:
                shutil.copyfileobj(inp,out)


if __name__=='__main__':
    root=tk.Tk()
    FitApp(root)
    root.mainloop()

