"""Series settings, built from the active optical model."""
from copy import deepcopy
import tkinter as tk
from tkinter import ttk, messagebox
from temporal_settings import AXES, MODES, RELATIONS, configure, options, specs, unit, positive


def label(mapping, key):
    return next(k for k, v in mapping.items() if v == key)


def current_mode(cfg):
    ts = cfg['time_series']
    name = options(cfg).get('mode', 'independent')
    return label(MODES, 'warm' if name == 'independent' and ts.get('warm_start') else name)


class TemporalDialog(tk.Toplevel):
    def __init__(self, parent, cfg, apply):
        super().__init__(parent)
        self.title('Temporal settings   /   Series')
        self.transient(parent.winfo_toplevel())
        self.cfg = deepcopy(cfg)
        self.commit = apply
        opt = options(cfg)
        ts = cfg['time_series']
        self.mode = tk.StringVar(self, current_mode(cfg))
        self.axis = tk.StringVar(self, label(AXES,opt.get('axis','s')))
        self.custom = tk.StringVar(self, opt.get('unit','unit'))
        self.warm = tk.BooleanVar(self, ts.get('warm_start',False))
        self.noise = tk.StringVar(self, str(opt.get('noise','')))
        self.factor = tk.StringVar(self, str(ts.get('time_multiplier_to_seconds',1)))
        self.window_size=tk.StringVar(self,str(opt.get('window',0)))
        self.rows = {}
        body = ttk.Frame(self,padding=16)
        body.pack(fill='both',expand=True)
        def line():
            box=ttk.Frame(body)
            box.pack(fill='x',pady=4)
            return box
        def combo(box,var,values,width):
            w=ttk.Combobox(box,textvariable=var,values=list(values),state='readonly',width=width)
            w.bind('<MouseWheel>',lambda e:'break')
            return w
        def field(box,title,var,width=9,choices=None):
            ttk.Label(box,text=title).pack(side='left',padx=(0,5))
            w=combo(box,var,choices,width) if choices else ttk.Entry(box,textvariable=var,width=width)
            w.pack(side='left',padx=(0,15))
            return w
        ttk.Label(body,text='01    Series model',style='Section.TLabel',padding=6).pack(fill='x')
        top=line()
        field(top,'Mode',self.mode,17,MODES)
        field(top,'Axis',self.axis,10,AXES)
        self.unit_field=field(top,'Custom unit',self.custom,8)
        field(top,'Numeric multiplier',self.factor,8)
        self.axis_info=ttk.Label(line(),foreground='#375768')
        self.axis_info.pack(anchor='w')
        top=line()
        objective=cfg['data'].get('mode','ratio')
        self.error_field=field(top,'Spectral SD  ('+objective+')',self.noise,10)
        self.warm_field=ttk.Checkbutton(top,text='Warm start candidate search',variable=self.warm)
        self.warm_field.pack(side='left')
        ttk.Label(top,text='Use an estimated noise SD in the fitted signal units.',foreground='#375768').pack(side='right')
        top=line()
        self.window_field=field(top,'Joint window (frames)',self.window_size,6)
        ttk.Label(top,text='0 = full sequence. 3 or more = approximate overlapping windows for long series.',foreground='#375768').pack(side='left')
        self.hint=ttk.Label(line(),wraplength=850,foreground='#005650')
        self.hint.pack(anchor='w')
        ttk.Label(body,text='02    Parameter relationships',style='Section.TLabel',padding=6).pack(fill='x',pady=(8,2))
        box=line()
        canvas=tk.Canvas(box,height=min(305,50+38*len(list(specs(cfg)))),width=880,
                         bg='#f5f8fa',highlightthickness=0)
        bar=ttk.Scrollbar(box,command=canvas.yview)
        bar.pack(side='right',fill='y')
        canvas.configure(yscrollcommand=bar.set)
        canvas.pack(side='left',fill='both',expand=True)
        table=ttk.Frame(canvas)
        pane=canvas.create_window(0,0,window=table,anchor='nw')
        table.bind('<Configure>',lambda e:canvas.configure(scrollregion=canvas.bbox('all')))
        canvas.bind('<Configure>',lambda e:canvas.itemconfigure(pane,width=max(e.width,table.winfo_reqwidth())))
        self.bind('<MouseWheel>',lambda e:canvas.yview_scroll(-int(e.delta/120),'units'))
        for col,title in enumerate(['Parameter','Relationship','Process SD','Rate','Initial mean','Initial SD']):
            ttk.Label(table,text=title,font=('Segoe UI',10,'bold')).grid(row=0,column=col,padx=5,pady=5,sticky='w')
            table.columnconfigure(col,weight=1)
        for i,(key,obj,attr,default) in enumerate(specs(cfg),1):
            rule=opt.get('parameters',{}).get(key,{})
            rel=rule.get('relation','independent' if obj.get('fit',default) else 'fixed')
            if opt.get('mode') in ('joint','sequential'):
                if not obj.get('fit',default):
                    rel='fixed'
                elif rel=='fixed':
                    rel='independent'
            vals=[label(RELATIONS,rel), rule.get('q',''),rule.get('rate','auto'),
                  rule.get('initial',obj.get(attr,1 if key=='intensity_scale' else 0)),rule.get('initial_sd','')]
            vs=[tk.StringVar(self,str(v)) for v in vals]
            ttk.Label(table,text=key,wraplength=215).grid(row=i,column=0,padx=5,pady=6,sticky='w')
            widgets=[combo(table,vs[0],RELATIONS,15)]
            widgets.extend(ttk.Entry(table,textvariable=v,width=11) for v in vs[1:])
            for j,w in enumerate(widgets,1):
                w.grid(row=i,column=j,padx=5,pady=4,sticky='ew')
            self.rows[key]=(vs,widgets)
            vs[0].trace_add('write',self.refresh)
        help_text=(
            'Fixed uses the stack value. Independent fits each frame. Shared uses one value for the series.\n'
            'Random walk limits changes. Linear trend allows drift. Use auto, positive for loss or negative for growth.\n'
            'Process SD is the expected scatter per square root of an axis unit. Smaller values give stronger priors.\n'
            'Smoothness applies that rule to changes in slope. Leave Initial SD blank to omit the first-frame prior.')
        ttk.Label(body,text=help_text,justify='left',foreground='#375768',wraplength=870).pack(anchor='w',pady=7)
        self.error=ttk.Label(body,foreground='#982400',wraplength=840)
        self.error.pack(anchor='w')
        bottom=line()
        ttk.Button(bottom,text='Apply',style='Run.TButton',command=self.apply).pack(side='right')
        ttk.Button(bottom,text='Cancel',command=self.destroy).pack(side='right',padx=8)
        ttk.Label(bottom,text='Only MAP modes use the table. Apply synchronizes the Fit checkboxes.').pack(side='left')
        for v in (self.mode,self.axis):
            v.trace_add('write',self.refresh)
        self.refresh()
        self.bind('<Escape>',lambda e:self.destroy())
        self.grab_set()

    def refresh(self,*_):
        mode=MODES[self.mode.get()]
        active=mode in ('joint','sequential')
        self.unit_field.configure(state='normal' if self.axis.get()=='Custom' else 'disabled')
        self.axis_info.configure(text='Numeric wide headers × multiplier give the selected units. Long and manifest inputs use their numeric coordinates directly.')
        self.hint.configure(text={
            'independent':'Each frame starts from the configured parameter values. No temporal penalties.',
            'warm':'Start each fit from the previous successful frame. Select by spectral error only.',
            'joint':'Joint MAP compares complete candidate sequences, then refines all frames together. Auto rates are shared across frames.',
            'sequential':'Causal MAP uses past values only. Shared values lock after the first valid frame. Auto drift uses the past trend from frame 3.'}[mode])
        self.window_field.configure(state='normal' if mode=='joint' else 'disabled')
        self.error_field.configure(state='normal' if active else 'disabled')
        self.warm_field.configure(state='normal' if active else 'disabled')
        for vs,widgets in self.rows.values():
            rel=RELATIONS[vs[0].get()]
            enabled=[True,rel in ('random_walk','smooth','linear'),rel=='linear',rel!='fixed',rel!='fixed']
            for i,(w,on) in enumerate(zip(widgets,enabled)):
                w.configure(state=('normal' if i else 'readonly') if active and on else 'disabled')

    def apply(self):
        cfg=deepcopy(self.cfg)
        ts=cfg['time_series']
        mode=MODES[self.mode.get()]
        is_map=mode in ('joint','sequential')
        try:
            ts['warm_start']=self.warm.get() if is_map else mode=='warm'
            ts['time_multiplier_to_seconds']=positive(self.factor.get(),'Multiplier')
            opt=ts.setdefault('temporal',{})
            opt.update(mode=mode if is_map else 'independent',axis=AXES[self.axis.get()],unit=self.custom.get().strip())
            if is_map:
                opt['window']=int(self.window_size.get()) if mode=='joint' else 0
                opt['noise']=positive(self.noise.get(),'Spectral SD')
                opt['parameters']={}
                for key,(vs,_) in self.rows.items():
                    s,q,v,mean,sd=[x.get().strip() for x in vs]
                    rel=RELATIONS[s]
                    r={'relation':rel}
                    if rel in ('linear','smooth','random_walk'):
                        r['q']=positive(q,key+' Process SD')
                    if rel=='linear':
                        r['rate']=v.lower() or 'auto'
                    if rel!='fixed' and sd:
                        r.update(initial=float(mean),initial_sd=positive(sd,key+' Initial SD'))
                    opt['parameters'][key]=r
            updated=configure(cfg)
            self.commit(updated)
        except (TypeError,ValueError,KeyError) as exc:
            self.error.configure(text=str(exc))
            return
        self.destroy()


def open_dialog(editor):
    if getattr(editor, 'is_running', lambda: False)():
        raise ValueError('Wait for the current run or cancel it before editing temporal settings.')
    cfg=editor.on_config()
    if 'time_series' not in cfg:
        messagebox.showinfo('Temporal settings','Select Series or load a time series configuration first.',parent=editor.panel)
        return
    return TemporalDialog(editor.panel,cfg,editor.on_apply)

