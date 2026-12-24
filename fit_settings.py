"""Scrollable controls with a lossless advanced JSON editor."""
import json
from copy import deepcopy
from film_stack_ui import StackEditor
import tkinter as tk
from tkinter import ttk, filedialog, messagebox
from tkinter.scrolledtext import ScrolledText


def button(parent,label,fn):
    b=ttk.Button(parent,text=label,command=fn)
    b.pack(side='left',padx=2,pady=2)
    return b


def line(parent):
    box=ttk.Frame(parent)
    box.pack(fill='x',pady=2)
    return box


def sheet(value):
    return int(value) if value.isdecimal() else value


class Settings:
    def __init__(self,parent):
        canvas=tk.Canvas(parent,width=385,highlightthickness=0,bg='#f5f8fa')
        bar=ttk.Scrollbar(parent,command=canvas.yview)
        bar.pack(side='right',fill='y')
        canvas.pack(fill='both',expand=True)
        canvas.configure(yscrollcommand=bar.set)
        self.panel=ttk.Frame(canvas,padding=7)
        item=canvas.create_window(0,0,window=self.panel,anchor='nw')
        self.panel.bind('<Configure>',lambda e:canvas.configure(scrollregion=canvas.bbox('all')))
        canvas.bind('<Configure>',lambda e:canvas.itemconfigure(item,width=e.width))
        self.canvas=canvas
        def scroll(e):
            if str(e.widget).startswith(str(canvas)):
                canvas.yview_scroll(-int(e.delta/120),'units')
        canvas.bind_all('<MouseWheel>',scroll,add='+')

    def group(self,title):
        ttk.Label(self.panel,text=title,style='Section.TLabel',padding=(4,7)).pack(fill='x',pady=(6,3))

    def field(self,obj,k,label,default='',cast=str,choices=None,browse=False):
        box=line(self.panel)
        ttk.Label(box,text=label,width=17).pack(side='left')
        v=tk.StringVar(value=str(obj.get(k,default)))
        if choices:
            widget=ttk.Combobox(box,textvariable=v,values=choices,state='readonly',width=10)
            widget.bind('<MouseWheel>',lambda e:'break')
        else:
            widget=ttk.Entry(box,textvariable=v,width=10)
        widget.pack(side='left',fill='x',expand=True)
        if browse:
            def pick():
                name=filedialog.askopenfilename(filetypes=[('Spectrum','*.csv *.xlsx *.xls *.tsv *.txt'),('All','*.*')])
                if name:
                    v.set(name)
                    widget.xview_moveto(1)
            button(box,'…',pick)
        def commit():
            if k in obj and str(obj[k])==v.get():
                return
            try:
                obj[k]=cast(v.get())
            except ValueError:
                raise ValueError(f'Check {label}: {v.get()}') from None
        self.writers.append(commit)
        return v

    def check(self,obj,key,label,default=False,parent=None):
        v=tk.BooleanVar(value=obj.get(key,default))
        ttk.Checkbutton(parent or self.panel,text=label,variable=v).pack(
            side='left' if parent else 'top',anchor='w')
        self.writers.append(lambda:obj.update({key:v.get()}))
        return v

    def parameter(self,obj,title,key,bounds,default,limits,free=False):
        box=line(self.panel)
        ttk.Label(box,text=title,width=12).pack(side='left')
        vs=[]
        for x in [obj.get(key,default),*obj.get(bounds,limits)]:
            v=tk.StringVar(value=x)
            ttk.Entry(box,width=7,textvariable=v).pack(side='left',expand=True,fill='x',padx=2)
            vs.append(v)
        fit=self.check(obj,'fit','Fit',free,box)
        def commit():
            x,l,h=[float(v.get()) for v in vs]
            obj.update({key:x,bounds:[l,h]})
        self.writers.append(commit)
        return vs[0],fit

    def data_fields(self,spec,title,series=False,interval=False):
        self.group(title)
        self.field(spec,'path','File',browse=True)
        self.field(spec,'sheet','Sheet / index',0,sheet)
        self.field(spec,'wavelength_column','Wavelength','wavelength_nm')
        if not series:
            self.field(spec,'intensity_column','Intensity','intensity')
        self.field(spec,'exposure_ms','Exposure (ms)',1,float)
        mode={'dark':'Column' if spec.get('dark_column') else 'None / corrected'}
        if spec.get('dark_constant',0):
            mode['dark']='Legacy constant + column' if spec.get('dark_column') else 'Legacy constant'
        options=['None / corrected','Column']
        if mode['dark'].startswith('Legacy'):
            options.append(mode['dark'])
        if interval:
            options.append('Time interval')
            mode['dark']='Time interval'
        self.field(mode,'dark','Dark correction',choices=options)
        dark={'column':spec.get('dark_column') or 'dark'}
        self.field(dark,'column','Dark column')
        if 'dark_constant' in spec:
            self.field(spec,'dark_constant','Legacy constant',0,float)
        def commit():
            if mode['dark']=='Time interval':
                return
            if mode['dark'] in ('Column','Legacy constant + column'):
                if not dark['column']:
                    raise ValueError('Specify dark column')
                spec['dark_column']=dark['column']
            else:
                spec.pop('dark_column',None)
            if not mode['dark'].startswith('Legacy'):
                spec.pop('dark_constant',None)
        self.writers.append(commit)
        return mode

    def display(self,cfg):
        for child in self.panel.winfo_children():
            child.destroy()
        self.canvas.yview_moveto(0)
        self.cfg=c=deepcopy(cfg)
        self.writers=[]
        data=c['data']
        ts=c.get('time_series')
        self.group('01    DATA  /  '+('Time series' if ts else 'Single spectrum'))
        self.field(data,'mode','Fit objective','ratio',choices=['intensity','reflectance','ratio','absolute_reflectance'])
        self.check(data,'reference_confirmed','Matched response & calibration confirmed')
        self.fit_threshold=self.field(data,'min_baseline_intensity','Fit ref. min',1e-9,float)
        ttk.Label(self.panel,text='reflectance = reference-calibrated R\nabsolute_reflectance = input already R\nratio = sample / reference',foreground='#39536a').pack(anchor='w')
        sample=data['sample']
        if ts and ts.get('format','wide')!='manifest':
            combined={**sample,**ts}
            has_interval='dark_time_range_s' in ts
            dark_mode=self.data_fields(combined,'Sample  /  time series',ts.get('format','wide')=='wide',has_interval)
            if 'dark_time_range_s' in ts:
                ttk.Label(self.panel,text=f"Time interval: {ts['dark_time_range_s']} s (edit in JSON)",foreground='#972b11').pack(anchor='w')
            def update():
                if dark_mode['dark']!='Time interval':
                    ts.pop('dark_time_range_s',None)
                    ts.pop('apply_dark_to_baseline',None)
                for key in ('wavelength_column','dark_column','dark_constant','exposure_ms'):
                    for obj in (sample,ts):
                        if key in combined:
                            obj[key]=combined[key]
                        else:
                            obj.pop(key,None)
                for key in ('path','sheet'):
                    ts[key]=combined[key]
                if ts.get('format')=='long':
                    ts['intensity_column']=combined['intensity_column']
            self.writers.append(update)
        else:
            self.data_fields(sample,'Sample')
            if ts:
                self.field(ts,'path','Manifest file',browse=True)
        if 'baseline' in data or data.get('mode')!='absolute_reflectance':
            use_interval=bool(ts and 'dark_time_range_s' in ts and ts.get('apply_dark_to_baseline'))
            reference_dark=self.data_fields(data.setdefault('baseline',{}),'Bare Si  /  reference',interval=use_interval)
            if use_interval:
                def sync_reference():
                    if reference_dark['dark']=='Time interval' and 'dark_time_range_s' not in ts:
                        raise ValueError('Select a reference dark correction too. Sample interval is disabled.')
                    ts['apply_dark_to_baseline']=reference_dark['dark']=='Time interval'
                self.writers.append(sync_reference)
        if ts:
            from temporal_ui import current_mode, open_dialog
            from temporal_settings import unit
            self.group('01B   TEMPORAL SETTINGS')
            box=line(self.panel)
            button(box,'Edit relationships',lambda:open_dialog(self))
            ttk.Label(box,text=current_mode(c)+'  /  '+unit(c),foreground='#005650').pack(side='left',padx=6)
        self.group('02    MEASUREMENT')
        self.field(c,'angle_deg','Angle (°)',0,float)
        self.field(c,'polarization','Polarization','unpolarized',choices=['unpolarized','s','p'])
        pair={'window':', '.join(map(str,data.get('wavelength_range_nm',[])))}
        window_var=self.field(pair,'window','Range nm (lo,hi)')
        def window():
            if pair['window'].strip():
                a,b=map(float,pair['window'].split(','))
                if not 0<a<b:
                    raise ValueError('Invalid wavelength window')
                data['wavelength_range_nm']=[a,b]
            else:
                data.pop('wavelength_range_nm',None)
        self.writers.append(window)
        self.group('03    FILM STACK   ·   Air → substrate')
        self.stack=StackEditor(self.panel,c,self.get_base,window_var,self.on_stack)
        self.stack.pack(fill='x')
        self.writers.append(self.stack.commit)
        r=c.setdefault('roughness',{})
        self.group('04    SURFACE  /  Air → layer 1')
        enabled={'on':r.get('mode','none')!='none'}
        surface_enabled=self.check(enabled,'on','Enable Surface Roughness')
        model={'mode':r.get('mode') if enabled['on'] else 'ema'}
        surface_model=self.field(model,'mode','Surface model',choices=['ema','gaussian'])
        self.writers.append(lambda:r.update(mode=model['mode'] if enabled['on'] else 'none'))
        ttk.Label(self.panel,text='EMA thickness or Gaussian grading σ (nm)\nInitial / lower / upper · EMA adds to bulk').pack(anchor='w')
        value,fit=self.parameter(r,'Surface','value_nm','bounds_nm',0,[0,10])
        self.stack.attach_surface(surface_enabled, surface_model, value, fit)
        self.field(r,'solid_fraction','EMA film fraction',0.5,float)
        self.group('04B   THICKNESS DISTRIBUTION  /  Layer 1')
        self.had_distribution='thickness_distribution' in c
        dist=c.setdefault('thickness_distribution',{})
        if dist.get('enabled') and enabled['on']:
            raise ValueError('Select one: Surface Roughness or Thickness Distribution.')
        self.distribution_on=self.check(dist,'enabled','Enable Gaussian Thickness Distribution')
        self.surface_on=surface_enabled
        ttk.Label(self.panel,text='Layer 1 bulk = centre μ. Average local reflectance.\n'
                  'Replaces Surface Roughness. σ is not a layer.',
                  foreground='#39536a').pack(anchor='w')
        ttk.Label(self.panel,text='                            Initial       Lower       Upper').pack(anchor='w')
        self.sigma,self.sigma_fit=self.parameter(dist,'Spread σ nm','sigma_nm','bounds_nm',30,[0,100],True)
        self.stack.attach_distribution(self.distribution_on,self.sigma,self.sigma_fit)
        self.writers.append(lambda:dist.setdefault('mode','gaussian'))
        self.group('05    FIT PARAMETERS')
        self.parameter(c.setdefault('scale',{}),'Scale','value','bounds',1,[0.9,1.1])
        opt=c.setdefault('optimizer',{})
        self.check(opt,'global_search','Global search before least squares',True)
        self.field(opt,'random_starts','Random starts',6,int)
        button(line(self.panel),'All settings / JSON',self.edit)
        ttk.Label(self.panel,text='Fit unchecked = fixed. No added offset.\nSignals = (counts − dark) / exposure ms.').pack(anchor='w')

    def config(self):
        for write in self.writers:
            write()
        out=deepcopy(self.cfg)
        dist=out['thickness_distribution']
        if dist.get('enabled'):
            import math
            v=dist['sigma_nm']
            a,b=dist['bounds_nm']
            if not all(map(math.isfinite,(v,a,b))) or v<0 or (dist['fit'] and not (0<=a<b and a<=v<=b)):
                raise ValueError('Spread σ: use 0 ≤ lower ≤ initial ≤ upper, with distinct limits.')
        if not self.had_distribution and dist==dict(enabled=False,mode='gaussian',fit=True,
                                                    sigma_nm=30,bounds_nm=[0,100]):
            del out['thickness_distribution']
        return out

    def edit(self,key=None):
        cfg=self.on_config()
        win=tk.Toplevel(self.panel)
        win.title('Configuration  /  '+(key or 'JSON'))
        editor=ScrolledText(win,font=('Consolas',11),undo=True,width=85,height=32)
        editor.pack(fill='both',expand=True)
        editor.insert('1.0',json.dumps(cfg[key] if key else cfg,indent=2,ensure_ascii=False))
        def apply():
            value=json.loads(editor.get('1.0','end'))
            if key:
                cfg[key]=value
            updated=cfg if key else value
            if not updated.get('layers') or 'sample' not in updated.get('data',{}) or not updated.get('materials'):
                raise ValueError('Check layers, materials and data.sample')
            self.on_apply(updated)
            win.destroy()
        box=line(win)
        button(box,'Apply',apply)
        if key=='materials':
            def add():
                from tkinter.simpledialog import askstring
                material=askstring('n,k','Material name (columns wavelength_nm, n, k)',parent=win)
                if not material:
                    return
                name=filedialog.askopenfilename(parent=win)
                if name:
                    obj=json.loads(editor.get('1.0','end'))
                    obj[material]=dict(type='file',path=name,sheet=0)
                    editor.delete('1.0','end')
                    editor.insert('1.0',json.dumps(obj,indent=2,ensure_ascii=False))
            button(box,'Choose n,k file',add)
        win.grab_set()


