"""Interactive stack and optical-constant editors. The solver consumes normal config dictionaries."""
from copy import deepcopy
from math import isfinite
import queue
import threading
import tkinter as tk
from tkinter import ttk, messagebox, filedialog
import numpy as np
from materials import PRESETS, TABLES, load_material, table, interpolate, local_path


def row(parent):
    box = ttk.Frame(parent)
    box.pack(fill='x', pady=2)
    return box


def action(parent, title, fn):
    btn = ttk.Button(parent, text=title, command=fn, width=1)
    btn.pack(side='left', fill='x', expand=True, padx=1)
    return btn


def combo(parent, var, values):
    field = ttk.Combobox(parent, textvariable=var, values=list(values), state='readonly', width=10)
    field.pack(side='left', expand=True, fill='x', padx=2)
    field.bind('<MouseWheel>', lambda e: 'break')
    return field


def number(value, label):
    try:
        x = float(value)
        if isfinite(x):
            return x
    except ValueError:
        pass
    raise ValueError(f'{label} needs a finite number.')


class Thickness:
    def __init__(self, parent, spec, bulk):
        self.key = 'thickness_nm' if bulk else 'value_nm'
        self.fit = tk.BooleanVar(parent, spec.get('fit', bulk))
        default = [0, 1000] if bulk else [0, 10]
        self.values = [tk.StringVar(parent, v) for v in
                       (spec.get(self.key, 100 if bulk else 0), *spec.get('bounds_nm', default))]

    def draw(self, parent, label):
        line = row(parent)
        ttk.Label(line, text=label, width=9).pack(side='left')
        for var in self.values:
            ttk.Entry(line, textvariable=var, width=5).pack(side='left', fill='x', expand=True, padx=2)
        ttk.Checkbutton(line, text='Fit', variable=self.fit).pack(side='left')

    def read(self, label):
        x, lo, hi = [number(v.get(), label) for v in self.values]
        if x < 0 or (self.fit.get() and not (0 <= lo < hi and lo <= x <= hi)):
            raise ValueError(f'{label}: check thickness and bounds (0 ≤ lower ≤ initial ≤ upper).')
        return {self.key: x, 'bounds_nm': [lo, hi], 'fit': self.fit.get()}


class Film:
    def __init__(self, parent, spec):
        self.spec = deepcopy(spec)
        self.name = tk.StringVar(parent, spec['material'])
        self.bulk = Thickness(parent, spec, True)
        self.reset_interface(parent)

    def reset_interface(self, parent):
        r = self.spec.get('interface_ema', {})
        self.enabled = tk.BooleanVar(parent, r.get('enabled', False))
        self.ema = Thickness(parent, r, False)
        self.fraction = tk.StringVar(parent, r.get('solid_fraction', .5))

    def read(self, index):
        label = f'Layer {index+1} ({self.name.get()})'
        out = dict(self.spec, material=self.name.get(), **self.bulk.read(label))
        if index and (self.enabled.get() or 'interface_ema' in out):
            r = dict(out.get('interface_ema', {}), enabled=self.enabled.get())
            if r['enabled']:
                f = number(self.fraction.get(), 'Lower fraction')
                if not 0 <= f <= 1:
                    raise ValueError(f'{label}: lower fraction must be between 0 and 1.')
                r.update(self.ema.read(label+' EMA'), solid_fraction=f)
            out['interface_ema'] = r
        return out


class StackEditor(ttk.Frame):
    def __init__(self, parent, cfg, base, window, changed):
        super().__init__(parent)
        self.cfg, self.base, self.window, self.changed = cfg, base, window, changed
        # Offer presets in old configs without overriding any custom material.
        self.saved = set(cfg['materials'])
        self.library = deepcopy(cfg['materials'])
        for key, spec in PRESETS.items():
            self.library.setdefault(key, deepcopy(spec))
        self.films = [Film(self, x) for x in cfg['layers']]
        self.selected = 0
        self.surface = None
        self.distribution = None
        self.substrate = tk.StringVar(self, cfg['substrate'])
        self.reference = tk.StringVar(self, cfg.get('baseline_substrate', ''))
        self.follow = tk.BooleanVar(self, 'baseline_substrate' not in cfg)
        self.pending = None
        self.traces = []
        line = row(self)
        action(line, 'Materials / n,k', lambda: MaterialDialog(self, self.current.name.get()))
        action(line, '+ Material', lambda: MaterialDialog(self))
        self.preview = tk.Canvas(self, bg='#ffffff', highlightthickness=1,
                                 highlightbackground='#cad9e2', height=110, width=1)
        self.preview.pack(fill='x', pady=3)
        self.preview.bind('<Configure>', lambda e: self.schedule())
        self.caption = ttk.Label(self, foreground='#466176', font=('Segoe UI', 9))
        self.caption.pack(anchor='w')
        line = row(self)
        self.add_button = ttk.Menubutton(line, text='+ Add above', width=11)
        self.add_button.pack(side='left', expand=True, fill='x')
        self.add_menu = tk.Menu(self.add_button, tearoff=False)
        self.add_button.configure(menu=self.add_menu)
        self.up = action(line, '↑ Up', lambda: self.move(-1))
        self.down = action(line, '↓ Down', lambda: self.move(1))
        self.remove = action(line, 'Delete', self.delete)
        self.inspector = row(self)
        line = row(self)
        ttk.Label(line, text='Substrate', width=13).pack(side='left')
        self.sub_box = combo(line, self.substrate, self.library)
        line = row(self)
        ttk.Checkbutton(line, text='Ref. follows substrate', variable=self.follow,
                        command=self.update_reference).pack(side='left')
        self.ref_box = combo(line, self.reference, self.library)
        self.refresh()
        self.bind('<Destroy>', self.cleanup)

    @property
    def current(self):
        return self.films[self.selected]

    def update_reference(self):
        if self.follow.get():
            if self.reference.get() != self.substrate.get():
                self.reference.set(self.substrate.get())
        self.ref_box.configure(state='disabled' if self.follow.get() else 'readonly')

    def attach_surface(self, enabled, model, value, fit):
        self.surface = enabled, model, value, fit
        self.watch()
        self.schedule()

    def attach_distribution(self, enabled, value, fit):
        self.distribution = enabled, value, fit
        self.watch()
        self.schedule()

    def cleanup(self, event=None):
        if self.pending:
            self.after_cancel(self.pending)
            self.pending = None
        for v, token in self.traces:
            v.trace_remove('write', token)
        self.traces.clear()

    def watch(self):
        self.cleanup()
        variables = [self.substrate, *(self.surface or ()), *(self.distribution or ())]
        if self.surface and self.distribution:
            surface, spread = self.surface[0], self.distribution[0]
            def exclusive(source, other):
                def switch(*_):
                    if source.get() and other.get():
                        other.set(False)
                self.traces.append((source, source.trace_add('write', switch)))
            exclusive(surface, spread)
            exclusive(spread, surface)
        for film in self.films:
            variables.extend([film.name, film.bulk.values[0], film.bulk.fit, film.enabled,
                              film.ema.values[0], film.ema.fit, film.fraction])
        for v in variables:
            self.traces.append((v, v.trace_add('write', self.schedule)))

    def schedule(self, *_):
        if self.pending is None:
            self.pending = self.after_idle(self.render)

    def refresh(self):
        self.add_menu.delete(0, 'end')
        for name in self.library:
            self.add_menu.add_command(label=name, command=lambda m=name: self.add(m))
        for box in (self.sub_box, self.ref_box):
            box.configure(values=list(self.library))
        self.update_reference()
        self.select(self.selected)
        self.watch()
        self.schedule()

    def select(self, index):
        self.selected = index
        film = self.current
        self.up.configure(state='normal' if index else 'disabled')
        self.down.configure(state='normal' if index+1 < len(self.films) else 'disabled')
        self.remove.configure(state='normal' if len(self.films)>1 else 'disabled')
        for child in self.inspector.winfo_children():
            child.destroy()
        line = row(self.inspector)
        ttk.Label(line, text=f'Layer {index+1}', width=9, foreground='#006862').pack(side='left')
        self.material_box = combo(line, film.name, self.library)
        line = row(self.inspector)
        ttk.Label(line, text='nm', width=9).pack(side='left')
        for title in ('Initial', 'Lower', 'Upper'):
            ttk.Label(line, text=title, width=5, anchor='center').pack(side='left', fill='x', expand=True)
        ttk.Label(line, width=6).pack(side='left')
        film.bulk.draw(self.inspector, 'Bulk')
        if index:
            ttk.Checkbutton(self.inspector, text=f'Add EMA between layers {index} and {index+1}',
                            variable=film.enabled, command=lambda: self.select(index)).pack(anchor='w')
            if film.enabled.get():
                film.ema.draw(self.inspector, 'EMA')
                line = row(self.inspector)
                ttk.Label(line, text='Lower film fraction (0–1)').pack(side='left')
                ttk.Entry(line, width=7, textvariable=film.fraction).pack(side='right')
        self.schedule()

    def change(self, films, index):
        # A transition belongs to an ordered pair, not to a row number.
        old = dict(zip(self.films[1:], self.films))
        new = dict(zip(films[1:], films))
        broken = [f for f in old if new.get(f) is not old[f]]
        if any(f.enabled.get() for f in broken):
            if not messagebox.askyesno('Interface EMA', 'This edit removes a configured interface.\n'
                    'Remove its EMA as well? New interfaces start with EMA off.', parent=self):
                return
        for f in broken:
            f.spec.pop('interface_ema', None)
            f.reset_interface(self)
        self.films, self.selected = films, index
        self.refresh()
        self.changed()

    def add(self, material):
        films = self.films.copy()
        films.insert(self.selected, Film(self, dict(material=material, thickness_nm=10,
                                                   fit=False, bounds_nm=[0, 1000])))
        self.change(films, self.selected)

    def move(self, delta):
        i, j = self.selected, self.selected+delta
        if 0 <= j < len(self.films):
            films = self.films.copy()
            films[i], films[j] = films[j], films[i]
            self.change(films, j)

    def delete(self):
        if len(self.films) < 2:
            return
        films = self.films.copy()
        films.pop(self.selected)
        self.change(films, min(self.selected, len(films)-1))

    def commit(self):
        layers = [f.read(i) for i, f in enumerate(self.films)]
        missing = self.used_names() - self.library.keys()
        if missing:
            raise ValueError('Define optical constants for: '+', '.join(sorted(missing)))
        keep = self.saved | self.used_names()
        self.cfg['materials'] = {k:v for k,v in self.library.items() if k in keep}
        self.cfg.update(layers=layers, substrate=self.substrate.get())
        if self.follow.get():
            self.cfg.pop('baseline_substrate', None)
        else:
            self.cfg['baseline_substrate'] = self.reference.get()

    def used_names(self):
        names = {f.name.get() for f in self.films} | {self.substrate.get()}
        if not self.follow.get():
            names.add(self.reference.get())
        return names | {x['material'] for x in self.cfg.get('baseline_layers', [])}

    def set_material(self, old, name, spec):
        if not name or (name != old and name in self.library):
            raise ValueError('Enter a unique, non-empty material name.')
        if old and old != name:
            del self.library[old]
            self.saved.discard(old)
            for v in [self.substrate, self.reference, *(x.name for x in self.films)]:
                if v.get() == old:
                    v.set(name)
            for layer in self.cfg.get('baseline_layers', []):
                if layer['material'] == old:
                    layer['material'] = name
        self.saved.add(name)
        self.library[name] = spec
        self.refresh()
        self.changed()

    def remove_material(self, name):
        if name in self.used_names():
            raise ValueError('This material is in use. Change the layer, substrate or reference first.')
        self.saved.discard(name)
        del self.library[name]
        self.refresh()


    def render(self):
        self.pending = None
        self.update_reference()
        self.changed()
        cv = self.preview
        cv.delete('all')
        w = max(300, cv.winfo_width())
        scale = max(1., cv.winfo_fpixels('1i')/110)
        y = 0
        palette = ['#c6e7f2','#f9dca6','#bde8db','#dcd5f5','#facdd1','#cce6bb']
        colors = {key:palette[i % len(palette)] for i,key in enumerate(self.library)}
        def band(label, value, fill, height, index=None, dark=False, ema=False):
            nonlocal y
            h = round(height * scale)
            tag = 'row'+str(y)
            active = index is not None and index == self.selected
            ink = 'white' if dark else '#14354c'
            cv.create_rectangle(1,y+1,w-3,y+h,fill=fill,outline='#00756c' if active else 'white',
                                width=2 if active else 1,tags=tag)
            if active:
                cv.create_rectangle(1,y+1,6,y+h,fill='#00756c',outline='',tags=tag)
            if ema:
                for x in range(9, w-9, 6):
                    cv.create_line(x,y+2,x+3,y+2,fill='#688087',tags=tag)
            right = cv.create_text(w-11,y+h/2,text=value,anchor='e',fill=ink,
                                   font=('Segoe UI',9),tags=tag)
            left = cv.create_text(12,y+h/2,text=label,anchor='w',fill=ink,
                                  font=('Segoe UI',9,'bold'),tags=tag)
            while label and cv.bbox(left)[2] > cv.bbox(right)[0]-5:
                label = label[:-1]
                cv.itemconfigure(left,text=label+'…')
            if index is not None:
                cv.tag_bind(tag,'<Button-1>',lambda e,i=index:self.select(i))
                cv.tag_bind(tag,'<Enter>',lambda e:cv.configure(cursor='hand2'))
                cv.tag_bind(tag,'<Leave>',lambda e:cv.configure(cursor=''))
            y += h
        def status(v, fit):
            return (v.get().strip()[:12] or '—')+' nm  ·  '+('Fit' if fit.get() else 'Fixed')
        band('Air  ↓','Incident medium','#eef5f8',24)
        if self.surface and self.surface[0].get():
            _, mode, v, fit = self.surface
            band('Surface EMA' if mode.get()=='ema' else 'Gaussian σ', status(v,fit),
                 '#e1e9ec',24,ema=True)
        for i, f in enumerate(self.films):
            if i and f.enabled.get():
                band(f'EMA  {i} / {i+1}',status(f.ema.values[0],f.ema.fit),'#e1e9ec',24,i,ema=True)
            name = f.name.get()
            band(f'{i+1}   {name[:45]}',status(f.bulk.values[0],f.bulk.fit),
                 colors.get(name,'#ffc7bc'),34,i)
        band(self.substrate.get()[:45],'Substrate','#284861',28,dark=True)
        cv.configure(height=y+2)
        note = 'Click layer to edit   ·   Initial values   ·   Not to scale'
        if any(self.library.get(name, {}).get('type') == 'polysi_ema' for name in self.used_names()):
            note += '\nPolySi is an EMA estimate. Check c-Si fraction.'
        if self.distribution and self.distribution[0].get():
            _, value, fit = self.distribution
            note += '\nLayer 1   ·   Gaussian spread σ = ' + status(value, fit)
        self.caption.configure(text=note)


class MaterialDialog(tk.Toplevel):
    kinds = {'Constant n, k':'constant','CSV / Excel':'file','SiO₂ · Malitson':'silica_malitson',
             'Offline n,k table':'ri_database', 'SiN · Luke (Si₃N₄)':'nitride_luke',
             'PolySi · EMA estimate':'polysi_ema'}

    def __init__(self, stack, name=None):
        super().__init__(stack)
        self.stack = stack
        self.title('Materials library   /   Optical constants')
        self.transient(stack.winfo_toplevel())
        self.geometry('620x600')
        self.minsize(490, 475)
        self.grab_set()
        self.revision = 0
        self.input_traces = []
        self.body = ttk.Frame(self, padding=12)
        self.body.pack(fill='both', expand=True)
        bar = row(self.body)
        self.pick = tk.StringVar(self)
        menu = combo(bar, self.pick, stack.library)
        menu.bind('<<ComboboxSelected>>', lambda e:self.load(self.pick.get()))
        action(bar, '+ New', lambda:self.load(None))
        self.delete_btn = action(bar, 'Delete', self.remove)
        self.name, self.kind = tk.StringVar(self), tk.StringVar(self)
        bar = row(self.body)
        ttk.Label(bar,text='Name').pack(side='left')
        ttk.Entry(bar,textvariable=self.name,width=14).pack(side='left',padx=5)
        kind = combo(bar,self.kind,self.kinds)
        kind.bind('<<ComboboxSelected>>',lambda e:self.fields())
        self.options = row(self.body)
        self.note = tk.StringVar(self)
        ttk.Label(self.body, textvariable=self.note, foreground='#375970',
                  wraplength=460).pack(anchor='w',pady=4)
        bar = row(self.body)
        action(bar,'Plot n, k',self.plot)
        action(bar,'Cancel',self.destroy)
        action(bar,'Apply',self.apply).configure(style='Run.TButton')
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
        self.figure = Figure(figsize=(5,2.8),dpi=96,layout='constrained')
        self.graph = FigureCanvasTkAgg(self.figure,master=self.body)
        self.graph.get_tk_widget().pack(fill='both',expand=True,pady=6)
        self.load(name if name in stack.library else None)

    def clear_traces(self):
        for var, token in self.input_traces:
            var.trace_remove('write', token)
        self.input_traces.clear()

    def destroy(self):
        self.clear_traces()
        super().destroy()

    def load(self, name):
        self.clear_traces()
        self.old = name
        spec = self.stack.library.get(name,{})
        self.name.set(name or '')
        self.pick.set(name or '')
        self.delete_btn.configure(state='normal' if name else 'disabled')
        self.kind.set(next((k for k,v in self.kinds.items() if v==spec.get('type')), 'Constant n, k'))
        self.inputs = {key:tk.StringVar(self, spec.get(key, default))
                       for key,default in dict(n='',k=0,path='',sheet=0,dataset=PRESETS['Si']['dataset'],crystalline_fraction=0.90).items()}
        for v in [*self.inputs.values(), self.name]:
            self.input_traces.append((v,v.trace_add('write',self.invalidate)))
        self.fields()

    def invalidate(self,*_):
        self.revision += 1
        if self.figure.axes:
            self.figure.clear()
            self.graph.draw_idle()
        self.note.set('Plot n, k uses the wavelength range in Measurement.')

    def fields(self):
        self.invalidate()
        for child in self.options.winfo_children():
            child.destroy()
        def entry(key, label):
            bar = row(self.options)
            ttk.Label(bar,text=label,width=13).pack(side='left')
            ttk.Entry(bar,textvariable=self.inputs[key]).pack(side='left',expand=True,fill='x')
            return bar
        kind = self.kinds[self.kind.get()]
        if kind=='constant':
            entry('n','n  (> 0)')
            entry('k','k  (≥ 0)')
        elif kind=='file':
            bar = entry('path','n,k file')
            ttk.Button(bar,text='Browse…',command=self.browse).pack(side='left')
            entry('sheet','Sheet / index')
            ttk.Label(self.options,text='Required columns: wavelength_nm, n, k   ·   No extrapolation').pack(anchor='w')
        elif kind=='ri_database':
            combo(row(self.options), self.inputs['dataset'], TABLES)
            ttk.Label(self.options, text='Bundled tables · Legacy IDs also resolve from local cache only.').pack(anchor='w')
        elif kind=='nitride_luke':
            ttk.Label(self.options,text='Si₃N₄ · Luke · 310–5504 nm · assumes k = 0').pack(anchor='w')
        elif kind=='polysi_ema':
            entry('crystalline_fraction','c-Si fraction')
            ttk.Label(self.options, text='Estimate only · c-Si + a-Si · 250–1450 nm · 0.90 is an example, not a measurement.',
                      wraplength=445,foreground='#904500').pack(anchor='w')
        else:
            ttk.Label(self.options,text='Built-in fused silica dispersion   ·   210–3710 nm').pack(anchor='w')

    def browse(self):
        path = filedialog.askopenfilename(parent=self,filetypes=[('Optical constants','*.csv *.xlsx *.xls')])
        if path:
            self.inputs['path'].set(path)

    def spec(self):
        kind = self.kinds[self.kind.get()]
        old = self.stack.library.get(self.old,{})
        spec = deepcopy(old) if old.get('type')==kind else {'type':kind}
        fields = {k:v.get().strip() for k,v in self.inputs.items()}
        if kind=='constant':
            n,k = number(fields['n'],'n'), number(fields['k'],'k')
            if n<=0 or k<0:
                raise ValueError('Require n > 0 and k ≥ 0.')
            spec.update(n=n,k=k)
        elif kind=='file':
            sheet = fields['sheet'] or '0'
            spec.update(path=fields['path'],sheet=int(sheet) if sheet.isdecimal() else sheet)
            if not (self.stack.base()/local_path(spec['path'])).is_file():
                raise ValueError('Select an existing optical constants file.')
        elif kind=='ri_database':
            dataset = fields['dataset']
            if not dataset.startswith(('main/','organic/','other/')) or '..' in dataset or not dataset.endswith('.yml'):
                raise ValueError('Use a relative RI.info dataset path ending in .yml.')
            spec.update(dataset=dataset)
        elif kind=='polysi_ema':
            f = number(fields['crystalline_fraction'], 'c-Si fraction')
            if not 0 <= f <= 1:
                raise ValueError('Enter a c-Si volume fraction between 0 and 1.')
            spec.update(crystalline_fraction=f)
        return spec

    def remove(self):
        if self.old in self.stack.used_names():
            messagebox.showwarning('Material in use','Change the film, substrate or reference first.',parent=self)
        elif messagebox.askyesno('Delete material',f'Remove {self.old} from this configuration?',parent=self):
            self.stack.remove_material(self.old)
            self.destroy()

    def apply(self):
        try:
            name = self.name.get().strip()
            if not name:
                raise ValueError('Enter a material name.')
            spec = self.spec()
            if spec['type']=='file':
                data = table(self.stack.base()/local_path(spec['path']), spec['sheet'])
                if data.empty or 'wavelength_nm' not in data:
                    raise ValueError('Required headers: wavelength_nm, n, k')
                interpolate(np.asarray([float(data['wavelength_nm'].iloc[0])]),data)
            self.stack.set_material(self.old,name,spec)
            self.destroy()
        except Exception as exc:
            messagebox.showerror('Check material',str(exc),parent=self)

    def plot(self):
        try:
            spec, base = self.spec(), self.stack.base()
            limits = self.stack.window.get().strip()
            lo,hi = map(float,limits.split(',')) if limits else (400,800)
            if not 0<lo<hi or not isfinite(hi):
                raise ValueError('Check Measurement wavelength range.')
        except Exception as exc:
            messagebox.showerror('Preview',str(exc),parent=self)
            return
        self.invalidate()
        revision = self.revision
        self.note.set('Loading optical constants…')
        result = queue.Queue()
        w = np.linspace(lo,hi,501)
        def worker():
            try:
                result.put(load_material(w,spec,base))
            except Exception as exc:
                result.put(str(exc))
        def poll():
            if revision!=self.revision:
                return
            if result.empty():
                self.after(60,poll)
                return
            nk = result.get()
            if isinstance(nk,str):
                self.note.set(nk)
                return
            axes = self.figure.subplots(2,1,sharex=True)
            for ax,y,label,color in zip(axes,[nk.real,nk.imag],['n','k'],['#00736e','#ae5023']):
                ax.plot(w,y,color=color,lw=1.7)
                ax.set_ylabel(label,rotation=0,labelpad=12)
                ax.grid(alpha=.2)
                ax.ticklabel_format(useOffset=False)
            axes[1].set_xlabel('Wavelength (nm)')
            self.note.set(f'{self.name.get()}   ·   {lo:g}–{hi:g} nm   ·   {self.kind.get()}')
            self.graph.draw_idle()
        threading.Thread(target=worker,daemon=True).start()
        self.after(60,poll)
