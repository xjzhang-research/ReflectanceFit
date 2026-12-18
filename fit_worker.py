"""One process per action. A terminated worker cannot publish into a later job."""
import json
from pathlib import Path
import sys
import numpy as np
from main import fit
from time_series import fit_series
from fit_diagnostics import Snapshot


def execute(job):
    action=job['action']
    base=Path(job['base'])
    if action=='history':
        from thickness_evolution import history
        cfg,rows=history(job['folder'])
        return dict(root=job['folder'],cfg=cfg,rows=rows)
    if action=='fit':
        cfg=job['cfg']
        if 'time_series' in cfg:
            from thickness_evolution import point
            def publish(row):
                print('@EVOLUTION '+json.dumps(point(cfg,row),allow_nan=False),flush=True)
            summary,root=fit_series(cfg,base,False,on_frame=publish)
            frames={f'{r.time_s:g} s  [{i+1}]':r.result_directory
                    for i,r in summary.iterrows() if r.status=='success'}
            return dict(root=str(root),frames=frames)
        _,folder=fit(cfg,base,False,progress=print)
        return dict(root=str(folder),frames={'Single':str(folder)})
    snap=Snapshot(job['folder'],base)
    dest=snap.folder/job['id']
    dest.mkdir()
    layer=job['layer']
    if action=='scan':
        low,high,step=job['range']
        if not np.isfinite([low,high,step]).all() or not 0<=low<high or step<=0 or (high-low)/step>1000000:
            raise ValueError('Require 0 ≤ min < max, step > 0, ≤ 1,000,001 samples')
        grid=low+step*np.arange(int(np.floor((high-low)/step+1e-10))+1)
        scan=snap.scan(layer,grid,job['profile'])
        scan.to_csv(dest/'scan.csv',index=False)
        print('Failed grid points:',scan.Error.astype(bool).sum())
        if len(scan)>20000:
            print('Large scan: plotting may take extra time')
        return dict(dest=str(dest))
    ds=job['candidates'] if action=='compare' else []
    if action=='compare' and (not ds or not np.isfinite(ds).all() or min(ds)<0):
        raise ValueError('Enter nonnegative finite thicknesses')
    curves,table,note=snap.comparison(job['threshold'],job['full'] and not ds,ds,layer)
    curves.to_csv(dest/'curves.csv',index=False)
    if ds:
        table.to_csv(dest/'candidates.csv',index=False)
    print(note)
    return dict(dest=str(dest),note=note)


if __name__=='__main__':
    path=Path(sys.argv[1])
    try:
        result=execute(json.loads(path.read_text(encoding='utf8')))
        path.with_suffix('.done').write_text(json.dumps(result),encoding='utf8')
    except Exception as exc:
        print(f'ERROR: {exc}',flush=True)
        sys.exit(1)

