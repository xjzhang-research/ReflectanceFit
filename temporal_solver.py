"""Candidate selection and sparse nonlinear temporal MAP. No optics tied to a material."""
import numpy as np
from scipy.optimize import least_squares
from scipy.sparse import coo_matrix, vstack


def automatic(r):
    return r['relation']=='linear' and r.get('rate','auto')=='auto'


def edge(a, b, dt, rules):
    """Process penalty for adjacent candidate sets. Unknown drift is profiled later."""
    score=np.zeros((len(a),len(b)))
    for j,r in enumerate(rules):
        if r['relation'] in ('linear','random_walk'):
            v=r['rate'] if r['relation']=='linear' and not automatic(r) else 0.
            score+=(b[None,:,j]-a[:,None,j]+v*dt)**2/(r['q']**2*dt)
    return score


def path_indices(t, pools, costs, rules):
    """Min-cost candidate sequence. Track two frames for a slope-change prior.
    For automatic rates, fixing the first state makes the correction a terminal
    cost. Shared parameters are tied in the continuous solve, not this seed.
    """
    n=len(t)
    dt=np.diff(t)
    smooth=[(j,r['q']) for j,r in enumerate(rules) if r['relation']=='smooth']
    auto=[(j,r['q']) for j,r in enumerate(rules) if automatic(r)]
    initial=costs[0].copy()
    for j,r in enumerate(rules):
        if r.get('initial_sd') is not None:
            initial+=((pools[0][:,j]-r['initial'])/r['initial_sd'])**2
    if n==1:
        return [int(initial.argmin())]
    edges=[edge(a,b,h,rules)+costs[i+1] for i,(a,b,h) in enumerate(zip(pools,pools[1:],dt))]
    best=np.inf
    for first in (range(len(initial)) if auto else [None]):
        s=initial.copy()
        if first is not None:
            s[np.arange(len(s))!=first]=np.inf
        back=[]
        if smooth:
            pair=s[:,None]+edges[0]
            for i in range(2,n):
                z=pair[:,:,None]+edges[i-1][None,:,:]
                for j,q in smooth:
                    prev=(pools[i-1][None,:,None,j]-pools[i-2][:,None,None,j])/dt[i-2]
                    now=(pools[i][None,None,:,j]-pools[i-1][None,:,None,j])/dt[i-1]
                    z+=(now-prev)**2/(q*q*(dt[i-2]+dt[i-1])/2)
                back.append(z.argmin(axis=0))
                pair=z.min(axis=0)
            s=pair.min(axis=0)
        else:
            for e in edges:
                z=s[:,None]+e
                back.append(z.argmin(axis=0))
                s=z.min(axis=0)
        for j,q in auto:
            s-=(pools[-1][:,j]-pools[0][first,j])**2/(q*q*(t[-1]-t[0]))
        end=int(s.argmin())
        if s[end]<best:
            best=s[end]
            path=[end]
            if smooth:
                path.append(int(pair[:,end].argmin()))
            for pred in reversed(back):
                path.append(int(pred[path[-1],path[-2]] if smooth else pred[path[-1]]))
            result=path[::-1]
    return result


def penalties(t, rules, index, rates, size):
    """Sparse linear operator P and offset b for residuals P @ x + b."""
    rows,cols,values,offset,frames=[],[],[],[],[]
    def add(i,terms,b,sd):
        for col,value in terms:
            rows.append(len(offset))
            cols.append(col)
            values.append(value/sd)
        offset.append(b/sd)
        frames.append(i)
    for j,r in enumerate(rules):
        rel=r['relation']
        a=index[:,j]
        if r.get('initial_sd') is not None:
            add(0,[(a[0],1)],-r['initial'],r['initial_sd'])
        for i,h in enumerate(np.diff(t),1):
            if rel in ('linear','random_walk'):
                terms=[(a[i],1),(a[i-1],-1)]
                delta=0
                if j in rates:
                    terms.append((rates[j],h))
                elif rel=='linear':
                    delta=r['rate']*h
                add(i,terms,delta,r['q']*np.sqrt(h))
            if rel=='smooth' and i>=2:
                g=t[i-1]-t[i-2]
                add(i,[(a[i],1/h),(a[i-1],-1/h-1/g),(a[i-2],1/g)],0,r['q']*np.sqrt((h+g)/2))
    matrix=coo_matrix((values,(rows,cols)),shape=(len(offset),size)).tocsr()
    return matrix,np.array(offset),np.array(frames,dtype=int)


def optimize_blocks(start, bounds, index, data, noise, P, b, rules, rates, t, window):
    """Two overlapping block sweeps on the full score, including boundary links.
    This is an optional approximation. Shared variables are updated globally.
    """
    from scipy.optimize import OptimizeResult
    x=start.copy()
    n=len(data)
    shared=[j for j,r in enumerate(rules) if r['relation']=='shared']
    local=[j for j in range(len(rules)) if j not in shared]
    evaluations=0

    def update(frame_ids, free):
        nonlocal evaluations
        if not len(free):
            return
        # Keep external frames fixed but include every prior that touches this block.
        affected=np.unique(P[:,free].nonzero()[0])
        penalty=P[affected]
        offset=b[affected]
        ids=index[frame_ids]
        counts=[len(data[i].y) for i in frame_ids]
        columns=np.searchsorted(free,ids)
        included=np.isin(ids,free)
        rr,cc=np.nonzero(np.repeat(included,counts,axis=0))
        jj=columns[np.repeat(np.arange(len(ids)),counts)[rr],cc]
        S=coo_matrix((np.ones(len(rr),bool),(rr,jj)),shape=(sum(counts),len(free)))
        sparsity=vstack([S,penalty[:,free].astype(bool)],format='csr')
        def residual(z):
            p=x.copy()
            p[free]=z
            parts=[(data[i].model(p[index[i]])-data[i].y)/noise for i in frame_ids]
            return np.concatenate(parts+[penalty@p+offset])
        kwargs=dict(jac_sparsity=sparsity,tr_solver='lsmr') if len(free)>1 else {}
        sol=least_squares(residual,x[free],bounds=tuple(a[free] for a in bounds),x_scale='jac',
                          ftol=1e-8,xtol=1e-8,gtol=1e-8,max_nfev=200,**kwargs)
        if not sol.success:
            raise RuntimeError('A window did not converge: '+sol.message)
        evaluations+=sol.nfev
        x[free]=sol.x

    windows=list(range(0,n-window,max(1,window//2)))+[n-window]
    for order in [windows,windows[::-1]]:
        if local:
            for left in order:
                frames=np.arange(left,left+window)
                update(frames,np.unique(index[frames][:,local]))
                for j,col in rates.items():
                    x[col]=(x[index[0,j]]-x[index[-1,j]])/(t[-1]-t[0])
        if shared:
            update(np.arange(n),np.unique(index[0,shared]))
    cost=np.sum((P@x+b)**2)+sum(np.sum(((d.model(p)-d.y)/noise)**2) for d,p in zip(data,x[index]))
    return OptimizeResult(x=x,cost=cost/2,success=True,nfev=evaluations,
                          message='Approximate: completed forward and reverse overlapping windows')


def joint(t, data, rules, noise, lo, hi, window=0):
    n,k=len(t),len(rules)
    pools=[d.pool for d in data]
    costs=[d.loss/noise**2 for d in data]
    path=path_indices(t,pools,costs,rules)
    local=[int(c.argmin()) for c in costs]
    # Shared values use the same variable index in every spectral block.
    ids=np.arange(n*k).reshape(n,k)
    for j,r in enumerate(rules):
        if r['relation']=='shared':
            ids[:,j]=ids[0,j]
    unique,inv=np.unique(ids,return_inverse=True)
    index=inv.reshape(n,k)
    active=[j for j,r in enumerate(rules) if automatic(r) and n>1]
    rates={j:len(unique)+i for i,j in enumerate(active)}
    size=len(unique)+len(active)
    P,b,frame=penalties(t,rules,index,rates,size)
    sizes=[len(d.y) for d in data]
    block=0<window<n
    residual_count=sum(sizes)+P.shape[0]
    if not block:
        rows=np.repeat(np.arange(sum(sizes)),k)
        cols=np.repeat(index,sizes,axis=0).ravel()
        S=coo_matrix((np.ones(len(rows),bool),(rows,cols)),shape=(sum(sizes),size))
        sparse=vstack([S,P.astype(bool)],format='csr')
    lower=np.r_[lo[unique%k],np.full(len(active),-np.inf)]
    upper=np.r_[hi[unique%k],np.full(len(active),np.inf)]
    def residual(x):
        return np.concatenate([(d.model(p)-d.y)/noise for d,p in zip(data,x[index])]+[P@x+b])
    attempts=[]
    starts=[]
    best=None
    for label,choice in [('sequence',path),('spectral',local)]:
        a=np.stack([pool[j] for pool,j in zip(pools,choice)])
        for j,r in enumerate(rules):
            if r['relation']=='shared':
                a[:,j]=np.median(a[:,j])
        drift=[(a[0,j]-a[-1,j])/(t[-1]-t[0]) for j in active]
        start=np.r_[a.ravel()[unique],drift]
        if any(np.allclose(start,x,rtol=1e-7,atol=1e-6) for x in starts):
            continue
        starts.append(start)
        print(f'Joint MAP / {label} start, {size} unknowns, {residual_count} residuals',flush=True)
        # SciPy sparse TRF needs at least two variables for the 2-D subspace.
        if block:
            sol=optimize_blocks(start,(lower,upper),index,data,noise,P,b,rules,rates,t,window)
        else:
            kwargs=dict(jac_sparsity=sparse,tr_solver='lsmr') if size>1 else {}
            sol=least_squares(residual,start,method='trf',bounds=(lower,upper),
                              x_scale='jac',ftol=1e-9,xtol=1e-9,gtol=1e-9,max_nfev=200,**kwargs)
        attempts.append(dict(start=label,success=bool(sol.success),score=float(2*sol.cost),
                             evaluations=sol.nfev,message=sol.message))
        if sol.success and (best is None or sol.cost<best.cost):
            best=sol
            winner=label
    if best is None:
        raise RuntimeError(f'No joint fit converged: {attempts}')
    penalty=np.bincount(frame,weights=(P@best.x+b)**2,minlength=n)
    return best.x[index],penalty,{j:float(best.x[col]) for j,col in rates.items()},dict(
        selected_start=winner,attempts=attempts,unknowns=size,residual_count=residual_count,window=window if block else 0,approximate=block)


def sequential(t,data,rules,noise,lo,hi):
    """Causal plug-in MAP. A shared parameter is learned once on the first valid frame."""
    history=[]
    penalty=[]
    rates={}
    for i,d in enumerate(data):
        free=np.array([i==0 or r['relation']!='shared' for r in rules])
        def expand(x):
            p=history[0].copy() if i else np.empty(len(rules))
            p[free]=x
            return p
        terms=[]
        for j,r in enumerate(rules):
            rel=r['relation']
            if not i:
                if r.get('initial_sd') is not None:
                    terms.append((j,r['initial'],r['initial_sd']))
                continue
            h=t[i]-t[i-1]
            prev=history[-1][j]
            if rel in ('random_walk','linear'):
                if automatic(r) and i==1:
                    continue
                v=0.
                if rel=='linear':
                    v=(history[0][j]-prev)/(t[i-1]-t[0]) if automatic(r) else r['rate']
                terms.append((j,prev-v*h,r['q']*np.sqrt(h)))
            if rel=='smooth' and i>1:
                g=t[i-1]-t[i-2]
                target=prev+h*(prev-history[-2][j])/g
                terms.append((j,target,h*r['q']*np.sqrt((g+h)/2)))
        def prior(p):
            return np.array([(p[j]-target)/sd for j,target,sd in terms])
        def residual(x):
            p=expand(x)
            return np.r_[(d.model(p)-d.y)/noise,prior(p)]
        trials=[]
        if free.any():
            starts=list(d.pool)
            if i:
                starts.append(history[-1])
            for start in starts:
                result=least_squares(residual,start[free],bounds=(lo[free],hi[free]),x_scale='jac',max_nfev=300)
                if result.success:
                    trials.append(result)
            if not trials:
                raise RuntimeError(f'Sequential MAP did not converge at coordinate {t[i]}')
            p=expand(min(trials,key=lambda a:a.cost).x)
        else:
            p=history[0].copy()
        history.append(p)
        penalty.append(np.sum(prior(p)**2))
        print(f'Sequential MAP {i+1}/{len(t)}',flush=True)
    if len(t)>1:
        rates={j:float((history[0][j]-history[-1][j])/(t[-1]-t[0]))
               for j,r in enumerate(rules) if automatic(r)}
    return np.array(history),np.array(penalty),rates,dict(selected_start='causal')

