"""Coherent isotropic multilayer reflection; nm, N=n+ik, exp(-i omega t)."""
import numpy as np
from scipy.special import erf


def bruggeman(a, b, f):
    """Dielectric EMA; f is volume fraction of material a (not void)."""
    ea, eb = np.asarray(a, complex)**2, np.asarray(b, complex)**2
    c = (3*f-1)*ea + (2-3*f)*eb
    disc = np.sqrt(c*c + 8*ea*eb)
    roots = [(c+disc)/4, (c-disc)/4]
    target = f*ea+(1-f)*eb
    # Passive dielectric branch; nearest mixing estimate resolves lossless ties.
    score = [np.abs(e-target) + (np.imag(e)<-1e-10)*1e10 for e in roots]
    eps = np.where(score[0] <= score[1], roots[0], roots[1])
    n = np.sqrt(eps.astype(complex))
    return np.where(np.imag(n)<0, -n, n)


def reflectance(wavelength, films, substrate, angle_deg=0, polarization='unpolarized'):
    """films = [(complex_index_array, thickness_nm), ...], air downwards."""
    w = np.asarray(wavelength, float)
    if np.any(w<=0) or not 0 <= angle_deg < 90:
        raise ValueError('Positive wavelength and 0 <= angle < 90 required')
    if polarization not in ('s', 'p', 'unpolarized'):
        raise ValueError('polarization must be s, p, or unpolarized')
    ns = [np.ones(w.shape, complex)] + [np.broadcast_to(n,w.shape) for n,d in films] + [np.broadcast_to(substrate,w.shape)]
    # q = N*cos(theta). Select outgoing/decaying kz for passive media.
    tangential = np.sin(np.deg2rad(angle_deg))
    qs = []
    for n in ns:
        q = np.sqrt(n*n - tangential**2 + 0j)
        q = np.where((q.imag < -1e-12) | ((np.abs(q.imag)<1e-12)&(q.real<0)), -q, q)
        qs.append(q)
    outputs = []
    for pol in ('s','p'):
        interface = []
        for j in range(len(ns)-1):
            if pol=='s':
                r = (qs[j]-qs[j+1])/(qs[j]+qs[j+1])
            else:
                r = (ns[j+1]**2*qs[j]-ns[j]**2*qs[j+1])/(ns[j+1]**2*qs[j]+ns[j]**2*qs[j+1])
            interface.append(r)
        r = interface[-1]
        for j in range(len(films)-1,-1,-1):
            d = films[j][1]
            # A column of top-film thicknesses broadcasts against wavelength.
            minimum = d if np.isscalar(d) else np.min(d)
            if minimum < 0:
                raise ValueError('Negative thickness')
            phase = np.exp(4j*np.pi*qs[j+1]*d/w)
            r = (interface[j]+r*phase)/(1+interface[j]*r*phase)
        outputs.append(np.abs(r)**2)
    return outputs[0] if polarization=='s' else outputs[1] if polarization=='p' else (outputs[0]+outputs[1])/2


def build_films(w, layers, indices, roughness, rough_value):
    films = [(indices[x['material']], x['thickness_nm']) for x in layers]
    # Explicit, additive transition between adjacent dense layers.
    for i in range(len(layers)-1, 0, -1):
        r = layers[i].get('interface_ema', {})
        if r.get('enabled'):
            f = r.get('solid_fraction', 0.5)
            if not 0 <= f <= 1 or not np.isfinite(r['value_nm']) or r['value_nm'] < 0:
                raise ValueError('Invalid interface EMA')
            if r['value_nm']:
                films.insert(i,(bruggeman(films[i][0],films[i-1][0],f),r['value_nm']))
    mode = roughness.get('mode','none')
    if mode=='none' or rough_value==0:
        return films
    if not films:
        raise ValueError('Surface roughness requires a top film')
    top, d = films[0]
    air = np.ones_like(top)
    if mode=='ema':
        # Added overlayer: top bulk film thickness d excludes EMA thickness.
        f = roughness.get('solid_fraction',0.5)
        if not 0<=f<=1:
            raise ValueError('EMA fraction must be in [0,1]')
        return [(bruggeman(top,air,f),rough_value)] + films
    if mode=='gaussian':
        # Gaussian height CDF, -3sigma .. +3sigma about mean top surface.
        # Truncate top bulk by 3sigma so d remains mean-surface-to-bottom.
        if d < 3*rough_value:
            raise ValueError('Gaussian top film requires d >= 3*sigma')
        count = int(roughness.get('slices',30))
        if count < 6:
            raise ValueError('Use at least 6 graded slices')
        edges = np.linspace(-3*rough_value,3*rough_value,count+1)
        centers = (edges[:-1]+edges[1:])/2
        graded = [(bruggeman(top,air,0.5*(1+erf(z/(np.sqrt(2)*rough_value)))), edges[1]-edges[0]) for z in centers]
        return graded + [(top,d-3*rough_value)] + films[1:]
    raise ValueError('roughness mode must be none, ema, or gaussian')
