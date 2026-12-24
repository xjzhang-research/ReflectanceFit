"""Incoherent averaging over layer 1 thickness, with all other layers held common."""
from functools import lru_cache
import numpy as np
from scipy.special import roots_legendre
from scipy.ndimage import gaussian_filter1d

from optics import reflectance


SIGMA = 'thickness_sigma_nm'


def settings(cfg):
    spec = cfg.get('thickness_distribution', {})
    if not spec.get('enabled', False):
        return None
    if cfg.get('roughness', {}).get('mode', 'none') != 'none':
        raise ValueError('Choose Thickness Distribution or Surface Roughness, not both.')
    if not cfg.get('layers'):
        raise ValueError('Thickness Distribution requires a top film.')
    if spec.get('mode', 'gaussian') != 'gaussian':
        raise ValueError('Only Gaussian thickness distributions are supported.')
    sigma = float(spec.get('sigma_nm', 0))
    if not np.isfinite(sigma) or sigma < 0:
        raise ValueError('Thickness distribution σ must be finite and nonnegative.')
    if spec.get('fit') and ('bounds_nm' not in spec or 'sigma_nm' not in spec):
        raise ValueError('Provide the initial σ and bounds in nm.')
    return spec


@lru_cache(maxsize=6)
def _rule(n):
    return roots_legendre(n)


def average(w, films, substrate, angle, polarization, sigma):
    """Integrate R, never amplitudes. A local patch remains a coherent stack.

    The top film parameter is the Gaussian centre. Local thickness is restricted
    to nonnegative values, independently of the search bounds on the centre.
    """
    if not np.isfinite(sigma) or sigma < 0:
        raise ValueError('Invalid thickness distribution σ.')
    if sigma == 0:
        return reflectance(w, films, substrate, angle, polarization)
    material, centre = films[0]
    if not np.isfinite(centre) or centre < 0:
        raise ValueError('Invalid top film thickness.')
    left = max(-8., -centre/sigma)
    previous = None
    # Gauss-Legendre in standard deviations integrates a truncated normal
    # continuously even when the centre approaches the substrate plane.
    for order in (48, 96, 192, 384, 768, 1536):
        x, weights = _rule(order)
        z = left + (8.-left)*0.5*(x+1)
        weights = weights * np.exp(-0.5*z*z)
        weights /= weights.sum()
        samples = centre + sigma*z
        result = np.zeros(len(w))
        # Batch only the top-layer phase. All lower interfaces are shared.
        batch = max(1, 160000//len(w))
        for start in range(0, order, batch):
            sl = slice(start, start+batch)
            stack = [(material, samples[sl, None]), *films[1:]]
            spectra = reflectance(w, stack, substrate, angle, polarization)
            result += np.einsum('i,ij->j', weights[sl], spectra)
        if previous is not None and np.max(np.abs(result-previous)) < 1e-8:
            return result
        previous = result
    raise ValueError('Thickness averaging did not converge. Check σ, wavelength and optical constants.')


def grid_seed(model, lo, hi, y):
    """Fast additional start for a free centre and width; never the reported fit.

    Convolve a coarse grid of uniform predictions along thickness only.
    With fixed calibration and reference this is linear in reflectance.
    Re-evaluate and refine with direct quadrature in the actual objective.
    """
    step = min(6., (hi[0]-lo[0])/30)
    # Bound work and memory for very large windows.
    limit = min(6000, 2000000 // len(y))
    if limit < 50:
        return None
    start = max(0., lo[0]-6*hi[1])
    end = hi[0]+6*hi[1]
    step = max(step, (end-start)/(limit-1))
    grid = np.linspace(start, end, int(np.ceil((end-start)/step))+1)
    step = grid[1]-grid[0]
    valid = (grid >= lo[0]) & (grid <= hi[0])
    if not valid.any():
        return None
    raw = np.array([model([d, 0.]) for d in grid])
    best = np.inf
    seed = None
    for sigma in np.linspace(lo[1], hi[1], 11):
        if sigma == 0:
            predicted = raw
        else:
            def smooth(a):
                return gaussian_filter1d(a, sigma/step, axis=0, mode='constant', truncate=6.)
            predicted = smooth(raw)/smooth(np.ones(len(grid)))[:, None]
        loss = np.mean((predicted[valid]-y)**2, axis=1)
        j = np.argmin(loss)
        if loss[j] < best:
            best = loss[j]
            seed = np.array([grid[valid][j], sigma])
    return seed
