"""Shared specification for the series editor and temporal solvers."""
from copy import deepcopy
import math

MODES = {'Independent':'independent', 'Warm Start':'warm', 'Sequential MAP':'sequential', 'Joint MAP':'joint'}
RELATIONS = {'Fixed':'fixed', 'Independent':'independent', 'Shared':'shared',
             'Random walk':'random_walk', 'Linear trend':'linear', 'Smoothness':'smooth'}
AXES = {'Seconds':'s', 'Minutes':'min', 'Cycles':'cycle', 'Custom':'custom'}


def specs(cfg):
    # Values point into cfg. Keep these keys consistent with main.prepare_model.
    for i, layer in enumerate(cfg['layers'], 1):
        yield f"d_{i}_{layer['material']}_nm", layer, 'thickness_nm', True
    for i, layer in enumerate(cfg['layers'][1:], 2):
        obj = layer.get('interface_ema', {})
        if obj.get('enabled'):
            yield f'interface_{i}_nm', obj, 'value_nm', False
    if cfg.get('roughness', {}).get('mode', 'none') != 'none':
        yield 'roughness_nm', cfg['roughness'], 'value_nm', False
    if cfg.get('thickness_distribution', {}).get('enabled'):
        yield 'thickness_sigma_nm', cfg['thickness_distribution'], 'sigma_nm', False
    if 'scale' in cfg:
        yield 'intensity_scale', cfg['scale'], 'value', False


def options(cfg):
    return cfg.get('time_series', {}).get('temporal', {})


def unit(cfg):
    opt = options(cfg)
    axis = opt.get('axis', 's')
    return opt.get('unit','unit') if axis == 'custom' else axis


def axis_label(cfg):
    u = unit(cfg)
    return 'Cycle' if u == 'cycle' else f'Time ({u})'


def positive(value, label):
    try:
        x = float(value)
    except (TypeError, ValueError):
        x = 0
    if not math.isfinite(x) or x <= 0:
        raise ValueError(f'{label} must be finite and positive')
    return x


def configure(cfg):
    c = deepcopy(cfg)
    opt = options(c)
    if opt.get('axis', 's') not in AXES.values() or not unit(c).strip():
        raise ValueError('Choose a time axis and a nonempty unit.')
    mode = opt.get('mode', 'independent')
    if mode == 'independent':
        return c
    if mode not in ('joint', 'sequential'):
        raise ValueError('Unknown temporal mode')
    opt['noise'] = positive(opt.get('noise'), 'Spectral error SD')
    window = opt.get('window',0)
    if not isinstance(window,int) or window<0 or window in (1,2):
        raise ValueError('Use 0 for the full sequence or an integer window of 3 or more.')
    rules = opt.setdefault('parameters', {})
    known = set()
    for key, obj, field, default in specs(c):
        known.add(key)
        rule = rules.setdefault(key, {})
        rel = rule.setdefault('relation', 'independent' if obj.get('fit', default) else 'fixed')
        if rel not in RELATIONS.values():
            raise ValueError(f'{key}: invalid temporal relation')
        obj['fit'] = rel != 'fixed'
        if rel in ('linear', 'random_walk', 'smooth'):
            rule['q'] = positive(rule.get('q'), key + ' process SD')
        if rel == 'linear' and rule.get('rate','auto') != 'auto':
            rate = float(rule['rate'])
            if not math.isfinite(rate):
                raise ValueError(f'{key}: rate must be finite')
            rule['rate'] = rate
        if rel != 'fixed' and rule.get('initial_sd') is not None:
            rule['initial_sd'] = positive(rule['initial_sd'], key + ' initial SD')
            rule['initial'] = float(rule.get('initial', obj[field]))
            if not math.isfinite(rule['initial']):
                raise ValueError(f'{key}: initial prior mean must be finite')
    unknown = set(rules) - known
    if unknown:
        raise ValueError('Film stack changed. Reopen Temporal settings to review: ' + ', '.join(sorted(unknown)))
    return c

