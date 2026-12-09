from dataclasses import dataclass
import numpy as np

@dataclass(frozen=True)
class Spectrum:
    mean: np.ndarray
    range: np.ndarray
    count: np.ndarray
    dropped_zero_count: int = 0

def spectrum(mean, ranges, count):
    arrays = tuple(np.asarray(x, dtype=float) for x in (mean, ranges, count))
    if any(x.ndim != 1 for x in arrays) or len({len(x) for x in arrays}) != 1:
        raise ValueError('Spectrum mean, range and count must be equal-length one-dimensional arrays')
    if any(not np.all(np.isfinite(x)) for x in arrays):
        raise ValueError('Spectrum contains missing or non-finite numeric data')
    m, r, n = arrays
    if np.any(r < 0) or np.any(n < 0):
        raise ValueError('Range and count must be non-negative')
    active = n > 0
                                                                           
    return Spectrum(m[active].copy(), r[active].copy(), n[active].copy(), int(np.sum(~active)))

def parameters(cfg):
    p = cfg['fatigue_parameters']
    vals = [p['S_corr_MPa'], p['beta_base'], p['thickness_reference_mm']]
    if not all(np.isfinite(v) and v > 0 for v in vals):
        raise ValueError('S_corr, beta and reference thickness must be finite positive')
    if not np.isfinite(p['thickness_exponent']):
        raise ValueError('Thickness exponent must be finite')
    for name in ('1', 'other'):
        z = p['sn_classes'][name]
        if not all(np.isfinite(z[k]) for k in ('log10_a1', 'log10_a2')):
            raise ValueError('S-N constants must be finite')
        if z['log10_a2'] <= z['log10_a1']:
            raise ValueError('The inherited continuous p=5/p=3 knee requires a2>a1')
    return p

def beta_for_thickness(thickness, cfg):
    p = parameters(cfg)
    t = np.asarray(thickness, dtype=float)
    if np.any(~np.isfinite(t)) or np.any(t <= 0):
        raise ValueError('Thickness must be finite positive, in mm')
    return p['beta_base'] * np.maximum(1., (t / p['thickness_reference_mm']) ** p['thickness_exponent'])

def material_vectors(a, cls, beta, cfg):
    a = np.atleast_1d(np.asarray(a, dtype=float))
    if a.ndim != 1 or np.any(~np.isfinite(a)):
        raise ValueError('Coefficients must be a finite one-dimensional array')
    p = cfg['fatigue_parameters']
    b = np.broadcast_to(np.asarray(p['beta_base'] if beta is None else beta, dtype=float), a.shape)
    c = np.broadcast_to(np.asarray(cls), a.shape)
    if np.any(~np.isfinite(b)) or np.any(b <= 0) or np.any(~np.isin(c, [1, 2, 3])):
        raise ValueError('Positive beta and member classes 1, 2 or 3 required')
    a1 = np.where(c == 1, 10.**p['sn_classes']['1']['log10_a1'], 10.**p['sn_classes']['other']['log10_a1'])
    a2 = np.where(c == 1, 10.**p['sn_classes']['1']['log10_a2'], 10.**p['sn_classes']['other']['log10_a2'])
    return a, b, a1, a2

def damage(a, spec, cfg, cls=2, beta=None, mean=True, return_domain=False):

    if not isinstance(spec, Spectrum):
        spec = spectrum(*spec)
    a, b, a1, a2 = material_vectors(a, cls, beta, cfg)
    if not len(spec.count):
        d = np.zeros_like(a); valid = np.ones(a.shape, dtype=bool)
        return (d, valid) if return_domain else d
    with np.errstate(over='ignore', invalid='ignore', divide='ignore'):
        x = (b * np.abs(a))[:, None] * spec.range[None, :]
        if mean:
            den = 1. - np.maximum(a[:, None] * spec.mean[None, :] / cfg['fatigue_parameters']['S_corr_MPa'], 0.)
            valid = np.all(den > 0., axis=1)
            np.divide(x, den, out=x, where=den > 0.)
        else:
            valid = np.ones(a.shape, dtype=bool)

        x2 = x * x
        g = x2 * x / a1[:, None]
        g *= np.minimum(1., x2 * (a1 / a2)[:, None])
        d = np.sum(g * spec.count[None, :], axis=1)
    d[~valid] = np.inf
    if np.any(np.isnan(d)):
        raise FloatingPointError('NaN in damage evaluation')
    return (d, valid) if return_domain else d

def damage_reference(a, spec, cfg, cls=2, beta=None, mean=True):
                                                                                    
    if not isinstance(spec, Spectrum): spec = spectrum(*spec)
    a, b, a1, a2 = material_vectors(a, cls, beta, cfg)
    if not len(spec.count): return np.zeros_like(a)
    den = 1 - np.maximum(a[:, None] * spec.mean[None, :] / cfg['fatigue_parameters']['S_corr_MPa'], 0.) if mean else np.ones((len(a), len(spec.count)))
    with np.errstate(divide='ignore', invalid='ignore', over='ignore'):
        x = b[:, None] * np.abs(a[:, None]) * spec.range / den
        g = np.where(x < np.sqrt(a2/a1)[:, None], x**5/a2[:, None], x**3/a1[:, None])
        d = (g * spec.count).sum(axis=1)
    d[np.any(den <= 0, axis=1)] = np.inf
    return d

def interval(lo, hi, spec, cfg, cls=2, beta=None):
    lo = np.atleast_1d(np.asarray(lo, dtype=float)); hi = np.atleast_1d(np.asarray(hi, dtype=float))
    if lo.shape != hi.shape or np.any(~np.isfinite(lo)) or np.any(~np.isfinite(hi)) or np.any(lo > hi):
        raise ValueError('Finite equal-shaped lo<=hi required')
    c = np.broadcast_to(np.asarray(cls), lo.shape)
    b = np.broadcast_to(np.asarray(cfg['fatigue_parameters']['beta_base'] if beta is None else beta), lo.shape)
    nearest = np.clip(0., lo, hi)

    cross = (lo < 0) & (hi > 0)
    far = np.where(hi <= 0, lo, hi)
    aa = np.r_[nearest, far, lo[cross]]
    values, valid = damage(aa, spec, cfg, np.r_[c, c, c[cross]], np.r_[b, b, b[cross]], return_domain=True)
    n = len(lo); lower = values[:n]; upper = values[n:2*n].copy()
    upper[cross] = np.maximum(upper[cross], values[2*n:])
    domain = valid[n:2*n].copy(); domain[cross] &= valid[2*n:]
    return lower, upper, domain

def goal(a, specs, cfg):
    a = np.asarray(a, dtype=float)
    if a.ndim != 2 or a.shape[1] != 2:
        raise ValueError('Goal expects points x two channel coefficients')
    return float(np.max(sum(damage(a[:, i], specs[ch], cfg) for i, ch in enumerate(('My', 'Mz')))))

def goal_domain(a, specs, cfg):

    a = np.asarray(a, dtype=float)
    if a.ndim != 2 or a.shape[1] != 2 or np.any(~np.isfinite(a)):
        raise ValueError('Goal domain expects finite points x two coefficients')
    sc = parameters(cfg)['S_corr_MPa']
    with np.errstate(over='ignore', invalid='ignore'):
        return bool(all(np.all(1. - np.maximum(a[:, i, None] * specs[ch].mean[None, :] / sc, 0.) > 0.)
                        for i, ch in enumerate(('My', 'Mz'))))

def goal_interval(lo, hi, specs, cfg):
    vals = [interval(lo[:, i], hi[:, i], specs[ch], cfg) for i, ch in enumerate(('My', 'Mz'))]
    return float(np.max(sum(v[0] for v in vals))), float(np.max(sum(v[1] for v in vals))), bool(all(np.all(v[2]) for v in vals))

def coefficient_audit(lo, hi, ref, atol, rtol):
                                                                                  
    scale = np.maximum.reduce([np.abs(lo), np.abs(hi), np.abs(ref)])
    tol = atol + rtol * scale
    violation = np.maximum.reduce([lo-ref, ref-hi, np.zeros_like(ref)])
    excess = np.maximum(violation-tol, 0.)
    return float(np.max(violation)), float(np.max(excess)), int(np.sum(violation > tol))
