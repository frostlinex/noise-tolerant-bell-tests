#!/usr/bin/env python3
"""Recomputes the thresholds, noise figures and trial numbers quoted in the paper. Needs numpy and scipy.
These are floating-point model calculations. The inequalities and local bounds they start from are proved by ../verify_all.sh.

    python3 model/thresholds.py            print the tables and write model/noise_curve.csv
"""
import csv, json, os
import numpy as np
from scipy.optimize import minimize, minimize_scalar
HERE = os.path.dirname(os.path.abspath(__file__))
NAMES = ('T10', 'T12', 'T15', 'T15_noiseless', 'T18', 'T24', 'T24S', 'T30')
T = {n: json.load(open(os.path.join(HERE, '..', 'spec', n + '.json'))) for n in NAMES}
SETS = {'T10': ['T10'], 'T12': ['T12'], 'T15': ['T15', 'T15_noiseless'], 'T30': ['T30'], 'T18': ['T18'], 'T24S': ['T24S']}

def white(S, eps):
    """probability that two results agree, for each pair of settings, with white noise eps on the whole state"""
    return 1 - eps + eps / np.array(S['shared_group_order'], float)

def per_pair(S, eps):
    """the same when each entangled pair separately carries white noise eps: <P x P> = (1-eps)^(number of non-identity letters)"""
    enc = {'I': 0, 'X': 1, 'Z': 2, 'Y': 3}; groups = []
    for gens in S['settings']:
        g = {(0,) * S['qubits']}
        for s in gens: g |= {tuple(a ^ enc[c] for a, c in zip(x, s)) for x in g}
        groups.append(g)
    return np.array([[np.mean([(1 - eps) ** sum(c != 0 for c in x) for x in A & B]) for B in groups] for A in groups])

def threshold(S, agree):
    m = len(S['settings']); a = (np.array(S['agree']) * agree + np.array(S['disagree']) * (1 - agree)).sum(); b = 2 * m * S['click']; L = S['claimed_local_bound']
    return (-b + np.sqrt(b * b + 4 * a * L)) / (2 * a) if a > 0 else np.nan

def best_threshold(names, eps): return min(threshold(T[n], white(T[n], eps)) for n in names)

def largest_noise(names, eta):
    best = 0.
    for n in names:
        lo, hi = 0., .6
        if not threshold(T[n], white(T[n], 0)) < eta: continue
        for _ in range(60):
            x = (lo + hi) / 2; t = threshold(T[n], white(T[n], x)); lo, hi = (x, hi) if t < eta else (lo, x)
        best = max(best, lo)
    return best

# Number of trials. In each trial the two settings are drawn uniformly. Y is the score of the trial times m^2 (click terms times m), so E[Y] is
# the score of the inequality and every local model, also one that uses the whole past, has E[Y | past] <= L. The product of 1 + lam (Y - L) is a
# test supermartingale, and by Ville's inequality a value above 1/p rejects local models at level p. Quoted number: ln(1/p) / E[ln(1 + lam (Y - L))].
def growth(Y, P, L):
    mean = (Y * P).sum()
    if mean <= L: return 0.
    top = (1 - 1e-9) / (L - Y.min()); start = (mean - L) / ((Y - L) ** 2 * P).sum(); f = lambda lam: -(P * np.log1p(lam * (Y - L))).sum()
    return -min(minimize_scalar(f, bounds=(0, min(top, u)), method='bounded', options=dict(xatol=1e-14)).fun for u in (2 * start, 5 * start, top))

def trials(S, eta, agree, p=1e-6):
    m = len(S['settings']); A = np.array(S['agree'], float).ravel(); D = np.array(S['disagree'], float).ravel(); c = S['click']; q = agree.ravel(); w = 1 / m ** 2
    Y = np.r_[m * m * A + 2 * m * c, m * m * D + 2 * m * c, m * c, 0]; P = np.r_[w * eta ** 2 * q, w * eta ** 2 * (1 - q), 2 * eta * (1 - eta), (1 - eta) ** 2]
    g = growth(Y, P, S['claimed_local_bound']); return np.log(1 / p) / g if g > 0 else np.inf

# Qubits: state cos(t)|00> + sin(t)|11> with white noise, one marked result per setting, Clauser-Horne inequality, all angles optimised.
def qubit(x, eps, d=2):
    t, a1, a2, b1, b2 = x; c, s = np.cos(t), np.sin(t)
    J = lambda a, b: (1 - eps) * (c * np.cos(a) * np.cos(b) + s * np.sin(a) * np.sin(b)) ** 2 + eps / d ** 2
    M = lambda a: (1 - eps) * ((c * np.cos(a)) ** 2 + (s * np.sin(a)) ** 2) + eps / d
    return J(a1, b1), J(a1, b2), J(a2, b1), J(a2, b2), M(a1), M(b1)

def search(f, starts, seed=0):
    rng = np.random.default_rng(seed); best = None
    for i in range(starts):
        x = [rng.uniform(.02, .8), *rng.uniform(-1.6, 1.6, 4)]
        for _ in range(2): r = minimize(f, x, method='Nelder-Mead', options=dict(maxiter=6000, xatol=1e-10, fatol=1e-14)); x = r.x
        if best is None or r.fun < best.fun: best = r
    return best

def qubit_threshold(eps, d=2):
    def f(x): a, b, c, e, ma, mb = qubit(x, eps, d); q = a + b + c - e; return (ma + mb) / q if q > 1e-12 else 9.
    return search(f, 25).fun

def qubit_trials(eps, eta, p=1e-6):
    def events(x): a, b, c, e, ma, mb = qubit(x, eps); P = np.array([eta ** 2 * a, eta * ma - eta ** 2 * b, eta * mb - eta ** 2 * c, eta ** 2 * e]) / 4; return np.array([4., -4, -4, -4, 0]), np.r_[P, 1 - P.sum()]
    r = search(lambda x: -(lambda Y, P: (Y * P).sum())(*events(x)), 20)
    if r.fun > -1e-9: return np.inf
    g = -minimize(lambda x: -growth(*events(x), 0.), r.x, method='Nelder-Mead', options=dict(maxiter=4000, xatol=1e-9, fatol=1e-15)).fun
    return np.log(1 / p) / g if g > 0 else np.inf

if __name__ == '__main__':
    print('threshold with white noise eps'); print('eps      ' + ' '.join(f'{n:>8s}' for n in SETS) + '    qubit')
    for eps in (0, .01, .02): print(f'{eps:.3f}    ' + ' '.join(f'{best_threshold(v, eps):8.5f}' for v in SETS.values()) + f' {qubit_threshold(eps):8.5f}')
    print('\nqubit test with noise spread over dimension d, eps = 0.01:', ', '.join(f'd={d}: {qubit_threshold(.01, d):.4f}' for d in (2, 8, 16)))
    print('\nlargest white noise (%) at a given efficiency'); print('eta      ' + ' '.join(f'{n:>8s}' for n in SETS))
    for eta in (.45, .499, .55, .6, .75, 1.): print(f'{eta:.3f}    ' + ' '.join(f'{100 * largest_noise(v, eta):8.3f}' for v in SETS.values()))
    print('\nthreshold when every entangled pair carries its own noise eps'); print('eps      ' + ' '.join(f'{n:>8s}' for n in SETS))
    for eps in (.005, .01, .02): print(f'{eps:.3f}    ' + ' '.join(f'{min(threshold(T[n], per_pair(T[n], eps)) for n in v):8.5f}' for v in SETS.values()))
    print('\ntrials for p = 1e-6, eps = 0.01'); print('eta      ' + ' '.join(f'{n:>10s}' for n in SETS) + '      qubit')
    for eta in (.45, .5, .55, .6, .7, .75, .8, .9):
        print(f'{eta:.3f}    ' + ' '.join(f'{min(trials(T[n], eta, white(T[n], .01)) for n in v):10.0f}' for v in SETS.values()) + f' {qubit_trials(.01, eta):10.3g}', flush=True)
    grid = [x / 1000 for x in (0, .05, .1, .2, .3, .5, 1, 2, 3, 4, 5, 6, 8, 10, 12, 14, 16, 18, 20, 22, 25, 28, 30)]
    with open(os.path.join(HERE, 'noise_curve.csv'), 'w', newline='') as f:
        w = csv.writer(f, lineterminator='\n'); w.writerow(['noise_percent', 'qubit', *SETS])
        for e in grid: w.writerow([f'{100 * e:.2f}', f'{qubit_threshold(e):.5f}', *(f'{best_threshold(v, e):.5f}' for v in SETS.values())])
