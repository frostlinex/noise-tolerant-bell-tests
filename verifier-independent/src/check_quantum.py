#!/usr/bin/env python3
"""Layer 2: quantum value.

(a) numeric: |Phi> is built as an explicit tensor product of n Bell pairs in the order A1 B1 A2 B2 ..., the qubits
    are reordered to (A1..An)(B1..Bn), white noise is added as an explicit density matrix, joint-eigenbasis
    projectors come from explicit matrices, each detector is given an explicit "no-click" POVM element
    (1-eta)*identity and eta*P_a for the clicks; the expected score is the full sum over all outcomes incl. no-click.
(b) exact: the same expectation as a polynomial in eta with Fraction arithmetic from integer projector matrices.
(c) comparison with the claimed coefficients and with eta_crit_decimal.
"""
import os, sys
from fractions import Fraction as F
from decimal import Decimal, getcontext
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_settings import load, analyse, TESTS

getcontext().prec = 60
rng = np.random.default_rng(20261225)


def bell_state(n):
    """explicit tensor product of n Bell pairs, returned as vector on (A1..An)(B1..Bn)"""
    phi = np.array([1.0, 0, 0, 1.0]) / np.sqrt(2)
    v = np.array([1.0])
    for _ in range(n):
        v = np.kron(v, phi)
    v = v.reshape((2,) * (2 * n))                       # axes A1 B1 A2 B2 ...
    order = [2 * j for j in range(n)] + [2 * j + 1 for j in range(n)]
    return v.transpose(order).reshape(-1)


def born_numeric(n, N, m, K):
    """p_ideal[A,a,B,b] = <Phi| P_a x P_b |Phi>, floats, from the state vector"""
    P = N.astype(float) / K                              # m,K,K,K projectors
    psi = bell_state(n).reshape(K, K)                    # psi[x,y] amplitude of |x>_A |y>_B
    # (P_a x P_b)|Phi> as matrix = P_a psi P_b^T ; amplitude overlap with psi
    left = np.einsum("Aaxy,yz->Aaxz", P, psi)            # P_a psi
    # <psi| P_a psi P_b^T> = sum_{x,w} psi[x,w] * (P_a psi)[x,z] * P_b[w,z]
    tmp = np.einsum("xw,Aaxz->Aawz", psi, left)
    return np.einsum("Aawz,Bbwz->AaBb", tmp, P)


def full_operator_check(n, N, m, K, V, pairs, p_noisy):
    """brute-force rho (4^n x 4^n) and Kronecker products for a few setting pairs"""
    v = bell_state(n)
    rho = V * np.outer(v, v) + (1 - V) * np.eye(K * K) / (K * K)
    assert abs(np.trace(rho) - 1) < 1e-12
    worst = 0.0
    for A, B in pairs:
        for a in range(K):
            for b in range(K):
                op = np.kron(N[A, a] / K, N[B, b] / K)
                worst = max(worst, abs(np.sum(rho * op) - p_noisy[A, a, B, b]))
    return worst


ok_all = True
for t in TESTS:
    d = load(t)
    res, WW, agree, orders, N = analyse(t, d)
    m, K, n = res["m"], res["K"], res["n"]
    W = WW.reshape(m, K, m, K)
    ag = agree.astype(bool)
    click, bound = d["click"], d["claimed_local_bound"]
    # exact ideal probabilities as integers / K^3
    NN = N.reshape(m * K, K * K)
    born_int = (NN @ NN.T).reshape(m, K, m, K)           # p_ideal * K^3
    p_ideal = born_numeric(n, N, m, K)
    dev = np.abs(p_ideal - born_int / K ** 3).max()
    print("== %s : m=%d n=%d" % (t, m, n))
    print("   ideal Born probabilities: state vector vs exact integers, max deviation %.2e; normalisation error %.2e"
          % (dev, np.abs(p_ideal.sum(axis=(1, 3)) - 1).max()))
    if dev > 1e-12:
        ok_all = False
    for c in d["claims"]:
        V = F(c["V"])
        # exact agreement probabilities for all setting pairs
        A2 = F(0)
        exact_PA = {}
        for A in range(m):
            for B in range(m):
                good = int(born_int[A][:, B][ag[A][:, B]].sum())
                cnt = int(ag[A][:, B].sum())
                PA = V * F(good, K ** 3) + (1 - V) * F(cnt, K * K)
                exact_PA[A, B] = PA
                assert PA == V + (1 - V) / int(orders[A, B])      # closed form, only as a cross-check
                A2 += PA * d["agree"][A][B] + (1 - PA) * d["disagree"][A][B]
        A1 = F(click) * 2 * m
        # numeric route incl. loss, explicit POVMs with no-click outcomes
        p_noisy = float(V) * p_ideal + (1 - float(V)) / K ** 2
        PAnum = (p_noisy * ag).sum(axis=(1, 3))
        e1 = max(abs(PAnum[A, B] - float(exact_PA[A, B])) for A in range(m) for B in range(m))
        pairs = [(0, 0), (0, m - 1)] + [tuple(int(x) for x in rng.integers(0, m, 2)) for _ in range(4 if n == 3 else 2)]
        e2 = full_operator_check(n, N, m, K, float(V), pairs, p_noisy)
        e3 = 0.0
        for eta in (0.3, 0.5, 0.77, 1.0):
            # joint table with outcome K = no click; marginals from the reduced state (sum over the other side's POVM = 1)
            both = eta * eta * p_noisy
            mA = p_noisy.sum(axis=3)            # m,K,m : Alice marginal for each Bob setting (must not depend on it)
            mB = p_noisy.sum(axis=1)            # m,m,K
            onlyA = eta * (1 - eta) * mA
            onlyB = eta * (1 - eta) * mB
            tot = both.sum(axis=(1, 3)) + onlyA.sum(axis=1) + onlyB.sum(axis=2) + (1 - eta) ** 2
            assert np.abs(tot - 1).max() < 1e-12
            # P(Alice clicks | A) evaluated with Bob setting 0 (no-signalling: all equal)
            PcA = (both.sum(axis=(1, 3)) + onlyA.sum(axis=1))
            PcB = (both.sum(axis=(1, 3)) + onlyB.sum(axis=2))
            assert np.ptp(PcA) < 1e-12 and np.ptp(PcB) < 1e-12
            score = (both * W).sum() + click * (PcA[:, 0].sum() + PcB[0, :].sum())
            poly = float(A2) * eta ** 2 + float(A1) * eta
            e3 = max(e3, abs(score - poly))
        cA2, cA1 = F(c["quantum_eta2_coefficient"]), F(c["quantum_eta_coefficient"])
        a, b, L = Decimal(A2.numerator) / A2.denominator, Decimal(A1.numerator) / A1.denominator, Decimal(bound)
        eta_c = (-b + (b * b + 4 * a * L).sqrt()) / (2 * a)      # larger root of a x^2 + b x - L, a>0
        rounded = eta_c.quantize(Decimal("1e-9"))
        good = (A2 == cA2) and (A1 == cA1) and (abs(Decimal(repr(c["eta_crit_decimal"])) - rounded) == 0) and a > 0 and 0 < eta_c < 1
        # polynomial strictly above the bound on (eta_c, 1]:  product of roots = -L/a <= 0, so only one positive root
        eps = Decimal("1e-20")
        assert a * (eta_c + eps) ** 2 + b * (eta_c + eps) > L > a * (eta_c - eps) ** 2 + b * (eta_c - eps) or L == 0
        num_ok = e1 < 1e-11 and e2 < 1e-13 and e3 < 1e-8
        ok_all &= good and num_ok
        print("   V=%-7s exact eta^2 coeff %-12s claimed %-12s | eta coeff %-6s claimed %-6s | eta_crit %.15f claimed %s -> %s"
              % (c["V"], A2, cA2, A1, cA1, eta_c, c["eta_crit_decimal"], "OK" if good else "MISMATCH"))
        print("       numeric cross-checks: agreement prob err %.1e, full rho operator err %.1e, score-with-loss err %.1e -> %s; score at eta=1: %.4f (bound %d)"
              % (e1, e2, e3, "OK" if num_ok else "PROBLEM", float(A2 + A1), bound))
print("ALL QUANTUM CHECKS PASSED" if ok_all else "SOME QUANTUM CHECK FAILED")
sys.exit(0 if ok_all else 1)
