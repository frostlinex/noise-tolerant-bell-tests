#!/usr/bin/env python3
"""Layer 1: settings + comparison rule, from explicit integer matrices.

For every test this script
  * builds the actual 2^n x 2^n integer matrices of all Pauli strings (no formula for the signs is assumed),
  * checks commutation, independence, even number of Y's (=> real symmetric),
  * builds 2^n * (joint projector) for all 2^n sign patterns and checks that they are orthogonal rank-one
    projectors that sum to the identity,
  * enumerates the generated group by multiplying matrices, identifies each product with (sign) x (bare string),
  * reads the value of each bare string in each outcome off the matrices (Q N_a = v N_a),
  * builds the agree/disagree relation for every pair of outcomes,
  * repeats the group signs with pure symplectic (bit) arithmetic with phases mod 4 as a second derivation,
  * checks that the relation is exactly the support of the ideal Born-rule distribution
    (exact integers: p(a,b) = sum(N_a * N_b) / 2^(3n)),
  * writes the integer score table build/<test>.tab that the C++ programs use.
Everything is integer arithmetic.
"""
import json, sys, os, itertools
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "build")
SPEC = os.path.join(HERE, "..", "..", "spec")
TESTS = "T10 T12 T15_noiseless T15 T18 T24_noiseless T24 T24S T30".split()

I2 = np.array([[1, 0], [0, 1]], dtype=np.int64)
X2 = np.array([[0, 1], [1, 0]], dtype=np.int64)
Z2 = np.array([[1, 0], [0, -1]], dtype=np.int64)
J2 = np.array([[0, -1], [1, 0]], dtype=np.int64)     # Y = i*J2
REAL = {"I": I2, "X": X2, "Z": Z2, "Y": J2}


def load(name):
    with open(os.path.join(SPEC, name + ".json")) as fh:
        return json.load(fh)


def mat(s):
    """integer matrix of a Pauli string with an even number of Y's: i^(#Y) * kron(real parts)"""
    ny = s.count("Y")
    assert ny % 2 == 0, "odd number of Y"
    M = np.array([[1]], dtype=np.int64)
    for ch in s:                       # position j = qubit j, qubit 0 is the leftmost tensor factor
        M = np.kron(M, REAL[ch])
    return M * (1 if ny % 4 == 0 else -1)


def all_real_strings(n):
    return ["".join(t) for t in itertools.product("IXYZ", repeat=n) if t.count("Y") % 2 == 0]


# ---------- second derivation: symplectic arithmetic, Hermitian Pauli = i^(x.z) X^x Z^z ----------
def sympl(s):
    x = z = 0
    for ch in s:
        x = (x << 1) | (ch in "XY")
        z = (z << 1) | (ch in "ZY")
    return x, z


def sympl_mul(p, q):
    """(k,x,z) stands for i^k X^x Z^z.  X^x Z^z X^x' Z^z' = (-1)^(z.x') X^(x+x') Z^(z+z')"""
    k, x, z = p
    kk, xx, zz = q
    return ((k + kk + 2 * bin(z & xx).count("1")) % 4, x ^ xx, z ^ zz)


def herm(s):
    x, z = sympl(s)
    return (bin(x & z).count("1") % 4, x, z)


def string_of(x, z, n):
    r = ""
    for j in range(n - 1, -1, -1):
        r += "IXZY"[((x >> j) & 1) + 2 * ((z >> j) & 1)]
    return r


def analyse(name, d, verbose=True):
    n = d["qubits"]
    K = 2 ** n
    S = d["settings"]
    m = len(S)
    assert d["local_dimension"] == K
    lookup = {mat(s).tobytes(): s for s in all_real_strings(n)}
    assert len(lookup) == len(all_real_strings(n))
    Id = np.eye(K, dtype=np.int64)
    values = []          # values[A] = dict string -> list over outcomes of +-1
    N = np.zeros((m, K, K, K), dtype=np.int64)
    res = dict(commute=True, independent=True, evenY=True, rank_one=True)
    for A, gens in enumerate(S):
        assert len(gens) == n and all(len(g) == n and set(g) <= set("IXYZ") for g in gens)
        if any(g.count("Y") % 2 for g in gens):
            res["evenY"] = False
            raise SystemExit("odd Y in %s setting %d" % (name, A))
        Ms = [mat(g) for g in gens]
        for M in Ms:
            assert (M == M.T).all() and (M @ M == Id).all()
        for i in range(n):
            for j in range(n):
                if not (Ms[i] @ Ms[j] == Ms[j] @ Ms[i]).all():
                    res["commute"] = False
        # group by explicit matrix products
        grp = {}
        for mask in range(K):
            M = Id.copy()
            sy = (0, 0, 0)
            for j in range(n):
                if (mask >> j) & 1:
                    M = M @ Ms[j]
                    sy = sympl_mul(sy, herm(gens[j]))
            sgn = None
            for sg in (1, -1):
                key = (sg * M).tobytes()
                if key in lookup:
                    assert sgn is None
                    sgn, bare = sg, lookup[key]
            assert sgn is not None, "product is not +- a real Pauli string"
            # second derivation of the sign
            bare2 = string_of(sy[1], sy[2], n)
            k = (sy[0] - herm(bare2)[0]) % 4
            assert k in (0, 2)
            assert bare2 == bare and (1 if k == 0 else -1) == sgn, "sign derivations differ"
            if bare in grp:
                res["independent"] = False
            grp[bare] = (mask, sgn)
        if len(grp) != K:
            res["independent"] = False
        assert all(s.count("Y") % 2 == 0 for s in grp)
        # projectors: outcome index a, bit j of a = 1 means generator j has eigenvalue -1
        for a in range(K):
            P = Id.copy()
            for j in range(n):
                P = P @ (Id + (1 - 2 * ((a >> j) & 1)) * Ms[j])
            N[A, a] = P
            if not ((P @ P == K * P).all() and np.trace(P) == K and (P == P.T).all()):
                res["rank_one"] = False
        for a in range(K):
            for b in range(a):
                if (N[A, a] @ N[A, b]).any():
                    res["rank_one"] = False
        if not (N[A].sum(axis=0) == K * Id).all():
            res["rank_one"] = False
        val = {}
        for s, (mask, sgn) in grp.items():
            Q = mat(s)
            v = []
            for a in range(K):
                QN = Q @ N[A, a]
                if (QN == N[A, a]).all():
                    v.append(1)
                elif (QN == -N[A, a]).all():
                    v.append(-1)
                else:
                    raise SystemExit("not an eigenprojector")
                # cross-check against sign * product of generator values
                pr = sgn
                for j in range(n):
                    if (mask >> j) & 1:
                        pr *= 1 - 2 * ((a >> j) & 1)
                assert pr == v[-1]
            val[s] = v
        values.append(val)
    # shared groups, relation
    order_ok = True
    agree = np.zeros((m, K, m, K), dtype=np.int8)
    orders = np.zeros((m, m), dtype=np.int64)
    for A in range(m):
        for B in range(m):
            G = sorted(set(values[A]) & set(values[B]))
            orders[A, B] = len(G)
            if len(G) != d["shared_group_order"][A][B]:
                order_ok = False
            VA = np.array([values[A][s] for s in G])      # |G| x K
            VB = np.array([values[B][s] for s in G])
            for a in range(K):
                for b in range(K):
                    agree[A, a, B, b] = int((VA[:, a] == VB[:, b]).all())
    # Born rule support, exact: |Phi> = K^(-1/2) sum_x |x>|x>,  <Phi|P_a x P_b|Phi> = (1/K) sum_xy P_a[x,y] P_b[x,y]
    NN = N.reshape(m * K, K * K)
    born = NN @ NN.T                                      # = p * K^3
    ag = agree.reshape(m * K, m * K).astype(np.int64)
    expect = np.zeros_like(born)
    for A in range(m):
        for B in range(m):
            expect[A * K:(A + 1) * K, B * K:(B + 1) * K] = orders[A, B] * K   # |G|/K^2 * K^3
    support_ok = bool((born == expect * ag).all())
    # distinct settings
    distinct = len({frozenset(v) for v in values}) == m
    agw = np.array(d["agree"], dtype=np.int64)
    diw = np.array(d["disagree"], dtype=np.int64)
    integral = all(isinstance(x, int) for k in ("agree", "disagree") for r in d[k] for x in r) and isinstance(d["click"], int)
    W = np.where(agree.astype(bool), agw[:, None, :, None], diw[:, None, :, None])
    WW = W.reshape(m * K, m * K)
    sym = bool((WW == WW.T).all())
    res.update(shared_order_ok=order_ok, born_support_equals_agree=support_ok, distinct_settings=distinct,
               integer_weights=integral, exchange_symmetric=sym, m=m, K=K, n=n)
    return res, WW, agree, orders, N


def write_table(name, d, WW):
    m, K = len(d["settings"]), d["local_dimension"]
    with open(os.path.join(OUT, name + ".tab"), "w") as fh:
        fh.write("%s %d %d %d %d\n" % (name, m, K, d["click"], d["claimed_local_bound"]))
        for r in WW:
            fh.write(" ".join(map(str, r.tolist())) + "\n")


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    allok = True
    for t in TESTS:
        d = load(t)
        assert d["name"] == t
        res, WW, agree, orders, N = analyse(t, d)
        write_table(t, d, WW)
        np.savez_compressed(os.path.join(OUT, t + "_ops.npz"), agree=agree, orders=orders, N=N)
        flags = [k for k in ("commute", "independent", "evenY", "rank_one", "shared_order_ok",
                             "born_support_equals_agree", "distinct_settings", "integer_weights", "exchange_symmetric")]
        ok = all(res[k] for k in flags)
        allok &= ok
        print("%-14s m=%d outcomes=%d  %s  => %s" % (t, res["m"], res["K"],
              " ".join("%s=%s" % (k, res[k]) for k in flags), "OK" if ok else "PROBLEM"))
    print("ALL SETTINGS CHECKS PASSED" if allok else "SOME SETTINGS CHECK FAILED")
    sys.exit(0 if allok else 1)
