"""Checks for Section 11 of "A trichotomy for the chain law on orthocomplemented projective planes".

A  The cost pairs of the original planes. On random walks x ~ i ~ j ~ y (x != j, i != y) of the
   orthogonality graphs of the planes of the standard form over Q, Q(i) and the rational quaternions,
   with the standard weight p, the script checks
     A1  p(x, j^perp) = 1 - p(x, j), with p(x, j^perp) = p(x, k) + p(x, l) for an orthogonal pair k, l
         on the line j^perp,
     A2  the Sasaki projection of x on j^perp is the common neighbour f of i and j,
     A3  the chain law p(x, y) = p(x, j^perp) p(f, y),
     A4  p(f, y) = p(y, i^perp),
   so that p(x, y) = p(x, j^perp) p(y, i^perp), which is the walk identity (12) for
   D = -gamma log2 p and A(x, j) = -gamma log2 p(x, j^perp), in multiplicative form.
B  The graph Omega of Table 1: twenty-one vertices, bipartite, any two neighbour lists of the table
   share at most one vertex, no two vertices have two common neighbours (so no four-cycle), and
   D = 2, A = 1 form a cost pair satisfying (12).
C  The rounds of Lemma 11.5, built from the insertions of Lemma 11.4, on finite initial data. The data
   are one or two fragments of original planes and one isolated vertex. A fragment is a point c with
   two orthogonal pairs u1, u1' and u2, u2' on its polar line; its internal costs are
   D(u1, u2) = D(u1', u2') = s and D(u1, u2') = D(u1', u2) = t with s, t in {1/9, 1/27}, and
   A(x, y) = D(x, y') for the partner y' of y on the line, as in the plane of the standard weight;
   for every pair s, t of positive costs there are gamma > 0 and points of the real plane with
   p(u1, u2) = 2^(-s/gamma) and p(u1, u2') = 2^(-t/gamma), since 2^(-s/gamma) + 2^(-t/gamma) increases
   from 0 to 2 with gamma. Pairs from different components have D = 2. Each run makes rounds with
   d = 1, 1/3, 1/9 and, in seven of the eight runs, 1/27. A round orders its eligible pairs as
   follows: those that were not eligible in an earlier round, then those that a cap left over in the
   round before, then the rest, each group in random order (a fixed seed for each run); where the run
   has a cap for the round, it inserts only that many pairs from the front. At every insertion of z
   for a pair {a, b} the script checks
     (13)  r_z < D(x, j) for x in N(i) - {j}, (i, j) = (a, b) or (b, a), with r_z = 0 if a ~ b and
           r_z = d/3 otherwise,
     (14)  the values A(z, x) = D(x, j) - r_z are at least d/3,
     (15)  the values D(z, y) = A(z, x) + A(i, y) are at least d/3, and the two prescriptions agree
           where both occur,
     (16)  D(z, y) >= d - r_z for every old vertex y not adjacent to z,
   and that the pair still has no common neighbour. After each round it lists all pairs and all walks
   again and checks the conventions of a cost pair (with A defined exactly on the pairs that are
   adjacent or have a common neighbour), that no two vertices have two common neighbours, that no
   inserted vertex has two neighbours in one fragment, that every positive finite value of D or A at
   an external pair is at least d/3, the walk identity (12) on every walk, and that the initial values
   are unchanged. It reports the number of insertions and walks, the prescriptions (15) at old
   vertices with x = j and with x inserted earlier in the same round (two of the cases in the proof
   of (16)), the values of D prescribed twice, and the pairs filled in a round after one in which
   they were not eligible.

Run:  python3 -I -B sharpness_check.py            (all checks must pass)
      python3 -I -B sharpness_check.py --mutate   (every altered claim must be detected)
Standard library only; all arithmetic is exact (fractions.Fraction).
The script checks finite instances only; the infinite construction rests on the proof.
"""
import sys
import random
from fractions import Fraction as Fr

MUTATE = '--mutate' in sys.argv
results, mutations = [], []


def check(name, cond):
    results.append((name, bool(cond)))
    print(('PASS ' if cond else 'FAIL ') + name)


def mcheck(name, detected):
    mutations.append((name, bool(detected)))
    print(('detected ' if detected else 'MISSED   ') + name)


class Fail(Exception):
    pass


def need(cond, msg):
    if not cond:
        raise Fail(msg)


# =====================================================================  A: the original planes
# Scalars are quaternions (a, b, c, d) with rational entries; the real and complex planes use the
# subfields with b = c = d = 0 and c = d = 0. Vectors are triples with scalars on the right, and
# <x, y> = sum conj(x_k) y_k.

ZQ = (Fr(0), Fr(0), Fr(0), Fr(0))
ONE = (Fr(1), Fr(0), Fr(0), Fr(0))


def qmul(p, q):
    a1, b1, c1, d1 = p
    a2, b2, c2, d2 = q
    return (a1 * a2 - b1 * b2 - c1 * c2 - d1 * d2,
            a1 * b2 + b1 * a2 + c1 * d2 - d1 * c2,
            a1 * c2 - b1 * d2 + c1 * a2 + d1 * b2,
            a1 * d2 + b1 * c2 - c1 * b2 + d1 * a2)


def qconj(p):
    return (p[0], -p[1], -p[2], -p[3])


def qadd(p, q):
    return tuple(u + v for u, v in zip(p, q))


def qneg(p):
    return tuple(-u for u in p)


def qnorm(p):
    return sum(u * u for u in p)


def qinv(p):
    n = qnorm(p)
    return tuple(u / n for u in qconj(p))


def inner(x, y):
    s = ZQ
    for xk, yk in zip(x, y):
        s = qadd(s, qmul(qconj(xk), yk))
    return s


def vnorm(x):
    return sum(qnorm(c) for c in x)


def weight(x, y):
    """The standard weight p(x, y) of the points spanned by x and y."""
    return qnorm(inner(x, y)) / (vnorm(x) * vnorm(y))


def rscalar(rng, comps):
    return tuple(Fr(rng.randint(-6, 6)) if t < comps else Fr(0) for t in range(4))


def solve_orth(rows, free):
    """A nonzero x with sum c_k x_k = 0 for each row (c_k on the left), the free entries given."""
    rows = [list(r) for r in rows]
    piv = []
    for r in range(len(rows)):
        for prev, p in enumerate(piv):
            m = qmul(rows[r][p], qinv(rows[prev][p]))
            rows[r] = [qadd(rows[r][k], qneg(qmul(m, rows[prev][k]))) for k in range(3)]
        p = next((k for k in range(3) if qnorm(rows[r][k]) != 0), None)
        if p is None:
            return None
        piv.append(p)
    x = [None, None, None]
    fr = [k for k in range(3) if k not in piv]
    for k, val in zip(fr, free):
        x[k] = val
    for r in reversed(range(len(rows))):
        p = piv[r]
        s = ZQ
        for k in range(3):
            if k != p:
                if x[k] is None:              # a later pivot: its coefficient here was eliminated
                    assert qnorm(rows[r][k]) == 0
                    continue
                s = qadd(s, qmul(rows[r][k], x[k]))
        x[p] = qneg(qmul(qinv(rows[r][p]), s))
    x = tuple(x)
    return x if vnorm(x) != 0 else None


def orth(rng, comps, vecs):
    """A random nonzero vector orthogonal to the given vectors (one or two)."""
    rows = [[qconj(c) for c in v] for v in vecs]
    while True:
        free = [rscalar(rng, comps) for _ in range(3 - len(vecs))]
        if len(vecs) == 2:
            free = [ONE]
        x = solve_orth(rows, free)
        if x is not None:
            for v in vecs:
                assert inner(v, x) == ZQ
            return x


def rvec(rng, comps):
    while True:
        x = tuple(rscalar(rng, comps) for _ in range(3))
        if vnorm(x) != 0:
            return x


def line_weight(x, j, rng, comps):
    """p(x, j^perp) as p(x, k) + p(x, l) for an orthogonal pair k, l on the line j^perp."""
    k = orth(rng, comps, [j])
    l = orth(rng, comps, [j, k])
    return weight(x, k) + weight(x, l)


def sasaki_to_perp(x, j):
    """The Sasaki projection of x on j^perp: x - j <j, x> / <j, j>."""
    lam = tuple(u / vnorm(j) for u in inner(j, x))
    return tuple(qadd(xk, qneg(qmul(jk, lam))) for xk, jk in zip(x, j))


def walks_check(name, comps, n_walks, seed, mutate=False):
    rng = random.Random(seed)
    bad = []
    tri = 0
    for _ in range(n_walks):
        i = rvec(rng, comps)
        x = orth(rng, comps, [i])
        while True:
            j = orth(rng, comps, [i])
            if weight(j, x) != 1:
                break
        while True:
            y = orth(rng, comps, [j])
            if weight(y, i) != 1:
                break
        if weight(x, y) == 1:
            tri += 1
        f = orth(rng, comps, [i, j])
        pxj = line_weight(x, j, rng, comps)
        pyi = line_weight(y, i, rng, comps) if not mutate else weight(y, i)
        sp = sasaki_to_perp(x, j)
        if pxj != 1 - weight(x, j):
            bad.append('A1')
        if weight(sp, f) != 1:
            bad.append('A2')
        if weight(x, y) != pxj * weight(f, y):
            bad.append('A3')
        if weight(f, y) != pyi:
            bad.append('A4')
    return bad, tri


# =========================================================================  B: the graph Omega
OMEGA_TABLE = {
    'k': ['c', 't1', 't2', 't3', 't4'],
    'm1': ['c', 'a1', 'b1'], 'm2': ['c', 'a2', 'b2'], 'm3': ['c', 'a3', 'b3'],
    'n12': ['t1', 'a1', 'a2'], "n'12": ['t1', 'b1', 'b2'],
    'n13': ['t2', 'a1', 'a3'], "n'13": ['t2', 'b1', 'b3'],
    'n23': ['t3', 'a2', 'a3'], "n'23": ['t4', 'b2', 'b3'],
}
OMEGA_SIDE = ['c', 't1', 't2', 't3', 't4', 'a1', 'a2', 'a3', 'b1', 'b2', 'b3']


def omega_check(table):
    names = OMEGA_SIDE + list(table)
    nbr = {v: set() for v in names}
    for v, lst in table.items():
        for u in lst:
            nbr[v].add(u)
            nbr[u].add(v)
    bad = []
    if len(names) != 21:
        bad.append('count')
    side = set(OMEGA_SIDE)
    for v in names:
        for u in nbr[v]:
            if (u in side) == (v in side):
                bad.append('bipartite')
    lists = list(table.values())
    for p in range(len(lists)):
        for q in range(p + 1, len(lists)):
            if len(set(lists[p]) & set(lists[q])) > 1:
                bad.append('lists')
    for p in range(len(names)):
        for q in range(p + 1, len(names)):
            if len(nbr[names[p]] & nbr[names[q]]) > 1:
                bad.append('four-cycle')
    # the cost pair D = 2, A = 1 and the walk identity
    def D(x, y):
        return Fr(0) if x == y else (None if y in nbr[x] else Fr(2))

    def A(x, y):
        if y in nbr[x]:
            return Fr(0)
        assert nbr[x] & nbr[y]
        return Fr(1)
    walks = 0
    for i in names:
        for j in nbr[i]:
            for x in nbr[i]:
                if x == j:
                    continue
                for y in nbr[j]:
                    if y == i:
                        continue
                    walks += 1
                    if D(x, y) != A(x, j) + A(i, y):
                        bad.append('walk')
    return bad, walks


# ============================================================  C: insertions and rounds
INF = None          # the value of D at adjacent pairs


def key(u, v):
    return (u, v) if u < v else (v, u)


class Costs:
    """A graph with a cost pair: D on all pairs of distinct vertices, A where defined."""

    def __init__(self):
        self.nbr, self.part = [], []
        self.D, self.A = {}, {}

    def add_vertex(self, part=None):
        self.nbr.append(set())
        self.part.append(part)
        return len(self.nbr) - 1

    def n(self):
        return len(self.nbr)

    def d(self, u, v):
        return Fr(0) if u == v else self.D[(u, v) if u < v else (v, u)]

    def a(self, u, v):
        k = (u, v) if u < v else (v, u)
        need(k in self.A, 'A undefined at %s' % (k,))
        return self.A[k]

    def internal(self, u, v):
        return self.part[u] is not None and self.part[u] == self.part[v]

    def join(self, u, v):
        self.nbr[u].add(v)
        self.nbr[v].add(u)


def fragment(G, fid, s, t, mut=None):
    c, u1, u1p, u2, u2p = [G.add_vertex(fid) for _ in range(5)]
    for x, y in [(c, u1), (c, u1p), (c, u2), (c, u2p), (u1, u1p), (u2, u2p)]:
        G.join(x, y)
    partner = {u1: u1p, u1p: u1, u2: u2p, u2p: u2}
    internal = {key(u1, u2): s, key(u1p, u2p): s, key(u1, u2p): t, key(u1p, u2): t}
    vs = [c, u1, u1p, u2, u2p]
    for p in range(5):
        for q in range(p + 1, 5):
            x, y = vs[p], vs[q]
            k = key(x, y)
            if y in G.nbr[x]:
                G.D[k], G.A[k] = INF, Fr(0)
            else:
                G.D[k] = internal[k]
                G.A[k] = internal[key(x, partner[y])]
    if mut == 'initial':
        G.A[key(u1, u2)] = s           # A(u1, u2) should be D(u1, u2') = t
    return vs


def initial_data(costs, mut=None):
    G = Costs()
    comps = [fragment(G, fid, s, t, mut) for fid, (s, t) in enumerate(costs)]
    comps.append([G.add_vertex(None)])
    for p in range(len(comps)):
        for q in range(p + 1, len(comps)):
            for x in comps[p]:
                for y in comps[q]:
                    G.D[key(x, y)] = Fr(2)
    return G


def insert(G, a, b, r, d, old_n, st, mut=None):
    """Insert z adjacent to a and b (Lemma 11.4) and check (13) to (16)."""
    if mut != 'common':
        need(not (G.nbr[a] & G.nbr[b]), 'the pair (%d, %d) has a common neighbour' % (a, b))
    adj = b in G.nbr[a]
    third = d / 3
    for i, j in ((a, b), (b, a)):                                  # (13)
        for x in G.nbr[i]:
            if x != j:
                Dxj = G.d(x, j)
                need(Dxj is not INF and r < Dxj, '(13) fails at x = %d, j = %d' % (x, j))
    Az = {}
    for i, j in ((a, b), (b, a)):                                  # (14)
        for x in G.nbr[i]:
            if x != j:
                val = G.d(x, j) - r
                need(val >= third, '(14) value %s below d/3' % val)
                need(x not in Az, 'x = %d in N(a) and N(b)' % x)
                Az[x] = val
    pres = {}
    for i, j in ((a, b), (b, a)):                                  # (15)
        for x in G.nbr[i]:
            azx = Fr(0) if x == j else Az[x]
            for y in G.nbr[x]:
                if y != i:
                    val = azx + G.a(i, y)
                    if mut == 'shift':
                        val += Fr(1, 81)
                    pres.setdefault(y, []).append((val, i, x))
    for y, lst in pres.items():
        need(y != a and y != b, '(15) prescribes D(z, %d) at a neighbour of z' % y)
        need(len(lst) <= 2, 'three prescriptions at %d' % y)
        if len(lst) == 2:
            need(lst[0][0] == lst[1][0], '(15) prescriptions %s and %s disagree' % (lst[0][0], lst[1][0]))
            st['twice'] += 1
        need(lst[0][0] >= third, '(15) value below d/3')
        if y < old_n:
            for _, i, x in lst:
                if x == (b if i == a else a):
                    st['x=j'] += 1
                elif x >= old_n:
                    st['x new'] += 1
    z = G.add_vertex(None)
    if not adj:
        need(key(a, b) not in G.A, 'A(a, b) already defined')
        need(r >= third, 'A(a, b) = r_z below d/3')
        G.A[key(a, b)] = r
    for x, val in Az.items():
        G.A[key(z, x)] = val
    G.A[key(z, a)] = Fr(0)
    G.A[key(z, b)] = Fr(0)
    low = []
    for y in range(z):
        if y == a or y == b:
            G.D[key(z, y)] = INF
        elif y in pres:
            G.D[key(z, y)] = pres[y][0][0]
        else:
            G.D[key(z, y)] = Fr(2)
            if mut == 'low' and y < old_n and not low:
                G.D[key(z, y)] = d / 6
                low.append(y)
        if y < old_n and y != a and y != b:                        # (16)
            need(G.D[key(z, y)] >= d - r, '(16) fails at y = %d' % y)
    G.join(z, a)
    G.join(z, b)
    st['insertions'] += 1
    return z


def full_check(G, d, init_D, init_A, st):
    n = G.n()
    third = d / 3
    nbr, D, A, part = G.nbr, G.D, G.A, G.part
    for u in range(n):
        Nu = nbr[u]
        for v in range(u + 1, n):
            k = (u, v)
            adj = v in Nu
            common = Nu & nbr[v]
            need(len(common) <= 1, 'four-cycle: %d and %d have two common neighbours' % (u, v))
            need(k in D, 'D undefined at %s' % (k,))
            Dv = D[k]
            if adj:
                need(Dv is INF, 'finite D at the edge %s' % (k,))
            else:
                need(Dv is not INF and Dv > 0, 'D at %s not positive and finite' % (k,))
            has = k in A
            need(has == (adj or bool(common)), 'domain of A wrong at %s' % (k,))
            if has:
                need((A[k] == 0) if adj else (A[k] > 0), 'A at %s violates the conventions' % (k,))
            if not (part[u] is not None and part[u] == part[v]):
                if not adj:
                    need(Dv >= third, 'external D(%d, %d) = %s below d/3' % (u, v, Dv))
                    if has:
                        need(A[k] >= third, 'external A(%d, %d) below d/3' % (u, v))
    need(len(D) == n * (n - 1) // 2, 'D is not defined on every pair')
    for v in range(n):
        if part[v] is None:
            seen = [part[u] for u in nbr[v] if part[u] is not None]
            need(len(seen) == len(set(seen)), 'vertex %d has two neighbours in one fragment' % v)
    walks = 0
    zero = Fr(0)
    for i in range(n):
        Ni = nbr[i]
        for j in Ni:
            Nj = nbr[j]
            for x in Ni:
                if x == j:
                    continue
                kx = (x, j) if x < j else (j, x)
                need(kx in A, 'A undefined at %s' % (kx,))
                Axj = A[kx]
                for y in Nj:
                    if y == i:
                        continue
                    ky = (i, y) if i < y else (y, i)
                    need(ky in A, 'A undefined at %s' % (ky,))
                    rhs = Axj + A[ky]
                    if x == y:
                        lhs = zero
                    else:
                        lhs = D[(x, y) if x < y else (y, x)]
                    need(lhs is not INF and lhs == rhs,
                         'walk identity fails on %d ~ %d ~ %d ~ %d' % (x, i, j, y))
                    walks += 1
    st['walks'] += walks
    for k, v in init_D.items():
        need(D[k] == v, 'initial D changed at %s' % (k,))
    for k, v in init_A.items():
        need(A[k] == v, 'initial A changed at %s' % (k,))


def run(costs, ds, caps, seed, mut=None):
    """One run of rounds; returns the statistics, or raises Fail."""
    rng = random.Random(seed)
    G = initial_data(costs, mut)
    init_D, init_A = dict(G.D), dict(G.A)
    st = {'insertions': 0, 'walks': 0, 'x=j': 0, 'x new': 0, 'twice': 0, 'late': 0,
          'ineligible': set()}
    full_check(G, Fr(3), init_D, init_A, st)        # Gamma_0: external values are at least 1
    deferred = []
    for rnd, (d, cap) in enumerate(zip(ds, caps)):
        old_n = G.n()
        elig = []
        for u in range(old_n):
            Nu = G.nbr[u]
            for v in range(u + 1, old_n):
                if Nu & G.nbr[v]:
                    continue
                ok = True
                for i, j in ((u, v), (v, u)):
                    for x in G.nbr[i]:
                        if x != j and G.internal(x, j) and G.d(x, j) < d:
                            ok = False
                if ok:
                    elig.append((u, v))
                elif mut == 'ineligible' and rnd == 1 and not st.get('forced'):
                    elig.append((u, v))
                    st['forced'] = (u, v)
                else:
                    st['ineligible'].add((u, v))
        eset = set(elig)
        late = [p for p in elig if p in st['ineligible']]       # not eligible in an earlier round
        rng.shuffle(late)
        lset = set(late)
        held = [p for p in deferred if p in eset and p not in lset]   # left over by a cap
        hset = lset | set(held)
        rest = [p for p in elig if p not in hset]
        rng.shuffle(rest)
        order = late + held + rest
        if mut == 'ineligible' and st.get('forced') in eset:
            order.remove(st['forced'])
            order.insert(0, st['forced'])
        if mut == 'common' and rnd == 0:
            c, u1, u2 = 0, 1, 3                     # u1 and u2 have the common neighbour c
            order.insert(0, (u1, u2))
        todo = order if cap is None else order[:cap]
        deferred = [] if cap is None else order[cap:]
        for a, b in todo:
            if (a, b) in st['ineligible']:
                st['late'] += 1
            r = Fr(0) if b in G.nbr[a] else (d if mut == 'r=d' else d / 3)
            insert(G, a, b, r, d, old_n, st, mut)
        if mut == 'fourcycle' and rnd == 0:
            q = G.add_vertex(None)                  # the pair (0, w) already has a common neighbour
            G.join(q, 0)
            G.join(q, G.part.index(None))
        full_check(G, d, init_D, init_A, st)
    st['vertices'] = G.n()
    return st


# =========================================================================================== main
print('--- A: the cost pairs of the original planes (walks x ~ i ~ j ~ y, x != j, i != y)')
for name, comps, seed in (('Q', 1, 11), ('Q(i)', 2, 12), ('rational quaternions', 4, 13)):
    bad, _ = walks_check(name, comps, 150, seed)
    check('A %s: A1 to A4 hold on 150 random walks' % name, not bad)

print('--- B: the graph Omega of Table 1')
bad, walks = omega_check(OMEGA_TABLE)
check('B1 21 vertices, bipartite, any two lists of Table 1 share at most one vertex, no four-cycle',
      not [b for b in bad if b != 'walk'])
check('B2 D = 2 and A = 1 form a cost pair with the walk identity (12) on all %d walks' % walks,
      'walk' not in bad)

print('--- C: rounds of Lemma 11.5 from the insertions of Lemma 11.4')
T, N = Fr(1, 9), Fr(1, 27)
R3 = [Fr(1), Fr(1, 3), Fr(1, 9)]
R4 = R3 + [Fr(1, 27)]
RUNS = [
    ([(T, N)], R3, [None, None, None], 1),
    ([(N, N)], R4, [None, None, None, 200], 2),
    ([(T, T)], R4, [None, None, None, 200], 3),
    ([(N, T)], R4, [None, None, None, 120], 4),
    ([(T, N), (N, T)], R4, [None, None, 120, 120], 5),
    ([(T, T), (N, N)], R4, [None, None, 120, 120], 6),
    ([(T, N), (T, N)], R4, [None, None, 100, 140], 7),
    ([(N, T), (T, T)], R4, [None, None, 140, 100], 8),
]
KEYS = ('insertions', 'walks', 'x=j', 'x new', 'twice', 'late')
tot = dict.fromkeys(KEYS, 0)
for no, (costs, ds, caps, seed) in enumerate(RUNS, 1):
    desc = '; '.join('s = %s, t = %s' % (s, t) for s, t in costs)
    try:
        st = run(costs, ds, caps, seed)
        for k in KEYS:
            tot[k] += st[k]
        capt = ('caps ' + ', '.join('-' if c is None else str(c) for c in caps)
                if any(c is not None for c in caps) else 'no caps')
        check('C%d %s; d = %s; %s; seed %d: %d insertions, %d vertices, (12) on %d walks'
              % (no, desc, ', '.join(str(d) for d in ds), capt, seed, st['insertions'],
                 st['vertices'], st['walks']), True)
    except Fail as e:
        check('C%d seed %d: %s' % (no, seed, e), False)
print('    totals over the %d runs: %d insertions; (12) checked on %d walks' % (len(RUNS), tot['insertions'], tot['walks']))
print('    prescriptions (15) at old vertices: %d with x = j, %d with x inserted earlier in the same round' % (tot['x=j'], tot['x new']))
print('    values of D prescribed twice by (15), all agreeing: %d' % tot['twice'])
print('    pairs filled in a round after one in which they were not eligible: %d' % tot['late'])

if MUTATE:
    print('--- mutations')
    bad, _ = walks_check('Q(i)', 2, 40, 21, mutate=True)
    mcheck('A-mut: p(y, i) in place of p(y, i^perp) breaks A4', 'A4' in bad)
    t2 = dict(OMEGA_TABLE)
    t2['n12'] = ['t1', 'a1', 'a2', 'b1']
    bad, _ = omega_check(t2)
    mcheck('B-mut: b1 added to the list of n12 gives a four-cycle', 'four-cycle' in bad)
    small = ([(T, N)], R3, [None, None, 60], 5)
    for mut, what in (('r=d', 'r_z = d in place of d/3'),
                      ('ineligible', 'a pair that is not eligible inserted at d = 1/3'),
                      ('shift', '1/81 added to the values (15)'),
                      ('initial', 'A(u1, u2) = s in place of t in a fragment'),
                      ('common', 'an insertion for the pair u1, u2, which has the common neighbour c'),
                      ('low', 'one value D(z, y) = d/6 at an old vertex'),
                      ('fourcycle', 'a second common neighbour for a pair after the round with d = 1')):
        try:
            run(*small, mut=mut)
            mcheck('C-mut %s: %s' % (mut, what), False)
        except Fail as e:
            mcheck('C-mut %s: %s [%s]' % (mut, what, e), True)

nf = sum(1 for _, ok in results if not ok)
print('%d checks, %d failed' % (len(results), nf))
if MUTATE:
    nm = sum(1 for _, ok in mutations if not ok)
    print('%d mutated checks, %d missed' % (len(mutations), nm))
    sys.exit(1 if (nf or nm) else 0)
sys.exit(1 if nf else 0)
