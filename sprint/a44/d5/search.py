"""Experimental search inside the PSD matrices left by an angular witness.

This is optional numerical code. Only angular.check certifies a candidate.
Example from this directory, with single-thread numerical libraries:
    python search.py both45.json candidate.json --rounds 18
"""
import argparse
from itertools import product
import json
from pathlib import Path

import clarabel
import numpy as np
from scipy import sparse
from scipy.ndimage import maximum_filter
from scipy.special import comb, eval_gegenbauer, eval_legendre

from angular import B, Q, charges, li_poly, transform

cheb = np.polynomial.chebyshev.chebvander
degrees = np.arange(1, 17)
sizes = range(15, 0, -1)
nodes = np.cos(np.arange(15)*np.pi/14)
interpolation = np.linalg.inv(cheb(nodes, 14))
legendre = np.triu(interpolation @ eval_legendre(np.arange(15), nodes[:, None]))


def svec(a):
    i, j = np.tril_indices(len(a))
    return np.where(i == j, 1, np.sqrt(2.))*a[i, j]


def blocks(v):
    start = 0
    for m in sizes:
        i, j = np.tril_indices(m)
        a = np.zeros((m, m))
        a[i, j] = a[j, i] = v[start:start+len(i)]*np.where(i == j, 1, 1/np.sqrt(2.))
        start += len(i)
        yield a


def congruence(V):
    """The linear map taking svec(A) to svec(V A V^T)."""
    n, m = V.shape
    i, j = np.tril_indices(n)
    a, b = np.tril_indices(m)
    i, j = i[:, None], j[:, None]
    return ((V[i, a]*V[j, b] + V[j, a]*V[i, b])
            * np.where(a == b, .5, 1/np.sqrt(2.))*np.where(i == j, 1, np.sqrt(2.)))


def prior(layers):
    for l, m in enumerate(sizes):
        total = np.zeros((m, m))
        for layer in B[:layers]:
            if l < len(layer):
                b = np.array(layer[l].tolist(), float)
                V = legendre[:m, :len(b)]
                total += 1e6*V @ b @ V.T
        yield total


def rows(U):
    """Full symmetrized polynomial, with slots for the pair harmonics and r."""
    out = np.zeros((len(U), 680 + 17))
    for shift in range(3):
        x, y, z = np.roll(U, shift, axis=1).T
        X, Y = cheb(x, 14), cheb(y, 14)
        P, D = np.ones(len(x)), np.zeros(len(x))
        start = 0
        for l, m in enumerate(sizes):
            i, j = np.tril_indices(m)
            h = (X[:, i]*Y[:, j]+X[:, j]*Y[:, i])*np.where(i == j, .5, 1/np.sqrt(2.))
            out[:, start:start+len(i)] += P[:, None]*h/3
            start += len(i)
            P, D = ((2*l+2)*(z-x*y)*P-l*(1-x*x)*(1-y*y)*D)/(l+2), P
    return out


def pairs(u):
    r = rows(np.stack([np.ones(len(u)), u, u], axis=1))
    r[:, -17:-1] = (eval_gegenbauer(degrees, 1.5, u[:, None])
                    / eval_gegenbauer(degrees, 1.5, 1.))
    r[:, -1] = 1
    return r


def contract(T, V):
    for _ in range(3):
        T = np.tensordot(T, V, axes=(0, 1))
    return T


def evaluate(T, V):
    a = V[:, 0] @ T.reshape(len(T), -1)
    return np.einsum('ijk,ij,ik->i', a.reshape(len(V), len(T), len(T)), V[:, 1], V[:, 2])


def bern(z):
    k = np.arange(15)
    return comb(14, k)*(1-z[:, None])**(14-k)*z[:, None]**k


def basis(T, V):
    C = np.tensordot(T, V, axes=(1, 1))
    return np.tensordot(C, V, axes=(1, 1)).reshape(15, -1)


class Trial:
    def __init__(self, path, wide, rank, cap, floor):
        record = json.loads(path.read_text())
        self.n = record['n']
        self.borrow = record['borrow']
        self.upper = .510 if wide else .505
        self.L = np.asarray(transform(li_poly(), [(Q(-1), Q(51, 100))]*3), float)
        self.pieces = []
        for a, b, q in charges:
            self.pieces.append((float(a), self.upper if float(b) == .505 else float(b),
                                np.array([float(v) for v in q.coeffs()] or [0.])))
        self.initial = np.concatenate([svec(np.asarray(m, float)) for m in record['F']]
                                      + [record['g'], [record['r']]])/record['scale']
        self.vec = self.initial.copy()
        self.obj = rows(np.ones((1, 3)))[0]/6
        self.obj[-17:-1] = .5
        self.obj[-1] = -(self.n-1)/2
        self.prior = list(prior(self.borrow))
        maps, shifts, self.dims = [], [], []
        for F, C in zip(blocks(self.initial), self.prior):
            w, V = np.linalg.eigh(F+C)
            I = np.where(w > floor)[0][::-1][:rank]
            maps.append(congruence(V[:, I]))
            if len(I):
                self.dims.append(len(I))
                shifts.append(svec(np.diag(np.minimum(.98*w[I], cap))))
        self.map = sparse.block_diag([sparse.csc_matrix(A) for A in maps] +
                                     [sparse.eye(17)], format='csc')
        self.shift = np.concatenate(shifts + [self.initial[-17:-1]])
        self.cost = self.obj @ self.map
        self.interp_rows = rows(np.array(list(product(nodes, repeat=3))))
        self.pair_nodes = np.cos(np.arange(29)*np.pi/28)
        self.pair_inverse = np.linalg.inv(cheb(self.pair_nodes, 28)) @ pairs(self.pair_nodes)

    def price(self, u):
        p = np.full(u.shape, np.inf)
        for a, b, q in self.pieces:
            valid = (u >= a) & (u <= b)
            p[valid] = np.minimum(p[valid], np.polynomial.polynomial.polyval(u[valid], q))
        return p

    def rhs(self, U):
        x, y, z = U.T
        mask = (x <= .224) | (x+y+z <= 1.16)
        V = bern((U[mask].ravel()+1)/1.51).reshape(-1, 3, 15)
        tau = .15*(x >= .49)
        tau[mask] = -evaluate(self.L, V)
        return tau + self.price(U).sum(axis=1)/(self.n-2)

    def solve(self, U, reg):
        R = rows(U)+pairs(U.ravel()).reshape(len(U), 3, -1).sum(axis=1)/(self.n-2)
        cones = ([clarabel.NonnegativeConeT(len(U))]
                 + [clarabel.PSDTriangleConeT(n) for n in self.dims]
                 + [clarabel.NonnegativeConeT(16)])
        dim = len(self.cost)
        A = sparse.vstack([sparse.csc_matrix(R @ self.map), -sparse.eye(dim-1, dim)], format='csc')
        b = np.r_[self.rhs(U)-R @ self.initial, self.shift]
        settings = clarabel.DefaultSettings()
        settings.max_threads = 1
        settings.verbose = False
        settings.max_iter = 80
        result = clarabel.DefaultSolver(sparse.eye(dim, format='csc')*reg, self.cost,
                                         A, b, cones, settings).solve()
        self.vec = self.initial + self.map @ result.x
        self.dual = np.asarray(result.z)[:len(U)]
        print(result.status, 'rows', len(U), 'sample objective', -self.n*(self.obj @ self.vec),
              flush=True)

    def surface(self):
        W = contract((self.interp_rows @ self.vec).reshape(15, 15, 15), interpolation)
        P = self.pair_inverse @ self.vec
        def value(U):
            q = np.polynomial.chebyshev.chebval(U, P).sum(axis=1)/(self.n-2)
            return evaluate(W, cheb(U, 14))+q-self.rhs(U)
        return W, value

    def grid(self, N):
        """Scan slices of the cube. Keep local maxima near the active surface."""
        z = np.unique(np.r_[[v for a, b, _ in self.pieces for v in (a, b)],
                            .224, .224000001, .489999999, np.linspace(-1, self.upper, N)])
        W, value = self.surface()
        V, C = bern((z+1)/1.51), cheb(z, 14)
        A, B = basis(W, C), basis(self.L, V)
        p = (pairs(z) @ self.vec-self.price(z))/(self.n-2)
        y, r = z[None, :, None], z[None, None, :]
        peaks = []
        for k in range(0, len(z), 12):
            sl = slice(k, k+12)
            x = z[sl, None, None]
            h = (V[sl] @ B).reshape(-1, len(z), len(z))
            h = np.where((x <= .224) | (x+y+r <= 1.16), -h, .15*(x >= .49))
            E = (C[sl] @ A).reshape(h.shape)-h
            E += p[sl, None, None]+p[None, :, None]+p[None, None, :]
            E[(x > y) | (y > r) | (1+2*x*y*r-x*x-y*y-r*r < -1e-13)] = -1e30
            mask = (E >= maximum_filter(E, size=3)) & (E > -.05)
            I = np.stack(np.where(mask), axis=1)
            I[:, 0] += k
            peaks.append(z[I])
        return np.vstack(peaks), value

    def save(self, path):
        scale = 10**11
        F = []
        for m, C in zip(blocks(self.vec), self.prior):
            offset = max(0., -np.linalg.eigvalsh(m+C)[0])+2e-8
            m += np.eye(len(m))*offset
            F.append([[round(float(u)*scale) for u in row] for row in m])
        g = [round(max(0., float(u))*scale) for u in self.vec[-17:-1]]
        obj = dict(n=self.n, F=F, g=g, r=round(float(self.vec[-1])*scale),
                   scale=scale, borrow=self.borrow)
        path.write_text(json.dumps(obj, separators=(',', ':'))+'\n')


def ascent(U, value, upper):
    """Coordinate search, projecting one coordinate to the Gram boundary if needed."""
    shifts = np.r_[np.zeros((1, 3)), np.eye(3), -np.eye(3)]
    for k in range(9):
        for j in range(2):
            V = U[:, None, :] + .008*2**(-k)*shifts
            V = np.sort(np.clip(V.reshape(-1, 3), -1., upper), axis=1)
            x, y, z = V.T
            x[:] = np.maximum(x, y*z-np.sqrt((1-y*y)*(1-z*z)))
            V.sort(axis=1)
            scores = value(V).reshape(len(U), 7)
            U = V.reshape(len(U), 7, 3)[np.arange(len(U)), scores.argmax(axis=1)]
    return np.unique(U, axis=0)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('witness', type=Path)
    ap.add_argument('output', type=Path)
    ap.add_argument('--wide', action='store_true', help='include cosines up to 0.51')
    ap.add_argument('--rounds', type=int, default=16)
    ap.add_argument('--rank', type=int, default=9)
    ap.add_argument('--grid', type=int, default=184)
    ap.add_argument('--cap', type=float, default=1000.)
    ap.add_argument('--floor', type=float, default=.03)
    ap.add_argument('--penalty', type=float, default=2e-6)
    args = ap.parse_args()
    if args.witness.resolve() == args.output.resolve():
        ap.error('Use a separate output file.')
    model = Trial(args.witness, args.wide, args.rank, args.cap, args.floor)
    U, f = model.grid(args.grid)
    if not len(U):
        raise ValueError('No near-active constraints. Try a finer grid.')
    for k in range(args.rounds):
        model.solve(U, args.penalty)
        candidates, value = model.grid(args.grid)
        active = U[model.dual > .001]
        if not len(active) and not len(candidates):
            model.save(args.output)
            break
        V = ascent(np.vstack([active, candidates]), value, model.upper)
        score = value(V)
        print('sample peak', score.max(), flush=True)
        W = V[np.argsort(-score)[:100]]
        W = W[value(W) > .0003]
        model.save(args.output)
        if not len(W):
            break
        U = np.unique(np.vstack([W, active if k % 3 == 0 else U]), axis=0)
