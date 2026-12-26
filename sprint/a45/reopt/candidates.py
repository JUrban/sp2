"""Optional D5 search. Pass rows, wide, first or both and a fresh output folder.

Numerical search alone establishes no inequalities. Solver and platform
changes may lead to different candidate files.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from common5 import Q, a44, here, marks, radial
from restricted import verify_row
from search import Trial, ascent
import fit


def generate_rows(out):
    original_segments, original_test = fit.segments, fit.marked
    solutions = []
    try:
        # Keep only the descriptors. fit.fit discards the old coefficients.
        for rows, template in json.loads((here/'larger.json').read_text()):
            i, n, p = radial.key(template)
            other = list(rows)
            other.remove(i)
            if p == 4:
                other.extend(range(rows[0]+1))
            segments = [(Q(marks[j][0],1000),Q(marks[j][1],1000),marks[j][2])
                        for j in sorted(set(other))]
            fit.segments = original_segments
            if 1 <= len(segments) <= 3:
                segments += [segments[-1]]*(3-len(segments))
                fit.segments = [original_segments[0]] + segments + original_segments[4:]
            # Use the test for the actual intervals. It checks the recovered
            # polynomial on the whole legal domain for this choice of marks.
            fit.marked = lambda obj, light: verify_row(tuple(rows),obj)
            solutions.append([rows,fit.fit(template)])
    finally:
        fit.segments, fit.marked = original_segments, original_test
    (out/'larger.json').write_text(json.dumps(solutions,separators=(',',':'))+'\n')


def contour(model, value):
    """Include samples with zero Gram determinant, in particular on price cuts."""
    q = np.array([v for a,b,_ in model.pieces for v in (a,b)])
    y = np.unique(np.r_[q,np.linspace(-1,model.upper,82),.224,.224000001,.489999999])
    Y, Z = np.meshgrid(y,y)
    Y, Z = Y.ravel(), Z.ravel()
    mask = Y <= Z
    Y, Z = Y[mask], Z[mask]
    D = np.sqrt((1-Y*Y)*(1-Z*Z))
    U = np.vstack([np.column_stack([Y,Z,Y*Z+sgn*D]) for sgn in (-1,1)])
    U = np.sort(U[(U.min(axis=1)>=-1)&(U.max(axis=1)<=model.upper)],axis=1)
    E = value(U)
    return U[np.argsort(-E)[:100]]


def improve(source, target, rounds, rank, reg, floor, cap, wide=False, active=None):
    trial = Trial(source,wide,rank,cap,floor)
    C, value = trial.grid(131)
    V = ascent(np.vstack([C,contour(trial,value)]),value,trial.upper)
    U = np.vstack([C,V] if active is None else [active,C,V])
    best = -np.inf
    saved = None
    for k in range(rounds):
        trial.solve(U,reg)
        C, value = trial.grid(131)
        A = U[trial.dual > .00002]
        V = ascent(np.vstack([A,C,contour(trial,value)]),value,trial.upper)
        score = value(V)
        predicted = -trial.n*(trial.obj @ trial.vec)-14200*score.max()
        print('peak',score.max(),V[score.argmax()],'predicted',predicted,flush=True)
        if predicted > best:
            trial.save(target)
            best, saved = predicted, A
        if score.max() < .00015:
            break
        W = V[np.argsort(-score)[:125]]
        W = W[value(W) > .00015]
        U = np.unique(np.vstack([W,A if k%4 == 0 else U]),axis=0)
    return saved


def run(which, out):
    out.mkdir()
    if which == 'rows':
        return generate_rows(out)
    if which == 'wide':
        improve(a44/'wide45.json',out/'newwide.json',20,8,1e-6,.04,1800.,wide=True)
    if which == 'first':
        A = improve(a44/'first45.json',out/'newfirst.json',20,8,1e-6,.04,1800.)
        improve(out/'newfirst.json',out/'newfirst2.json',23,9,3e-7,.03,3000.,active=A)
    if which == 'both':
        A = improve(here/'both4.json',out/'both5.json',26,9,2e-7,.03,5000.)
        A = improve(out/'both5.json',out/'both6.json',22,9,2.5e-7,.03,3500.,active=A)
        improve(out/'both6.json',out/'both7.json',23,8,1.2e-7,.03,6000.,active=A)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('which',choices=['rows','wide','first','both'])
    parser.add_argument('folder',type=Path)
    args = parser.parse_args()
    run(args.which,args.folder)
