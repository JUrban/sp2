"""Optional continuation of candidates.py for the additional D5 trials."""
from candidates import improve, fit, marks, verify_row, Q, here, a44, radial
from pathlib import Path
import argparse
import numpy as np
import json


def added_rows(out):
    original_segments, original_test = fit.segments, fit.marked
    solutions = []
    try:
        for rows, template in json.loads((here/'added.json').read_text()):
            i, n, p = radial.key(template)
            other = list(rows)
            other.remove(i)
            if p == 4:
                other.extend(range(rows[0]+1))
            segments = [(Q(marks[j][0],1000),Q(marks[j][1],1000),marks[j][2])
                        for j in sorted(set(other))]
            fit.segments = original_segments
            # At four marks a selected trial with i=7 can reuse the
            # unrestricted coefficient vector of the all-7 case.
            if 1 <= len(segments) <= 3 and not (p == 4 and i == 7 and template['b'] == 8):
                segments += [segments[-1]]*(3-len(segments))
                fit.segments = [original_segments[0]] + segments + original_segments[4:]
            fit.marked = lambda obj, light: verify_row(tuple(rows),obj)
            solutions.append([rows,fit.fit(template)])
    finally:
        fit.segments, fit.marked = original_segments, original_test
    (out/'added.json').write_text(json.dumps(solutions,separators=(',',':'))+'\n')


def run(which, out):
    out.mkdir()
    if which == 'rows':
        added_rows(out)
    if which == "first44":
        seed = np.array([[-.769453125864,-.769453125806,.363745958004]])
        improve(a44/"first44.json",out/"new44.json",23,8,1e-6,.04,1800.,active=seed)
    if which == 'wide':
        A = improve(a44/'wide45.json',out/'newwide.json',20,8,1e-6,.04,1800.,wide=True)
        improve(out/'newwide.json',out/'newwide2.json',22,8,4e-7,.03,2800.,wide=True,active=A)
    if which == 'both':
        A = improve(here/'both4.json',out/'both5.json',26,9,2e-7,.03,5000.)
        A = improve(out/'both5.json',out/'both6.json',22,9,2.5e-7,.03,3500.,active=A)
        A = improve(out/'both6.json',out/'both7.json',23,8,1.2e-7,.03,6000.,active=A)
        improve(out/'both7.json',out/'both8.json',23,9,7e-8,.03,8500.,active=A)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('which',choices=["rows","first44","wide","both"])
    parser.add_argument('folder',type=Path)
    args = parser.parse_args()
    run(args.which,args.folder)
