"""Optional D5 search. Pass rows or first and a fresh output directory."""
import argparse
import json
from pathlib import Path
from candidates import improve, fit, marks, verify_row, Q, here, a44, radial


def last_rows(out):
    original_segments, original_test = fit.segments, fit.marked
    solutions = []
    reused = None
    try:
        for rows, template in json.loads((here/'last.json').read_text()):
            i, n, p = radial.key(template)
            fit.marked = lambda obj, light: verify_row(tuple(rows),obj)
            if p == 4 and i == 7:
                # A single unrestricted vector applies to all these cases.
                if reused is None:
                    fit.segments = original_segments
                    reused = fit.fit(template)
                else:
                    verify_row(tuple(rows),reused)
                result = reused
            else:
                other = list(rows)
                other.remove(i)
                if p == 4:
                    other.extend(range(rows[0]+1))
                segments = [(Q(marks[j][0],1000),Q(marks[j][1],1000),marks[j][2])
                            for j in sorted(set(other))]
                assert 1 <= len(segments) <= 3
                segments += [segments[-1]]*(3-len(segments))
                fit.segments = [original_segments[0]] + segments + original_segments[4:]
                result = fit.fit(template)
            solutions.append([rows,result])
    finally:
        fit.segments, fit.marked = original_segments, original_test
    (out/'last.json').write_text(json.dumps(solutions,separators=(',',':'))+'\n')


def run(which, out):
    out.mkdir()
    if which == 'rows':
        return last_rows(out)
    A = improve(a44/'first45.json',out/'newfirst.json',20,8,1e-6,.04,1800.)
    A = improve(out/'newfirst.json',out/'newfirst2.json',23,9,3e-7,.03,3000.,active=A)
    improve(out/'newfirst2.json',out/'newfirst3.json',18,8,3e-7,.03,3000.,active=A)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('which',choices=['rows','first'])
    parser.add_argument('folder',type=Path)
    args = parser.parse_args()
    run(args.which,args.folder)
