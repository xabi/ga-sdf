"""Return nonzero if the active CCX fails the bilinear material check."""
import re
import sys
from copper_coupon import DATA, run
from copper_coupon import E, deck, solve


def main():
    strain = 0.005
    slope = (30 - 10) / 0.01
    peak = E * (10 + slope * strain) / (E + slope)
    failures = []
    for nlgeom in (False, True):
        base = deck('AS', [(strain,550),(-strain,550),(strain,550)],
                    4,0.5,16,False,nlgeom=nlgeom)
        for law in ('ISOTROPIC','KINEMATIC','COMBINED'):
            material = f'*PLASTIC,HARDENING={law}\n10,0,550\n30,0.01,550\n'
            if law == 'COMBINED':
                material += '*CYCLIC HARDENING\n10,0,550\n10,0.5,550\n'
            text, count = re.subn(r'\*PLASTIC,.*?(?=\*INITIAL)',material,base,flags=re.S)
            assert count == 1
            sigma, _, exx, _ = solve(text)
            peaks = sigma[15::16]
            assert len(sigma)==48 and len(peaks)==3
            expected = (peak,-30,30) if law=='ISOTROPIC' else (peak,)
            for e, observed in zip((strain,-strain,strain),exx[15::16]):
                assert abs(observed-(e+0.5*e**2 if nlgeom else e))<1e-8
            error = max(abs(s-r) for s,r in zip(peaks,expected))
            print(f'NLGEOM={nlgeom!s:5} {law:10}',*(f'{s:8.3f}' for s in peaks),
                  f'max error {error:.3f} MPa')
            # Finite and infinitesimal strain conventions differ by O(strain²).
            if error > (0.25 if nlgeom else 0.01):
                failures.append((nlgeom,law))
    # Report cycle endpoints separately. The kinematic table is a function
    # of accumulated p, so its slope vanishes when the table ends.
    for state in DATA:
        rows = run(state,'paper',.01,0,False,129,.5,16,nlgeom=True)
        for label, i in [('first high',15),('cycle 15 high',-17),('cycle 15 low',-1)]:
            print(f'{state} {label}: CCX {rows[i][4]:.3f}, AF {rows[i][5]:.3f} MPa')
    if failures:
        print('Bilinear check failed for', failures, file=sys.stderr)
    return bool(failures)


if __name__ == '__main__':
    sys.exit(main())
