"""One-element comparison of tabulated CCX hardening and Armstrong–Frederick.
Run with CCX=/path/to/ccx python3 copper_coupon.py OUTPUT_DIRECTORY.
Temperatures in Celsius, strain in fractions, stress in MPa.
"""
import csv
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

TEMPS = (20, 200, 400, 550)
# You & Miskiewicz, tables 2 and 3: sigma0, Q, b, C, gamma
DATA = {
    'PH': [(273,-43,6,148575,930),(275,-60,8,140000,975),
           (238,-68,10,117500,1023),(170,-80,12,110000,1040)],
    'AS': [(25,81,15,55074,729),(20,69,25,51206,858),
           (17,45,50,43335,1054),(18,35,75,36913,1321)]}
# Common elastic fixture for both implementations. Constant E isolates hardening.
E = 81000.
N_CYCLES = 15


def params(state, temp):
    for i, hi in enumerate(TEMPS[1:]):
        if temp <= hi:
            w = (temp - TEMPS[i]) / (hi - TEMPS[i])
            return tuple(a + w*(b-a) for a,b in zip(DATA[state][i],DATA[state][i+1]))
    raise ValueError(temp)


def ref_update(previous, strain, temp, state):
    ep, p, x, old_c = previous
    y, q, b, c, g = params(state,temp)
    # Integrate the thermal term X dC/C at fixed plastic strain, before
    # the isothermal plastic correction. R(p,T) evaluated at current T.
    x *= c / old_c
    trial = E*(strain-ep)
    sign = 1 if trial >= x else -1

    def residual(dp):
        x1 = x*math.exp(-g*dp) - sign*c/g*math.expm1(-g*dp)
        radius = y-q*math.expm1(-b*(p+dp))
        return sign*(trial-x1)-E*dp-radius, x1

    dp = 0.
    if residual(0.)[0] > 0.:
        lo, hi = 0., abs(strain-ep) + (abs(x) + c/g + abs(y) + abs(q))/E
        assert residual(hi)[0] < 0.
        for _ in range(44):
            mid = (lo+hi)/2
            if residual(mid)[0] > 0:
                lo = mid
            else:
                hi = mid
        dp = (lo+hi)/2
    return ep+sign*dp, p+dp, residual(dp)[1], c


def history(span, offset, thermal):
    low, high = offset-span/2, offset+span/2
    return [(e, 550 if not thermal or e==high else 20)
            for _ in range(N_CYCLES) for e in (high,low)]


def deck(state, endpoints, points, limit, divisions, thermal, *, nlgeom=False):
    initial = 20 if thermal else 550
    lines = ['*NODE','1,0,0,0','2,1,0,0','3,1,1,0','4,0,1,0',
             '5,0,0,1','6,1,0,1','7,1,1,1','8,0,1,1',
             '*ELEMENT,TYPE=C3D8,ELSET=EALL','1,1,2,3,4,5,6,7,8',
             '*NSET,NSET=X0','1,4,5,8','*NSET,NSET=X1','2,3,6,7',
             '*NSET,NSET=Y0','1,2,5,6','*NSET,NSET=Z0','1,2,3,4',
             '*NSET,NSET=ALL','1,2,3,4,5,6,7,8',
             '*SOLID SECTION,ELSET=EALL,MATERIAL=CU','*MATERIAL,NAME=CU','*ELASTIC']
    temperatures = TEMPS if thermal else (550,)
    for t in temperatures:
        lines.append(f'{E},0.28,{t}')
    for card in ('*PLASTIC,HARDENING=COMBINED','*CYCLIC HARDENING'):
        lines.append(card)
        for t in temperatures:
            y,q,b,c,g = params(state,t)
            for j in range(points):
                p = limit*(j/(points-1))**2
                h = -c/g*math.expm1(-g*p) if card.startswith('*PLASTIC') else -q*math.expm1(-b*p)
                lines.append(f'{y+h:.13g},{p:.13g},{t}')
    lines += ['*INITIAL CONDITIONS,TYPE=TEMPERATURE',f'ALL,{initial}',
              '*BOUNDARY','X0,1,1','Y0,2,2','Z0,3,3']
    for strain,temp in endpoints:
        lines += ['*STEP,NLGEOM' if nlgeom else '*STEP','*STATIC,DIRECT',f'{1/divisions},1',
                  '*BOUNDARY',f'X1,1,1,{strain:.12g}',
                  '*TEMPERATURE',f'ALL,{temp}','*EL PRINT,ELSET=EALL,FREQUENCY=1',
                  'S,PEEQ,E','*NODE PRINT,NSET=X1','NT','*END STEP']
    return '\n'.join(lines)+'\n'


def parse_dat(path):
    blocks = {'stresses': [], 'equivalent plastic strain': [], 'strains': [], 'temperatures': []}
    group = None
    for line in path.read_text().splitlines():
        s = line.strip()
        key = next((k for k in blocks if s.startswith(k)), None)
        if key:
            group = key
        elif group is not None and (re.match(r'^1\s+1\s+',s) if group!='temperatures' else re.match(r'^2\s+',s)):
            fields = s.split()
            if group=='stresses':
                assert max(abs(float(v)) for v in fields[3:]) < .001, fields
            blocks[group].append(float(fields[1 if group=='temperatures' else 2]))
            group = None
    return tuple(blocks.values())


def solve(deck_text):
    with tempfile.TemporaryDirectory() as d:
        path = Path(d)
        (path/'coupon.inp').write_text(deck_text)
        proc = subprocess.run([os.environ.get('CCX','ccx'),'coupon'],cwd=d,
                              capture_output=True,text=True,env={**os.environ,'OMP_NUM_THREADS':'1'})
        if proc.returncode or 'Job finished' not in proc.stdout or '*ERROR' in proc.stdout:
            raise RuntimeError(proc.stdout[-4000:] + proc.stderr[-1000:])
        return parse_dat(path/'coupon.dat')


def run(state, case, span, offset, thermal, points, limit, divisions, *, nlgeom=False):
    ends = history(span,offset,thermal)
    sigma,peeq,exx,nt = solve(deck(state,ends,points,limit,divisions,thermal,nlgeom=nlgeom))
    assert len(sigma)==len(peeq)==len(ends)*divisions, (len(sigma),len(peeq))
    prev_e, prev_t = 0., 20 if thermal else 550
    ref = (0.,0.,0.,params(state,prev_t)[3])
    output = []
    for half,(end_e,end_t) in enumerate(ends):
        for j in range(1,divisions+1):
            t = prev_t + (end_t-prev_t)*j/divisions
            e = prev_e + (end_e-prev_e)*j/divisions
            ref = ref_update(ref,e,t,state)
            i = half*divisions+j-1
            expected_exx = e + 0.5*e**2 if nlgeom else e
            assert abs(exx[i]-expected_exx)<1e-8 and abs(nt[i]-t)<1e-3, (exx[i],e,nt[i],t)
            output.append((1+half//2,i+1,t,e,sigma[i],E*(e-ref[0]),peeq[i],ref[1],e-sigma[i]/E,ref[0]))
        prev_e,prev_t = end_e,end_t
    return output


def check_tail(out):
    # Compare identical ascending data up to p=.002. After that point
    # either leave the table short, extend it flat, or continue its slope.
    base = deck('AS',[(.012,550),(-.012,550)],4,.5,32,False)
    curves = {}
    for label,extra in [('short',''),('flat','30,0.5,550\n'),('slope','5010,0.5,550\n')]:
        inp = re.sub(r'(?<=HARDENING=COMBINED\n).*?(?=\*CYCLIC)',
                     '10,0,550\n30,.002,550\n'+extra,base,flags=re.S)
        inp = re.sub(r'(?<=\*CYCLIC HARDENING\n).*?(?=\*INITIAL)',
                     '10,0,550\n10,.5,550\n',inp,flags=re.S)
        with tempfile.TemporaryDirectory() as d:
            path = Path(d)
            (path/'tail.inp').write_text(inp)
            subprocess.run([os.environ.get('CCX','ccx'),'tail'],cwd=d,check=True,
                           stdout=subprocess.DEVNULL,env={**os.environ,'OMP_NUM_THREADS':'1'})
            curves[label] = parse_dat(path/'tail.dat')[0]
    assert all(len(v)==64 for v in curves.values())
    with (out/'tail.csv').open('w',newline='') as f:
        writer = csv.writer(f)
        writer.writerow(curves)
        writer.writerows(zip(*curves.values()))


def main(out):
    out.mkdir(parents=True,exist_ok=True)
    check_tail(out)
    with (out/'coupon_summary.csv').open('w',newline='') as f:
        summary = csv.writer(f)
        summary.writerow('state case points p_end subdivisions peak_stress_error_cycle15_MPa ccx_high_MPa ref_high_MPa ccx_low_MPa ref_low_MPa ccx_peeq ref_peeq ccx_signed_drift15 ref_signed_drift15'.split())
        for state in DATA:
            for case,span,offset,thermal in [('paper',.01,0,False),('narrow36',.0036,0,False),
                    ('narrow42',.0042,0,False),('offset46',.0046,.0023,False),
                    ('thermal',.0042,.0021,True)]:
                configs = [(129,.5,16)]
                if case=='paper':
                    configs += [(33,.5,16),(257,.5,16),(129,.002,16),(129,.5,32)]
                if thermal:
                    configs += [(129,.5,32)]
                for pts,limit,n in configs:
                    rows = run(state,case,span,offset,thermal,pts,limit,n)
                    last = rows[-2*n:]
                    high,low,prior = last[n-1],last[-1],rows[-2*n-1]
                    summary.writerow([state,case,pts,limit,n,max(abs(r[4]-r[5]) for r in last),
                        high[4],high[5],low[4],low[5],low[6],low[7],low[8]-prior[8],low[9]-prior[9]])
                    f.flush()
                    with (out/f'{state}_{case}_{pts}_{limit}_{n}.csv').open('w',newline='') as loop:
                        writer = csv.writer(loop)
                        writer.writerow('cycle increment T_C strain ccx_MPa ref_MPa ccx_peeq ref_peeq ccx_ep ref_ep'.split())
                        writer.writerows(rows)


if __name__ == '__main__':
    main(Path(sys.argv[1]))
