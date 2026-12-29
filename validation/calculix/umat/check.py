"""Integration check for the stock material and the patched CalculiX UMAT."""
import argparse
from math import isclose
import os
from pathlib import Path
import re
import subprocess

E0, E1, NU, ALPHA = 100000., 80000., .25, 1.e-5
BRICK = [(0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),(1,1,1),(0,1,1)]
TET = [(0,0,0),(1,0,0),(0,1,0),(0,0,1)]
TET += [tuple((a+b)/2 for a,b in zip(TET[i],TET[j]))
        for i,j in [(0,1),(1,2),(2,0),(0,3),(1,3),(2,3)]]


def input_deck(element, case, witness, cutback):
    nodes = BRICK if element=='C3D8' else TET
    name = 'ABAQUSWITNESS' if witness else 'REFERENCE'
    deck = ['*NODE,NSET=ALL']
    for i,xyz in enumerate(nodes,1):
        deck.append(','.join(map(str,(i,*xyz))))
    deck += [f'*ELEMENT,TYPE={element},ELSET=E','1,'+','.join(map(str,range(1,len(nodes)+1))),
             f'*SOLID SECTION,ELSET=E,MATERIAL={name}',f'*MATERIAL,NAME={name}']
    if witness:
        deck += ['*DEPVAR','5','*USER MATERIAL,CONSTANTS=3']
        for temp,mod in ((20,E0),(120,E1)):
            deck.append(f'{mod},{NU},{0.6 if cutback else 0},{temp}')
    else:
        deck += ['*ELASTIC',f'{E0},{NU},20',f'{E1},{NU},120']
    deck += ['*EXPANSION,ZERO=20',str(0. if case=='shear' else ALPHA),'*INITIAL CONDITIONS,TYPE=TEMPERATURE',
             'ALL,20','*BOUNDARY']
    for i,(x,y,z) in enumerate(nodes,1):
        locked = (y==0,True,True) if case=='shear' else (x==0 or case=='heat', y==0,z==0)
        for dof,fix in enumerate(locked,1):
            if fix:
                deck.append(f'{i},{dof},{dof}')
    # Two distinct load levels and a return to the initial temperature.
    for load,temp in ((30.,20),(60.,70),(30.,120),(15.,20)):
        deck += ['*STEP,INC=100','*STATIC','1,1,0.001,1','*TEMPERATURE',f'ALL,{temp}']
        if case!='heat':
            deck += ['*CLOAD']
            if element=='C3D8':
                face = (3,4,7,8) if case=='shear' else (2,3,6,7)
                per_node = load/4
            else:
                # The inclined triangle projects to area 1/2. Uniform traction
                # on a quadratic triangle loads only its three edge midpoints.
                face = (6,9,10)
                per_node = load/6
            deck += [f'{node},1,{per_node}' for node in face]
        deck += ['*EL PRINT,ELSET=E,FREQUENCY=1','S,E'+(',SDV' if witness else ''),
                 '*NODE PRINT,NSET=ALL,FREQUENCY=1','U','*END STEP']
    return '\n'.join(deck)+'\n'


def parse(path):
    blocks = {}
    key = None
    for line in path.read_text().splitlines():
        if 'for set' in line and 'time' in line:
            label = line.strip().split(' (')[0].split(' for set')[0]
            key = (float(line.split()[-1]),label)
            blocks[key] = []
        elif key and line.strip():
            items = line.split()
            if items[0].isdigit():
                skip = 1 if key[1].startswith('displacements') else 2
                blocks[key].append(tuple(map(float,items[skip:])))
            else:
                key = None
    return blocks


def solve(binary, folder, deck):
    folder.mkdir(exist_ok=True,parents=True)
    (folder/'test.inp').write_text(deck)
    with (folder/'ccx.log').open('w') as log:
        proc = subprocess.run([binary,'test'],cwd=folder,stdout=log,stderr=subprocess.STDOUT,
                              env={**os.environ,'OMP_NUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1'})
    log = (folder/'ccx.log').read_text()
    if proc.returncode or 'Job finished' not in log or '*ERROR' in log:
        raise RuntimeError(f'{folder}: {log[-1500:]}')
    sta = []
    for line in (folder/'test.sta').read_text().splitlines():
        if re.match(r'^\s*\d+\s+\d+\s+',line):
            sta.append(line.split())
    return parse(folder/'test.dat'),sta


def near(value, expected, atol):
    if not isclose(value, expected, rel_tol=3e-6, abs_tol=atol):
        raise AssertionError(f'got {value}, expected {expected} ± {atol}')


def check(stock, custom, out, element, case, cutback):
    folder = out/element/case
    ref,_ = solve(stock,folder/'native',input_deck(element,case,False,False))
    custom_folder = folder/('retry' if cutback else 'umat')
    data,sta = solve(custom,custom_folder,input_deck(element,case,True,cutback))
    points = 8 if element=='C3D8' else 4
    accepted = [row for row in sta if row[2].isdigit()]
    refused = len(sta)-len(accepted)
    if cutback:
        assert refused and any(row[2]=='2' for row in accepted), sta
        message = 'increment size decrease requested by a material user routine'
        assert (custom_folder/'ccx.log').read_text().count(message)==refused
    else:
        assert refused==0,sta
    assert max(int(row[3]) for row in accepted)<=3,sta
    times = sorted(t for t,k in data if k=='internal state variables')
    assert len(times)==len(accepted) and times[-1]==4.,(times,sta)
    for count,t in enumerate(times,1):
        states = data[t,'internal state variables']
        assert len(states)==points
        for elapsed, increments, exx, gamma, marker in states:
            near(elapsed,t,2e-6)
            near(increments,count,0)
            near(marker,0,0)
    # Compare every node, stress and strain component at each step end.
    for step,(load,T) in enumerate(((30.,20),(60.,70),(30.,120),(15.,20)),1):
        E = E0+(E1-E0)*(T-20)/100
        eth = ALPHA*(T-20)
        states = data[step,'internal state variables']
        for label in ('stresses','strains','displacements'):
            a,b = data[step,label],ref[step,label]
            assert len(a)==len(b)==(len(BRICK if element=='C3D8' else TET) if label=='displacements' else points)
            for x,y in zip(a,b,strict=True):
                for value,expected in zip(x,y,strict=True):
                    near(value,expected,1e-4 if label=='stresses' else 1e-8)
        for state,stress in zip(states,data[step,'stresses'],strict=True):
            if case=='heat':
                near(stress[0],-E*eth,1e-4)
                near(state[2],-eth,1e-8)
            elif case=='tension':
                near(stress[0],load,1e-4)
                near(state[2],load/E,1e-8)
            else:
                near(stress[3],load,1e-4)
                near(state[3],load/(E/(2*(1+NU))),1e-8)
    print(f'{element} {case} cutback={cutback}: {len(accepted)} accepted, '
          f'{refused} refused, max {max(int(r[3]) for r in accepted)} Newton iterations')


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stock',type=Path)
    parser.add_argument('custom',type=Path)
    parser.add_argument('out',type=Path)
    args = parser.parse_args()
    for element in ('C3D8','C3D10'):
        for case in ('tension','shear','heat'):
            for cutback in (False,True):
                check(args.stock.resolve(),args.custom.resolve(),args.out,element,case,cutback)
