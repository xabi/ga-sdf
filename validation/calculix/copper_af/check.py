"""CCX integration tests. Run with the path to the copper binary and an output directory."""
import csv
from ctypes import CDLL
from itertools import product
from math import floor, log10, sqrt
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import copper_coupon as ref
from check_tangent import update


def material(phase):
    return [f'*MATERIAL,NAME=ABAQUSCOPPER{phase}','*DEPVAR','14',
            '*USER MATERIAL,CONSTANTS=2',f'{ref.E},0.28']


def coupon(phase, endpoints, n, start):
    deck=ref.deck(phase,endpoints,2,.5,n,False)
    head,tail=deck.split('*INITIAL CONDITIONS',1)
    head=head.split('*MATERIAL,NAME=CU')[0].replace('MATERIAL=CU','MATERIAL=ABAQUSCOPPER'+phase)
    tail=tail.replace('ALL,550\n*BOUNDARY',f'ALL,{start}\n*BOUNDARY',1)
    return head+'\n'.join(material(phase))+'\n*INITIAL CONDITIONS'+tail.replace('S,PEEQ,E','S,SDV,E')


def execute(binary, text, threads=1, invalid=False, count=False):
    with tempfile.TemporaryDirectory() as d:
        path=Path(d)
        (path/'test.inp').write_text(text)
        env=dict(os.environ,OMP_NUM_THREADS=str(threads),CCX_NPROC_RESULTS=str(threads),
                 CCX_NPROC_EQUATION_SOLVER='1',OPENBLAS_NUM_THREADS='1')
        p=subprocess.run([binary,'test'],cwd=d,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        if invalid:
            assert p.returncode and 'copper T outside [20,550] C' in p.stdout,p.stdout[-1500:]
            return
        if p.returncode or 'Job finished' not in p.stdout or '*ERROR' in p.stdout:
            raise RuntimeError(p.stdout[-3000:])
        assert f'Using up to {threads} cpu(s) for the stress calculation' in p.stdout
        dat=(path/'test.dat').read_text()
        if not count:
            return dat
        # Refused attempts are marked with U in the status file.
        rows=[r.split() for r in (path/'test.sta').read_text().splitlines() if re.match(r'^\s*\d+\s+\d+\s+',r)]
        return dat,sum(not r[2].isdigit() for r in rows)


def fields(dat):
    group=None
    for line in dat.splitlines():
        if 'for set' in line and ' time' in line:
            group=line.strip().split(' (')[0].split(' for set')[0]
            t=float(line.split()[-1])
        elif group and re.match(r'^\s*\d+\s',line):
            cols=line.split()
            node=group=='temperatures'
            yield group,t,int(cols[0]),0 if node else int(cols[1]),tuple(map(float,cols[1 if node else 2:]))


def axial(binary,phase,label,ends,start,n,out):
    data={(k,t):v for k,t,i,j,v in fields(execute(binary,coupon(phase,ends,n,start)))
          if (i,j) in ((1,1),(2,0))}
    history=(0.,0.,0.,ref.params(phase,start)[3])
    e0,t0=0.,start
    worst=0.
    with (out/f'{phase}-{label}-{n}.csv').open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['half','increment','temp_C','strain','stress_MPa','reference_MPa','p','reference_p','ep','reference_ep'])
        for half,(end,temp) in enumerate(ends):
            for j in range(1,n+1):
                time=half+j/n
                e=e0+(end-e0)*j/n
                t=t0+(temp-t0)*j/n
                # DAT times are rounded to seven significant figures.
                time=float(f'{time:.7g}')
                s=data['stresses',time]
                sdv=data['internal state variables',time]
                history=ref.ref_update(history,e,t,phase)
                target=ref.E*(e-history[0])
                assert abs(data['strains',time][0]-e)<1e-8
                assert abs(data['temperatures',time][0]-t)<1e-3
                assert max(map(abs,s[1:]))<.001
                err=abs(s[0]-target)
                worst=max(worst,err)
                assert abs(sdv[0]-history[1])<2e-6 and abs(sdv[2]-history[0])<2e-7
                assert abs(sdv[1]-ref.params(phase,t)[3])<.15
                writer.writerow([half+1,j,t,e,s[0],target,sdv[0],history[1],sdv[2],history[0]])
                if j==n and half==len(ends)-2:
                    high=s[0]
            e0,t0=end,temp
    assert worst<1e-3,(phase,label,worst)
    return [phase,label,n,worst,high,s[0],sdv[0]]


def mesh(a,b):
    # Four elements per direction. The PH/AS interface normal is perpendicular
    # to the shear plane, so both layers share the same imposed pure shear.
    size=4
    ids={p:i for i,p in enumerate(product(range(size+1),repeat=3),1)}
    lines=['*NODE,NSET=ALL']
    for p,i in ids.items():
        lines.append(','.join(map(str,(i,*p))))
    phases={}
    corners=((0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),(1,1,1),(0,1,1))
    for i,p in enumerate(product(range(size),repeat=3),1):
        phase='PH' if p[3-a-b]<2 else 'AS'
        phases[i]=phase
        lines+=['*ELEMENT,TYPE=C3D8,ELSET='+phase,','.join(map(str,[i]+[
            ids[tuple(x+y for x,y in zip(p,c))] for c in corners]))]
    for phase in ('PH','AS'):
        lines+=[f'*SOLID SECTION,ELSET={phase},MATERIAL=ABAQUSCOPPER{phase}',*material(phase)]
    lines+=['*ELSET,ELSET=ALL_ELEMENTS','PH,AS','*INITIAL CONDITIONS,TYPE=TEMPERATURE','ALL,550','*BOUNDARY']
    for p,i in ids.items():
        for k in range(3):
            if k!=a or p[b]==0:
                lines.append(f'{i},{k+1},{k+1}')
    for gamma in (.012,-.012,.012):
        lines+=['*STEP','*STATIC,DIRECT','0.125,1','*BOUNDARY']
        for p,i in ids.items():
            if p[b]==size:
                lines.append(f'{i},{a+1},{a+1},{size*gamma}')
        lines+=['*EL PRINT,ELSET=ALL_ELEMENTS,FREQUENCY=1','S,SDV','*END STEP']
    return '\n'.join(lines)+'\n',phases


def noise(group,k):
    # Round-off floor around zero: strain-like values, then MPa.
    return 1e-12 if group=='strains' or (group=='internal state variables' and k not in (1,*range(8,14))) else 1e-9


def same_printed(one,four):
    # The assembly sums element forces in another order with several threads.
    # Allow one unit of the last printed digit (seven figures), nothing more.
    a,b=list(fields(one)),list(fields(four))
    assert a and [row[:4] for row in a]==[row[:4] for row in b]
    changed=0
    worst=0.
    for x,y in zip(a,b):
        for k,(u,v) in enumerate(zip(x[4],y[4])):
            if u==v:
                continue
            changed+=1
            ulp=10.**(floor(log10(max(abs(u),abs(v))))-6)
            assert abs(u-v)<=max(1.01*ulp,noise(x[0],k)),(x[:4],k,u,v)
            if x[0]=='stresses':
                worst=max(worst,abs(u-v))
    return f'1/4 threads: {changed} printed values differ, stress by {worst:.0e} MPa at most'


def shear(binary):
    for idx,(a,b) in enumerate(((0,1),(0,2),(1,2)),3):
        deck,phases=mesh(a,b)
        single=execute(binary,deck,1)
        parallel=execute(binary,deck,4)
        gap=same_printed(single,parallel)
        # In pure shear the scalar J2 variables are sqrt(3)*tau and
        # gamma/sqrt(3), with elastic slope 3G in this coordinate.
        target={}
        with patch.object(ref,'E',3*ref.E/(2*(1+.28))):
            for phase in ('PH','AS'):
                old=(0.,0.,0.,ref.params(phase,550)[3])
                initial=0.
                for half,end in enumerate((.012,-.012,.012)):
                    for j in range(1,9):
                        strain=(initial+(end-initial)*j/8)/sqrt(3)
                        old=ref.ref_update(old,strain,550,phase)
                        target[phase,half+j/8]=(ref.E*(strain-old[0])/sqrt(3),old[1])
                    initial=end
        worst=0.
        count=0
        for group,t,i,j,values in fields(single):
            tau,p=target[phases[i],t]
            if group=='stresses':
                count+=1
                worst=max(worst,abs(values[idx]-tau))
                assert max(abs(x) for k,x in enumerate(values) if k!=idx)<.001
            elif group=='internal state variables':
                assert abs(values[0]-p)<2e-7
        assert count==64*8*24 and worst<1e-3,(count,worst)
        print(f'shear {a+1}{b+1} {count} points/increments; {gap}; max {worst:.7f} MPa')


COLD_E,HOT_E,ALPHA=100000.,60000.,1.7e-5


def gradient_deck(service):
    # Clamped base, free sides, top moved along a turning path while a thermal
    # gradient reverses: every integration point has its own history.
    # service adds E(T), thermal expansion and automatic increments. The
    # tight iteration limit forces refused increments while metal yields.
    size=4
    base,phases=mesh(0,2)
    base=base.split('*INITIAL CONDITIONS')[0]
    if service:
        constants=f'{ref.E},0.28'
        assert base.count(constants)==2
        base=base.replace(constants,f'{COLD_E},0.28,20\n{HOT_E},0.28,550\n*EXPANSION,ZERO=20\n{ALPHA}')
    lines=[base+'*INITIAL CONDITIONS,TYPE=TEMPERATURE']
    nodes={p:i for i,p in enumerate(product(range(size+1),repeat=3),1)}
    hot=lambda p: 20+530*p[0]/size
    cold=lambda p: 550-530*p[0]/size
    lines+=[f'{i},{hot(p)}' for p,i in nodes.items()]
    lines+=['*BOUNDARY']+[f'{i},1,3' for p,i in nodes.items() if p[2]==0]
    for (ux,uy,uz),temp in zip(((.03,0,.02),(.03,.03,-.02),(-.03,.03,.01),(0,-.03,0)),(cold,hot,cold,hot)):
        lines.append('*STEP,INC=1000')
        if service:
            lines+=['*CONTROLS,PARAMETERS=TIME INCREMENTATION','2,2,9,4,10,4,,10,,','*STATIC','0.5,1,1e-5,0.5']
        else:
            lines+=['*STATIC,DIRECT','0.05,1']
        lines.append('*BOUNDARY')
        for p,i in nodes.items():
            if p[2]==size:
                lines+=[f'{i},{k},{k},{u}' for k,u in enumerate((ux,uy,uz),1)]
        lines+=['*TEMPERATURE']+[f'{i},{temp(p)}' for p,i in nodes.items()]
        lines+=['*EL PRINT,ELSET=ALL_ELEMENTS,FREQUENCY=1','S,ME,SDV','*END STEP']
    elements=dict(enumerate(product(range(size),repeat=3),1))
    return '\n'.join(lines)+'\n',phases,elements


def gradient(binary,library,service):
    lib=CDLL(library)
    deck,phases,elements=gradient_deck(service)
    single,refused=execute(binary,deck,1,count=True)
    gap=same_printed(single,execute(binary,deck,4))
    data={}
    for group,t,i,j,v in fields(single):
        data.setdefault((i,j),{}).setdefault(t,{})[group]=v
    steps={len(v) for v in data.values()}
    assert len(data)==64*8 and len(steps)==1
    steps=steps.pop()
    assert refused>0 if service else (refused==0 and steps==80),(refused,steps)
    worst=strain_gap=back_gap=0.
    finals=set()
    for (i,j),series in data.items():
        state=[0.]*14
        x=(elements[i][0]+.5)/4
        ends=[20+530*x,550-530*x,20+530*x,550-530*x,20+530*x]
        for t,row in sorted(series.items()):
            # CCX gives C3D8 the mean of its nodal temperatures.
            half=min(int(t-1e-9),3)
            temp=ends[half]+(ends[half+1]-ends[half])*(t-half)
            young=COLD_E+(HOT_E-COLD_E)*(temp-20)/530 if service else ref.E
            e=row['mechanical strains']
            # Replay this point alone from its printed mechanical strain.
            state,stress,_=update(lib,1 if phases[i]=='PH' else 2,temp,
                                  [*e[:3],*(2*g for g in e[3:])],state,young)
            worst=max(worst,*(abs(a-b) for a,b in zip(stress,row['stresses'])))
            sdv=row['internal state variables']
            strain_gap=max(strain_gap,*(abs(state[k]-sdv[k]) for k in (0,*range(2,8))))
            back_gap=max(back_gap,*(abs(state[k]-sdv[k]) for k in range(8,14)))
            assert abs(state[1]-sdv[1])<.15
        finals.add(round(state[0],6))
    print(f'gradient service={service}: 512 points x {steps} increments, {refused} refused, '
          f'{len(finals)} distinct p; {gap}; replay stress {worst:.5f} MPa, '
          f'back stress {back_gap:.5f} MPa, plastic strain {strain_gap:.1e}',flush=True)
    assert len(finals)>100,len(finals)
    assert worst<5e-3 and back_gap<5e-3 and strain_gap<1e-7,(worst,back_gap,strain_gap)


def main(binary,out):
    out.mkdir(parents=True,exist_ok=True)
    with (out/'summary.csv').open('w',newline='') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow('phase case substeps max_error_MPa high15_MPa low15_MPa p15'.split())
        for phase in ('PH','AS'):
            for temp in (19.9,550.1):
                execute(binary,coupon(phase,[(.001,temp)],1,temp),invalid=True)
            for label,span,offset,thermal in [('paper',.01,0,False),('narrow36',.0036,0,False),
                    ('narrow42',.0042,0,False),('offset46',.0046,.0023,False),('thermal',.0042,.0021,True)]:
                for n in ((16,32) if label in ('paper','thermal') else (16,)):
                    row=axial(binary,phase,label,ref.history(span,offset,thermal),20 if thermal else 550,n,out)
                    writer.writerow(row); f.flush();print(*row,flush=True)
            for temp in (20,200,400):
                ends=[(e,temp) for e,_ in ref.history(.01,0,False)]
                writer.writerow(axial(binary,phase,f'knot{temp}',ends,temp,16,out))
    shear(binary)
    for service in (False,True):
        gradient(binary,str(Path(binary).parents[1]/'lib/libcopper-af.so'),service)


if __name__=='__main__':
    main(str(Path(sys.argv[1]).resolve()),Path(sys.argv[2]))
