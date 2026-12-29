"""Compare the compiled law with an independent fine integration of its rate equations.

Strain turns through all six components and temperature varies. The reference is an
explicit elastoplastic rate integration written with full 3x3 tensors: it shares
neither the implicit return, nor the Mandel basis, nor the parameter table.
"""
import ctypes as ct
from math import cos, exp, pi, sin, sqrt
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import copper_coupon as ref
from check_tangent import update

E,NU=81000.,.28
G=E/(2*(1+NU))
K=E/(3*(1-2*NU))
R=range(3)


def dot(a,b):
    return sum(a[i][j]*b[i][j] for i in R for j in R)


def path(u,thermal):
    """Engineering strain and temperature at path parameter u in [0,2]."""
    r=.004*min(1.,4*u)
    a=2*pi*u
    v=.0005*sin(a)
    e=[v+r*cos(a),v-.5*r*cos(a),v-.5*r*cos(a),r*sin(a),.5*r*sin(2*a),.5*r*sin(3*a)]
    return e,(285.+265.*cos(pi*u) if thermal else 550.)


def reference(phase,n,thermal):
    ep=[[0.]*3 for _ in R]; x=[[0.]*3 for _ in R]; p=0.
    out=[]
    c_old=ref.params(phase,path(0.,thermal)[1])[3]
    for k in range(n+1):
        e,t=path(2*k/n,thermal)
        y,q,b,c,g=ref.params(phase,t)
        full=[[e[0],e[3]/2,e[4]/2],[e[3]/2,e[1],e[5]/2],[e[4]/2,e[5]/2,e[2]]]
        tr=sum(e[:3])
        x=[[v*c/c_old for v in row] for row in x]; c_old=c
        s=[[2*G*(full[i][j]-(tr/3 if i==j else 0)-ep[i][j]) for j in R] for i in R]
        xi=[[s[i][j]-x[i][j] for j in R] for i in R]
        eq=sqrt(1.5*dot(xi,xi))
        over=eq-y-q*(1-exp(-b*p))
        if over>0:
            # One explicit plastic corrector per tiny step.
            m=[[1.5*xi[i][j]/eq for j in R] for i in R]
            dp=over/(3*G+c-g*dot(m,x)+q*b*exp(-b*p))
            for i in R:
                for j in R:
                    ep[i][j]+=dp*m[i][j]
                    x[i][j]+=dp*(2/3*c*m[i][j]-g*x[i][j])
                    s[i][j]-=2*G*dp*m[i][j]
            p+=dp
        if k and k%(n//40)==0:
            out.append([s[0][0]+K*tr,s[1][1]+K*tr,s[2][2]+K*tr,s[0][1],s[0][2],s[1][2],p])
    return out


def compiled(lib,phase,n,thermal):
    state=[0.]*14; out=[]
    for k in range(1,n+1):
        e,t=path(2*k/n,thermal)
        state,s,_=update(lib,1 if phase=='PH' else 2,t,e,state)
        if k%(n//40)==0:
            out.append([*s,state[0]])
    return out


def gap(a,b):
    return max(abs(u-v) for x,y in zip(a,b) for u,v in zip(x[:6],y[:6]))


def main(library):
    lib=ct.CDLL(str(Path(library).resolve()))
    for phase in ('PH','AS'):
        for thermal in (False,True):
            fine=reference(phase,160000,thermal)
            scatter=gap(reference(phase,80000,thermal),fine)
            runs=[compiled(lib,phase,n,thermal) for n in (40,160,640,2560)]
            errors=[gap(run,fine) for run in runs]
            p_errors=[max(abs(a[6]-b[6]) for a,b in zip(run,fine)) for run in runs]
            ratios=[a/b for e in (errors,p_errors) for a,b in zip(e,e[1:])]
            print(f'{phase} thermal={thermal} p={fine[-1][6]:.4f} reference scatter {scatter:.4f} MPa; '
                  'steps 40/160/640/2560:',*(f'{e:.3f}' for e in errors),'MPa; ratios (stress, p)',*(f'{r:.2f}' for r in ratios),f'; p errors',*(f'{e:.1e}' for e in p_errors),flush=True)
            assert scatter<.05 and errors[-1]<.5,(scatter,errors)
            # First order: four times more steps, about four times less error.
            assert all(3<r<5 for r in ratios),ratios


if __name__=='__main__':
    main(sys.argv[1])
