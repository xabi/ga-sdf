"""Differentiate the same object code that is linked into the solver."""
import ctypes as ct
from pathlib import Path
import sys

Vec = ct.c_double * 6
State = ct.c_double * 14
Matrix = ct.c_double * 36


def update(lib, phase, temp, strain, history, young=81000.):
    state = State(*history)
    stress, matrix, status = Vec(), Matrix(), ct.c_int()
    args = [ct.c_int(phase),ct.c_double(temp),ct.c_double(young),ct.c_double(.28)]
    lib.copper_update_(*(ct.byref(arg) for arg in args),Vec(*strain),state,stress,matrix,ct.byref(status))
    assert status.value==0,status.value
    return list(state),list(stress),list(matrix)


def check(lib):
    # Preload, nonproportional reload, thermal reversal, then elastic unload.
    paths = [(550.,[.003,-.001,.0005,.001,-.002,.003]),
             (400.,[-.001,.005,-.002,.004,.002,-.001]),
             (200.,[.004,-.003,.002,-.006,.003,.001]),
             (200.,[.00399,-.00299,.002,-.00599,.003,.001])]
    for phase in (1,2):
        history = State()
        for step,(t,strain) in enumerate(paths):
            state,_,jac = update(lib,phase,t,strain,history)
            if step<3:
                assert state[0]>history[0]
            else:
                assert state[0]==history[0]
            errors = []
            for h in (1e-7,1e-8):
                err = 0.
                for j in range(6):
                    hi,lo = list(strain),list(strain)
                    hi[j]+=h
                    lo[j]-=h
                    plus=update(lib,phase,t,hi,history)[1]
                    minus=update(lib,phase,t,lo,history)[1]
                    for i in range(6):
                        err=max(err,abs(jac[6*j+i]-(plus[i]-minus[i])/(2*h)))
                errors.append(err)
            assert max(errors)<1e-4,(phase,step,errors)
            print(f'phase={phase} path={step+1} max abs derivative errors (MPa):', *errors)
            history=state


def invalid(lib):
    # Bad inputs must return an error status, never a stress.
    nan=float('nan')
    for temp,young,first in ((nan,81000.,0.),(19.9,81000.,0.),(550.1,81000.,0.),
                             (300.,nan,0.),(300.,-1.,0.),(300.,81000.,nan)):
        try:
            update(lib,1,temp,[first,0,0,0,0,0],State(),young)
        except AssertionError:
            continue
        raise SystemExit(f'accepted invalid input {temp} {young} {first}')
    print('invalid inputs refused: 6')


if __name__=='__main__':
    lib=ct.CDLL(str(Path(sys.argv[1]).resolve()))
    check(lib)
    invalid(lib)
