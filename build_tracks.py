"""Build the PlEvPy evolution face and record numerical checks. No random inputs."""
import hashlib
import json
import sys
from pathlib import Path
import numpy as np
import scipy
from plevpy import const, eos, structure, thermal as th


def anchors(grid):
    # n=1 Lane–Emden sphere. Negligible but finite external pressure.
    R = th.REF * const.Rjup
    gas = eos.Polytrope(2*const.G*R**2/np.pi)
    p = structure.at_mass(const.Mjup, gas, surface=1e2, points=16385, rtol=1e-10)
    rerr = abs(p.radius[-1]/R-1)
    eerr = abs(p.enthalpy/(-th.ENERGY*1e7/th.REF)-1)
    print("n=1 reference radius, energy relative errors", rerr, eerr)
    assert max(rerr,eerr) < 1e-5
    sol = th.integrate(0,5,1.4,lambda r: 1.,0.,1e-9)
    err = np.max(abs(sol(th.TIMES)[0] - 1/(1/1.4+th.TIMES*th.RATE)))
    assert err < 1e-10
    print("constant 1e18 W loss, max radius error (RJ)",err)
    assert grid['ks'][1] == .1 and grid['temps'] == list(range(0,181,2))
    assert grid['base'] == th.BASE and grid['config']['q'] == th.Q
    data = grid['cases'][91:182]
    assert abs(data[65]['Tint']-101.80395680686)<1e-6
    print("130 K, k=0.1 anchor Tint (K)", data[65]['Tint'])
    return np.array([m['I'] for m in data])


def main():
    print(sys.version.split()[0], 'numpy',np.__version__,'scipy',scipy.__version__)
    for f in ('build_tracks.py','plevpy/thermal.py','plevpy/const.py','plevpy/structure.py','plevpy/eos.py','web/models.js'):
        print(f,hashlib.sha256(Path(f).read_bytes()).hexdigest())
    grid = json.loads(Path('web/models.js').read_text().split('=',1)[1].strip()[:-1])
    flux = anchors(grid)
    print("DOP853 1e-9 vs 1e-11 relative tolerance, absolute 1/100 of relative, max step 0.05 Gyr")
    print("r0, reference r, grid age step, stop, E scale (J)", th.R_START,th.REF,th.TIMES[1],th.END,th.ENERGY)
    tracks = {}
    errors = []
    cases = [('dark',None,0)] + [(str(n)+'-'+str(h), n/4,h) for n in range(19) for h in (0,1)]
    for label,onset,h in cases:
        try:
            rows, balance = th.track(flux,onset,h,verify=True)
            fine,_ = th.track(flux,onset,h,tol=1e-11)
            coarse,_ = th.track(flux[::2],onset,h)
            er, el = np.max(abs(rows[:,:2]/fine[:,:2]-1),axis=0)
            sens = np.max(abs(rows[:,0]-coarse[:,0]))
            if not (er<1e-5 and el<.001 and balance<1e-5 and sens<.001):
                raise RuntimeError((er,el,balance,sens))
            errors.append([er,el,balance,sens])
            tracks[label]=rows.tolist()
        except Exception as e:
            print("FAILED",label,repr(e))
    print('passed',len(tracks),'failed',len(cases)-len(tracks),'total',len(cases))
    if errors:
        print('maxima among accepted runs: relative R, L, energy residual, 4 K vs 2 K delta R (RJ)',np.max(errors,axis=0))
    if len(tracks)!=len(cases):
        raise RuntimeError('refusing to replace tracks')
    for name in ('dark','0-0','0-1','12-0','12-1','18-0','18-1'):
        print(name,'R, L/1e18 W, T0 at 5 Gyr',tracks[name][-1])
    Path('web/tracks.js').write_text("const TRACKS="+json.dumps(tracks,allow_nan=False,separators=(',',':'))+";\n")


if __name__=='__main__':
    main()
