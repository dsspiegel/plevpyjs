"""Run from the repository root. Export a finite set of model runs for the offline lab."""
from pathlib import Path
from hashlib import sha256
import json
import sys
import numpy as np
import scipy
from plevpy import atm, const

BASE = 508.17882214
CONFIG = dict(dd=1.5, q=.65, tau0=2000.)
K = [.03,.1,.3]
TEMPS = list(range(0,181,2))
OUT = Path('web')
N = 2049


def record(model):
    """Store separate one-sided limits. Each row is tau, T, Fc, slope, J.

    W/m² for fluxes. The interior and absorbed stellar fluxes are distinct.
    """
    flux = model.flux_int/1000
    pieces = []
    for a,b,conv,h in model._segments():
        lo = max(a,.1)
        assert b>lo
        t = np.geomspace(lo,b, max(36,round(52*np.log10(b/lo))))
        # Resolve the exponential boundary term at the black base. A log
        # grid alone spreads its effect over tens of optical depths.
        if b == model.tau0:
            near = b - np.geomspace(.01,12.,32)
            t = np.union1d(t,near[near > lo])
        source,u,v,gradient = model._segment(t,a,b,conv,h)
        J = model.fstar_net(t)/1000.
        T = model.scale*source**.25
        net = (u-v)*model.unit/1000.
        fc = flux+J-net if conv else np.zeros_like(t)
        np.testing.assert_allclose(net+fc-J,flux,rtol=1e-8)
        full = np.column_stack([t,T,fc,gradient,J])
        pieces.append([bool(conv),np.round(full,9).tolist()])
    return dict(I=flux, Tint=model.Tint, T0=model.T0, edges=model.boundaries, layers=pieces)


def rejected():
    # Rebuild the *rejected* one-interface profiles from the solver's diagnostics.
    # Never promote them to RC solutions. Use the same finite-slab transfer kernels.
    x = atm.RC.__new__(atm.RC)
    try:
        x.__init__(**CONFIG,Tint=100,T1=130,k1=.1,samples=N)
    except atm.NoSolution as exc:
        checks=exc.checks
    else:
        raise RuntimeError("unexpected accepted root")
    assert len(checks)==3 and not any(c.admissible for c in checks)
    rows=[]
    for check in checks:
        x.boundaries=check.boundaries
        x.i=1.
        x.T0=check.T0
        x.Tint=100.
        x.flux_int=x.unit
        rows.append(dict(**record(x),maxSlope=check.max_slope,minFlux=check.min_conv_fraction))
    return rows


def run(args,guess,n):
    return atm.RC(**args,detached=guess,samples=n)


def main():
    archive=dict(config=CONFIG,base=BASE,ks=K,temps=TEMPS,
                 cases=[],rejected=rejected(),versions=[sys.version.split()[0],np.__version__,scipy.__version__])
    report=[]
    for k in K:
        prev=None
        for t in TEMPS:
            args = dict(**CONFIG,T0=BASE,k1=k,T1=t)
            guesses=[None]
            if prev is not None:
                guesses.append(prev)
            guesses.extend([(1.,2/k,5/k),(1.,1.5/k,15/k),(1.,1.4/k,40/k),(2.,.8/k,60/k)])
            attempts=[]
            for guess in guesses:
                if guess and guess[2]>=2000: continue
                try:
                    m=run(args,guess,N)
                    fine=run(args,guess,4097)
                    assert len(m.boundaries)==len(fine.boundaries)
                    np.testing.assert_allclose(m.boundaries,fine.boundaries,rtol=1e-7)
                    np.testing.assert_allclose(m.Tint,fine.Tint,rtol=1e-8)
                    if len(m.boundaries)==3: prev=m.boundaries
                    check=next(c for c in m.checks if c.admissible)
                    assert check.residual<1e-8
                    attempts.append([guess,"accepted",float(check.residual)])
                    row=record(m)
                    if t==130 and k==.1:
                        assert abs(row['Tint']-101.80395680686)<1e-6
                    break
                except atm.NoSolution as err:
                    attempts.append([guess,str(err)])
            else:
                row=None
                print('unresolved',k,t,flush=True)
            archive['cases'].append(row)
            report.append([k,t,attempts])
    archive['sources']={f:sha256(Path(f).read_bytes()).hexdigest() for f in
                        ('build_lab.py','plevpy/atm.py','plevpy/const.py')}
    encoded=json.dumps(archive,allow_nan=False,separators=(',',':'))
    (OUT/'models.js').write_text("const MODELS="+encoded+";\n")
    Path('validation/lab.json').write_text(json.dumps(dict(
        hashes=archive['sources'],versions=archive['versions'],samples=[N,4097],
        order=['k','T_ext_K','[initial depths, outcome, normalized residual if accepted]'],
        attempts=report),indent=1,allow_nan=False))
    print(len(report),'models,',archive['cases'].count(None),'unresolved, bytes',len(encoded))


if __name__=='__main__':
    main()
