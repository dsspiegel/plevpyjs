"""An example that needs no table files. Run python -m plevpy."""
from .atm import NoSolution, RC


def main():
    print("PlEvPy | Unirradiated tutorial")
    example = RC(Tint=200, nn=2, tau0=100, sig0=9)
    print(f"T0 = {example.T0:.3f} K, P0 = {example.P0/1e6:.3f} bar (entropy proxy)")
    print("Irradiated notebook | fixed Tint = 100 K")
    args = dict(tau0=2000, q=.65, T1=130, k1=.1)
    try:
        RC(Tint=100, **args)
    except NoSolution as exc:
        for result in exc.checks:
            print(f"tau = {result.boundaries[0]:7.3f}, max slope = {result.max_slope:.4f}, "
                  f"min Fc/I = {result.min_conv_fraction:.4f}, accepted = {result.admissible}")
        if len(exc.checks) != 3 or any(c.admissible for c in exc.checks):
            raise
        base = exc.checks[-1].T0
    else:
        raise RuntimeError("unexpected single-boundary solution")
    print(f"Detached layer | holding the deepest candidate's T0 = {base:.3f} K fixed")
    m = RC(T0=base, detached=(1, 20, 40), **args)
    print("Boundaries:", *(f"{x:.5f}" for x in m.boundaries))
    print(f"Tint = {m.Tint:.5f} K. Intrinsic flux change vs rejected match = "
          f"{100*((m.Tint/100)**4-1):+.4f}% (synthetic example).")


if __name__ == "__main__":
    main()
