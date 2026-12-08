"""
Trap encounter via Byers' Effective Attraction Radius.

Replaces the threshold/active-space calculation in both of the team's PDFs.
Published mosquito olfaction reports stimulus LOADING, not air concentration
(Costantini et al. 2001 give a threshold of "10^-6 g"), so the C_th in g/m3 that
those documents needed is not an obtainable quantity. Byers introduced EAR for
exactly this reason: active-space plumes "have proven exceedingly difficult to
quantify in nature".

    EAR = r_trap * sqrt(C_baited / C_unbaited)                        (Byers 1989)

because interception scales with cross-sectional area. EAR is then used directly
in an encounter-rate model: a flying insect covering path length v per hour sweeps
an area 2*EAR*v, so with N traps in area A,

    lambda = 2 * EAR * v * N / A                 [encounters per hour]
    P(encounter in one hour) = 1 - exp(-lambda)

Note v is PATH LENGTH, not net displacement. Mark-release-recapture gives net
displacement, which is a lower bound.

r_trap comes from station_geometry.py, which reads it off the team's STEP files, and is
no longer a guess. Byers' r is the interception cross-section, and the MOSKATEER
part is a four-port landing-and-feeding station rather than a suction trap, so
there are three defensible readings of it (27.50 / 46.25 / 130.00 mm). All three
are swept; see geometry.R_TRAP_CANDIDATES. The 0.15 m that v4 used is larger
than any dimension on the device.
"""
import math, os, sys
_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _d in ("01_station_geometry", "04_population_lifecycle_model"):
    _p = os.path.join(_ROOT, _d)
    if _p not in sys.path:
        sys.path.insert(0, _p)

import numpy as np
import parameters as prm


def ear_metres(catch_ratio=None, trap_radius=None):
    cr = prm.TRAP_CATCH_RATIO.value if catch_ratio is None else catch_ratio
    r = prm.TRAP_RADIUS.value if trap_radius is None else trap_radius
    if r is None:
        raise ValueError("TRAP_RADIUS unfilled; see parameters.py")
    if cr < 1.0:
        raise ValueError(f"catch ratio {cr} < 1 means the bait repels; EAR undefined")
    return r * math.sqrt(cr)


def encounter_prob_per_hour(ear, path_len_m_per_hour, n_traps, area_m2):
    """P(a given mosquito encounters at least one trap in one active hour)."""
    if n_traps <= 0:
        return 0.0
    lam = 2.0 * ear * path_len_m_per_hour * n_traps / area_m2
    return 1.0 - math.exp(-lam)


def traps_for_target_encounter(p_target, ear, path_len, area_m2):
    """Inverse: how many traps to reach a target per-hour encounter probability."""
    lam = -math.log(1.0 - p_target)
    return lam * area_m2 / (2.0 * ear * path_len)


# ─────────────────────────── self-tests ───────────────────────────
def test_monotone_in_traps():
    e = ear_metres(12.6, 0.15)
    ps = [encounter_prob_per_hour(e, 200, n, 10_000) for n in (0, 1, 4, 16, 64)]
    assert ps == sorted(ps), ps
    assert ps[0] == 0.0
    return True


def test_ear_scales_as_sqrt_ratio():
    assert abs(ear_metres(4.0, 0.1) / ear_metres(1.0, 0.1) - 2.0) < 1e-12
    return True


def test_rejects_repellent():
    try:
        ear_metres(0.5, 0.1)
    except ValueError:
        return True
    raise AssertionError("should reject catch ratio < 1")


def test_bounded_probability():
    e = ear_metres(12.6, 0.25)
    p = encounter_prob_per_hour(e, 600, 10_000, 10_000)
    assert 0.0 <= p <= 1.0
    return True


def run_self_tests():
    for t in (test_monotone_in_traps, test_ear_scales_as_sqrt_ratio,
              test_rejects_repellent, test_bounded_probability):
        t(); print(f"  PASS  {t.__name__}")
    return True


if __name__ == "__main__":
    print("effective_attraction_radius.py self-tests"); run_self_tests()
    print("\nEAR over the plausible trap-radius range, [Schmied2008] catch ratios")
    print(f"{'r_trap (m)':>11}{'EAR @5.8x':>12}{'EAR @12.6x':>12}")
    for r in (0.05, 0.10, 0.15, 0.20, 0.25):
        print(f"{r:>11.2f}{ear_metres(5.8, r):>12.2f}{ear_metres(12.6, r):>12.2f}")
    print("\n  For comparison, an earlier, unsourced diffusion estimate asserted 6 m.")
    print("\n  EAR for the AS-DESIGNED station (station_cad/*.step), foot-odour control 12.6x")
    import station_geometry as geo
    for k, r in geo.R_TRAP_CANDIDATES.items():
        mark = "  <- default" if k == geo.R_TRAP_DEFAULT_KEY else ""
        print(f"    {k:18s} r = {r*1e3:6.2f} mm   EAR = {ear_metres(12.6, r):.3f} m{mark}")
    print(f"    v4's 0.15 m guess  r = 150.00 mm   EAR = {ear_metres(12.6, 0.15):.3f} m")
    print("\nP(encounter a trap per active hour), 1 ha, EAR = 0.53 m (r=0.15, 12.6x)")
    e = ear_metres(12.6, 0.15)
    print(f"{'traps/ha':>9}" + "".join(f"{v:>12}" for v in ("v=100 m/h", "v=300 m/h", "v=600 m/h")))
    for n in (1, 2, 4, 10, 24, 50, 100):
        row = "".join(f"{encounter_prob_per_hour(e, v, n, 10_000):>12.4f}"
                      for v in (100, 300, 600))
        print(f"{n:>9}" + row)
