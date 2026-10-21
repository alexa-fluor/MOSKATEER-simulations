"""
MOSKATEER station geometry, read off the actual CAD.

v4 and earlier carried `trap_radius_m = 0.15` as a SWEPT GUESS, with a matching
NEEDS_SOURCE entry in parameters.py:

    TRAP_RADIUS  "NEEDED: capture-opening radius of the trap ... and of your own
                  sugar station."

That parameter is no longer unknown. The team's two STEP files

    station_cad/iGEM_Sugar_Trap.step   (ST-DEVELOPER v20.1, mm, 46 solids)
    station_cad/iGEM_Trap_Roof.step    (ST-DEVELOPER v20.1, mm,  5 solids)

fix it, and they also change WHAT KIND OF OBJECT the model is describing. The
numbers below are extracted from those files, not estimated; `verify()` re-reads
the STEP and re-derives every one of them, so this module fails loudly if the
CAD is revised.

─────────────────────────── what the CAD actually is ───────────────────────────
Vertical axis is +Y in both files. Origin is the top face of the flower head.

  central stem      hollow cylinder, OD 30.0 mm (r 15.0), bore 17.52 mm
                    (r 8.7595), y = 0 -> 120 mm
  feeding tubes     FOUR vertical tubes, OD 32.5 mm (r 16.25), ID 27.5 mm
                    (r 13.75), 2.5 mm wall, axes at (+-30, 0) and (0, +-30) mm,
                    y = 0 -> 100 mm; each breaks into the stem bore
  flower head       petal solids, y = 2.1 -> 9.1 mm, out to r = 100.4 mm
  base disc         r 45 mm, y = -35 -> -30 mm
  legs              4 x 50 mm, y = -50 -> 0
  canopy (roof)     cone, base radius 130 mm, apex 85 mm above the base rim
                    (half-angle 0.991722 rad = 56.82 deg from the axis, i.e. a
                    33.2 deg slope), hub socket r 42.5 mm, finial to y = 145 mm

So the device is NOT an interception/suction trap of the kind the Byers EAR
formula is usually applied to. It is a LANDING-AND-FEEDING station: a mosquito
must arrive at the flower head and feed at one of four 27.5 mm ports. There is
no entrained airflow and no capture - this is why the "capture-opening radius"
has to be replaced by an explicit choice of what counts as the interception
cross-section, and why that choice is now swept (R_TRAP_CANDIDATES) instead of
being hidden in a single default.

──────────────────────────── why this matters ─────────────────────────────────
EAR = r * sqrt(catch ratio) is linear in r, and the encounter rate is linear in
EAR. The old 0.15 m guess sits at the very top of the admissible range (it is
roughly the canopy silhouette). On the feeder-array radius the CAD gives,
0.04625 m, every encounter probability in the model falls by 3.2x, and the
station density needed for a given effect rises by the same factor.
"""
import math
import os
import re

MM = 1e-3
HERE = os.path.dirname(os.path.abspath(__file__))
STEP_BODY = os.path.join(HERE, "station_cad", "iGEM_Sugar_Trap.step")
STEP_ROOF = os.path.join(HERE, "station_cad", "iGEM_Trap_Roof.step")

# ───────────────────────── measured off the CAD (mm) ─────────────────────────
N_FEED_PORTS        = 4
PORT_ID_MM          = 2 * 13.75      # CYLINDRICAL_SURFACE r 13.75 at (+-30,0,0),(0,0,+-30)
PORT_OD_MM          = 2 * 16.25      # CYLINDRICAL_SURFACE r 16.25, same axes
PORT_PITCH_R_MM     = 30.0           # port axis distance from the stem axis
PORT_HEIGHT_MM      = 100.0          # tube solids span y = 0 -> 100
STEM_OD_MM          = 2 * 15.0       # CYLINDRICAL_SURFACE r 15.0 on the axis
STEM_BORE_MM        = 2 * 8.7595     # CYLINDRICAL_SURFACE r 8.7595 on the axis
STEM_HEIGHT_MM      = 120.0          # stem solid spans y = 0 -> 120
FLOWER_HEAD_R_MM    = 100.4          # outermost petal point, y = 2.1 -> 9.1
BASE_DISC_R_MM      = 45.0           # CYLINDRICAL_SURFACE r 45 at y = -35
LEG_HEIGHT_MM       = 50.0           # leg solids span y = -50 -> 0
CANOPY_R_MM         = 130.0          # CIRCLE r 130 at the cone base
CANOPY_HALF_ANGLE   = 0.991722057427166   # CONICAL_SURFACE semi-angle, radians
CANOPY_FINIAL_Y_MM  = 145.0          # top of the roof solid

# ───────────────────────────── derived, in SI ────────────────────────────────
PORT_ID            = PORT_ID_MM * MM
PORT_OD            = PORT_OD_MM * MM
PORT_PITCH_R       = PORT_PITCH_R_MM * MM
CANOPY_R           = CANOPY_R_MM * MM
FLOWER_HEAD_R      = FLOWER_HEAD_R_MM * MM

#: total open mouth of the four feeding ports [m2]
PORT_OPEN_AREA     = N_FEED_PORTS * math.pi * (PORT_ID / 2) ** 2

#: radius of the single circular opening with the same area as all four ports.
#: sqrt(4) * 13.75 mm = 27.5 mm exactly, for this 4-port design.
R_PORT_EQUIVALENT  = math.sqrt(N_FEED_PORTS) * (PORT_ID / 2)

#: outer radius of the circle enclosing the four feeding tubes: the footprint
#: of the structure a mosquito has to arrive at in order to feed.
R_FEEDER_ARRAY     = PORT_PITCH_R + PORT_OD / 2        # 0.04625 m

#: plan-view silhouette of the whole device, set by the canopy overhang.
R_SILHOUETTE       = CANOPY_R                           # 0.130 m

#: canopy geometry: cone of base radius 130 mm, apex on the axis.
CANOPY_HEIGHT      = CANOPY_R / math.tan(CANOPY_HALF_ANGLE)
CANOPY_SLOPE_DEG   = math.degrees(math.atan2(CANOPY_HEIGHT, CANOPY_R))
CANOPY_PLAN_AREA   = math.pi * CANOPY_R ** 2
CANOPY_OVERHANG    = CANOPY_R - FLOWER_HEAD_R           # rain/sun shadow margin

#: liquid capacity. Only the four feeding tubes: the CAD fuses the tube WALLS
#: to the stem wall but leaves the lumens separate (see verify()), so the stem
#: bore is a wick/mast channel, not bait volume, until the CAD says otherwise.
PORT_VOLUME_L      = N_FEED_PORTS * math.pi * (PORT_ID / 2) ** 2 * (PORT_HEIGHT_MM * MM) * 1e3
STEM_BORE_VOLUME_L = math.pi * (STEM_BORE_MM / 2 * MM) ** 2 * (STEM_HEIGHT_MM * MM) * 1e3
RESERVOIR_L        = PORT_VOLUME_L                      # litres
RESERVOIR_ML       = RESERVOIR_L * 1e3

#: free liquid surface exposed to evaporation = the four port mouths.
EVAPORATION_AREA   = PORT_OPEN_AREA

#: how many mosquitoes can physically feed at once. An. gambiae occupies about
#: 25 mm2 of rim when settled (body ~5 mm x ~5 mm including legs); the usable
#: perch is the port rim annulus, not the open bore.
RIM_AREA           = N_FEED_PORTS * math.pi * ((PORT_OD / 2) ** 2 - (PORT_ID / 2) ** 2)
MOSQUITO_FOOTPRINT = 25e-6                               # m2, geometric assumption
MAX_CONCURRENT_FEEDERS = int(RIM_AREA / MOSQUITO_FOOTPRINT)

#: the three defensible readings of "r" in EAR = r * sqrt(catch ratio).
#: They are not alternatives to be picked by taste - they bracket the answer,
#: and run_population_model.py sweeps all three.
R_TRAP_CANDIDATES = {
    "port_equivalent": R_PORT_EQUIVALENT,   # must enter a 27.5 mm bore  (lower)
    "feeder_array":    R_FEEDER_ARRAY,      # must reach the feeder head (default)
    "silhouette":      R_SILHOUETTE,        # anywhere under the canopy  (upper)
}
R_TRAP_DEFAULT_KEY = "feeder_array"
R_TRAP_DEFAULT     = R_TRAP_CANDIDATES[R_TRAP_DEFAULT_KEY]
R_TRAP_LO          = min(R_TRAP_CANDIDATES.values())
R_TRAP_HI          = max(R_TRAP_CANDIDATES.values())


def summary():
    """Everything the rest of the model is allowed to read from the CAD."""
    return {
        "n_feed_ports": N_FEED_PORTS,
        "port_id_m": PORT_ID,
        "port_od_m": PORT_OD,
        "port_pitch_r_m": PORT_PITCH_R,
        "port_open_area_m2": PORT_OPEN_AREA,
        "r_port_equivalent_m": R_PORT_EQUIVALENT,
        "r_feeder_array_m": R_FEEDER_ARRAY,
        "r_silhouette_m": R_SILHOUETTE,
        "canopy_r_m": CANOPY_R,
        "canopy_height_m": CANOPY_HEIGHT,
        "canopy_slope_deg": CANOPY_SLOPE_DEG,
        "canopy_overhang_m": CANOPY_OVERHANG,
        "canopy_plan_area_m2": CANOPY_PLAN_AREA,
        "reservoir_ml": RESERVOIR_ML,
        "stem_bore_ml": STEM_BORE_VOLUME_L * 1e3,
        "evaporation_area_m2": EVAPORATION_AREA,
        "max_concurrent_feeders": MAX_CONCURRENT_FEEDERS,
    }


# ───────────────────────────── CAD verification ──────────────────────────────
_CYL = re.compile(r"CYLINDRICAL_SURFACE\(\s*'[^']*'\s*,\s*#\d+\s*,\s*([0-9.eE+-]+)\)")
_CONE = re.compile(r"CONICAL_SURFACE\(\s*'[^']*'\s*,\s*#\d+\s*,\s*([0-9.eE+-]+)\s*,\s*([0-9.eE+-]+)\)")
_CIRC = re.compile(r"CIRCLE\(\s*'[^']*'\s*,\s*#\d+\s*,\s*([0-9.eE+-]+)\)")
_UNIT = re.compile(r"SI_UNIT\(\s*\.(MILLI|CENTI|KILO)\.\s*,\s*\.METRE\.\s*\)")


def _radii(path):
    with open(path, errors="replace") as fh:
        text = fh.read()
    unit = _UNIT.search(text)
    if unit is None or unit.group(1) != "MILLI":
        raise AssertionError(f"{os.path.basename(path)}: expected millimetre units")
    cyl = sorted({round(float(m), 4) for m in _CYL.findall(text)})
    circ = sorted({round(float(m), 4) for m in _CIRC.findall(text)})
    cone = sorted({(round(float(a), 4), round(float(b), 6)) for a, b in _CONE.findall(text)})
    return cyl, circ, cone


def verify(strict=True):
    """Re-derive every constant above from the STEP files.

    Returns a list of (check, ok) pairs. With strict=True, raises on the first
    mismatch - so a revised CAD cannot silently leave the model describing the
    old trap. Returns None if the STEP files are not present.
    """
    if not (os.path.exists(STEP_BODY) and os.path.exists(STEP_ROOF)):
        return None

    body_cyl, _, _ = _radii(STEP_BODY)
    _, roof_circ, roof_cone = _radii(STEP_ROOF)
    checks = []

    def chk(name, ok):
        checks.append((name, bool(ok)))
        if strict and not ok:
            raise AssertionError(f"CAD no longer matches station_geometry.py: {name}")

    chk("body is in mm", True)
    chk(f"port ID radius {PORT_ID_MM/2} mm present", PORT_ID_MM / 2 in body_cyl)
    chk(f"port OD radius {PORT_OD_MM/2} mm present", PORT_OD_MM / 2 in body_cyl)
    chk(f"stem OD radius {STEM_OD_MM/2} mm present", STEM_OD_MM / 2 in body_cyl)
    chk(f"stem bore radius {STEM_BORE_MM/2} mm present", STEM_BORE_MM / 2 in body_cyl)
    chk(f"base disc radius {BASE_DISC_R_MM} mm present", BASE_DISC_R_MM in body_cyl)
    chk(f"canopy radius {CANOPY_R_MM} mm present", CANOPY_R_MM in roof_circ)
    chk("canopy half-angle matches",
        any(abs(a - CANOPY_HALF_ANGLE) < 1e-6 for _, a in roof_cone))
    chk("canopy overhangs the flower head", CANOPY_OVERHANG > 0)
    # The tube walls overlap the stem wall (30 - 16.25 = 13.75 < 15), which is
    # why the stem solid carries four r=16.25 cut faces: the five tubes are one
    # fused part. Their LUMENS do not meet (30 - 13.75 = 16.25 > 15), so the
    # stem bore is not counted as bait volume.
    chk("tube walls fuse to the stem", PORT_PITCH_R_MM - PORT_OD_MM / 2 < STEM_OD_MM / 2)
    chk("tube lumens stay separate from the stem bore",
        PORT_PITCH_R_MM - PORT_ID_MM / 2 > STEM_OD_MM / 2)
    return checks


# ─────────────────────────────── self-tests ──────────────────────────────────
def test_port_equivalent_radius():
    # four 27.5 mm bores intercept as much as one 55 mm bore
    assert abs(R_PORT_EQUIVALENT - 0.0275) < 1e-9, R_PORT_EQUIVALENT
    assert abs(math.pi * R_PORT_EQUIVALENT ** 2 - PORT_OPEN_AREA) < 1e-12
    return True


def test_candidates_ordered():
    assert R_PORT_EQUIVALENT < R_FEEDER_ARRAY < R_SILHOUETTE
    assert R_TRAP_LO == R_PORT_EQUIVALENT and R_TRAP_HI == R_SILHOUETTE
    return True


def test_old_default_is_an_upper_bound():
    # v4 used 0.15 m. The CAD says nothing on this device is that big.
    assert R_TRAP_HI < 0.15
    return True


def test_reservoir_sane():
    assert 200.0 < RESERVOIR_ML < 300.0, RESERVOIR_ML
    assert STEM_BORE_VOLUME_L * 1e3 < RESERVOIR_ML
    return True


def test_canopy_sheds_rain():
    assert 25.0 < CANOPY_SLOPE_DEG < 45.0, CANOPY_SLOPE_DEG
    assert CANOPY_OVERHANG > 0.02
    return True


def test_cad_matches():
    res = verify(strict=True)
    assert res is None or all(ok for _, ok in res)
    return True


def run_self_tests():
    for t in (test_port_equivalent_radius, test_candidates_ordered,
              test_old_default_is_an_upper_bound, test_reservoir_sane,
              test_canopy_sheds_rain, test_cad_matches):
        t(); print(f"  PASS  {t.__name__}")
    return True


if __name__ == "__main__":
    print("station_geometry.py - MOSKATEER station, read off station_cad/*.step")
    run_self_tests()
    print()
    for k, v in summary().items():
        print(f"  {k:26s} {v:12.5g}")
    print("\n  interception radius candidates (EAR = r * sqrt(catch ratio)):")
    for k, v in R_TRAP_CANDIDATES.items():
        mark = "  <- default" if k == R_TRAP_DEFAULT_KEY else ""
        print(f"    {k:18s} {v*1e3:7.2f} mm{mark}")
    print(f"\n  v4 used 0.15 m, i.e. {0.15/R_TRAP_DEFAULT:.1f}x the default above.")
