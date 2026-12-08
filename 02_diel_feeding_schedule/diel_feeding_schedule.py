"""
Hourly sugar-feeding activity schedule, transcribed from [Gary2006].

The paper gives a qualitative diel curve plus quantitative daily totals. This
module turns the described shape into hourly weights and then scales them so the
24-hour total matches the measured meals/day exactly. The shape is the paper's;
the daily total is the paper's; only the hour-by-hour interpolation is mine, and
it is written out explicitly below so it can be checked against their Figs 3-4.

Photoperiod: LD 13:11 h with 75-min crepuscular transitions [Gary2006, methods].
Hour 0 = start of photophase (dawn). Photophase 0-12, dusk crepuscular ~13,
scotophase 14-23.

Quoted basis:
  males   "strong dusk peak of activity occurring late in the crepuscular period,
           prior to scotophase. The peak, when almost half the males visited the
           sugar feeder in one 30-min interval, was followed by a drop to about a
           third of that value, which continued throughout scotophase and ended
           at dawn"
  females "a late-dusk peak of sugar feeding occurred ... followed by a slight
           decline for the first few hours of scotophase, then by renewed sugar
           feeding at peak levels for the remainder of the night, and finally by
           an abrupt decline before the start of the dawn crepuscular period"
  both    "As with males, female sugar feeding and flight were virtually absent
           during photophase."
"""
import os, sys
_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _d in ("01_station_geometry", "04_population_lifecycle_model"):
    _p = os.path.join(_ROOT, _d)
    if _p not in sys.path:
        sys.path.insert(0, _p)

import numpy as np
import parameters as prm

DUSK_HOUR = 13          # late crepuscular, immediately before scotophase
SCOTOPHASE = range(14, 24)


def _male_shape():
    w = np.zeros(24)
    w[DUSK_HOUR] = 1.0                 # "almost half the males ... in one 30-min interval"
    for h in SCOTOPHASE:
        w[h] = 1.0 / 3.0               # "a drop to about a third of that value"
    return w                           # photophase stays 0


def _female_shape():
    w = np.zeros(24)
    w[DUSK_HOUR] = 1.0                 # "late-dusk peak"
    for h in (14, 15, 16):
        w[h] = 0.7                     # "slight decline for the first few hours"
    for h in (17, 18, 19, 20, 21, 22):
        w[h] = 1.0                     # "renewed sugar feeding at peak levels"
    w[23] = 0.2                        # "abrupt decline before ... dawn"
    return w


def hourly_rates(meals_per_day_male=None, meals_per_day_female=None):
    """
    Returns (male, female) arrays of length 24 giving the probability per hour
    that a mosquito seeks a sugar meal, normalised so each sums to the measured
    daily total.
    """
    m = prm.SUGAR_MEALS_MALE.value if meals_per_day_male is None else meals_per_day_male
    f = prm.SUGAR_MEALS_FEMALE.value if meals_per_day_female is None else meals_per_day_female
    ms, fs = _male_shape(), _female_shape()
    return ms / ms.sum() * m, fs / fs.sum() * f


def self_test():
    m, f = hourly_rates()
    assert abs(m.sum() - prm.SUGAR_MEALS_MALE.value) < 1e-9
    assert abs(f.sum() - prm.SUGAR_MEALS_FEMALE.value) < 1e-9
    assert m[:13].sum() == 0 and f[:13].sum() == 0, "activity during photophase"
    assert m[DUSK_HOUR] == m.max(), "male peak must be at dusk"
    # males must out-feed females at every active hour
    assert np.all(m[13:] >= f[13:]), "males feed more often than females [Gary2006]"
    return True


if __name__ == "__main__":
    self_test()
    m, f = hourly_rates()
    print("hourly P(seek sugar meal), from [Gary2006]")
    print(f"{'hour':>5}{'male':>9}{'female':>9}   phase")
    for h in range(24):
        ph = "photophase" if h < 13 else ("DUSK" if h == 13 else "scotophase")
        bar = "#" * int(m[h] * 40)
        print(f"{h:>5}{m[h]:>9.4f}{f[h]:>9.4f}   {ph:<11}{bar}")
    print(f"\ndaily totals: male {m.sum():.2f}/day, female {f.sum():.2f}/day")
    print("  [Gary2006]: male 2.02 +/- 0.11, female ~1 meal every 4 days")
