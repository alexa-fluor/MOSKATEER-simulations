"""Plain plots of the model outputs for the Modelling page.

    python3 tools/model/make_plots.py

Reads src/contents/modelling/data/*.json, writes src/assets/model/*.png. To put them on the wiki,
upload copies named model__<name>.png to static.igem.wiki (see CLAUDE.md, Images).
"""
import json, math, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from matplotlib.ticker import FuncFormatter
ScalarFormatter = lambda: FuncFormatter(lambda v, _: f"{v:g}")

D = "src/contents/modelling/data/"
OUT = "src/assets/model/"
os.makedirs(OUT, exist_ok=True)
J = lambda n: json.load(open(D + n + ".json"))
RT, V7, EX, TR, CALC, PAR = J("radius_table"), J("v7_data"), J("explainer_data"), J("tract_data"), J("calculator_data"), J("params")
P = {p["name"]: p["value"] for p in PAR}

# A little of the wiki's green, otherwise plain matplotlib.
plt.rcParams["axes.prop_cycle"] = plt.cycler(color=["#1d715f", "#d08a2c", "#0f4a3f", "#8b4a36"])
plt.rcParams["image.cmap"] = "BrBG"

def cap(t):
    return t[:1].upper() + t[1:]

def capitalise(fig):
    """First letter of every label, legend entry and word tick label in capitals."""
    fig.canvas.draw()
    for ax in fig.axes:
        ax.set_xlabel(cap(ax.get_xlabel())); ax.set_ylabel(cap(ax.get_ylabel())); ax.set_title(cap(ax.get_title()))
        leg = ax.get_legend()
        if leg:
            for t in leg.get_texts(): t.set_text(cap(t.get_text()))
            if leg.get_title().get_text(): leg.get_title().set_text(cap(leg.get_title().get_text()))
        for axis, getter in ((ax.xaxis, ax.get_xticklabels), (ax.yaxis, ax.get_yticklabels)):
            labs = [t.get_text() for t in getter()]
            if any(l[:1].islower() for l in labs):
                (ax.set_xticklabels if axis is ax.xaxis else ax.set_yticklabels)(
                    [cap(l) for l in labs], **({"rotation": 30, "ha": "right"} if axis is ax.xaxis and any(len(l) > 9 for l in labs) else {}))

def save(fig, name):
    fig.tight_layout()
    capitalise(fig)
    fig.savefig(OUT + name + ".png", dpi=150, bbox_inches="tight")
    plt.close(fig)

BLOCK = {1: "1 ha", 256: "2.6 km²", 1024: "10 km²", 16384: "164 km²"}
READ = {"port_equivalent": "single port", "feeder_array": "ring of ports", "silhouette": "whole canopy"}
radii = RT["radii_mm"]

# 1. station from above
fig, ax = plt.subplots(figsize=(6, 6))
for key, ls in [("silhouette", ":"), ("feeder_array", "--"), ("port_equivalent", "-")]:
    ax.add_patch(Circle((0, 0), radii[key], fill=False, ls=ls, lw=1.8, label=f"{READ[key]} ({radii[key]:g} mm)",
                        color={"silhouette": "tab:green", "feeder_array": "tab:orange", "port_equivalent": "tab:blue"}[key]))
for dx, dy in [(1, 0), (0, 1), (-1, 0), (0, -1)]:
    ax.add_patch(Circle((dx * 30, dy * 30), 13.75, fill=False, color="black", lw=1.5))
ax.set_xlim(-140, 140); ax.set_ylim(-140, 140); ax.set_aspect("equal"); ax.axis("off")
ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.12), ncol=1)
save(fig, "station-plan")

# 2. refill time, at three temperatures
area, res = P["STATION_OPEN_AREA"], P["STATION_RESERVOIR"]
def evap(rh, tc=25.0):
    T = tc + 273.15
    Ps = 610.94 * math.exp(17.625 * tc / (tc + 243.04))   # saturation vapour pressure of water, Pa (Magnus)
    k, M, R, aw = 0.0025, 18.015, 8314.46, 0.99
    return k * (M / (R * T)) * (aw * Ps - rh * Ps) * area * 86400 * 1000
rh = np.linspace(0.2, 0.9, 100)
fig, ax = plt.subplots(figsize=(6, 4))
for tc in (20, 25, 30):
    ax.plot(rh * 100, res / evap(rh, tc), label=f"{tc} °C")
ax.set_xlabel("relative humidity (%)"); ax.set_ylabel("days until reservoir is empty"); ax.legend(title="air temperature")
save(fig, "refill-time")

# 3. reach against catch ratio
cr = np.logspace(0, 2, 200)
fig, ax = plt.subplots(figsize=(6, 4))
for key in ["port_equivalent", "feeder_array", "silhouette"]:
    ax.plot(cr, radii[key] / 1000 * np.sqrt(cr), label=READ[key])
ax.axvline(P["CATCH_RATIO_FOOT_ODOUR"], color="gray", ls="--", label="worn-sock odour")
ax.set_xscale("log"); ax.set_yscale("log")
for a in (ax.xaxis, ax.yaxis): a.set_major_formatter(ScalarFormatter())
ax.set_xlabel("catch ratio"); ax.set_ylabel("effective attraction radius (m)"); ax.legend()
save(fig, "reach-vs-catch")

# 4. share reaching a station per day
fe = EX["feeding"]; xs = [int(k) for k in fe]
fig, ax = plt.subplots(figsize=(6, 4))
ax.plot(xs, [fe[str(x)]["male_pct_day"] for x in xs], "o-", label="males")
ax.plot(xs, [fe[str(x)]["female_pct_day"] for x in xs], "o-", label="females")
ax.set_xlabel("stations per hectare"); ax.set_ylabel("% reaching a station per day"); ax.legend()
save(fig, "sugar-feeding")

# 5. simulated adults over time
days = CALC["days"][6:]
fig, axes = plt.subplots(1, 3, figsize=(11, 3.6), sharey=True)
for ax, a in zip(axes, [1, 256, 1024]):
    for d in [0, 8, 24, 50]:
        ax.plot(days, CALC["traj"][str(a)][str(d)][6:], label=("no stations" if d == 0 else f"{d} per ha"))
    ax.set_title(BLOCK[a]); ax.set_xlabel("day")
axes[0].set_ylabel("adults per hectare"); axes[0].legend()
save(fig, "trajectories")

# 6. reduction against block size
areas = [1, 256, 1024, 16384]; si = RT["stations"]
fig, ax = plt.subplots(figsize=(6.5, 4.2))
for d in [1, 8, 24, 50]:
    ax.plot(areas, [RT["table"][str(a)]["feeder_array"][si.index(d)] for a in areas], "o-", label=f"{d} per ha")
ax.axhline(0, color="black", lw=0.8)
ax.set_xscale("log"); ax.set_xticks(areas); ax.set_xticklabels([BLOCK[a] for a in areas]); ax.minorticks_off()
ax.set_xlabel("treated block"); ax.set_ylabel("reduction in adults (%)"); ax.legend(title="stations")
save(fig, "block-size")

# 7. three readings of reach
fig, ax = plt.subplots(figsize=(6, 4))
for key in ["port_equivalent", "feeder_array", "silhouette"]:
    ax.plot(V7["stations"], [v * 100 for v in V7["radius"][key]], "o-", label=READ[key])
ax.set_xlabel("stations per hectare"); ax.set_ylabel("reduction in adults (%)"); ax.legend()
save(fig, "radius-readings")

# 8. the two mechanisms
c = V7["compare_v6_v7"]; x = np.arange(len(c)); w = 0.38
fig, ax = plt.subplots(figsize=(6.5, 4.2))
ax.bar(x - w / 2, [r["v6"] * 100 for r in c], w, label="feeding female sterilised (first assumption)")
ax.bar(x + w / 2, [r["v7"] * 100 for r in c], w, label="sterility passed to the next generation (corrected)")
ax.set_xticks(x); ax.set_xticklabels([r["traps"] for r in c])
ax.set_xlabel("stations per hectare"); ax.set_ylabel("reduction in adults (%)"); ax.legend(loc="upper left", fontsize=8)
save(fig, "mechanism-correction")

# 9. sterility sensitivity
sp = V7["sensitivity_p_sterile"]
fig, ax = plt.subplots(figsize=(6, 4))
ax.plot([s["p_sterile"] for s in sp], [s["reduction"] * 100 for s in sp], "o-")
ax.set_xlabel("probability a daughter is sterile"); ax.set_ylabel("reduction in adults (%)")
save(fig, "sterility-sensitivity")

# 10. every parameterisation
scen = ["pessimistic", "baseline", "optimistic"]; sl = ["low", "middle", "ceiling"]
rows = [(f, l) for f in EX["forms"] for l in EX["larval_points"]]; i24 = EX["stations"].index(24)
fig, axes = plt.subplots(1, 3, figsize=(11, 3.8), sharey=True)
for ax, a in zip(axes, [1, 1024, 16384]):
    M = np.array([[EX["res"][f"{f}|{l}|{a}"][s][i24] for s in scen] for f, l in rows])
    lim = 50
    im = ax.imshow(M, cmap="BrBG", vmin=-lim, vmax=lim, aspect="auto")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            ax.text(j, i, f"{M[i, j] + 0.0:.1f}".replace("-0.0", "0.0"), ha="center", va="center", fontsize=8, color=("white" if abs(M[i, j]) > 35 else "black"))
    ax.set_xticks(range(3)); ax.set_xticklabels(sl); ax.set_title(BLOCK[a]); ax.set_xlabel("sterility")
axes[0].set_yticks(range(len(rows))); axes[0].set_yticklabels([f"{'Beverton-Holt' if f == 'beverton_holt' else f.title()} form, {l} larvae per m²" for f, l in rows], fontsize=8)
fig.colorbar(im, ax=axes, label="reduction (%)", shrink=0.8)
capitalise(fig); fig.savefig(OUT + "robustness-grid.png", dpi=150, bbox_inches="tight"); plt.close(fig)

# 11. mosGILT and bacterial load
pr = TR["yang"]["developmental_profile"]; ts = TR["transstadial"]
fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 3.8))
a1.bar(range(6), list(pr.values())); a1.set_xticks(range(6))
a1.set_xticklabels(["Larva d2", "Larva d5", "Larva d8", "Larva d11", "Pupa M", "Pupa F"], rotation=30, ha="right")
a1.set_ylabel("mosGILT expression (relative)")
keys = ["larva_L2", "larva_L4", "pupa", "adult_male", "adult_female"]
a2.bar(range(5), [ts[k][0] for k in keys]); a2.set_yscale("log"); a2.set_xticks(range(5))
a2.set_xticklabels(["Larva L2", "Larva L4", "Pupa", "Adult M", "Adult F"], rotation=30, ha="right")
a2.set_ylabel("bacteria per mosquito (CFU)")
save(fig, "expression-load")

# 12. delivery budget: the factor at each step, and the running total
b = TR["budget"]
factors = [b[1][2], b[2][2], b[3][2], b[4][2], 1 / b[5][2], 1 / TR["budget_mrna"]]
steps = ["Vesicles made", "Right kind of vesicle", "RNA copies per vesicle", "Crosses the gut", "Spread over gonad cells", "Compared with target RNA"]
levels = [b[0][1]] + [x[1] for x in b[1:]] + [TR["budget_ratio"]]
fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.2), gridspec_kw={"width_ratios": [1, 1.1]})
logs = [math.log10(f) for f in factors]
a1.barh(range(len(steps)), logs, color=["#1d715f" if v > 0 else "#8b4a36" for v in logs])
a1.set_yticks(range(len(steps))); a1.set_yticklabels(steps); a1.invert_yaxis(); a1.axvline(0, color="black", lw=0.8)
a1.set_xlabel("powers of ten gained (right) or lost (left)")
a2.plot(range(len(levels)), levels, "o-")
a2.axhline(TR["budget_needed"], color="gray", ls="--", label="needed for 50% knockdown")
a2.set_yscale("log"); a2.set_xticks(range(len(levels)))
a2.set_xticklabels(["Start"] + steps, rotation=35, ha="right", fontsize=8)
a2.set_ylabel("running total"); a2.legend()
save(fig, "budget-waterfall")

# 13. what the knockdown is sensitive to
L = {"hill_n": "Hill exponent", "f_reach": "share reaching gonad", "omv_rate": "vesicle rate", "guide_half_life_h": "guide half-life",
     "cargo": "RNA copies per vesicle", "mrna": "target RNA copies", "f_cyto": "vesicles able to carry cargo", "n_cells": "gonad cells",
     "half_kd_ratio": "half-knockdown ratio", "n_bact": "bacteria per pupa", "kd50": "KD50", "larval_window_h": "larval window", "window_h": "pupal window"}
it = sorted(TR["sensitivity"].items(), key=lambda kv: abs(kv[1]))
fig, ax = plt.subplots(figsize=(7, 4.5))
ax.barh([L[k] for k, _ in it], [v for _, v in it])
ax.set_xlabel("rank correlation with knockdown")
save(fig, "sensitivity")

# 14. residence time and crossover block
mu = P["ADULT_MORTALITY"]
fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 4))
dl = np.linspace(25, 400, 100)
a1.plot(dl, (dl / (100 * mu)) ** 2); a1.set_yscale("log")
a1.set_xlabel("net distance moved per day (m)"); a1.set_ylabel("smallest useful block (ha)")
ar = np.logspace(0, math.log10(16384), 100)
for d in (50, 100, 200):
    a2.plot(ar, 100 * np.sqrt(ar) / d, label=f"{d} m per day")
a2.axhline(1 / mu, color="gray", ls="--", label="average adult lifespan")
a2.set_xscale("log"); a2.set_yscale("log")
for a in (a2.xaxis, a2.yaxis): a.set_major_formatter(ScalarFormatter())
a2.set_xlabel("treated block (ha)"); a2.set_ylabel("days a mosquito stays inside"); a2.legend()
save(fig, "residence-time")
print("wrote", len(os.listdir(OUT)), "images")
