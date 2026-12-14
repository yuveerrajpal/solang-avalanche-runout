import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from models import ROOT, load_profile, smooth, slope_angles, find_release, alpha_beta, voellmy_block

FIG_DIR = ROOT / "figures"
RESULTS_DIR = ROOT / "results"
FIG_DIR.mkdir(exist_ok=True)
RESULTS_DIR.mkdir(exist_ok=True)

MU_VALUES = np.round(np.arange(0.10, 0.451, 0.025), 3)
XI_VALUES = [200, 400, 600, 800, 1000, 1500, 2000, 3000, 4000]
H_VALUES = [1.0, 2.0]

EXAMPLES = [(0.30, 1000, "tab:green"), (0.20, 1000, "tab:orange"), (0.15, 2000, "tab:purple")]


# load data
x, z_raw = load_profile()
z = smooth(z_raw)  # removes single-pixel SRTM errors

start = find_release(x, z)
start_raw = find_release(x, z_raw)
print(f"Release zone starts at x = {x[start]:.0f} m, elevation {z[start]:.0f} m")

hollow = np.argmin(z_raw[35:45]) + 35  # landmarks picked by looking at the profile
spur = np.argmax(z_raw[40:60]) + 40
nala = np.argmin(z_raw)
bump = 34

print(f"Hollow at {x[hollow]:.0f} m, spur at {x[spur]:.0f} m, nala at {x[nala]:.0f} m")


# alpha-beta
ab = alpha_beta(x, z, start)
ab_raw = alpha_beta(x, z_raw, start_raw)

for name, r in [("smoothed", ab), ("raw", ab_raw)]:
    print(f"Alpha-beta ({name}): beta = {r['beta']:.1f}, alpha = {r['alpha']:.1f}, "
          f"runout = {r['runout']:.0f} m ({r['runout_short']:.0f} - {r['runout_long']:.0f} m)")


# Voellmy parameter sweep
profiles = {"smoothed": (z, start), "raw": (z_raw, start_raw)}
runout = {}

with open(RESULTS_DIR / "results.csv", "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["profile", "mu", "xi", "h", "runout_x_m", "runout_elev_m", "max_speed_m_s"])

    for name, (zz, s) in profiles.items():
        for h in H_VALUES:
            grid = np.zeros((len(MU_VALUES), len(XI_VALUES)))
            for i, mu in enumerate(MU_VALUES):
                for j, xi in enumerate(XI_VALUES):
                    x_stop, _, speeds = voellmy_block(x, zz, s, mu, xi, h)
                    grid[i, j] = x_stop
                    elev = np.interp(x_stop, x, zz)
                    writer.writerow([name, mu, xi, h, round(x_stop, 1), round(elev), round(speeds.max(), 1)])
            runout[(name, h)] = grid


# summary numbers
smooth_h1 = runout[("smoothed", 1.0)]
reached = smooth_h1[smooth_h1 > 1900]
print(f"Smoothed, h = 1 m: runout between {reached.min():.0f} and {reached.max():.0f} m")

for h in H_VALUES:
    furthest = runout[("smoothed", h)].max()
    print(f"  h = {h} m: furthest runout {furthest:.0f} m, gets past spur: {furthest > x[spur]}")

low_mu = smooth_h1[MU_VALUES <= 0.3]
change_with_mu = np.mean(low_mu.max(axis=0) - low_mu.min(axis=0))
change_with_xi = np.mean(low_mu.max(axis=1) - low_mu.min(axis=1))
print(f"  average change across mu: {change_with_mu:.0f} m, across xi: {change_with_xi:.0f} m")

raw_h1 = runout[("raw", 1.0)]
stuck = np.sum((raw_h1 > 1600) & (raw_h1 < 1700))
print(f"Raw DEM, h = 1 m: {stuck} of {raw_h1.size} runs stop at the 14 m bump")

for mu, xi, _ in EXAMPLES:
    for name, (zz, s) in profiles.items():
        x_stop, _, speeds = voellmy_block(x, zz, s, mu, xi)
        print(f"  {name}: mu = {mu}, xi = {xi} -> stops at {x_stop:.0f} m, max speed {speeds.max():.1f} m/s")


# Figure 1: the slope and where avalanches stop
fig, ax = plt.subplots(figsize=(10, 5))
ax.fill_between(x, z_raw, z_raw.min() - 150, color="#e9e4da")
ax.plot(x, z_raw, color="grey", lw=0.9, label="SRTM 30 m (raw)")
ax.plot(x, z, color="black", lw=1.5, label="Smoothed")

angles = slope_angles(x, z)
first = True
for i in range(start, hollow - 2):
    if angles[i] >= 28:
        ax.plot(x[i:i + 2], z[i:i + 2], color="tab:red", lw=4,
                label="Slope ≥ 28°" if first else None)
        first = False

line_x = np.array([x[start], ab["runout_long"]])
line_z = z[start] - np.tan(np.radians(ab["alpha"])) * (line_x - x[start])
ax.plot(line_x, line_z, "--", color="tab:blue", lw=1, label=f"α line ({ab['alpha']:.1f}°)")
ax.axvspan(ab["runout_short"], ab["runout_long"], color="tab:blue", alpha=0.1)
ax.axvline(ab["runout"], color="tab:blue", lw=1)

for mu, xi, colour in EXAMPLES:
    x_stop, _, _ = voellmy_block(x, z, start, mu, xi)
    ax.plot(x_stop, np.interp(x_stop, x, z), "o", color=colour, mec="black",
            label=f"Voellmy: μ = {mu}, ξ = {xi}")
x_stop, _, _ = voellmy_block(x, z_raw, start_raw, 0.20, 1000)
ax.plot(x_stop, np.interp(x_stop, x, z_raw), "x", color="tab:orange", ms=8, mew=2,
        label="μ = 0.2, ξ = 1000 on raw DEM")

for label, i, dx, dz in [("14 m bump", bump, 250, 250), ("hollow", hollow, -300, -200),
                         ("spur", spur, 100, 180), ("Solang Nala", nala, -200, -130)]:
    ax.annotate(label, (x[i], z_raw[i]), (x[i] + dx, z_raw[i] + dz), fontsize=8,
                arrowprops=dict(arrowstyle="-", color="grey"))

ax.set_xlabel("Horizontal distance from crest, heading west (m)")
ax.set_ylabel("Elevation (m)")
ax.set_title("Solang Nala east flank near Dhundi (32.355°N)")
ax.set_ylim(z_raw.min() - 150, z_raw.max() + 100)
ax.set_aspect("equal")
ax.legend(fontsize=7, loc="upper right")
fig.savefig(FIG_DIR / "fig1_profile_runout.png", dpi=180, bbox_inches="tight")
plt.close(fig)


# Figure 2: runout for every mu / xi combination
fig, axes = plt.subplots(1, 2, figsize=(11, 4.6), sharey=True)
cmap = plt.get_cmap("viridis").copy()
cmap.set_bad("lightgrey")

for ax, h in zip(axes, H_VALUES):
    grid = runout[("smoothed", h)]
    grid = np.ma.masked_where(grid < 1900, grid)
    im = ax.imshow(grid, origin="lower", aspect="auto", cmap=cmap, vmin=1950, vmax=2250)
    ax.set_xticks(range(len(XI_VALUES)))
    ax.set_xticklabels(XI_VALUES, fontsize=8)
    ax.set_yticks(range(0, len(MU_VALUES), 2))
    ax.set_yticklabels([f"{m:.2f}" for m in MU_VALUES[::2]])
    ax.set_xlabel("ξ (m/s²)")
    ax.set_title(f"h = {h:.0f} m")

axes[0].set_ylabel("μ")
fig.colorbar(im, ax=axes, label="Runout from crest (m)")
fig.suptitle("Voellmy-Salm runout, smoothed profile (grey = stops before the hollow)")
fig.savefig(FIG_DIR / "fig2_runout_heatmap.png", dpi=180, bbox_inches="tight")
plt.close(fig)


# Figure 3: runout vs xi, smoothed vs raw
fig, ax = plt.subplots(figsize=(8, 4.6))
for mu, colour in [(0.15, "tab:purple"), (0.20, "tab:orange"), (0.30, "tab:green")]:
    row = np.argmin(abs(MU_VALUES - mu))
    ax.plot(XI_VALUES, runout[("smoothed", 1.0)][row], "o-", color=colour, ms=3,
            label=f"μ = {mu}, smoothed")
    ax.plot(XI_VALUES, runout[("raw", 1.0)][row], "s--", color=colour, ms=3, alpha=0.7,
            label=f"μ = {mu}, raw")

ax.axhspan(ab["runout_short"], ab["runout_long"], color="tab:blue", alpha=0.1)
ax.axhline(ab["runout"], color="tab:blue", ls="--", lw=1, label="Alpha-beta")
ax.axhline(x[bump], color="grey", ls=":", lw=0.7)
ax.text(4000, x[bump] + 12, "14 m bump", ha="right", fontsize=8, color="grey")
ax.set_xscale("log")
ax.minorticks_off()
ax.set_xticks(XI_VALUES)
ax.set_xticklabels(XI_VALUES)
ax.set_xlabel("ξ (m/s²), h = 1 m")
ax.set_ylabel("Runout from crest (m)")
ax.set_title("Runout vs ξ: raw vs smoothed DEM")
ax.legend(fontsize=7.5, ncol=2, loc="upper left")
fig.tight_layout()
fig.savefig(FIG_DIR / "fig3_runout_vs_xi.png", dpi=180)
plt.close(fig)


# Figure 4: speed along the path
fig, ax = plt.subplots(figsize=(8, 4))
for mu, xi, colour in EXAMPLES:
    _, xs, speeds = voellmy_block(x, z, start, mu, xi)
    ax.plot(xs, speeds, color=colour, label=f"μ = {mu}, ξ = {xi}, h = 1 m")
_, xs, speeds = voellmy_block(x, z, start, 0.20, 1000, h=2.0)
ax.plot(xs, speeds, color="tab:orange", ls="--", label="μ = 0.2, ξ = 1000, h = 2 m")

ax.set_xlabel("Horizontal distance from crest (m)")
ax.set_ylabel("Speed (m/s)")
ax.set_title("Avalanche speed along the path")
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG_DIR / "fig4_velocity.png", dpi=180)
plt.close(fig)

for h in [0.5, 1.0, 2.0, 3.0]:
    x_stop, _, speeds = voellmy_block(x, z, start, 0.20, 1000, h)
    print(f"h = {h} m: stops at {x_stop:.0f} m, max speed {speeds.max():.1f} m/s")

print("Done. Figures in figures/, results in results/results.csv")