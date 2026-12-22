"""Generate publication-grade figures for the 4-page LaTeX preprint."""

import json
import os
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

os.makedirs("paper", exist_ok=True)

with open("regime_data.json") as f:
    data = json.load(f)

mpl.rcParams.update({
    "font.family": "serif",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.0,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.linewidth": 0.8,
    "savefig.dpi": 300,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

# Colorblind-safe academic palette
C_MAIN = "#0B4F6C"
C_R0   = "#1E88E5"
C_R1   = "#C62828"
C_AVG  = "#757575"
C_OPT  = "#2E7D32"
C_WARN = "#D84315"
C_ZERO = "#222222"

# ---------------------------------------------------------------------------
# Figure 1: Stationary Drift Phase Diagram vs. Mixing Weight gamma
# ---------------------------------------------------------------------------
fig, (ax1, ax2) = plt.subplots(
    1, 2, figsize=(7.2, 3.05), gridspec_kw={"width_ratios": [1.55, 1.0]}
)

gs = np.array(data["gammas"])
mu6 = np.array(data["mu_6state"])
mu0 = np.array(data["mu_r0"])
mu1 = np.array(data["mu_r1"])
mua = np.array(data["mu_avg"])
gmin, gmax = data["roots"]
gopt = data["crit_opt"][0]
muopt = data["mu_opt"]

ax1.axhline(0, color=C_ZERO, linewidth=0.75, linestyle="-", alpha=0.8)
ax1.fill_between(
    gs, 0, mu6, where=(mu6 > 0), color=C_OPT, alpha=0.14,
    label=rf"Positive drift: $\gamma \in ({gmin:.3f},\,{gmax:.3f})$"
)
ax1.plot(gs, mu0, color=C_R0, linestyle="--", linewidth=1.35, label=r"Pure Regime 0 ($\epsilon_0 = 1/200$)")
ax1.plot(gs, mu1, color=C_R1, linestyle=":", linewidth=1.55, label=r"Pure Regime 1 ($\epsilon_1 = 1/50$)")
ax1.plot(gs, mu6, color=C_MAIN, linewidth=2.0, label=r"6-State Coupled ($q_{01}=1/10,\,q_{10}=1/5$)")

# Key markers
ax1.scatter([gmin, gmax], [0, 0], color=C_ZERO, s=22, zorder=5)
ax1.scatter([gopt], [muopt], color=C_OPT, s=30, marker="D", zorder=6)
ax1.scatter([0.5], [data["dC6"]], color=C_MAIN, s=32, marker="o", edgecolor="white", linewidth=0.6, zorder=6)

ax1.annotate(
    rf"$\gamma^*_{{\min}} \approx {gmin:.3f}$",
    xy=(gmin, 0), xytext=(gmin + 0.035, -0.0095),
    arrowprops=dict(arrowstyle="->", lw=0.7, color=C_ZERO),
    fontsize=7.6,
    bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.8),
)
ax1.annotate(
    rf"$\gamma^*_{{\max}} \approx {gmax:.3f}$",
    xy=(gmax, 0), xytext=(gmax + 0.035, 0.0075),
    arrowprops=dict(arrowstyle="->", lw=0.7, color=C_ZERO),
    fontsize=7.6,
)
ax1.annotate(
    rf"$\gamma_{{\mathrm{{opt}}}} \approx {gopt:.3f}$" + "\n" + rf"$\mu = +{muopt:.4f}$",
    xy=(gopt, muopt), xytext=(0.13, 0.0158),
    arrowprops=dict(arrowstyle="->", lw=0.7, color=C_OPT),
    fontsize=7.2, color=C_OPT,
    bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85),
)
ax1.annotate(
    r"$\gamma = \frac{1}{2}$ (Lean 4)",
    xy=(0.5, data["dC6"]), xytext=(0.545, -0.0068),
    arrowprops=dict(arrowstyle="->", lw=0.7, color=C_MAIN),
    fontsize=7.1, color=C_MAIN,
)

ax1.set_xlim(0, 1)
ax1.set_ylim(-0.044, 0.025)
ax1.set_xlabel(r"Mixing weight $\gamma$ (probability of Game A)")
ax1.set_ylabel(r"Stationary drift $\mu(\gamma)$")
ax1.set_title(r"(a) Asymptotic Drift vs. $\gamma$", pad=6)
ax1.grid(True, linestyle=":", linewidth=0.5, alpha=0.5)
ax1.legend(loc="lower left", frameon=True, framealpha=0.92, edgecolor="#CCCCCC", fontsize=6.9)

# Right panel: Nonlinear coupling gap (true 6-state minus averaged-bias proxy)
gap = (mu6 - mua) * 1e6  # in units of 10^-6
ax2.axhline(0, color=C_ZERO, linewidth=0.7, alpha=0.8)
ax2.plot(gs, gap, color=C_WARN, linewidth=1.7)
ax2.fill_between(gs, 0, gap, where=(gap >= 0), color=C_WARN, alpha=0.14)
ax2.fill_between(gs, 0, gap, where=(gap < 0), color=C_R0, alpha=0.14)
ax2.axvline(0.5, color=C_MAIN, linestyle="--", linewidth=0.9, alpha=0.75)
g_half = float(gap[gs == 0.5][0])
ax2.scatter([0.5], [g_half], color=C_MAIN, s=26, zorder=5)
ax2.annotate(
    rf"$+{g_half:.2f} \times 10^{{-6}}$",
    xy=(0.5, g_half), xytext=(0.53, g_half + 0.35),
    fontsize=7.2, color=C_MAIN,
)
ax2.set_xlim(0, 1)
ax2.set_xlabel(r"Mixing weight $\gamma$")
ax2.set_ylabel(r"$\mu_{6\mathrm{-state}}(\gamma) - \mu_{\bar{\epsilon}}(\gamma)$  ($\times 10^{-6}$)")
ax2.set_title(r"(b) Coupling Residual vs. $\bar{\epsilon}=1/100$", pad=6)
ax2.grid(True, linestyle=":", linewidth=0.5, alpha=0.5)

fig.tight_layout(pad=0.9, w_pad=1.5)
fig.savefig("paper/fig1_phase_diagram.png", bbox_inches="tight")
plt.close(fig)

# ---------------------------------------------------------------------------
# Figure 2: Finite-Horizon Cumulative Expected Capital Drift
# ---------------------------------------------------------------------------
fig, (ax1, ax2) = plt.subplots(
    1, 2, figsize=(7.2, 3.05), gridspec_kw={"width_ratios": [1.45, 1.0]}
)

N_max = data["N_max"]
ns = np.arange(1, N_max + 1)
c_by = {int(k): np.array(v) for k, v in data["cum_by_state"].items()}
cA3 = np.array(data["cum_A3"])
cB3 = np.array(data["cum_B3"])
N_star = data["N_star"]
N_star_00 = data["N_star_00"]

ax1.axhline(0, color=C_ZERO, linewidth=0.75, alpha=0.8)
ax1.plot(ns, cA3, color=C_R1, linestyle="--", linewidth=1.3, label=r"Game $A_6$ from $(0,1)$")
ax1.plot(ns, cB3, color=C_WARN, linestyle=":", linewidth=1.5, label=r"Game $B_6$ from $(0,1)$")
ax1.plot(ns, c_by[0], color=C_R0, linewidth=1.55, label=r"Game $C_6(\frac{1}{2})$ from $(0,0)$ ($N^*=42$)")
ax1.plot(ns, c_by[3], color=C_MAIN, linewidth=1.9, label=r"Game $C_6(\frac{1}{2})$ from worst-case $(0,1)$ ($N^*=58$)")

ax1.axvline(N_star, color=C_OPT, linestyle="--", linewidth=0.9, alpha=0.8)
ax1.scatter([N_star], [c_by[3][N_star - 1]], color=C_OPT, s=30, zorder=6)
ax1.scatter([N_star_00], [c_by[0][N_star_00 - 1]], color=C_R0, s=24, zorder=5)
ax1.annotate(
    rf"Break-even $N^* = {N_star}$",
    xy=(N_star, c_by[3][N_star - 1]), xytext=(N_star + 5, -0.45),
    arrowprops=dict(arrowstyle="->", lw=0.7, color=C_OPT),
    fontsize=7.6, color=C_OPT,
)

ax1.set_xlim(1, N_max)
ax1.set_ylim(-2.55, 0.55)
ax1.set_xlabel(r"Horizon $N$ (steps)")
ax1.set_ylabel(r"Cumulative expected drift $\mathbb{E}[C_N - C_0]$")
ax1.set_title(r"(a) Exact $N$-Step Trajectories ($\gamma = 1/2$)", pad=6)
ax1.grid(True, linestyle=":", linewidth=0.5, alpha=0.5)
ax1.legend(loc="lower left", frameon=True, framealpha=0.92, edgecolor="#CCCCCC", fontsize=6.9)

# Right panel: Zoom around early mod-3 oscillations & break-even crossing
z_mask = (ns >= 45) & (ns <= 70)
ax2.axhline(0, color=C_ZERO, linewidth=0.75, alpha=0.8)
ax2.axvline(N_star, color=C_OPT, linestyle="--", linewidth=0.85, alpha=0.75)
ax2.plot(ns[z_mask], c_by[3][z_mask], color=C_MAIN, linewidth=1.6, marker="o", markersize=2.6)
ax2.scatter([57], [c_by[3][56]], color=C_R1, s=30, zorder=6, label=r"$N=57:\,-0.00547 < 0$")
ax2.scatter([58], [c_by[3][57]], color=C_OPT, s=30, zorder=6, label=r"$N=58:\,+0.00055 > 0$")
ax2.fill_between(
    ns[z_mask], 0, c_by[3][z_mask], where=(c_by[3][z_mask] > 0), color=C_OPT, alpha=0.14
)
ax2.fill_between(
    ns[z_mask], 0, c_by[3][z_mask], where=(c_by[3][z_mask] < 0), color=C_R1, alpha=0.10
)
ax2.set_xlim(45, 70)
ax2.set_xlabel(r"Horizon $N$ (steps)")
ax2.set_ylabel(r"$\mathbb{E}[C_N - C_0 \mid (X_0,S_0)=(0,1)]$")
ax2.set_title(r"(b) Lean 4 Certified Crossing ($N^*=58$)", pad=6)
ax2.grid(True, linestyle=":", linewidth=0.5, alpha=0.5)
ax2.legend(loc="upper left", frameon=True, framealpha=0.92, edgecolor="#CCCCCC", fontsize=7.0)

fig.tight_layout(pad=0.9, w_pad=1.5)
fig.savefig("paper/fig2_finite_horizon.png", bbox_inches="tight")
plt.close(fig)

print("Generated paper/fig1_phase_diagram.png and paper/fig2_finite_horizon.png")
