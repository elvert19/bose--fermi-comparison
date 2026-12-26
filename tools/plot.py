#!/usr/bin/env python3
import sys, os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

src = sys.argv[1] if len(sys.argv) > 1 else "out"
dst = sys.argv[2] if len(sys.argv) > 2 else os.path.join(src, "plots")
os.makedirs(dst, exist_ok=True)

FD, BE, MB, INK, SUB = "#257de0", "#f47230", "#666666", "#191919", "#666666"
AQUA = "#00b894"
plt.rcParams.update({"figure.facecolor": "white", "axes.facecolor": "white", "axes.edgecolor": "#cccccc",
                     "axes.labelcolor": INK, "text.color": INK, "xtick.color": SUB, "ytick.color": SUB,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
                     "grid.color": "#eeeeee", "grid.linewidth": 0.8, "font.size": 10, "lines.linewidth": 2})
rd = lambda n: pd.read_csv(os.path.join(src, n))
def shades(base, n):  # light -> dark single-hue ramp
    c = np.array(matplotlib.colors.to_rgb(base))
    return [tuple(a * c + (1 - a) * 0.75) for a in np.linspace(0.3, 1.0, n)]   # light tint -> full hue
def save(fig, name):
    fig.tight_layout(); p = os.path.join(dst, name); fig.savefig(p, dpi=140); plt.close(fig); print("wrote", p)

d, fd, be = rd("occupation_vs_x.csv"), rd("fd_temperature.csv"), rd("be_temperature.csv")
fig, ax = plt.subplots(1, 3, figsize=(14, 4.2))
ax[0].plot(d.x, d.FD, color=FD, label="Fermi-Dirac"); ax[0].plot(d.x, d.BE, color=BE, label="Bose-Einstein")
ax[0].plot(d.x, d.MB, color=MB, ls="--", label="Maxwell-Boltzmann")
ax[0].set_yscale("log"); ax[0].set_ylim(1e-3, 30); ax[0].set_xlim(-4, 8)
ax[0].set(xlabel=r"$(E-\mu)/k_BT$", ylabel="mean occupation per state", title="Occupation of one state"); ax[0].legend(frameon=False)
cols = [c for c in fd.columns[1:] if c != "t0"]
for c, col in zip(cols, shades(FD, len(cols))): ax[1].plot(fd.e_over_EF, fd[c], color=col, label=f"kT/E_F = {c[1:]}")
ax[1].plot(fd.e_over_EF, fd.t0, color=INK, lw=1, ls=":", label="T = 0")
ax[1].set(xlabel=r"$E/E_F$", ylabel="f(E)", title="Fermions at fixed density"); ax[1].legend(frameon=False, fontsize=8)
cols = list(be.columns[1:])
for c, col in zip(cols, shades(BE, len(cols))): ax[2].plot(be.e_over_eps0, be[c], color=col, label=f"kT/ε0 = {c[1:]}")
ax[2].set_yscale("log"); ax[2].set_ylim(1e-2, 1e3)
ax[2].set(xlabel=r"$E/\varepsilon_0$", ylabel="f(E)", title="Bosons at fixed density (T_c = 0.436)"); ax[2].legend(frameon=False, fontsize=8)
save(fig, "1_occupation_temperature.png")

m, c = rd("chemical_potential.csv"), rd("classical_limit.csv")
fig, ax = plt.subplots(1, 4, figsize=(17, 4.2))
ax[0].plot(m.t, m.mu_FD, color=FD, label="FD"); ax[0].plot(m.t, m.mu_BE, color=BE, label="BE")
mm = m[m.t > 0.8]; ax[0].plot(mm.t, mm.mu_MB, color=MB, ls="--", label="classical (valid t > 1)")
ax[0].axhline(0, color="#999", lw=0.8); ax[0].set_ylim(-4, 1.2); ax[0].set_xlim(0, 3)
ax[0].set(xlabel=r"$k_BT/\varepsilon_0$", ylabel=r"$\mu/\varepsilon_0$", title="Chemical potential"); ax[0].legend(frameon=False)
ax[1].plot(m.t, m.Cv_FD, color=FD, label="FD  (∝ T at low T)"); ax[1].plot(m.t, m.Cv_BE, color=BE, label="BE  (peak at T_c)")
ax[1].axhline(1.5, color=MB, ls="--", label="classical 3/2"); ax[1].set_xlim(0, 3)
ax[1].set(xlabel=r"$k_BT/\varepsilon_0$", ylabel=r"$C_V/Nk_B$", title="Heat capacity"); ax[1].legend(frameon=False)
ax[2].plot(m.t, m.cond_frac, color=BE, label="numerical"); ax[2].plot(m.t, m.cond_frac_analytic, color=INK, ls=":", label=r"$1-(T/T_c)^{3/2}$")
ax[2].set_xlim(0, 1); ax[2].set(xlabel=r"$k_BT/\varepsilon_0$", ylabel=r"$N_0/N$", title="BEC: condensate fraction"); ax[2].legend(frameon=False)
ax[3].plot(c.t, c.PV_over_NkT_FD, color=FD, label="FD"); ax[3].plot(c.t, c.PV_over_NkT_BE, color=BE, label="BE")
ax[3].axhline(1, color=MB, ls="--"); ax[3].set_xscale("log"); ax[3].set(xlabel=r"$k_BT/\varepsilon_0$", ylabel=r"$PV/Nk_BT$", title="Approach to the classical limit")
ax[3].legend(frameon=False); save(fig, "2_thermodynamics.png")

o, s = rd("mc_occupation.csv"), rd("mc_scan.csv")
fig, ax = plt.subplots(1, 3, figsize=(14, 4.2))
for k, col, nm in (("FD", FD, "fermions"), ("BE", BE, "bosons"), ("MB", MB, "distinguishable")):
    ax[0].scatter(o.E, o["MC_" + k], s=9, color=col, label=nm + " (MC)"); ax[0].plot(o.E, o["GC_" + k], color=col, lw=1.2)
ax[0].set_yscale("log"); ax[0].set_ylim(1e-3, 60); ax[0].set_xlim(0, 200)
ax[0].set(xlabel="level energy [E1]", ylabel="mean occupation per state", title="Monte Carlo (dots) vs grand-canonical (lines)"); ax[0].legend(frameon=False, fontsize=8)
ax[1].plot(s["T"], s.n0_BE_exact, color=INK, lw=1.2, label="bosons, exact canonical"); ax[1].scatter(s["T"], s.n0_BE_MC, s=14, color=BE, label="bosons, Monte Carlo")
ax[1].plot(s["T"], s.n0_BE_GC, color=BE, ls="--", lw=1.2, label="bosons, grand-canonical")
ax[1].scatter(s["T"], s.n0_FD_MC, s=14, color=FD, label="fermions, Monte Carlo"); ax[1].scatter(s["T"], s.n0_MB_MC, s=14, color=MB, label="distinguishable, MC")
ax[1].set_xscale("log"); ax[1].set(xlabel="T [E1/k]", ylabel="ground-state occupation", title="Finite-size BEC (N = 100)"); ax[1].legend(frameon=False, fontsize=8)
ax[2].plot(s["T"], s.U_FD_MC, color=FD, label="FD"); ax[2].plot(s["T"], s.U_BE_MC, color=BE, label="BE"); ax[2].plot(s["T"], s.U_MB_MC, color=MB, ls="--", label="MB")
ax[2].set_xscale("log"); ax[2].set(xlabel="T [E1/k]", ylabel="energy per particle [E1]", title="Pauli pressure vs bunching"); ax[2].legend(frameon=False)
save(fig, "3_monte_carlo.png")

si, dp, dos = rd("semi_intrinsic.csv"), rd("semi_doped_si.csv"), rd("semi_dos_occupation.csv")
fig, ax = plt.subplots(1, 3, figsize=(14, 4.2))
for mat, col in (("Si", FD), ("Ge", BE), ("GaAs", AQUA)):
    q = si[si.material == mat]; ax[0].plot(1000 / q.T_K, q.ni_cm3, color=col, label=mat)
    ax[0].plot(1000 / q.T_K, q.ni_boltzmann_cm3, color=col, ls=":", lw=1)
ax[0].set_yscale("log"); ax[0].set(xlabel="1000 / T  [1/K]", ylabel=r"$n_i$ [cm$^{-3}$]", title="Intrinsic carriers (dotted: Boltzmann)"); ax[0].legend(frameon=False)
for case, col in zip(dp.case.unique(), (FD, BE, AQUA, "#6a4ce2", MB)):
    q = dp[dp.case == case]; ax[1].plot(1000 / q.T_K, np.maximum(q.n_cm3, q.p_cm3), color=col, label=case)
ax[1].set_yscale("log"); ax[1].set_ylim(1e8, 1e22)
ax[1].set(xlabel="1000 / T  [1/K]", ylabel=r"majority carriers [cm$^{-3}$]", title="Doped Si: freeze-out, extrinsic, intrinsic"); ax[1].legend(frameon=False, fontsize=7, loc="lower left")
for case, col in zip(dos.case.unique(), (MB, FD, BE)):
    q = dos[dos.case == case]; ax[2].plot(q.E_eV, q.electrons_cm3_per_eV, color=col, label=case + " (electrons)"); ax[2].plot(q.E_eV, q.holes_cm3_per_eV, color=col, ls="--", lw=1)
ax[2].set_yscale("log"); ax[2].set_ylim(1e10, 1e22)
ax[2].set(xlabel="E [eV]  (valence edge 0, conduction edge ≈ 1.12)", ylabel=r"g(E) f(E) [cm$^{-3}$ eV$^{-1}$]", title="Si 300 K: where the carriers sit (dashed: holes)"); ax[2].legend(frameon=False, fontsize=8)
save(fig, "4_semiconductors.png")

bb, bs = rd("pn_band_bending.csv"), rd("pn_bias_sweep.csv")
fig, ax = plt.subplots(1, 3, figsize=(14, 4.2))
x = bb.x_cm * 1e4
ax[0].plot(x, bb.Ec_minus_Ef_eV, color=FD, label="$E_c - E_F$"); ax[0].plot(x, bb.Ev_minus_Ef_eV, color=BE, label="$E_v - E_F$")
ax[0].axhline(0, color=MB, ls="--", lw=1); ax[0].set(xlabel="x [µm]", ylabel="energy relative to $E_F$ [eV]", title="Band bending (Poisson-Fermi-Dirac)"); ax[0].legend(frameon=False)
ax[1].plot(x, bb.p_cm3, color=BE, label="holes p(x)"); ax[1].plot(x, bb.n_cm3, color=FD, label="electrons n(x)")
ax[1].set_yscale("log"); ax[1].set_ylim(1e2, 1e18); ax[1].set(xlabel="x [µm]", ylabel=r"carriers [cm$^{-3}$]", title="Carrier densities across the junction"); ax[1].legend(frameon=False)
ax[2].plot(bs.Va_V, bs.invCj2_cm4F2, color=FD)
m, b0 = np.polyfit(bs.Va_V, bs.invCj2_cm4F2, 1); vbi = -b0 / m
ax[2].plot([bs.Va_V.iloc[-1], vbi], [bs.invCj2_cm4F2.iloc[-1], 0], color=FD, ls=":"); ax[2].axhline(0, color="#999", lw=0.8)
ax[2].annotate(f"$V_{{bi}}$ = {vbi:.3f} V", (vbi, 0), xytext=(vbi - 2.2, 1.2e15), arrowprops=dict(arrowstyle="->", color=SUB), color=INK)
ax[2].set_xlim(-5, 1.0); ax[2].set_ylim(-3e14, None)
ax[2].set(xlabel="$V_a$ [V]", ylabel=r"$1/C_j^2$ [cm$^4$ F$^{-2}$]", title="Mott-Schottky: slope gives $N_{eff}$, intercept $V_{bi}$")
save(fig, "5_pn_junction.png")

dv = rd("pn_diode_iv.csv")
rev = dv[dv.Va_V < -1e-9]
fwd = dv[dv.n_eff.notna()].copy()
for col in ("n_eff", "n_eff_tau_div10", "n_eff_with_Rs"): fwd.loc[fwd[col] <= 0, col] = np.nan   # undefined below ~3 kT
fig, ax = plt.subplots(1, 3, figsize=(14, 4.2))
ax[0].plot(rev.Va_V, -rev.J_SRH_Acm2, color=BE, label="|J_SRH| generation"); ax[0].plot(rev.Va_V, -rev.J_diff_Acm2, color=FD, label="|J_diff| saturation")
ax[0].plot(rev.Va_V, -rev.J_SRH_reverse_analytic_Acm2, color=INK, ls=":", lw=1.2, label=r"textbook $qn_iW/2\tau$ (too large)")
ax[0].set_yscale("log"); ax[0].set(xlabel="$V_a$ [V]", ylabel=r"|J| [A/cm$^2$]", title="Reverse bias"); ax[0].legend(frameon=False, fontsize=8)
ax[1].plot(fwd.Va_V, fwd.J_diff_Acm2, color=FD, label="diffusion (Shockley)"); ax[1].plot(fwd.Va_V, fwd.J_SRH_Acm2, color=BE, label="depletion SRH")
ax[1].plot(fwd.Va_V, fwd.J_tot_Acm2, color=INK, lw=1.2, label="total"); ax[1].set_yscale("log")
ax[1].set(xlabel="$V_a$ [V]", ylabel=r"J [A/cm$^2$]", title="Forward bias: two slopes"); ax[1].legend(frameon=False, fontsize=8)
ax[2].plot(fwd.Va_V, fwd.n_eff, color=FD, label=r"$\tau$ = 1 µs"); ax[2].plot(fwd.Va_V, fwd.n_eff_tau_div10, color=BE, label=r"$\tau$ = 0.1 µs")
ax[2].plot(fwd.Va_V, fwd.n_eff_with_Rs, color=AQUA, lw=1.4, ls="--", label=r"$\tau$ = 1 µs, $R_s$ = 200 Ω"); ax[2].set_ylim(0.9, 3.2)
ax[2].set(xlabel="$V_a$ [V]", ylabel="ideality factor $n_{eff}$", title="Local ideality factor"); ax[2].legend(frameon=False, fontsize=8)
save(fig, "6_diode_iv.png")
