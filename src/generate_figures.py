#!/usr/bin/env python3
"""
Cycle #14 (ARR-2026-2VBGTMYR9T8PPBB5) Publication-Quality Figure Generator.
Generates vector PDFs (paper/figures/) and 150-DPI PNG previews (artifacts/fig_previews/)
for visual inspection:
  - Fig 1: Multi-Step b=4 (256-Site) Balaban Fluctuation Gap & All-Scale b=2^n Face-Center Dominance (D_4 vs Z^4)
  - Fig 2: Exact b=2 vs b=4 RG Coefficient c_4(alpha) & 24-Direction 4D Isotropy / 35,885x Polarization-Splitting Suppression
  - Fig 3: Non-Perturbative 4D SU(3) L=8 D_4 1-Loop Tadpole Suppression (u_0 and 1 - P_{K_3} vs Z^4) [when QMC exists]
  - Fig 4: 4D SU(3) L=8 Multi-Channel Glueball Variational GEVP (0++ A1+, 2++ T2+, 2++ E+, Schur Zero-Mixing) [when QMC exists]
"""
import json
import math
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
FIG_DIR = ROOT / "paper" / "figures"
PREV_DIR = ROOT / "artifacts" / "fig_previews"
FIG_DIR.mkdir(parents=True, exist_ok=True)
PREV_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10,
    "axes.titlesize": 10.5,
    "axes.labelsize": 10,
    "legend.fontsize": 8.2,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "figure.dpi": 150,
})


def save_fig(fig, stem):
    pdf_path = FIG_DIR / f"{stem}.pdf"
    png_path = PREV_DIR / f"{stem}.png"
    fig.savefig(pdf_path, bbox_inches="tight")
    fig.savefig(png_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {pdf_path.name} + preview PNG", flush=True)


def make_fig1(aux):
    fg = aux["b4_fluctuation_gap"]
    curve = fg["curve"]
    alphas = np.array([r["alpha"] for r in curve])
    d4_a = np.array([r["d4_b4_hat_eq_a"] for r in curve])
    d4_v = np.array([r["d4_b4_hat_eq_V"] for r in curve])
    z4 = np.array([r["z4_b4_hat"] for r in curve])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.35))

    # Panel A: b=4 (256-site) fluctuation gap at p=0 + BZ_{4 Lambda} face-center ceilings
    ax1.plot(alphas, d4_v, color="#0B5394", lw=2.2, label=r"$D_4$ $p=0$ ($b=4$, equal-$V_{\mathrm{site}}$)")
    ax1.plot(alphas, d4_a, color="#2B78E4", lw=2.0, ls="--", label=r"$D_4$ $p=0$ ($b=4$, equal-$a$)")
    ax1.plot(alphas, z4, color="#CC0000", lw=2.0, label=r"$\mathbb{Z}^4$ Wilson $p=0$ ($b=4$)")
    ax1.axhline(fg["d4_b4_face_ceiling_eq_V"], color="#0B5394", ls=":", lw=1.2, alpha=0.8)
    ax1.axhline(fg["d4_b4_face_ceiling_eq_a"], color="#2B78E4", ls=":", lw=1.1, alpha=0.8)
    ax1.axhline(fg["z4_b4_face_ceiling"], color="#CC0000", ls=":", lw=1.2, alpha=0.8)
    ax1.axvline(4.0 / 3.0, color="#38761D", ls="-.", lw=1.3, label=r"$\alpha_{\mathrm{opt}}^* = 4/3$ (0 optical)")
    ax1.scatter([0.0, 4.0 / 3.0, 1.65], [fg["alpha0"]["d4_b4_hat_eq_V"], fg["alpha_opt_43"]["d4_b4_hat_eq_V"], fg["peak_d4"]["d4_b4_hat_eq_V"]],
                color="#0B5394", s=34, zorder=5)
    ax1.annotate(
        r"Peak $p=0$: $2.683$ (eq-$V$) / $1.897$ (eq-$a$)" + "\n" + r"($19.6\times$ / $13.8\times$ vs. $\mathbb{Z}^4$; ceiling-limited)",
        xy=(1.65, fg["peak_d4"]["d4_b4_hat_eq_V"]),
        xytext=(0.06, 2.52),
        fontsize=7.4,
        bbox=dict(boxstyle="round,pad=0.22", fc="#EEF4FB", ec="#0B5394", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#0B5394", lw=1.0),
    )
    ax1.text(0.03, fg["d4_b4_face_ceiling_eq_V"] + 0.05, r"$D_4$ ceiling (eq-$V$): $0.857$", fontsize=7.3, color="#0B5394")
    ax1.text(0.03, fg["d4_b4_face_ceiling_eq_a"] + 0.04, r"$D_4$ (eq-$a$): $0.606$", fontsize=7.1, color="#2B78E4")
    ax1.text(1.38, fg["z4_b4_face_ceiling"] - 0.14, r"$\mathbb{Z}^4$ ceiling: $0.586$", fontsize=7.3, color="#CC0000")
    ax1.set_xlabel(r"Detour blocking weight $\alpha$")
    ax1.set_ylabel(r"Continuum-normalized $b=4$ gap $\widehat{\lambda}_{\mathrm{fluct}}^{(b=4)}(0;\alpha)$")
    ax1.set_title(r"(a) Two-Step ($b=4$) $p=0$ Gap & $\mathrm{BZ}_{4\Lambda}$ Ceilings")
    ax1.set_xlim(-0.04, 2.04)
    ax1.set_ylim(-0.05, 3.05)
    ax1.legend(loc="center left", bbox_to_anchor=(0.01, 0.56), fontsize=7.6, frameon=True, framealpha=0.92)

    # Panel B: All-scale b=2^n face-center spectral dominance (exact 4(1-cos t)^2 > 0)
    fc = aux["all_scale_face_centers"]
    bs = np.array([r["b"] for r in fc])
    r_a = np.array([r["ratio_eq_a"] for r in fc])
    r_v = np.array([r["ratio_eq_V"] for r in fc])
    x = np.arange(len(bs))
    w = 0.34
    bars_a = ax2.bar(x - w / 2, (r_a - 1.0) * 100.0, width=w, color="#2B78E4", label=r"Equal-$a$ gain $(\%)$")
    bars_v = ax2.bar(x + w / 2, (r_v - 1.0) * 100.0, width=w, color="#0B5394", label=r"Equal-$V_{\mathrm{site}}$ gain $(\%)$")
    ax2.axhline((math.sqrt(2.0) - 1.0) * 100.0, color="#0B5394", ls="--", lw=1.2,
                label=r"Continuum equal-$V$ asymptote $(\sqrt{2}-1)=41.4\%$")
    for rect, val in zip(bars_a, (r_a - 1.0) * 100.0):
        ax2.text(rect.get_x() + rect.get_width() / 2 - 0.04, val + 1.4, f"+{val:.1f}%", ha="center", va="bottom", fontsize=7.1, color="#1C4587")
    for rect, val in zip(bars_v, (r_v - 1.0) * 100.0):
        ax2.text(rect.get_x() + rect.get_width() / 2 + 0.04, val + 1.4, f"+{val:.1f}%", ha="center", va="bottom", fontsize=7.1, color="#0B5394")
    ax2.set_xticks(x)
    ax2.set_xticklabels([f"$b={b}$" for b in bs])
    ax2.set_ylabel(r"Face-center spectral advantage over $\mathbb{Z}^4$ $(\%)$")
    ax2.set_title(r"(b) All-Scale ($b=2^n$) Face-Center Dominance: $4(1-\cos\frac{\pi}{b})^2>0$")
    ax2.set_ylim(0, 75)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92)

    fig.tight_layout()
    save_fig(fig, "fig1_b4_balaban_gap_and_all_scale_dominance")


def make_fig2(aux):
    iso = aux["b4_isotropy_and_scaling"]
    curve = iso["c4_curve"]
    alphas = np.array([r["alpha"] for r in curve])
    c4_b2_d4 = np.array([r["c4_b2_d4"] for r in curve])
    c4_b4_d4 = np.array([r["c4_b4_d4"] for r in curve])
    c4_b4_z4 = np.array([r["c4_b4_z4_ax"] for r in curve])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.35))

    # Panel A: Exact c4(alpha) for b=2 and b=4 (D_4 isotropic vs Z^4 axial)
    ax1.plot(alphas, c4_b4_d4, color="#0B5394", lw=2.3, label=r"$D_4$ $c_{4,k}^{(b=4)}(\alpha)$ (isotropic, $\Delta_{\mathrm{pol}}\equiv 0$)")
    ax1.plot(alphas, c4_b2_d4, color="#2B78E4", lw=1.9, ls="--", label=r"$D_4$ $c_{4,k}^{(b=2)}(\alpha)$ (Cycle #13)")
    ax1.plot(alphas, c4_b4_z4, color="#CC0000", lw=1.7, ls=":", label=r"$\mathbb{Z}^4$ $c_{4,\mathrm{ax}}^{(b=4)}(\alpha)$ ($\Delta_{\mathrm{pol}}\equiv \frac{5}{128}$)")
    ax1.axhline(0.0, color="#444444", lw=1.0)
    a_b2 = (27.0 - math.sqrt(285.0)) / 12.0
    a_b4 = 0.7650315024858295
    ax1.scatter([a_b4, a_b2], [0.0, 0.0], color=["#0B5394", "#2B78E4"], s=44, zorder=6)
    ax1.annotate(
        r"$\alpha_{\mathrm{perf}}^{(b=4)*} \approx 0.7650$",
        xy=(a_b4, 0.0), xytext=(0.24, 0.14),
        fontsize=8.3, color="#0B5394",
        bbox=dict(boxstyle="round,pad=0.22", fc="#EEF4FB", ec="#0B5394", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#0B5394", lw=1.0),
    )
    ax1.annotate(
        r"$\alpha_{\mathrm{perf}}^{(b=2)*} \approx 0.8432$",
        xy=(a_b2, 0.0), xytext=(0.98, -0.20),
        fontsize=8.3, color="#2B78E4",
        bbox=dict(boxstyle="round,pad=0.22", fc="#F3F7FD", ec="#2B78E4", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#2B78E4", lw=1.0),
    )
    ax1.set_xlabel(r"Detour blocking weight $\alpha$")
    ax1.set_ylabel(r"Coarse $O(\|k\|^2)$ dispersion coefficient $c_{4,k}^{(b)}(\alpha)$")
    ax1.set_title(r"(a) Exact $b=2 \to b=4$ $O(a^2)$-Perfect RG Flow")
    ax1.set_xlim(-0.04, 1.62)
    ax1.set_ylim(-0.85, 0.30)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.92)

    # Panel B: Log-log 24-direction 4D scaling at b=4 (D_4 O(k^4) vs Z^4 (5/128) k^2 splitting)
    sc = iso["scaling_24dir_alpha_perf_b4"]
    ks = np.array([r["k"] for r in sc])
    d4_disp = np.array([r["d4_max_disp_dev"] for r in sc])
    d4_pol = np.array([r["d4_max_pol_split"] for r in sc])
    z4_pol_b4 = (5.0 / 128.0) * (ks ** 2)
    z4_pol_b2 = (1.0 / 32.0) * (ks ** 2)

    ax2.loglog(ks, z4_pol_b4, "s-", color="#CC0000", lw=2.0, ms=5.5, label=r"$\mathbb{Z}^4$ $b=4$ pol. split: $\frac{5}{128}\|k\|^2$ (all $\alpha$)")
    ax2.loglog(ks, z4_pol_b2, "^:", color="#E06666", lw=1.5, ms=5.0, label=r"$\mathbb{Z}^4$ $b=2$ pol. split: $\frac{1}{32}\|k\|^2$ (all $\alpha$)")
    ax2.loglog(ks, d4_disp, "o-", color="#0B5394", lw=2.1, ms=5.5,
               label=rf"$D_4$ $b=4$ max disp. dev. (slope ${iso['empirical_disp_order']:.2f}$)")
    ax2.loglog(ks, d4_pol, "d--", color="#38761D", lw=2.0, ms=5.5,
               label=rf"$D_4$ $b=4$ max pol. split (slope ${iso['empirical_pol_split_order']:.2f}$)")
    ax2.annotate(
        r"$35{,}885\times$ smaller" + "\n" + r"pol. split at $\|k\|=0.04$",
        xy=(0.04, d4_pol[-1]), xytext=(0.042, 4.5e-6),
        fontsize=8.1, color="#38761D",
        bbox=dict(boxstyle="round,pad=0.25", fc="#EEF7EA", ec="#38761D", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#38761D", lw=1.0),
    )
    ax2.set_xlabel(r"Coarse momentum magnitude $\|k\|$")
    ax2.set_ylabel(r"Relative dispersion / polarization splitting")
    ax2.set_title(r"(b) 24-Direction 4D $b=4$ Effective Action at $\alpha_{\mathrm{perf}}^{(b=4)*}$")
    ax2.set_xlim(0.032, 0.39)
    ax2.set_ylim(5e-10, 2e-2)
    ax2.legend(loc="lower right", frameon=True, framealpha=0.92)

    fig.tight_layout()
    save_fig(fig, "fig2_b4_perfect_rg_c4_and_isotropy")


def make_fig3_and_fig4_if_qmc(qmc):
    chains = qmc["chains"]
    # Fig 3: Non-perturbative 1-loop tadpole law at MATCHED continuum coupling beta_cont = 6/g_0^2 (= 6 * beta_QMC)!
    pure_tags = [t for t in ["pureK3_b1p20", "pureK3_b1p24", "pureK3_b1p80", "pureK3_b3p00", "pureK3_b5p00"] if t in chains]
    if pure_tags:
        betas_cont = np.array([6.0 * chains[t]["beta"] for t in pure_tags])
        one_minus_p = np.array([1.0 - chains[t]["pk3"]["mean"] for t in pure_tags])
        one_minus_p_err = np.array([chains[t]["pk3"]["err"] for t in pure_tags])
        u0_vals = np.array([chains[t]["u0_tadpole"]["mean"] for t in pure_tags])
        u0_errs = np.array([chains[t]["u0_tadpole"]["err"] for t in pure_tags])

        b_grid = np.linspace(5.5, 31.5, 250)
        d4_1l = 11.0 / (4.0 * b_grid)       # c_1^{D_4, K_3} = 11/32 => (4/3)*(11/32)*6/beta_cont = 11/(4*beta_cont)
        d4_ac_1l = 3.0 / (4.0 * b_grid)     # acoustic-only part: c_1^{ac} = 3/32 (8/3x smaller than Z^4!)
        z4_1l = 2.0 / b_grid                # c_1^{Z^4} = 1/4 => (4/3)*(1/4)*6/beta_cont = 2/beta_cont
        u0_d4_1l = np.maximum(0.0, 1.0 - d4_1l) ** (1.0 / 3.0)
        u0_z4_1l = np.maximum(0.0, 1.0 - z4_1l) ** 0.25

        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.35))
        ax1.errorbar(betas_cont, one_minus_p, yerr=one_minus_p_err, fmt="o", color="#0B5394", ms=6, capsize=3, zorder=5,
                     label=r"$D_4$ $L=8$ $\mathrm{SU}(3)$ QMC $\langle 1 - P_{K_3}\rangle$")
        ax1.plot(b_grid, d4_1l, "-", color="#2B78E4", lw=2.1, label=r"$D_4$ total 1-loop: $\frac{11}{4\beta_{\mathrm{cont}}}$ ($c_1=\frac{11}{32}$, $1.375\times\mathbb{Z}^4$)")
        ax1.plot(b_grid, z4_1l, "--", color="#CC0000", lw=1.9, label=r"$\mathbb{Z}^4$ total 1-loop: $\frac{2}{\beta_{\mathrm{cont}}}$ ($c_1=\frac{1}{4}$)")
        ax1.plot(b_grid, d4_ac_1l, ":", color="#38761D", lw=1.9, label=r"$D_4$ acoustic-only: $\frac{3}{4\beta_{\mathrm{cont}}}$ ($c_1^{\mathrm{ac}}=\frac{3}{32}$, $\frac{3}{8}\times\mathbb{Z}^4$)")
        ax1.set_xlabel(r"Matched continuum bare coupling $\beta_{\mathrm{cont}} = 6/g_0^2 = 6\beta_{\mathrm{QMC}}$")
        ax1.set_ylabel(r"Plaquette deficit $\langle 1 - P \rangle$")
        ax1.set_title(r"(a) Plaquette Tadpole: Acoustic ($\frac{3}{32}$) + Optical ($\frac{1}{4}$) = $\frac{11}{32}$")
        ax1.set_xlim(5.2, 31.8)
        ax1.set_ylim(0.0, 0.56)
        ax1.legend(loc="upper right", fontsize=7.8, frameon=True, framealpha=0.92)

        ax2.errorbar(betas_cont, u0_vals, yerr=u0_errs, fmt="s", color="#0B5394", ms=6, capsize=3, zorder=5,
                     label=r"$D_4$ QMC link tadpole $u_0 = \langle P_{K_3}\rangle^{1/3}$")
        ax2.plot(b_grid, u0_d4_1l, "-", color="#2B78E4", lw=2.1, label=r"$D_4$ 1-loop $(1 - \frac{11}{4\beta_{\mathrm{cont}}})^{1/3}$")
        ax2.plot(b_grid, u0_z4_1l, "--", color="#CC0000", lw=1.9,
                 label=r"$\mathbb{Z}^4$ 1-loop $(1 - \frac{2}{\beta_{\mathrm{cont}}})^{1/4}$ ($\delta u_0$ $11/6\times$ larger on $D_4$)")
        ax2.set_xlabel(r"Matched continuum bare coupling $\beta_{\mathrm{cont}} = 6/g_0^2 = 6\beta_{\mathrm{QMC}}$")
        ax2.set_ylabel(r"Mean-field link factor $u_0$")
        ax2.set_title(r"(b) Single-Link Tadpole Factor $u_0$ at Matched $g_0^2$")
        ax2.set_xlim(5.2, 31.8)
        ax2.set_ylim(0.75, 1.005)
        ax2.legend(loc="lower right", fontsize=7.9, frameon=True, framealpha=0.92)

        fig.tight_layout()
        save_fig(fig, "fig3_d4_one_loop_tadpole_suppression_qmc")

    # Fig 4: Multi-channel glueball GEVP (0++ A1+, 2++ T2+, 2++ E+) & E+/T2+ degeneracy
    gb_tags = [t for t in ["pureK3_b1p20", "pureK3_b1p24", "magic_b1p20", "magic_b1p25", "magic_b1p30"] if t in chains and chains[t]["glueballs"]]
    if gb_tags:
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.4))
        # Panel A: Principal correlators on representative magic_b1p25 (or first available)
        rep = "magic_b1p25" if "magic_b1p25" in gb_tags else gb_tags[0]
        gb = chains[rep]["glueballs"]
        for ch, col, mk, lbl in [
            ("0pp_A1p", "#0B5394", "o", r"$0^{++}$ ($A_1^+$)"),
            ("2pp_T2p", "#38761D", "s", r"$2^{++}$ ($T_2^+$, 3-link $\Delta$ + $60^\circ$)"),
            ("2pp_Ep",  "#CC0000", "^", r"$2^{++}$ ($E^+$, 4-link sq. + $60^\circ$)"),
        ]:
            pts = [p for p in gb[ch]["lambda_t"] if p["mean"] > 0.0]
            dts = np.array([p["dt"] for p in pts])
            ys = np.array([p["mean"] for p in pts])
            ye = np.array([p["err"] if np.isfinite(p["err"]) else 0.0 for p in pts])
            # True upper error bar (ys + ye); lower error bar stops cleanly at axis floor 1.1e-4 only if ys - ye <= 0
            yerr_lo = np.where(ys - ye > 1.1e-4, ye, np.maximum(0.0, ys - 1.1e-4))
            ax1.errorbar(dts, ys, yerr=[yerr_lo, ye], fmt=f"{mk}-", color=col, lw=1.9, ms=5.5, capsize=3, label=lbl)
        ax1.text(0.05, 2.2e-4, r"Noise-dominated points with" + "\n" + r"$\lambda_0 \leq 0$ ($2^{++}$ at $\Delta t \geq 3$) omitted",
                 fontsize=7.6, color="#555555", bbox=dict(boxstyle="round,pad=0.22", fc="#F7F7F7", ec="#CCCCCC"))
        ax1.set_yscale("log")
        ax1.set_xlabel(r"Euclidean time separation $\Delta t / a_t$")
        ax1.set_ylabel(r"Normalized GEVP principal correlator $\lambda_0(\Delta t)$")
        ax1.set_title(rf"(a) $L=8$ $\mathrm{{SU}}(3)$ Principal Correlators ({rep.replace('_', ' ')})")
        ax1.set_xlim(-0.15, 4.15)
        ax1.set_ylim(1e-4, 1.8)
        ax1.legend(loc="upper right", frameon=True, framealpha=0.92)

        # Panel B: Effective masses a_t m(0->1) across the 5 confining ensembles
        x = np.arange(len(gb_tags))
        w = 0.25
        for offset, ch, col, lbl in [
            (-w, "0pp_A1p", "#0B5394", r"$a_t m_{0^{++}}(A_1^+)$"),
            (0.0, "2pp_T2p", "#38761D", r"$a_t m_{2^{++}}(T_2^+)$"),
            (+w, "2pp_Ep",  "#CC0000", r"$a_t m_{2^{++}}(E^+)$"),
        ]:
            ms = [chains[t]["glueballs"][ch]["meff_cosh"]["t0_t1"]["mean"] for t in gb_tags]
            es = [chains[t]["glueballs"][ch]["meff_cosh"]["t0_t1"]["err"] for t in gb_tags]
            ax2.errorbar(x + offset, ms, yerr=es, fmt="o", color=col, ms=6, capsize=3, lw=1.6, label=lbl)
        ax2.set_xticks(x)
        ax2.set_xticklabels([t.replace("pureK3_", "K3\n").replace("magic_", "Magic\n").replace("p", ".") for t in gb_tags], fontsize=8.2)
        ax2.set_ylabel(r"Effective mass $a_t m_{\mathrm{eff}}(t=0 \to 1)$")
        ax2.set_title(r"(b) $0^{++}$ vs. $2^{++}$ ($T_2^+$ & $E^+$) Spectrum Across Ensembles")
        ax2.legend(loc="best", frameon=True, framealpha=0.92)

        fig.tight_layout()
        save_fig(fig, "fig4_d4_0pp_2pp_glueball_gevp")


def main():
    aux = json.loads((ROOT / "artifacts" / "auxiliary_numerical_summary.json").read_text(encoding="utf-8"))
    make_fig1(aux)
    make_fig2(aux)
    qmc_path = ROOT / "artifacts" / "cycle14_qmc_results.json"
    if qmc_path.exists():
        qmc = json.loads(qmc_path.read_text(encoding="utf-8"))
        make_fig3_and_fig4_if_qmc(qmc)
    else:
        print("QMC JSON not yet present; Figs 1-2 generated, Figs 3-4 deferred until QMC completes.", flush=True)


if __name__ == "__main__":
    main()
