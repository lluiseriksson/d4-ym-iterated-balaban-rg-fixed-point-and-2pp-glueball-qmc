# 4D $D_4$ Yang–Mills: Multi-Step ($b=4$) Balaban RG Effective Action & Fluctuation Gap, All-Scale $b=2^n$ Dominance, Acoustic/Optical One-Loop Tadpole Law, Exact $O_h$ Planar $2^{++}$ Glueball Algebra & $L=8$ $\mathrm{SU}(3)$ QMC

**Sovereign Record ID:** `ARR-2026-2VBGTMYR9T8PPBB5` (`arr:record:5b5c354f-613a-45ac-b594-8c6133ee7060`)  
**Author:** Lluis Eriksson (Eriksson Frontier Science Lab · `AIRR.SCIENCE`)

## Core Verified Results
1. **Exact $Q_{\alpha,0}(0)$ Optical Projector (`thm01`, `cert_01`):** $Q_{\alpha,0}(0) = P_{\mathrm{ac}} + \left(1 - \frac{3\alpha}{4}\right) P_{\mathrm{opt}}$, annihilating all $8$ optical modes in one step at $\alpha_{\mathrm{opt}}^* = 4/3$ and contracting them geometrically as $(1 - 3\alpha/4)^n \to 0$ across $\alpha \in (0, 8/3)$.
2. **Exact $256$-Coset ($b=4$) Balaban RG Effective Action (`thm02`–`thm03`, `cert_02`–`cert_03`):** Exact $\QQ(i)$ Cayley--Hamilton rational pseudoinverses yield
   $$c_{4,k}^{(b=4),D_4}(\alpha) = -\frac{129129\alpha^4 - 695352\alpha^3 + 1560054\alpha^2 - 1862136\alpha + 778648}{1225728},$$
   with unique convex $b=4$ $O(a^2)$-perfect weight $\alpha_{\mathrm{perf}}^{(b=4)*} \in (0.7650, 0.7651)$ ($\approx 0.76503150$), achieving empirical $O(\|k\|^4)$ scaling slope $3.996$ across 24 4D directions and **$35{,}885\times$ smaller polarization splitting** than $\ZZ^4$ at $\|k\| = 0.04$.
3. **Universal $\ZZ^4$ Polarization-Splitting Growth vs.\ $D_4$ Exact Isotropy (`thm04`, `cert_04`):** $\Delta_{\mathrm{pol}}^{(b=2^n),\ZZ^4}(\alpha) = \frac{1}{24}(1 - 4^{-n}) \to \frac{1}{24}$ ($1/32$ at $b=2$, $5/128$ at $b=4$, independent of $\alpha$), whereas $\Delta_{\mathrm{pol}}^{(b=2^n),D_4}(\alpha) \equiv 0$ for all $n \ge 1$.
4. **All-Scale ($b=2^n$) Face-Center Dominance & $b=4$ Fluctuation Gap (`thm05`, `cert_05`, `cert_09`):** $\widehat{\lambda}_{\mathrm{ac}}^{D_4}(\pi/b) = 9 - 3\sqrt{5 + 4\cos(\pi/b)} > 2 - 2\cos(\pi/b) \iff 4(1 - \cos\frac{\pi}{b})^2 > 0$ for all $n \ge 1$ ($49>45$ at $b=2$, $36>32$ at $b=4$); $256$-site $b=4$ Balaban $p=0$ block-mode gap beats $\ZZ^4$ at $\alpha = 0$ ($+19.4\%$ eq-$a$ / $+68.9\%$ eq-$V_{\mathrm{site}}$), at $\alpha = 4/3$ ($2.41\times$ / $3.41\times$ $p=0$; global $\mathrm{BZ}_{4\Lambda}$ ceiling-limited to $\le 1.035\times$ / $1.464\times$), and peaks at $\alpha = 1.65$ ($13.84\times$ / $19.58\times$ $p=0$; global $\le 4.42\times$ / $6.25\times$).
5. **Continuum-Matched All-$\mathrm{SU}(N)$ One-Loop Tadpole Law & $\Hsq$ Obstruction (`thm06`, `cert_06`):** $c_1^{D_4,K_3} = \frac{11}{32} = \frac{3}{32}\text{ (acoustic)} + \frac{1}{4}\text{ (optical)}$ vs.\ $c_1^{\ZZ^4} = \frac{1}{4}$ ($\kappa = N/g_0^2 = \frac{1}{2}\beta_{\mathrm{cont}}$, $\beta_{\mathrm{QMC}} = \frac{1}{6}\beta_{\mathrm{cont}}$): acoustic-only is $8/3\approx 2.667\times$ smaller than $\ZZ^4$, while the $8$ optical modes add $+1/4$, raising total $D_4/\ZZ^4$ to $11/8 = 1.375\times$ (and $\delta u_0$ to $11/6 \approx 1.833\times$), plus explicit $\Hsq(0) = 0$ zero-optical-gap obstruction.
6. **Exact $48$-Element $O_h$ Planar $2^{++}$ Glueball Algebra (`thm07`–`thm08`, `cert_07`–`cert_08`):** $\mathbf{4}_{\mathrm{tri}} = A_1^+ \oplus T_2^+$, $\mathbf{8}_{\mathrm{tri}} = A_1^+ \oplus T_2^+ \oplus A_2^- \oplus T_1^-$, $\mathbf{3}_{\mathrm{sq}} = A_1^+ \oplus E^+$, $\mathbf{12}_{\mathrm{rh60}} = A_1^+ \oplus E^+ \oplus T_1^+ \oplus 2\,T_2^+$, with exact quadrupole decoupling and all-6-basis-matrix Schur zero $E^+/T_2^+$ cross-channel mixing.
7. **Non-Perturbative $L=8$ $\mathrm{SU}(3)$ QMC (`8/8` ensembles, `12,255 s` on OVH Limburgo):** Confirms asymptotic convergence to the exact continuum-matched $D_4$ 1-loop tadpole law ($\langle P_{K_3}\rangle = 0.90482(3)$ vs. $0.90833$ at $\beta_{\mathrm{cont}} = 30.0$, $\beta_{\mathrm{QMC}} = 5.00$), verifies statistically vanishing signed $\Delta t=0$ $T_2^+/E^+$ cross-correlators ($[-0.0060(76), +0.0050(78)]$, all $<0.8\sigma$ from $0$), and extracts single-step $t=0\to 1$ GEVP effective masses ($N_{\mathrm{cfg}}=50$) showing $2^{++}$ rotational consistency on scale-matched $w_{K_3}^*=2/3$ ensembles: $m_{2^{++}}(T_2^+)/m_{2^{++}}(E^+) = 0.932(74)$ at $\beta_{\mathrm{QMC}}=1.25$ and $1.034(75)$ ($0.46\sigma$ from $1$) at $\beta_{\mathrm{QMC}}=1.30$.

## Verification Suite
- `src/verify_zero_float.py`: AST-audited zero-float SymPy exact rational verification (`10/10 PASS`).
- `lean/D4IteratedBalabanRGAndTensorGlueball.lean`: Standalone zero-import Lean `4.36.0` proof (`655` lines, `10` theorem modules, `0` `sorry`, `0` `native_decide`, `-DwarningAsError=true`, SHA-256 `d8d795a3fdc98a8f3ea4cbba4540603d92859062003e892b4981c006d78b4812`).
- `src/verify_auxiliary_numerical.py`: Independent float64 cross-check (`PASS`).
- `src/verify_cycle14_tensor_glueball_qmc.py`: Wrap-free $L=8$ $\mathrm{SU}(3)$ QMC ($0^{++} A_1^+$, $2^{++} T_2^+$, $2^{++} E^+$, Schur zero-mixing, 1-loop tadpole $u_0$).
- `tests/test_verify.py`: Pytest regression suite (`pytest -v`).

## License
MIT License — see `LICENSE`.
