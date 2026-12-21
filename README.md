# Multi-Scale Modeling of Immobilized Biocatalysts

MATLAB models that follow an immobilized enzyme from one porous bead up to a 30-day
packed-bed campaign. The five phases answer five questions:

1. How far does substrate get into a bead?
2. How does bead size set the effectiveness factor?
3. What does that do to reactor conversion?
4. How does conversion drift as the enzyme deactivates?
5. Which bead size and flow schedule keep the product on specification?

<p align="center">
  <img src="figures/fig0_overview.png" width="560"
       alt="Three panels: substrate profiles inside a 0.25 mm and a 1 mm bead; conversion along the packed bed for both beads; outlet conversion over 30 days at constant flow and with the flow adjusted">
</p>

## Results at a glance

These use the illustrative parameters in [`project_params.m`](project_params.m).

- **Inside a bead.** In a bead of radius 1.0 mm, substrate stays above 1% of its
  surface value only in the outer 0.30 mm. The bead's internal effectiveness factor is
  0.36 (Thiele modulus 6.7).
- **Bead size.** To use at least 95% of the enzyme's activity (η<sub>int</sub> ≥ 0.95),
  a bead's radius must be at most 0.196 mm, so its diameter is at most 0.393 mm. The
  companion app [Pellet Size Designer][psd], an independent solver, gives the same bead.
- **Reactor.** At 240 mL/min, beads of radius 0.25 mm convert 99.5% of the substrate.
  Beads of radius 1.0 mm convert 72.7%.
- **Effectiveness falls along the bed.** For the 0.25 mm bead it drops from 0.91 at the
  inlet to 0.47 at the outlet. As substrate runs out, Michaelis–Menten kinetics move
  towards first order, which is more strongly limited by diffusion.
- **Deactivation.** The enzyme's half-life is 12 days. At constant flow, conversion
  falls below the 90% specification after 13.3 days.
- **Flow schedule.** Lowering the flow from 415 to 95 mL/min over 30 days holds 92%
  conversion. That gives 17.8 mol of product. At constant flow, the reactor makes 8.9 mol
  before it goes off specification. The pressure drop stays below 0.05 bar.

## The five phases

| Phase | Question | Method | File | Figure |
|---|---|---|---|---|
| 1 | How does substrate penetrate one bead? | Diffusion with Michaelis–Menten reaction and liquid-film resistance, `bvp4c` | [`phase1_pellet_profile.m`](phase1_pellet_profile.m) | [Fig. 1](figures/fig1_pellet_profile.png) |
| 2 | How does bead size set the effectiveness factor? | Warm-started `bvp4c` sweep; first-order and large-modulus limits | [`phase2_thiele_sweep.m`](phase2_thiele_sweep.m) | [Fig. 2](figures/fig2_thiele_sweep.png) |
| 3 | What conversion does the packed bed reach? | Effectiveness table from the bead model, plug-flow balance with `ode15s` | [`phase3_packed_bed.m`](phase3_packed_bed.m) | [Fig. 3](figures/fig3_packed_bed.png) |
| 4 | How does conversion drift as the enzyme deactivates? | First-order deactivation, one quasi-steady solve per day | [`phase4_deactivation.m`](phase4_deactivation.m) | [Fig. 4](figures/fig4_deactivation.png) |
| 5 | Which bead and flow schedule keep conversion on target? | Ergun pressure drop; daily flow from `fzero` | [`phase5_design_and_flow_control.m`](phase5_design_and_flow_control.m) | [Fig. 5](figures/fig5_design_and_flow_control.png) |

## How to run

You need MATLAB R2016b or newer. No toolboxes are required.

```matlab
run_all            % runs all five phases (a few minutes)
```

This saves Figures 0 to 5 in `figures/` and writes the key numbers to
`results/key_results.csv`. Each phase also runs on its own, for example `phase3_packed_bed`.
To change a parameter, edit `project_params.m`. Every phase reads its values from there.

To check the solvers, run:

```matlab
cd validation
run_validation     % seven checks against exact results, PASS/FAIL
```

## Model

**Bead (Phases 1 and 2).** This is steady diffusion with Michaelis–Menten reaction in a
spherical bead, with a liquid film at its surface:

$$D_\mathrm{eff}\left(\frac{d^2S}{dr^2}+\frac{2}{r}\frac{dS}{dr}\right)=\frac{V_\mathrm{max}\,S}{K_m+S},\qquad
\left.\frac{dS}{dr}\right|_{r=0}=0,\qquad
D_\mathrm{eff}\left.\frac{dS}{dr}\right|_{r=R_p}=k_c\,(S_b-S_s)$$

The internal and overall effectiveness factors compare the bead's actual rate with the
rate if all of it saw the surface concentration $S_s$ or the bulk concentration $S_b$:

$$\eta_\mathrm{int}=\frac{\int_0^{R_p}4\pi r^2\,\frac{V_\mathrm{max}S}{K_m+S}\,dr}{\tfrac43\pi R_p^3\,\frac{V_\mathrm{max}S_s}{K_m+S_s}},\qquad
\eta_\mathrm{ovr}=\eta_\mathrm{int}\,\frac{S_s/(K_m+S_s)}{S_b/(K_m+S_b)}$$

The Thiele modulus is $\phi=(R_p/3)\sqrt{V_\mathrm{max}/(D_\mathrm{eff}K_m)}$. For large
moduli, $\eta_\mathrm{int}\to 1/\phi_\mathrm{gen}$, where the generalised modulus for
Michaelis–Menten kinetics at $\beta=S_s/K_m$ is
$\phi_\mathrm{gen}=\phi\,\dfrac{\beta/(1+\beta)}{\sqrt{2(\beta-\ln(1+\beta))}}$.

**Packed bed (Phase 3).** This is isothermal plug flow, with $u=Q/A$ the superficial velocity:

$$u\,\frac{dS}{dz}=-(1-\varepsilon)\,\eta_\mathrm{ovr}(S)\,\frac{V_\mathrm{max}\,S}{K_m+S},\qquad S(0)=S_\mathrm{in}$$

Here $\eta_\mathrm{ovr}(S)$ is interpolated from a table built by the bead model
(25 concentrations, shape-preserving cubic interpolation).

**Deactivation (Phase 4).** First-order decay, $V_\mathrm{max}(t)=V_{\mathrm{max},0}\,e^{-k_d t}$
with $k_d=\ln 2/t_{1/2}$. Deactivation takes days and the liquid passes in minutes, so
each day is solved as a steady state.

**Bead size and flow schedule (Phase 5).** The pressure drop comes from the Ergun
equation:

$$\frac{\Delta P}{L}=150\,\frac{(1-\varepsilon)^2}{\varepsilon^3}\,\frac{\mu u}{d_p^2}+1.75\,\frac{1-\varepsilon}{\varepsilon^3}\,\frac{\rho u^2}{d_p}$$

Each day, `fzero` finds the flow that gives exactly 92% outlet conversion. That is
the largest flow that meets the target. The target is set 2 points above the 90%
specification as a margin.

## Parameters

| Symbol | Value | Meaning |
|---|---|---|
| $D_\mathrm{eff}$ | 2.5 × 10⁻¹⁰ m² s⁻¹ | effective diffusivity of substrate in the bead |
| $V_{\mathrm{max},0}$ | 0.05 mol m⁻³ s⁻¹ | initial maximum rate per bead volume |
| $K_m$ | 0.5 mol m⁻³ | Michaelis constant |
| $k_c$ | 1.2 × 10⁻⁴ m s⁻¹ | liquid-film mass-transfer coefficient |
| $L$, $D$ | 0.5 m, 0.05 m | bed length and column diameter |
| $\varepsilon$ | 0.40 | bed void fraction |
| $Q$ | 4.0 × 10⁻⁶ m³ s⁻¹ (240 mL/min) | nominal feed flow |
| $S_\mathrm{in}$ | 2.0 mol m⁻³ | inlet substrate concentration |
| $\rho$, $\mu$ | 996 kg m⁻³, 8.0 × 10⁻⁴ Pa s | buffer at 30 °C |
| $t_{1/2}$ | 12 days | enzyme half-life (assumed) |
| $R_p$ | 0.25 mm (selected), 1.0 mm (comparison) | bead radii |

These values are typical in size, but they are not fitted to a particular enzyme.

## Validation

`validation/run_validation.m` checks the solvers against results known independently:

| Check | Largest error | Limit |
|---|---|---|
| First-order limit ($S \ll K_m$): η against the exact formula for a sphere with a film | 2.8 × 10⁻⁵ | 10⁻⁴ |
| Zero-order limit ($S \gg K_m$): surface and centre concentration against the exact profile | 4.4 × 10⁻⁷ | 10⁻⁵ |
| Mass balance in 25 beads: rate summed over the bead against flux through its surface | 8.1 × 10⁻⁶ | 10⁻³ |
| Ideal plug flow (η = 1): outlet concentration against the integrated rate law | 6.0 × 10⁻⁵ | 10⁻³ |
| Effectiveness table: interpolation error halfway between grid points | 4.0 × 10⁻⁵ | 10⁻³ |
| Flow schedule: conversion at the flow found by `fzero` | 2.8 × 10⁻⁹ % | 10⁻⁶ % |
| Design bead against Pellet Size Designer (a different solver) | 1.4 × 10⁻⁵ | 10⁻⁴ |

`validation/independent_check.py` re-implements the model in Python with SciPy. It
uses different numerical choices: dimensionless variables, `solve_bvp`, the rate from
the surface flux, a 60-point table and LSODA. It then compares 17 key numbers with
`results/key_results.csv`. The largest relative difference is 6 × 10⁻⁵.

```bash
python validation/independent_check.py      # needs numpy and scipy
```

## Assumptions and limits

- The beads are spherical, with enzyme spread evenly through them.
- The system is isothermal. Diffusivity, $K_m$ and $k_c$ stay constant. In reality, $k_c$
  rises with flow and with smaller beads.
- The bed is in plug flow, with no axial dispersion or channelling.
- The enzyme deactivates uniformly at first order. There is no substrate or product
  inhibition.
- The pressure drop is computed for rigid beads. Soft gel beads can compress.
- The model has not yet been fitted to or compared with experimental data. That is the
  next step.

## Repository layout

```
run_all.m                            runs everything, saves figures and results
project_params.m                     every parameter in one place
phase1_pellet_profile.m ... phase5_design_and_flow_control.m
src/        shared functions: bead solver, effectiveness table, packed bed,
            Ergun, Thiele moduli, design radius, plotting helpers
validation/ run_validation.m (MATLAB), independent_check.py (Python)
figures/    Figures 0 to 5 (PNG)
results/    key_results.csv
```

## Related

[Pellet Size Designer][psd] is an app that finds the largest bead meeting an
effectiveness target for any enzyme–substrate pair, using the same bead model.

[psd]: https://github.com/KarthikB0706/Bioprocess-catalyst-pellet-size-designer

## License

MIT. See [LICENSE](LICENSE).
