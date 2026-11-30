# Physical models and applicability

## Interpret the status

| Term | What it establishes |
|---|---|
| Numerical convergence | The numerical procedure reached a solution under its equations and tolerances. |
| Solver feasibility | The solver accepted the operating point under its implemented balance and admissibility checks. An infeasible point has a reason in **Assumptions** and unavailable diagnostics. |
| Physical model applicability | The assumptions, input regime, and local values fall within the supported domain of the model or fit. A feasible point can still be outside that domain. |
| Cross-application numerical verification | HI-FNS and HOT-JASS produced matching inputs and outputs on the tested cases with the same physics library. |
| Independent experimental validation | Predictions are compared with measurements and their uncertainties for particular discharges and regimes. A machine preset supplies representative inputs. Stage 7A established software agreement and diagnostics behavior. |

The reduced power balance and prescribed geometry are suited to trend and sensitivity studies. Interpret confinement scalings within their experimental regimes. The NSTX scalings describe spherical tokamak data, and IPB98(y,2) describes conventional-aspect-ratio ELMy H-mode data. Rotation and neutral penetration are reduced estimates. Consult **Assumptions** before interpreting results quantitatively. [Shared physics manual](https://github.com/EDlougach/hotjass/blob/v0.9.0/User_Manual.md) · [Verification report](../benchmarks/results/release-candidate.md)

## Current, capture, and losses

- **Current** decomposes prescribed Iₚ = I_NB + I_BS + I_ind using an assumed total current profile and q₀. There is no self-consistent current evolution or equilibrium reconstruction. The plotted bootstrap samples use a coarser radial grid than the edge-clustered integration used for the reported scalar current. Integrating the plot samples can give a different value.
- Aggregate prompt orbit loss uses the beam-axis approximation. Consistent spatial ST birth profiles may weight survival ray by ray. The aggregate loss and spatial weighting therefore describe different approximations.
- **Manual** shine-through overrides traced capture. Under traced stopping, the solver uses component-resolved capture and aperture weights. The attenuation preview is a full-energy beam-axis diagnostic. Use the solver beamline totals for finite, multi-energy beams.
- Confined birth power is after shine-through, prompt orbit loss, and CX, and upstream of delayed orbit loss. Its radial integral corresponds to that birth power. The balance is P_useful = P_e + P_i + P_delayed. The slowing-down preview is a pre-delayed-loss estimate.

## Fusion fit limits and unavailable data

The hotjass v0.9.0 D–D thermal reactivity fit has a documented **0.2–100 keV** local ion-temperature range. **Assumptions** flags on-axis ion temperature above the upper limit even when the extrapolated fusion output is finite. A high-temperature extrapolation can produce the shared library's runtime warning and unavailable fusion quantities. Those quantities display as **N/A** in the GUI, appear as gaps in scans, and export as JSON `null`. Stage 7A exercised finite extrapolation near 431.9 keV and unavailable fusion near 1077.2 keV. [Fit-limit verification](../benchmarks/results/release-candidate.md)
