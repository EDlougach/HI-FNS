# Physical models and applicability

HI-FNS v0.2.0 uses the reduced hotjass v0.9.0 model for sensitivity studies in prescribed geometry. It solves a stationary global balance. Profile-corrected mode adds prescribed radial shapes. Confinement scalings have regime limits, including spherical tokamak data for the NSTX fits and conventional-aspect-ratio ELMy H-mode data for IPB98(y,2). Rotation and neutral penetration are reduced estimates. [Shared physics manual](https://github.com/EDlougach/hotjass/blob/v0.9.0/User_Manual.md)

## Interpret the status

| Term | What it establishes |
|---|---|
| Numerical convergence | The numerical procedure reached a solution under its equations and tolerances. |
| Solver feasibility | The solver accepted the operating point under its implemented balance and admissibility checks. An infeasible point has a reason in **Assumptions** and may retain partial results. |
| Physical applicability | The assumptions and local plasma conditions fall within the supported domain of a model or fit. The Dashboard reports thermal fit applicability separately from numerical feasibility. |
| Cross-application verification | HI-FNS and HOT-JASS agree on the tested inputs and numerical outputs using the same physics library. |
| Independent experimental validation | Predictions are compared with measurements and their uncertainties for particular discharges and regimes. The software benchmark establishes no independent validation. |

The hotjass v0.9.0 D–D and D–T thermal reactivity fits cover **0.2–100 keV** local ion temperature. A feasible point can yield finite extrapolated fusion values or unavailable values. **Dashboard** and **Results** flag local temperature outside the fit range where the required thermal fuel is present and the temperature support is available. The library warning is retained. Unavailable values appear as **N/A**, gaps in scans, and JSON `null` with availability metadata in scientific exports. [Release acceptance](../benchmarks/results/release-acceptance-v0.2.0.md)

## Native quantities and integration

- **Current** decomposes prescribed Iₚ into NBI-driven, bootstrap and required inductive currents using an assumed total profile. Positive diagnostic current is along Iₚ, while positive input Iₚ and B₀ mean counter-clockwise viewed from above. The inductive remainder is signed and has no radial profile. The profile exponent clamp can change the effective axis safety factor. These diagnostics do not solve current evolution or a new equilibrium.
- **Current integrals** use the native cross-sectional area measure. The bootstrap scalar uses the library's finer, edge-clustered quadrature. The interface preserves this scalar, the prescribed total current, and the original profile normalizations. Signed residuals are profile integral minus reference scalar, with relative residuals divided by the magnitude of the reference. A zero reference leaves the relative value undefined.
- **Neutral capture and losses** use beam-component capture and aperture weights for traced stopping. Manual shine-through overrides traced capture. Aggregate prompt orbit loss uses the beam axis, while spatial ST birth profiles may weight survival ray by ray. The attenuation preview covers only the full-energy beam axis.
- **Confined birth power** is after shine-through, prompt loss and CX. Its radial integral precedes delayed losses and follows the balance P_useful = P_e + P_i + P_delayed. Profiles can use a pre-delayed-loss slowing-down time estimate. The Deposition energy spectrum includes delayed survival when supplied by the backend.
- **Scientific tables and exports** preserve native plasma, deposition, current, scan and component-dependent slowing-down coordinates. Use the attached volume or area weights for integration. A sample or bin average differs from an integrated bin content. Scan exports include the scalar scan series and feasible mask. Radial operating points absent from the scan are unavailable.

## Reconstructed diagnostics

| Diagnostic | Assumptions and limitations |
|---|---|
| Particle Balance | Uses effective particle confinement τₚ = kₚ τ_E,e with default kₚ = 2. CX number loss and delayed survival determine the particle ledger independently of power losses. Aggregate D/T consumption uses reaction stoichiometry. The directional fast versus thermal debit for mixed D/T beam-target fusion can be indeterminate. D–D triton production is reported separately with retention unspecified. Signed external demand can require additional removal. Diatomic gas equivalents depend on the assumed temperature and represent no actual pump throughput. |
| Fast-ion moments | Power-based confined birth times residence and survival gives the reconstructed population. Density and energy are aggregated independently, with mean energy weighted by particle population. Energy and pitch weights give parallel pressure and one perpendicular component, satisfying w_fast = p_perp + p_parallel/2. Uniform-background radial shapes and birth pitch plus scattering are approximations. The reconstruction has no resolved pitch distribution and preserves separate native density, stored energy, scalar pressure and beta. |
| Fast-ion energy spectra | Bins use absolute energy and include injection cutoffs. The first bin includes zero, and bins include their right edge. Particle and energy contributions are accumulated independently and rebinning preserves their totals. Per-keV values are bin averages. Native residence contributions already carry quadrature weights, with an explicit low-energy endpoint. Undefined cumulative fractions and empty pitch bins remain unavailable. |
| NBI_OUT v1 | The legacy compatibility writer uses its own reconstructed heating, energy, pressure, particle sources and torque, with remapped current profiles and placeholders. Scalar/profile discrepancies are expected. SNIBM1–3 are H, D and T thermalization sources, distinct from ASTRA-NBI energy-component birth sources. ASTRA-NBI export is deferred until the receiving specification is available. |

[Diagnostic workflows and NBI_OUT conventions](USER_GUIDE.md) · [Detailed user manual](HI-FNS_User_Manual.md)
