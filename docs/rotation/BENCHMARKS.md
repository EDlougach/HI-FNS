# Rotation benchmark inputs and access

## Acquisition status

| Item | Purpose | Status and next handoff |
|---|---|---|
| MAST #24600 co and #22543 counter | R4 rotation replay | FAIR-MAST Level 1 ACT velocity and error arrays and EFM mapping inputs retrieved. Signed, screened profiles and matched predictive MMM runs still needed. [R4 replay guide](REPLAY.md) [Field et al.](https://doi.org/10.1088/0029-5515/51/6/063006) · [#24600](https://opendata.ukaea.uk/mast-data/?ccfe-ta=1111&ccfe-tb=12033) · [#22543](https://opendata.ukaea.uk/mast-data/?ccfe-ta=838&ccfe-tb=325) |
| MAST #8505 co and #8322 counter | R3 prompt-loss and return-current torque | Published comparison identified. Ask UKAEA whether the historical equilibrium, beam and calculation inputs can be released. [Helander et al.](https://doi.org/10.1063/1.2121287) · [Open paper](https://scientific-publications.ukaea.uk/wp-content/uploads/Published/POPVOL12p112503.pdf) |
| TRANSP/NUBEAM with MMM | R2 torque and R4 independent rotation | No run access verified for this task. PPPL’s account request asks for a brief project description and a TRANSP mentor. A collaborator can also supply exported reference data. [PPPL access guide](https://transp.pppl.gov/cilogon.html) · [Output dictionary](https://transp.pppl.gov/nml/transp_output.html) |
| LOCUST or BBNBI + ASCOT5 | R3 independent fast-ion torque | Request LOCUST access or a collaborator-run export. ASCOT5 source is public. Verify that the chosen workflow can provide a signed thermal torque ledger before making it the R3 reference. [LOCUST benchmark](https://scientific-publications.ukaea.uk/papers/verification-and-validation-of-the-high-performance-lorentz-orbit-code-for-use-in-stellarators-and-tokamaks-locust/) · [ASCOT5 source](https://github.com/ascot4fusion/ascot5) |

Requests below are prepared text. Release and account submissions require the project contact and the service’s access process.

## JET surface comparison follow-up

The [Stage 5 replay](JET_SURFACE.md#stage-5-closeout) uses JET #94980 and #96713. For an independent test, request the following for both shots over the fitted 10–12 s interval, with the time offset to the 50–52 s TRANSP records documented.

- Pressure-constrained EFIT++ reconstructions with timestamps and versions, magnetic-axis and boundary coordinates, signed field and current, flux surfaces, q and the toroidal-flux to volume-radius mapping. Include the geometry needed to calculate the surface Jacobian and the outboard magnetic field.
- An independent radial electric field profile with the diagnostic method, radial coordinate, polarity, calibration and uncertainties. Record any rotation inputs used in its reconstruction. A field derived from the same CXRS toroidal rotation cannot provide an independent test of that rotation.
- Time-aligned CXRS rotation with species, observation geometry, uncertainty and fit masks, plus the density, ion and electron temperatures and signed beam torque on the same interval. Include measured poloidal flow where available to check the zero-vertical-flow assumption.

The [published JET analysis](https://doi.org/10.1088/1361-6587/ac1567) identifies its [data repository](https://git.ccfe.ac.uk/afield). The availability of these specific files remains unverified. Keep the measured rotation out of field construction and transport tuning for the independent comparison.

## UKAEA request brief

**Subject** · MAST co- and counter-current NBI data for rotation benchmarks

We are preparing a HI-FNS comparison of toroidal rotation and fast-ion torque models for low-aspect-ratio plasmas. Could you advise on obtaining the time-aligned inputs and diagnostics for MAST shots #24600 (co-NBI) and #22543 (counter-NBI), and on the availability of the historical inputs for #8505 and #8322?

For the rotation shots, we would like the windows around 0.20, 0.25 and 0.30 s, including the beam turn-on and the onset of MHD activity. The preferred data are:

- EFIT equilibria or equivalent reconstructions, wall and limiter geometry, signed plasma current and toroidal field, with reconstruction version and timestamps.
- Electron density and temperature, ion temperature, and the thermal composition or effective charge assumptions used in the published runs.
- Beam geometry, species, component fractions, energy and injected power by beamline and time.
- CXRS toroidal rotation, the measured species, radial coordinates, error bars and diagnostic timing. Include MHD timing and neutron or fast-ion diagnostics where available.

For #8505 and #8322, the published reference equilibrium, source geometry, wall model, neutral background and available per-channel beam power or torque profiles would help reproduce the prompt-loss and return-current check. Please indicate any reuse restrictions and the preferred citation.

## TRANSP request brief

**Subject** · TRANSP/NUBEAM and MMM access for HI-FNS rotation benchmarks

We plan to compare a native 1D momentum solver with TRANSP/MMM on MAST co- and counter-injection data. The first run set will prescribe measured thermal backgrounds and compare per-beam NUBEAM torque and predicted angular velocity. Please advise on account or collaborator-run access and how to identify a TRANSP mentor for the project.

For replay, request the input deck and code version, flux-grid conventions, equilibrium ID, and the full time-resolved signed torque budget per beam. Include the thermal collisional, return-current and thermalization contributions, fast-ion momentum storage and losses, predicted rotation and its edge condition. Preserve native units, seeds and marker or convergence settings where available.

## Replay priorities

Use the [R3 full-orbit replay procedure](FULL_ORBIT.md) for the historical torque benchmark pair.

Begin with the published 0.20 s profiles. Use 0.25 and 0.30 s as follow-up windows for higher-power effects. Check the co-shot neutron discrepancy after the second beam enters and the counter-shot braking after approximately 0.26 s before interpreting residual rotation error as a transport error. Hold each shot’s measured background fixed during the first transport comparison. Reserve DIII-D simultaneous near-cancellation for the separate mixed-beam test. [Field et al., figures 1, 2 and 5](https://doi.org/10.1088/0029-5515/51/6/063006) · [DIII-D experiment](https://doi.org/10.1088/1741-4326/ac2872)
