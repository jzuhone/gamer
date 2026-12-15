This page describes the shock finder, which computes the shock Mach number, the shock dissipation rate, and an
energy-flux consistency check on the grid and writes them to the HDF5 data dumps.
Please enable the compilation option [[--shock_finder | [Installation]-Option-List#--shock_finder]].


## Compilation Options

Related options:
[[--shock_finder | [Installation]-Option-List#--shock_finder]] &nbsp;


## Runtime Parameters
[[ [Runtime parameters] Shock Finder | [Runtime-Parameters]-Shock-Finder ]]

Other related parameters:
[[OPT__OUTPUT_SHOCK | [Runtime-Parameters]-Outputs#OPT__OUTPUT_SHOCK]] (enables the output),
[[OPT__OUTPUT_TOTAL | [Runtime-Parameters]-Outputs#OPT__OUTPUT_TOTAL]] (the shock fields are written only to the HDF5 total dump),
[[OPT__OUTPUT_PAR_SHOCK | [Runtime-Parameters]-Outputs#OPT__OUTPUT_PAR_SHOCK]] (adds the shock fields to tracer particles)


## Remarks

### Output Fields
Set `OPT__OUTPUT_SHOCK=1` to add three fields to each data dump (zero in cells without a detected shock):

| Field | Meaning |
|---|---|
| `ShockMach` | Fast magnetosonic Mach number (negative for slow shocks; the sonic Mach number without MHD) |
| `ShockDiss` | Shock dissipation rate, i.e., the thermal energy flux generated at the shock (code units) |
| `ShockResid` | Energy-flux consistency residual, in units of the dissipation (see below) |

### Method
The finder follows Ryu et al. (2003, ApJ 593, 599) and Park & Ryu (2019, ApJ 875, 2).
Along each axis, cells with $\nabla \cdot v < 0$ and a sufficient density jump are shock candidates, and the local
minimum of $\nabla \cdot v$ is taken as the shock centre. The upstream and downstream states are the cells on either side
(the lower-density one is upstream). The Mach number follows from the Rankine-Hugoniot jump conditions, shocks are
classified as fast or slow, and isolated detections are removed. Each cell keeps the strongest detection among the three axes.
Because the stencil is wide, each patch is prepared with 6 ghost zones (`SHOCK_GHOST_SIZE`).

### Tracer Particles
When tracer particles are also enabled ([[--tracer | [Installation]-Option-List#--tracer]]), `OPT__OUTPUT_SHOCK=1`, and [[OPT__OUTPUT_PAR_SHOCK | [Runtime-Parameters]-Outputs#OPT__OUTPUT_PAR_SHOCK]]`=1` (the default),
the HDF5 snapshots contain two more particle attributes, `MeshShockMach` and `MeshShockDiss`, which hold the shock Mach
number and the shock dissipation rate of the cell containing each tracer particle (non-tracer particles are set to the maximum
single-precision floating-point value, as for the other mesh-mapped attributes).
Unlike the other tracer attributes in `Input__Par_Mesh`, these are always mapped with the nearest-grid-point scheme and
`PAR_TR_INTERP` has no effect on them, since interpolating across a shock front would average the pre- and post-shock values.

### Supported Configurations
Non-relativistic hydro and MHD with `EOS_GAMMA` or `EOS_COSMIC_RAY`; `SRHD` and other EoSs are not supported.
With cosmic rays, `ShockMach` uses the effective sound speed and the total (gas+CR) pressure
jump, and `ShockDiss` is the total dissipation of gas and CRs; CR acceleration is not modeled separately, and the jump
conditions ignore CR diffusion and streaming.

### Reliability and `ShockResid`
Validated against exact solutions (Sod and strong-shock Riemann problems, the CR shock tube, and tabulated MHD
Riemann problems): once a shock is resolved, the Mach number is typically within about 1-3% and the dissipation
within about 5%. Shocks that have just formed, or are still under-resolved, overestimate the dissipation.
`ShockResid` is the energy-flux imbalance across the jump, derived independently of the Mach number, in units of
the dissipation. For hydro and CR shocks it tracks the error of `ShockDiss` well, but for MHD (especially slow shocks)
it is only a rough flag and can overstate the error. The recommended use is to mask `ShockDiss` where `ShockResid` is
large when analysing the output. `SHOCK_MAX_RESID` can instead discard such detections at run time, but is off by default.
Weak slow shocks with a sonic Mach number below `SHOCK_VSL` are rejected.


<br>

## Links
* [[Main page of Physics Modules | Physics-Modules]]
* [[Main page of Runtime Parameters | Runtime Parameters]]
