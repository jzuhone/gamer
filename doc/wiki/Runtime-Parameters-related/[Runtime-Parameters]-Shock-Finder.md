Parameters described on this page:
[SHOCK_LIM_XIR](#SHOCK_LIM_XIR), &nbsp;
[SHOCK_LIM_FS](#SHOCK_LIM_FS), &nbsp;
[SHOCK_VSL](#SHOCK_VSL), &nbsp;
[SHOCK_MAX_RESID](#SHOCK_MAX_RESID), &nbsp;
[SHOCK_MIN_NEIGH](#SHOCK_MIN_NEIGH), &nbsp;


Parameters below are shown in the format: &ensp; **`Name` &ensp; (Valid Values) &ensp; [Default Value]**


<a name="SHOCK_LIM_XIR"></a>
* #### `SHOCK_LIM_XIR` &ensp; (> 1.0) &ensp; [1.03]
    * **Description:**
Minimum density compression ratio for a cell to be flagged as a shock candidate by the shock finder (`OPT__OUTPUT_SHOCK`).
The density-jump test across the neighboring cells uses the squared value.
    * **Restriction:**
Only used when `OPT__OUTPUT_SHOCK=1`.

<a name="SHOCK_LIM_FS"></a>
* #### `SHOCK_LIM_FS` &ensp; (>= 1.0) &ensp; [1.06]
    * **Description:**
Minimum fast (slow) magnetosonic Mach number for a detection to be accepted as a fast (slow) shock.
    * **Restriction:**
Only used when `OPT__OUTPUT_SHOCK=1`.

<a name="SHOCK_VSL"></a>
* #### `SHOCK_VSL` &ensp; (>= 0.0) &ensp; [0.3]
    * **Description:**
Minimum slow magnetosonic speed, and minimum upstream sonic Mach number, for a slow shock to be accepted, in units
of the upstream sound speed. Weak slow shocks with a sonic Mach number below this value are rejected.
    * **Restriction:**
Only used when `OPT__OUTPUT_SHOCK=1`.

<a name="SHOCK_MAX_RESID"></a>
* #### `SHOCK_MAX_RESID` &ensp; (>= 0.0) &ensp; [0.0]
    * **Description:**
Discard detections whose energy-flux consistency residual (`ShockResid`) exceeds this value. Off if <= 0.
Since the residual is not a calibrated error, and a cut also discards the (usually more accurate) Mach number, the default
is to keep every detection and mask `ShockDiss` by `ShockResid` in the analysis instead.
    * **Restriction:**
Only used when `OPT__OUTPUT_SHOCK=1`.

<a name="SHOCK_MIN_NEIGH"></a>
* #### `SHOCK_MIN_NEIGH` &ensp; (0 ~ 124) &ensp; [3]
    * **Description:**
Isolated-cell filter of the shock finder: a detected shock cell is kept only if more than this many cells
within the surrounding 5x5x5 cells (excluding itself) are also shocked.
    * **Restriction:**
Only used when `OPT__OUTPUT_SHOCK=1`.


## Remarks
The parameter [OPT__OUTPUT_PAR_SHOCK](%5BRuntime-Parameters%5D-Outputs#OPT__OUTPUT_PAR_SHOCK), which adds the shock Mach number and dissipation rate to tracer particles, is described on the Outputs page.


<br>

## Links
* [[Main page of Runtime Parameters | Runtime Parameters]]
* [[Main page of Shock Finder | Shock Finder]]
