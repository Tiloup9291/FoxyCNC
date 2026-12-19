# Motion Controller CNC — C POSIX Linux

Modular CNC motion controller in C for Linux POSIX, with statically programmable G code.

## Modules

| Module | Role | Dependencies |
|--------|------|-------------|
| **parser** | Parse the code G (G0-G4, G17-G19, G40-G42, G61, G64, G90, G91) | common/ only |
| **planner** | Planes the paths S-curve 7 phases (position, velocity, acceleration, jerk) and connects the corners by clothoid | common/ only |
| **interpolator** | Samples segments at the tick rate of the calling thread | common/ only |


The 3 modules are **totally independent**: none includes the headers of another. The exchange structures (G-code blocks, segments, samples) are in `common/`.

Independence is verifiable at the linker — no cross symbols:

```
$ nm -u src/*/[a-z]*.o
parser        : libc only
planner       : cnc_* (common) + s_curve_*/tool_comp_* (internal units) + libm
interpolator  : cnc_* (common) + libm
```

## Build

```bash
# Default configuration (all modules + demo + tests)
./configure

# Custom configuration
./configure --disable-parser --enable-planner --enable-interpolator
./configure --disable-demo --disable-tests
./configure --prefix=/opt/cnc

# Compilation
make

# Tests
make test

# Installation
make install
```

### Configure options

| Option | Description |
|--------|-------------|
| `--enable-parser` / `--disable-parser` | Module parser |
| `--enable-planner` / `--disable-planner` | Module planner |
| `--enable-interpolator` / `--disable-interpolator` | Module interpolator |
| `--enable-demo` / `--disable-demo` | Demonstration program |
| `--enable-tests` / `--disable-tests` | Unitary tests|
| `--prefix=PATH` | Installation prefix (default: /usr/local) |

The sources of unselected modules **are neither compiled nor linked** in `libcnc.a` (static library).

## G codes supported

| Code | Function |
|------|----------|
| G0 | Fast move |
| G1 | Linear interpolation |
| G2 | Arc/helix clockwise (I/J/K or R) |
| G3 | Arc/helix counterclockwise (I/J/K or R) |
| G4 | Pause (dwell) |
| G17 | Work plane XY (default) |
| G18 | Work plane ZX |
| G19 | Work plane YZ |
| G40 | Cancel radius compensation|
| G41 | Left radius compensation |
| G42 | Right radius compensation |
| G61 | Exact stop |
| G64 | Path blending |
| G90 | Absolute positioning (default) |
| G91 | Relative positioning |

**Arguments:** P, X, Y, Z, F (feedrate), E (acceleration), I, J, K, R (arcs)

## Work planes and helixes

Each plane corresponds to a **right-handed triad (u, v, n)**:

| Mode | Plane | u | v | n (normal) | Offsets of center| Helix according to |
|------|------|---|---|-------------|-------------------|--------------|
| G17 | XY | X | Y | Z | I, J | Z |
| G18 | ZX | Z | X | Y | K, I | Y |
| G19 | YZ | Y | Z | X | J, K | X |

The three triplets being right-handed (XxY=Z, ZxX=Y, YxZ=X), **a single rule is enough
for all planes**: *G2 (clockwise seen from +n) = decreasing angle in (u,v)*.
All arc mechanics (signed swept angle, tangent, derivatives) are written
once and parameterized by the triplet of axes.

> **Caution**: the ISO standard names the G18 plane “**ZX**” and not “XZ”.
> Reading the axes in the order X then Z would reverse the direction of rotation — this is
> the classic error, avoided here by construction and covered by a dedicated test.

### Helix

A G2/G3 whose coordinate **normal** to the plane varies describes a helix. The
length of the segment is the **real** curvilinear length:

```
length = hypot(r · |sweep|, dn)
```

and not that of projection. The feedrate F therefore corresponds well to the velocity
3D along the helix. Example — complete turn of radius 25 mm with descent of
4 mm in Z:

```gcode
G17 G90
G2 X0 Y0 Z-4 I25 J0 F60
```

The same Y axis movement is written `G18 G2 X0 Z0 Y4 I0 K25 F60`, and X axis
`G19 G2 Y0 Z0 X-4 J25 K0 F60`.

Tool radius compensation (G41/G42) also applies in the plane
active.

## Architecture

```
┌─────────────────────────────────────────────────────────┐
│                      common/                            │
│  cnc_types.h      : base types (point, vector)      │
│  gcode_types.h    : gcode_block_t (parser output)       │
│  cnc_segment.h    : cnc_segment_t (planner output)      │
│  cnc_sample.h     : cnc_sample_t (interpolator output)  │
│  cnc_math.h/.c    : vector math                   │
│  cnc_clothoid.h/.c: clothoid geometry (G64 P)               │
│  cnc_triple_buffer.h/.c : antispinlock 3 points         │

└─────────────────────────────────────────────────────────┘
        ▲              ▲              ▲
        │              │              │
   ┌────┴────┐    ┌────┴────┐    ┌────┴────┐
   │ parser  │    │ planner │    │interp.  │
   └─────────┘    └─────────┘    └─────────┘
```

## Profile S-curve (7 phases)

```
Phase 1: jerk +J  -> acceleration 0 -> A_acc
Phase 2: jerk 0   -> constant acceleration A_acc
Phase 3: jerk -J  -> acceleration A_acc -> 0
Phase 4: jerk 0   -> constant velocity V (cruise)
Phase 5: jerk -J  -> deceleration 0 -> -A_dec
Phase 6: jerk 0   -> constant deceleration -A_dec
Phase 7: jerk +J  -> deceleration -A_dec -> 0
```

The number of phases is **dynamic**: a phase of zero duration is absent
(7, 6, 4 or 2 phases depending on the distance and velocities).

The profile connects `v_start → V → v_end` by traversing **exactly** the length
of the segment. `A_acc` and `A_dec` are distinct (the rising and
descending do not necessarily have the same amplitude).

The calculation is based on two exact identities of a velocity ramp of which
the acceleration is zero at both ends:

```
dv = A_eff · (t_j + t_c)     with A_eff = J · t_j
d  = (v_a + v_b)/2 · T_ramp  (mean velocity is exactly the half-sum)
```

No fragile floating comparison is needed, ensuring that a
achievable target is actually reached.

## Look-ahead and continuity

The planner produces a chain of segments **continues**:

1. **Geometry** — `p1[i] == p0[i+1]` by construction: no position jump
possible. The coherence of the arcs is checked (the arrival point must be
on the circle) and the helixes (Z varying along an arc) are managed.
2. **Junction velocities** — in G61 they are worth 0 (exact stop); in G64
they arise from the jump in velocity allowed in a corner (see below).
3. **Back then forward passes** — ensure that each junction velocity
is achievable given the length of the segment, `a_max` and `j_max`.
4. **S-curve profiles** — generated last, with consistent `v_start`/`v_end`:
   `v_end[i] == v_start[i+1]`.

### Limits respected

The limits relate to the **norm of vectors**, curvature included:

| Unit | Limit | Checked by |
|----------|--------|--------------|
| Velocity | `\|v⃗\| ≤ min(F, v_max)` | coupled resolution |
| Acceleration | `\|a⃗\| = sqrt(a_tan² + (κv²)²) ≤ a_max` | coupled resolution |
| Jerk | `\|j⃗\| = sqrt((j_prof ∓ κ²v³)² + (3κav)²) ≤ j_max` | coupled resolution |
| Velocity jump at junction | `blend_velocity` | look-ahead |
| Acceleration jump at junction | `a_jump_max` | look-ahead |
| Macro | Default | Role |
|-------|--------|------|
| `CNC_DEFAULT_AJUMP_TIME` | 0,001 s | step allowed in junction = `j_max × τ` |
| `CNC_DEFAULT_ALAT_RATIO` | — | **obsolete**, no longer used |
| `CNC_DEFAULT_JLAT_RATIO` | — | **obsolete**, no longer used |

`cfg.a_lat_max` and `cfg.j_lat_max` remain as **optional** ceilings,
to deliberately restrict the curves beyond what physics imposes.


## Path Modes

| Mode | Geometry | Dynamics at junctions |
|------|-----------|-------------------------|
| **G61** | exact | complete stop at each block |
| **G64** | exact | passage at non-zero velocity, bounded by `blend_velocity` **and** `a_jump_max` |
| **G64 P\<tol\>** | junction **replaced** by a pair of clothoids, deviation ≤ `P` | continuous tangent **and** curvature: the two bounds above become inoperative; only blend physics limits it (see [Corner blending by clothoid](#corner-blending-by-clothoid-g64-p)) |

In `G64 P`, “junction” covers the **four** families: corner right↔right,
arc tangent entry/exit, radius change, and **inflection G2↔G3**.



### G64: the two jumps to master

The path passes **exactly** through the junction point — there is no
blending arc. Two discontinuities can therefore appear, and each
at its terminal.

**1. Velocity jump — change of tangent.** Cross a corner of angle α to
the velocity v rotates the velocity vector instantly:

```
|Δv| = 2·v·sin(α/2)      →      v_junction ≤ blend_velocity / (2·sin(α/2))
```

`blend_velocity` is the velocity jump allowed by the axes (same semantics
than the “jerk” of Marlin/Grbl). Collinear segments → no limitation;
corner at 90° → `|Δv| = blend_velocity`; reversal → complete stop.

**2. Acceleration jump — curvature change.** Normal acceleration
is worth `a⃗ₙ = v²·κ⃗`. If the curvature **vector** changes at the junction:

```
|Δa| = v²·|Δκ⃗|           →      v_junction ≤ sqrt(a_jump_max / |Δκ⃗|)
```

This second criterion is essential, because it deals with a case that the first
completely ignores: **a tangent junction** (α = 0, therefore no limitation
by the angle) can present the greatest jump in curvature there is.

| Configuration | \|Δκ⃗\| | Passing velocity |
|---|---|---|
| line→ line | 0 | not restricted by this criterion |
| arc → arc, same center and same direction | 0 | unrestrained |
| straight → tangent arc | 1/r | `sqrt(a_jump_max·r)` |
| **inflection G2 ↔ G3** (same radius) | 2/r | `sqrt(a_jump_max·r/2)` |

The inflection is the critical case: the curvature is reversed, the acceleration
centripetal switches from `+v²/r` to `−v²/r`, i.e. one step from `2v²/r`. For
r = 25 mm to 100 mm/s, this would represent **800 mm/s²** in one tick — a shocker
clear on both axes, with mark on the part. With `a_jump_max` = 100, the
passing velocity drops to 35 mm/s and jump to 100 mm/s².

These two terminals **do not modify the path**: they only adjust
the velocity. The invariant `p1[i] == p0[i+1]` remains true up to 1e-15.

In G61, the path is entirely continuous in position, velocity and
acceleration, since the velocity is zero at each junction.

## Coupled resolution (v, a, j) — the jerk is bounded, arcs included

On a curve, the three quantities are not independent. The derivatives
exact positions, for a curvature κ traveled at the tangential velocity
`v` with tangential acceleration `a` and profile jerk `j`, are:

```
a⃗ = a·T⃗ + κv²·N⃗                 →  |a⃗|² = a² + (κv²)²
j⃗ = (j − κ²v³)·T⃗ + 3κav·N⃗        →  |j⃗|² = (j ∓ κ²v³)² + (3κav)²
```

| Term | Origin | Bounded? |
|---|---|---|
| `j` | profile S-curve | ✅ |
| `κ²v³` | centripetal vector rotation | ✅ |
| `3·κ·a·v` | acceleration/curvature coupling | ✅ |

The planner therefore no longer calculates the velocities *then* does not check the jerk: it
**solves the `(v, a, j)` triple together**, by segment:

```
minimize   segment travel time
subject to |v⃗| ≤ v_max,  |a⃗| ≤ a_max,  |j⃗| ≤ j_max
           and the S-curve profile fits within the available length
```

### Two hard limits, and why we must retreat below

From `|a⃗| ≤ a_max` and `|j⃗| ≤ j_max` follow immediately, without any sharing
budget:

```
kv2  <= a_max   ->   v <= sqrt(a_max / k)        (centripetal alone)
κ²v³ ≤ j_max   →   v ≤ (j_max / κ²)^⅓         (the rotation alone)
```

The second is the one that was missing. At **constant** velocity on an arc, the
centripetal vector rotates and alone produces a jerk `κ²v³`: no adjustment
of the profile cannot compensate for it.

But these limits reached, there is **nothing left** for the dynamics
tangential (`a = 0`, `j = 0`): the segment becomes intraversable as soon as it
you have to change velocity, and the look-ahead collapses the entire chain to a stop.
This is exactly what caused previous attempts to fail.

The criterion that says **how much to go back** is time. Too fast ⇒ `a` and `j`
collapse and the ramps drag on; too slowly ⇒ cruising
drags on. The optimum is interior and depends on the radius **and** the length
available — reason why a fixed ratio (`ALAT_RATIO`, `JLAT_RATIO`) does not
could not work. Example, r = 25 mm, `a_max` = 2000, `j_max` = 3000:

| Arc length | `v` retained | `a` induced | `j` induced | Duration |
|---|---|---|---|---|
| 39 mm (quarter circle) | 67 mm/s | 221 | ~1900 | 0,89 s |
| 79 mm (half circle) | 83 mm/s | 217 | ~1600 | 1,15 s |
| hard limit | 123 mm/s | **0** | **0** | ∞ |

### The trap that caused the two previous attempts to fail

It was not the formula of limits: it was a **contract inconsistency**
between planner and interpolator.

`segment_plan_profile` calculated the phase durations with `j_lim` (the jerk
reduced), but did not write it in `seg->j_max` — but it is `seg->j_max` that
`interpolator_sample` plays again to reconstruct the phases. As long as `j_lim ==
j_max` the two coincided and no one saw it; as soon as we restrained the
jerk on the arcs, the phase 1 reached `j_max·t_j ≠ a_acc`: acceleration
discontinuous, distance traveled ≠ `length`, arc length clipped, and therefore
a discontinuity **in the middle** of the segment — much worse than the problem being addressed.

The resolved triple is now **stored** in the segment (`v_limit`,
`a_max`, `j_max`). Two properties result from this:

- the interpolator replays **exactly** the jerk that was used to plane
(`a_acc == seg->j_max · t_phase[0]`, checked by test);
- boundaries remain **constant** during back/forward passes, which
preserves the monotony of the fixed point of the look-ahead.

### Measured result (demo, `j_max` = 3000 mm/s³)

| Unit | Before | After |
|---|---|---|
| `\|j\|` max | 9 324 mm/s³ ❌ | **3 000** mm/s³ ✅ |
| `\|a\|` max | 1 000 | 800 ✅ |
| `\|Δv\|` in junction | 5,00 (= `blend_velocity`) ✅ | 5,00 ✅ |
| `\|Δa\|` in junction | 3,57 (`a_jump_max` = `j_max·τ` = 3, + `j_max·dt`) ✅ | 3,57 ✅ |
| Cycle duration | 5,63 s | 7,05 s (+25 %) |


The 25 % de cycle times are the price of the limit respected: the machine does not
could not hold 9 324 mm/s³, it only did so in appearance.

### What remains to be done

The resolution uses, as an objective function, the travel time of the segment
**taken in isolation** (stop → stop). On a chain of many **short** arcs of
same curvature, where the machine could remain in cruise, this criterion is therefore
**conservative**: it chooses a velocity lower than necessary. The
path remains correct and all limits held — only the cycle time
suffers from it.


## Blending of corners by clothoid (G64 P)

The two bounds in the previous section **slow down** the machine without
modify path. `G64 P<tol>` takes the problem from the other end: it
**modifies the geometry** — within an explicit tolerance — so that the
discontinuities no longer exist at all.

A **clothoid** (Cornu spiral) is the curve whose curvature varies
linearly with the arc length:

```
κ(s) = κ₀ + σ·s          σ = dκ/ds   (1/mm²)
θ(s) = κ₀·s + σ·s²/2     (tangent angle)
```

A corner is replaced by a **symmetrical pair**: the first half is
increase κ from 0 to `κ_max`, the second brings it back to 0. At the three junctions thus
created, **tangent and curvature vector are continuous** — `blend_velocity` and
`a_jump_max` therefore no longer have anything to limit.

| Unit | At the junction of a **sharp** corner | At the junction of a **blend** |
|---|---|---|
| `\|Δt⃗\|` (tangent) | `2·sin(α/2)` | 0 |
| `\|Δκ⃗\|` (curvature) | ∞ (step) | 0 |
| Passing velocity | `blend_velocity/(2·sin(α/2))` | limited by the physics of the blend alone |

### Sizing — closed, without digital research

In local frame (start of the blend at the origin, `e₁` = incoming tangent), with
φ = α/2 the angle rotated by each half and the Fresnel integrals
standardized `Cx(φ) = ∫₀¹cos(φu²)du`, `Cy(φ) = ∫₀¹sin(φu²)du`:

```
L      = tol / Cy(phi)            length of EACH clothoid
κ_max  = α / L                    curvature at the middle of the blend
σ      = α / L²                   rate of change
trim   = L·Cx(φ) + tol·tan φ      trim along each tangent
```

The key line is the first, and it deserves its demonstration: on the first
half, `Y(s)` grows and `X(s) ≤ X < trim`, so the closest point on the
programmed right is **always** the projected one; the deviation grows strictly and is worth
exactly `Y = L·Cy(φ)` in the middle of the blend. **The deviation from the path
programmed is therefore `Y`, not the distance to the summit** `Y/cos φ` — which would be
correct but needlessly conservative (x1.4 at 90 deg, x11 at 170 deg), hence slower
for nothing.

### The jerk term specific to blending: σ·v³

On a clothoid, the third derivative of the position gains a term:

```
j⃗ = (j − κ²v³)·T⃗ + (3κav + σ·v³)·N⃗
```

`σ·v³` is produced by the **curvature variation itself**: it even exists at
constant velocity and acceleration. It imposes a third hard limit, which
is added to the two previous ones:

```
v ≤ sqrt(a_max / κ_max)     v ≤ (j_max / κ_max²)^⅓     v ≤ (j_max / σ)^⅓
```

Useful consequence to understand: **the tighter the blend, the more σ explodes**
(σ = α/L²) and the more the passage velocity falls. A tolerance that is too small is
therefore counterproductive — the blend exists, but you have to go through it slowly.
Ignoring it would have exactly reproduced the trap documented above: planning
with a jerk and play another one.

### The profitability safeguard — a blend is not free

A sharp corner imposes its passing velocity at **a point**; a blend imposes
its entire length** (2·L). Comparing the two velocities is therefore not enough
step: the planner compares **lost time**,

```
penalty = 2*[t_ramp - d_ramp/v_req]  +  d_plateau*(1/v_pass - 1/v_req)
```

and only inserts the blend if it loses strictly less than the corner it
replaces. This is what makes `G64 P` **at least as fast as bare `G64`** at
instead of being “in general”.

The counterintuitive case that this criterion catches: on a contour **finely
discretized** (angles of a few degrees), `blend_velocity/(2·sin(α/2))` explodes —
the sharp corner costs almost nothing — whereas a blend would impose a plateau
much slower. Inserting it would degrade the cycle time, and the effect would stack
from corner to corner. The same mechanism explains that at **high feedrate** a blend of
0,5 mm is refused on a corner at 90°: the slowdown of the sharp corner is brief, the
blend tray is not.

### What the demo measures (stairs from 4 corners to 90°, steps 20 mm, F20)

| Mode | seg | blends | cycle | v_corner | Deviation | \|Δv\| jct | \|Δa\| jct |
|---|---|---|---|---|---|---|---|
| G61 | 5 | 0 | 5,447 s | 0 | 0 | 0,004 | 8,9 |
| G64 | 5 | 0 | 5,357 s | 3,54 | 0 | **5,003** | 9,3 |
| G64 P0.2 | 13 | 8 | 5,374 s | 11,35 | 0,198 | 0,253 | 9,7 |
| G64 P0.5 | 13 | 8 | **4,937 s** | 20,00 | 0,496 | 0,314 | 5,1 |
| G64 P1.0 | 13 | 8 | **4,785 s** | 20,00 | 0,996 | 0,157 | 1,3 |

Three readings:

- the jump in junction velocity goes from `blend_velocity` (5,00) to **0,3 mm/s**,
or the noise level of a tick: the path is really continuous;
- the measured deviation is 99 % de `P` — the granted tolerance is used, not
wasted;
- at `P` = 0,5 mm the corner is crossed at **20 mm/s instead of 3,5** (the full feedrate
), and the cycle get 7,8 %.

Honest reserve: profitability is evaluated **corner by corner**. On a chain of
close corners, a blend can be accepted while the cumulative effect is
slightly unfavorable — visible above at `P` = 0,2 mm (−0,3 %). A tolerance
wider or longer segments make the gain clear.

## Blending of ARC junctions (straight↔arc, arc↔arc, inflection G2↔G3)

The previous section deals with the corner between two **lines**. As soon as an **arc**
is involved, three things change — and it's not a matter of degree but
of nature:

1. the curvature at the ends is no longer zero: the blend must **start from**
`κ_in` and **arrive at** `κ_out`, otherwise it only moves the rung;
2. trim an arc **rotates** its tangent (of `d/r`), while trim a
right does not change anything: trims and lengths become coupled;
3. the discontinuity can be **purely curvature** — the junction is
perfectly tangent, there is no angle to cut.

It is this third point which makes the matter interesting, because the case
most severe of the controller in relief: the **inflection G2↔G3**. Nothing is visible there
on the plot, the tangent is continuous, and yet `|Δκ⃗| = 2/r` imposes
`v ≤ sqrt(a_jump_max·r/2)`, i.e. **6 mm/s** for r = 25 mm with
`a_jump_max = j_max·τ = 3`. An S-shaped contour therefore had to stop at each
inflection.

| Junction | before (`G64`) | after (`G64 P0.5`) | cycle |
|---|---|---|---|
| **inflection G2↔G3**, r = 25 | 6,1 mm/s | **64,2** mm/s (×10,5) | 3,795 → 3,436 s |
| straight → tangent arc, r = 25 | 8,7 mm/s | **67,0** mm/s (×7,7) | 2,456 → 1,971 s |
| arc r = 20 → arc r = 40 | 3,5 mm/s | **91,7** mm/s (×26) | 2,757 → 2,392 s |

### Why sizing is no longer in closed form

The pair is searched in the form **two halves of the same length `L`**, of which
the `σ₁` and `σ₂` rates differ:

```
κ : κ_in → k_mid → κ_out        σ₁ = (k_mid − κ_in)/L,  σ₂ = (κ_out − k_mid)/L
```

Three unknowns (`trim_in`, `trim_out`, `k_mid`) for three equations — position
(2) and tangent (1) at the downstream end, the curvature being imposed by
construction. The system is square, but its position equations contain
the Fresnel integrals of two spirals whose shapes depend on
`k_mid`: **no closed form exists**. It is solved by a Newton damped at
numerical Jacobian, at the `L` scale swept to exploit the tolerance.

It's **planning** calculation, never a tick: real-time evaluation
remains the stateless quadrature of `cnc_clothoid_eval`.

> **The structural trap, and why “common σ” doesn’t work.**
> The natural choice — imposing `|σ₁| = |σ₂|` and leaving the lengths free — makes
> the **singular** system on a tangent junction. If `k_mid` is between `κ_in`
> and `κ_out`, the two halves then have the *same* σ: they form one **single**
> clothoid, `k_mid` no longer has any geometric effect, and only two
> parameters for three equations. This is not a convergence defect but a
> **absence of solution** in this subfamily — this is the classic result
> according to which a simple clothoid only connects two circles if they are
> “shifted” (the *shift* of the railway route), whereas here they are exactly
> tangents. The solution exists, but it is **asymmetric**: `k_mid` must
> get out of the interval. At equal lengths, the total turn is worth
> `L·(κ_in + 2·k_mid + κ_out)/2` — **related** to `k_mid` — and the system becomes
> regular.

### The deviation, measured and not calculated

The demonstration which gives `L = tol/Cy(φ)` for a corner assumes a support
**rectilinear**. With an arc it falls: the deviation is therefore **measured** in
sampling the blend against the two supports (the closer of the two, this
which is indeed the definition of deviation from the programmed path).

A detail of this measure has warning value, because it really produced
blends **9 % too large**, therefore out of tolerance: the deviation is maximum at the
hinge, and a uniform sweep of the entire blend in 33 intervals **ne
never falls on it** (the middle would be `i = 16,5`). As `Y(s)` grows into `s³`,
miss 3 % de the abscissa underestimates the deviation of 9%. Each half is therefore
sampled separately, which guarantees visiting `s = L`. The test of
cross-consistency with closed form caught it, and both dimensioners
now agree **to the last digit** on their common domain.

### Profitability: the length term changes sign

A corner blend **shortens** always the path (it cuts the angle). A
blend **tangent** the EXTEND: it leaves the upstream support to join the
downstream support, and the rope it replaces is shorter than it. The term of
length of the penalty therefore changes sign, and can by itself render a
unprofitable blend.

Practical consequence: instead of exploiting the tolerance fully as in phase 1,
the planner **scans a few fractions of `P`** and retains that of the least
penalty. A tighter blend releases the velocity almost as much (the σ bound does not
bites than beyond) while extending much less — the optimum is not at the edge.

### Perimeter and graceful degradation

| Situation | Behavior |
|---|---|
| `G64` without `P`, or `G61` (same with `P`) | no blend — historical behavior **identical** |
| corner right ↔ right | blended, closed form (`cnc_clothoid_fit_corner`) |
| line ↔ arc, arc ↔ arc, **inflection G2↔G3** | blended, general solver (`cnc_clothoid_fit_joint`) |
| **helix** (arc whose normal varies) | **no** blended: the junction is not flat, `a_jump_max` continues to act there |
| non-planar junction (tangents and non-coplanar curvatures) | not blended — a blend plane would be wrong |
| junction already continuous (`\|Δt⃗\| = 0` **and** `\|Δκ⃗\| = 0`) | nothing to blend (concentric arcs in the same direction) |
| quasi-collinear corner (< `CNC_CLOTHOID_MIN_TURN`) | nothing to blend |
| reversal (> `CNC_CLOTHOID_MAX_TURN_DEG` = 170°) | junction preserved, stop -- a reversal is never crossed while rolling |
| insufficient space over neighbors | `L` clipped: the blend is **tighter** than `P`, never wider |
| Newton not converged at threshold `CNC_CLOTHOID_JOINT_POS_TOL` | exact junction preserved |
| unprofitable blend, or full segment table | exact junction preserved |

The exclusion of helixes is not a renunciation of comfort: on a helix the
tangent leaves the plane of the arc while the curvature remains there, the junction is not
therefore **not plane** and no plane clothoid can blend it. It would be necessary
a twist curve, which is no longer a clothoid.

The Newton residual threshold is also an **acceptance condition** and
not a comfort adjustment: the end of the blend is sewn back on the arc point
exact (an arc must remain on *its* circle), so any non-converged residue is
would pay in position jump.

The blend plane is that of the **junction**, not the active work plane:
any 3D corner is processed by the same code (`cnc_clothoid_corner_frame`
for a corner, `joint_frame` for an arc junction, both built to
from tangents and curvature vectors).


The position along a clothoid does not have a closed form: it is calculated
by **Gauss-Legendre quadrature** at `CNC_CLOTHOID_GL_NODES` nodes — evaluation
**stateless**, deterministic and re-entrant, therefore real-time compatible (`eval(s)`
always returns the same value, no error accumulation). All
**derivatives** are analytical.

| Macro | Default | Role |
|---|---|---|
| `CNC_CLOTHOID_GL_NODES` | 10 | quadrature nodes (exact up to degree 19) |
| `CNC_CLOTHOID_PANEL_TURN` | 1,0 rad | cutting into panels beyond this variation of θ |
| `CNC_CLOTHOID_MAX_PANELS` | 64 | guardrail on cost per tick |
| `CNC_CLOTHOID_MIN_TURN` | 1e-6 rad | below: corner collinear |
| `CNC_CLOTHOID_MAX_TURN_DEG` | 170° | beyond: reversal, corner retained |
| `CNC_CLOTHOID_MIN_LENGTH` | 0,001 mm | minimum length of a blend |

Settings specific to the arc junction solver. They only concern the
**scheduling**: evaluation per tick remains `cnc_clothoid_eval`.

| Macro | Default | Role |
|---|---|---|
| `CNC_CLOTHOID_MIN_DKAPPA` | 1e-9 1/mm | curvature step below which there is nothing to blend (during `MIN_TURN` for the tangent) |
| `CNC_CLOTHOID_JOINT_SAMPLES` | 33 | samples **by half** to measure the deviation |
| `CNC_CLOTHOID_JOINT_POS_TOL` | 1e-10 mm | position residue required from the Newton — **acceptance condition**, because the end of the blend is stitched back to the exact arc point |
| `CNC_CLOTHOID_JOINT_ANG_TOL` | 1e-12 rad | required angle residue: beyond that, `blend_velocity` would start biting again when leaving the blend |
| `CNC_CLOTHOID_JOINT_NEWTON_ITER` | 40 | maximum iterations of the Newton |
| `CNC_CLOTHOID_JOINT_SCALE_STEP` | 1,5 | geometric pitch of the scale sweep |

A diagnostic trace is available during compilation
(`-DCNC_CLOTHOID_JOINT_DEBUG=1`): it distinguishes the five possible causes of a
refusal (Newton, place, winding, tolerance, profitability). Compiled to zero by
default — without it, diagnosing “no blend inserted” is a matter of
divination.

### What remains to be done

- **overall profitability**: the criterion is evaluated junction by junction. THE
replace with a criterion taking into account the chain (see the reservation above).
- **helixes**: their junctions are not flat and therefore remain restrained by
`a_jump_max`. Treating them would require a twisting curve — it would no longer be
a clothoid, and that would cause `cnc_clothoid.c` to come out of its object.



## Triple buffer antispinlock


The x,y,z output mechanism uses a **triple buffer** (3 slots) with atomic exchange of indices:

- **Producer** (interpolator): writes to a free slot, publishes atomically
- **Consumer** (RT thread 1ms EtherCAT): reads the last published slot
- **No spinlock, no mutex** — O(1), non-blocking, compatible hard-RT

## Demo

```bash
make
./cnc_demo                    # Uses the built-in G-code
./cnc_demo my_file.gcode  # Uses a G-code file
```

The demo exports 9 files (`position_*.txt`, `speed_*.txt`, `accel_*.txt`,
one value per tick and per line) and displays a **regularity check** in
three distinct blocks:

1. **Inside segments** — `|Δp| ≤ v·dt`, `|Δv| ≤ a·dt`, `|Δa| ≤ j·dt`.
Nothing should jump here: this is the sign of a truly executable profile.
2. **At junctions** — `|Δv| ≤ blend_velocity` and `|Δa| ≤ a_jump_max`. These jumps
are desired in G64 and bounded explicitly.
3. **Machine limits** — `|v| ≤ v_max`, `|a| ≤ a_max`, `|j| ≤ j_max`.

Two important methodological points:

- the “continuous jerk/junction step” discrimination is done on the
**`segment_id`**, not on the step amplitude. An amplitude criterion is
wrong in both directions: it wrongly counts the small steps (junction at
low velocity) like jerk, and would mask a real high amplitude peak;
- the jerk displayed is the **analytical** jerk `j⃗ = P'·j + 3·P''·a·v + P'''·v³`
provided by the interpolator, and not a finite difference `|Δa|/dt`. It is
exactly the magnitude that the coupled resolution limits.

A second part compares **path modes** on a corner staircase
live — G61, G64, then G64 P with three tolerances — and reports the time for each
of cycle, the velocity of passage of the corner, the **measured deviation** at the path
programmed and junction jumps (table reproduced
[above](#what-the-demo-measures-staircase-from-4-corners-to-90-steps-20-mm-f20)).
It exports `corner_exact.txt` and `corner_blend.txt` (“x y” per tick) for
superimpose the two lines.


## Tests


```bash
make test
```

| Suite | Scope | Compiled if |
|-------|--------|-------------|
| `test_parser` | Unitary — parser alone | parser |
| `test_planner` | Unitary — planner alone (hand-built G-code blocks) | planner |
| `test_tool_comp` | Unitary — compensation in 3 planes | planner |
| `test_clothoid` | Unitary — pure geometry of the clothoid (θ, κ, Fresnel, dimensioning of corner **and arc junction**) | always (`common/`) |
| `test_interpolator` | Unitary — interpolator only (hand-built segments) + triple buffer | interpolator |
| `test_integration` | **Crossed** — parser → planner → interpolator | all 3 modules |

`test_clothoid` proves the geometry **before** any connection: the integrals
of Fresnel, the continuity of κ, the accuracy of the analytical derivatives by
comparison with finite differences, the closed formulas for the sizing of
corner, and the general arc junction solver — validated by **cross-consistency**
with the closed form on their common domain. The rest of the chain can then
rely on it without re-proving it.


> The Makefile follows the header dependencies (`-MMD -MP`): modify a
> structure in a `.h` recompiles all affected `.c`s correctly. Without this, a
> modification of `cnc_segment_t` could produce incompatibles ABI objects and
> silent memory corruption.

Unit suites only depend on their own module: the modularity of the
build therefore remains intact. `test_integration` is the only file to combine the
three modules, and the `configure` only includes it if they are all active.

It covers in particular the direction of rotation of the arcs in the three planes (including the
trap of G18/ZX), the helix on each of the three axes, the rejection of the arcs
inconsistent, and the absence of position jump on a complete path.

### Coupled resolution tests

| Test | Suite | Checks |
|---|---|---|
| `test_coupled_limits` | planner | for 7 radii × 2 sweeps : `\|a⃗\| ≤ a_max`, `\|j⃗\| ≤ j_max`, `κ²v³ ≤ j_max`, `a > 0` and `j > 0`, and `a_acc == seg->j_max · t_phase[0]` (identically replayable profile) |
| `test_coupled_limits_line_untouched` | planner | on a straight line, the machine limits are left intact |
| `test_limits_idempotent` | planner | re-calling `planner_finalize` does not slow down cascading path |
| `test_jerk_bounded_on_arcs` | integration | `\|j⃗\| <= j_max` on the full path (9,324 -> 3,000 mm/s3), with no regression on position, `v`, `a`, nor on the two junction jumps |

### Clothoid blending tests

Geometry is proven in `test_clothoid`, insertion in `test_planner`,
and the complete chain — from the `G64 P0.5` line to the samples of the
thread RT — in `test_integration`:

| Test | Suite | Checks |
|---|---|---|
| `test_clothoid_corner_inserted` | planner | 4 segments (right, 2 clothoids, right), κ part of 0, goes up, goes down to 0, straight trimmed, `p1[i] == p0[i+1]` exact, start/arrival programmed unchanged |
| `test_clothoid_corner_continuity` | planner | `\|Δt⃗\| = 0` and `\|Δκ⃗\| = 0` at the three internal junctions -- the property that makes `blend_velocity` and `a_jump_max` inoperative |
| `test_clothoid_corner_deviation` | planner | 4 tolerances: deviation **measured by sampling** ≤ `P`, and exploited at more than 99% |
| `test_clothoid_corner_faster` | planner | the blend reduces the cycle time and shortens the path by the order of `P` |
| `test_clothoid_profile_replayable` | planner | `a_acc == seg->j_max · t_phase[0]` on a blend: the “planned ≠ replayed” jerk trap does not return |
| `test_clothoid_corner_refused` / `_short_segments` | planner | reversal, corner collinear, insufficient space → exact corner preserved |
| `test_clothoid_chain` / `_tolerance_tradeoff` / `_corner_3d` | planner | chain of corners, effect of `P`, corner outside work plane |
| `test_clothoid_blend_end_to_end` | integration | from `G64 P0.5` to ticks: deviation ≤ `P` (and > 0,9·`P`), `v`/`a`/`j` below the limits (**σv³ term included**), and `\|Δv\|` at junction ≤ `a_max·dt` — **and not** `blend_velocity` |
| `test_clothoid_blend_faster` | integration | exact corner clamped to `bv/(2·sin45°)` = 3,54 mm/s vs 20 mm/s blended; cycle and number of ticks reduced |
| `test_clothoid_blend_tolerance_scaling` | integration | 4 tolerances: `P` increasing ⇒ increasing passage velocity and decreasing cycle, limits always held |
| `test_clothoid_blend_3d` | integration | any 3D corner: blend plane neither XY nor ZX nor YZ, deviation ≤ `P`, `\|j⃗\| ≤ j_max` |
| `test_clothoid_blend_scope` | integration | `G61 P` ignores tolerance; **no** blend on a helix (non-planar junction); **at least one** blend where it meets with an arc on a mixed path, clothoids always in pairs |
| `test_clothoid_blend_chain` | integration | staircase of 4 corners: 8 clothoids, all lengths > 0, continuous chain, deviation ≤ `P` |
| `test_clothoid_blend_profitability` | integration | 4 feedrates: `G64 P` is never slower than bare `G64`; blend refused ⇒ path **exact**, accepted ⇒ deviation ≤ `P` |

### Arc junction tests (straight↔arc, arc↔arc, inflection)

| Test | Suite | Checks |
|---|---|---|
| `test_support_eval` | clothoid | the constant curvature support renders an exact line (`k = 0`) and an exact circle (`k ≠ 0`), and the **series/closed form toggle** at `\|k·u\| = 1e-6` is invisible — a micro-jump would be as serious there as elsewhere |
| `test_support_distance` | clothoid | exact distance to a straight line and to an arc, **clipped** at the ends of the useful portion |
| `test_fit_joint_matches_fit_corner` | clothoid | **cross-validation**: on their common domain (κ_in = κ_out = 0), the closed form and the Newton — which do not share any code — agree on the last digit. It is this test which detected the underestimation of 9 % de the deviation |
| `test_fit_joint_tangent` | clothoid | 4 tangent configurations (right→arc, arc→right, arc↔arc, inflection): `κ(0) = κ_in`, `κ(L) = κ_out`, κ continues at the hinge, **independent reconstruction** of the pair which falls on the downstream support in position and in tangent, deviation ≤ `P`, trims in place |
| `test_fit_joint_refused` | clothoid | junction already continuous, zero tolerance, zero room, reversal, null pointers → refusal without crash |
| `test_clothoid_joint_inflection` | planner | inflection G2↔G3: 4 segments, the curvature of the blend **marries** that of the arcs (opposite signs at the two ends), `\|Δt⃗\| = 0` and `\|Δκ⃗\| = 0` at 3 junctions, trimmed arcs **remained on their circles**, scheduled arrival unchanged |
| `test_clothoid_blend_inflection` | integration | from the `G64 P0.5` line to ticks: passage velocity x10 (6.1 -> 64.2 mm/s), reduced cycle, `\|Δκ⃗\|` = 2e-17 at the blend junctions, `v`/`a`/`j` below the limits, arrival unchanged |

Two points of method in these tests:

- the tangents and curvature vectors are **rewritten**, while the planner
has the same functions. This is voluntary: call the planner code to
check the planner would allow a false sign convention of the two to pass
sides;
- `test_clothoid_joint_inflection` compares curvature **vectors** and not their
standards. On an inflection the two norms are equal while the vectors
are opposed: a test on the standard alone would be blind to the corrected default.



