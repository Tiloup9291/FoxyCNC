/* =============================================================================
 * cnc_config.h — Configurable motion controller macros
 * Always included (independent of selected modules).
 * ============================================================================= */
#ifndef CNC_CONFIG_H
#define CNC_CONFIG_H

/* --- Default limits ------------------------------------------------------ */

/* Maximum velocity by default (mm/s) */
#ifndef CNC_DEFAULT_VMAX
#define CNC_DEFAULT_VMAX        1500.0
#endif

/* Maximum acceleration by default (mm/s²) */
#ifndef CNC_DEFAULT_AMAX
#define CNC_DEFAULT_AMAX        2000.0
#endif

/* Default maximum jerk (mm/s³) */
#ifndef CNC_DEFAULT_JMAX
#define CNC_DEFAULT_JMAX        3000.0
#endif

/* --- Distribution of acceleration and jerk --------------------------------
 * On a curved path, acceleration and jerk each have two
 * origins: the velocity PROFILE (tangential component) and the CURVATURE of
 * the path (normal component, plus frame rotation):
 *
 *     a⃗ = a·T⃗ + κv²·N⃗
 *     j⃗ = (j − κ²v³)·T⃗ + 3κav·N⃗
 *
 * Sharing the a_max and j_max budgets between the two IS NO LONGER a setting:
 * the planner SOLVES the triple (v, a, j) under the constraints |a⃗| <= a_max and
 * |j⃗| <= j_max, retaining the solution which minimizes the travel time of the
 * segment. A fixed ratio could not work, because sharing
 * optimal depends on the radius AND the available length.
 *
 * The two macros below are therefore no longer used by the planner. They
 * remain for compatibility of existing configurations; to restrain
 * voluntarily the curves, enter `cfg.a_lat_max` / `cfg.j_lat_max`
 * (optional caps that ADD to the coupled resolution). */

/* OBSOLETE — kept for compatibility, no longer used. */
#ifndef CNC_DEFAULT_ALAT_RATIO
#define CNC_DEFAULT_ALAT_RATIO  0.50
#endif

/* OBSOLETE — kept for compatibility, no longer used. */
#ifndef CNC_DEFAULT_JLAT_RATIO
#define CNC_DEFAULT_JLAT_RATIO  0.50
#endif


/* RISE TIME allowed (s) for an acceleration stage at a junction
 * whose CURVATURE is discontinuous: inflection G2<->G3, arc entry/exit
 * tangent to a line, change of radius.
 *
 * The normal acceleration is a = v²·κ. If the curvature vector changes
 * suddenly, the acceleration jumps by v²·|Δκ⃗| — on an inflection between two
 * arcs of radius r, this is worth 2v²/r. The path is NOT modified: it is
 * the passage velocity which is reduced to limit this jump:
 *
 *     v_junction <= sqrt(a_jump_max / |Δκ⃗|)
 *     a_jump_max = j_max × CNC_DEFAULT_AJUMP_TIME
 *
 * The allowed step is therefore defined as “what the machine would produce in τ
 * seconds at its maximum jerk”. Calibrating it on j_max (and not on a_max) is
 * essential: a soft jerk machine must tolerate a smaller step,
 * even if its a_max is high. τ is of the order of the time constant
 * mechanical / servo. Decreasing τ softens the inflections at the cost of
 * cycle time. */
#ifndef CNC_DEFAULT_AJUMP_TIME
#define CNC_DEFAULT_AJUMP_TIME  0.001
#endif

/* --- Clothoid blending (G64 P) --------------------------------------
 * A clothoid has an AFFINE curvature in arc length: κ(s) = κ₀ + σ·s.
 * Inserted in a corner, it increases the normal acceleration v²·κ
 * gradually instead of one step — the passage velocity then no longer has
 * needs to be restricted by a_jump_max. See cnc_clothoid.h. */

/* Number of nodes of the Gauss-Legendre quadrature which calculates the POSITION
 * along a clothoid (the derivatives are analytical).
 * 10 nodes exactly integrate the polynomials up to the degree 19: on a
 * blend, where θ varies by less than 1,5 rad, the error is at the level of double. */
#ifndef CNC_CLOTHOID_GL_NODES
#define CNC_CLOTHOID_GL_NODES   10
#endif

/* Variation in tangent angle (rad) beyond which quadrature is
 * cut into panels. The number of panels is deducted from the clothoid
 * ENTIRE, not the requested abscissa: the quadrature rule therefore remains the
 * even for all s of the same segment, and the position is a function
 * continues s (no micro-jump when changing rules). */
#ifndef CNC_CLOTHOID_PANEL_TURN
#define CNC_CLOTHOID_PANEL_TURN 1.0
#endif

/* Guardrail on the number of panels (limits the cost per tick) */
#ifndef CNC_CLOTHOID_MAX_PANELS
#define CNC_CLOTHOID_MAX_PANELS 64
#endif

/* Turn angle (rad) below which a corner is considered collinear:
 * nothing to blend, the path is already continuous in tangent. */
#ifndef CNC_CLOTHOID_MIN_TURN
#define CNC_CLOTHOID_MIN_TURN   1e-6
#endif

/* Maximum blendable turn angle (degrees).
 * The deviation at the top is δ = Y/cos(α/2): it DIVERS when α → 180°
 * (reversal). Beyond this limit the corner is kept exact and the
 * passage velocity falls to 0, which is the behavior physically
 * correct: you don't go through a reversal without stopping. */
#ifndef CNC_CLOTHOID_MAX_TURN_DEG
#define CNC_CLOTHOID_MAX_TURN_DEG 170.0
#endif

/* Minimum length (mm) of a blending cloth. Below, the
 * blend brings nothing (σ = α/L² would explode, so the terminal v ≤ (j_max/σ)^⅓
 * would collapse the velocity more than the exact corner): we keep the corner. */
#ifndef CNC_CLOTHOID_MIN_LENGTH
#define CNC_CLOTHOID_MIN_LENGTH 0.001
#endif

/* --- General junction blend (phases 2 and 3: arcs) ----------------------
 * As soon as an ARC is involved in the junction, the blend no longer has a shape
 * closed: it is dimensioned by a Newton with three unknowns (upstream trim,
 * downstream trim, hinge curvature). See cnc_clothoid.h. These settings do not
 * are ONLY about planning — evaluation per tick remains quadrature
 * stateless cnc_clothoid_eval. */

/* CURVATURE step (1/mm) below which a junction is already considered
 * continuous in curvature: nothing to blend. Counterpart of CNC_CLOTHOID_MIN_TURN
 * for the tangent. */
#ifndef CNC_CLOTHOID_MIN_DKAPPA
#define CNC_CLOTHOID_MIN_DKAPPA 1e-9
#endif

/* Number of samples used to MEASURE the deviation of the blend from the path
 * programmed. The deviation does not have a closed form when a support is curved: the
 * demonstration “the projected is always the closest point” which is worth
 * for a right↔right corner falls as soon as an arc is in play. */
#ifndef CNC_CLOTHOID_JOINT_SAMPLES
#define CNC_CLOTHOID_JOINT_SAMPLES 33
#endif

/* POSITION residue (mm) required from Newton to accept a blend.
 *
 * It is not a comfort setting: it is what guarantees the invariant
 * p1[i] == p0[i+1]. The end of the blend is sewn back on the exact arc point,
 * therefore any non-converged residue would be paid for in POSITION JUMP seen by
 * the interpolator. Below this threshold, the jump is under double noise. */
#ifndef CNC_CLOTHOID_JOINT_POS_TOL
#define CNC_CLOTHOID_JOINT_POS_TOL 1e-10
#endif

/* Residue of tangent ANGLE (rad) required from Newton. Same role for
 * continuity of the TANGENT: beyond that, `blend_velocity` would start biting again
 * at the exit of the blend, which would ruin the whole point of the operation. */
#ifndef CNC_CLOTHOID_JOINT_ANG_TOL
#define CNC_CLOTHOID_JOINT_ANG_TOL 1e-12
#endif

/* Maximum iterations of the Newton, not the swept geometric scale
 * (the blend is tried from largest to smallest, factor by factor). */
#ifndef CNC_CLOTHOID_JOINT_NEWTON_ITER
#define CNC_CLOTHOID_JOINT_NEWTON_ITER 40
#endif

#ifndef CNC_CLOTHOID_JOINT_SCALE_STEP
#define CNC_CLOTHOID_JOINT_SCALE_STEP 1.5
#endif


/* Default tool radius for G41/G42 (mm) */
#ifndef CNC_DEFAULT_TOOL_RADIUS
#define CNC_DEFAULT_TOOL_RADIUS 3.0
#endif


/* Velocity for switching to G64 (blending) mode (mm/s) */
#ifndef CNC_DEFAULT_BLEND_VELOCITY
#define CNC_DEFAULT_BLEND_VELOCITY 5.0
#endif

/* Numerical tolerance (mm) */
#ifndef CNC_EPSILON
#define CNC_EPSILON             1e-9
#endif

/* Maximum number of G-code blocks per file */
#ifndef CNC_MAX_BLOCKS
#define CNC_MAX_BLOCKS          1024
#endif

/* Maximum number of scheduled segments */
#ifndef CNC_MAX_SEGMENTS
#define CNC_MAX_SEGMENTS        4096
#endif

/* Maximum length of a G-code line */
#ifndef CNC_MAX_LINE_LEN
#define CNC_MAX_LINE_LEN        256
#endif

/* Number of S-curve phases (fixed: 7) */
#define CNC_S_CURVE_PHASES      7

#endif /* CNC_CONFIG_H */