/* =============================================================================
 * cnc_segment.h — S-curve path segment (planner output → interpolator input)
 * Included only if CNC_HAVE_PLANNER or CNC_HAVE_INTERPOLATOR is defined.
 *
 * Important conventions:
 *   - `length` is the total arc length of the segment (mm). The profile
 *     S-curve travels EXACTLY through `length` in `t_total` seconds.
 *   - `dir` is the unit direction (linear segments only).
 *   - `p1` is the exact arrival point: p1[i] == p0[i+1] guarantees
 *     the absence of a position jump between two consecutive segments.
 *   - `a_acc` / `a_dec` are the effective accelerations (>= 0) of the ramps
 *     rising and falling. They may differ; that's why they
 *     are stored separately.
 *   - `arc_dir` follows the G-code convention: +1 = G2 (clockwise), -1 = G3
 *     (counterclockwise). The real angular direction of travel is carried by the
 *     SIGN of `arc_sweep_angle` (negative = clockwise).
 *   - `arc_plane` designates the work plane (G17/G18/G19). The arc is described
 *     in the local frame (u, v, n) of this shot — see cnc_types.h — and
 *     `arc_dn` is the move along the NORMAL n (helix).
 *   - `is_clothoid` marks a BLENDING segment inserted by the planner
 *     (G64 P): its curvature varies linearly along the abscissa
 *     curvilinear. Its complete geometry is carried by `clothoid` — see
 *     cnc_clothoid.h. The three types (straight, arc, clothoid) are exclusive.
 * ============================================================================= */
#ifndef CNC_SEGMENT_H
#define CNC_SEGMENT_H

#include "cnc_build_config.h"

#if defined(CNC_HAVE_PLANNER) || defined(CNC_HAVE_INTERPOLATOR)

#include "cnc_types.h"
#include "cnc_config.h"
#include "cnc_clothoid.h"


/* Path segment with S-curve profile 7 phases */
typedef struct {
    /* --- Temporal profile ----------------------------------------------- */
    double t_phase[CNC_S_CURVE_PHASES]; /* 7 phase durations (s) */
    double t_total;                     /* Total duration of segment(s) */

    /* --- Geometry ---------------------------------------------------------- */
    cnc_point_t p0;         /* Initial position (mm) */
    cnc_point_t p1;         /* Exact final position (mm) */
    cnc_vec3_t dir;         /* Unitary direction (linear segments) */
    double length;          /* Total curvilinear length (mm) */

    /* --- Velocity profile -------------------------------------------------- */
    double v_start;         /* Scalar velocity at start (mm/s, >= 0) */
    double v_end;           /* Scalar velocity at end (mm/s, >= 0) */
    double v_target;        /* Requested velocity (bounded feedrate) (mm/s) */
    double v_limit;         /* ALLOWABLE tangential velocity, result of
                             * coupled resolution (v, a, j) of the planner (mm/s).
                             * 0 = not yet resolved (or paused). This is the terminal
                             * which renders the triple (v_limit, a_max, j_max)
                             * simultaneously compatible with a_max/j_max
                             * machine, curvature and length. */
    double v_max;           /* Effective cruise velocity achieved (mm/s) */
    double a_acc;           /* Effective upward ramp acceleration (mm/s²) */
    double a_dec;           /* Effective acceleration down ramp (mm/s²) */
    double a_max;           /* TANGENTIAL acceleration limit of the segment
                             * (mm/s²) — reduced over an arc to leave the
                             * place for the centripetal and the coupling jerk. */
    double j_max;           /* S-curve profile jerk (mm/s³). It's THIS
                             * value that the interpolator replays: it must
                             * be exactly that with which the durations
                             * phase have been calculated. */


    /* --- Initial vectors (compatibility / diagnosis) --------------------- */
    cnc_vec3_t v0;          /* Initial vector velocity (mm/s) */
    cnc_vec3_t a0;          /* Initial vector acceleration (mm/s²) */
    cnc_vec3_t j;           /* 1 Phase Vector Jerk (mm/s³) */

    /* --- Segment type ----------------------------------------------- */
    int is_arc;             /* 1 = arc (G2/G3), 0 = linear (G0/G1) */
    int is_dwell;           /* 1 = pause (G4) */
    int is_clothoid;        /* 1 = corner blending (G64 P) */

    /* --- Blending by clothoid (if is_clothoid) ------------------------
     * The geometry is ENTIRELY carried by this structure: frame local
     * (origin, e₁, e₂), initial curvature κ₀ and rate of change σ.
     *
     * Invariant: `clothoid.length == length`. Both exist because
     * `length` is the arc length common to ALL segment types
     * (this is what the S-curve profile goes through), while `clothoid.length`
     * belongs to the self-supporting geometry that cnc_clothoid_eval consumes
     * without knowing anything about the segment.
     *
     * The SIGN of κ₀ and σ only makes sense in (e₁, e₂): the same blend
     * described with opposite e₂ would have opposite κ₀ and σ. */
    cnc_clothoid_t clothoid;


    /* --- Arc parameters (if is_arc) --------------------------------------- */
    cnc_point_t arc_center;     /* Center of arc (mm) */
    double arc_radius;          /* Radius (mm) */
    double arc_start_angle;     /* Start angle in (u,v) (rad) */
    double arc_sweep_angle;     /* Total angle swept, signed (rad) */
    double arc_dn;              /* Move along the normal n,
                                 * i.e. helix pitch (mm) */
    int arc_dir;                /* +1 = G2 clockwise, -1 = G3 counterclockwise */
    cnc_plane_t arc_plane;      /* Work plane: G17 / G18 / G19 */

    /* --- Pause (if is_dwell) ------------------------------------------------ */
    double dwell_time;          /* Break duration(s) */

    /* --- Tool radius compensation -------------------------------------- */
    int is_compensated;         /* 1 = path compensated (G41/G42) */
    double comp_offset;         /* Applied tool radius (mm) */

    /* --- Path tolerance -------------------------------------------- */
    double blend_tolerance;     /* Path deviation allowed (G64 P, mm).
                                 * 0 = path followed exactly. */
} cnc_segment_t;

#endif /* CNC_HAVE_PLANNER || CNC_HAVE_INTERPOLATOR */

#endif /* CNC_SEGMENT_H */
