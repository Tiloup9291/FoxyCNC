/* =============================================================================
 * planner.h — Path Planner
 * Independent module: only includes common/.
 * Transforms G-code blocks into S-curve 7 phase segments.
 *
 * The planner works in two stages:
 *   1. `planner_plan_block` builds the GEOMETRY of each segment
 *      (points, arcs, length, direction, requested velocity).
 *   2. `planner_finalize` performs the LOOK-AHEAD: calculation of the velocities of
 *      junction, backward/forward feasibility passes, then generation of
 *      S-curve profiles. It is this step which guarantees the continuity of the
 *      velocity between consecutive segments.
 * `planner_plan` connects the two.
 * ============================================================================= */
#ifndef PLANNER_H
#define PLANNER_H

#include "cnc_build_config.h"

#if defined(CNC_HAVE_PLANNER)

#include "gcode_types.h"
#include "cnc_segment.h"
#include "cnc_config.h"

#include <stddef.h>

/* Scheduler configuration.
 *
 * `v_max`, `a_max` and `j_max` are the REAL machine limits: they carry
 * on the NORM of vectors, curvature included. The planner solves the triple
 * (v, a, j) of each segment in a coupled manner to respect them — see the
 * “Coupled Resolution” section of planner.c.
 *
 * `a_lat_max` and `j_lat_max` are no longer necessary: they are now
 * ADDITIONAL and optional ceilings, to voluntarily restrict the
 * velocity on curves beyond what physics imposes. */
typedef struct {
    double v_max;           /* Maximum velocity (mm/s) */
    double a_max;           /* Maximum acceleration, in STANDARD (mm/s²) */
    double j_max;           /* Maximum jerk, in STANDARD (mm/s³) */
    double a_lat_max;       /* OPTIONAL: additional ceiling on
                             * the centripetal acceleration κv² (mm/s²).
                             * <= 0: no additional ceiling — a_max is enough,
                             * the coupled resolution takes care of that. */
    double j_lat_max;       /* OPTIONAL: additional cap on jerk
                             * of ROTATION κ²v³ (mm/s³).
                             * <= 0: no additional ceiling — j_max is enough,
                             * the coupled resolution takes care of that. */

    double a_jump_max;      /* Acceleration step allowed at a junction
                             * Discontinuous CURVATURE (mm/s²).
                             * <= 0: j_max × CNC_DEFAULT_AJUMP_TIME.
                             * v_junction <= sqrt(a_jump_max / |Δκ⃗|). */
    double tool_radius;     /* Tool radius for G41/G42 (mm) */
    double blend_velocity;  /* G64: velocity jump allowed in a corner (mm/s).
                             * The velocity of passage of a corner of angle α is worth
                             * blend_velocity / (2 sin(α/2)). */
} planner_config_t;

/* Current scheduler status (position, mode, compensation) */
typedef struct {
    cnc_point_t pos;        /* Current position (mm) */
    cnc_vec3_t vel;         /* Current velocity (mm/s) */
    int abs_mode;           /* 1 = G90 (absolute), 0 = G91 (relative) */
    int comp_mode;          /* 0 = G40, 1 = G41 (left), 2 = G42 (right) */
    int motion_mode;        /* 0 = G61 (exact stop), 1 = G64 (blending) */
    cnc_plane_t plane;      /* Work plane: G17 (XY, default) / G18 / G19 */
    double feedrate;        /* Current feedrate (mm/s) */
    double accel;           /* Current acceleration (mm/s²), 0 = cfg->a_max */
    double blend_tolerance; /* G64 P path tolerance (mm).
                             * 0 = the programmed path is followed
                             * exactly (no geometric blending).
                             * Memorized here; exploited by blending
                             * of curvature, to come. */
} planner_state_t;

/* Initializes the configuration with default values */
void planner_config_init(planner_config_t *cfg);

/* Initializes the scheduler state */
void planner_state_init(planner_state_t *state);

/* Schedule a list of G-code blocks → list of segments (geometry +
 * look-ahead + S-curve profiles).
 * Returns the number of segments, or -1 if error. */
int planner_plan(const gcode_block_t *blocks, size_t n_blocks,
                 const planner_config_t *cfg,
                 cnc_segment_t *segments, size_t max_segments);

/* Plane a single block from the current state (geometry + profile
 * temporary stop → stop).
 * Returns the number of segments produced (0 if mode only), or -1 if error. */
int planner_plan_block(const gcode_block_t *block,
                       planner_state_t *state,
                       const planner_config_t *cfg,
                       cnc_segment_t *segments, size_t max_segments);

/* Connects the corners with a PAIR OF CLOTHOIDS (G64 P) — see cnc_clothoid.h.
 *
 * For each junction whose two segments carry a tolerance
 * `blend_tolerance` > 0, trims both neighbors and INSERTs two segments of
 * blending. The path becomes continuous in tangent AND in curvature at
 * this place: the two terminals which limited the speed of passage
 * (`blend_velocity` on the tangent jump, `a_jump_max` on the tangent jump
 * curvature) become inoperative, and the velocity is no longer limited only by the
 * physics of the blend itself.
 *
 * To call BETWEEN the geometric construction and `planner_finalize`: the
 * look-ahead should see the final chain.
 *
 * `capacity` is the TOTAL size of the array, `n_segments` the number of segments
 * currently used. Each blended corner consumes two slots
 * additional; if there is no space, the corner is left exact (deterioration
 * graceful, never overflowing).
 *
 * Returns the NEW number of segments, or -1 in case of invalid argument.
 *
 * Without tolerance (G61, or G64 without P), the function does not modify anything and returns
 * `n_segments`: Historical behavior is preserved identically.
 *
 * Phase 1: only the RIGHT↔RIGHT corners are blended. The junctions
 * involving an arc (tangent entry/exit, change of radius, inflection
 * G2↔G3) remain restricted by `a_jump_max`. */
int planner_smooth_corners(cnc_segment_t *segments, size_t n_segments,
                           size_t capacity, const planner_config_t *cfg);

/* Apply the look-ahead on a series of segments already constructed then
 * regenerates S-curve profiles with continuous junction velocities. */
void planner_finalize(cnc_segment_t *segments, size_t n_segments,
                      const planner_config_t *cfg);


/* --- Triplet (v, a, j) resolved from a segment -----------------------------------
 *
 * The three functions below render the COMPONENTS of ONE SAME triplet,
 * resolved jointly. They are not independent: on an arc, the value
 * of v determines what remains of the budget for a, and the pair (v, a) determines
 * what remains for j. Reading them separately only makes sense because they
 * come from the same resolution.
 *
 * Constraints satisfied simultaneously, for a curvature κ:
 *
 *     v <= min(feedrate, v_max)
 *     sqrt(a² + (κv²)²) <= a_max (total acceleration)
 *     sqrt((j + κ²v³)² + (3κav)²) <= j_max (total jerk)
 *
 * plus the feasibility of the S-curve profile over the length of the segment. The triplet
 * retained is the one which minimizes the travel time.
 *
 * The result is stored in the segment (`v_limit`, `a_max`, `j_max`): these
 * calls are therefore cheap after planning, and `seg->j_max` is indeed the
 * value that the interpolator must replay. */

/* Allowable tangential velocity (mm/s). 0 for a break. */
double planner_segment_vel_limit(const cnc_segment_t *seg,
                                 const planner_config_t *cfg);

/* Allowable TANGENTIAL acceleration (mm/s²), centripetal κv² and jerk
 * coupling 3κav being already provisioned. */
double planner_segment_accel_limit(const cnc_segment_t *seg,
                                   const planner_config_t *cfg);

/* Jerk of the admissible S-curve PROFILE (mm/s³), the rotation jerk κ²v³ and the
 * normal component 3κav being already provisioned. */
double planner_segment_jerk_limit(const cnc_segment_t *seg,
                                  const planner_config_t *cfg);


#endif /* CNC_HAVE_PLANNER */

#endif /* PLANNER_H */
