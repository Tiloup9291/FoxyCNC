/* =============================================================================
 * s_curve.h — S-curve 7 phase profile generator
 * Independent module: only includes common/.
 *
 * 7 phase profile (piecewise constant jerk):
 *   1: jerk +J 2: a = +a_acc 3: jerk -J 4: a = 0 (cruise)
 *   5: jerk -J 6: a = -a_dec 7: jerk +J
 *
 * The profile links v_start → v_peak → v_end by traversing EXACTLY `dist`.
 * The acceleration is 0 at the start and end of the segment, which guarantees the
 * continuity C² of the path when we chain the segments.
 * ============================================================================= */
#ifndef S_CURVE_H
#define S_CURVE_H

#include "cnc_build_config.h"

#if defined(CNC_HAVE_PLANNER)

#include "cnc_segment.h"
#include "cnc_config.h"

/* Full S-curve profile */
typedef struct {
    double t_phase[CNC_S_CURVE_PHASES]; /* 7 phase durations (s) */
    double t_total;                     /* Total duration(s) */
    double v_start;                     /* Initial velocity (mm/s) */
    double v_peak;                      /* Cruise velocity reached (mm/s) */
    double v_end;                       /* Final velocity (mm/s) */
    double a_acc;                       /* Rising ramp acceleration (mm/s², >= 0) */
    double a_dec;                       /* Downward ramp acceleration (mm/s², >= 0) */
    double dist;                        /* Distance traveled (mm) */
    int feasible;                       /* 0 if the distance is insufficient */
} s_curve_profile_t;

/* --- Elemental ramps ------------------------------------------------------ */

/* Duration of a ramp of velocity v_a → v_b with a = 0 at both ends.
 * Indicates (if not NULL) t_j (duration of the jerk phases) and t_c (duration of the
 * phase at constant acceleration) as well as a_eff (acceleration reached, >= 0).
 * Returns the total duration of the ramp (s). */
double s_curve_ramp_time(double v_a, double v_b, double a_max, double j_max,
                         double *t_j, double *t_c, double *a_eff);

/* Distance traveled by the ramp v_a → v_b (mm).
 * The average velocity of a symmetrical S ramp is exactly (v_a+v_b)/2. */
double s_curve_ramp_dist(double v_a, double v_b, double a_max, double j_max);

/* Maximum velocity achievable starting from v_a over a distance `dist`
 * (rising ramp), or maximum velocity from which we can slow down
 * up to v_a on `dist` (downward ramp — the relationship is symmetrical). */
double s_curve_max_reachable_vel(double v_a, double dist,
                                 double a_max, double j_max);

/* --- Planning ---------------------------------------------------------- */

/* Calculates the S-curve profile connecting v_start → v_end on `dist`, aiming
 * v_target (bounded by v_max).
 * Returns the total duration (s), or 0 if the parameters are invalid. */
double s_curve_plan(double dist, double v_start, double v_end,
                    double v_target, double v_max,
                    double a_max, double j_max,
                    s_curve_profile_t *out);

/* --- Evaluation of a phase ------------------------------------------------- */

double s_curve_phase_dist(double t, double v_in, double a_in, double j);
double s_curve_phase_vel(double t, double v_in, double a_in, double j);
double s_curve_phase_acc(double t, double a_in, double j);

#endif /* CNC_HAVE_PLANNER */

#endif /* S_CURVE_H */
