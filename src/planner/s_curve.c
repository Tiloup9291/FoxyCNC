/* =============================================================================
 * s_curve.c — S-curve profile generator with dynamic number of phases
 *
 * Principle: a ramp of velocity v_a → v_b with zero acceleration at both
 * ends is a symmetrical acceleration trapezoid. Two consequences
 * used here:
 *
 *   1) dv = |v_b - v_a| = a_eff · (t_j + t_c) with a_eff = J·t_j
 *      - if dv <= a_max²/J: trapezoid degenerated into triangle,
 *                             t_j = sqrt(dv/J), t_c = 0, a_eff = J·t_j
 *      - otherwise: t_j = a_max/J, t_c = dv/a_max - t_j, a_eff = a_max
 *
 *   2) the velocity profile is antisymmetric around the middle of the ramp,
 *      therefore the average velocity is EXACTLY (v_a + v_b)/2 and
 *      d = (v_a + v_b)/2 · T_ramp.
 *
 * This formulation avoids flimsy floating comparisons entirely
 * (v2 < v1, v6 > v5, …) of the previous implementation, which did
 * collapse the effective velocity to half the set point.
 *
 * The number of useful phases is dynamic: a phase of zero duration is
 * simply absent (7, 6, 4 or 2 phases depending on the case).
 * ============================================================================= */
#include "s_curve.h"

#include <math.h>
#include <stddef.h>

/* --- Phase functions ------------------------------------------------------ */

double s_curve_phase_dist(double t, double v_in, double a_in, double j)
{
    return v_in * t + 0.5 * a_in * t * t + (1.0 / 6.0) * j * t * t * t;
}

double s_curve_phase_vel(double t, double v_in, double a_in, double j)
{
    return v_in + a_in * t + 0.5 * j * t * t;
}

double s_curve_phase_acc(double t, double a_in, double j)
{
    return a_in + j * t;
}

/* --- Elemental ramps ------------------------------------------------------ */

double s_curve_ramp_time(double v_a, double v_b, double a_max, double j_max,
                         double *t_j, double *t_c, double *a_eff)
{
    double tj = 0.0, tc = 0.0, ae = 0.0;
    double dv = fabs(v_b - v_a);

    if (a_max > 0.0 && j_max > 0.0 && dv > 0.0) {
        /* Maximum velocity variation of a triangular profile */
        double dv_tri = a_max * a_max / j_max;

        if (dv <= dv_tri) {
            /* Triangle: acceleration does not reach a_max */
            tj = sqrt(dv / j_max);
            ae = j_max * tj;
            tc = 0.0;
        } else {
            /* Trapezoid: level at a_max */
            tj = a_max / j_max;
            ae = a_max;
            tc = dv / a_max - tj;
            if (tc < 0.0)
                tc = 0.0;
        }
    }

    if (t_j)   *t_j = tj;
    if (t_c)   *t_c = tc;
    if (a_eff) *a_eff = ae;

    return 2.0 * tj + tc;
}

double s_curve_ramp_dist(double v_a, double v_b, double a_max, double j_max)
{
    double T = s_curve_ramp_time(v_a, v_b, a_max, j_max, NULL, NULL, NULL);
    return 0.5 * (v_a + v_b) * T;
}

double s_curve_max_reachable_vel(double v_a, double dist,
                                 double a_max, double j_max)
{
    if (dist <= 0.0)
        return v_a;
    if (a_max <= 0.0 || j_max <= 0.0)
        return v_a;

    /* The ramp distance increases strictly with v_b (for v_b >= v_a >= 0),
     * we can therefore invert by dichotomy. First search for an upper limit. */
    double lo = v_a;
    double hi = (v_a > 1.0) ? 2.0 * v_a : 1.0;
    int i;

    for (i = 0; i < 200 && s_curve_ramp_dist(v_a, hi, a_max, j_max) < dist; i++) {
        lo = hi;
        hi *= 2.0;
    }

    for (i = 0; i < 80; i++) {
        double mid = 0.5 * (lo + hi);
        if (s_curve_ramp_dist(v_a, mid, a_max, j_max) > dist)
            hi = mid;
        else
            lo = mid;
    }

    return lo;
}

/* --- Planning ---------------------------------------------------------- */

/* Total distance of ascending + descending ramps for peak velocity */
static double ramps_dist(double v_start, double v_peak, double v_end,
                         double a_max, double j_max)
{
    return s_curve_ramp_dist(v_start, v_peak, a_max, j_max)
         + s_curve_ramp_dist(v_peak, v_end, a_max, j_max);
}

double s_curve_plan(double dist, double v_start, double v_end,
                    double v_target, double v_max,
                    double a_max, double j_max,
                    s_curve_profile_t *out)
{
    int i;

    if (!out)
        return 0.0;

    for (i = 0; i < CNC_S_CURVE_PHASES; i++)
        out->t_phase[i] = 0.0;
    out->t_total = 0.0;
    out->v_start = v_start;
    out->v_peak = 0.0;
    out->v_end = v_end;
    out->a_acc = 0.0;
    out->a_dec = 0.0;
    out->dist = 0.0;
    out->feasible = 1;

    /* Parameter validation */
    if (dist <= 0.0 || v_max <= 0.0 || a_max <= 0.0 || j_max <= 0.0)
        return 0.0;
    if (v_start < 0.0) v_start = 0.0;
    if (v_end < 0.0)   v_end = 0.0;

    /* Velocity terminals */
    if (v_target > v_max) v_target = v_max;
    if (v_start > v_max)  v_start = v_max;
    if (v_end > v_max)    v_end = v_max;
    if (v_target <= 0.0)  v_target = v_max;

    /* The peak velocity cannot be lower than the imposed velocities
     * at the ends of the segment. */
    double v_floor = (v_start > v_end) ? v_start : v_end;
    double v_peak = (v_target > v_floor) ? v_target : v_floor;

    /* Minimum distance imposed by the velocities at the ends */
    double d_min = ramps_dist(v_start, v_floor, v_end, a_max, j_max);

    if (d_min > dist) {
        /* Segment too short to connect v_start to v_end while respecting a/j:
         * the planner’s look-ahead should prevent this from happening. We report it and we
         * uses the shortest profile possible. */
        out->feasible = 0;
        v_peak = v_floor;
    } else if (ramps_dist(v_start, v_peak, v_end, a_max, j_max) > dist) {
        /* Insufficient distance to reach v_target: dichotomy on the
         * peak velocity. The distance of the ramps increases in v_peak. */
        double lo = v_floor;
        double hi = v_peak;

        for (i = 0; i < 80; i++) {
            double mid = 0.5 * (lo + hi);
            if (ramps_dist(v_start, mid, v_end, a_max, j_max) > dist)
                hi = mid;
            else
                lo = mid;
        }
        v_peak = lo;
    }

    /* Ramp durations with the retained peak velocity */
    double tj_a, tc_a, a_acc;
    double tj_d, tc_d, a_dec;
    s_curve_ramp_time(v_start, v_peak, a_max, j_max, &tj_a, &tc_a, &a_acc);
    s_curve_ramp_time(v_peak, v_end, a_max, j_max, &tj_d, &tc_d, &a_dec);

    double d_acc = 0.5 * (v_start + v_peak) * (2.0 * tj_a + tc_a);
    double d_dec = 0.5 * (v_peak + v_end) * (2.0 * tj_d + tc_d);

    /* 4 phase: cruise — absorbs the remaining distance exactly */
    double d_cruise = dist - d_acc - d_dec;
    if (d_cruise < 0.0)
        d_cruise = 0.0;
    double t_cruise = (v_peak > 0.0) ? d_cruise / v_peak : 0.0;

    out->t_phase[0] = tj_a;
    out->t_phase[1] = tc_a;
    out->t_phase[2] = tj_a;
    out->t_phase[3] = t_cruise;
    out->t_phase[4] = tj_d;
    out->t_phase[5] = tc_d;
    out->t_phase[6] = tj_d;

    out->t_total = 0.0;
    for (i = 0; i < CNC_S_CURVE_PHASES; i++)
        out->t_total += out->t_phase[i];

    out->v_start = v_start;
    out->v_peak = v_peak;
    out->v_end = v_end;
    out->a_acc = a_acc;
    out->a_dec = a_dec;
    out->dist = d_acc + d_cruise + d_dec;

    return out->t_total;
}
