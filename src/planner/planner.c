/* =============================================================================
 * planner.c — Path Planner Implementation
 * Transforms G-code blocks into S-curve 7 phase segments.
 *
 * Steps:
 *   1. Geometry: one segment per movement block (line, arc, pause).
 *                    p1[i] == p0[i+1] by construction → no jump possible.
 *   2. Look-ahead: junction velocities, lateral acceleration limit on
 *                    the arcs, rear passes then front of feasibility.
 *   3. Profiles: S-curve v_start → v_peak → v_end on the exact length.
 * ============================================================================= */
#include "planner.h"
#include "s_curve.h"
#include "tool_comp.h"
#include "cnc_math.h"
#include "cnc_clothoid.h"


#include <math.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Tolerance threshold on the geometry of the arcs (mm) */
#define ARC_RADIUS_TOL 1e-6

/* --- Initialization --------------------------------------------------------- */

void planner_config_init(planner_config_t *cfg)
{
    cfg->v_max = CNC_DEFAULT_VMAX;
    cfg->a_max = CNC_DEFAULT_AMAX;
    cfg->j_max = CNC_DEFAULT_JMAX;
    cfg->a_lat_max = 0.0;   /* 0 => no additional side ceiling:
                             * a_max is enough (coupled resolution) */
    cfg->j_lat_max = 0.0;   /* 0 => no additional rotation cap:
                             * j_max is enough (coupled resolution) */

    cfg->a_jump_max = 0.0;  /* 0 => j_max × CNC_DEFAULT_AJUMP_TIME */
    cfg->tool_radius = CNC_DEFAULT_TOOL_RADIUS;
    cfg->blend_velocity = CNC_DEFAULT_BLEND_VELOCITY;
}

void planner_state_init(planner_state_t *state)
{
    memset(state, 0, sizeof(*state));
    state->abs_mode = 1;        /* G90 by default */
    state->comp_mode = 0;       /* G40 by default */
    state->motion_mode = 0;     /* G61 by default */
    state->plane = CNC_PLANE_XY; /* G17 by default */
    state->feedrate = CNC_DEFAULT_VMAX;
    state->accel = 0.0;         /* 0 => cfg->a_max */
    state->blend_tolerance = 0.0; /* exact path */
}

/* --- Utilities ------------------------------------------------------------ */

static double clamp_min(double v, double lo)
{
    return (v < lo) ? lo : v;
}

static double dmin(double a, double b)
{
    return (a < b) ? a : b;
}

/* Unit tangent of input (at_end = 0) or output (at_end = 1).
 * For an arc, it is calculated in the frame (u, v, n) of the active plane then
 * expressed in the machine frame — a single code for G17, G18 and G19. */
static void segment_tangent(const cnc_segment_t *seg, int at_end,
                            cnc_vec3_t *out)
{
    out->x = 0.0;
    out->y = 0.0;
    out->z = 0.0;

    if (seg->is_dwell || seg->length <= 0.0)
        return;

    /* Blend clothoid: the tangent is analytical (no quadrature) */
    if (seg->is_clothoid) {
        cnc_clothoid_tangent(&seg->clothoid,
                             at_end ? seg->clothoid.length : 0.0, out);
        return;
    }

    if (!seg->is_arc) {
        *out = seg->dir;
        return;
    }

    int au, av, an;

    cnc_plane_axes(seg->arc_plane, &au, &av, &an);

    /* k = d(angle)/ds (signed), hn = helix slope along the normal.
     * (r·k)² + hn² = 1, so the tangent is unitary. */
    double k = seg->arc_sweep_angle / seg->length;
    double hn = seg->arc_dn / seg->length;
    double ang = seg->arc_start_angle + (at_end ? seg->arc_sweep_angle : 0.0);

    cnc_vec_set(out, au, -sin(ang) * seg->arc_radius * k);
    cnc_vec_set(out, av,  cos(ang) * seg->arc_radius * k);
    cnc_vec_set(out, an,  hn);
}

/* Acceleration step allowed at a junction of discontinuous curvature.

 * Calibrated on the JERK (and not on a_max): this is the acceleration that the machine
 * would produce CNC_DEFAULT_AJUMP_TIME seconds at its maximum jerk. */
static double cfg_a_jump(const planner_config_t *cfg)
{
    return (cfg->a_jump_max > 0.0)
         ? cfg->a_jump_max
         : cfg->j_max * CNC_DEFAULT_AJUMP_TIME;
}

/* Curvature of a segment (1/mm): 0 for a straight line, r·k² for an arc.
 * For a plane arc, k = 1/r and the curvature is therefore 1/r; on a
 * helix, the axial component reduces it.
 *
 * On a CLOTHOID, the curvature varies along the segment: we make the most
 * large, |κ|max. The coupled resolution thus has ONE valid limit
 * everywhere in the segment. It's conservative (the ends of the blend
 * could go faster) but it is the only option compatible with the
 * contract of the stored triplet: only one value of `seg->j_max` must be
 * replayable by the interpolator over the entire segment. */
static double segment_curvature(const cnc_segment_t *seg)
{
    if (seg->is_dwell || seg->length <= 0.0)
        return 0.0;

    if (seg->is_clothoid)
        return cnc_clothoid_max_curvature(&seg->clothoid);

    if (!seg->is_arc)
        return 0.0;
    if (seg->arc_radius <= 0.0)
        return 0.0;

    double k = fabs(seg->arc_sweep_angle) / seg->length;
    return seg->arc_radius * k * k;
}

/* Rate of VARIATION of curvature |dκ/ds| (1/mm²).
 *
 * Zero on a straight line and on an arc (constant κ), non-zero on a clothoid.
 * It is the magnitude which introduces the NORMAL jerk term σv³: unlike
 * to other contributions, it depends neither on a nor on the profile, only on the
 * geometry and velocity. It therefore imposes the hard bound v <= (j_max/σ)^⅓. */
static double segment_sigma(const cnc_segment_t *seg)
{
    if (seg->is_dwell || seg->length <= 0.0)
        return 0.0;
    if (!seg->is_clothoid)
        return 0.0;

    return fabs(seg->clothoid.sigma);
}


/* Curvature vector κ⃗ at the input (at_end = 0) or at the output (at_end = 1)
 * of a segment: standard = curvature (1/mm), direction = towards the center.
 *
 * The normal acceleration is a⃗ₙ = v²·κ⃗. It is therefore this vector, and not the
 * single tangent, which determines the acceleration jump at a junction.
 *
 *   - right / pause: κ⃗ = 0
 *   - plane arc: |κ⃗| = 1/r
 *   - helix: |κ⃗| = r·k² < 1/r (k = dθ/ds), the curvature is reduced
 *                      by the axial component of the move
 *   - clothoid: |κ⃗| = |κ₀| at the entrance, |κ₀ + σL| at the exit
 *
 * On a clothoid we clearly show the LOCAL curvature at the end concerned,
 * and not |κ|max as `segment_curvature` does. Distinction is the heart
 * gain: a blend sized from κ = 0 presents exactly the
 * same curvature as the line which precedes it, therefore |Δκ⃗| = 0, therefore NONE
 * limitation of the passage velocity by `a_jump_max`. Use |κ|max here
 * would have made the blend as restrained as the lively corner it replaced. */
static void segment_curvature_vector(const cnc_segment_t *seg, int at_end,
                                     cnc_vec3_t *kv)
{
    kv->x = 0.0;
    kv->y = 0.0;
    kv->z = 0.0;

    if (seg->is_dwell || seg->length <= 0.0)
        return;

    if (seg->is_clothoid) {
        cnc_clothoid_curvature_vector(&seg->clothoid,
                                      at_end ? seg->clothoid.length : 0.0, kv);
        return;
    }

    if (!seg->is_arc)
        return;
    if (seg->arc_radius <= 0.0)
        return;

    int au, av, an;

    cnc_plane_axes(seg->arc_plane, &au, &av, &an);

    double k = seg->arc_sweep_angle / seg->length;   /* dθ/ds, signed */
    double ang = seg->arc_start_angle + (at_end ? seg->arc_sweep_angle : 0.0);
    double curv = seg->arc_radius * k * k;           /* |κ⃗| >= 0 */

    /* Directed from the current point TOWARDS the center: -(cos ang, sin ang) */
    cnc_vec_set(kv, au, -cos(ang) * curv);
    cnc_vec_set(kv, av, -sin(ang) * curv);
    cnc_vec_set(kv, an, 0.0);
}

/* Applies the calculated S-curve profile to the segment */
static void segment_apply_profile(cnc_segment_t *seg,
                                  const s_curve_profile_t *prof)
{
    memcpy(seg->t_phase, prof->t_phase, sizeof(seg->t_phase));
    seg->t_total = prof->t_total;
    seg->v_start = prof->v_start;
    seg->v_end = prof->v_end;
    seg->v_max = prof->v_peak;
    seg->a_acc = prof->a_acc;
    seg->a_dec = prof->a_dec;

    /* Initial vectors (diagnosis / compatibility): the initial velocity
     * is carried by the entry tangent of the segment. */
    cnc_vec3_t tin;
    segment_tangent(seg, 0, &tin);

    seg->v0.x = tin.x * prof->v_start;
    seg->v0.y = tin.y * prof->v_start;
    seg->v0.z = tin.z * prof->v_start;
    seg->a0.x = 0.0;
    seg->a0.y = 0.0;
    seg->a0.z = 0.0;
    seg->j.x = tin.x * seg->j_max;
    seg->j.y = tin.y * seg->j_max;
    seg->j.z = tin.z * seg->j_max;
}

/* Solves and stores the triplet (v, a, j) of the segment — defined below */
static void segment_resolve_limits(cnc_segment_t *seg,
                                   const planner_config_t *cfg);

/* Regenerates the profile of a segment for given junction velocities */
static void segment_plan_profile(cnc_segment_t *seg,
                                 double v_start, double v_end,
                                 const planner_config_t *cfg)
{
    if (seg->is_dwell) {

        /* Pause: no movement phase, the duration is carried by phase 1 */
        memset(seg->t_phase, 0, sizeof(seg->t_phase));
        seg->t_phase[0] = seg->dwell_time;
        seg->t_total = seg->dwell_time;
        seg->v_start = 0.0;
        seg->v_end = 0.0;
        seg->v_max = 0.0;
        seg->a_acc = 0.0;
        seg->a_dec = 0.0;
        return;
    }

    /* Coupled resolution (v, a, j), stored in the segment. Essential
     * BEFORE planning: the profile and the interpolator must share
     * exactly the same jerk (`seg->j_max`). */
    segment_resolve_limits(seg, cfg);

    double v_lim = planner_segment_vel_limit(seg, cfg);
    double a_lim = planner_segment_accel_limit(seg, cfg);
    double j_lim = planner_segment_jerk_limit(seg, cfg);
    s_curve_profile_t prof;


    s_curve_plan(seg->length, v_start, v_end, v_lim, v_lim,
                 a_lim, j_lim, &prof);

    /* Safety net: if the profile remains unfeasible (the distance is not enough
     * not to connect v_start to v_end respecting a and j), we fold the two
     * velocities until it becomes. Without this, the profile would browse
     * more than `length` and the interpolator would produce a discontinuity at
     * middle of the segment. The iterative look-ahead makes this case very rare, but it
     * costs nothing to guarantee it here too. */
    int guard;
    for (guard = 0; guard < 40 && !prof.feasible; guard++) {
        v_start *= 0.8;
        v_end *= 0.8;
        if (v_start < 1e-6) v_start = 0.0;
        if (v_end < 1e-6)   v_end = 0.0;

        s_curve_plan(seg->length, v_start, v_end, v_lim, v_lim,
                     a_lim, j_lim, &prof);

        if (v_start == 0.0 && v_end == 0.0)
            break;
    }

    segment_apply_profile(seg, &prof);
}

/* --- Coupled resolution (v, a, j) --------------------------------------------
 *
 * On a path of curvature κ traveled at the tangential velocity v with
 * a tangential acceleration a and a jerk of profile j, the exact derivatives
 * of the position are worth:
 *
 *     a⃗ = a·T⃗ + κv²·N⃗ → |a⃗|² = a² + (κv²)²
 *     j⃗ = (j − κ²v³)·T⃗ + 3κav·N⃗ → |j⃗|² = (j ∓ κ²v³)² + (3κav)²
 *
 * The three quantities are therefore COUPLED: we cannot choose v then
 * check a, then check j. The triple (v, a, j) must be solved together
 * under the constraints
 *
 *     v <= v_max, |a⃗| <= a_max, |j⃗| <= j_max
 *
 * and the S-curve profile must also fit within the LENGTH of the segment.
 * Two hard limits result immediately, independently of any sharing
 * budget:
 *
 *     κv² <= a_max → v <= sqrt(a_max / κ) (the centripetal only)
 *     κ²v³ <= j_max → v <= (j_max / κ²)^(1/3) (rotation only)
 *
 * The second is the terminal that was missing: at CONSTANT velocity on an arc, the
 * centripetal vector rotates and alone produces a jerk κ²v³. No adjustment
 * of the profile cannot compensate for it.
 *
 * These limits reached, there is NOTHING left for the tangential dynamics
 * (a = 0, j = 0): the segment becomes intratransversable as soon as it is necessary to change
 * velocity. We must therefore go back - and the criterion which says how much TIME is:
 * we retain the v which minimizes the duration of the segment's journey, the acceleration
 * and the residual jerk being those induced by this v. Too fast ⇒ a and j
 * collapse and the ramps drag on; too slowly ⇒ cruising
 * drags on. The optimum is interior, and it depends on the available length.
 * ------------------------------------------------------------------------- */

/* TANGENTIAL budgets remaining available at velocity v on a curvature
 * `curv` whose rate of variation is `sigma` = |dκ/ds|.
 *
 * `theta` ∈ ]0,1[ is the part of the jerk budget allocated to the component
 * NORMAL (3κav + σv³); the rest limits the jerk of the profile. Returns 0/0 if the
 * velocity is already untenable.
 *
 * The term σv³ is that of the CLOTHOID. It stands out from all the others:
 * it depends neither on a nor on the profile, only on geometry and v. It's
 * an INCOMPRESSIBLE levy on the normal budget, to be deducted BEFORE
 * calculate the admissible acceleration. Forgetting it would be like planning a
 * profile whose interpolator would produce a jerk greater than j_max — the
 * exact signature of the bug that caused both attempts to fail
 * previous jerk restraints on curves. */
static void curve_budgets(double curv, double sigma, double v, double theta,
                          double a_max, double j_max,
                          double *a_tan, double *j_tan)
{
    *a_tan = 0.0;
    *j_tan = 0.0;

    if (v <= 0.0 || a_max <= 0.0 || j_max <= 0.0)
        return;
    if (curv <= 0.0 && sigma <= 0.0)
        return;   /* right: the case is handled without going through here */

    double v2 = v * v;
    double v3 = v2 * v;

    double a_cent = curv * v2;                /* centripetal acceleration */
    double j_rot  = curv * curv * v3;         /* frame rotation jerk */
    double j_var  = sigma * v3;               /* curvature VARIATION jerk */

    /* (1) |a⃗|² = a² + a_cent² <= a_max² */
    double a_room = a_max * a_max - a_cent * a_cent;
    if (a_room <= 0.0)
        return;
    double a = sqrt(a_room);

    /* (2) |j⃗|² = (j + j_rot)² + (3κav + σv³)² <= j_max².
     * The worst sign is retained: in phases 3 and 5 the jerk of the profile is
     * negative while the rotation remains positive, the two add together
     * absolute value. */
    double j_room = j_max * j_max - j_rot * j_rot;
    if (j_room <= 0.0)
        return;   /* the rotation already consumes all the jerk: v too high */

    /* Budget allocated to the NORMAL component of the jerk, of which σv³ is already
     * deduced: only the difference remains for the term 3κav. */
    double j_norm_budget = theta * sqrt(j_room);
    if (j_var >= j_norm_budget)
        return;   /* the only variation in curvature saturates: v too high */

    double denom = 3.0 * curv * v;
    if (denom > 1e-12) {
        double a_j = (j_norm_budget - j_var) / denom;
        if (a_j < a)
            a = a_j;
    }

    /* Remaining profile jerk, once the normal portion is consumed */
    double j_norm = 3.0 * curv * a * v + j_var;
    double j_left = j_max * j_max - j_norm * j_norm;
    if (j_left <= 0.0)
        return;

    double j = sqrt(j_left) - j_rot;
    if (j <= 0.0)
        return;

    *a_tan = a;
    *j_tan = j;
}


/* Duration of journey of a length L, at the stop at both ends, with a
 * targeted cruising velocity v and the limits (a, j). This is the function
 * objective: it captures at once the available length, a and j. */
static double traverse_time(double L, double v, double a, double j)
{
    if (L <= 0.0)
        return 0.0;
    if (v <= 0.0 || a <= 0.0 || j <= 0.0)
        return HUGE_VAL;

    double t_ramp = s_curve_ramp_time(0.0, v, a, j, NULL, NULL, NULL);
    double d_ramp = 0.5 * v * t_ramp;   /* average velocity = (0+v)/2, exact */

    if (2.0 * d_ramp <= L)
        return 2.0 * t_ramp + (L - 2.0 * d_ramp) / v;

    /* The length does not allow v to be reached: dichotomy on the crest.
     * The distance of the two ramps is v_peak · T_ramp(v_peak), increasing. */
    double lo = 0.0, hi = v;
    int i;
    for (i = 0; i < 40; i++) {
        double mid = 0.5 * (lo + hi);
        double tm = s_curve_ramp_time(0.0, mid, a, j, NULL, NULL, NULL);
        if (mid * tm > L)
            hi = mid;
        else
            lo = mid;
    }
    if (lo <= 0.0)
        return HUGE_VAL;

    return 2.0 * s_curve_ramp_time(0.0, lo, a, j, NULL, NULL, NULL);
}

/* Solves the triple (v, a, j) of a segment. Do NOT modify the segment:
 * fields `v_target`, `a_max` and `j_max` are read as the REQUEST (feedrate,
 * argument E, j machine). */
static void segment_solve_limits(const cnc_segment_t *seg,
                                 const planner_config_t *cfg,
                                 double *v_out, double *a_out, double *j_out)
{
    double v_req = (seg->v_target > 0.0) ? dmin(seg->v_target, cfg->v_max)
                                         : cfg->v_max;
    double a_req = (seg->a_max > 0.0) ? dmin(seg->a_max, cfg->a_max)
                                      : cfg->a_max;
    double j_req = (seg->j_max > 0.0) ? dmin(seg->j_max, cfg->j_max)
                                      : cfg->j_max;

    *v_out = v_req;
    *a_out = a_req;
    *j_out = j_req;

    if (seg->is_dwell || seg->length <= 0.0) {
        *v_out = 0.0;
        return;
    }

    double curv = segment_curvature(seg);
    double sigma = segment_sigma(seg);

    if (curv <= 0.0 && sigma <= 0.0)
        return;   /* right: no coupling, machine limits apply */

    /* --- Hard bounds of geometry -------------------------------------- */
    double v_hi = v_req;

    if (curv > 0.0) {
        v_hi = dmin(v_hi, sqrt(cfg->a_max / curv));            /* κv² <= a_max */
        v_hi = dmin(v_hi, cbrt(cfg->j_max / (curv * curv)));   /* κ²v³ <= j_max */
    }

    /* Hard terminal CLEAN to the clothoid: the only variation in curvature produced
     * a normal jerk σv³, which no profile adjustment can compensate for.
     *
     *     σv³ <= j_max → v <= (j_max/σ)^⅓
     *
     * This is the counterpart of blending: σ = α/L², so one blend two
     * times shorter (tolerance halved) quadruples σ and divides this
     * bound by ∛4 ≈ 1,6. Too tight a tolerance is therefore counterproductive
     * — the blend exists, but you have to go through it slowly. */
    if (sigma > 0.0)
        v_hi = dmin(v_hi, cbrt(cfg->j_max / sigma));

    /* Optional user caps (backward compatibility) */
    if (cfg->a_lat_max > 0.0 && curv > 0.0)
        v_hi = dmin(v_hi, sqrt(cfg->a_lat_max / curv));
    if (cfg->j_lat_max > 0.0) {
        if (curv > 0.0)
            v_hi = dmin(v_hi, cbrt(cfg->j_lat_max / (curv * curv)));
        if (sigma > 0.0)
            v_hi = dmin(v_hi, cbrt(cfg->j_lat_max / sigma));
    }


    if (v_hi <= 0.0) {
        *v_out = 0.0;
        *a_out = 0.0;
        *j_out = 0.0;
        return;
    }

    /* --- Case of BLEND: maximize velocity, not minimize time -----
     *
     * For an arc, the objective function is the travel time of the segment
     * TAKEN ISOLEMENT (stop → stop). This is a good criterion for a bow, which is
     * a portion of path in its own right where the machine may have to
     * change velocity.
     *
     * For a corner blend, this is the BAD criterion, and for one reason
     * background: a blend is not a portion of path, it is a point of
     * PASSAGE. It is short by construction (a few tenths of a millimeter)
     * and crossed on a CRUISE — never from the hitchhike. Minimize your time
     * stop → stop makes you choose a low velocity, because over a distance
     * so short the ramps dominate everything. We would then obtain a blend
     * SLOWER than the lively corner it replaces: the opposite of the desired goal.
     *
     * The correct criterion is therefore: the greatest velocity compatible with the
     * geometry, keeping from the tangential budget only what is necessary so that
     * the look-ahead can blend the neighbors' banisters. `a` and `j` are
     * decreasing in v (each geometric term increases in v), therefore the predicate
     * “at least FRAC of the budget remains” is monotonous: a dichotomy
     * converges to the largest admissible v. */
    if (seg->is_clothoid) {
        /* Budget floors: intentionally LOW, and they need to be.
         *
         * A blend is crossed at almost constant velocity: it does not need
         * tangential acceleration. Require a large fraction of a_max
         * would reduce the speed of passage for a budget that would not be used
         * to nothing — and we would fall back on a blend slower than the corner.
         * These floors only serve to guarantee a NON-DEGENERATED profile (a and j
         * strictly positive), necessary condition for the look-ahead
         * can connect slightly different velocities on both sides. */
        const double FRAC_A = 0.02;
        const double FRAC_J = 0.05;
        double lo = 0.0, hi = v_hi;
        double keep_v = 0.0, keep_a = 0.0, keep_j = 0.0;
        int it;

        for (it = 0; it < 60; it++) {
            double mid = 0.5 * (lo + hi);
            double a, j;

            curve_budgets(curv, sigma, mid, 0.60, cfg->a_max, cfg->j_max,
                          &a, &j);
            if (a > a_req) a = a_req;
            if (j > j_req) j = j_req;

            if (a >= FRAC_A * a_req && j >= FRAC_J * j_req) {
                lo = mid;           /* admissible: we can go faster */
                keep_v = mid;
                keep_a = a;
                keep_j = j;
            } else {
                hi = mid;           /* too fast: nothing left for the ramps */
            }
        }


        if (keep_v > 0.0 && keep_a > 0.0 && keep_j > 0.0) {
            *v_out = keep_v;
            *a_out = keep_a;
            *j_out = keep_j;
            return;
        }
        /* otherwise: we fall back on the general minimization below */
    }

    /* --- Minimization of time on (v, theta) ------------------------------
     * theta adjusts the sharing of the jerk budget between the normal component
     * (3κav, therefore the acceleration) and the tangential component (the profile).
     * We scan a few values and, for each, we look for the optimal v by
     * golden section. The ends of the interval are evaluated explicitly
     * so that the monotonic case (long segment: the optimum is v_hi) renders
     * EXACTLY v_hi and not an approximation. */
    static const double THETA[] = { 0.30, 0.45, 0.60, 0.75, 0.88 };
    const int N_THETA = (int)(sizeof(THETA) / sizeof(THETA[0]));
    const double GR = 0.6180339887498949;   /* 1/φ */

    double best_t = HUGE_VAL, best_v = 0.0, best_a = 0.0, best_j = 0.0;
    int ti;

    for (ti = 0; ti < N_THETA; ti++) {
        double theta = THETA[ti];
        double lo = 1e-4 * v_hi;
        double hi = v_hi;
        double c, d, fc, fd, a_tmp, j_tmp, t_tmp;
        int it;

        /* Free macro: small manual lambda */
        #define TRY(vv, tt)                                                   \
            do {                                                              \
                curve_budgets(curv, sigma, (vv), theta,                       \
                              cfg->a_max, cfg->j_max,                         \
                              &a_tmp, &j_tmp);                                \
                if (a_tmp > a_req) a_tmp = a_req;                             \
                if (j_tmp > j_req) j_tmp = j_req;                             \
                (tt) = traverse_time(seg->length, (vv), a_tmp, j_tmp);        \
                if ((tt) < best_t) {                                          \
                    best_t = (tt);                                            \
                    best_v = (vv);                                            \
                    best_a = a_tmp;                                           \
                    best_j = j_tmp;                                           \
                }                                                             \
            } while (0)

        TRY(lo, t_tmp);
        TRY(hi, t_tmp);

        c = hi - GR * (hi - lo);
        d = lo + GR * (hi - lo);
        TRY(c, fc);
        TRY(d, fd);

        for (it = 0; it < 48 && (hi - lo) > 1e-10 * v_hi; it++) {
            if (fc <= fd) {
                hi = d;
                d = c;
                fd = fc;
                c = hi - GR * (hi - lo);
                TRY(c, fc);
            } else {
                lo = c;
                c = d;
                fc = fd;
                d = lo + GR * (hi - lo);
                TRY(d, fd);
            }
        }
        #undef TRY
    }

    /* Net: no velocity produced an exploitable budget (curvature
     * extreme). We go backwards until we find a non-degenerate triplet. */
    if (best_v <= 0.0 || best_a <= 0.0 || best_j <= 0.0) {
        int f;
        for (f = 19; f >= 1; f--) {
            double v = v_hi * (double)f / 20.0;
            double a, j;
            curve_budgets(curv, sigma, v, 0.60, cfg->a_max, cfg->j_max, &a, &j);

            if (a > a_req) a = a_req;
            if (j > j_req) j = j_req;
            if (a > 0.0 && j > 0.0) {
                best_v = v;
                best_a = a;
                best_j = j;
                break;
            }
        }
    }

    if (best_v <= 0.0) {
        /* Last resort: tiny velocity, machine dynamics.
         * Better a very slow segment than an infeasible segment. */
        best_v = 1e-3 * v_hi;
        best_a = a_req;
        best_j = j_req;
    }

    *v_out = best_v;
    *a_out = best_a;
    *j_out = best_j;
}

/* Solves and MEMORIZES the limits in the segment.
 *
 * Memorization is essential for two reasons:
 *   - `seg->j_max` is the value that the INTERPOLATOR replays to reconstruct
 *     the phases. If the profile is calculated with a jerk and replayed with a
 *     otherwise, the acceleration becomes discontinuous and the distance traveled does not
 *     is worth more `length`: the arc length is clipped and we obtain
 *     a discontinuity IN THE MIDDLE of the segment. This was the cause of the attempts
 *     previous ones that “made” the problem worse.
 *   - the look-ahead iterates: the limits must remain CONSTANT for one pass
 *     to the other, otherwise the fixed point is no longer monotonous and can oscillate.
 *
 * The operation is idempotent: `v_limit > 0` signals a segment already resolved. */
static void segment_resolve_limits(cnc_segment_t *seg,
                                   const planner_config_t *cfg)
{
    if (!seg || !cfg)
        return;
    if (seg->is_dwell || seg->length <= 0.0) {
        seg->v_limit = 0.0;
        return;
    }
    if (seg->v_limit > 0.0)
        return;   /* already resolved */

    double v, a, j;
    segment_solve_limits(seg, cfg, &v, &a, &j);

    seg->v_limit = v;
    seg->a_max = a;
    seg->j_max = j;
}

/* --- Velocity limits ------------------------------------------------------ */

double planner_segment_vel_limit(const cnc_segment_t *seg,
                                 const planner_config_t *cfg)
{
    if (!seg || !cfg)
        return 0.0;
    if (seg->is_dwell || seg->length <= 0.0)
        return 0.0;
    if (seg->v_limit > 0.0)
        return seg->v_limit;

    double v, a, j;
    segment_solve_limits(seg, cfg, &v, &a, &j);
    return v;
}

double planner_segment_accel_limit(const cnc_segment_t *seg,
                                   const planner_config_t *cfg)
{
    if (!seg || !cfg)
        return 0.0;
    if (seg->v_limit > 0.0)
        return seg->a_max;
    if (seg->is_dwell || seg->length <= 0.0)
        return (seg->a_max > 0.0) ? dmin(seg->a_max, cfg->a_max) : cfg->a_max;

    double v, a, j;
    segment_solve_limits(seg, cfg, &v, &a, &j);
    return a;
}

double planner_segment_jerk_limit(const cnc_segment_t *seg,
                                  const planner_config_t *cfg)
{
    if (!seg || !cfg)
        return 0.0;
    if (seg->v_limit > 0.0)
        return seg->j_max;
    if (seg->is_dwell || seg->length <= 0.0)
        return (seg->j_max > 0.0) ? dmin(seg->j_max, cfg->j_max) : cfg->j_max;

    double v, a, j;
    segment_solve_limits(seg, cfg, &v, &a, &j);
    return j;
}



/* --- Construction of segments ---------------------------------------------- */

/* Creates a linear segment (geometry only) */
static int make_linear_segment(const cnc_point_t *p0, const cnc_point_t *p1,
                               double v_target, double a_max, double j_max,
                               cnc_segment_t *seg)
{
    memset(seg, 0, sizeof(*seg));

    double dist = cnc_point_distance(p0, p1);
    if (dist < CNC_EPSILON)
        return 0;  /* no move */

    cnc_vec3_t dir;
    cnc_point_sub(p1, p0, &dir);
    if (!cnc_vec_normalize(&dir, &dir))
        return 0;

    seg->p0 = *p0;
    seg->p1 = *p1;
    seg->dir = dir;
    seg->length = dist;
    seg->v_target = v_target;
    seg->a_max = a_max;
    seg->j_max = j_max;
    seg->is_arc = 0;
    seg->is_dwell = 0;

    return 1;
}

/* Creates an arc segment (geometry only).
 * `sweep` is signed: negative = clockwise (G2), positive = counterclockwise (G3),
 * the angle being measured in the plane (u, v) of `plane`.
 * `dn` is the move along the normal of the plane: it is he who makes
 * the helical arc. */
static int make_arc_segment(const cnc_point_t *p0, const cnc_point_t *p1,
                            const cnc_point_t *center, double radius,
                            double start_angle, double sweep, double dn,
                            int arc_dir, cnc_plane_t plane,
                            double v_target, double a_max, double j_max,
                            cnc_segment_t *seg)
{
    memset(seg, 0, sizeof(*seg));

    double arc_len = radius * fabs(sweep);
    /* Real curvilinear length of the helix (and not of its projection) */
    double length = sqrt(arc_len * arc_len + dn * dn);
    if (length < CNC_EPSILON)
        return 0;

    seg->p0 = *p0;
    seg->p1 = *p1;
    seg->length = length;
    seg->v_target = v_target;
    seg->a_max = a_max;
    seg->j_max = j_max;
    seg->is_arc = 1;
    seg->is_dwell = 0;
    seg->arc_center = *center;
    seg->arc_radius = radius;
    seg->arc_start_angle = start_angle;
    seg->arc_sweep_angle = sweep;
    seg->arc_dn = dn;
    seg->arc_dir = arc_dir;
    seg->arc_plane = plane;

    /* Average direction (useful for diagnosis) */
    cnc_vec3_t d;
    cnc_point_sub(p1, p0, &d);
    if (!cnc_vec_normalize(&d, &seg->dir)) {
        seg->dir.x = 0.0;
        seg->dir.y = 0.0;
        seg->dir.z = 0.0;
    }

    return 1;
}

/* Creates a pause segment (G4) */
static int make_dwell_segment(double dwell_time, const cnc_point_t *p0,
                              cnc_segment_t *seg)
{
    memset(seg, 0, sizeof(*seg));

    seg->t_phase[0] = dwell_time;
    seg->t_total = dwell_time;
    seg->p0 = *p0;
    seg->p1 = *p0;
    seg->length = 0.0;
    seg->is_arc = 0;
    seg->is_dwell = 1;
    seg->dwell_time = dwell_time;

    return 1;
}

/* Center offsets relevant to the active plane.
 *   G17 (XY): u = X → I, v = Y → J
 *   G18 (ZX): u = Z → K, v = X → I
 *   G19 (YZ): u = Y → J, v = Z → K
 * Returns 1 if at least one of the two plane offsets is present. */
static int arc_offsets_for_plane(const gcode_args_t *args, cnc_plane_t plane,
                                 double *off_u, double *off_v)
{
    int has_u = 0, has_v = 0;
    double ou = 0.0, ov = 0.0;

    switch (plane) {
        case CNC_PLANE_ZX:
            has_u = args->has_k; ou = args->k;   /* u = Z */
            has_v = args->has_i; ov = args->i;   /* v = */
            break;
        case CNC_PLANE_YZ:
            has_u = args->has_j; ou = args->j;   /* u = Y */
            has_v = args->has_k; ov = args->k;   /* v = Z */
            break;
        case CNC_PLANE_XY:
        default:
            has_u = args->has_i; ou = args->i;   /* u = */
            has_v = args->has_j; ov = args->j;   /* v = Y */
            break;
    }

    if (!has_u && !has_v)
        return 0;   /* no useful offset for this plane */

    *off_u = has_u ? ou : 0.0;
    *off_v = has_v ? ov : 0.0;
    return 1;
}

/* Calculates the arc center from the I/J/K offsets of the active plane.
 * The center is projected in the plane: its normal component is that of the
 * starting point. */
static int arc_center_from_ijk(const cnc_point_t *start,
                               const gcode_args_t *args, cnc_plane_t plane,
                               cnc_point_t *center)
{
    double ou, ov;
    if (!arc_offsets_for_plane(args, plane, &ou, &ov))
        return 0;

    int au, av, an;
    cnc_plane_axes(plane, &au, &av, &an);

    *center = *start;
    cnc_point_set(center, au, cnc_point_get(start, au) + ou);
    cnc_point_set(center, av, cnc_point_get(start, av) + ov);
    cnc_point_set(center, an, cnc_point_get(start, an));

    return 1;
}

/* Calculates the arc center from R (radius), in the active plane */
static int arc_center_from_r(const cnc_point_t *start, const cnc_point_t *end,
                             double r, int arc_dir, cnc_plane_t plane,
                             cnc_point_t *center)
{
    int au, av, an;
    cnc_plane_axes(plane, &au, &av, &an);

    double su = cnc_point_get(start, au), sv = cnc_point_get(start, av);
    double eu = cnc_point_get(end, au),   ev = cnc_point_get(end, av);

    double du = eu - su;
    double dv = ev - sv;
    double dist = sqrt(du * du + dv * dv);

    if (dist < CNC_EPSILON)
        return 0;
    if (fabs(r) < dist / 2.0 - ARC_RADIUS_TOL)
        return 0;  /* radius too small to connect the two points */

    double h2 = r * r - (dist / 2.0) * (dist / 2.0);
    double h = (h2 > 0.0) ? sqrt(h2) : 0.0;
    double mu = (su + eu) / 2.0;
    double mv = (sv + ev) / 2.0;

    /* Left perpendicular to start→end in (u,v) */
    double pu = -dv / dist;
    double pv = du / dist;

    /* R > 0: short arc (<= 180°); R < 0: long arc (> 180°).
     * For G2 (clockwise) the center is to the right of start→end on the short arc. */
    double sign = (r < 0.0) ? -1.0 : 1.0;
    double side = (arc_dir > 0) ? -1.0 : 1.0;   /* G2: right, G3: left */

    *center = *start;
    cnc_point_set(center, au, mu + side * sign * h * pu);
    cnc_point_set(center, av, mv + side * sign * h * pv);
    cnc_point_set(center, an, cnc_point_get(start, an));

    return 1;
}

/* --- Planning a block ------------------------------------------------ */

int planner_plan_block(const gcode_block_t *block,
                       planner_state_t *state,
                       const planner_config_t *cfg,
                       cnc_segment_t *segments, size_t max_segments)
{
    if (!block || !state || !cfg || !segments)
        return -1;

    size_t n = 0;

    /* Mode management */
    switch (block->mode) {
        case GCODE_G17:
            state->plane = CNC_PLANE_XY;
            return 0;
        case GCODE_G18:
            state->plane = CNC_PLANE_ZX;
            return 0;
        case GCODE_G19:
            state->plane = CNC_PLANE_YZ;
            return 0;
        case GCODE_G90:
            state->abs_mode = 1;
            return 0;
        case GCODE_G91:
            state->abs_mode = 0;
            return 0;
        case GCODE_G40:
            state->comp_mode = 0;
            return 0;
        case GCODE_G41:
            state->comp_mode = 1;
            return 0;
        case GCODE_G42:
            state->comp_mode = 2;
            return 0;
        case GCODE_G61:
            state->motion_mode = 0;
            state->blend_tolerance = 0.0;
            return 0;
        case GCODE_G64:
            state->motion_mode = 1;
            /* G64 P<tol>: path deviation tolerance. Without P, the
             * path remains followed exactly and only the velocity of
             * passage is adapted (blend_velocity + a_jump_max). */
            state->blend_tolerance =
                (block->args.has_p && block->args.p > 0.0) ? block->args.p : 0.0;
            return 0;
        default:
            break;
    }

    /* Updated feedrate and acceleration */
    if (block->args.has_f && block->args.f > 0.0)
        state->feedrate = block->args.f;
    if (block->args.has_e && block->args.e > 0.0)
        state->accel = block->args.e;

    /* G4: pause */
    if (block->cmd == GCODE_G4) {
        double dwell = block->args.has_p ? block->args.p : 0.0;
        if (dwell > 0.0) {
            if (n >= max_segments)
                return -1;
            if (make_dwell_segment(dwell, &state->pos, &segments[n]))
                n++;
        }
        return (int)n;
    }

    /* Block limits: E limits acceleration, never beyond cfg */
    double v_target = state->feedrate;
    double a_max = cfg->a_max;
    double j_max = cfg->j_max;

    if (state->accel > 0.0)
        a_max = dmin(state->accel, cfg->a_max);

    if (block->cmd == GCODE_G0)
        v_target = cfg->v_max;   /* fast: maximum machine velocity */

    v_target = dmin(clamp_min(v_target, 0.0), cfg->v_max);
    if (v_target <= 0.0)
        v_target = cfg->v_max;

    /* Target point */
    cnc_point_t target = state->pos;
    if (block->args.has_x)
        target.x = state->abs_mode ? block->args.x : state->pos.x + block->args.x;
    if (block->args.has_y)
        target.y = state->abs_mode ? block->args.y : state->pos.y + block->args.y;
    if (block->args.has_z)
        target.z = state->abs_mode ? block->args.z : state->pos.z + block->args.z;

    /* Temporary junction velocities: the look-ahead will refine them */
    double v_junc = (state->motion_mode == 1) ? cfg->blend_velocity : 0.0;

    /* G0/G1: linear interpolation */
    if (block->cmd == GCODE_G0 || block->cmd == GCODE_G1) {
        cnc_point_t pa = state->pos;
        cnc_point_t pb = target;

        /* Tool radius compensation: offsets BOTH ends of the same
         * normal vector (the previous code shifted the point of
         * start, producing a segment of zero length). */
        int compensated = 0;
        if (state->comp_mode != 0 && cfg->tool_radius > 0.0) {
            comp_dir_t cdir = (state->comp_mode == 1) ? COMP_LEFT : COMP_RIGHT;
            cnc_point_t pac;
            tool_comp_offset_line(&pa, &pb, cfg->tool_radius, cdir,
                                  state->plane, &pac);
            double ox = pac.x - pa.x;
            double oy = pac.y - pa.y;
            double oz = pac.z - pa.z;
            pa = pac;
            pb.x += ox;
            pb.y += oy;
            pb.z += oz;
            compensated = 1;
        }

        if (n >= max_segments)
            return -1;

        if (make_linear_segment(&pa, &pb, v_target, a_max, j_max, &segments[n])) {
            segments[n].is_compensated = compensated;
            segments[n].comp_offset = compensated ? cfg->tool_radius : 0.0;
            segments[n].blend_tolerance = state->blend_tolerance;
            segment_plan_profile(&segments[n], v_junc, v_junc, cfg);
            n++;
        }

        state->pos = target;
        return (int)n;
    }

    /* G2/G3: arcs (in the active plane G17/G18/G19) */
    if (block->cmd == GCODE_G2 || block->cmd == GCODE_G3) {
        int arc_dir = (block->cmd == GCODE_G2) ? 1 : -1;
        cnc_plane_t plane = state->plane;

        int au, av, an;
        cnc_plane_axes(plane, &au, &av, &an);

        cnc_point_t center;
        double radius = 0.0;
        int have_center = 0;

        if (arc_center_from_ijk(&state->pos, &block->args, plane, &center)) {
            have_center = 1;
            double ru = cnc_point_get(&state->pos, au) - cnc_point_get(&center, au);
            double rv = cnc_point_get(&state->pos, av) - cnc_point_get(&center, av);
            radius = sqrt(ru * ru + rv * rv);
        } else if (block->args.has_r) {
            if (arc_center_from_r(&state->pos, &target, block->args.r,
                                  arc_dir, plane, &center)) {
                have_center = 1;
                radius = fabs(block->args.r);
            }
        }

        /* No usable center: the offsets provided do not correspond
         * to the active plane (e.g. “G18 G2 X.. Y.. J5” where J is out of plane), or
         * no R is given. This is explicitly stated. */
        if (!have_center || radius < CNC_EPSILON)
            return -1;

        /* Arrival coordinates in the plane */
        double eu = cnc_point_get(&target, au) - cnc_point_get(&center, au);
        double ev = cnc_point_get(&target, av) - cnc_point_get(&center, av);
        double r_end = sqrt(eu * eu + ev * ev);

        /* The arrival point must be on the circle, otherwise the path will not
         * would not join `target` and would cause a position jump. */
        if (fabs(r_end - radius) > 1e-3 * (1.0 + radius))
            return -1;   /* inconsistent arc */

        /* Average radius: absorbs G-code rounding errors */
        radius = 0.5 * (radius + r_end);

        double su = cnc_point_get(&state->pos, au) - cnc_point_get(&center, au);
        double sv = cnc_point_get(&state->pos, av) - cnc_point_get(&center, av);

        double start_angle = atan2(sv, su);
        double end_angle = atan2(ev, eu);

        /* Swept angle, SIGNED: negative for G2 (clockwise seen from +n),
         * positive for G3. Valid for all three planes because (u,v,n) is
         * a right-handed triad. */
        double sweep = end_angle - start_angle;
        if (arc_dir > 0) {
            while (sweep > -CNC_EPSILON)
                sweep -= 2.0 * M_PI;
        } else {
            while (sweep < CNC_EPSILON)
                sweep += 2.0 * M_PI;
        }

        /* Helix: move along the normal of the plane */
        double dn = cnc_point_get(&target, an) - cnc_point_get(&state->pos, an);

        /* Tool radius compensation: adjusts the arc radius,
         * the center remaining unchanged. */
        double eff_radius = radius;
        int compensated = 0;
        if (state->comp_mode != 0 && cfg->tool_radius > 0.0) {
            comp_dir_t cdir = (state->comp_mode == 1) ? COMP_LEFT : COMP_RIGHT;
            double rc;
            if (tool_comp_arc_radius(radius, cfg->tool_radius, cdir,
                                     arc_dir, &rc)) {
                eff_radius = rc;
                compensated = 1;
            }
        }

        /* Ends reconstructed from the center and the corners: they are
         * thus exactly on the circle (compensated radius included). */
        cnc_point_t p_start = state->pos;
        cnc_point_t p_end = target;

        cnc_point_set(&p_start, au,
                      cnc_point_get(&center, au) + eff_radius * cos(start_angle));
        cnc_point_set(&p_start, av,
                      cnc_point_get(&center, av) + eff_radius * sin(start_angle));
        cnc_point_set(&p_start, an, cnc_point_get(&state->pos, an));

        cnc_point_set(&p_end, au,
                      cnc_point_get(&center, au) + eff_radius * cos(start_angle + sweep));
        cnc_point_set(&p_end, av,
                      cnc_point_get(&center, av) + eff_radius * sin(start_angle + sweep));
        cnc_point_set(&p_end, an, cnc_point_get(&target, an));

        if (n >= max_segments)
            return -1;

        if (make_arc_segment(&p_start, &p_end, &center, eff_radius,
                             start_angle, sweep, dn, arc_dir, plane,
                             v_target, a_max, j_max, &segments[n])) {
            segments[n].is_compensated = compensated;
            segments[n].comp_offset = compensated ? cfg->tool_radius : 0.0;
            segments[n].blend_tolerance = state->blend_tolerance;
            segment_plan_profile(&segments[n], v_junc, v_junc, cfg);
            n++;
        }

        state->pos = target;
        return (int)n;
    }

    return 0;
}

/* --- Look-ahead ------------------------------------------------------------ */

/* Velocity of transition between two consecutive segments (G64 mode).
 *
 * The path passes EXACTLY through the junction point: there is no
 * blending arc. Crossing a corner of angle α at velocity v causes
 * therefore an instantaneous rotation of the velocity vector, of amplitude
 *
 *     |Δv| = 2·v·sin(α/2)
 *
 * `blend_velocity` is interpreted as the VELOCITY JUMP allowed by the axes
 * in a corner (same semantics as the Marlin/Grbl “jerk”). We deduce
 * directly the admissible passage velocity:
 *
 *     v_junction = blend_velocity / (2 sin(α/2))
 *
 * Consequences: corner at 180° (reversal) → v = 0; hill segments
 * → no limitation; corner at 90° → |Δv| = blend_velocity exactly.
 */
static double junction_velocity(const cnc_segment_t *prev,
                                const cnc_segment_t *cur,
                                const planner_config_t *cfg)
{
    /* A break imposes a complete stop on both sides */
    if (prev->is_dwell || cur->is_dwell)
        return 0.0;

    /* Blending requested? (provisional junction velocity not zero) */
    if (prev->v_end <= 0.0 || cur->v_start <= 0.0)
        return 0.0;   /* G61: exact stop */

    double v_lim = dmin(planner_segment_vel_limit(prev, cfg),
                        planner_segment_vel_limit(cur, cfg));

    cnc_vec3_t t_out, t_in;
    segment_tangent(prev, 1, &t_out);
    segment_tangent(cur, 0, &t_in);

    double d = cnc_vec_dot(&t_out, &t_in);
    if (d > 1.0)  d = 1.0;
    if (d < -1.0) d = -1.0;

    /* sin(α/2) with α the turn angle: d = cos α */
    double sin_half = sqrt(0.5 * (1.0 - d));

    double v = v_lim;

    if (sin_half >= 1e-9) {
        /* Corner: limits the jump of the VELOCITY vector */
        v = dmin(v, cfg->blend_velocity / (2.0 * sin_half));
    }
    /* otherwise: collinear segments, no limitation by angle */

    /* Jump in the ACCELERATION vector due to the change in CURVATURE.
     *
     * a⃗ₙ = v²·κ⃗, therefore |Δa⃗| = v²·|Δκ⃗| at the junction. This term is zero between
     * two straight lines, but it is maximal on an inflection (G2 → G3) where κ⃗
     * reverses: |Δκ⃗| = 2/r, i.e. a jump from 2v²/r.
     *
     * Notable case: a TANGENT junction is not limited by the criterion
     * angle above (sin_half = 0) while it can present the most
     * great leap in curvature that there is. This is precisely where this terminal
     * intervenes. */
    cnc_vec3_t k_out, k_in, dk;
    segment_curvature_vector(prev, 1, &k_out);
    segment_curvature_vector(cur, 0, &k_in);
    cnc_vec_sub(&k_in, &k_out, &dk);

    double dk_norm = cnc_vec_norm(&dk);
    if (dk_norm > 1e-12)
        v = dmin(v, sqrt(cfg_a_jump(cfg) / dk_norm));

    return v;
}

void planner_finalize(cnc_segment_t *segments, size_t n_segments,
                      const planner_config_t *cfg)
{
    if (!segments || n_segments == 0 || !cfg)
        return;

    size_t i;

    /* --- 1. Desired junction velocities ---------------------------------
     * They are stored directly in v_start/v_end (no array
     * auxiliary, therefore no limit on the number of segments).
     * Invariant maintained: v_end[i] == v_start[i+1]. */
    for (i = 1; i < n_segments; i++) {
        double v = junction_velocity(&segments[i - 1], &segments[i], cfg);
        segments[i - 1].v_end = v;
        segments[i].v_start = v;
    }
    segments[0].v_start = 0.0;                  /* start to stop */
    segments[n_segments - 1].v_end = 0.0;       /* arrival at the stop */

    /* --- 2. Backward/forward passes, ITERATED until convergence --------------
     *
     * A single pair of passes is NOT enough. The back pass guarantees
     *
     *     v_start[i] <= reachable(v_end[i], L)
     *
     * but `reachable` is INCREASING in fri_end. If the forward pass reduces
     * then v_end[i], the back constraint becomes stricter and can be
     * found raped. The profile is then infeasible: it covers more than
     * the length of the segment, the interpolator bounds the arc length, and
     * this creates a discontinuity IN THE MIDDLE of the segment — much worse than the
     * original problem.
     *
     * We therefore iterate until the fixed point. Velocities can only decrease
     * and being bounded by 0, convergence is guaranteed; in practice two
     * or three passes are enough. */
    const int MAX_ITER = 16;
    const double CONV_TOL = 1e-9;
    int iter;

    for (iter = 0; iter < MAX_ITER; iter++) {
        double max_change = 0.0;

        /* Rear pass: being able to decelerate to the next junction */
        for (i = n_segments; i-- > 0; ) {
            cnc_segment_t *s = &segments[i];

            if (s->is_dwell) {
                s->v_start = 0.0;
                s->v_end = 0.0;
            } else {
                double v_lim = planner_segment_vel_limit(s, cfg);
                double v_reach = s_curve_max_reachable_vel(
                    s->v_end, s->length,
                    planner_segment_accel_limit(s, cfg),
                    planner_segment_jerk_limit(s, cfg));
                double v_new = dmin(s->v_start, dmin(v_reach, v_lim));

                if (s->v_start - v_new > max_change)
                    max_change = s->v_start - v_new;
                s->v_start = v_new;
            }

            if (i > 0)
                segments[i - 1].v_end = s->v_start;
        }

        /* Forward pass: being able to accelerate from the previous junction */
        for (i = 0; i < n_segments; i++) {
            cnc_segment_t *s = &segments[i];

            if (s->is_dwell) {
                s->v_start = 0.0;
                s->v_end = 0.0;
            } else {
                double v_lim = planner_segment_vel_limit(s, cfg);
                double v_reach = s_curve_max_reachable_vel(
                    s->v_start, s->length,
                    planner_segment_accel_limit(s, cfg),
                    planner_segment_jerk_limit(s, cfg));
                double v_new = dmin(s->v_end, dmin(v_reach, v_lim));

                if (s->v_end - v_new > max_change)
                    max_change = s->v_end - v_new;
                s->v_end = v_new;
            }

            if (i + 1 < n_segments)
                segments[i + 1].v_start = s->v_end;
        }

        if (max_change < CONV_TOL)
            break;   /* fixed point reached */
    }

    /* --- 3. Final S-curve profiles -------------------------------------- */
    for (i = 0; i < n_segments; i++)
        segment_plan_profile(&segments[i], segments[i].v_start,
                             segments[i].v_end, cfg);
}

/* --- Blending of corners by clothoid (G64 P) ---------------------------
 *
 * The principle: instead of SLOWING DOWN to cross a sharp corner, we replace the
 * corner by a pair of spirals which makes the path continuous in tangent
 * AND in curvature. The two criteria which restricted the speed of passage
 * then fall on their own:
 *
 *              exact corner (G64) blended (G64 P)
 *   discontinuous tangent, |Δv| = 2v·sin(α/2) CONTINUE → |Δv| =0
 *   curvature 0 → 0 (no jump) 0 → 0 → |Δa| =0
 *
 * The counterpart is the jerk term σv³ inside the blend, taken into account
 * load by the coupled resolution (see `curve_budgets`). The compromise is
 * rule with the tolerance P: the greater P, the longer the blend, the more
 * σ is small, the faster we pass — at the cost of a greater deviation from the
 * programmed path.
 *
 * This pass is inserted BETWEEN the geometric construction and `planner_finalize`,
 * so that the look-ahead sees the final chain (blends included) and calculates
 * its junction velocities above. ------------------------------------------- */

/* Is a corner blendable by CLOSED FORM? Two LINEAR segments
 * only: this is the only case where the pair is symmetrical and where everything is
 * closes with Fresnel integrals (see cnc_clothoid_fit_corner).
 *
 * Junctions involving an ARC are processed by `blend_one_joint`, which
 * solves the general case (curvatures imposed at both ends). Breaks and
 * blends already inserted are never blended. */
static int corner_is_blendable(const cnc_segment_t *a, const cnc_segment_t *b)
{

    if (a->is_dwell || b->is_dwell)
        return 0;
    if (a->is_arc || b->is_arc)
        return 0;
    if (a->is_clothoid || b->is_clothoid)
        return 0;
    if (a->length <= 0.0 || b->length <= 0.0)
        return 0;

    return 1;
}

/* Tolerance applicable to the junction between `a` and `b`.
 *
 * We require that BOTH blocks be in G64 P: the smaller of the two
 * tolerances is retained. Intended consequence — a G61 (tolerance 0) interspersed
 * in a series of G64 P retains its exact corner, and a G64 P0.1 followed by a
 * G64 P0.01 connects to 0,01 mm. Tolerance never “leaks” towards a block
 * who didn't ask for it. */
static double corner_tolerance(const cnc_segment_t *a, const cnc_segment_t *b)
{
    if (a->blend_tolerance <= 0.0 || b->blend_tolerance <= 0.0)
        return 0.0;

    return dmin(a->blend_tolerance, b->blend_tolerance);
}

/* Passage velocity that would OFFER a blend of maximum curvature `k_max` and
 * rate `sigma` — without constructing the segment.
 *
 * These are the same hard terminals that `segment_solve_limits` applies to a
 * clothoid. Evaluating them in advance allows you to decide if the blend is worth it.
 * hardly to be inserted. */
static double clothoid_pass_velocity(double k_max, double sigma,
                                     double v_req,
                                     const planner_config_t *cfg)
{
    double v = v_req;

    if (k_max > 0.0) {
        v = dmin(v, sqrt(cfg->a_max / k_max));
        v = dmin(v, cbrt(cfg->j_max / (k_max * k_max)));
    }
    if (sigma > 0.0)
        v = dmin(v, cbrt(cfg->j_max / sigma));

    if (cfg->a_lat_max > 0.0 && k_max > 0.0)
        v = dmin(v, sqrt(cfg->a_lat_max / k_max));
    if (cfg->j_lat_max > 0.0) {
        if (k_max > 0.0)
            v = dmin(v, cbrt(cfg->j_lat_max / (k_max * k_max)));
        if (sigma > 0.0)
            v = dmin(v, cbrt(cfg->j_lat_max / sigma));
    }

    return v;
}

/* LOST TIME due to a velocity obstacle, compared to a passage without
 * slow down to `v_req`.
 *
 * Model: machine crosses at v_req, decelerates to `v_pass`, traverses
 * `d_pass` at this velocity, then re-accelerates to v_req.
 *
 *     penalty = 2 · [t_ramp − d_ramp/v_req] + d_pass · (1/v_pass − 1/v_req)
 *                └── cost of the two ramps ──┘ └── cost of the plateau ──┘
 *
 * The end of the ramps removes `d_ramp/v_req`, time that would have been necessary in all
 * way to cover this distance at full velocity: count only the excess
 * is what makes the comparison honest between two LENGTHS obstacles
 * different — a sharp corner (d_pass = 0) and a blend (d_pass = 2·L).
 *
 * It is this asymmetry of length which makes all the difference, and that a
 * simple comparison of passing velocities is completely missing. */
static double corner_time_penalty(double v_pass, double d_pass, double v_req,
                                  double a_max, double j_max)
{
    if (v_req <= 0.0 || a_max <= 0.0 || j_max <= 0.0)
        return HUGE_VAL;
    if (v_pass <= 0.0)
        return HUGE_VAL;        /* complete stop: prohibitive cost */

    if (v_pass >= v_req) {
        /* No slowdown: only the board counts, and it is covered
         * at full velocity — therefore free. */
        return 0.0;
    }

    double t_ramp = s_curve_ramp_time(v_pass, v_req, a_max, j_max,
                                      NULL, NULL, NULL);
    double d_ramp = 0.5 * (v_pass + v_req) * t_ramp;   /* exact average velocity */

    double pen_ramps = 2.0 * (t_ramp - d_ramp / v_req);
    double pen_plateau = d_pass * (1.0 / v_pass - 1.0 / v_req);

    return pen_ramps + pen_plateau;
}

/* Try to blend the junction between segments[i] and segments[i+1].
 * If successful, inserts TWO clothoid segments into i+1 and updates i+2,
 * `*n` and returns 1. Otherwise leaves everything intact and returns 0. */
static int blend_one_corner(cnc_segment_t *segs, size_t *n, size_t capacity,

                            const planner_config_t *cfg, size_t i)
{
    cnc_segment_t *a = &segs[i];
    cnc_segment_t *b = &segs[i + 1];

    if (!corner_is_blendable(a, b))
        return 0;

    double tol = corner_tolerance(a, b);
    if (tol <= 0.0)
        return 0;

    /* Two free locations are required for the pair of spirals. If the
     * table is full, we keep the exact corner: graceful degradation, never
     * overflow. */
    if (*n + 2 > capacity)
        return 0;

    /* Frame and angle of the corner, from both directions */
    cnc_vec3_t e1, e2;
    double turn = cnc_clothoid_corner_frame(&a->dir, &b->dir, &e1, &e2);
    if (turn <= 0.0)
        return 0;   /* collinear or exact reversal: nothing to blend */

    /* Available room: a fraction of the current length of each neighbor.
     *
     * A FRACTION, not the whole: the `b` segment will see its other
     * end trimmed by the next corner, and there should be some left. The rule
     * applies to CURRENT lengths (already reduced by corners
     * previous), which makes it unconditionally safe — every trimming
     * leaves at least (1 − TRIM_SHARE) of what remained, so the length does not
     * can never become negative or zero. */
    const double TRIM_SHARE = 0.45;
    double t_avail = TRIM_SHARE * dmin(a->length, b->length);

    cnc_clothoid_corner_t co;
    if (!cnc_clothoid_fit_corner(turn, tol, t_avail, &co))
        return 0;

    /* --- Is blending PROFITABLE? --------------------------------------------
     *
     * This is the decisive safeguard, and it does not go without saying: a blend is not
     * free. It imposes its own passage velocity over its ENTIRE LENGTH,
     * while the lively corner only imposes it in ONE POINT. Compare the two
     * velocities is therefore not enough — it is necessary to compare the LOST TIMES, alone
     * quantity which decides the cycle time. See `corner_time_penalty`.
     *
     * Counterintuitive but measured consequence: on a finely contoured
     * discretized (angles of a few degrees), the sharp corner costs almost nothing
     * (blend_velocity/(2·sin(α/2)) explodes when α → 0), while a blend y
     * would impose a much lower velocity plateau. Inserting it would degrade the
     * cycle time — up to DOUBLE it on a chain of micro-segments,
     * the effect accumulating from corner to corner.
     *
     * We therefore only connect if the blend loses STRICTLY less time than
     * the corner replaces it. This condition makes the G64 P unconditionally
     * at least as fast as the bare G64 — the only tenable promise to
     * the user. */
    double sin_half = sin(0.5 * turn);
    double v_sharp = (sin_half > 1e-12)
                   ? cfg->blend_velocity / (2.0 * sin_half)
                   : cfg->v_max;
    double v_req = dmin(a->v_target, b->v_target);
    v_req = dmin(v_req, cfg->v_max);
    double v_blend = clothoid_pass_velocity(co.k_max, co.sigma, v_req, cfg);

    double a_ref = dmin(dmin(a->a_max, b->a_max), cfg->a_max);
    double j_ref = dmin(dmin(a->j_max, b->j_max), cfg->j_max);

    /* Sharp corner: slowdown at v_sharp on zero length.
     * Blend: slowdown at v_blend on the length 2·L of the blend,
     *              but the path shortens by (2·trim − 2·L). */
    double pen_sharp = corner_time_penalty(v_sharp, 0.0, v_req, a_ref, j_ref);
    double pen_blend = corner_time_penalty(v_blend, 2.0 * co.length,
                                           v_req, a_ref, j_ref)
                     - (2.0 * co.trim - 2.0 * co.length) / v_req;

    if (!(pen_blend < pen_sharp))
        return 0;   /* the sharp corner costs less: we keep it */


    /* --- Blend geometry --------------------------------------------- */


    cnc_point_t V = a->p1;          /* top of corner (== b->p0) */

    /* Start point of the blend: we move back from `trim` along the tangent
     * incoming. */
    cnc_point_t A;
    A.x = V.x - co.trim * e1.x;
    A.y = V.y - co.trim * e1.y;
    A.z = V.z - co.trim * e1.z;

    /* First half: κ rises from 0 to κ_max */
    cnc_segment_t *c1 = &segs[i + 1];
    cnc_segment_t *c2 = &segs[i + 2];

    /* Shifts the tail of the array two positions BEFORE writing (b se
     * found in i+3). */
    memmove(&segs[i + 3], &segs[i + 1],
            (*n - (i + 1)) * sizeof(cnc_segment_t));
    b = &segs[i + 3];

    memset(c1, 0, sizeof(*c1));
    c1->is_clothoid = 1;
    c1->clothoid.origin = A;
    c1->clothoid.e1 = e1;
    c1->clothoid.e2 = e2;
    c1->clothoid.k0 = 0.0;
    c1->clothoid.sigma = co.sigma;
    c1->clothoid.length = co.length;
    c1->length = co.length;
    c1->p0 = A;

    /* Middle of the blend: tangent and curvature are continuous there
     * construction, which makes the second half the exact mirror of the
     * first. */
    cnc_point_t M;
    cnc_vec3_t T1, K1, N1;
    cnc_clothoid_eval(&c1->clothoid, co.length, &M, &T1, &K1, NULL);
    cnc_vec_scale(&K1, 1.0 / co.k_max, &N1);    /* N⃗ = κ⃗/κ, unitary */

    c1->p1 = M;
    cnc_vec_normalize(&T1, &c1->dir);           /* diagnosis only */

    memset(c2, 0, sizeof(*c2));
    c2->is_clothoid = 1;
    c2->clothoid.origin = M;
    c2->clothoid.e1 = T1;
    c2->clothoid.e2 = N1;
    c2->clothoid.k0 = co.k_max;
    c2->clothoid.sigma = -co.sigma;             /* κ goes back down to 0 */
    c2->clothoid.length = co.length;
    c2->length = co.length;
    c2->p0 = M;

    cnc_point_t B;
    cnc_vec3_t T2;
    cnc_clothoid_eval(&c2->clothoid, co.length, &B, &T2, NULL, NULL);
    c2->p1 = B;
    cnc_vec_normalize(&T2, &c2->dir);

    /* --- Exact stitching of neighbors --------------------------------------
     *
     * `B` is calculated by quadrature: it is worth V + trim·t_out to the nearest ~1e-15,
     * but not to the point. We therefore IMPOSE `b->p0 = B` then we recalculate the
     * direction and length of `b` from this point. The invariant
     * p1[i] == p0[i+1] thus becomes EXACT again, and the segment `b` remains a
     * straight line — simply a straight line starting from the point actually reached.
     * The alternative (keeping the theoretical point) would leave a micro-jump of
     * position, exactly what everything else in the controller forbids. */
    a->p1 = A;
    a->length -= co.trim;

    b->p0 = B;
    cnc_vec3_t nd;
    cnc_point_sub(&b->p1, &b->p0, &nd);
    b->length = cnc_vec_norm(&nd);
    cnc_vec_normalize(&nd, &b->dir);

    /* The boundaries of the two neighbors were calculated for the old length:
     * they must be resolved (the length enters the objective function of the
     * coupled resolution). On a straight line the result is unchanged, but the
     * resetting keeps the logic correct if an arc becomes blendable
     * (phase 2). */
    a->v_limit = 0.0;
    b->v_limit = 0.0;

    /* PROVISIONALES junction velocities not zero: it is this marker that
     * `junction_velocity` reads to know that we are in G64 mode (and not G61,
     * which imposes the stop). */
    c1->v_start = cfg->blend_velocity;
    c1->v_end = cfg->blend_velocity;
    c2->v_start = cfg->blend_velocity;
    c2->v_end = cfg->blend_velocity;

    /* Instructions inherited from the two neighbors: the blend must not accelerate
     * beyond what the G-code requires, nor use more acceleration. */
    double v_t = dmin(a->v_target, b->v_target);
    c1->v_target = v_t;
    c2->v_target = v_t;
    c1->blend_tolerance = tol;
    c2->blend_tolerance = tol;

    /* a_max / j_max carry here the REQUEST, that the coupled resolution
     * consumes. On a line already resolved, these fields are worth the request
     * original (the resolution makes a_req/j_req identical). */
    double a_req = dmin(a->a_max, b->a_max);
    double j_req = dmin(a->j_max, b->j_max);
    c1->a_max = a_req;
    c2->a_max = a_req;
    c1->j_max = j_req;
    c2->j_max = j_req;

    /* Immediate resolution of the triplet (v, a, j) of the four affected segments:
     * the look-ahead that follows iterates and would otherwise read unremembered limits,
     * which would restart the costly minimization on each pass. */
    segment_resolve_limits(a, cfg);
    segment_resolve_limits(c1, cfg);
    segment_resolve_limits(c2, cfg);
    segment_resolve_limits(b, cfg);

    *n += 2;
    return 1;
}

/* =============================================================================
 * Phases 2 and 3: junctions involving an ARC
 *
 * Three families were left there until now in `a_jump_max` alone:
 *
 *   right ↔ tangent arc |Δκ⃗| = 1/r → v <= sqrt(a_jump·r)
 *   arc ↔ arc, rays ≠ |Δκ⃗| = |Δ1/r| → same
 *   inflection G2 ↔ G3 |Δκ⃗| = 2/r → v <= sqrt(a_jump·r/2) ← worst
 *
 * The inflection is the critical case and it deserves a figure: with r = 25 mm and
 * a_jump = j_max · τ = 3 mm/s², the jump velocity drops to 6 mm/s. An outline
 * in S must therefore almost stop at each inflection - whereas the
 * path there is perfectly TANGENT and nothing, visually,
 * justifies the stop. This is exactly what these phases remove: by
 * replacing the curvature step by a pair of spirals, |Δκ⃗| falls at 0
 * at the three junctions and the velocity becomes that of the arcs themselves.
 *
 * The basic difference with the 1 phase: here the path is not
 * discontinuous in TANGENT (often |Δt⃗| = 0), it is discontinuous in CURVATURE. The
 * blend does not “cut a corner”, it interpolates a curvature. The
 * sizing no longer has a closed shape — see cnc_clothoid_fit_joint.
 * ========================================================================== */

/* Does a junction fall under the general solver?
 *
 * PROPELLERS are excluded, and this is not a renunciation of comfort: on a
 * helix the tangent leaves the plane of the arc, the curvature remains there, and the junction
 * is therefore NOT flat. A blend plane cannot deal with it — it would require a
 * twisting clothoid, which is no longer a clothoid. The junction therefore keeps its
 * historical behavior (restricted by a_jump_max), which remains correct. */
static int joint_is_blendable(const cnc_segment_t *a, const cnc_segment_t *b)
{
    if (a->is_dwell || b->is_dwell)
        return 0;
    if (a->is_clothoid || b->is_clothoid)
        return 0;
    if (a->length <= 0.0 || b->length <= 0.0)
        return 0;
    if (!a->is_arc && !b->is_arc)
        return 0;               /* right↔right: this is the 1 phase */

    if (a->is_arc && (a->arc_radius <= 0.0 || fabs(a->arc_dn) > 1e-12))
        return 0;
    if (b->is_arc && (b->arc_radius <= 0.0 || fabs(b->arc_dn) > 1e-12))
        return 0;

    return 1;
}

/* Frame plane of the junction, and projection of tangents and curvatures into it.
 *
 * The plane is determined by what is available, in this order:
 *   1. the two tangents (junction with corner);
 *   2. the incoming tangent and a curvature vector (TANGENT junction, where the
 *      two tangents are collinear and therefore do not define any plane).
 *
 * The second case is that of inflection and tangent entry into an arc —
 * in other words precisely the cases that these phases target. Forgetting it would have
 * causes the frame construction to fail where it is most useful.
 *
 * Returns 0 if the junction is not PLANE: the signed quantities k_in/k_out
 * would then have no meaning and the blend would be false. */
static int joint_frame(const cnc_segment_t *a, const cnc_segment_t *b,
                       cnc_vec3_t *e1, cnc_vec3_t *e2,
                       double *turn, double *k_in, double *k_out)
{
    cnc_vec3_t t_in, t_out, ka, kb, nrm, nn, nb;
    double na_k, nb_k;

    segment_tangent(a, 1, &t_in);
    segment_tangent(b, 0, &t_out);
    segment_curvature_vector(a, 1, &ka);
    segment_curvature_vector(b, 0, &kb);

    if (!cnc_vec_normalize(&t_in, e1))
        return 0;

    cnc_vec_cross(e1, &t_out, &nrm);
    if (cnc_vec_norm(&nrm) < 1e-9) {
        cnc_vec_cross(e1, &ka, &nrm);
        if (cnc_vec_norm(&nrm) < 1e-12)
            cnc_vec_cross(e1, &kb, &nrm);
    }
    if (!cnc_vec_normalize(&nrm, &nn))
        return 0;               /* neither corner nor curvature: nothing to blend */

    /* e₂ = n⃗ × e₁: unitary, orthogonal to e₁, and oriented on the side towards which
     * we turn (for a corner, (n⃗ × e₁) is the component of the tangent
     * outgoing orthogonal to e₁ — the same convention as corner_frame). */
    cnc_vec_cross(&nn, e1, e2);
    if (!cnc_vec_normalize(e2, e2))
        return 0;

    /* Coplanarity. The threshold is RELATIVE to the norm of the vector tested: a
     * curvature vector is worth 1/r (0,04 for r = 25 mm), an absolute threshold
     * would therefore let a clear helix pass over a large radius. */
    na_k = cnc_vec_norm(&ka);
    nb_k = cnc_vec_norm(&kb);
    if (fabs(cnc_vec_dot(&t_out, &nn)) > 1e-7)
        return 0;
    if (na_k > 0.0 && fabs(cnc_vec_dot(&ka, &nn)) > 1e-7 * na_k)
        return 0;
    if (nb_k > 0.0 && fabs(cnc_vec_dot(&kb, &nn)) > 1e-7 * nb_k)
        return 0;

    *turn = atan2(cnc_vec_dot(&t_out, e2), cnc_vec_dot(&t_out, e1));

    /* SIGNED curvature = κ⃗ · N⃗, with N⃗ the normal obtained by rotating the
     * tangent of +90° in the plane. At the entrance the tangent is at the angle 0,
     * therefore N⃗ = e₂ ; at the exit it is at the corner `turn`, from where
     * N⃗ = −sin(turn)·e₁ + cos(turn)·e₂. Taking e₂ in both cases would be
     * the classic error: it would reverse the sign of the outgoing curvature
     * as soon as the corner exceeds 90°. */
    *k_in = cnc_vec_dot(&ka, e2);

    {
        double s = sin(*turn), c = cos(*turn);
        nb.x = -s * e1->x + c * e2->x;
        nb.y = -s * e1->y + c * e2->y;
        nb.z = -s * e1->z + c * e2->z;
    }
    *k_out = cnc_vec_dot(&kb, &nb);

    return 1;
}

/* Unit vector at angle `th` of the plane frame (e₁, e₂), and its normal. */
static void joint_frame_at(const cnc_vec3_t *e1, const cnc_vec3_t *e2,
                           double th, cnc_vec3_t *t, cnc_vec3_t *nrm)
{
    double c = cos(th), s = sin(th);

    t->x = c * e1->x + s * e2->x;
    t->y = c * e1->y + s * e2->y;
    t->z = c * e1->z + s * e2->z;

    nrm->x = -s * e1->x + c * e2->x;
    nrm->y = -s * e1->y + c * e2->y;
    nrm->z = -s * e1->z + c * e2->z;
}

/* Removes `d` mm at the END of a segment (straight or PLANE arc).
 *
 * For an arc, the new end is reconstructed from the center and
 * the angle — never by translation. This is what ensures that it stays
 * EXACTLY on the circle, condition without which the interpolator would produce
 * a point different from `p1` and therefore a jump to the junction. */
static void segment_trim_end(cnc_segment_t *s, double d)
{
    double new_len = s->length - d;

    if (new_len <= 0.0)
        return;

    if (s->is_arc) {
        int au, av, an;
        double sg = (s->arc_sweep_angle < 0.0) ? -1.0 : 1.0;
        double ang;

        cnc_plane_axes(s->arc_plane, &au, &av, &an);
        s->arc_sweep_angle = sg * (new_len / s->arc_radius);
        ang = s->arc_start_angle + s->arc_sweep_angle;

        cnc_point_set(&s->p1, au, cnc_point_get(&s->arc_center, au)
                                + s->arc_radius * cos(ang));
        cnc_point_set(&s->p1, av, cnc_point_get(&s->arc_center, av)
                                + s->arc_radius * sin(ang));
        cnc_point_set(&s->p1, an, cnc_point_get(&s->p0, an));
    } else {
        s->p1.x = s->p0.x + new_len * s->dir.x;
        s->p1.y = s->p0.y + new_len * s->dir.y;
        s->p1.z = s->p0.z + new_len * s->dir.z;
    }

    s->length = new_len;
}

/* Removes `d` mm at START of a segment (straight or PLANE arc). */
static void segment_trim_start(cnc_segment_t *s, double d)
{
    double new_len = s->length - d;

    if (new_len <= 0.0)
        return;

    if (s->is_arc) {
        int au, av, an;
        double sg = (s->arc_sweep_angle < 0.0) ? -1.0 : 1.0;

        cnc_plane_axes(s->arc_plane, &au, &av, &an);
        s->arc_start_angle += sg * (d / s->arc_radius);
        s->arc_sweep_angle = sg * (new_len / s->arc_radius);

        cnc_point_set(&s->p0, au, cnc_point_get(&s->arc_center, au)
                                + s->arc_radius * cos(s->arc_start_angle));
        cnc_point_set(&s->p0, av, cnc_point_get(&s->arc_center, av)
                                + s->arc_radius * sin(s->arc_start_angle));
        cnc_point_set(&s->p0, an, cnc_point_get(&s->p1, an));
    } else {
        s->p0.x = s->p1.x - new_len * s->dir.x;
        s->p0.y = s->p1.y - new_len * s->dir.y;
        s->p0.z = s->p1.z - new_len * s->dir.z;
    }

    s->length = new_len;
}

/* Attempt to blend a junction involving an arc. Same contract as
 * `blend_one_corner`: 1 = two segments inserted in i+1/i+2, 0 = nothing touched. */
static int blend_one_joint(cnc_segment_t *segs, size_t *n, size_t capacity,
                           const planner_config_t *cfg, size_t i)
{
    cnc_segment_t *a = &segs[i];
    cnc_segment_t *b = &segs[i + 1];
    cnc_vec3_t e1, e2;
    cnc_clothoid_joint_req_t req;
    cnc_clothoid_joint_t jo;
    double turn, k_in, k_out, tol;

    if (!joint_is_blendable(a, b))
        return 0;

    tol = corner_tolerance(a, b);
    if (tol <= 0.0)
        return 0;
    if (*n + 2 > capacity)
        return 0;
    if (!joint_frame(a, b, &e1, &e2, &turn, &k_in, &k_out))
        return 0;

    /* Nothing to blend: tangent AND curvature already continuous. This is the case of
     * two concentric arcs with the same direction (|Δκ⃗| = 0) — there is then NO
     * discontinuity, and inserting a blend would only degrade the
     * path and cycle time. */
    if (fabs(turn) <= CNC_CLOTHOID_MIN_TURN &&
        fabs(k_out - k_in) <= CNC_CLOTHOID_MIN_DKAPPA)
        return 0;

    /* Place: same rule as phase 1 — a FRACTION of the current length
     * of each neighbor, so that the other end can be trimmed to its
     * turn through the next junction. */
    {
        const double TRIM_SHARE = 0.45;

        req.k_in = k_in;
        req.k_out = k_out;
        req.turn = turn;
        req.len_in = a->length;
        req.len_out = b->length;
        req.trim_in_max = TRIM_SHARE * a->length;
        req.trim_out_max = TRIM_SHARE * b->length;
        req.tol = tol;
    }

    /* --- Profitability --------------------------------------------------------
     *
     * Same criterion as in phase 1 (comparison of LOST TIMES), with three
     * differences that matter:
     *
     *  - the reference velocity is not the feedrate but the velocity that the
     *    NEIGHBORS can actually hold up. On an arc, the coupled resolution
     *    has already lowered it well below F; comparing to the feedrate would
     *    believe in a huge slowdown of junction and would accept
     *    unnecessary blends.
     *  - the exact junction is restricted here by TWO criteria (angle and jump of
     *    curvature), and it is the second which dominates on a tangent junction.
     *  - the blend can EXTEND the path, while a corner blend
     *    always shortens it. A tangent blend takes a detour: it leaves the
     *    upstream support to join the downstream support, and the rope that it
     *    replaces is shorter than him. The length term therefore changes from
     *    sign, and it alone can make a blend unprofitable.
     *
     * It is this last point which requires us to sweep away TOLERANCE instead of
     * exploit it fully as in phase 1. A tighter blend unleashes the
     * velocity almost as much (the terminal σ only bites beyond) while lengthening
     * much less: the optimum is not at the edge. We therefore retain the blend
     * least penalty among a few fractions of the tolerance. */
    {
        double v_lim = dmin(planner_segment_vel_limit(a, cfg),
                            planner_segment_vel_limit(b, cfg));
        double v_req = dmin(dmin(a->v_target, b->v_target), cfg->v_max);
        double sin_half = fabs(sin(0.5 * turn));
        double dkv, v_sharp, a_ref, j_ref, pen_sharp;
        double best_pen = HUGE_VAL;
        cnc_clothoid_joint_t best;
        int found = 0, fi;

        static const double TOL_FRAC[] = { 1.00, 0.60, 0.35, 0.20, 0.10, 0.05 };
        const int N_FRAC = (int)(sizeof(TOL_FRAC) / sizeof(TOL_FRAC[0]));

        if (v_lim > 0.0)
            v_req = dmin(v_req, v_lim);
        if (!(v_req > 0.0))
            return 0;

        v_sharp = v_req;
        if (sin_half > 1e-12)
            v_sharp = dmin(v_sharp, cfg->blend_velocity / (2.0 * sin_half));

        /* |Δκ⃗|² = κ_in² + κ_out² − 2·κ_in·κ_out·cos(turn): the two vectors
         * curvature are not carried by the same normal as soon as the tangent
         * turns. Take |κ_out − κ_in| would be wrong for a corner. */
        dkv = sqrt(k_in * k_in + k_out * k_out
                   - 2.0 * k_in * k_out * cos(turn));
        if (dkv > 1e-12)
            v_sharp = dmin(v_sharp, sqrt(cfg_a_jump(cfg) / dkv));

        /* Request for acceleration and jerk of the blend.
         *
         * On an ARC, `a_max`/`j_max` no longer carry the block request: the
         * coupled resolution has overwritten them by the resolved triplet, often very
         * reduced. Resuming them as they are would strangle the blend for nothing.
         * We therefore start from the machine limits, respecting the demand of the
         * RECTILINED neighbors, where these fields are still worth the E of the G-code. */
        a_ref = cfg->a_max;
        j_ref = cfg->j_max;
        if (!a->is_arc) {
            if (a->a_max > 0.0) a_ref = dmin(a_ref, a->a_max);
            if (a->j_max > 0.0) j_ref = dmin(j_ref, a->j_max);
        }
        if (!b->is_arc) {
            if (b->a_max > 0.0) a_ref = dmin(a_ref, b->a_max);
            if (b->j_max > 0.0) j_ref = dmin(j_ref, b->j_max);
        }

        pen_sharp = corner_time_penalty(v_sharp, 0.0, v_req, a_ref, j_ref);

        memset(&best, 0, sizeof(best));

        for (fi = 0; fi < N_FRAC; fi++) {
            cnc_clothoid_joint_req_t r = req;
            cnc_clothoid_joint_t g;
            double v_blend, d_pass, shorten, pen;

            r.tol = tol * TOL_FRAC[fi];
            if (r.tol <= 0.0)
                continue;
            if (!cnc_clothoid_fit_joint(&r, &g))
                continue;

            v_blend = clothoid_pass_velocity(g.k_abs_max, g.sigma, v_req, cfg);
            d_pass  = g.len1 + g.len2;
            shorten = (g.trim_in + g.trim_out) - d_pass;
            pen = corner_time_penalty(v_blend, d_pass, v_req, a_ref, j_ref)
                - shorten / v_req;

            if (pen < best_pen) {
                best_pen = pen;
                best = g;
                found = 1;
            }
        }

        if (!found)
            return 0;
        if (!(best_pen < pen_sharp))
            return 0;   /* the exact junction costs less: we keep it */

        jo = best;

        /* --- Insert ------------------------------------------------------ */

        {
            cnc_segment_t *c1 = &segs[i + 1];
            cnc_segment_t *c2 = &segs[i + 2];
            cnc_vec3_t u1, n1, u2, n2, t_tmp;
            cnc_point_t M;

            memmove(&segs[i + 3], &segs[i + 1],
                    (*n - (i + 1)) * sizeof(cnc_segment_t));
            b = &segs[i + 3];

            /* Trimming from the specific settings of each neighbor: the
             * new ends are exactly on the line/circle. */
            segment_trim_end(a, jo.trim_in);
            segment_trim_start(b, jo.trim_out);

            joint_frame_at(&e1, &e2, jo.theta_in, &u1, &n1);

            memset(c1, 0, sizeof(*c1));
            c1->is_clothoid = 1;
            c1->clothoid.origin = a->p1;    /* EXACT sewing upstream */
            c1->clothoid.e1 = u1;
            c1->clothoid.e2 = n1;
            c1->clothoid.k0 = k_in;         /* κ(0) = curvature of the upstream neighbor */
            c1->clothoid.sigma = jo.sigma1;
            c1->clothoid.length = jo.len1;
            c1->length = jo.len1;
            c1->p0 = a->p1;

            cnc_clothoid_eval(&c1->clothoid, jo.len1, &M, &t_tmp, NULL, NULL);
            c1->p1 = M;
            cnc_vec_normalize(&t_tmp, &c1->dir);

            joint_frame_at(&e1, &e2, jo.theta_mid, &u2, &n2);

            memset(c2, 0, sizeof(*c2));
            c2->is_clothoid = 1;
            c2->clothoid.origin = M;        /* quadrature of c1, to the nearest bit */
            c2->clothoid.e1 = u2;
            c2->clothoid.e2 = n2;
            c2->clothoid.k0 = jo.k_mid;
            c2->clothoid.sigma = jo.sigma2;
            c2->clothoid.length = jo.len2;
            c2->length = jo.len2;
            c2->p0 = M;

            cnc_clothoid_eval(&c2->clothoid, jo.len2, NULL, &t_tmp, NULL, NULL);
            cnc_vec_normalize(&t_tmp, &c2->dir);

            /* Downstream stitching. Unlike the 1, phase we cannot
             * move `b` to the point rendered by the quadrature: an arc must
             * stay in HIS circle. It is therefore the blend which aligns with the
             * exact arc point. The deviation between the two is the Newton's residue,
             * bounded by CNC_CLOTHOID_JOINT_POS_TOL — this is precisely why
             * this threshold is a condition of acceptance and not a comfort. */
            c2->p1 = b->p0;

            c1->v_start = cfg->blend_velocity;
            c1->v_end   = cfg->blend_velocity;
            c2->v_start = cfg->blend_velocity;
            c2->v_end   = cfg->blend_velocity;

            {
                double v_t = dmin(a->v_target, b->v_target);
                c1->v_target = v_t;
                c2->v_target = v_t;
            }
            c1->blend_tolerance = tol;
            c2->blend_tolerance = tol;
            c1->a_max = a_ref;
            c2->a_max = a_ref;
            c1->j_max = j_ref;
            c2->j_max = j_ref;

            /* The neighbors keep their already resolved triplet (v, a, j).
             *
             * Resetting it to zero to recalculate it would be a trap: on a
             * ARC, `a_max`/`j_max` now contain the result of the
             * resolution, not demand. A second resolution would therefore start
             * of an already reduced demand and would further lower the limits —
             * a ratchet, exactly what `test_limits_idempotent` prohibits.
             * But the triple remains VALID: the hard bounds only depend on
             * curvature, not length. Only the choice of compromise
             * temporal would change, and it remains admissible. */
            segment_resolve_limits(c1, cfg);
            segment_resolve_limits(c2, cfg);

            *n += 2;
            return 1;
        }
    }
}

int planner_smooth_corners(cnc_segment_t *segments, size_t n_segments,
                           size_t capacity, const planner_config_t *cfg)
{
    if (!segments || !cfg)
        return -1;
    if (n_segments < 2 || capacity < n_segments)
        return (int)n_segments;

    size_t n = n_segments;
    size_t i = 0;

    while (i + 1 < n) {
        /* Phase 1 (closed form, right↔right) first: this is the most
         * frequent and least expensive. The two predicates are DISJOINT
         * (`corner_is_blendable` requires two straight lines, `joint_is_blendable` au
         * minus one arc), so the order doesn't change any results — only the
         * time passed. */
        if (blend_one_corner(segments, &n, capacity, cfg, i) ||
            blend_one_joint(segments, &n, capacity, cfg, i)) {
            /* segments[i] = trimmed neighbor, i+1 and i+2 = the blend,
             * i+3 = the next neighbor. The three internal junctions are
             * continuous in tangent AND in curvature: nothing to blend.
             * The next candidate junction is therefore (i+3, i+4). */
            i += 3;
        } else {
            i += 1;
        }
    }

    return (int)n;
}


/* --- Complete planning ------------------------------------------------- */

int planner_plan(const gcode_block_t *blocks, size_t n_blocks,
                 const planner_config_t *cfg,
                 cnc_segment_t *segments, size_t max_segments)
{
    if (!blocks || !cfg || !segments)
        return -1;

    planner_state_t state;
    planner_state_init(&state);
    state.feedrate = cfg->v_max;

    size_t total = 0;
    size_t i;

    for (i = 0; i < n_blocks; i++) {
        int made = planner_plan_block(&blocks[i], &state, cfg,
                                      &segments[total],
                                      max_segments - total);
        if (made < 0)
            return -1;
        total += (size_t)made;
    }

    /* Blending of corners (G64 P) BEFORE the look-ahead: this one must see
     * the definitive chain to calculate its junction velocities. Without
     * tolerance requested, this pass does not modify anything. */
    int smoothed = planner_smooth_corners(segments, total, max_segments, cfg);
    if (smoothed > 0)
        total = (size_t)smoothed;

    /* Look-ahead + final S-curve profiles */
    planner_finalize(segments, total, cfg);

    return (int)total;
}

