/* =============================================================================
 * interpolator.c — Path interpolator implementation
 * Samples S-curve segments at the tick rate of the calling thread.
 *
 * Analytical formulas per phase (arc length s, velocity v = ds/dt):
 *   Phase 1 (jerk +J): a = J t, v = v0 + ½J t², s = s0 + v0 t + ⅙J t³
 *   Phase 2 (jerk 0): a = +A_acc, v = v1 + A·t, s = s1 + v1·t + ½A·t²
 *   Phase 3 (jerk -J): a = A - J t, v = v2 + A t - ½J t², s = s2 + v2 t + ½A t² - ⅙J t³
 *   Phase 4 (jerk 0): a = 0, v = V, s = s3 + V t
 *   Phase 5 (jerk -J): a = -J t, v = v4 - ½J t², s = s4 + v4 t - ⅙J t³
 *   Phase 6 (jerk 0): a = -A_dec, v = v5 - A t, s = s5 + v5 t - ½A t²
 *   Phase 7 (jerk +J): a = -A + J t, v = v6 - A t + ½J t², s = s6 + v6 t - ½A t² + ⅙J t³
 *
 * Two essential points for the regularity of the curves:
 *   - A_acc (upward ramp) and A_dec (downward ramp) are DISTINCT.
 *     Confusing them shifts the position and makes the acceleration discontinuous.
 *   - the transition from arc length to the Cartesian position uses the
 *     exact derivatives of the curve:
 *         p'(t) = P'·v
 *         p''(t) = P'·a + P''·v²
 *         p'''(t) = P'·j + 3·P''·a·v + P'''·v³
 *     where P', P'', P''' are the derivatives of the geometry with respect to s.
 * ============================================================================= */
#include "interpolator.h"
#include "cnc_math.h"
#include "cnc_clothoid.h"


#include <math.h>
#include <string.h>

/* --- Scalar profile -------------------------------------------------------- */

/* Scalar state along the segment */
typedef struct {
    double s;       /* arc length (mm) */
    double v;       /* tangential velocity (mm/s) */
    double a;       /* tangential acceleration (mm/s²) */
    double j;       /* tangential jerk (mm/s³) */
    int phase;      /* current phase (0-6) */
} scalar_state_t;

/* Distance and velocity traveled during a constant jerk phase */
static double phase_dist(double t, double v_in, double a_in, double j)
{
    return v_in * t + 0.5 * a_in * t * t + (1.0 / 6.0) * j * t * t * t;
}

static double phase_vel(double t, double v_in, double a_in, double j)
{
    return v_in + a_in * t + 0.5 * j * t * t;
}

/* Effective acceleration of the ramps.
 * They are deduced from the jerk phase durations: A = J·t_j. This derivation
 * guarantees consistency even if a_acc/a_dec are not specified. */
static void segment_accels(const cnc_segment_t *seg, double *a_acc, double *a_dec)
{
    double aa = seg->a_acc;
    double ad = seg->a_dec;

    if (aa <= 0.0)
        aa = seg->j_max * seg->t_phase[0];
    if (ad <= 0.0)
        ad = seg->j_max * seg->t_phase[4];

    *a_acc = aa;
    *a_dec = ad;
}

/* Evaluate the scalar profile at time t */
static void eval_scalar(const cnc_segment_t *seg, double t, scalar_state_t *out)
{
    double a_acc, a_dec;
    segment_accels(seg, &a_acc, &a_dec);

    const double jj[CNC_S_CURVE_PHASES] = {
        seg->j_max, 0.0, -seg->j_max, 0.0, -seg->j_max, 0.0, seg->j_max
    };
    const double ai[CNC_S_CURVE_PHASES] = {
        0.0, a_acc, a_acc, 0.0, 0.0, -a_dec, -a_dec
    };

    /* Bounds time in [0, t_total] */
    if (t < 0.0)
        t = 0.0;
    if (seg->t_total > 0.0 && t > seg->t_total)
        t = seg->t_total;

    double s = 0.0;
    double v = seg->v_start;
    int i;

    /* Search for the phase containing t: we skip the phases entirely
     * consumed. A phase of zero duration is simply crossed. */
    int phase = CNC_S_CURVE_PHASES - 1;
    double t_local = 0.0;

    for (i = 0; i < CNC_S_CURVE_PHASES; i++) {
        double T = seg->t_phase[i];

        /* Phase i contains t if t <= T and there is useful time remaining.
         * We advance as long as the current phase is empty or exceeded. */
        if (t < T || (i == CNC_S_CURVE_PHASES - 1)) {
            phase = i;
            t_local = (t < T) ? t : T;
            break;
        }

        /* Case t >= T: the phase is entirely consumed. */
        s += phase_dist(T, v, ai[i], jj[i]);
        v = phase_vel(T, v, ai[i], jj[i]);
        t -= T;
    }

    out->s = s + phase_dist(t_local, v, ai[phase], jj[phase]);
    out->v = phase_vel(t_local, v, ai[phase], jj[phase]);
    out->a = ai[phase] + jj[phase] * t_local;
    out->j = jj[phase];
    out->phase = phase;

    /* Digital robustness terminals */
    if (out->v < 0.0)
        out->v = 0.0;
    if (seg->length > 0.0) {
        if (out->s < 0.0)
            out->s = 0.0;
        if (out->s > seg->length)
            out->s = seg->length;
    }
}

/* --- Geometry --------------------------------------------------------------- */

/* Unit direction of a linear segment (with fallback on j then v0) */
static void linear_dir(const cnc_segment_t *seg, cnc_vec3_t *dir)
{
    if (cnc_vec_normalize(&seg->dir, dir))
        return;
    if (cnc_vec_normalize(&seg->j, dir))
        return;
    if (cnc_vec_normalize(&seg->v0, dir))
        return;

    dir->x = 1.0;
    dir->y = 0.0;
    dir->z = 0.0;
}

/* Derivatives of geometry with respect to arc length s.
 * P1 = dp/ds (unitary), P2 = d²p/ds², P3 = d³p/ds³
 * and the position at the abscissa point s. */
static void geometry(const cnc_segment_t *seg, double s,
                     cnc_point_t *pos,
                     cnc_vec3_t *P1, cnc_vec3_t *P2, cnc_vec3_t *P3)
{
    memset(P1, 0, sizeof(*P1));
    memset(P2, 0, sizeof(*P2));
    memset(P3, 0, sizeof(*P3));

    if (seg->is_dwell) {
        *pos = seg->p0;
        return;
    }

    /* Clothoid blending (G64 P): AFFINE curvature in s.
     *
     * Nothing to write here — the geometry is self-supporting in the segment and
     * cnc_clothoid_eval directly renders P1, P2 = κ(s)·N⃗ and P3 = σ·N⃗ − κ²·T⃗.
     * Reported in the chain derivation formulas below, they
     * automatically produce the right terms, including the jerk σv³ specific to the
     * curvature variation:
     *
     *     a⃗ = a·T⃗ + κv²·N⃗
     *     j⃗ = (j − κ²v³)·T⃗ + (3κav + σv³)·N⃗
     *
     * This is the whole point of having written the interpolator in derivatives of the
     * geometry rather than in special cases: adding a type of curve does not
     * requires no modification of the dynamics. */
    if (seg->is_clothoid && seg->length > 0.0) {
        cnc_clothoid_eval(&seg->clothoid, s, pos, P1, P2, P3);
        return;
    }

    if (seg->is_arc && seg->arc_radius > 0.0 && seg->length > 0.0) {

        /* Local frame of the work plane: (u, v) in the plane, n normal.
         * The same code is used for G17, G18 and G19 — see cnc_types.h. */
        int au, av, an;
        cnc_plane_axes(seg->arc_plane, &au, &av, &an);

        double r = seg->arc_radius;
        /* k = d(angle)/ds, signed: negative for G2 (clockwise), positive for G3.
         * It is the SIGN of arc_sweep_angle which carries the direction of rotation —
         * not arc_dir, which remains the G-code convention (+1 = G2). */
        double k = seg->arc_sweep_angle / seg->length;
        double hn = seg->arc_dn / seg->length;   /* helix slope */
        double ang = seg->arc_start_angle + k * s;
        double c = cos(ang);
        double sn = sin(ang);

        *pos = seg->p0;
        cnc_point_set(pos, au, cnc_point_get(&seg->arc_center, au) + r * c);
        cnc_point_set(pos, av, cnc_point_get(&seg->arc_center, av) + r * sn);
        cnc_point_set(pos, an, cnc_point_get(&seg->p0, an) + hn * s);

        /* dp/ds — unitary because (r·k)² + hn² = 1 */
        cnc_vec_set(P1, au, -sn * r * k);
        cnc_vec_set(P1, av,  c * r * k);
        cnc_vec_set(P1, an,  hn);

        /* d²p/ds² — directed towards the center, r·k² norm */
        cnc_vec_set(P2, au, -c * r * k * k);
        cnc_vec_set(P2, av, -sn * r * k * k);
        cnc_vec_set(P2, an, 0.0);

        /* d³p/ds³ */
        cnc_vec_set(P3, au,  sn * r * k * k * k);
        cnc_vec_set(P3, av, -c * r * k * k * k);
        cnc_vec_set(P3, an, 0.0);
        return;
    }

    /* Linear segment */
    cnc_vec3_t d;
    linear_dir(seg, &d);

    pos->x = seg->p0.x + d.x * s;
    pos->y = seg->p0.y + d.y * s;
    pos->z = seg->p0.z + d.z * s;

    *P1 = d;
}

/* --- Full assessment ---------------------------------------------------- */

void interpolator_sample(const cnc_segment_t *seg, double t, cnc_sample_t *out)
{
    if (!seg || !out)
        return;

    memset(out, 0, sizeof(*out));

    scalar_state_t st;
    eval_scalar(seg, t, &st);

    cnc_point_t pos;
    cnc_vec3_t P1, P2, P3;
    geometry(seg, st.s, &pos, &P1, &P2, &P3);

    double v = st.v;
    double a = st.a;
    double j = st.j;
    double v2 = v * v;
    double v3 = v2 * v;

    out->pos = pos;

    out->vel.x = P1.x * v;
    out->vel.y = P1.y * v;
    out->vel.z = P1.z * v;

    out->acc.x = P1.x * a + P2.x * v2;
    out->acc.y = P1.y * a + P2.y * v2;
    out->acc.z = P1.z * a + P2.z * v2;

    out->jrk.x = P1.x * j + 3.0 * P2.x * a * v + P3.x * v3;
    out->jrk.y = P1.y * j + 3.0 * P2.y * a * v + P3.y * v3;
    out->jrk.z = P1.z * j + 3.0 * P2.z * a * v + P3.z * v3;

    out->phase = (uint32_t)st.phase;
    out->t_segment = t;
    out->valid = 1;
}

double interpolator_arc_length(const cnc_segment_t *seg, double t)
{
    scalar_state_t st;
    if (!seg)
        return 0.0;
    eval_scalar(seg, t, &st);
    return st.s;
}

double interpolator_speed(const cnc_segment_t *seg, double t)
{
    scalar_state_t st;
    if (!seg)
        return 0.0;
    eval_scalar(seg, t, &st);
    return st.v;
}

void interpolator_position(const cnc_segment_t *seg, double t, cnc_point_t *pos)
{
    cnc_sample_t s;
    if (!seg || !pos)
        return;
    interpolator_sample(seg, t, &s);
    *pos = s.pos;
}

void interpolator_velocity(const cnc_segment_t *seg, double t, cnc_vec3_t *vel)
{
    cnc_sample_t s;
    if (!seg || !vel)
        return;
    interpolator_sample(seg, t, &s);
    *vel = s.vel;
}

void interpolator_acceleration(const cnc_segment_t *seg, double t, cnc_vec3_t *acc)
{
    cnc_sample_t s;
    if (!seg || !acc)
        return;
    interpolator_sample(seg, t, &s);
    *acc = s.acc;
}

void interpolator_jerk(const cnc_segment_t *seg, double t, cnc_vec3_t *jrk)
{
    cnc_sample_t s;
    if (!seg || !jrk)
        return;
    interpolator_sample(seg, t, &s);
    *jrk = s.jrk;
}

double interpolator_duration(const cnc_segment_t *seg)
{
    if (!seg)
        return 0.0;
    return seg->t_total;
}

/* --- Real-time API -------------------------------------------------------- */

void interpolator_init(cnc_interpolator_t *itp,
                       const cnc_segment_t *segments, size_t n,
                       double tick_duration)
{
    memset(itp, 0, sizeof(*itp));
    itp->segments = segments;
    itp->n_segments = n;
    itp->current_segment = 0;
    itp->t_in_segment = 0.0;
    itp->tick_duration = tick_duration;
    itp->tick_count = 0;
    itp->finished = 0;
    cnc_tb_init(&itp->output);
}

int interpolator_tick(cnc_interpolator_t *itp)
{
    if (!itp || !itp->segments || itp->n_segments == 0)
        return 0;

    /* Path done: publishes the exact stop status one last time */
    if (itp->current_segment >= itp->n_segments) {
        if (!itp->finished) {
            const cnc_segment_t *last = &itp->segments[itp->n_segments - 1];
            cnc_sample_t sample;
            memset(&sample, 0, sizeof(sample));

            /* Exact final position: avoids any end-of-travel drift */
            sample.pos = last->is_dwell ? last->p0 : last->p1;
            sample.timestamp = itp->tick_count;
            sample.segment_id = (uint32_t)(itp->n_segments - 1);
            sample.phase = CNC_S_CURVE_PHASES - 1;
            sample.t_segment = last->t_total;
            sample.valid = 1;

            cnc_tb_publish(&itp->output, &sample);
            itp->tick_count++;
            itp->finished = 1;
        }
        return 0;
    }

    const cnc_segment_t *seg = &itp->segments[itp->current_segment];

    /* --- Publish the sample of the current moment (t = t_in_segment) ------- */
    cnc_sample_t sample;
    interpolator_sample(seg, itp->t_in_segment, &sample);
    sample.timestamp = itp->tick_count;
    sample.segment_id = (uint32_t)itp->current_segment;
    cnc_tb_publish(&itp->output, &sample);
    itp->tick_count++;

    /* --- Advance the time by one tick ------------------------------------------ */
    itp->t_in_segment += itp->tick_duration;

    /* Changes segment when time exceeds the duration of the current segment.
     * The rest of the time is carried over to the next segment, which preserves the
     * exact cadence (no cumulative rounding). */
    while (itp->current_segment < itp->n_segments) {
        double t_seg = itp->segments[itp->current_segment].t_total;

        if (itp->t_in_segment < t_seg - 1e-12)
            break;

        itp->t_in_segment -= t_seg;
        itp->current_segment++;

        if (itp->t_in_segment < 0.0)
            itp->t_in_segment = 0.0;
    }

    return 1;
}
