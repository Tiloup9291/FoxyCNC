/* =============================================================================
 * test_interpolator.c — UNIT tests of the interpolator + triple buffer module
 *
 * This test ONLY depends on the interpolator module (and common/): the segments
 * are built by hand. Tests that involve the parser or
 * planner are in tests/test_integration.c.
 * ============================================================================= */
#include "interpolator.h"
#include "cnc_math.h"
#include "cnc_config.h"

#include <stdio.h>
#include <math.h>
#include <string.h>

static int failures = 0;

#define CHECK(cond, msg) \
    do { \
        if (!(cond)) { \
            printf("FAILED: %s\n", msg); \
            failures++; \
        } else { \
            printf("OK: %s\n", msg); \
        } \
    } while (0)

#define CHECK_NEAR(a, b, tol, msg) \
    do { \
        if (fabs((a) - (b)) > (tol)) { \
            printf("FAILED: %s (%.9f != %.9f)\n", msg, (double)(a), (double)(b)); \
            failures++; \
        } else { \
            printf("OK: %s\n", msg); \
        } \
    } while (0)

/* Integrates the 7 phases to obtain the exact profile length */
static double integrate_length(const cnc_segment_t *seg)
{
    double jj[CNC_S_CURVE_PHASES] = {
        seg->j_max, 0.0, -seg->j_max, 0.0, -seg->j_max, 0.0, seg->j_max
    };
    double ai[CNC_S_CURVE_PHASES] = {
        0.0, seg->a_acc, seg->a_acc, 0.0, 0.0, -seg->a_dec, -seg->a_dec
    };
    double v = seg->v_start, s = 0.0;
    int i;

    for (i = 0; i < CNC_S_CURVE_PHASES; i++) {
        double T = seg->t_phase[i];
        s += v * T + 0.5 * ai[i] * T * T + jj[i] * T * T * T / 6.0;
        v += ai[i] * T + 0.5 * jj[i] * T * T;
    }
    return s;
}

/* Linear segment from (0,0,0) to +X, complete phase profile 7 */
static void make_test_segment(cnc_segment_t *seg)
{
    memset(seg, 0, sizeof(*seg));
    seg->t_phase[0] = 0.1;   /* Phase 1: jerk +J */
    seg->t_phase[1] = 0.2;   /* Phase 2: constant acceleration */
    seg->t_phase[2] = 0.1;   /* Phase 3: jerk -J */
    seg->t_phase[3] = 0.5;   /* Phase 4: constant velocity */
    seg->t_phase[4] = 0.1;   /* Phase 5: jerk -J */
    seg->t_phase[5] = 0.2;   /* Phase 6: constant deceleration */
    seg->t_phase[6] = 0.1;   /* Phase 7: jerk +J */
    seg->t_total = 1.3;

    seg->dir.x = 1.0;
    seg->j.x = 100.0;
    seg->v_max = 10.0;
    seg->a_max = 10.0;
    seg->a_acc = 10.0;
    seg->a_dec = 10.0;
    seg->j_max = 100.0;
    seg->v_start = 0.0;
    seg->v_end = 0.0;

    seg->length = integrate_length(seg);
    seg->p1.x = seg->length;
}

/* Hand-built arc: clockwise quarter circle in the given plane.
 * Center at distance r on u axis, start at angle 180°. */
static void make_test_arc(cnc_segment_t *seg, cnc_plane_t plane, double r)
{
    int au, av, an;
    cnc_plane_axes(plane, &au, &av, &an);

    memset(seg, 0, sizeof(*seg));

    seg->is_arc = 1;
    seg->arc_plane = plane;
    seg->arc_radius = r;
    seg->arc_start_angle = M_PI;
    seg->arc_sweep_angle = -M_PI / 2.0;   /* clockwise (G2) */
    seg->arc_dn = 0.0;
    seg->arc_dir = 1;

    /* Center at +r on the u axis; start = center + r·(cos180, sin180) = origin */
    cnc_point_set(&seg->arc_center, au, r);
    cnc_point_set(&seg->arc_center, av, 0.0);
    cnc_point_set(&seg->arc_center, an, 0.0);

    seg->length = r * fabs(seg->arc_sweep_angle);

    /* Simple trapezoidal profile: cruise only, velocity 10 mm/s */
    seg->v_start = 10.0;
    seg->v_end = 10.0;
    seg->v_max = 10.0;
    seg->j_max = 1000.0;
    seg->a_max = 100.0;
    seg->t_phase[3] = seg->length / 10.0;
    seg->t_total = seg->t_phase[3];

    /* Arrival: angle 90° => u = center_u, v = +r */
    cnc_point_set(&seg->p1, au, r);
    cnc_point_set(&seg->p1, av, r);
    cnc_point_set(&seg->p1, an, 0.0);
}

static void test_position_start(void)
{
    printf("test_position_start:\n");
    cnc_segment_t seg;
    make_test_segment(&seg);

    cnc_point_t pos;
    interpolator_position(&seg, 0.0, &pos);
    CHECK_NEAR(pos.x, 0.0, 1e-9, "position at t=0 = 0");
    CHECK_NEAR(pos.y, 0.0, 1e-9, "y-position = 0");
    CHECK_NEAR(pos.z, 0.0, 1e-9, "z position = 0");
}

static void test_velocity_start(void)
{
    printf("test_velocity_start:\n");
    cnc_segment_t seg;
    make_test_segment(&seg);

    cnc_vec3_t vel;
    interpolator_velocity(&seg, 0.0, &vel);
    CHECK_NEAR(vel.x, 0.0, 1e-9, "velocity at t=0 = 0");
}

static void test_acceleration_start(void)
{
    printf("test_acceleration_start:\n");
    cnc_segment_t seg;
    make_test_segment(&seg);

    cnc_vec3_t acc;
    interpolator_acceleration(&seg, 0.0, &acc);
    CHECK_NEAR(acc.x, 0.0, 1e-9, "acceleration at t=0 = 0");
}

static void test_jerk_start(void)
{
    printf("test_jerk_start:\n");
    cnc_segment_t seg;
    make_test_segment(&seg);

    cnc_vec3_t jrk;
    interpolator_jerk(&seg, 0.0, &jrk);
    CHECK_NEAR(jrk.x, 100.0, 1e-9, "jerk at t=0 = +100 (phase 1)");
}

static void test_position_phase1(void)
{
    printf("test_position_phase1:\n");
    cnc_segment_t seg;
    make_test_segment(&seg);

    /* Phase 1: t = 0.05, p = ⅙·J·t³ */
    cnc_point_t pos;
    interpolator_position(&seg, 0.05, &pos);
    double expected = (1.0 / 6.0) * 100.0 * 0.05 * 0.05 * 0.05;
    CHECK_NEAR(pos.x, expected, 1e-9, "phase position 1");
}

static void test_velocity_phase1(void)
{
    printf("test_velocity_phase1:\n");
    cnc_segment_t seg;
    make_test_segment(&seg);

    /* Phase 1: t = 0.05, v = ½·J·t² */
    cnc_vec3_t vel;
    interpolator_velocity(&seg, 0.05, &vel);
    double expected = 0.5 * 100.0 * 0.05 * 0.05;
    CHECK_NEAR(vel.x, expected, 1e-9, "velocity phase 1");
}

/* The end of the segment must coincide exactly with p1 and v_end */
static void test_segment_end(void)
{
    printf("test_segment_end:\n");
    cnc_segment_t seg;
    make_test_segment(&seg);

    cnc_point_t pos;
    cnc_vec3_t vel, acc;
    interpolator_position(&seg, seg.t_total, &pos);
    interpolator_velocity(&seg, seg.t_total, &vel);
    interpolator_acceleration(&seg, seg.t_total, &acc);

    CHECK_NEAR(pos.x, seg.length, 1e-9, "final position = length");
    CHECK_NEAR(vel.x, 0.0, 1e-9, "final velocity = 0");
    CHECK_NEAR(acc.x, 0.0, 1e-9, "final acceleration = 0");
}

/* Beyond t_total, the evaluation is limited (no extrapolation) */
static void test_clamping(void)
{
    printf("test_clamping:\n");
    cnc_segment_t seg;
    make_test_segment(&seg);

    cnc_point_t pos;
    interpolator_position(&seg, seg.t_total * 10.0, &pos);
    CHECK_NEAR(pos.x, seg.length, 1e-9, "t > t_total: bounded position");

    interpolator_position(&seg, -1.0, &pos);
    CHECK_NEAR(pos.x, 0.0, 1e-9, "t < 0: limited position");
}

/* Continuity at all phase junctions */
static void test_continuity(void)
{
    printf("test_continuity:\n");
    cnc_segment_t seg;
    make_test_segment(&seg);

    double t = 0.0;
    int i;
    double max_dp = 0.0, max_dv = 0.0, max_da = 0.0;

    for (i = 0; i < CNC_S_CURVE_PHASES - 1; i++) {
        t += seg.t_phase[i];

        cnc_point_t p1, p2;
        cnc_vec3_t v1, v2, a1, a2;
        interpolator_position(&seg, t - 1e-9, &p1);
        interpolator_position(&seg, t + 1e-9, &p2);
        interpolator_velocity(&seg, t - 1e-9, &v1);
        interpolator_velocity(&seg, t + 1e-9, &v2);
        interpolator_acceleration(&seg, t - 1e-9, &a1);
        interpolator_acceleration(&seg, t + 1e-9, &a2);

        if (fabs(p2.x - p1.x) > max_dp) max_dp = fabs(p2.x - p1.x);
        if (fabs(v2.x - v1.x) > max_dv) max_dv = fabs(v2.x - v1.x);
        if (fabs(a2.x - a1.x) > max_da) max_da = fabs(a2.x - a1.x);
    }

    CHECK_NEAR(max_dp, 0.0, 1e-6, "continuity position at phase junctions");
    CHECK_NEAR(max_dv, 0.0, 1e-6, "continuity velocity at phase junctions");
    CHECK_NEAR(max_da, 0.0, 1e-6, "acceleration continuity at phase junctions");
}

/* An arc must remain on its circle, in all three planes, and the velocity must
 * be tangent (therefore of norm equal to the scalar velocity). */
static void test_arc_geometry_all_planes(void)
{
    printf("test_arc_geometry_all_planes:\n");

    cnc_plane_t planes[3] = { CNC_PLANE_XY, CNC_PLANE_ZX, CNC_PLANE_YZ };
    const char *names[3] = { "XY (G17)", "ZX (G18)", "YZ (G19)" };
    int p;

    for (p = 0; p < 3; p++) {
        cnc_segment_t seg;
        double r = 20.0;
        make_test_arc(&seg, planes[p], r);

        int au, av, an;
        cnc_plane_axes(planes[p], &au, &av, &an);

        double max_dr = 0.0, max_dv = 0.0, max_dn = 0.0;
        int i;

        for (i = 0; i <= 100; i++) {
            double t = seg.t_total * (double)i / 100.0;
            cnc_point_t pos;
            cnc_vec3_t vel;
            interpolator_position(&seg, t, &pos);
            interpolator_velocity(&seg, t, &vel);

            double du = cnc_point_get(&pos, au) - cnc_point_get(&seg.arc_center, au);
            double dv = cnc_point_get(&pos, av) - cnc_point_get(&seg.arc_center, av);
            double dr = fabs(sqrt(du * du + dv * dv) - r);
            if (dr > max_dr) max_dr = dr;

            /* No movement on the normal (planar arc, no helix) */
            double dn = fabs(cnc_point_get(&pos, an));
            if (dn > max_dn) max_dn = dn;

            /* |v| must be worth the scalar velocity (10 mm/s at cruise) */
            double dvn = fabs(cnc_vec_norm(&vel) - 10.0);
            if (dvn > max_dv) max_dv = dvn;
        }

        char msg[128];
        snprintf(msg, sizeof(msg), "%s: stay on the circle", names[p]);
        CHECK_NEAR(max_dr, 0.0, 1e-9, msg);

        snprintf(msg, sizeof(msg), "%s: normal unchanged", names[p]);
        CHECK_NEAR(max_dn, 0.0, 1e-9, msg);

        snprintf(msg, sizeof(msg), "%s: |v| = scalar velocity", names[p]);
        CHECK_NEAR(max_dv, 0.0, 1e-9, msg);

        /* Exact arrival */
        cnc_point_t pend;
        interpolator_position(&seg, seg.t_total, &pend);
        snprintf(msg, sizeof(msg), "%s: arrival = p1", names[p]);
        CHECK_NEAR(cnc_point_distance(&pend, &seg.p1), 0.0, 1e-9, msg);
    }
}

/* On an arc traveled at constant velocity, the acceleration is purely
 * centripetal: of v²/r norm and directed towards the center. */
static void test_arc_centripetal(void)
{
    printf("test_arc_centripetal:\n");

    cnc_segment_t seg;
    double r = 20.0, v = 10.0;
    make_test_arc(&seg, CNC_PLANE_XY, r);

    cnc_vec3_t acc;
    cnc_point_t pos;
    interpolator_acceleration(&seg, seg.t_total * 0.5, &acc);
    interpolator_position(&seg, seg.t_total * 0.5, &pos);

    CHECK_NEAR(cnc_vec_norm(&acc), v * v / r, 1e-9, "|a| = v²/r");

    /* Direction: from position to center */
    cnc_vec3_t to_center;
    cnc_point_sub(&seg.arc_center, &pos, &to_center);
    cnc_vec_normalize(&to_center, &to_center);

    cnc_vec3_t a_dir;
    cnc_vec_normalize(&acc, &a_dir);
    CHECK_NEAR(cnc_vec_dot(&a_dir, &to_center), 1.0, 1e-9,
               "acceleration directed towards the center");
}

/* A pause segment (G4) must remain still */
static void test_dwell(void)
{
    printf("test_dwell:\n");

    cnc_segment_t seg;
    memset(&seg, 0, sizeof(seg));
    seg.is_dwell = 1;
    seg.dwell_time = 0.5;
    seg.t_total = 0.5;
    seg.t_phase[0] = 0.5;
    seg.p0.x = 12.0;
    seg.p0.y = -3.0;
    seg.p0.z = 7.0;
    seg.p1 = seg.p0;

    cnc_point_t pos;
    cnc_vec3_t vel;
    interpolator_position(&seg, 0.25, &pos);
    interpolator_velocity(&seg, 0.25, &vel);

    CHECK_NEAR(cnc_point_distance(&pos, &seg.p0), 0.0, 1e-12, "pause: still");
    CHECK_NEAR(cnc_vec_norm(&vel), 0.0, 1e-12, "pause: zero velocity");
}

static void test_triple_buffer(void)
{
    printf("test_triple_buffer:\n");
    cnc_triple_buffer_t tb;
    cnc_tb_init(&tb);

    cnc_sample_t s1, s2, s3, out;
    memset(&s1, 0, sizeof(s1));
    memset(&s2, 0, sizeof(s2));
    memset(&s3, 0, sizeof(s3));

    s1.pos.x = 1.0; s1.valid = 1;
    s2.pos.x = 2.0; s2.valid = 1;
    s3.pos.x = 3.0; s3.valid = 1;

    cnc_tb_publish(&tb, &s1);
    CHECK(cnc_tb_read(&tb, &out) == 1, "valid reading");
    CHECK_NEAR(out.pos.x, 1.0, 1e-9, "value read = 1.0");

    cnc_tb_publish(&tb, &s2);
    cnc_tb_publish(&tb, &s3);
    CHECK(cnc_tb_read(&tb, &out) == 1, "valid reading 2");
    CHECK_NEAR(out.pos.x, 3.0, 1e-9, "value read = 3.0 (last published)");
}

static void test_interpolator_tick(void)
{
    printf("test_interpolator_tick:\n");
    cnc_segment_t segs[2];
    make_test_segment(&segs[0]);
    make_test_segment(&segs[1]);
    /* Chain the two segments to remain geometrically continuous */
    segs[1].p0.x = segs[0].p1.x;
    segs[1].p1.x = segs[0].p1.x + segs[1].length;

    cnc_interpolator_t itp;
    interpolator_init(&itp, segs, 2, 0.001);

    /* The first tick publishes the status at t = 0 */
    int running = interpolator_tick(&itp);
    cnc_sample_t first;
    CHECK(running == 1, "first active tick");
    CHECK(cnc_tb_read(&itp.output, &first) == 1, "first sample published");
    CHECK_NEAR(first.pos.x, 0.0, 1e-12, "first sample at t = 0");

    for (int i = 0; i < 99 && running; i++)
        running = interpolator_tick(&itp);

    CHECK(running == 1, "always running after 0.1s");

    for (int i = 0; i < 3000 && running; i++)
        running = interpolator_tick(&itp);

    CHECK(running == 0, "done after all segments");

    cnc_sample_t out;
    cnc_tb_read(&itp.output, &out);
    CHECK_NEAR(out.pos.x, segs[1].p1.x, 1e-9,
               "last sample = exact final position");
}

int main(void)
{
    printf("=== Interpolator Tests ===\n\n");

    test_position_start();
    test_velocity_start();
    test_acceleration_start();
    test_jerk_start();
    test_position_phase1();
    test_velocity_phase1();
    test_segment_end();
    test_clamping();
    test_continuity();
    test_arc_geometry_all_planes();
    test_arc_centripetal();
    test_dwell();
    test_triple_buffer();
    test_interpolator_tick();

    printf("\n%s (%d FAILED)\n",
           failures == 0 ? "SUCCESS" : "FAILURE", failures);
    return failures == 0 ? 0 : 1;
}
