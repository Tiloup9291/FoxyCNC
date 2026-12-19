/* =============================================================================
 * test_integration.c — Integration tests parser → planner → interpolator
 *
 * This file is the ONLY one to combine all three modules; it is only compiled
 * if parser, planner and interpolator are all enabled (see configure).
 * The unit tests of each module remain independent.
 *
 * Coverage:
 *   - direction of rotation of the arcs (G2/G3) in the three planes G17/G18/G19,
 *     including G18's "ZX" plane trap;
 *   - propellers: constant radius, linear normal axis, exact arrival;
 *   - absence of position jump on a complete path;
 *   - blending of corners by clothoid (G64 P): from the G-code line
 *     to samples, deviation from programmed path, continuity
 *     complete at the junctions and save cycle time.
 * ============================================================================= */
#include "gcode_parser.h"
#include "planner.h"
#include "interpolator.h"
#include "cnc_math.h"
#include "cnc_clothoid.h"
#include "cnc_config.h"


#include <stdio.h>
#include <string.h>
#include <math.h>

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

static void std_cfg(planner_config_t *cfg)
{
    planner_config_init(cfg);
    cfg->v_max = 100.0;
    cfg->a_max = 1000.0;
    cfg->j_max = 10000.0;
}

/* Schedules a given G-code program as lines */
static int plan_lines(const char **lines, size_t n_lines,
                      const planner_config_t *cfg,
                      cnc_segment_t *segs, size_t max_segs)
{
    gcode_block_t blocks[64];
    int n = 0;
    size_t i;

    for (i = 0; i < n_lines && n < 64; i++)
        if (gcode_parse_line(lines[i], &blocks[n]) == 0)
            n++;

    return planner_plan(blocks, (size_t)n, cfg, segs, max_segs);
}

/* Distance to the center of the arc, measured IN the plane of the arc */
static double radius_in_plane(const cnc_segment_t *seg, const cnc_point_t *p)
{
    int au, av, an;
    cnc_plane_axes(seg->arc_plane, &au, &av, &an);

    double du = cnc_point_get(p, au) - cnc_point_get(&seg->arc_center, au);
    double dv = cnc_point_get(p, av) - cnc_point_get(&seg->arc_center, av);
    return sqrt(du * du + dv * dv);
}

/* --- Direction of rotation ------------------------------------------------------- */

/* Non-regression: a G2 arc must rotate in the CLOCKWISE direction.
 * The historical bug reversed the direction: the arc ended opposite the point
 * requested, causing a position jump of 2·r. */
static void test_arc_direction_g17(void)
{
    printf("test_arc_direction_g17:\n");

    /* Start (0,0), center (25,0): start angle 180°.
     * G2 (clockwise) => the angle DECREASES 180° → 90°, arrival in (25,25). */
    const char *lines[] = { "G17", "G90", "G2 X25 Y25 I25 J0 F100" };

    planner_config_t cfg;
    std_cfg(&cfg);

    cnc_segment_t segs[4];
    int n = plan_lines(lines, 3, &cfg, segs, 4);
    CHECK(n == 1, "1 arc segment produced");
    if (n != 1)
        return;

    CHECK(segs[0].arc_plane == CNC_PLANE_XY, "XY plane");
    CHECK_NEAR(segs[0].arc_sweep_angle, -M_PI / 2.0, 1e-9, "sweep = -90° (clockwise)");

    cnc_point_t p0, pm, p1;
    interpolator_position(&segs[0], 0.0, &p0);
    interpolator_position(&segs[0], segs[0].t_total * 0.5, &pm);
    interpolator_position(&segs[0], segs[0].t_total, &p1);

    CHECK_NEAR(p0.x, 0.0, 1e-6, "start X = 0");
    CHECK_NEAR(p0.y, 0.0, 1e-6, "start Y = 0");
    CHECK_NEAR(p1.x, 25.0, 1e-6, "end X = 25");
    CHECK_NEAR(p1.y, 25.0, 1e-6, "end Y = 25 (and not -25: correct meaning)");
    CHECK_NEAR(radius_in_plane(&segs[0], &pm), 25.0, 1e-6, "middle on the circle");
}

/* G18: the plane is “ZX” (u = Z, v = X, normal +Y), and NOT “XZ”.
 * Start (0,0,0), center in Z = 25 (K25): start angle 180° in (Z,X).
 * G2 => the angle decreases 180° → 90°, which gives Z = 25 and X = +25. */
static void test_arc_direction_g18(void)
{
    printf("test_arc_direction_g18:\n");

    const char *lines[] = { "G18", "G90", "G2 X25 Z25 I0 K25 F100" };

    planner_config_t cfg;
    std_cfg(&cfg);

    cnc_segment_t segs[4];
    int n = plan_lines(lines, 3, &cfg, segs, 4);
    CHECK(n == 1, "1 arc segment produced");
    if (n != 1)
        return;

    CHECK(segs[0].arc_plane == CNC_PLANE_ZX, "ZX plane");
    CHECK_NEAR(segs[0].arc_radius, 25.0, 1e-9, "radius = 25");
    CHECK_NEAR(segs[0].arc_sweep_angle, -M_PI / 2.0, 1e-9, "sweep = -90° (clockwise)");

    cnc_point_t p0, pm, p1;
    interpolator_position(&segs[0], 0.0, &p0);
    interpolator_position(&segs[0], segs[0].t_total * 0.5, &pm);
    interpolator_position(&segs[0], segs[0].t_total, &p1);

    CHECK_NEAR(p0.x, 0.0, 1e-6, "start X = 0");
    CHECK_NEAR(p0.z, 0.0, 1e-6, "start Z = 0");
    CHECK_NEAR(p1.x, 25.0, 1e-6, "end X = +25 (correct ZX direction)");
    CHECK_NEAR(p1.z, 25.0, 1e-6, "end Z = 25");
    CHECK_NEAR(p1.y, 0.0, 1e-9, "Y unchanged (plane normal)");
    CHECK_NEAR(radius_in_plane(&segs[0], &pm), 25.0, 1e-6, "middle on the circle");
}

/* G19: YZ plane (u = Y, v = Z, normal +X).
 * Start (0,0,0), center in Y = 25 (J25): start angle 180° in (Y,Z).
 * G2 => the angle decreases 180° → 90°, which gives Y = 25 and Z = +25. */
static void test_arc_direction_g19(void)
{
    printf("test_arc_direction_g19:\n");

    const char *lines[] = { "G19", "G90", "G2 Y25 Z25 J25 K0 F100" };

    planner_config_t cfg;
    std_cfg(&cfg);

    cnc_segment_t segs[4];
    int n = plan_lines(lines, 3, &cfg, segs, 4);
    CHECK(n == 1, "1 arc segment produced");
    if (n != 1)
        return;

    CHECK(segs[0].arc_plane == CNC_PLANE_YZ, "YZ plane");
    CHECK_NEAR(segs[0].arc_radius, 25.0, 1e-9, "radius = 25");
    CHECK_NEAR(segs[0].arc_sweep_angle, -M_PI / 2.0, 1e-9, "sweep = -90° (clockwise)");

    cnc_point_t p0, pm, p1;
    interpolator_position(&segs[0], 0.0, &p0);
    interpolator_position(&segs[0], segs[0].t_total * 0.5, &pm);
    interpolator_position(&segs[0], segs[0].t_total, &p1);

    CHECK_NEAR(p0.y, 0.0, 1e-6, "start Y = 0");
    CHECK_NEAR(p0.z, 0.0, 1e-6, "start Z = 0");
    CHECK_NEAR(p1.y, 25.0, 1e-6, "end Y = 25");
    CHECK_NEAR(p1.z, 25.0, 1e-6, "end Z = +25 (correct YZ direction)");
    CHECK_NEAR(p1.x, 0.0, 1e-9, "X unchanged (plane normal)");
    CHECK_NEAR(radius_in_plane(&segs[0], &pm), 25.0, 1e-6, "middle on the circle");
}

/* G3 must rotate in the opposite direction to G2, in each plane */
static void test_arc_g3_opposite(void)
{
    printf("test_arc_g3_opposite:\n");

    struct { const char *plane; const char *g2; const char *g3; } cases[] = {
        { "G17", "G2 X25 Y25 I25 J0 F100", "G3 X25 Y25 I25 J0 F100" },
        { "G18", "G2 X25 Z25 I0 K25 F100", "G3 X25 Z25 I0 K25 F100" },
        { "G19", "G2 Y25 Z25 J25 K0 F100", "G3 Y25 Z25 J25 K0 F100" },
    };
    size_t c;

    planner_config_t cfg;
    std_cfg(&cfg);

    for (c = 0; c < 3; c++) {
        const char *l2[] = { cases[c].plane, "G90", cases[c].g2 };
        const char *l3[] = { cases[c].plane, "G90", cases[c].g3 };
        cnc_segment_t s2[4], s3[4];

        int n2 = plan_lines(l2, 3, &cfg, s2, 4);
        int n3 = plan_lines(l3, 3, &cfg, s3, 4);

        char msg[128];
        snprintf(msg, sizeof(msg), "%s: G2 and G3 produce a segment", cases[c].plane);
        CHECK(n2 == 1 && n3 == 1, msg);
        if (n2 != 1 || n3 != 1)
            continue;

        snprintf(msg, sizeof(msg), "%s: sweep of opposite signs", cases[c].plane);
        CHECK(s2[0].arc_sweep_angle * s3[0].arc_sweep_angle < 0.0, msg);

        /* The G3 travels the complementary arc (270°): same arrival, longer path */
        snprintf(msg, sizeof(msg), "%s: G3 traverses the complement (longer 3x)",
                 cases[c].plane);
        CHECK_NEAR(s3[0].length, 3.0 * s2[0].length, 1e-6, msg);
    }
}

/* --- Propellers ---------------------------------------------------------------- */

/* A helix = a complete turn in the plane + an advance along the normal.
 * We check that the radius remains constant, that the normal coordinate progresses
 * linearly with the arc length, that the length is the length
 * of helix (and not that of the projection), and that the arrival is exact. */
static void check_helix(const char *label, const char **lines, size_t n_lines,
                        int normal_axis, double expected_dn)
{
    printf("%s:\n", label);

    planner_config_t cfg;
    std_cfg(&cfg);
    cfg.v_max = 60.0;

    cnc_segment_t segs[4];
    int n = plan_lines(lines, n_lines, &cfg, segs, 4);
    CHECK(n == 1, "1 helix segment produced");
    if (n != 1)
        return;

    const cnc_segment_t *s = &segs[0];
    double r = s->arc_radius;

    /* Length = hypotenuse (projected arc, normal lead) */
    double arc_len = r * fabs(s->arc_sweep_angle);
    CHECK_NEAR(s->length, sqrt(arc_len * arc_len + expected_dn * expected_dn),
               1e-9, "length = length of helix (not the projection)");
    CHECK_NEAR(s->arc_dn, expected_dn, 1e-9, "no helix along normal");
    CHECK_NEAR(fabs(s->arc_sweep_angle), 2.0 * M_PI, 1e-9, "full turn");

    /* Sweep: constant radius and linear normal in arc length */
    double max_dr = 0.0, max_dn_err = 0.0;
    double n0 = cnc_point_get(&s->p0, normal_axis);
    int i;

    for (i = 0; i <= 200; i++) {
        double t = s->t_total * (double)i / 200.0;
        cnc_point_t p;
        interpolator_position(s, t, &p);

        double dr = fabs(radius_in_plane(s, &p) - r);
        if (dr > max_dr)
            max_dr = dr;

        /* The normal must be n0 + dn·(s/L) */
        double sl = interpolator_arc_length(s, t);
        double expect = n0 + expected_dn * (sl / s->length);
        double dn_err = fabs(cnc_point_get(&p, normal_axis) - expect);
        if (dn_err > max_dn_err)
            max_dn_err = dn_err;
    }

    CHECK_NEAR(max_dr, 0.0, 1e-9, "constant radius over the entire helix");
    CHECK_NEAR(max_dn_err, 0.0, 1e-9, "linear normal feedrate on abscissa");

    /* Exact arrival */
    cnc_point_t pend;
    interpolator_position(s, s->t_total, &pend);
    CHECK_NEAR(cnc_point_get(&pend, normal_axis), n0 + expected_dn, 1e-6,
               "exact final normal coordinate");
    CHECK_NEAR(cnc_point_distance(&pend, &s->p1), 0.0, 1e-6, "arrival = p1");
}

static void test_helix_g17(void)
{
    /* Complete turn in XY, descent of 4 mm in Z */
    const char *lines[] = { "G17", "G90", "G2 X0 Y0 Z-4 I25 J0 F60" };
    check_helix("test_helix_g17 (Z axis)", lines, 3, CNC_AXIS_Z, -4.0);
}

static void test_helix_g18(void)
{
    /* Full turn in ZX, 4 mm feed in Y */
    const char *lines[] = { "G18", "G90", "G2 X0 Z0 Y4 I0 K25 F60" };
    check_helix("test_helix_g18 (Y axis)", lines, 3, CNC_AXIS_Y, 4.0);
}

static void test_helix_g19(void)
{
    /* Full turn in YZ, feed -4 mm in X */
    const char *lines[] = { "G19", "G90", "G2 Y0 Z0 X-4 J25 K0 F60" };
    check_helix("test_helix_g19 (X axis)", lines, 3, CNC_AXIS_X, -4.0);
}

/* --- Robustness ------------------------------------------------------------- */

/* An arc whose offsets do not concern the active plane must be rejected
 * explicitly, rather than producing a fanciful path. */
static void test_arc_offsets_wrong_plane(void)
{
    printf("test_arc_offsets_wrong_plane:\n");

    planner_config_t cfg;
    std_cfg(&cfg);
    cnc_segment_t segs[4];

    /* G18 (ZX plane) expects K and/or I; here only J is provided → rejection */
    const char *bad[] = { "G18", "G90", "G2 X10 Z10 J5 F100" };
    CHECK(plan_lines(bad, 3, &cfg, segs, 4) < 0,
          "G18 with J offset only: rejected");

    /* G19 (plane YZ) waits for J and/or K; here only I is provided → rejection */
    const char *bad2[] = { "G19", "G90", "G2 Y10 Z10 I5 F100" };
    CHECK(plan_lines(bad2, 3, &cfg, segs, 4) < 0,
          "G19 with offset I only: rejected");

    /* Arrival point outside the circle → rejection */
    const char *bad3[] = { "G17", "G90", "G2 X50 Y0 I5 J0 F100" };
    CHECK(plan_lines(bad3, 3, &cfg, segs, 4) < 0,
          "arrival outside the circle: rejected");

    /* The same arc, correct, must pass */
    const char *good[] = { "G18", "G90", "G2 X25 Z25 I0 K25 F100" };
    CHECK(plan_lines(good, 3, &cfg, segs, 4) == 1,
          "G18 with K offset: accepted");
}

/* The plane is a persistent mode: it must remain active from one block to the next */
static void test_plane_is_modal(void)
{
    printf("test_plane_is_modal:\n");

    /* After the 1st arc we are in (25, 0, 25), then in (30, 0, 25).
     * The 2nd arc has center (X=30, Z=0) — offsets K-25 and I0 in the ZX plane
     * — and makes a U-turn counterclockwise to (X=30, Z=-25). */
    const char *lines[] = {
        "G18", "G90",
        "G2 X25 Z25 I0 K25 F100",
        "G1 X30 F100",
        "G3 X30 Z-25 I0 K-25 F100"   /* always in the ZX plane */
    };

    planner_config_t cfg;
    std_cfg(&cfg);

    cnc_segment_t segs[8];
    int n = plan_lines(lines, 5, &cfg, segs, 8);
    CHECK(n == 3, "3 product segments");
    if (n != 3)
        return;

    CHECK(segs[0].arc_plane == CNC_PLANE_ZX, "1st arc: ZX plane");
    CHECK(segs[1].is_arc == 0, "linear intermediate segment");
    CHECK(segs[2].arc_plane == CNC_PLANE_ZX, "2nd arc: ZX plane preserved");
    CHECK(segs[2].arc_sweep_angle > 0.0, "2nd arc: G3 => positive sweep");
    CHECK_NEAR(segs[2].p1.z, -25.0, 1e-9, "2nd arc: arrival Z = -25");
}

/* --- Continuity on complete path ------------------------------------ */

static void test_no_position_jump(void)
{
    printf("test_no_position_jump:\n");

    const char *lines[] = {
        "G17", "G90", "G61",
        "G1 Z-5 F800",
        "G1 X100 F800",
        "G2 X75 Y25 I0 J25 F800",
        "G3 X50 Y0 I0 J-25 F800",
        "G3 X50 Y50 I0 J25 F800",
        "G2 X50 Y0 I0 J-25 F800",
        "G18",
        "G2 X60 Z-15 I10 K0 F800",   /* arc in the ZX plane */
        "G17",
        "G1 Z0 F800",
        "G0 X0 Y0"
    };

    planner_config_t cfg;
    std_cfg(&cfg);

    static cnc_segment_t segs[32];
    int n_segs = plan_lines(lines, sizeof(lines) / sizeof(lines[0]), &cfg, segs, 32);
    CHECK(n_segs > 0, "planned path");
    if (n_segs <= 0)
        return;

    /* Geometric continuity of the chain */
    double max_gap = 0.0;
    int k;
    for (k = 1; k < n_segs; k++) {
        double d = cnc_point_distance(&segs[k - 1].p1, &segs[k].p0);
        if (d > max_gap)
            max_gap = d;
    }
    CHECK_NEAR(max_gap, 0.0, 1e-9, "p1[i] == p0[i+1] (no jump)");

    /* Complete sampling */
    double dt = 0.001;
    cnc_interpolator_t itp;
    interpolator_init(&itp, segs, (size_t)n_segs, dt);

    cnc_sample_t prev;
    memset(&prev, 0, sizeof(prev));
    int have_prev = 0;
    double max_dp = 0.0, max_v = 0.0, max_a = 0.0;
    int running = 1;
    long tick = 0;

    while (tick < 200000) {
        running = interpolator_tick(&itp);

        cnc_sample_t s;
        if (cnc_tb_read(&itp.output, &s)) {
            if (have_prev) {
                double dp = cnc_point_distance(&prev.pos, &s.pos);
                if (dp > max_dp) max_dp = dp;
            }
            double vn = cnc_vec_norm(&s.vel);
            double an = cnc_vec_norm(&s.acc);
            if (vn > max_v) max_v = vn;
            if (an > max_a) max_a = an;

            prev = s;
            have_prev = 1;
        }

        tick++;
        if (!running)
            break;
    }

    CHECK(max_dp <= cfg.v_max * dt * 1.001,
          "no position jump (dp <= v_max·dt)");
    CHECK(max_v <= cfg.v_max * 1.001, "|v| <= v_max");
    CHECK(max_a <= cfg.a_max * 1.001, "|a| <= a_max");

    CHECK_NEAR(prev.pos.x, 0.0, 1e-6, "end position X = 0");
    CHECK_NEAR(prev.pos.y, 0.0, 1e-6, "end position Y = 0");
    CHECK_NEAR(prev.pos.z, 0.0, 1e-6, "final position Z = 0");
    CHECK_NEAR(cnc_vec_norm(&prev.vel), 0.0, 1e-6, "zero final velocity");
}

/* --- Non-regression: acceleration jump at inflections --------------------
 *
 * Program reported in real use. It connects in G64 TANGENT arcs including
 * the curvature reverses (G2 → G3, then G3 → G2). The tangent being continuous,
 * the angle criterion does not restrict anything: without limit on the jump in curvature, the
 * junction was crossed at 100 mm/s and the acceleration switched from +400 to
 * −400 mm/s² in one tick, i.e. a step of 800 mm/s² (implicit jerk of
 * 800 000 mm/s³, 80× the configured j_max).
 *
 * We check three things here:
 *   1. the acceleration jump is bounded by a_jump_max;
 *   2. the junction between two arcs with the SAME center is not wrongly clamped;
 *   3. the path is not modified (the remedy slows down, it does not deviate).
 */
static void test_regression_curvature_inflection(void)
{
    printf("test_regression_curvature_inflection:\n");

    const char *lines[] = {
        "G90", "G64",
        "G1 Z-5 F800 E1500",
        "G1 X100 F800",
        "G2 X75 Y-25 I-25 J0 F800",    /* → inflection at exit */
        "G3 X50 Y-50 I0 J-25 F800",
        "G3 X100 Y-50 I25 J0 F800",    /* same center as the previous one */
        "G2 X150 Y-50 I25 J0 F800",    /* → inflection */
        "G1 Z0 F800",
        "G0 X0 Y0"
    };

    planner_config_t cfg;
    std_cfg(&cfg);
    cfg.blend_velocity = 5.0;
    cfg.a_jump_max = 100.0;

    static cnc_segment_t segs[32];
    int n_segs = plan_lines(lines, sizeof(lines) / sizeof(lines[0]),
                            &cfg, segs, 32);
    CHECK(n_segs == 8, "8 product segments");
    if (n_segs != 8)
        return;

    /* --- 2. The arcs [3] and [4] share the same center: no clamping --- */
    CHECK(segs[3].is_arc && segs[4].is_arc, "segments 3 and 4 are arcs");
    CHECK_NEAR(segs[3].arc_center.x, segs[4].arc_center.x, 1e-9,
               "arcs 3 and 4: same center");
    CHECK_NEAR(segs[3].arc_center.y, segs[4].arc_center.y, 1e-9,
               "arcs 3 and 4: same center Y");
    CHECK_NEAR(segs[3].v_end, planner_segment_vel_limit(&segs[3], &cfg), 1e-6,
               "continuous curvature: junction NOT clamped (full velocity)");

    /* --- 3. Path unchanged -------------------------------------------- */
    double max_gap = 0.0;
    int k;
    for (k = 1; k < n_segs; k++) {
        double d = cnc_point_distance(&segs[k - 1].p1, &segs[k].p0);
        if (d > max_gap)
            max_gap = d;
    }
    CHECK_NEAR(max_gap, 0.0, 1e-9, "path intact (p1[i] == p0[i+1])");

    /* --- 1. The acceleration jump is limited -------------------------------- */
    double dt = 0.001;
    cnc_interpolator_t itp;
    interpolator_init(&itp, segs, (size_t)n_segs, dt);

    cnc_sample_t prev;
    memset(&prev, 0, sizeof(prev));
    int have_prev = 0;
    double max_da = 0.0, max_dp = 0.0, max_v = 0.0, max_a = 0.0;
    long tick = 0, at_da = 0;
    int running = 1;

    while (tick < 200000) {
        running = interpolator_tick(&itp);

        cnc_sample_t s;
        if (cnc_tb_read(&itp.output, &s)) {
            if (have_prev) {
                cnc_vec3_t da;
                cnc_vec_sub(&s.acc, &prev.acc, &da);
                double dan = cnc_vec_norm(&da);
                if (dan > max_da) { max_da = dan; at_da = tick; }

                double dp = cnc_point_distance(&prev.pos, &s.pos);
                if (dp > max_dp) max_dp = dp;
            }
            double vn = cnc_vec_norm(&s.vel);
            double an = cnc_vec_norm(&s.acc);
            if (vn > max_v) max_v = vn;
            if (an > max_a) max_a = an;

            prev = s;
            have_prev = 1;
        }

        tick++;
        if (!running)
            break;
    }

    /* Terminal: the tangential jerk on a tick, the radial jerk (2·v·a·κ), and
     * the authorized curvature step. Without the correction, we measured 800. */
    double lim = cfg.j_max * dt * 3.0 + cfg.a_jump_max * 1.01;
    char msg[160];
    snprintf(msg, sizeof(msg),
             "bounded acceleration jump: %.3f <= %.3f mm/s² (was 800) [tick %ld]",
             max_da, lim, at_da);
    CHECK(max_da <= lim, msg);

    /* The correction must not degrade the other invariants */
    CHECK(max_dp <= cfg.v_max * dt * 1.001, "no position jump");
    CHECK(max_v <= cfg.v_max * 1.001, "|v| <= v_max");
    CHECK(max_a <= cfg.a_max * 1.001, "|a| <= a_max");
    CHECK_NEAR(prev.pos.x, 0.0, 1e-6, "return X = 0");
    CHECK_NEAR(prev.pos.y, 0.0, 1e-6, "return Y = 0");
    CHECK_NEAR(prev.pos.z, 0.0, 1e-6, "return Z = 0");
}

/* --- Non-regression: |j⃗| <= j_max on a curved path ---------------
 *
 * This was the “known limit” of the project: on an arc, the third derivative
 * of the position is worth
 *
 *     p‴ = (j_profile − κ²v³)·T⃗ + 3·κ·a·v·N⃗
 *
 * and only `j_profil` was bounded. At 158 mm/s on r = 25 mm, the only term of
 * rotation was worth v³/r² = 6324 mm/s³ — i.e. 2× the announced j_max.
 *
 * The test measures the ANALYTICAL jerk provided by the interpolator (and not a
 * finite difference): it is exactly the magnitude that the coupled resolution
 * (v, a, j) of the planner must limit. The junctions are identified by the
 * segment_id, never by the amplitude of the step.
 */
static void test_jerk_bounded_on_arcs(void)
{
    printf("test_jerk_bounded_on_arcs:\n");

    /* The demo path: lines, quarters and semi-circles r = 25,
     * inflections G2<->G3 and arcs with the same center. */
    const char *lines[] = {
        "G90", "G64",
        "G1 Z-5 F400 E800",
        "G1 X100 F400",
        "G2 X75 Y-25 I-25 J0 F400",
        "G3 X50 Y-50 I0 J-25 F400",
        "G3 X100 Y-50 I25 J0 F400",
        "G2 X150 Y-50 I25 J0 F400",
        "G1 Z0 F400",
        "G0 X0 Y0"
    };

    planner_config_t cfg;
    planner_config_init(&cfg);
    cfg.v_max = 1500.0;
    cfg.a_max = 2000.0;
    cfg.j_max = 3000.0;        /* deliberately “soft” in jerk */
    cfg.blend_velocity = 5.0;

    static cnc_segment_t segs[32];
    int n_segs = plan_lines(lines, sizeof(lines) / sizeof(lines[0]),
                            &cfg, segs, 32);
    CHECK(n_segs == 8, "8 product segments");
    if (n_segs != 8)
        return;

    double dt = 0.001;
    double a_jump = (cfg.a_jump_max > 0.0)
                  ? cfg.a_jump_max
                  : cfg.j_max * CNC_DEFAULT_AJUMP_TIME;

    cnc_interpolator_t itp;
    interpolator_init(&itp, segs, (size_t)n_segs, dt);

    cnc_sample_t prev;
    memset(&prev, 0, sizeof(prev));
    int have_prev = 0;

    double max_j = 0.0, max_v = 0.0, max_a = 0.0;
    double max_dp = 0.0, in_seg_dv = 0.0, in_seg_da = 0.0;
    double jump_dv = 0.0, jump_da = 0.0;
    long tick = 0, at_j = 0;
    int running = 1;

    while (tick < 200000) {
        running = interpolator_tick(&itp);

        cnc_sample_t s;
        if (cnc_tb_read(&itp.output, &s)) {
            double jn = cnc_vec_norm(&s.jrk);
            if (jn > max_j) { max_j = jn; at_j = tick; }

            double vn = cnc_vec_norm(&s.vel);
            double an = cnc_vec_norm(&s.acc);
            if (vn > max_v) max_v = vn;
            if (an > max_a) max_a = an;

            if (have_prev) {
                double dp = cnc_point_distance(&prev.pos, &s.pos);
                if (dp > max_dp) max_dp = dp;

                cnc_vec3_t dv, da;
                cnc_vec_sub(&s.vel, &prev.vel, &dv);
                cnc_vec_sub(&s.acc, &prev.acc, &da);
                double dvn = cnc_vec_norm(&dv);
                double dan = cnc_vec_norm(&da);

                if (s.segment_id != prev.segment_id) {
                    if (dvn > jump_dv) jump_dv = dvn;
                    if (dan > jump_da) jump_da = dan;
                } else {
                    if (dvn > in_seg_dv) in_seg_dv = dvn;
                    if (dan > in_seg_da) in_seg_da = dan;
                }
            }

            prev = s;
            have_prev = 1;
        }

        tick++;
        if (!running)
            break;
    }

    char msg[192];

    /* THE point of the correction: the total jerk is limited, arcs included. */
    snprintf(msg, sizeof(msg),
             "|j| = %.1f <= j_max = %.1f mm/s³ (was 9324) [tick %ld]",
             max_j, cfg.j_max, at_j);
    CHECK(max_j <= cfg.j_max * 1.001, msg);

    /* No regression on other invariants */
    snprintf(msg, sizeof(msg), "|v| = %.1f <= v_max", max_v);
    CHECK(max_v <= cfg.v_max * 1.001, msg);

    snprintf(msg, sizeof(msg), "|a| = %.1f <= a_max", max_a);
    CHECK(max_a <= cfg.a_max * 1.001, msg);

    snprintf(msg, sizeof(msg), "no position jump (%.6f mm/tick)", max_dp);
    CHECK(max_dp <= cfg.v_max * dt * 1.001, msg);

    /* INSIDE a segment, velocity and acceleration remain smooth.
     * This is what failed when the profile was calculated with a jerk and
     * replayed by the interpolator with another: the arc length was
     * clipped and produced a discontinuity IN THE MIDDLE of the segment. */
    snprintf(msg, sizeof(msg),
             "intra-segment: |Δv| = %.6f <= a_max·dt = %.4f",
             in_seg_dv, cfg.a_max * dt);
    CHECK(in_seg_dv <= cfg.a_max * dt * 1.05, msg);

    snprintf(msg, sizeof(msg),
             "intra-segment: |Δa| = %.6f <= j_max·dt = %.4f",
             in_seg_da, cfg.j_max * dt);
    CHECK(in_seg_da <= cfg.j_max * dt * 1.05, msg);

    /* At the junctions, the two jumps remain within their respective boundaries */
    snprintf(msg, sizeof(msg),
             "junction: |Δv| = %.6f <= blend_velocity = %.4f",
             jump_dv, cfg.blend_velocity);
    CHECK(jump_dv <= cfg.blend_velocity * 1.001 + cfg.a_max * dt, msg);

    snprintf(msg, sizeof(msg),
             "junction: |Δa| = %.6f <= a_jump_max = %.4f", jump_da, a_jump);
    CHECK(jump_da <= a_jump * 1.01 + cfg.j_max * dt, msg);

    CHECK_NEAR(prev.pos.x, 0.0, 1e-6, "return X = 0");
    CHECK_NEAR(prev.pos.y, 0.0, 1e-6, "return Y = 0");
    CHECK_NEAR(prev.pos.z, 0.0, 1e-6, "return Z = 0");
}

/* --- Blending of corners by clothoid (G64 P) ----------------------------
 *
 * The unit tests of the planner prove the GEOMETRY of the blend (insertion,
 * symmetry, deviation, continuity of κ⃗). What remains to be established here is the chain
 * COMPLETE: Does a “G64 P0.5” line written to a G-code file produce
 * well, tick by tick, a path of which
 *
 *   - the deviation from the PROGRAMMED path is <= P (contract ISO);
 *   - the velocity AND the acceleration are continuous at the junctions of the blend,
 *     that is to say that `blend_velocity` and `a_jump_max` no longer intervene;
 *   - the analytical jerk remains <= j_max, term σv³ of the blend included;
 *   - the cycle time is SHORTER than with the exact corner — otherwise everything
 *     the exercise would have no point.
 */

/* Distance from point to segment [a, b] */
static double dist_pt_seg(const cnc_point_t *p,
                          const cnc_point_t *a, const cnc_point_t *b)
{
    double dx = b->x - a->x, dy = b->y - a->y, dz = b->z - a->z;
    double len2 = dx * dx + dy * dy + dz * dz;
    if (len2 <= 0.0)
        return cnc_point_distance(p, a);

    double t = ((p->x - a->x) * dx + (p->y - a->y) * dy
              + (p->z - a->z) * dz) / len2;
    if (t < 0.0) t = 0.0;
    if (t > 1.0) t = 1.0;

    cnc_point_t q;
    q.x = a->x + t * dx;
    q.y = a->y + t * dy;
    q.z = a->z + t * dz;
    return cnc_point_distance(p, &q);
}

/* Summary of a complete run, sampled at the RT thread tick.
 *
 * As in the demo, the “segment interior” / “junction” discrimination
 * is done on the SEGMENT_ID and never on the amplitude of the deviation: this is the
 * the only criterion that is not wrong in one direction or the other. */
typedef struct {
    double max_dp;      /* |Δp| max per tick (mm) */
    double max_v;       /* |v⃗| max (mm/s) */
    double max_a;       /* |a⃗| max (mm/s²) */
    double max_j;       /* |j⃗| ANALYTICAL max (mm/s³) */
    double in_dv;       /* |Δv| max IN a segment */
    double in_da;       /* |Δa| max IN a segment */
    double jump_dv;     /* |Δv| max at one junction */
    double jump_da;     /* |Δa| max at one junction */
    double max_dev;     /* max deviation from the programmed polyline (mm) */
    double t_cycle;     /* cycle duration (s) */
    long   ticks;
    cnc_point_t last;   /* latest sample released */
    double last_v;
} traj_stats_t;

static void run_trajectory(const cnc_segment_t *segs, int n_segs, double dt,
                           const cnc_point_t *prog, int n_prog,
                           traj_stats_t *st)
{
    memset(st, 0, sizeof(*st));

    int i;
    for (i = 0; i < n_segs; i++)
        st->t_cycle += segs[i].t_total;

    cnc_interpolator_t itp;
    interpolator_init(&itp, segs, (size_t)n_segs, dt);

    cnc_sample_t prev;
    memset(&prev, 0, sizeof(prev));
    int have_prev = 0;
    long tick = 0;
    int running = 1;

    while (tick < 200000) {
        running = interpolator_tick(&itp);

        cnc_sample_t s;
        if (cnc_tb_read(&itp.output, &s)) {
            double vn = cnc_vec_norm(&s.vel);
            double an = cnc_vec_norm(&s.acc);
            double jn = cnc_vec_norm(&s.jrk);
            if (vn > st->max_v) st->max_v = vn;
            if (an > st->max_a) st->max_a = an;
            if (jn > st->max_j) st->max_j = jn;

            /* Deviation from the programmed path (criterion of G64 P):
             * MINIMUM on the edges of the polyline (the point programmed
             * closer), then MAXIMUM on the samples. */
            if (prog && n_prog >= 2) {
                double dev = -1.0;
                int e;
                for (e = 0; e + 1 < n_prog; e++) {
                    double d = dist_pt_seg(&s.pos, &prog[e], &prog[e + 1]);
                    if (dev < 0.0 || d < dev)
                        dev = d;
                }
                if (dev > st->max_dev)
                    st->max_dev = dev;
            }


            if (have_prev) {
                double dp = cnc_point_distance(&prev.pos, &s.pos);
                if (dp > st->max_dp) st->max_dp = dp;

                cnc_vec3_t dv, da;
                cnc_vec_sub(&s.vel, &prev.vel, &dv);
                cnc_vec_sub(&s.acc, &prev.acc, &da);
                double dvn = cnc_vec_norm(&dv);
                double dan = cnc_vec_norm(&da);

                if (s.segment_id != prev.segment_id) {
                    if (dvn > st->jump_dv) st->jump_dv = dvn;
                    if (dan > st->jump_da) st->jump_da = dan;
                } else {
                    if (dvn > st->in_dv) st->in_dv = dvn;
                    if (dan > st->in_da) st->in_da = dan;
                }
            }

            prev = s;
            have_prev = 1;
        }

        tick++;
        if (!running)
            break;
    }

    st->ticks = tick;
    st->last = prev.pos;
    st->last_v = cnc_vec_norm(&prev.vel);
}

/* Smallest internal JUNCTION velocity of the chain (mm/s).
 * This is the greatness that blending must bring back: on a corner
 * 90° exact it is worth blend_velocity / (2·sin45°) ≈ 3,5 mm/s. */
static double min_junction_velocity(const cnc_segment_t *segs, int n)
{
    double v = -1.0;
    int i;
    for (i = 0; i + 1 < n; i++)
        if (v < 0.0 || segs[i].v_end < v)
            v = segs[i].v_end;
    return v;
}

/* L-shaped corner of 50 mm, written in G-code. `tol` <= 0: G64 without P (exact corner).
 *
 * The feedrate is a parameter because it DECIDES the insertion: the planner
 * only connects if the blend loses less time than the sharp corner, and this
 * comparison depends on the requested velocity (see `corner_time_penalty`). To
 * F20, a blend of 0,5 mm tolerance is profitable; at F100 it is no longer
 * — this is precisely what `test_clothoid_blend_profitability` checks. */
static int plan_corner_f(cnc_segment_t *segs, size_t cap,
                         const planner_config_t *cfg, double tol, double feed)
{
    char mode[32], move[48];
    if (tol > 0.0)
        snprintf(mode, sizeof(mode), "G64 P%.6f", tol);
    else
        snprintf(mode, sizeof(mode), "G64");
    snprintf(move, sizeof(move), "G1 X50 Y0 F%.4f", feed);

    const char *lines[4];
    lines[0] = "G90";
    lines[1] = mode;
    lines[2] = move;
    lines[3] = "G1 X50 Y50";

    return plan_lines(lines, 4, cfg, segs, cap);
}

/* Blending test reference feedrate (mm/s) */
#define BLEND_FEED 20.0

static int plan_corner(cnc_segment_t *segs, size_t cap,
                       const planner_config_t *cfg, double tol)
{
    return plan_corner_f(segs, cap, cfg, tol, BLEND_FEED);
}


/* The PROGRAMMED polyline of the L corner */
static const cnc_point_t CORNER_PROG[3] = {
    { 0.0,  0.0,  0.0 },
    { 50.0, 0.0,  0.0 },
    { 50.0, 50.0, 0.0 }
};

/* From G-code line to samples: the complete contract of G64 P */
static void test_clothoid_blend_end_to_end(void)
{
    printf("test_clothoid_blend_end_to_end:\n");

    planner_config_t cfg;
    std_cfg(&cfg);
    cfg.blend_velocity = 5.0;

    const double TOL = 0.5;
    double dt = 0.001;

    static cnc_segment_t segs[16];
    int n = plan_corner(segs, 16, &cfg, TOL);
    CHECK(n == 4, "G64 P0.5: 4 segments (right, 2 spiral, right)");
    if (n != 4)
        return;

    CHECK(!segs[0].is_clothoid && segs[1].is_clothoid
          && segs[2].is_clothoid && !segs[3].is_clothoid,
          "the blend is well inserted in the middle of the chain");

    /* The parser passed the P to the segment */
    CHECK_NEAR(segs[0].blend_tolerance, TOL, 1e-12,
               "tolerance P crossed parser → planner");

    /* Geometric continuity of the chain, blend included */
    double max_gap = 0.0;
    int k;
    for (k = 1; k < n; k++) {
        double d = cnc_point_distance(&segs[k - 1].p1, &segs[k].p0);
        if (d > max_gap) max_gap = d;
    }
    CHECK_NEAR(max_gap, 0.0, 1e-12, "p1[i] == p0[i+1] (no jump)");

    traj_stats_t st;
    run_trajectory(segs, n, dt, CORNER_PROG, 3, &st);

    char msg[192];

    /* THE contract of G64 P: the deviation is bounded by P, and it is EXPLOITED.
     * A tighter blend than requested would be unnecessarily slow. */
    snprintf(msg, sizeof(msg),
             "deviation from the programmed path: %.6f <= P = %.3f mm",
             st.max_dev, TOL);
    CHECK(st.max_dev <= TOL * 1.001, msg);

    snprintf(msg, sizeof(msg),
             "the tolerance is exploited (%.6f > 0.9·P)", st.max_dev);
    CHECK(st.max_dev > TOL * 0.9, msg);

    /* Machine limits, σv³ term of the blend included */
    snprintf(msg, sizeof(msg), "|v| = %.3f <= v_max = %.1f", st.max_v, cfg.v_max);
    CHECK(st.max_v <= cfg.v_max * 1.001, msg);

    snprintf(msg, sizeof(msg), "|a| = %.3f <= a_max = %.1f", st.max_a, cfg.a_max);
    CHECK(st.max_a <= cfg.a_max * 1.001, msg);

    snprintf(msg, sizeof(msg), "|j| = %.1f <= j_max = %.1f (σv³ included)",
             st.max_j, cfg.j_max);
    CHECK(st.max_j <= cfg.j_max * 1.001, msg);

    snprintf(msg, sizeof(msg), "no position jump (%.6f mm/tick)", st.max_dp);
    CHECK(st.max_dp <= cfg.v_max * dt * 1.001, msg);

    /* The point that distinguishes the blend from the exact corner: the junctions are not
     * plus discontinuities. |Δv| and |Δa| are of the same order as
     * inside a segment — so well BELOW blend_velocity. */
    snprintf(msg, sizeof(msg),
             "junctions of the blend: |Δv| = %.6f <= a_max·dt = %.4f"
             "(and not blend_velocity = %.1f)",
             st.jump_dv, cfg.a_max * dt, cfg.blend_velocity);
    CHECK(st.jump_dv <= cfg.a_max * dt * 1.05, msg);

    snprintf(msg, sizeof(msg),
             "junctions of the blend: |Δa| = %.6f <= j_max·dt = %.4f",
             st.jump_da, cfg.j_max * dt);
    CHECK(st.jump_da <= cfg.j_max * dt * 1.05, msg);

    /* Programmed start and arrival: the blend only moves the inside */
    CHECK_NEAR(st.last.x, 50.0, 1e-6, "arrival X = 50 (unchanged)");
    CHECK_NEAR(st.last.y, 50.0, 1e-6, "arrival Y = 50 (unchanged)");
    CHECK_NEAR(st.last.z, 0.0, 1e-9, "arrival Z = 0");
    CHECK_NEAR(st.last_v, 0.0, 1e-6, "zero final velocity");
}

/* The blend must SAVE time: that is its reason for being. */
static void test_clothoid_blend_faster(void)
{
    printf("test_clothoid_blend_faster:\n");

    planner_config_t cfg;
    std_cfg(&cfg);
    cfg.blend_velocity = 5.0;

    double dt = 0.001;
    static cnc_segment_t exact[16], blend[16];

    int ne = plan_corner(exact, 16, &cfg, 0.0);
    int nb = plan_corner(blend, 16, &cfg, 0.5);
    CHECK(ne == 2, "G64 without P: exact corner, 2 segments (non-regression)");
    CHECK(nb == 4, "G64 P0.5: 4 segments");
    if (ne != 2 || nb != 4)
        return;

    CHECK(!exact[0].is_clothoid && !exact[1].is_clothoid,
          "G64 without P: no clothoid inserted");

    traj_stats_t se, sb;
    run_trajectory(exact, ne, dt, CORNER_PROG, 3, &se);
    run_trajectory(blend, nb, dt, CORNER_PROG, 3, &sb);

    char msg[192];

    /* The exact corner follows the programmed path to the nearest float */
    snprintf(msg, sizeof(msg),
             "exact corner: zero deviation from the path (%.3e mm)", se.max_dev);
    CHECK(se.max_dev <= 1e-9, msg);

    double v_exact = min_junction_velocity(exact, ne);
    double v_blend = min_junction_velocity(blend, nb);

    /* Corner at exact 90°: v = blend_velocity / (2·sin45°) = 3,54 mm/s */
    snprintf(msg, sizeof(msg),
             "exact corner: passage restricted to %.3f mm/s (= bv/(2·sin45°))", v_exact);
    CHECK_NEAR(v_exact, cfg.blend_velocity / (2.0 * sin(M_PI / 4.0)), 1e-6, msg);

    snprintf(msg, sizeof(msg),
             "blended: change to %.3f mm/s (%.0fx faster)",
             v_blend, v_blend / v_exact);
    CHECK(v_blend > v_exact * 2.0, msg);

    printf("cycle time: exact corner %.4f s | blended %.4f s"
           "(gain %.1f %%)\n",
           se.t_cycle, sb.t_cycle,
           100.0 * (se.t_cycle - sb.t_cycle) / se.t_cycle);

    CHECK(sb.t_cycle < se.t_cycle, "blending reduces cycle time");
    CHECK(sb.ticks < se.ticks, "fewer ticks for the same journey");

    /* The blend cuts the corner: the path is a little shorter, but
     * of the sole order of tolerance. */
    double le = 0.0, lb = 0.0;
    int i;
    for (i = 0; i < ne; i++) le += exact[i].length;
    for (i = 0; i < nb; i++) lb += blend[i].length;
    CHECK(lb < le, "the blend shortens the path");
    CHECK(lb > le - 4.0 * 0.5, "the shortening remains of the order of P");
}

/* P is a slider: the wider the tolerance, the fuller the blend,
 * the higher the passage velocity, the shorter the cycle. */
static void test_clothoid_blend_tolerance_scaling(void)
{
    printf("test_clothoid_blend_tolerance_scaling:\n");

    planner_config_t cfg;
    std_cfg(&cfg);
    cfg.blend_velocity = 5.0;

    static const double TOL[] = { 0.3, 0.5, 1.0, 2.0 };

    const int NT = (int)(sizeof(TOL) / sizeof(TOL[0]));
    double dt = 0.001;

    double prev_t = -1.0, prev_v = -1.0;
    int monotone_t = 1, monotone_v = 1, dev_ok = 1, lim_ok = 1;
    int t;

    for (t = 0; t < NT; t++) {
        static cnc_segment_t segs[16];
        int n = plan_corner(segs, 16, &cfg, TOL[t]);
        if (n != 4) {
            CHECK(0, "4 expected segments");
            return;
        }

        traj_stats_t st;
        run_trajectory(segs, n, dt, CORNER_PROG, 3, &st);
        double vj = min_junction_velocity(segs, n);

        printf("P = %4.2f mm: deviation %.4f mm | v_corner %6.2f mm/s |"
               "cycle %.4f s | L_blend %.3f mm\n",
               TOL[t], st.max_dev, vj, st.t_cycle, segs[1].length);

        if (st.max_dev > TOL[t] * 1.001 || st.max_dev < TOL[t] * 0.9)
            dev_ok = 0;
        if (st.max_v > cfg.v_max * 1.001 || st.max_a > cfg.a_max * 1.001
            || st.max_j > cfg.j_max * 1.001)
            lim_ok = 0;
        if (prev_t >= 0.0 && st.t_cycle > prev_t)
            monotone_t = 0;
        if (prev_v >= 0.0 && vj < prev_v)
            monotone_v = 0;

        prev_t = st.t_cycle;
        prev_v = vj;
    }

    CHECK(dev_ok, "4 tolerances: deviation measured <= P and operated at more than 90%");
    CHECK(lim_ok, "4 tolerances: v, a and j remain below machine limits");
    CHECK(monotone_v, "Increasing P => increasing passage velocity");
    CHECK(monotone_t, "Increasing P => decreasing cycle time");
}

/* The blend plane is that of the CORNER, not the work plane: a 3D corner
 * any must be blended by the same code. */
static void test_clothoid_blend_3d(void)
{
    printf("test_clothoid_blend_3d:\n");

    planner_config_t cfg;
    std_cfg(&cfg);
    cfg.blend_velocity = 5.0;

    /* Corner outside of any work plane: pure X, then a diagonal XYZ */
    const char *lines[] = {
        "G90", "G17", "G64 P0.5",
        "G1 X50 F20",
        "G1 X80 Y30 Z40"
    };

    static cnc_segment_t segs[16];
    int n = plan_lines(lines, 5, &cfg, segs, 16);
    CHECK(n == 4, "3D corner: 4 segments (blend inserted)");
    if (n != 4)
        return;

    CHECK(segs[1].is_clothoid && segs[2].is_clothoid,
          "the two halves of the blend are spirals");

    /* The blend lives in the CORNER plane: its normal is not aligned with any
     * axis, so its plane is neither XY, nor ZX, nor YZ. The same code handles
     * three work planes and a 3D corner of some sort. */
    cnc_vec3_t nrm;
    cnc_vec_cross(&segs[1].clothoid.e1, &segs[1].clothoid.e2, &nrm);
    int n_axes = (fabs(nrm.x) > 1e-6) + (fabs(nrm.y) > 1e-6)
               + (fabs(nrm.z) > 1e-6);
    CHECK(n_axes >= 2, "the blend plane is neither XY nor ZX nor YZ");

    /* The blend rotates well in the corner plane: Y and Z both vary */
    CHECK(fabs(segs[1].p1.y - segs[1].p0.y) > 1e-9
          && fabs(segs[1].p1.z - segs[1].p0.z) > 1e-9,
          "the blend curves simultaneously in Y and Z");


    cnc_point_t prog[3] = {
        { 0.0,  0.0,  0.0 },
        { 50.0, 0.0,  0.0 },
        { 80.0, 30.0, 40.0 }
    };

    double dt = 0.001;
    traj_stats_t st;
    run_trajectory(segs, n, dt, prog, 3, &st);

    char msg[192];
    snprintf(msg, sizeof(msg), "3D corner: deviation %.6f <= P = 0.5 mm", st.max_dev);
    CHECK(st.max_dev <= 0.5 * 1.001, msg);

    snprintf(msg, sizeof(msg), "3D corner: |j| = %.1f <= j_max", st.max_j);
    CHECK(st.max_j <= cfg.j_max * 1.001, msg);
    CHECK(st.max_a <= cfg.a_max * 1.001, "3D corner: |a| <= a_max");
    CHECK(st.max_dp <= cfg.v_max * dt * 1.001, "3D corner: no position jump");

    CHECK_NEAR(st.last.x, 80.0, 1e-6, "arrival X = 80");
    CHECK_NEAR(st.last.y, 30.0, 1e-6, "arrival Y = 30");
    CHECK_NEAR(st.last.z, 40.0, 1e-6, "arrival Z = 40");
}

/* G61 ignores P: the exact stop remains an exact stop.
 * And a G64 P on an ARCS path now also connects the junctions
 * right↔arc, arc↔arc and inflections (phases 2 and 3) — without ever violating
 * machine limits or move the programmed ends. */
static void test_clothoid_blend_scope(void)
{
    printf("test_clothoid_blend_scope:\n");

    planner_config_t cfg;
    std_cfg(&cfg);
    cfg.blend_velocity = 5.0;

    /* G61 with a P: no blend, exact stop preserved */
    const char *g61[] = { "G90", "G61 P0.5", "G1 X50 Y0 F100", "G1 X50 Y50" };
    static cnc_segment_t se[16];
    int ne = plan_lines(g61, 4, &cfg, se, 16);
    CHECK(ne == 2, "G61 P0.5: 2 segments (P ignored in exact stop)");
    if (ne == 2) {
        CHECK(!se[0].is_clothoid && !se[1].is_clothoid,
              "G61: no clothoid inserted");
        CHECK_NEAR(se[0].v_end, 0.0, 1e-9, "G61: exact stop at the junction");
    }

    /* A HELICAL arc remains outside the perimeter: its junction is not flat, a
     * blend plane cannot therefore process it. Historical behavior
     * (a_jump_max) must exist there — it's a graceful degradation, not a
     * fails, and it must remain checked. */
    {
        const char *heli[] = {
            "G17", "G90", "G64 P0.5",
            "G1 X0 Y0 Z0 F100",
            "G2 X50 Y0 Z-4 I25 J0",
            "G1 X100 Y0 Z-4"
        };
        static cnc_segment_t sh[16];
        int nh = plan_lines(heli, 6, &cfg, sh, 16);
        int k, nc = 0;

        for (k = 0; k < nh; k++)
            if (sh[k].is_clothoid)
                nc++;
        CHECK(nc == 0, "helix: no blend (non-planar junction)");
    }

    /* Path of the demo, with tolerance: junctions involving an arc
     * are now blended, and all limits hold. */
    const char *arcs[] = {
        "G90", "G64 P0.5",
        "G1 Z-5 F400 E800",
        "G1 X100 F400",
        "G2 X75 Y-25 I-25 J0 F400",
        "G3 X50 Y-50 I0 J-25 F400",
        "G3 X100 Y-50 I25 J0 F400",
        "G2 X150 Y-50 I25 J0 F400",
        "G1 Z0 F400",
        "G0 X0 Y0"
    };

    static cnc_segment_t sa[48];
    int na = plan_lines(arcs, sizeof(arcs) / sizeof(arcs[0]), &cfg, sa, 48);
    CHECK(na >= 8, "planned arc path");
    if (na < 8)
        return;

    int n_cloth = 0, n_arc_touched = 0, i;
    for (i = 0; i < na; i++)
        if (sa[i].is_clothoid)
            n_cloth++;

    /* At least one blend in CONTACT with an arc: this is the very purpose of the phases
     * 2 and 3, and the path above connects inflections and changes of
     * radius. This test was the exact opposite when only phase 1 existed. */
    for (i = 1; i + 1 < na; i++)
        if (sa[i].is_clothoid && (sa[i - 1].is_arc || sa[i + 1].is_arc))
            n_arc_touched++;

    {
        char m[192];
        snprintf(m, sizeof(m),
                 "blends in contact with an arc: %d (phases 2 and 3)",
                 n_arc_touched);
        CHECK(n_arc_touched > 0, m);
    }

    /* The spirals always come in pairs, and each pair is continuous in
     * CURVATURE with its neighbors — this is the property that makes a_jump_max
     * inoperative, and it must also be valid when the neighbor is an arc. */
    {
        int bad_pair = 0;
        for (i = 0; i < na; i++)
            if (sa[i].is_clothoid) {
                int run = 0;
                while (i < na && sa[i].is_clothoid) { run++; i++; }
                if (run % 2 != 0)
                    bad_pair = 1;
            }
        CHECK(!bad_pair, "the spirals come in pairs, arcs included");
    }

    double dt = 0.001;
    traj_stats_t st;
    run_trajectory(sa, na, dt, NULL, 0, &st);

    char msg[192];
    snprintf(msg, sizeof(msg),
             "mixed path (%d blends): |j| = %.1f <= j_max",
             n_cloth, st.max_j);
    CHECK(st.max_j <= cfg.j_max * 1.001, msg);
    CHECK(st.max_v <= cfg.v_max * 1.001, "|v| <= v_max");
    CHECK(st.max_a <= cfg.a_max * 1.001, "|a| <= a_max");
    CHECK(st.max_dp <= cfg.v_max * dt * 1.001, "no position jump");
    CHECK_NEAR(st.last.x, 0.0, 1e-6, "return X = 0");
    CHECK_NEAR(st.last.y, 0.0, 1e-6, "return Y = 0");
    CHECK_NEAR(st.last.z, 0.0, 1e-6, "return Z = 0");
}

/* Tangent and curvature vector of a segment at one of its ends.
 *
 * The planner has the same functions internally, but they are there `static`: the
 * rewriting here is voluntary. A test that would call the planner code to
 * check the planner would prove nothing — a sign reversed on both sides
 * would go unnoticed. These versions only use the public geometry of the
 * segment (arc_center / arc_start_angle, or the clothoid). */
static void seg_tangent_vec(const cnc_segment_t *s, int at_end, cnc_vec3_t *out)
{
    out->x = out->y = out->z = 0.0;

    if (s->is_clothoid) {
        cnc_clothoid_tangent(&s->clothoid,
                             at_end ? s->clothoid.length : 0.0, out);
        return;
    }
    if (!s->is_arc) {
        *out = s->dir;
        return;
    }

    int au, av, an;
    cnc_plane_axes(s->arc_plane, &au, &av, &an);

    double k = s->arc_sweep_angle / s->length;
    double ang = s->arc_start_angle + (at_end ? s->arc_sweep_angle : 0.0);

    cnc_vec_set(out, au, -sin(ang) * s->arc_radius * k);
    cnc_vec_set(out, av,  cos(ang) * s->arc_radius * k);
    cnc_vec_set(out, an,  s->arc_dn / s->length);
}

static void seg_curvature_vec(const cnc_segment_t *s, int at_end,
                              cnc_vec3_t *out)
{
    out->x = out->y = out->z = 0.0;

    if (s->is_clothoid) {
        cnc_clothoid_curvature_vector(&s->clothoid,
                                      at_end ? s->clothoid.length : 0.0, out);
        return;
    }
    if (!s->is_arc || s->arc_radius <= 0.0)
        return;

    int au, av, an;
    cnc_plane_axes(s->arc_plane, &au, &av, &an);

    double k = s->arc_sweep_angle / s->length;
    double ang = s->arc_start_angle + (at_end ? s->arc_sweep_angle : 0.0);
    double curv = s->arc_radius * k * k;

    cnc_vec_set(out, au, -cos(ang) * curv);
    cnc_vec_set(out, av, -sin(ang) * curv);
    cnc_vec_set(out, an, 0.0);
}

/* 3 phase: the INFLEXION G2 ↔ G3, from the G-code line to the samples.

 *
 * This is the most severe case of all, and for a reason that has nothing to do with
 * with a corner: the path is perfectly TANGENT, but the vector
 * curvature reverses. |Δκ⃗| = 2/r, therefore |Δa| = 2v²/r, and the terminal
 * v <= sqrt(a_jump·r/2) collapses the passing velocity to a few mm/s then
 * that no discontinuity is visible on the route.
 *
 * The test therefore compares the SAME program in G64 and in G64 P: the blend must
 * increase the passage velocity by an order of magnitude, reduce the time
 * of cycle, and hold all the limits — term σv³ included. */
static void test_clothoid_blend_inflection(void)
{
    printf("test_clothoid_blend_inflection:\n");

    planner_config_t cfg;
    std_cfg(&cfg);
    cfg.v_max = 200.0;
    cfg.a_max = 2000.0;
    cfg.j_max = 3000.0;
    cfg.blend_velocity = 5.0;

    /* Two semi-circles of radius 25 in S: G2 then G3, tangent to the junction */
    const char *exact_g[] = {
        "G17", "G90", "G64",
        "G1 X0 Y0 F100",
        "G2 X50 Y0 I25 J0",
        "G3 X100 Y0 I25 J0",
        "G1 X150 Y0"
    };
    const char *blend_g[] = {
        "G17", "G90", "G64 P0.5",
        "G1 X0 Y0 F100",
        "G2 X50 Y0 I25 J0",
        "G3 X100 Y0 I25 J0",
        "G1 X150 Y0"
    };

    static cnc_segment_t exact[32], blend[32];
    int ne = plan_lines(exact_g, 7, &cfg, exact, 32);
    int nb = plan_lines(blend_g, 7, &cfg, blend, 32);

    CHECK(ne == 3, "G64 bare: 3 segments (inflection preserved)");
    CHECK(nb > ne, "G64 P: blend inserted at inflection");
    if (ne < 3 || nb <= ne)
        return;

    /* The inflection is the junction ARC→ARC, therefore the index 0→1 in bare G64.
     *
     * On the blended side, you should definitely NOT take the minimum over the entire
     * chain: this still contains the terminal arc→straight junction, which
     * profitability can legitimately leave it exact and which therefore remains restricted
     * at blend_velocity/(2·sin(α/2)). Measuring this minimum would cause the
     * test for a junction which is not the one being examined. We restrict
     * therefore at the BLEND junctions (those which touch a clothoid). */
    double v_sharp = exact[0].v_end;
    double v_blend = -1.0;
    int q;

    for (q = 0; q + 1 < nb; q++)
        if (blend[q].is_clothoid || blend[q + 1].is_clothoid)
            if (v_blend < 0.0 || blend[q].v_end < v_blend)
                v_blend = blend[q].v_end;

    char msg[192];
    snprintf(msg, sizeof(msg),
             "inflection: passage %.2f -> %.2f mm/s", v_sharp, v_blend);
    CHECK(v_blend > 3.0 * v_sharp, msg);


    double t_exact = 0.0, t_blend = 0.0;
    int i;
    for (i = 0; i < ne; i++) t_exact += exact[i].t_total;
    for (i = 0; i < nb; i++) t_blend += blend[i].t_total;

    snprintf(msg, sizeof(msg), "cycle %.4f -> %.4f s", t_exact, t_blend);
    CHECK(t_blend < t_exact, msg);

    /* κ⃗ CONTINUOUS at the three internal junctions of the blend: this is exactly what
     * that the lively inflection did not offer. We compare the curvature vectors of
     * on both sides, not just their standards — on an inflection both
     * standards are equal while the vectors are opposite, and a test on the
     * standard alone would therefore be blind to the default that is being corrected. */
    {
        double worst_dk = 0.0, worst_dt = 0.0;
        for (i = 0; i + 1 < nb; i++) {
            cnc_vec3_t ko, ki, dk, to, ti, dtv;

            if (!blend[i].is_clothoid && !blend[i + 1].is_clothoid)
                continue;

            seg_curvature_vec(&blend[i], 1, &ko);
            seg_curvature_vec(&blend[i + 1], 0, &ki);
            cnc_vec_sub(&ki, &ko, &dk);
            if (cnc_vec_norm(&dk) > worst_dk)
                worst_dk = cnc_vec_norm(&dk);

            seg_tangent_vec(&blend[i], 1, &to);
            seg_tangent_vec(&blend[i + 1], 0, &ti);
            cnc_vec_sub(&ti, &to, &dtv);
            if (cnc_vec_norm(&dtv) > worst_dt)
                worst_dt = cnc_vec_norm(&dtv);
        }
        snprintf(msg, sizeof(msg),
                 "junctions of the blend: |Δκ| = %.2e, |Δt| =%.2e", 
                 worst_dk, worst_dt);
        CHECK(worst_dk < 1e-9 && worst_dt < 1e-9, msg);
    }

    /* Continuous position and limits held on real ticks */
    double dt = 0.001;
    traj_stats_t st;
    run_trajectory(blend, nb, dt, NULL, 0, &st);

    snprintf(msg, sizeof(msg), "blended inflection: |j| = %.1f <= j_max",
             st.max_j);
    CHECK(st.max_j <= cfg.j_max * 1.001, msg);
    CHECK(st.max_a <= cfg.a_max * 1.001, "|a| <= a_max");
    CHECK(st.max_v <= cfg.v_max * 1.001, "|v| <= v_max");
    CHECK(st.max_dp <= cfg.v_max * dt * 1.001, "no position jump");
    CHECK_NEAR(st.last.x, 150.0, 1e-6, "arrival X = 150 (unchanged)");
    CHECK_NEAR(st.last.y, 0.0, 1e-6, "arrival Y = 0 (unchanged)");
}


/* A chain of consecutive corners: each blend must remain in place
 * available on neighboring lines, which are nevertheless shared between two
 * corners. Zigzag is where space is most lacking. */
static void test_clothoid_blend_chain(void)
{
    printf("test_clothoid_blend_chain:\n");

    planner_config_t cfg;
    std_cfg(&cfg);
    cfg.blend_velocity = 5.0;

    /* Staircase: 4 corners at 90° on steps of 20 mm */
    const char *lines[] = {
        "G90", "G64 P0.5",
        "G1 X20 Y0 F20",
        "G1 X20 Y20",
        "G1 X40 Y20",
        "G1 X40 Y40",
        "G1 X60 Y40"
    };
    cnc_point_t prog[6] = {
        { 0.0,  0.0,  0.0 }, { 20.0, 0.0,  0.0 }, { 20.0, 20.0, 0.0 },
        { 40.0, 20.0, 0.0 }, { 40.0, 40.0, 0.0 }, { 60.0, 40.0, 0.0 }
    };
    const double TOL = 0.5;


    static cnc_segment_t segs[32];
    int n = plan_lines(lines, sizeof(lines) / sizeof(lines[0]), &cfg, segs, 32);
    CHECK(n > 5, "planned chain with blends");
    if (n <= 5)
        return;

    int n_cloth = 0, i;
    for (i = 0; i < n; i++)
        if (segs[i].is_clothoid)
            n_cloth++;
    char msg[192];
    snprintf(msg, sizeof(msg), "%d spirals inserted (4 corners => 8 expected)",
             n_cloth);
    CHECK(n_cloth == 8, msg);

    /* No trimmed line must have a negative or zero length:
     * this is the risk when two blends share the same line. */
    int lengths_ok = 1;
    for (i = 0; i < n; i++)
        if (!(segs[i].length > 0.0))
            lengths_ok = 0;
    CHECK(lengths_ok, "all segment lengths remain > 0");

    double max_gap = 0.0;
    for (i = 1; i < n; i++) {
        double d = cnc_point_distance(&segs[i - 1].p1, &segs[i].p0);
        if (d > max_gap) max_gap = d;
    }
    CHECK_NEAR(max_gap, 0.0, 1e-12, "chain continues (p1[i] == p0[i+1])");

    double dt = 0.001;
    traj_stats_t st;
    run_trajectory(segs, n, dt, prog, 6, &st);

    snprintf(msg, sizeof(msg), "chain: deviation %.6f <= P = %.2f mm",
             st.max_dev, TOL);
    CHECK(st.max_dev <= TOL * 1.001, msg);

    snprintf(msg, sizeof(msg), "chain: |j| = %.1f <= j_max", st.max_j);
    CHECK(st.max_j <= cfg.j_max * 1.001, msg);
    CHECK(st.max_a <= cfg.a_max * 1.001, "chain: |a| <= a_max");
    CHECK(st.max_dp <= cfg.v_max * dt * 1.001, "chain: no position jump");
    CHECK_NEAR(st.last.x, 60.0, 1e-6, "arrival X = 60");
    CHECK_NEAR(st.last.y, 40.0, 1e-6, "arrival Y = 40");
}

/* --- Profitability safeguard -----------------------------------------------
 *
 * A blend is NOT free: it imposes its passage velocity over its entire
 * length, where the sharp corner only imposes it at one point. The planner compares
 * therefore LOST TIME and only inserts the blend if it strictly loses time
 * less. Two consequences, both checked here:
 *
 *   1. at high feedrate the sharp corner becomes preferable again — the blend is refused
 *      and the path remains EXACT (graceful degradation, never a
 *      path degraded for nothing);
 *   2. G64 P is therefore, by construction, at least as fast as bare G64.
 *      This is the only tenable promise to the user.
 */
static void test_clothoid_blend_profitability(void)
{
    printf("test_clothoid_blend_profitability:\n");

    planner_config_t cfg;
    std_cfg(&cfg);
    cfg.blend_velocity = 5.0;

    static const double FEED[] = { 10.0, 20.0, 40.0, 100.0 };
    const int NF = (int)(sizeof(FEED) / sizeof(FEED[0]));
    double dt = 0.001;

    int never_slower = 1, geometry_ok = 1, f;

    for (f = 0; f < NF; f++) {
        static cnc_segment_t exact[16], blend[16];
        int ne = plan_corner_f(exact, 16, &cfg, 0.0, FEED[f]);
        int nb = plan_corner_f(blend, 16, &cfg, 0.5, FEED[f]);
        if (ne != 2 || nb < 2) {
            CHECK(0, "successful planning");
            return;
        }

        traj_stats_t se, sb;
        run_trajectory(exact, ne, dt, CORNER_PROG, 3, &se);
        run_trajectory(blend, nb, dt, CORNER_PROG, 3, &sb);

        int blended = (nb == 4);
        printf("F%-6.0f: %-8s exact cycle %.4f s | G64 P0.5 %.4f s |"
               "deviation %.4f mm\n",
               FEED[f], blended ? "blend" : "denied",
               se.t_cycle, sb.t_cycle, sb.max_dev);

        /* Promise: G64 P is NEVER slower than bare G64 */
        if (sb.t_cycle > se.t_cycle * 1.001)
            never_slower = 0;

        /* Blend refused ⇒ the path must have remained exact */
        if (!blended && sb.max_dev > 1e-9)
            geometry_ok = 0;
        /* Blend accepted ⇒ deviation remains within tolerance */
        if (blended && sb.max_dev > 0.5 * 1.001)
            geometry_ok = 0;
    }

    CHECK(never_slower, "G64 P is never slower than bare G64 (4 feedrates)");
    CHECK(geometry_ok,
          "blend refused => path exact; accepted => deviation <= P");
}


int main(void)
{
    printf("=== Integration tests (parser + planner + interpolator) ===\n\n");



    test_arc_direction_g17();
    test_arc_direction_g18();
    test_arc_direction_g19();
    test_arc_g3_opposite();
    test_helix_g17();
    test_helix_g18();
    test_helix_g19();
    test_arc_offsets_wrong_plane();
    test_plane_is_modal();
    test_no_position_jump();
    test_regression_curvature_inflection();
    test_jerk_bounded_on_arcs();

    /* Blending of corners by clothoid (G64 P) */
    test_clothoid_blend_end_to_end();
    test_clothoid_blend_faster();
    test_clothoid_blend_tolerance_scaling();
    test_clothoid_blend_3d();
    test_clothoid_blend_scope();
    test_clothoid_blend_chain();
    test_clothoid_blend_profitability();

    /* Phases 2 and 3: junctions involving an arc */
    test_clothoid_blend_inflection();



    printf("\n%s (%d chess)\n",

           failures == 0 ? "SUCCESS" : "FAILURE", failures);
    return failures == 0 ? 0 : 1;
}
