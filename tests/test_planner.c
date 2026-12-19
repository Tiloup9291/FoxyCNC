/* =============================================================================
 * test_planner.c — UNIT tests of the planner module
 *
 * This test ONLY depends on the planner module (and common/): the G-code blocks
 * are built directly, without going through the parser. So
 * `--disable-parser --enable-planner` remains compilable.
 * Tests combining modules are in tests/test_integration.c.
 * ============================================================================= */
#include "planner.h"
#include "s_curve.h"
#include "cnc_math.h"
#include "cnc_clothoid.h"
#include "cnc_config.h"

#include <stdio.h>
#include <string.h>
#include <math.h>

static int failures = 0;

/* SILENT verification, for loops: we only want one line of
 * result per test and not one per iteration. */
static int quiet_fail = 0;
#define QCHECK(cond) do { if (!(cond)) quiet_fail++; } while (0)
#define QNEAR(a, b, tol) QCHECK(fabs((double)(a) - (double)(b)) <= (tol))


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

static double dmin_test(double a, double b)
{
    return (a < b) ? a : b;
}

/* --- Construction of G-code blocks without parsing ----------------------------- */

/* Mode block (G17, G90, G61, …) */
static gcode_block_t blk_mode(gcode_cmd_t mode)
{
    gcode_block_t b;
    memset(&b, 0, sizeof(b));
    b.cmd = GCODE_UNKNOWN;
    b.mode = mode;
    return b;
}

/* Motion block (G0, G1, G2, G3, G4) */
static gcode_block_t blk_move(gcode_cmd_t cmd)
{
    gcode_block_t b;
    memset(&b, 0, sizeof(b));
    b.cmd = cmd;
    b.mode = GCODE_UNKNOWN;
    return b;
}

static void set_x(gcode_block_t *b, double v) { b->args.has_x = 1; b->args.x = v; }
static void set_y(gcode_block_t *b, double v) { b->args.has_y = 1; b->args.y = v; }
static void set_z(gcode_block_t *b, double v) { b->args.has_z = 1; b->args.z = v; }
static void set_f(gcode_block_t *b, double v) { b->args.has_f = 1; b->args.f = v; }
static void set_e(gcode_block_t *b, double v) { b->args.has_e = 1; b->args.e = v; }
static void set_p(gcode_block_t *b, double v) { b->args.has_p = 1; b->args.p = v; }
static void set_i(gcode_block_t *b, double v) { b->args.has_i = 1; b->args.i = v; }
static void set_j(gcode_block_t *b, double v) { b->args.has_j = 1; b->args.j = v; }
static void set_k(gcode_block_t *b, double v) { b->args.has_k = 1; b->args.k = v; }
static void set_r(gcode_block_t *b, double v) { b->args.has_r = 1; b->args.r = v; }

/* --- Tests ------------------------------------------------------------------ */

static void test_g1_linear(void)
{
    printf("test_g1_linear:\n");
    gcode_block_t blocks[4];
    int n = 0;

    blocks[n++] = blk_mode(GCODE_G90);
    blocks[n++] = blk_mode(GCODE_G61);
    blocks[n] = blk_move(GCODE_G1);
    set_x(&blocks[n], 10.0);
    set_f(&blocks[n], 50.0);
    set_e(&blocks[n], 1000.0);
    n++;

    planner_config_t cfg;
    std_cfg(&cfg);

    cnc_segment_t segs[16];
    int n_segs = planner_plan(blocks, (size_t)n, &cfg, segs, 16);

    CHECK(n_segs == 1, "1 product segment");
    if (n_segs == 1) {
        CHECK(segs[0].is_arc == 0, "linear segment");
        CHECK(segs[0].t_total > 0.0, "duration > 0");
        CHECK(segs[0].p0.x == 0.0 && segs[0].p0.y == 0.0, "p0 = (0,0)");
        CHECK_NEAR(segs[0].p1.x, 10.0, 1e-12, "p1 = (10,0,0)");
        CHECK_NEAR(segs[0].length, 10.0, 1e-12, "length = 10 mm");
        CHECK(segs[0].v_max <= 50.0 + 1e-9, "peak velocity <= feedrate");
        CHECK(segs[0].a_acc <= 1000.0 + 1e-9, "a_acc <= a_max");
        CHECK(segs[0].j_max == 10000.0, "j_max = 10000");
    }
}

/* The profile must travel EXACTLY the length of the segment and reach
 * the target velocity when the distance allows it. */
static void test_profile_exactness(void)
{
    printf("test_profile_exactness:\n");

    struct { double dist, v0, v1, vt; } cases[] = {
        { 100.0, 0.0,  0.0, 100.0 },
        {  50.0, 0.0,  0.0, 100.0 },
        {   5.0, 0.0,  0.0, 100.0 },
        {   0.5, 0.0,  0.0, 100.0 },
        { 100.0, 0.0, 40.0, 100.0 },
        { 100.0, 30.0, 0.0, 100.0 },
        { 100.0, 20.0, 60.0, 80.0 },
    };
    size_t c;

    for (c = 0; c < sizeof(cases) / sizeof(cases[0]); c++) {
        s_curve_profile_t p;
        s_curve_plan(cases[c].dist, cases[c].v0, cases[c].v1, cases[c].vt,
                     100.0, 1000.0, 10000.0, &p);

        /* Independent integration of 7 phases */
        double jj[7] = { 10000.0, 0.0, -10000.0, 0.0, -10000.0, 0.0, 10000.0 };
        double ai[7] = { 0.0, p.a_acc, p.a_acc, 0.0, 0.0, -p.a_dec, -p.a_dec };
        double v = p.v_start, s = 0.0;
        int i;
        for (i = 0; i < 7; i++) {
            double T = p.t_phase[i];
            s += v * T + 0.5 * ai[i] * T * T + jj[i] * T * T * T / 6.0;
            v += ai[i] * T + 0.5 * jj[i] * T * T;
        }

        char msg[128];
        snprintf(msg, sizeof(msg), "dist=%.1f v0=%.0f v1=%.0f: s traveled exactly",
                 cases[c].dist, cases[c].v0, cases[c].v1);
        CHECK_NEAR(s, cases[c].dist, 1e-6, msg);

        snprintf(msg, sizeof(msg), "dist=%.1f v0=%.0f v1=%.0f: exact final velocity",
                 cases[c].dist, cases[c].v0, cases[c].v1);
        CHECK_NEAR(v, p.v_end, 1e-6, msg);
    }

    /* 100 mm are more than enough to achieve 100 mm/s */
    s_curve_profile_t p;
    s_curve_plan(100.0, 0.0, 0.0, 100.0, 100.0, 1000.0, 10000.0, &p);
    CHECK_NEAR(p.v_peak, 100.0, 1e-9, "target velocity reached on 100 mm");
    CHECK_NEAR(p.a_acc, 1000.0, 1e-9, "a_acc = a_max");
}

static void test_g0_rapid(void)
{
    printf("test_g0_rapid:\n");
    gcode_block_t blocks[4];
    int n = 0;

    blocks[n++] = blk_mode(GCODE_G90);
    blocks[n] = blk_move(GCODE_G0);
    set_x(&blocks[n], 50.0);
    n++;

    planner_config_t cfg;
    std_cfg(&cfg);

    cnc_segment_t segs[16];
    int n_segs = planner_plan(blocks, (size_t)n, &cfg, segs, 16);

    CHECK(n_segs == 1, "1 product segment");
    if (n_segs == 1) {
        CHECK(segs[0].v_max <= 100.0 + 1e-9, "v <= v_max (fast)");
        CHECK_NEAR(segs[0].v_max, 100.0, 1e-6, "G0 reaches v_max");
    }
}

static void test_g91_relative(void)
{
    printf("test_g91_relative:\n");
    gcode_block_t blocks[6];
    int n = 0;

    blocks[n++] = blk_mode(GCODE_G91);   /* relative mode */
    blocks[n] = blk_move(GCODE_G1);
    set_x(&blocks[n], 10.0);
    set_f(&blocks[n], 50.0);
    n++;
    blocks[n] = blk_move(GCODE_G1);
    set_x(&blocks[n], 10.0);             /* +10 more */
    n++;

    planner_config_t cfg;
    std_cfg(&cfg);

    cnc_segment_t segs[16];
    int n_segs = planner_plan(blocks, (size_t)n, &cfg, segs, 16);

    CHECK(n_segs == 2, "2 product segments");
    if (n_segs == 2) {
        CHECK_NEAR(segs[0].p1.x, 10.0, 1e-12, "1st relative move: X = 10");
        CHECK_NEAR(segs[1].p1.x, 20.0, 1e-12, "2nd relative move:");
    }
}

static void test_g4_dwell(void)
{
    printf("test_g4_dwell:\n");
    gcode_block_t blocks[4];
    int n = 0;

    blocks[n] = blk_move(GCODE_G4);
    set_p(&blocks[n], 0.5);
    n++;

    planner_config_t cfg;
    std_cfg(&cfg);

    cnc_segment_t segs[16];
    int n_segs = planner_plan(blocks, (size_t)n, &cfg, segs, 16);

    CHECK(n_segs == 1, "1 product segment");
    if (n_segs == 1) {
        CHECK(segs[0].is_dwell == 1, "break segment");
        CHECK(segs[0].dwell_time == 0.5, "pause duration = 0.5");
        CHECK(segs[0].t_total == 0.5, "t_total = 0.5");
    }
}

static void test_g2_arc_ijk(void)
{
    printf("test_g2_arc_ijk:\n");
    gcode_block_t blocks[4];
    int n = 0;

    blocks[n++] = blk_mode(GCODE_G90);
    blocks[n] = blk_move(GCODE_G2);
    set_x(&blocks[n], 10.0);
    set_y(&blocks[n], 0.0);
    set_i(&blocks[n], 5.0);
    set_j(&blocks[n], 0.0);
    set_f(&blocks[n], 50.0);
    n++;

    planner_config_t cfg;
    std_cfg(&cfg);

    cnc_segment_t segs[16];
    int n_segs = planner_plan(blocks, (size_t)n, &cfg, segs, 16);

    CHECK(n_segs == 1, "1 product segment");
    if (n_segs == 1) {
        CHECK(segs[0].is_arc == 1, "arc segment");
        CHECK(segs[0].arc_plane == CNC_PLANE_XY, "default XY plane (G17)");
        CHECK_NEAR(segs[0].arc_radius, 5.0, 1e-9, "radius = 5");
        CHECK(segs[0].arc_dir == 1, "clockwise direction (G2)");
        /* G2 = clockwise => DECREASING angle => negative sweep */
        CHECK(segs[0].arc_sweep_angle < 0.0, "negative sweep for G2");
        CHECK_NEAR(fabs(segs[0].arc_sweep_angle), M_PI, 1e-9, "U-turn");
        CHECK_NEAR(segs[0].p1.x, 10.0, 1e-9, "arrival X = 10");
        CHECK_NEAR(segs[0].p1.y, 0.0, 1e-9, "arrival Y = 0");
        CHECK_NEAR(segs[0].length, 5.0 * M_PI, 1e-9, "length = pi*r");
    }
}

static void test_g3_arc_r(void)
{
    printf("test_g3_arc_r:\n");
    gcode_block_t blocks[4];
    int n = 0;

    blocks[n++] = blk_mode(GCODE_G90);
    blocks[n] = blk_move(GCODE_G3);
    set_x(&blocks[n], 0.0);
    set_y(&blocks[n], 10.0);
    set_r(&blocks[n], 5.0);
    set_f(&blocks[n], 50.0);
    n++;

    planner_config_t cfg;
    std_cfg(&cfg);

    cnc_segment_t segs[16];
    int n_segs = planner_plan(blocks, (size_t)n, &cfg, segs, 16);

    CHECK(n_segs == 1, "1 product segment");
    if (n_segs == 1) {
        CHECK(segs[0].is_arc == 1, "arc segment");
        CHECK_NEAR(segs[0].arc_radius, 5.0, 1e-9, "radius = 5");
        CHECK(segs[0].arc_dir == -1, "counterclockwise direction (G3)");
        /* G3 = counterclockwise => INCREASING angle => positive sweep */
        CHECK(segs[0].arc_sweep_angle > 0.0, "positive sweep for G3");
        CHECK_NEAR(segs[0].p1.y, 10.0, 1e-9, "arrival Y = 10");
    }
}

/* G17/G18/G19 planes select corresponding center offsets */
static void test_arc_planes(void)
{
    printf("test_arc_planes:\n");

    planner_config_t cfg;
    std_cfg(&cfg);

    struct {
        gcode_cmd_t mode;
        cnc_plane_t plane;
        const char *name;
    } cases[] = {
        { GCODE_G17, CNC_PLANE_XY, "G17 -> XY" },
        { GCODE_G18, CNC_PLANE_ZX, "G18 -> ZX" },
        { GCODE_G19, CNC_PLANE_YZ, "G19 -> YZ" },
    };
    size_t c;

    for (c = 0; c < 3; c++) {
        gcode_block_t blocks[4];
        int n = 0;

        blocks[n++] = blk_mode(cases[c].mode);
        blocks[n++] = blk_mode(GCODE_G90);
        blocks[n] = blk_move(GCODE_G2);
        set_f(&blocks[n], 50.0);

        /* U-turn: the center is at +5 on the u axis, the arrival at +10 */
        switch (cases[c].plane) {
            case CNC_PLANE_XY:  /* u = X (I), v = Y (J) */
                set_i(&blocks[n], 5.0);
                set_j(&blocks[n], 0.0);
                set_x(&blocks[n], 10.0);
                set_y(&blocks[n], 0.0);
                break;
            case CNC_PLANE_ZX:  /* u = Z (K), v = X (I) */
                set_k(&blocks[n], 5.0);
                set_i(&blocks[n], 0.0);
                set_z(&blocks[n], 10.0);
                set_x(&blocks[n], 0.0);
                break;
            case CNC_PLANE_YZ:  /* u = Y (J), v = Z (K) */
                set_j(&blocks[n], 5.0);
                set_k(&blocks[n], 0.0);
                set_y(&blocks[n], 10.0);
                set_z(&blocks[n], 0.0);
                break;
        }
        n++;

        cnc_segment_t segs[16];
        int n_segs = planner_plan(blocks, (size_t)n, &cfg, segs, 16);

        char msg[128];
        snprintf(msg, sizeof(msg), "%s: 1 segment", cases[c].name);
        CHECK(n_segs == 1, msg);
        if (n_segs != 1)
            continue;

        snprintf(msg, sizeof(msg), "%s: correct plane", cases[c].name);
        CHECK(segs[0].arc_plane == cases[c].plane, msg);

        snprintf(msg, sizeof(msg), "%s: radius = 5", cases[c].name);
        CHECK_NEAR(segs[0].arc_radius, 5.0, 1e-9, msg);

        snprintf(msg, sizeof(msg), "%s: U-turn", cases[c].name);
        CHECK_NEAR(fabs(segs[0].arc_sweep_angle), M_PI, 1e-9, msg);

        snprintf(msg, sizeof(msg), "%s: length = pi*r", cases[c].name);
        CHECK_NEAR(segs[0].length, 5.0 * M_PI, 1e-9, msg);
    }
}

/* A helix advances along the normal of the active plane */
static void test_helix_length(void)
{
    printf("test_helix_length:\n");

    gcode_block_t blocks[4];
    int n = 0;

    blocks[n++] = blk_mode(GCODE_G17);
    blocks[n++] = blk_mode(GCODE_G90);
    blocks[n] = blk_move(GCODE_G2);
    set_i(&blocks[n], 25.0);   /* center in X+25 */
    set_j(&blocks[n], 0.0);
    set_x(&blocks[n], 0.0);    /* full turn */
    set_y(&blocks[n], 0.0);
    set_z(&blocks[n], -4.0);   /* descent of 4 mm */
    set_f(&blocks[n], 60.0);
    n++;

    planner_config_t cfg;
    std_cfg(&cfg);

    cnc_segment_t segs[16];
    int n_segs = planner_plan(blocks, (size_t)n, &cfg, segs, 16);

    CHECK(n_segs == 1, "1 product segment");
    if (n_segs == 1) {
        double arc = 2.0 * M_PI * 25.0;
        CHECK_NEAR(segs[0].arc_dn, -4.0, 1e-12, "no helix = -4 mm on Z");
        CHECK_NEAR(segs[0].length, sqrt(arc * arc + 16.0), 1e-9,
                   "length = hypot(arc, dn)");
        CHECK(segs[0].length > arc, "helix length > projected length");
        CHECK_NEAR(segs[0].p1.z, -4.0, 1e-9, "arrival Z = -4");
    }
}

/* In G64 on a soft turn, the passing velocity must be none-zero */
static void test_g64_blending(void)
{
    printf("test_g64_blending:\n");
    gcode_block_t blocks[8];
    int n = 0;

    blocks[n++] = blk_mode(GCODE_G90);
    blocks[n++] = blk_mode(GCODE_G64);
    blocks[n] = blk_move(GCODE_G1);
    set_x(&blocks[n], 50.0);
    set_f(&blocks[n], 50.0);
    n++;
    blocks[n] = blk_move(GCODE_G1);
    set_x(&blocks[n], 100.0);
    set_y(&blocks[n], 2.0);      /* very soft turn */
    n++;

    planner_config_t cfg;
    std_cfg(&cfg);
    cfg.blend_velocity = 20.0;

    cnc_segment_t segs[16];
    int n_segs = planner_plan(blocks, (size_t)n, &cfg, segs, 16);

    CHECK(n_segs == 2, "2 product segments");
    if (n_segs == 2) {
        CHECK(segs[0].v_end > 0.0, "none-zero junction velocity (blending)");
        CHECK_NEAR(segs[0].v_end, segs[1].v_start, 1e-12,
                   "continuity of velocity at the junction");
        CHECK_NEAR(segs[0].v_start, 0.0, 1e-12, "start to stop");
        CHECK_NEAR(segs[1].v_end, 0.0, 1e-12, "arrival at the stop");
    }
}

/* Sharp corner: |Δv| = 2·v·sin(α/2) must equal blend_velocity.
 * For a corner at 90°, v = blend_velocity / sqrt(2). */
static void test_g64_sharp_corner(void)
{
    printf("test_g64_sharp_corner:\n");
    gcode_block_t blocks[8];
    int n = 0;

    blocks[n++] = blk_mode(GCODE_G90);
    blocks[n++] = blk_mode(GCODE_G64);
    blocks[n] = blk_move(GCODE_G1);
    set_x(&blocks[n], 10.0);
    set_f(&blocks[n], 50.0);
    n++;
    blocks[n] = blk_move(GCODE_G1);
    set_x(&blocks[n], 10.0);
    set_y(&blocks[n], 10.0);
    n++;

    planner_config_t cfg;
    std_cfg(&cfg);
    cfg.blend_velocity = 5.0;

    cnc_segment_t segs[16];
    int n_segs = planner_plan(blocks, (size_t)n, &cfg, segs, 16);

    CHECK(n_segs == 2, "2 product segments");
    if (n_segs == 2) {
        double v = segs[0].v_end;
        CHECK_NEAR(v, 5.0 / sqrt(2.0), 1e-9,
                   "corner to 90°: v = blend_velocity / sqrt(2)");
        double dv = 2.0 * v * sin(M_PI / 4.0);
        CHECK_NEAR(dv, cfg.blend_velocity, 1e-9,
                   "velocity jump at corner = blend_velocity");
    }
}

/* A reversal (U-turn) imposes a minimum passing speed */
static void test_g64_reversal(void)
{
    printf("test_g64_reversal:\n");
    gcode_block_t blocks[8];
    int n = 0;

    blocks[n++] = blk_mode(GCODE_G90);
    blocks[n++] = blk_mode(GCODE_G64);
    blocks[n] = blk_move(GCODE_G1);
    set_x(&blocks[n], 10.0);
    set_f(&blocks[n], 50.0);
    n++;
    blocks[n] = blk_move(GCODE_G1);
    set_x(&blocks[n], 0.0);      /* backspace */
    n++;

    planner_config_t cfg;
    std_cfg(&cfg);
    cfg.blend_velocity = 5.0;

    cnc_segment_t segs[16];
    int n_segs = planner_plan(blocks, (size_t)n, &cfg, segs, 16);

    CHECK(n_segs == 2, "2 product segments");
    if (n_segs == 2)
        CHECK_NEAR(segs[0].v_end, 2.5, 1e-9, "half turn: v = blend_velocity / 2");
}

static void test_g61_exact_stop(void)
{
    printf("test_g61_exact_stop:\n");
    gcode_block_t blocks[8];
    int n = 0;

    blocks[n++] = blk_mode(GCODE_G90);
    blocks[n++] = blk_mode(GCODE_G61);
    blocks[n] = blk_move(GCODE_G1);
    set_x(&blocks[n], 10.0);
    set_f(&blocks[n], 50.0);
    n++;
    blocks[n] = blk_move(GCODE_G1);
    set_x(&blocks[n], 10.0);
    set_y(&blocks[n], 10.0);
    n++;

    planner_config_t cfg;
    std_cfg(&cfg);

    cnc_segment_t segs[16];
    int n_segs = planner_plan(blocks, (size_t)n, &cfg, segs, 16);

    CHECK(n_segs == 2, "2 product segments");
    if (n_segs == 2) {
        CHECK_NEAR(segs[1].v_start, 0.0, 1e-12, "zero initial velocity (exact stop)");
        CHECK_NEAR(segs[0].v_end, 0.0, 1e-12, "zero final velocity (exact stop)");
    }
}

/* No position jump: p1[i] must coincide with p0[i+1] */
static void test_geometric_continuity(void)
{
    printf("test_geometric_continuity:\n");

    gcode_block_t blocks[16];
    int n = 0;

    blocks[n++] = blk_mode(GCODE_G90);
    blocks[n++] = blk_mode(GCODE_G61);

    blocks[n] = blk_move(GCODE_G1); set_z(&blocks[n], -5.0); set_f(&blocks[n], 800.0); n++;
    blocks[n] = blk_move(GCODE_G1); set_x(&blocks[n], 100.0); n++;

    blocks[n] = blk_move(GCODE_G2);
    set_x(&blocks[n], 75.0); set_y(&blocks[n], 25.0);
    set_i(&blocks[n], 0.0);  set_j(&blocks[n], 25.0); n++;

    blocks[n] = blk_move(GCODE_G3);
    set_x(&blocks[n], 50.0); set_y(&blocks[n], 0.0);
    set_i(&blocks[n], 0.0);  set_j(&blocks[n], -25.0); n++;

    blocks[n] = blk_move(GCODE_G1); set_z(&blocks[n], 0.0); n++;
    blocks[n] = blk_move(GCODE_G0); set_x(&blocks[n], 0.0); set_y(&blocks[n], 0.0); n++;

    planner_config_t cfg;
    std_cfg(&cfg);

    cnc_segment_t segs[32];
    int n_segs = planner_plan(blocks, (size_t)n, &cfg, segs, 32);

    CHECK(n_segs == 6, "6 product segments");

    double max_gap = 0.0;
    int k;
    for (k = 1; k < n_segs; k++) {
        double d = cnc_point_distance(&segs[k - 1].p1, &segs[k].p0);
        if (d > max_gap)
            max_gap = d;
    }
    CHECK_NEAR(max_gap, 0.0, 1e-9, "no position jump between segments");

    if (n_segs == 6) {
        CHECK_NEAR(segs[n_segs - 1].p1.x, 0.0, 1e-9, "return X = 0");
        CHECK_NEAR(segs[n_segs - 1].p1.y, 0.0, 1e-9, "return Y = 0");
        CHECK_NEAR(segs[n_segs - 1].p1.z, 0.0, 1e-9, "return Z = 0");
    }
}

/* The velocity on an arc must respect the lateral acceleration limit */
static void test_arc_lateral_limit(void)
{
    printf("test_arc_lateral_limit:\n");
    gcode_block_t blocks[4];
    int n = 0;

    blocks[n++] = blk_mode(GCODE_G90);
    /* Semicircle with radius 1 mm: v_lat = sqrt(a_lat · r) = sqrt(200) ≈ 14.1 */
    blocks[n] = blk_move(GCODE_G2);
    set_x(&blocks[n], 2.0);
    set_y(&blocks[n], 0.0);
    set_i(&blocks[n], 1.0);
    set_j(&blocks[n], 0.0);
    set_f(&blocks[n], 100.0);
    n++;

    planner_config_t cfg;
    std_cfg(&cfg);
    cfg.a_lat_max = 200.0;

    cnc_segment_t segs[16];
    int n_segs = planner_plan(blocks, (size_t)n, &cfg, segs, 16);

    CHECK(n_segs == 1, "1 product segment");
    if (n_segs == 1) {
        double r = segs[0].arc_radius;
        double v = segs[0].v_max;
        double a_lat = v * v / r;
        CHECK(a_lat <= cfg.a_lat_max * 1.001,
              "lateral acceleration <= a_lat_max");
    }
}

/* The total acceleration (tangential + centripetal) remains under a_max */
static void test_arc_accel_budget(void)
{
    printf("test_arc_accel_budget:\n");
    gcode_block_t blocks[4];
    int n = 0;

    blocks[n++] = blk_mode(GCODE_G90);
    blocks[n] = blk_move(GCODE_G2);
    set_x(&blocks[n], 50.0);
    set_y(&blocks[n], 0.0);
    set_i(&blocks[n], 25.0);
    set_j(&blocks[n], 0.0);
    set_f(&blocks[n], 100.0);
    n++;

    planner_config_t cfg;
    std_cfg(&cfg);

    cnc_segment_t segs[16];
    int n_segs = planner_plan(blocks, (size_t)n, &cfg, segs, 16);

    CHECK(n_segs == 1, "1 product segment");
    if (n_segs == 1) {
        double v = segs[0].v_max;
        double a_cent = v * v / segs[0].arc_radius;
        double a_tan = segs[0].a_acc;
        double a_tot = sqrt(a_tan * a_tan + a_cent * a_cent);
        CHECK(a_tot <= cfg.a_max * 1.001, "|a| total <= a_max on the arc");
    }
}

/* --- Acceleration jump at curvature junctions -------------------------
 *
 * a⃗ₙ = v²·κ⃗. When the curvature vector changes at a junction, the acceleration
 * jumps from v²·|Δκ⃗|. The planner limits this jump to a_jump_max by reducing the
 * passage velocity — without changing the path. */

/* Inflection G2 → G3 of the same radius: κ⃗ reverses, |Δκ⃗| = 2/r.
 * The passage velocity must be equal to sqrt(a_jump·r/2), which gives a jump
 * acceleration EXACTLY equal to a_jump_max. */
static void test_curvature_jump_inflection(void)
{
    printf("test_curvature_jump_inflection:\n");

    gcode_block_t blocks[8];
    int n = 0;
    double r = 25.0;

    blocks[n++] = blk_mode(GCODE_G90);
    blocks[n++] = blk_mode(GCODE_G64);

    /* Start (0,0). G2 center arc (0,25): quarter turn → (25,25) */
    blocks[n] = blk_move(GCODE_G2);
    set_i(&blocks[n], 0.0);  set_j(&blocks[n], r);
    set_x(&blocks[n], r);    set_y(&blocks[n], r);
    set_f(&blocks[n], 100.0);
    n++;

    /* Center arc G3 (50,25): tangent to the previous one, REVERSED curvature */
    blocks[n] = blk_move(GCODE_G3);
    set_i(&blocks[n], r);    set_j(&blocks[n], 0.0);
    set_x(&blocks[n], 2.0 * r); set_y(&blocks[n], 2.0 * r);
    n++;

    planner_config_t cfg;
    std_cfg(&cfg);
    cfg.blend_velocity = 1000.0;   /* neutralizes angle limit */
    cfg.a_jump_max = 100.0;

    cnc_segment_t segs[16];
    int n_segs = planner_plan(blocks, (size_t)n, &cfg, segs, 16);

    CHECK(n_segs == 2, "2 bows products");
    if (n_segs != 2)
        return;

    /* The two arcs must be tangent (otherwise the test does not test the correct one
     * phenomenon: it would be the angle limit which would act) */
    CHECK(segs[0].arc_dir == 1 && segs[1].arc_dir == -1, "G2 then G3");

    double v = segs[0].v_end;
    CHECK_NEAR(v, sqrt(cfg.a_jump_max * r / 2.0), 1e-6,
               "v_junction = sqrt(a_jump·r/2)");

    /* Effective acceleration jump: v²·|Δκ⃗| = v²·2/r */
    double jump = v * v * 2.0 / r;
    CHECK_NEAR(jump, cfg.a_jump_max, 1e-6,
               "acceleration jump = a_jump_max exactly");

    CHECK_NEAR(segs[0].v_end, segs[1].v_start, 1e-12,
               "continuity of velocity at the junction");
}

/* Two arcs with the SAME center and SAME direction: the curvature is continuous.
 * No restraints should be applied. */
static void test_curvature_jump_same_center(void)
{
    printf("test_curvature_jump_same_center:\n");

    gcode_block_t blocks[8];
    int n = 0;
    double r = 25.0;

    blocks[n++] = blk_mode(GCODE_G90);
    blocks[n++] = blk_mode(GCODE_G64);

    /* Start (0,0), center (0,25): two consecutive quarter turns G2 */
    blocks[n] = blk_move(GCODE_G2);
    set_i(&blocks[n], 0.0);  set_j(&blocks[n], r);
    set_x(&blocks[n], r);    set_y(&blocks[n], r);
    set_f(&blocks[n], 100.0);
    n++;

    /* Same center (0,25), seen from (25,25): I = -25, J = 0 */
    blocks[n] = blk_move(GCODE_G2);
    set_i(&blocks[n], -r);   set_j(&blocks[n], 0.0);
    set_x(&blocks[n], 0.0);  set_y(&blocks[n], 2.0 * r);
    n++;

    planner_config_t cfg;
    std_cfg(&cfg);
    cfg.blend_velocity = 1000.0;
    cfg.a_jump_max = 100.0;

    cnc_segment_t segs[16];
    int n_segs = planner_plan(blocks, (size_t)n, &cfg, segs, 16);

    CHECK(n_segs == 2, "2 bows products");
    if (n_segs != 2)
        return;

    CHECK_NEAR(segs[0].arc_center.x, segs[1].arc_center.x, 1e-9, "same center");
    CHECK_NEAR(segs[0].arc_center.y, segs[1].arc_center.y, 1e-9, "same center Y");

    /* The passage velocity must remain at the limit of the segment, without being
     * reduced by the curvature criterion. */
    double v_lim = planner_segment_vel_limit(&segs[0], &cfg);
    CHECK_NEAR(segs[0].v_end, v_lim, 1e-6,
               "continuous curvature: no clamping");
}

/* Line → tangent arc: |Δκ⃗| = 1/r, so v <= sqrt(a_jump·r).
 * This junction is NOT limited by the angle criterion (it is tangent),
 * it is therefore the new terminal which acts. */
static void test_curvature_jump_line_to_arc(void)
{
    printf("test_curvature_jump_line_to_arc:\n");

    gcode_block_t blocks[8];
    int n = 0;
    double r = 25.0;

    blocks[n++] = blk_mode(GCODE_G90);
    blocks[n++] = blk_mode(GCODE_G64);

    /* Line along +X to (50,0) */
    blocks[n] = blk_move(GCODE_G1);
    set_x(&blocks[n], 50.0);
    set_f(&blocks[n], 100.0);
    n++;

    /* Center arc G3 (50,25): the input tangent is +X → tangent */
    blocks[n] = blk_move(GCODE_G3);
    set_i(&blocks[n], 0.0);  set_j(&blocks[n], r);
    set_x(&blocks[n], 50.0 + r); set_y(&blocks[n], r);
    n++;

    planner_config_t cfg;
    std_cfg(&cfg);
    cfg.blend_velocity = 1000.0;
    cfg.a_jump_max = 100.0;

    cnc_segment_t segs[16];
    int n_segs = planner_plan(blocks, (size_t)n, &cfg, segs, 16);

    CHECK(n_segs == 2, "2 product segments");
    if (n_segs != 2)
        return;

    double v = segs[0].v_end;
    double expect = sqrt(cfg.a_jump_max * r);   /* |Δκ⃗| = 1/r */
    CHECK_NEAR(v, dmin_test(expect, planner_segment_vel_limit(&segs[1], &cfg)),
               1e-6, "v_junction = sqrt(a_jump·r)");

    double jump = v * v / r;
    CHECK(jump <= cfg.a_jump_max * 1.001, "acceleration jump <= a_jump_max");
}

/* A large radius produces a weak jump: no bridle should appear. */
static void test_curvature_jump_large_radius(void)
{
    printf("test_curvature_jump_large_radius:\n");

    gcode_block_t blocks[8];
    int n = 0;
    double r = 2000.0;   /* sqrt(a_jump·r) = sqrt(100·2000) = 447 > v_max */

    blocks[n++] = blk_mode(GCODE_G90);
    blocks[n++] = blk_mode(GCODE_G64);

    blocks[n] = blk_move(GCODE_G1);
    set_x(&blocks[n], 50.0);
    set_f(&blocks[n], 100.0);
    n++;

    blocks[n] = blk_move(GCODE_G3);
    set_i(&blocks[n], 0.0);  set_j(&blocks[n], r);
    set_x(&blocks[n], 50.0 + r); set_y(&blocks[n], r);
    n++;

    planner_config_t cfg;
    std_cfg(&cfg);
    cfg.blend_velocity = 1000.0;
    cfg.a_jump_max = 100.0;

    cnc_segment_t segs[16];
    int n_segs = planner_plan(blocks, (size_t)n, &cfg, segs, 16);

    CHECK(n_segs == 2, "2 product segments");
    if (n_segs == 2) {
        double v_lim = dmin_test(planner_segment_vel_limit(&segs[0], &cfg),
                                 planner_segment_vel_limit(&segs[1], &cfg));
        CHECK_NEAR(segs[0].v_end, v_lim, 1e-6,
                   "large radius: no restraint by curvature");
    }
}

/* The default ratio must apply when a_jump_max is not specified */
static void test_a_jump_default_ratio(void)
{
    printf("test_a_jump_default_ratio:\n");

    planner_config_t cfg;
    planner_config_init(&cfg);
    CHECK_NEAR(cfg.a_jump_max, 0.0, 1e-12,
               "a_jump_max = 0 by default (ratio derivative)");
    CHECK_NEAR(cfg.a_lat_max, 0.0, 1e-12,
               "a_lat_max = 0 by default (ratio derivative)");

    /* Checks that the default gives CNC_DEFAULT_AJUMP_RATIO × a_max */
    gcode_block_t blocks[8];
    int n = 0;
    double r = 25.0;

    blocks[n++] = blk_mode(GCODE_G90);
    blocks[n++] = blk_mode(GCODE_G64);
    blocks[n] = blk_move(GCODE_G2);
    set_i(&blocks[n], 0.0);  set_j(&blocks[n], r);
    set_x(&blocks[n], r);    set_y(&blocks[n], r);
    set_f(&blocks[n], 100.0);
    n++;
    blocks[n] = blk_move(GCODE_G3);
    set_i(&blocks[n], r);    set_j(&blocks[n], 0.0);
    set_x(&blocks[n], 2.0 * r); set_y(&blocks[n], 2.0 * r);
    n++;

    std_cfg(&cfg);
    cfg.blend_velocity = 1000.0;
    cfg.a_jump_max = 0.0;          /* → default ratio */

    cnc_segment_t segs[16];
    int n_segs = planner_plan(blocks, (size_t)n, &cfg, segs, 16);

    CHECK(n_segs == 2, "2 bows products");
    if (n_segs == 2) {
        double a_jump = cfg.j_max * CNC_DEFAULT_AJUMP_TIME;
        double jump = segs[0].v_end * segs[0].v_end * 2.0 / r;
        CHECK_NEAR(jump, a_jump, 1e-6,
                   "jump = j_max × CNC_DEFAULT_AJUMP_TIME");
    }
}

/* G64 P<tol> must be stored and propagated to segments */
static void test_g64_tolerance_stored(void)
{
    printf("test_g64_tolerance_stored:\n");

    planner_config_t cfg;
    std_cfg(&cfg);

    planner_state_t st;
    planner_state_init(&st);
    CHECK_NEAR(st.blend_tolerance, 0.0, 1e-12, "zero tolerance at init");

    cnc_segment_t segs[8];

    /* G64 P0.05 */
    gcode_block_t b = blk_mode(GCODE_G64);
    set_p(&b, 0.05);
    planner_plan_block(&b, &st, &cfg, segs, 8);
    CHECK_NEAR(st.blend_tolerance, 0.05, 1e-12, "G64 P0.05 stored");

    /* The next segment must carry the tolerance */
    gcode_block_t mv = blk_move(GCODE_G1);
    set_x(&mv, 10.0);
    set_f(&mv, 50.0);
    int made = planner_plan_block(&mv, &st, &cfg, segs, 8);
    CHECK(made == 1, "product segment");
    if (made == 1)
        CHECK_NEAR(segs[0].blend_tolerance, 0.05, 1e-12,
                   "tolerance propagated to the segment");

    /* G64 without P: exact path */
    gcode_block_t b2 = blk_mode(GCODE_G64);
    planner_plan_block(&b2, &st, &cfg, segs, 8);
    CHECK_NEAR(st.blend_tolerance, 0.0, 1e-12, "G64 without P: zero tolerance");

    /* G61 resets the tolerance to zero */
    st.blend_tolerance = 0.05;
    gcode_block_t b3 = blk_mode(GCODE_G61);
    planner_plan_block(&b3, &st, &cfg, segs, 8);
    CHECK_NEAR(st.blend_tolerance, 0.0, 1e-12, "G61 cancels the tolerance");
}

/* An arc without an exploitable center for the active plane must be rejected */
static void test_arc_invalid_center(void)
{
    printf("test_arc_invalid_center:\n");

    planner_config_t cfg;
    std_cfg(&cfg);
    cnc_segment_t segs[8];

    /* G18 (ZX plane) expects K and/or I; here only J is provided */
    gcode_block_t blocks[4];
    int n = 0;
    blocks[n++] = blk_mode(GCODE_G18);
    blocks[n++] = blk_mode(GCODE_G90);
    blocks[n] = blk_move(GCODE_G2);
    set_x(&blocks[n], 10.0);
    set_z(&blocks[n], 10.0);
    set_j(&blocks[n], 5.0);      /* out of plane */
    set_f(&blocks[n], 50.0);
    n++;

    CHECK(planner_plan(blocks, (size_t)n, &cfg, segs, 8) < 0,
          "G18 with J offset only: rejected");
}

/* --- Coupled resolution (v, a, j) --------------------------------------------
 *
 * The triplet returned by the planner must satisfy SIMULTANEOUSLY, for a
 * arc of curvature κ:
 *
 *     |a⃗| = sqrt(a² + (κv²)²) <= a_max
 *     |j⃗| = sqrt((j + κ²v³)² + (3κav)²) <= j_max
 *
 * and leave an EXPLOIABLE tangential dynamic (a > 0 and j > 0), without
 * which the segment would be intraversable as soon as it is necessary to change velocity and
 * the whole chain would collapse at the stop.
 *
 * The case κ²v³ > j_max is the historical trap: at CONSTANT velocity, the
 * centripetal vector rotates and produces by itself a jerk κ²v³ that nothing in
 * the profile cannot compensate. */
static void test_coupled_limits(void)
{
    printf("test_coupled_limits:\n");

    /* From very tight to very open, and from short to long arches */
    double radii[]  = { 0.5, 1.0, 2.0, 5.0, 25.0, 100.0, 1000.0 };
    double sweeps[] = { 0.25, 1.0 };    /* fraction of turn */
    size_t ri, si;

    planner_config_t cfg;
    std_cfg(&cfg);          /* v_max 100, a_max 1000, j_max 10000 */

    for (ri = 0; ri < sizeof(radii) / sizeof(radii[0]); ri++) {
        for (si = 0; si < sizeof(sweeps) / sizeof(sweeps[0]); si++) {
            double r = radii[ri];
            double turn = sweeps[si];

            gcode_block_t blocks[4];
            int n = 0;

            blocks[n++] = blk_mode(GCODE_G90);
            blocks[n] = blk_move(GCODE_G2);
            set_i(&blocks[n], r);      /* center in (r, 0) */
            set_j(&blocks[n], 0.0);
            /* G2 = decreasing angle from 180° */
            {
                double a0 = M_PI;
                double a1 = a0 - 2.0 * M_PI * turn;
                set_x(&blocks[n], r + r * cos(a1));
                set_y(&blocks[n], r * sin(a1));
            }
            set_f(&blocks[n], 100.0);
            n++;

            cnc_segment_t segs[8];
            int n_segs = planner_plan(blocks, (size_t)n, &cfg, segs, 8);

            char msg[192];
            snprintf(msg, sizeof(msg), "r=%.1f turn=%.2f: product segment",
                     r, turn);
            CHECK(n_segs == 1, msg);
            if (n_segs != 1)
                continue;

            double v = planner_segment_vel_limit(&segs[0], &cfg);
            double a = planner_segment_accel_limit(&segs[0], &cfg);
            double j = planner_segment_jerk_limit(&segs[0], &cfg);
            double k = 1.0 / segs[0].arc_radius;   /* plane arc */

            /* (1) Tangential dynamics remain usable */
            snprintf(msg, sizeof(msg),
                     "r=%.1f turn=%.2f: a=%.1f > 0 and j=%.1f > 0",
                     r, turn, a, j);
            CHECK(v > 0.0 && a > 0.0 && j > 0.0, msg);

            /* (2) Acceleration standard */
            double a_cent = k * v * v;
            double a_tot = sqrt(a * a + a_cent * a_cent);
            snprintf(msg, sizeof(msg),
                     "r=%.1f turn=%.2f : |a| = %.1f <= a_max", r, turn, a_tot);
            CHECK(a_tot <= cfg.a_max * 1.001, msg);

            /* (3) Jerk norm, worst sign (phases 3 and 5: j_profile < 0) */
            double j_rot = k * k * v * v * v;
            double j_norm_comp = 3.0 * k * a * v;
            double j_tot = sqrt((j + j_rot) * (j + j_rot)
                              + j_norm_comp * j_norm_comp);
            snprintf(msg, sizeof(msg),
                     "r=%.1f turn=%.2f: |j| = %.1f <= j_max (rot only %.1f)",
                     r, turn, j_tot, j_rot);
            CHECK(j_tot <= cfg.j_max * 1.001, msg);

            /* (4) The rotation alone must fit within the budget: this is the limit
             *     v <= (j_max/κ²)^(1/3) which was missing before. */
            snprintf(msg, sizeof(msg),
                     "r=%.1f turn=%.2f: rotation jerk alone <= j_max",
                     r, turn);
            CHECK(j_rot <= cfg.j_max * 1.001, msg);

            /* (5) The product profile must be REALLY executable:
             *     a_acc <= a and the memorized jerk == that of the profile. */
            snprintf(msg, sizeof(msg),
                     "r=%.1f turn=%.2f: seg->j_max == profile jerk",
                     r, turn);
            CHECK_NEAR(segs[0].j_max, j, 1e-12, msg);

            snprintf(msg, sizeof(msg),
                     "r=%.1f turn=%.2f: a_acc (%.1f) <= a_lim (%.1f)",
                     r, turn, segs[0].a_acc, a);
            CHECK(segs[0].a_acc <= a * 1.001, msg);

            /* (6) Consistency a_acc = j·t_j: this is the identity on which
             *     the interpolator relies to reconstruct the phases. */
            if (segs[0].t_phase[0] > 1e-12) {
                snprintf(msg, sizeof(msg),
                         "r=%.1f turn=%.2f: a_acc == j·t_j (replayable)",
                         r, turn);
                CHECK_NEAR(segs[0].a_acc, segs[0].j_max * segs[0].t_phase[0],
                           1e-6 * cfg.a_max, msg);
            }
        }
    }
}

/* On a straight line, no coupling: the machine limits must be rendered
 * as is. The correction should not cost the linear segments anything. */
static void test_coupled_limits_line_untouched(void)
{
    printf("test_coupled_limits_line_untouched:\n");

    gcode_block_t blocks[4];
    int n = 0;

    blocks[n++] = blk_mode(GCODE_G90);
    blocks[n] = blk_move(GCODE_G1);
    set_x(&blocks[n], 100.0);
    set_f(&blocks[n], 80.0);
    n++;

    planner_config_t cfg;
    std_cfg(&cfg);

    cnc_segment_t segs[8];
    int n_segs = planner_plan(blocks, (size_t)n, &cfg, segs, 8);

    CHECK(n_segs == 1, "1 product segment");
    if (n_segs != 1)
        return;

    CHECK_NEAR(planner_segment_vel_limit(&segs[0], &cfg), 80.0, 1e-12,
               "right: v_limit = feedrate");
    CHECK_NEAR(planner_segment_accel_limit(&segs[0], &cfg), cfg.a_max, 1e-12,
               "right: a_limit = a_max");
    CHECK_NEAR(planner_segment_jerk_limit(&segs[0], &cfg), cfg.j_max, 1e-12,
               "right: j_limit = j_max");
}

/* The resolution is IDEMPOTENT: re-finalizing an already planned chain does not
 * should not slow it down a little more with each call (the memorized limits
 * would otherwise be taken up as a new request, in cascade). */
static void test_limits_idempotent(void)
{
    printf("test_limits_idempotent:\n");

    gcode_block_t blocks[8];
    int n = 0;

    blocks[n++] = blk_mode(GCODE_G90);
    blocks[n++] = blk_mode(GCODE_G64);
    blocks[n] = blk_move(GCODE_G2);
    set_i(&blocks[n], 10.0);
    set_j(&blocks[n], 0.0);
    set_x(&blocks[n], 20.0);
    set_y(&blocks[n], 0.0);
    set_f(&blocks[n], 100.0);
    n++;
    blocks[n] = blk_move(GCODE_G1);
    set_x(&blocks[n], 60.0);
    n++;

    planner_config_t cfg;
    std_cfg(&cfg);

    cnc_segment_t segs[8];
    int n_segs = planner_plan(blocks, (size_t)n, &cfg, segs, 8);
    CHECK(n_segs == 2, "2 product segments");
    if (n_segs != 2)
        return;

    double v0 = segs[0].v_limit, a0 = segs[0].a_max, j0 = segs[0].j_max;
    double t0 = segs[0].t_total + segs[1].t_total;

    planner_finalize(segs, (size_t)n_segs, &cfg);
    planner_finalize(segs, (size_t)n_segs, &cfg);

    CHECK_NEAR(segs[0].v_limit, v0, 1e-12, "v_limit stable after re-finalize");
    CHECK_NEAR(segs[0].a_max, a0, 1e-12, "a_max stable after re-finalize");
    CHECK_NEAR(segs[0].j_max, j0, 1e-12, "j_max stable after re-finalize");
    CHECK_NEAR(segs[0].t_total + segs[1].t_total, t0, 1e-9,
               "stable total duration after re-finalize");
}

/* =============================================================================
 * Blending of corners by clothoid (G64 P)
 * ============================================================================= */

/* Constructs a path in L: (0,0) → (len,0) → (len, len).
 * `tol` > 0 ⇒ G64 P<tol>, `tol` == 0 ⇒ G64 bare (exact corner). */
static int build_corner(cnc_segment_t *segs, size_t cap,
                        const planner_config_t *cfg,
                        double len, double tol, double feed)
{
    gcode_block_t blocks[8];
    int n = 0;

    blocks[n++] = blk_mode(GCODE_G17);
    blocks[n++] = blk_mode(GCODE_G90);

    gcode_block_t g64 = blk_mode(GCODE_G64);
    if (tol > 0.0)
        set_p(&g64, tol);
    blocks[n++] = g64;

    gcode_block_t m1 = blk_move(GCODE_G1);
    set_x(&m1, len);
    set_y(&m1, 0.0);
    set_f(&m1, feed);
    blocks[n++] = m1;

    gcode_block_t m2 = blk_move(GCODE_G1);
    set_x(&m2, len);
    set_y(&m2, len);
    blocks[n++] = m2;

    return planner_plan(blocks, (size_t)n, cfg, segs, cap);
}

/* Sum of durations of all segments (cycle time) */
static double total_time(const cnc_segment_t *segs, int n)
{
    double t = 0.0;
    int i;
    for (i = 0; i < n; i++)
        t += segs[i].t_total;
    return t;
}

/* Maximum deviation of the path RECONSTRUCTED (by sampling of
 * segments) to the programmed polyline. This is the measurement of the G64 P criterion. */
static double dist_pt_seg(const cnc_point_t *p,
                          const cnc_point_t *a, const cnc_point_t *b)
{
    double dx = b->x - a->x, dy = b->y - a->y, dz = b->z - a->z;
    double len2 = dx * dx + dy * dy + dz * dz;
    if (len2 <= 0.0)
        return cnc_point_distance(p, a);

    double t = ((p->x - a->x) * dx + (p->y - a->y) * dy + (p->z - a->z) * dz) / len2;
    if (t < 0.0) t = 0.0;
    if (t > 1.0) t = 1.0;

    cnc_point_t q;
    q.x = a->x + t * dx;
    q.y = a->y + t * dy;
    q.z = a->z + t * dz;
    return cnc_point_distance(p, &q);
}

static void test_clothoid_corner_inserted(void)
{
    printf("test_clothoid_corner_inserted:\n");

    planner_config_t cfg;
    std_cfg(&cfg);

    cnc_segment_t segs[16];

    /* Without tolerance: the corner remains exact, TWO segments only.
     * This is the NONE-REGRESSION test of historical behavior. */
    int n_plain = build_corner(segs, 16, &cfg, 50.0, 0.0, 20.0);
    CHECK(n_plain == 2, "G64 without P: 2 segments (no blend inserted)");
    CHECK(!segs[0].is_clothoid && !segs[1].is_clothoid,
          "G64 without P: no segment is a clothoid");

    /* With tolerance: two blending segments are inserted in the middle */
    cnc_segment_t sb[16];
    int n_blend = build_corner(sb, 16, &cfg, 50.0, 0.5, 20.0);
    CHECK(n_blend == 4, "G64 P0.5: 4 segments (right, 2 spiral, right)");
    if (n_blend != 4)
        return;

    CHECK(!sb[0].is_clothoid, "segment 0: right");
    CHECK(sb[1].is_clothoid, "segment 1: clothoid");
    CHECK(sb[2].is_clothoid, "segment 2: clothoid");
    CHECK(!sb[3].is_clothoid, "segment 3: right");

    /* κ rises from 0 to κ_max then drops back to 0: this is the whole logic of
     * blending, and this is what cancels the two junction jumps. */
    CHECK_NEAR(sb[1].clothoid.k0, 0.0, 1e-15, "blend: κ part of 0");
    CHECK(sb[1].clothoid.sigma > 0.0, "blend 1st half: σ > 0 (κ rises)");
    CHECK(sb[2].clothoid.sigma < 0.0, "blend 2 by half: σ < 0 (κ goes down)");
    CHECK_NEAR(sb[1].clothoid.k0 + sb[1].clothoid.sigma * sb[1].length,
               sb[2].clothoid.k0, 1e-12, "κ continues in the middle of the blend");
    CHECK_NEAR(sb[2].clothoid.k0 + sb[2].clothoid.sigma * sb[2].length,
               0.0, 1e-12, "blend: κ returns to 0 on exit");

    /* The neighboring lines have been trimmed */
    CHECK(sb[0].length < 50.0, "straight incoming trimmed");
    CHECK(sb[3].length < 50.0, "right outgoing trimmed");
    CHECK_NEAR(sb[1].length, sb[2].length, 1e-12,
               "the two halves of the blend have the same length (symmetry)");

    /* Fundamental controller invariant: no position jump */
    quiet_fail = 0;
    int i;
    for (i = 0; i + 1 < n_blend; i++) {
        QNEAR(sb[i].p1.x, sb[i + 1].p0.x, 1e-12);
        QNEAR(sb[i].p1.y, sb[i + 1].p0.y, 1e-12);
        QNEAR(sb[i].p1.z, sb[i + 1].p0.z, 1e-12);
    }
    CHECK(quiet_fail == 0, "p1[i] == p0[i+1] exact on the entire chain");

    /* Start and arrival programmed unchanged: the blend ONLY moves
     * inside the corner. */
    CHECK_NEAR(sb[0].p0.x, 0.0, 1e-12, "starting point unchanged (x)");
    CHECK_NEAR(sb[0].p0.y, 0.0, 1e-12, "starting point unchanged (y)");
    CHECK_NEAR(sb[3].p1.x, 50.0, 1e-12, "arrival point unchanged (x)");
    CHECK_NEAR(sb[3].p1.y, 50.0, 1e-12, "arrival point unchanged (y)");
}

static void test_clothoid_corner_continuity(void)
{
    printf("test_clothoid_corner_continuity:\n");

    planner_config_t cfg;
    std_cfg(&cfg);

    cnc_segment_t sb[16];
    int n = build_corner(sb, 16, &cfg, 50.0, 0.5, 20.0);
    if (n != 4) {
        CHECK(0, "4 expected segments");
        return;
    }

    /* Continuity of the TANGENT and the CURVATURE VECTOR at the three junctions
     * internal. This is the property that makes `blend_velocity` and `a_jump_max`
     * inoperative, therefore which allows the high passage velocity.
     *
     * The tangents are reconstructed here via the interpolation of the velocities of the
     * planner: we compare v_end of segment i and v_start of segment i+1 in
     * MANAGEMENT. */
    quiet_fail = 0;
    int i;
    for (i = 0; i + 1 < n; i++) {
        /* Output tangent of i: finite difference on the geometry of
         * segment (we do not have segment_tangent outside the planner). */
        cnc_vec3_t t_out, t_in;
        cnc_point_sub(&sb[i].p1, &sb[i].p0, &t_out);

        if (sb[i].is_clothoid) {
            cnc_clothoid_tangent(&sb[i].clothoid, sb[i].clothoid.length, &t_out);
        } else {
            cnc_vec_normalize(&t_out, &t_out);
        }

        if (sb[i + 1].is_clothoid) {
            cnc_clothoid_tangent(&sb[i + 1].clothoid, 0.0, &t_in);
        } else {
            cnc_point_sub(&sb[i + 1].p1, &sb[i + 1].p0, &t_in);
            cnc_vec_normalize(&t_in, &t_in);
        }

        /* |Δt| == 0 ⇒ no instantaneous rotation of the velocity vector */
        cnc_vec3_t dt;
        cnc_vec_sub(&t_in, &t_out, &dt);
        QNEAR(cnc_vec_norm(&dt), 0.0, 1e-9);

        /* |Δκ⃗| == 0 ⇒ no normal acceleration step */
        cnc_vec3_t k_out = { 0.0, 0.0, 0.0 };
        cnc_vec3_t k_in = { 0.0, 0.0, 0.0 };
        if (sb[i].is_clothoid)
            cnc_clothoid_curvature_vector(&sb[i].clothoid,
                                          sb[i].clothoid.length, &k_out);
        if (sb[i + 1].is_clothoid)
            cnc_clothoid_curvature_vector(&sb[i + 1].clothoid, 0.0, &k_in);

        cnc_vec3_t dk;
        cnc_vec_sub(&k_in, &k_out, &dk);
        QNEAR(cnc_vec_norm(&dk), 0.0, 1e-12);
    }
    CHECK(quiet_fail == 0,
          "|Δtangent| = 0 and |Δκ⃗| = 0 at the 3 junctions of the blend");

    /* Junction velocity: it is no longer limited by blend_velocity.
     * Without blending, a corner at 90° would impose
     *     v = blend_velocity / (2·sin45°) = 5/1.414 = 3.5 mm/s.
     * With blend, we must be very superior. */
    double v_corner_exact = cfg.blend_velocity / (2.0 * sin(M_PI / 4.0));
    CHECK(sb[1].v_start > v_corner_exact,
          "blend entry velocity > velocity of an exact corner");
    printf("v exact corner = %.2f mm/s | v blend = %.2f mm/s\n",
           v_corner_exact, sb[1].v_start);
}

static void test_clothoid_corner_deviation(void)
{
    printf("test_clothoid_corner_deviation:\n");

    planner_config_t cfg;
    std_cfg(&cfg);

    static const double TOL[] = { 0.3, 0.5, 1.0, 2.0 };
    const int NT = (int)(sizeof(TOL) / sizeof(TOL[0]));
    int t;

    /* Scheduled top of L corner */
    cnc_point_t V = { 50.0, 0.0, 0.0 };
    cnc_point_t P0 = { 0.0, 0.0, 0.0 };
    cnc_point_t P2 = { 50.0, 50.0, 0.0 };

    quiet_fail = 0;
    for (t = 0; t < NT; t++) {
        cnc_segment_t sb[16];
        int n = build_corner(sb, 16, &cfg, 50.0, TOL[t], 20.0);
        QCHECK(n == 4);
        if (n != 4)
            continue;

        /* Samples both spirals and measures the actual deviation at the
         * PROGRAMMED path P0 → V → P2. */
        double max_dev = 0.0;
        int c, k;
        for (c = 1; c <= 2; c++) {
            for (k = 0; k <= 400; k++) {
                double s = sb[c].clothoid.length * (double)k / 400.0;
                cnc_point_t p;
                cnc_clothoid_eval(&sb[c].clothoid, s, &p, NULL, NULL, NULL);

                double d1 = dist_pt_seg(&p, &P0, &V);
                double d2 = dist_pt_seg(&p, &V, &P2);
                double d = (d1 < d2) ? d1 : d2;
                if (d > max_dev)
                    max_dev = d;
            }
        }

        /* The deviation must be <= tolerance (and reach it: the blend exploits
         * all the tolerance granted, otherwise we would lose velocity for
         * nothing). */
        QCHECK(max_dev <= TOL[t] * (1.0 + 1e-6));
        QCHECK(max_dev > TOL[t] * 0.99);
    }
    CHECK(quiet_fail == 0,
          "4 tolerances: deviation measured <= P and operated at more than 99%");
}

static void test_clothoid_corner_faster(void)
{
    printf("test_clothoid_corner_faster:\n");

    planner_config_t cfg;
    std_cfg(&cfg);

    cnc_segment_t plain[16], blend[16];
    int np = build_corner(plain, 16, &cfg, 50.0, 0.0, 20.0);
    int nb = build_corner(blend, 16, &cfg, 50.0, 0.5, 20.0);

    if (np < 1 || nb < 1) {
        CHECK(0, "successful planning");
        return;
    }

    double t_plain = total_time(plain, np);
    double t_blend = total_time(blend, nb);

    printf("exact corner: %.4f s | blended: %.4f s (gain %.1f %%)\n",
           t_plain, t_blend, 100.0 * (t_plain - t_blend) / t_plain);

    /* The whole point of the maneuver: the blend must SAVE time.
     * Without it, you have to decelerate to 3,5 mm/s to cross the corner at 90°. */
    CHECK(t_blend < t_plain, "blending reduces cycle time");

    /* The total distance traveled is slightly SHORTER (the blend
     * cuts the corner), which also contributes to the gain. */
    double len_plain = 0.0, len_blend = 0.0;
    int i;
    for (i = 0; i < np; i++) len_plain += plain[i].length;
    for (i = 0; i < nb; i++) len_blend += blend[i].length;
    CHECK(len_blend < len_plain, "the blend shortens the path");
    CHECK(len_blend > len_plain - 4.0 * 0.5,
          "the shortening remains within the order of the tolerance");
}

static void test_clothoid_profile_replayable(void)
{
    printf("test_clothoid_profile_replayable:\n");

    planner_config_t cfg;
    std_cfg(&cfg);

    cnc_segment_t sb[16];
    int n = build_corner(sb, 16, &cfg, 50.0, 0.5, 20.0);
    if (n != 4) {
        CHECK(0, "4 expected segments");
        return;
    }

    /* THE test that would have caught the historical bug: the interpolator
     * reconstructed a_acc by j_max·t_phase[0]. If the profile was calculated with
     * a jerk different from `seg->j_max`, the acceleration becomes discontinuous and
     * the distance traveled is no longer `length`. */
    quiet_fail = 0;
    int i;
    for (i = 0; i < n; i++) {
        if (sb[i].t_phase[0] > 1e-12)
            QNEAR(sb[i].a_acc, sb[i].j_max * sb[i].t_phase[0],
                  1e-9 * (1.0 + sb[i].a_acc));
        if (sb[i].t_phase[4] > 1e-12)
            QNEAR(sb[i].a_dec, sb[i].j_max * sb[i].t_phase[4],
                  1e-9 * (1.0 + sb[i].a_dec));

        /* The triple must be entered and strictly positive: a segment
         * from blend to a = 0 or j = 0 would be untransversable. */
        QCHECK(sb[i].v_limit > 0.0);
        QCHECK(sb[i].a_max > 0.0);
        QCHECK(sb[i].j_max > 0.0);
        QCHECK(sb[i].t_total > 0.0);
    }
    CHECK(quiet_fail == 0,
          "a_acc == j_max·t_phase[0] and triplet (v,a,j) > 0 on the 4 segments");

    /* The hard bound σv³ <= j_max must be respected on the blends: it is
     * the OWN contribution to the clothoid, which no profile can
     * compensate. */
    quiet_fail = 0;
    for (i = 1; i <= 2; i++) {
        double sigma = fabs(sb[i].clothoid.sigma);
        double v = sb[i].v_limit;
        QCHECK(sigma * v * v * v <= cfg.j_max * (1.0 + 1e-9));
    }
    CHECK(quiet_fail == 0, "σ·v³ <= j_max on the two spirals");
}

static void test_clothoid_corner_refused(void)
{
    printf("test_clothoid_corner_refused:\n");

    planner_config_t cfg;
    std_cfg(&cfg);

    cnc_segment_t segs[16];

    /* G61: no blend, whatever the tolerance stored before */
    {
        gcode_block_t blocks[8];
        int n = 0;
        blocks[n++] = blk_mode(GCODE_G90);
        gcode_block_t g64 = blk_mode(GCODE_G64);
        set_p(&g64, 0.5);
        blocks[n++] = g64;
        blocks[n++] = blk_mode(GCODE_G61);   /* cancels the tolerance */

        gcode_block_t m1 = blk_move(GCODE_G1);
        set_x(&m1, 50.0);
        set_f(&m1, 100.0);
        blocks[n++] = m1;
        gcode_block_t m2 = blk_move(GCODE_G1);
        set_x(&m2, 50.0);
        set_y(&m2, 50.0);
        blocks[n++] = m2;

        int ns = planner_plan(blocks, (size_t)n, &cfg, segs, 16);
        CHECK(ns == 2, "G61 after G64 P: exact corner preserved (2 segments)");
    }

    /* COLLINEAR segments: nothing to blend */
    {
        gcode_block_t blocks[8];
        int n = 0;
        blocks[n++] = blk_mode(GCODE_G90);
        gcode_block_t g64 = blk_mode(GCODE_G64);
        set_p(&g64, 0.5);
        blocks[n++] = g64;

        gcode_block_t m1 = blk_move(GCODE_G1);
        set_x(&m1, 20.0);
        set_f(&m1, 100.0);
        blocks[n++] = m1;
        gcode_block_t m2 = blk_move(GCODE_G1);
        set_x(&m2, 40.0);       /* same direction */
        blocks[n++] = m2;

        int ns = planner_plan(blocks, (size_t)n, &cfg, segs, 16);
        CHECK(ns == 2, "collinear segments: no blend (2 segments)");
    }

    /* Insufficient capacity: graceful degradation, no overflow.
     * The table can only contain the original 2 segments. */
    {
        cnc_segment_t tight[2];
        int ns = build_corner(tight, 2, &cfg, 50.0, 0.5, 20.0);
        CHECK(ns == 2, "just enough capacity: exact corner, no crash");
        CHECK(!tight[0].is_clothoid && !tight[1].is_clothoid,
              "insufficient capacity: no blend inserted");
    }

    /* A straight→arc junction falls under PHASES 2 and 3: it is blendable,
     * but the general solver is free to refuse it (profitability, space). This
     * that we require here is therefore the invariant which is valid in BOTH cases, and not a
     * number of segments — the geometry must remain intact and continuous regardless
     * whatever decision is made. */
    {
        gcode_block_t blocks[8];
        int n = 0;
        blocks[n++] = blk_mode(GCODE_G17);
        blocks[n++] = blk_mode(GCODE_G90);
        gcode_block_t g64 = blk_mode(GCODE_G64);
        set_p(&g64, 0.5);
        blocks[n++] = g64;

        gcode_block_t m1 = blk_move(GCODE_G1);
        set_x(&m1, 20.0);
        set_f(&m1, 100.0);
        blocks[n++] = m1;

        gcode_block_t arc = blk_move(GCODE_G2);
        set_x(&arc, 30.0);
        set_y(&arc, 10.0);
        set_i(&arc, 0.0);
        set_j(&arc, 10.0);
        blocks[n++] = arc;

        int ns = planner_plan(blocks, (size_t)n, &cfg, segs, 16);
        CHECK(ns == 2 || ns == 4,
              "right junction→arc: exact corner preserved or blend inserted");

        quiet_fail = 0;
        int i;
        for (i = 0; i < ns; i++) {
            QCHECK(segs[i].length > 0.0);
            QCHECK(segs[i].t_total > 0.0);
            if (i + 1 < ns) {
                QCHECK(fabs(segs[i].p1.x - segs[i + 1].p0.x) < 1e-9);
                QCHECK(fabs(segs[i].p1.y - segs[i + 1].p0.y) < 1e-9);
                QCHECK(fabs(segs[i].p1.z - segs[i + 1].p0.z) < 1e-9);
            }
        }
        CHECK(quiet_fail == 0,
              "right→arc: continuous chain and no degenerate segment");

        /* The scheduled arrival is never moved by a blend. */
        if (ns >= 2) {
            CHECK_NEAR(segs[ns - 1].p1.x, 30.0, 1e-9, "arrival X = 30 unchanged");
            CHECK_NEAR(segs[ns - 1].p1.y, 10.0, 1e-9, "arrival Y = 10 unchanged");
        }
    }
}

/* Tangent and curvature vector at the ends of a segment, REWRITTEN here.
 *
 * The planner has the same functions, but `static`. Redirect them into the
 * test is deliberate: call the planner code to check the planner
 * would allow a false sign convention on both sides. These versions
 * only read the public description of the segment. */
static void seg_tangent(const cnc_segment_t *s, int at_end, cnc_vec3_t *out)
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

static void seg_curvature(const cnc_segment_t *s, int at_end, cnc_vec3_t *out)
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

/* --- Phases 2 and 3: junctions involving an ARC ----------------------------
 *
 * This test attacks the geometry of the general solver WHERE IT IS MOST

 * FRAGILE: on a TANGENT junction. The difference with a corner is not
 * degree but of nature — there is no angle to cut, only the curvature is
 * discontinuous. We therefore check the properties which make up the value of the blend:
 *
 *   1. κ⃗ is continuous at the three internal junctions (|Δκ⃗| = 0), while it
 *      was worth 2/r before. It is this, and not the tangent, which unleashes the velocity.
 *   2. the curvature starts EXACTLY from that of the upstream arc and arrives
 *      EXACTLY on that of the downstream arc — a blend which would start from κ = 0
 *      (as phase 1 does) would recreate the rung it claims to delete;
 *   3. neighboring arcs remain on THEIR circles after trimming.
 */
static void test_clothoid_joint_inflection(void)
{
    printf("test_clothoid_joint_inflection:\n");

    planner_config_t cfg;
    std_cfg(&cfg);
    cfg.v_max = 200.0;
    cfg.a_max = 2000.0;
    cfg.j_max = 3000.0;

    /* Two semi-circles r = 25 in S, tangent in (50, 0): G2 then G3.
     * Respective centers (25, 0) and (75, 0), so κ⃗ reverses at the junction. */
    gcode_block_t blocks[8];
    int n = 0;
    blocks[n++] = blk_mode(GCODE_G17);
    blocks[n++] = blk_mode(GCODE_G90);
    gcode_block_t g64 = blk_mode(GCODE_G64);
    set_p(&g64, 0.5);
    blocks[n++] = g64;

    gcode_block_t a1 = blk_move(GCODE_G2);
    set_x(&a1, 50.0);
    set_y(&a1, 0.0);
    set_i(&a1, 25.0);
    set_j(&a1, 0.0);
    set_f(&a1, 100.0);
    blocks[n++] = a1;

    gcode_block_t a2 = blk_move(GCODE_G3);
    set_x(&a2, 100.0);
    set_y(&a2, 0.0);
    set_i(&a2, 25.0);
    set_j(&a2, 0.0);
    blocks[n++] = a2;

    static cnc_segment_t segs[16];
    int ns = planner_plan(blocks, (size_t)n, &cfg, segs, 16);

    CHECK(ns == 4, "inflection G2↔G3: blend inserted (4 segments)");
    if (ns != 4)
        return;

    CHECK(segs[0].is_arc && !segs[0].is_clothoid, "segment 0: arc G2 trimmed");
    CHECK(segs[1].is_clothoid && segs[2].is_clothoid,
          "segments 1 and 2: the pair of spirals");
    CHECK(segs[3].is_arc && !segs[3].is_clothoid, "segment 3: arc G3 trimmed");

    /* (2) The curvature of the blend MATCHES that of the arcs at its two ends. */
    double k_arc = 1.0 / 25.0;
    double k_start = cnc_clothoid_curvature(&segs[1].clothoid, 0.0);
    double k_end   = cnc_clothoid_curvature(&segs[2].clothoid,
                                            segs[2].clothoid.length);

    CHECK_NEAR(fabs(k_start), k_arc, 1e-9,
               "κ(0) of the blend = 1/r of the upstream arc");
    CHECK_NEAR(fabs(k_end), k_arc, 1e-9,
               "κ(L) of the blend = 1/r of the downstream arc");
    CHECK(k_start * k_end < 0.0,
          "the two curvatures are OPPOSITE SIGNS (this is an inflection)");

    /* (1) Continuity of κ⃗ and the tangent at the three internal junctions. */
    quiet_fail = 0;
    int i;
    for (i = 0; i + 1 < ns; i++) {
        cnc_vec3_t t_out, t_in, k_out, k_in, d;

        seg_tangent(&segs[i], 1, &t_out);
        seg_tangent(&segs[i + 1], 0, &t_in);
        cnc_vec_sub(&t_in, &t_out, &d);
        QCHECK(cnc_vec_norm(&d) < 1e-9);

        seg_curvature(&segs[i], 1, &k_out);
        seg_curvature(&segs[i + 1], 0, &k_in);
        cnc_vec_sub(&k_in, &k_out, &d);
        QCHECK(cnc_vec_norm(&d) < 1e-9);
    }
    CHECK(quiet_fail == 0,
          "|Δt⃗| = 0 AND |Δκ⃗| = 0 at 3 junctions (the 2/r step has disappeared)");

    /* (3) The trimmed arcs remained on their circles. */
    CHECK_NEAR(hypot(segs[0].p1.x - segs[0].arc_center.x,
                     segs[0].p1.y - segs[0].arc_center.y), 25.0, 1e-9,
               "trimmed upstream arc: end always on the circle");
    CHECK_NEAR(hypot(segs[3].p0.x - segs[3].arc_center.x,
                     segs[3].p0.y - segs[3].arc_center.y), 25.0, 1e-9,
               "trimmed downstream arc: origin always on the circle");

    /* Chain continues and scheduled arrival intact */
    double max_gap = 0.0;
    for (i = 1; i < ns; i++) {
        double d = cnc_point_distance(&segs[i - 1].p1, &segs[i].p0);
        if (d > max_gap) max_gap = d;
    }
    CHECK(max_gap < 1e-9, "p1[i] == p0[i+1] on the entire chain");
    CHECK_NEAR(segs[ns - 1].p1.x, 100.0, 1e-9, "arrival X = 100 unchanged");
    CHECK_NEAR(segs[ns - 1].p1.y, 0.0, 1e-9, "arrival Y = 0 unchanged");
}


static void test_clothoid_corner_short_segments(void)
{
    printf("test_clothoid_corner_short_segments:\n");

    planner_config_t cfg;
    std_cfg(&cfg);

    /* HUGE tolerance regarding the length of the segments: the blend must be
     * clipped by the available room, and above all never return a length
     * negative. */
    cnc_segment_t sb[16];
    int n = build_corner(sb, 16, &cfg, 1.0, 10.0, 20.0);

    CHECK(n == 2 || n == 4, "short segments + enormous tolerance: no crash");

    quiet_fail = 0;
    int i;
    for (i = 0; i < n; i++) {
        QCHECK(sb[i].length > 0.0);         /* no negative/zero length */
        QCHECK(sb[i].t_total > 0.0);
        QCHECK(sb[i].length <= 1.0 + 1e-9); /* nothing longer than a neighbor */
    }
    CHECK(quiet_fail == 0, "all lengths remain > 0 and bounded");

    if (n == 4) {
        /* Trim is capped at half the shortest length */
        CHECK(sb[0].length >= 0.5 - 1e-9,
              "clipped trim: at least half of the right remains");
    }

    /* Position invariant, even in this degenerate case */
    quiet_fail = 0;
    for (i = 0; i + 1 < n; i++) {
        QNEAR(sb[i].p1.x, sb[i + 1].p0.x, 1e-12);
        QNEAR(sb[i].p1.y, sb[i + 1].p0.y, 1e-12);
    }
    CHECK(quiet_fail == 0, "p1[i] == p0[i+1] even on short segments");
}

static void test_clothoid_chain(void)
{
    printf("test_clothoid_chain:\n");

    planner_config_t cfg;
    std_cfg(&cfg);

    /* Zigzag of 6 consecutive corners: checks that sequential trimming does not
     * never consumes more than what is left (each corner only takes
     * half the CURRENT length of its neighbors). */
    gcode_block_t blocks[16];
    int n = 0;
    blocks[n++] = blk_mode(GCODE_G17);
    blocks[n++] = blk_mode(GCODE_G90);
    gcode_block_t g64 = blk_mode(GCODE_G64);
    set_p(&g64, 0.1);
    blocks[n++] = g64;

    int k;
    for (k = 1; k <= 7; k++) {
        gcode_block_t m = blk_move(GCODE_G1);
        set_x(&m, 10.0 * k);
        set_y(&m, (k % 2) ? 10.0 : 0.0);
        if (k == 1)
            set_f(&m, 20.0);
        blocks[n++] = m;
    }

    cnc_segment_t segs[64];
    int ns = planner_plan(blocks, (size_t)n, &cfg, segs, 64);

    /* The number of blends is NOT guaranteed: the profitability criterion may
     * legitimately refuse them all (short ropes + sharp angle). What should
     * to be guaranteed is that the chain remains healthy in both cases. */
    CHECK(ns >= 7, "zigzag: planned chain without loss of segment");

    int n_cl = 0;
    int i;
    for (i = 0; i < ns; i++)
        if (segs[i].is_clothoid)
            n_cl++;

    CHECK(n_cl % 2 == 0, "spirals always come in pairs");
    CHECK(ns == 7 + n_cl, "each inserted pair exactly adds 2 segments");
    printf("%d corners blended on 6 (profitability criterion)\n", n_cl / 2);

    /* No degenerate length after cascade trimming */
    quiet_fail = 0;
    for (i = 0; i < ns; i++) {
        QCHECK(segs[i].length > 0.0);
        QCHECK(segs[i].t_total > 0.0);
        QCHECK(segs[i].v_limit > 0.0);
    }
    CHECK(quiet_fail == 0, "no degenerate segments after 6 cascade trimming");

    /* Position continuity throughout the chain */
    quiet_fail = 0;
    for (i = 0; i + 1 < ns; i++) {
        QNEAR(segs[i].p1.x, segs[i + 1].p0.x, 1e-12);
        QNEAR(segs[i].p1.y, segs[i + 1].p0.y, 1e-12);
    }
    CHECK(quiet_fail == 0, "p1[i] == p0[i+1] on the entire chain of 6 corners");

    /* Continuity of junction velocities (look-ahead invariant) */
    quiet_fail = 0;
    for (i = 0; i + 1 < ns; i++)
        QNEAR(segs[i].v_end, segs[i + 1].v_start, 1e-12);
    CHECK(quiet_fail == 0, "v_end[i] == v_start[i+1] on the entire chain");
}

static void test_clothoid_tolerance_tradeoff(void)
{
    printf("test_clothoid_tolerance_tradeoff:\n");

    planner_config_t cfg;
    std_cfg(&cfg);

    /* The fundamental compromise: a wider tolerance gives a smoother blend
     * long, therefore a smaller σ, therefore a higher passage velocity.
     * This is what justifies exposing P to the user. */
    double prev_v = 0.0, prev_sigma = 1e30;
    static const double TOL[] = { 0.3, 0.6, 1.2 };
    int t;

    quiet_fail = 0;
    for (t = 0; t < 3; t++) {
        cnc_segment_t sb[16];
        int n = build_corner(sb, 16, &cfg, 100.0, TOL[t], 20.0);
        QCHECK(n == 4);
        if (n != 4)
            continue;

        double sigma = fabs(sb[1].clothoid.sigma);
        double v = sb[1].v_limit;

        printf("P = %.2f mm: L = %.3f mm, σ = %.4g, v = %.2f mm/s\n",
               TOL[t], sb[1].length, sigma, v);

        QCHECK(sigma < prev_sigma);      /* σ decreases when P increases */
        QCHECK(v >= prev_v - 1e-9);      /* v grows (or caps at feedrate) */

        prev_sigma = sigma;
        prev_v = v;
    }
    CHECK(quiet_fail == 0,
          "Increasing P ⇒ decreasing σ and increasing passage velocity");
}

static void test_clothoid_corner_3d(void)
{
    printf("test_clothoid_corner_3d:\n");

    planner_config_t cfg;
    std_cfg(&cfg);

    /* Corner outside the machine planes: the geometry of the blend does not depend on
     * G17/G18/G19, it uses the plane defined by the two tangents. */
    gcode_block_t blocks[8];
    int n = 0;
    blocks[n++] = blk_mode(GCODE_G90);
    gcode_block_t g64 = blk_mode(GCODE_G64);
    set_p(&g64, 0.6);
    blocks[n++] = g64;

    gcode_block_t m1 = blk_move(GCODE_G1);
    set_x(&m1, 30.0);
    set_y(&m1, 30.0);
    set_z(&m1, 0.0);
    set_f(&m1, 20.0);
    blocks[n++] = m1;

    gcode_block_t m2 = blk_move(GCODE_G1);
    set_x(&m2, 30.0);
    set_y(&m2, 60.0);
    set_z(&m2, 30.0);
    blocks[n++] = m2;

    cnc_segment_t sb[16];
    int ns = planner_plan(blocks, (size_t)n, &cfg, sb, 16);
    CHECK(ns == 4, "oblique 3D corner: blend inserted");
    if (ns != 4)
        return;

    /* The blend frame is orthonormal, and the blend remains in the plane
     * of the corner (no out-of-plane component). */
    CHECK_NEAR(cnc_vec_norm(&sb[1].clothoid.e1), 1.0, 1e-14,
               "3D corner: |e₁| =1");
    CHECK_NEAR(cnc_vec_norm(&sb[1].clothoid.e2), 1.0, 1e-14,
               "3D corner: |e₂| =1");
    CHECK_NEAR(cnc_vec_dot(&sb[1].clothoid.e1, &sb[1].clothoid.e2), 0.0, 1e-14,
               "3D corner: e₁ ⟂ e₂");

    quiet_fail = 0;
    int i;
    for (i = 0; i + 1 < ns; i++) {
        QNEAR(sb[i].p1.x, sb[i + 1].p0.x, 1e-12);
        QNEAR(sb[i].p1.y, sb[i + 1].p0.y, 1e-12);
        QNEAR(sb[i].p1.z, sb[i + 1].p0.z, 1e-12);
    }
    CHECK(quiet_fail == 0, "3D corner: p1[i] == p0[i+1] on the 3 axes");

    CHECK_NEAR(sb[ns - 1].p1.z, 30.0, 1e-12, "3D corner: exact Z arrival");
}

int main(void)
{
    printf("=== Test Planner ===\n\n");



    test_g1_linear();
    test_profile_exactness();
    test_g0_rapid();
    test_g91_relative();
    test_g4_dwell();
    test_g2_arc_ijk();
    test_g3_arc_r();
    test_arc_planes();
    test_helix_length();
    test_g64_blending();
    test_g64_sharp_corner();
    test_g64_reversal();
    test_g61_exact_stop();
    test_geometric_continuity();
    test_arc_lateral_limit();
    test_arc_accel_budget();
    test_curvature_jump_inflection();
    test_curvature_jump_same_center();
    test_curvature_jump_line_to_arc();
    test_curvature_jump_large_radius();
    test_a_jump_default_ratio();
    test_g64_tolerance_stored();
    test_arc_invalid_center();
    test_coupled_limits();
    test_coupled_limits_line_untouched();
    test_limits_idempotent();

    /* Clothoid blending (G64 P) */
    test_clothoid_corner_inserted();
    test_clothoid_corner_continuity();
    test_clothoid_corner_deviation();
    test_clothoid_corner_faster();
    test_clothoid_profile_replayable();
    test_clothoid_corner_refused();
    test_clothoid_corner_short_segments();
    test_clothoid_chain();
    test_clothoid_tolerance_tradeoff();
    test_clothoid_corner_3d();

    /* Phases 2 and 3: junctions involving an arc */
    test_clothoid_joint_inflection();


    printf("\n%s (%d FAILED)\n",

           failures == 0 ? "SUCCESS" : "FAILURE", failures);
    return failures == 0 ? 0 : 1;
}
