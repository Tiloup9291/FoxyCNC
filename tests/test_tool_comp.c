/* =============================================================================
 * test_tool_comp.c — Tool Radius Compensation Tests (G41/G42)
 * The compensation applies in the active work plane: each case is
 * so checked in G17 (XY), G18 (ZX) and G19 (YZ).
 * ============================================================================= */
#include "tool_comp.h"
#include "cnc_math.h"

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
            printf("FAILED: %s (%.6f != %.6f)\n", msg, (double)(a), (double)(b)); \
            failures++; \
        } else { \
            printf("OK: %s\n", msg); \
        } \
    } while (0)

static void test_offset_line_g41(void)
{
    printf("test_offset_line_g41:\n");
    /* Horizontal segment from (0,0) to (10,0) in the XY plane */
    cnc_point_t p0 = {0.0, 0.0, 0.0};
    cnc_point_t p1 = {10.0, 0.0, 0.0};
    cnc_point_t out;

    /* G41 (left): offset to +Y */
    tool_comp_offset_line(&p0, &p1, 3.0, COMP_LEFT, CNC_PLANE_XY, &out);
    CHECK_NEAR(out.x, 0.0, 1e-9, "G41 p0.x = 0");
    CHECK_NEAR(out.y, 3.0, 1e-9, "G41 p0.y = +3 (left)");
    CHECK_NEAR(out.z, 0.0, 1e-9, "G41 p0.z unchanged");
}

static void test_offset_line_g42(void)
{
    printf("test_offset_line_g42:\n");
    cnc_point_t p0 = {0.0, 0.0, 0.0};
    cnc_point_t p1 = {10.0, 0.0, 0.0};
    cnc_point_t out;

    /* G42 (right): offset to -Y */
    tool_comp_offset_line(&p0, &p1, 3.0, COMP_RIGHT, CNC_PLANE_XY, &out);
    CHECK_NEAR(out.x, 0.0, 1e-9, "G42 p0.x = 0");
    CHECK_NEAR(out.y, -3.0, 1e-9, "G42 p0.y = -3 (right)");
}

static void test_offset_line_vertical(void)
{
    printf("test_offset_line_vertical:\n");
    cnc_point_t p0 = {0.0, 0.0, 0.0};
    cnc_point_t p1 = {0.0, 10.0, 0.0};
    cnc_point_t out;

    /* Segment to +Y, G41 (left): offset to -X */
    tool_comp_offset_line(&p0, &p1, 2.0, COMP_LEFT, CNC_PLANE_XY, &out);
    CHECK_NEAR(out.x, -2.0, 1e-9, "G41 vertical p0.x = -2");
    CHECK_NEAR(out.y, 0.0, 1e-9, "G41 vertical p0.y = 0");
}

/* The offset must be perpendicular to the segment, standard `radius`,
 * and contained in the active plane — in all three planes. */
static void test_offset_all_planes(void)
{
    printf("test_offset_all_planes:\n");

    cnc_plane_t planes[3] = { CNC_PLANE_XY, CNC_PLANE_ZX, CNC_PLANE_YZ };
    const char *names[3] = { "XY (G17)", "ZX (G18)", "YZ (G19)" };
    int p;

    for (p = 0; p < 3; p++) {
        int au, av, an;
        cnc_plane_axes(planes[p], &au, &av, &an);

        /* Oblique segment in the plane, with a non-zero normal component
         * to check that it does not influence the offset. */
        cnc_point_t p0, p1;
        memset(&p0, 0, sizeof(p0));
        memset(&p1, 0, sizeof(p1));
        cnc_point_set(&p1, au, 30.0);
        cnc_point_set(&p1, av, 40.0);   /* length 50 in plane */
        cnc_point_set(&p1, an, 7.0);    /* out of plane */

        cnc_point_t out;
        tool_comp_offset_line(&p0, &p1, 5.0, COMP_LEFT, planes[p], &out);

        /* Offset vector */
        cnc_vec3_t off;
        cnc_point_sub(&out, &p0, &off);

        char msg[128];
        snprintf(msg, sizeof(msg), "%s: offset standard = radius", names[p]);
        CHECK_NEAR(cnc_vec_norm(&off), 5.0, 1e-9, msg);

        snprintf(msg, sizeof(msg), "%s: in-plane offset (zero normal)", names[p]);
        CHECK_NEAR(cnc_vec_get(&off, an), 0.0, 1e-12, msg);

        /* Perpendicularity to the direction of the PROJECTED segment in the plane */
        double du = cnc_point_get(&p1, au) - cnc_point_get(&p0, au);
        double dv = cnc_point_get(&p1, av) - cnc_point_get(&p0, av);
        double dot = du * cnc_vec_get(&off, au) + dv * cnc_vec_get(&off, av);
        snprintf(msg, sizeof(msg), "%s: perpendicular offset", names[p]);
        CHECK_NEAR(dot, 0.0, 1e-9, msg);

        /* Left normal: (u,v) → (-v,u), therefore the vector product
         * (segment × offset) must be positive according to the normal. */
        double cross = du * cnc_vec_get(&off, av) - dv * cnc_vec_get(&off, au);
        snprintf(msg, sizeof(msg), "%s: G41 shifts well to the left", names[p]);
        CHECK(cross > 0.0, msg);

        /* G42 must shift to the opposite side */
        cnc_point_t out_r;
        tool_comp_offset_line(&p0, &p1, 5.0, COMP_RIGHT, planes[p], &out_r);
        cnc_vec3_t off_r;
        cnc_point_sub(&out_r, &p0, &off_r);
        snprintf(msg, sizeof(msg), "%s: G42 opposed to G41", names[p]);
        CHECK_NEAR(cnc_vec_dot(&off, &off_r), -25.0, 1e-9, msg);
    }
}

/* A move purely normal to the plane has no defined normal */
static void test_offset_normal_only(void)
{
    printf("test_offset_normal_only:\n");

    cnc_point_t p0 = {0.0, 0.0, 0.0};
    cnc_point_t p1 = {0.0, 0.0, 10.0};   /* purely Z, therefore normal to XY */
    cnc_vec3_t n;

    CHECK(tool_comp_normal(&p0, &p1, CNC_PLANE_XY, &n) == 0,
          "move normal to the plane: no normal");

    cnc_point_t out;
    tool_comp_offset_line(&p0, &p1, 3.0, COMP_LEFT, CNC_PLANE_XY, &out);
    CHECK_NEAR(cnc_point_distance(&out, &p0), 0.0, 1e-12,
               "no offset applied");

    /* The same move is in the ZX plane: the normal exists */
    CHECK(tool_comp_normal(&p0, &p1, CNC_PLANE_ZX, &n) == 1,
          "the same move has a normal in the ZX plane");
}

static void test_intersect(void)
{
    printf("test_intersect:\n");
    /* Two perpendicular segments: (0,0)→(10,0) then (10,0)→(10,10) */
    cnc_point_t a0 = {0.0, 0.0, 0.0};
    cnc_point_t a1 = {10.0, 0.0, 0.0};
    cnc_point_t b0 = {10.0, 0.0, 0.0};
    cnc_point_t b1 = {10.0, 10.0, 0.0};
    cnc_point_t out;

    int ret = tool_comp_intersect(&a0, &a1, &b0, &b1, 3.0, COMP_LEFT,
                                  CNC_PLANE_XY, &out);
    CHECK(ret == 1, "intersection found");
    if (ret) {
        /* Segment A offset: y=3; segment B offset: x=7 → (7, 3) */
        CHECK_NEAR(out.x, 7.0, 1e-6, "intersection x = 7");
        CHECK_NEAR(out.y, 3.0, 1e-6, "y-intersection = 3");
    }
}

static void test_intersect_parallel(void)
{
    printf("test_intersect_parallel:\n");
    cnc_point_t a0 = {0.0, 0.0, 0.0};
    cnc_point_t a1 = {10.0, 0.0, 0.0};
    cnc_point_t b0 = {0.0, 5.0, 0.0};
    cnc_point_t b1 = {10.0, 5.0, 0.0};
    cnc_point_t out;

    int ret = tool_comp_intersect(&a0, &a1, &b0, &b1, 3.0, COMP_LEFT,
                                  CNC_PLANE_XY, &out);
    CHECK(ret == 0, "no intersection (parallels)");
}

/* Compensated radius of an arc depending on the side of the tool and the direction of the arc */
static void test_arc_radius(void)
{
    printf("test_arc_radius:\n");
    double r;

    /* G41 (left) + G2 (clockwise): tool inside → reduced radius */
    CHECK(tool_comp_arc_radius(10.0, 3.0, COMP_LEFT, 1, &r) == 1, "Valid G41+G2");
    CHECK_NEAR(r, 7.0, 1e-12, "G41 + G2: radius 10 - 3 = 7");

    /* G41 + G3 (counterclockwise): radius increased */
    CHECK(tool_comp_arc_radius(10.0, 3.0, COMP_LEFT, -1, &r) == 1, "Valid G41+G3");
    CHECK_NEAR(r, 13.0, 1e-12, "G41 + G3: radius 10 + 3 = 13");

    /* G42 reverses both cases */
    CHECK(tool_comp_arc_radius(10.0, 3.0, COMP_RIGHT, 1, &r) == 1, "Valid G42+G2");
    CHECK_NEAR(r, 13.0, 1e-12, "G42 + G2: radius 10 + 3 = 13");

    CHECK(tool_comp_arc_radius(10.0, 3.0, COMP_RIGHT, -1, &r) == 1, "Valid G42+G3");
    CHECK_NEAR(r, 7.0, 1e-12, "G42 + G3: radius 10 - 3 = 7");

    /* Tool wider than the bow: impossible */
    CHECK(tool_comp_arc_radius(2.0, 5.0, COMP_LEFT, 1, &r) == 0,
          "tool wider than the bow: rejected");
}

int main(void)
{
    printf("=== Compensation Tests G41/G42 ===\n\n");

    test_offset_line_g41();
    test_offset_line_g42();
    test_offset_line_vertical();
    test_offset_all_planes();
    test_offset_normal_only();
    test_intersect();
    test_intersect_parallel();
    test_arc_radius();

    printf("\n%s (%d chess)\n",
           failures == 0 ? "SUCCESS" : "FAILURE", failures);
    return failures == 0 ? 0 : 1;
}
