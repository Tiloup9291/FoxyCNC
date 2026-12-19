/* =============================================================================
 * test_parser.c — Parser module tests
 * ============================================================================= */
#include "gcode_parser.h"

#include <stdio.h>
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

static void test_g1_linear(void)
{
    printf("test_g1_linear:\n");
    gcode_block_t b;
    int ret = gcode_parse_line("G1 X10 Y20 Z5 F100 E2000", &b);
    CHECK(ret == 0, "parse G1");
    CHECK(b.cmd == GCODE_G1, "cmd = G1");
    CHECK(b.args.has_x && b.args.x == 10.0, "X = 10");
    CHECK(b.args.has_y && b.args.y == 20.0, "Y = 20");
    CHECK(b.args.has_z && b.args.z == 5.0, "Z = 5");
    CHECK(b.args.has_f && b.args.f == 100.0, "F = 100");
    CHECK(b.args.has_e && b.args.e == 2000.0, "E = 2000");
}

static void test_g0_rapid(void)
{
    printf("test_g0_rapid:\n");
    gcode_block_t b;
    int ret = gcode_parse_line("G0 X50", &b);
    CHECK(ret == 0, "parse G0");
    CHECK(b.cmd == GCODE_G0, "cmd = G0");
    CHECK(b.args.has_x && b.args.x == 50.0, "X = 50");
    CHECK(!b.args.has_y, "no Y");
}

static void test_g2_g3_arcs(void)
{
    printf("test_g2_g3_arcs:\n");
    gcode_block_t b;
    int ret = gcode_parse_line("G2 X10 Y0 I5 J0", &b);
    CHECK(ret == 0, "parse G2 IJK");
    CHECK(b.cmd == GCODE_G2, "cmd = G2");
    CHECK(b.args.has_i && b.args.i == 5.0, "I = 5");
    CHECK(b.args.has_j && b.args.j == 0.0, "J = 0");

    ret = gcode_parse_line("G3 X0 Y10 R5", &b);
    CHECK(ret == 0, "parse G3 R");
    CHECK(b.cmd == GCODE_G3, "cmd = G3");
    CHECK(b.args.has_r && b.args.r == 5.0, "R = 5");
}

static void test_g4_dwell(void)
{
    printf("test_g4_dwell:\n");
    gcode_block_t b;
    int ret = gcode_parse_line("G4 P0.5", &b);
    CHECK(ret == 0, "parse G4");
    CHECK(b.cmd == GCODE_G4, "cmd = G4");
    CHECK(b.args.has_p && b.args.p == 0.5, "P = 0.5");
}

static void test_modes(void)
{
    printf("test_modes:\n");
    gcode_block_t b;
    int ret = gcode_parse_line("G90", &b);
    CHECK(ret == 0, "parse G90");
    CHECK(b.mode == GCODE_G90, "mode = G90");

    ret = gcode_parse_line("G91", &b);
    CHECK(ret == 0, "parse G91");
    CHECK(b.mode == GCODE_G91, "mode = G91");

    /* Work planes */
    ret = gcode_parse_line("G17", &b);
    CHECK(ret == 0, "parse G17");
    CHECK(b.mode == GCODE_G17, "mode = G17 (XY plane)");

    ret = gcode_parse_line("G18", &b);
    CHECK(ret == 0, "parse G18");
    CHECK(b.mode == GCODE_G18, "mode = G18 (ZX plane)");

    ret = gcode_parse_line("G19", &b);
    CHECK(ret == 0, "parse G19");
    CHECK(b.mode == GCODE_G19, "mode = G19 (YZ plane)");

    ret = gcode_parse_line("G41", &b);
    CHECK(ret == 0, "parse G41");
    CHECK(b.mode == GCODE_G41, "mode = G41");

    ret = gcode_parse_line("G42", &b);
    CHECK(ret == 0, "parse G42");
    CHECK(b.mode == GCODE_G42, "mode = G42");

    ret = gcode_parse_line("G40", &b);
    CHECK(ret == 0, "parse G40");
    CHECK(b.mode == GCODE_G40, "mode = G40");

    ret = gcode_parse_line("G61", &b);
    CHECK(ret == 0, "parse G61");
    CHECK(b.mode == GCODE_G61, "mode = G61");

    ret = gcode_parse_line("G64", &b);
    CHECK(ret == 0, "parse G64");
    CHECK(b.mode == GCODE_G64, "mode = G64");
}

static void test_errors(void)
{
    printf("test_errors:\n");
    gcode_block_t b;
    int ret = gcode_parse_line("G99", &b);
    CHECK(ret < 0, "G99 = error");

    ret = gcode_parse_line("G1 X", &b);
    CHECK(ret < 0, "G1 X without value = error");

    ret = gcode_parse_line("", &b);
    CHECK(ret == 1, "empty line = ignored");

    ret = gcode_parse_line("; comment", &b);
    CHECK(ret == 1, "comment = ignored");

    ret = gcode_parse_line("(comment)", &b);
    CHECK(ret == 1, "parenthesis = ignored");
}

static void test_comment_inline(void)
{
    printf("test_comment_inline:\n");
    gcode_block_t b;
    int ret = gcode_parse_line("G1 X10; move", &b);
    CHECK(ret == 0, "parse with comment");
    CHECK(b.cmd == GCODE_G1, "cmd = G1");
    CHECK(b.args.has_x && b.args.x == 10.0, "X = 10");
}

int main(void)
{
    printf("=== Parser Tests ===\n\n");

    test_g1_linear();
    test_g0_rapid();
    test_g2_g3_arcs();
    test_g4_dwell();
    test_modes();
    test_errors();
    test_comment_inline();

    printf("\n%s (%d FAILED)\n",
           failures == 0 ? "SUCCESS" : "FAILURE", failures);
    return failures == 0 ? 0 : 1;
}