/* =============================================================================
 * demo.c — Complete demo: G-code → parser → planner → interpolator → output
 * Simulates an RT thread at 1 ms which reads samples via the triple buffer.
 *
 * Route:
 *   1. Z descends from 5 mm
 *   2. X move from 100 mm
 *   3. Arc clockwise 1/4 circle, radius 25 mm (XY)
 *   4. Arc counterclockwise 1/4 circle, radius 25 mm (XY)
 *   5. Arc counterclockwise semicircle, radius 25 mm (XY)
 *   6. Arc clockwise semicircle, radius 25 mm (XY)
 *   7. Z rises from 5 mm
 *   8. XY returns to position 0
 *
 * In addition to exporting the curves, the demo checks the REGULARITY of the signal:
 * maximum deviations per tick of position, velocity and acceleration, compared to
 * theoretical limits (v·dt, a·dt, j·dt). It is the control which highlights
 * position jumps or non-smooth velocities.
 *
 * A second part compares, on a contour with sharp corners, the three modes of
 * path — G61 (exact stop), G64 (corner crossed at limited velocity) and
 * G64 P (corner BLENDED by a pair of spirals) — on all three sizes
 * which decide the result: cycle time, deviation from the programmed path
 * and acceleration jumps at junctions.
 * ============================================================================= */
#include "gcode_parser.h"
#include "planner.h"
#include "interpolator.h"
#include "cnc_math.h"
#include "cnc_config.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* Demo G-code file */
static const char *DEMO_GCODE =
    "G90\n"
    "G17\n"
    "G61\n"
    "G1 Z-5 F400 E800\n"
    "G1 X100 F400\n"
    "G2 X75 Y-25 Z-7 I-25 J0 F400\n"
    "G3 X50 Y-50 Z-5 I0 J-25 F400\n"
    "G3 X100 Y-50 Z-7 I25 J0 F400\n"
    "G2 X150 Y-50 Z-5 I25 J0 F400\n"
    "G1 Z0 F400\n"
    "G0 X0 Y0\n";


/* Monitoring of maximum deviations between two consecutive samples.
 *
 * The “continuous jerk” / “junction step” discrimination is done on the
 * SEGMENT_ID, and not on the amplitude of the step. An amplitude criterion is
 * wrong in both directions: it lets the small rungs pass (junction to
 * low velocity, wrongly counted as jerk) and it would mask a real peak of
 * high amplitude jerk. The change of segment is unambiguous.
 */
typedef struct {
    double max_dp;      /* mm per tick */
    double max_dv;      /* mm/s per tick, IN a segment */
    double max_da;      /* mm/s² per tick, IN a segment */
    double max_v;       /* max velocity standard */
    double max_a;       /* max acceleration standard */
    double max_j;       /* max ANALYTICAL jerk norm (|j⃗| exact) */
    double max_j_fd;    /* jerk measured by finite difference, in a segment */
    double jump_dv;     /* jump of the velocity vector at a junction */
    double jump_da;     /* jump of the acceleration vector at a junction */
    long   at_dp;
    long   at_dv;
    long   at_da;
    long   at_j;
    long   at_jump_dv;
    long   at_jump_da;
} continuity_t;

static void continuity_update(continuity_t *c, const cnc_sample_t *prev,
                              const cnc_sample_t *cur, long tick, double dt)
{
    double dpx = cur->pos.x - prev->pos.x;
    double dpy = cur->pos.y - prev->pos.y;
    double dpz = cur->pos.z - prev->pos.z;
    double dp = sqrt(dpx * dpx + dpy * dpy + dpz * dpz);

    double dvx = cur->vel.x - prev->vel.x;
    double dvy = cur->vel.y - prev->vel.y;
    double dvz = cur->vel.z - prev->vel.z;
    double dv = sqrt(dvx * dvx + dvy * dvy + dvz * dvz);

    double dax = cur->acc.x - prev->acc.x;
    double day = cur->acc.y - prev->acc.y;
    double daz = cur->acc.z - prev->acc.z;
    double da = sqrt(dax * dax + day * day + daz * daz);

    /* The position must be continuous EVERYWHERE — including junctions */
    if (dp > c->max_dp) { c->max_dp = dp; c->at_dp = tick; }

    int junction = (cur->segment_id != prev->segment_id);

    if (junction) {
        if (dv > c->jump_dv) { c->jump_dv = dv; c->at_jump_dv = tick; }
        if (da > c->jump_da) { c->jump_da = da; c->at_jump_da = tick; }
    } else {
        if (dv > c->max_dv) { c->max_dv = dv; c->at_dv = tick; }
        if (da > c->max_da) { c->max_da = da; c->at_da = tick; }

        double jn = da / dt;
        if (jn > c->max_j_fd) c->max_j_fd = jn;
    }

    double vn = sqrt(cur->vel.x * cur->vel.x + cur->vel.y * cur->vel.y
                   + cur->vel.z * cur->vel.z);
    double an = sqrt(cur->acc.x * cur->acc.x + cur->acc.y * cur->acc.y
                   + cur->acc.z * cur->acc.z);
    if (vn > c->max_v) c->max_v = vn;
    if (an > c->max_a) c->max_a = an;

    /* ANALYTICAL Jerk: the interpolator calculates it exactly
     *     j⃗ = P'·j + 3·P''·a·v + P'''·v³
     * It is this norm that the coupled resolution (v, a, j) limits by j_max.
     * Measuring it directly avoids any finite difference artifact. */
    double jn = sqrt(cur->jrk.x * cur->jrk.x + cur->jrk.y * cur->jrk.y
                   + cur->jrk.z * cur->jrk.z);
    if (jn > c->max_j) { c->max_j = jn; c->at_j = tick; }
}

/* Segment type label. The three types are exclusive. */
static const char *segment_kind(const cnc_segment_t *s)
{
    if (s->is_dwell)    return "BREAK";
    if (s->is_arc)      return "BOW";
    if (s->is_clothoid) return "BLEND";
    return "LINE";
}


/* =============================================================================
 * Comparison of the three path modes on a contour with sharp corners
 *
 * The G-code below is a staircase: only straight lines, only corners at 90°.
 * This is the case where the three modes are most clearly distinguished:
 *
 *   G61 the machine stops at each corner;
 *   G64 it crosses it at blend_velocity/(2·sin(α/2)) — 3,5 mm/s at 90° —
 *            by absorbing a jump in velocity AND a jump in acceleration;
 *   G64 P the corner is REPLACED by a pair of spirals: the curvature
 *            rises then descends gradually, tangent and curvature remain
 *            continuous, and the speed of passage is only limited by the
 *            physics of the blend (including its own jerk term σ·v³).
 *
 * The counterpart is geometric and bounded: the path deviates by at most
 * P of the programmed path. The demo MEASURES it instead of asserting it.
 * ============================================================================= */

/* Staircase: 4 corners at 90° on steps of 20 mm.
 * `%s` receives the mode line (G61, G64 or G64 Pxx). */
static const char *CORNER_GCODE_FMT =
    "G90\n%s\n"
    "G1 X20 Y0 F20\n"
    "G1 X20 Y20\n"
    "G1 X40 Y20\n"
    "G1 X40 Y40\n"
    "G1 X60 Y40\n";

/* PROGRAMMED stair peaks — the benchmark for measured deviation */
static const cnc_point_t CORNER_PROG[6] = {
    { 0.0,  0.0,  0.0 }, { 20.0, 0.0,  0.0 }, { 20.0, 20.0, 0.0 },
    { 40.0, 20.0, 0.0 }, { 40.0, 40.0, 0.0 }, { 60.0, 40.0, 0.0 }
};

/* Parse a G-code program held in memory (one line per '\n') */
static int parse_program(const char *text, gcode_block_t *blocks, int max_blocks)
{
    char buf[CNC_MAX_LINE_LEN];
    const char *p = text;
    int n = 0;

    while (*p && n < max_blocks) {
        const char *nl = strchr(p, '\n');
        size_t len = nl ? (size_t)(nl - p) : strlen(p);
        if (len >= sizeof(buf))
            len = sizeof(buf) - 1;
        memcpy(buf, p, len);
        buf[len] = '\0';

        if (gcode_parse_line(buf, &blocks[n]) == 0)
            n++;

        p = nl ? nl + 1 : p + len;
    }
    return n;
}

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

/* Result of a variant */
typedef struct {
    int    n_segments;
    int    n_clothoid;
    double t_cycle;     /* s */
    double v_corner;    /* smallest internal junction velocity (mm/s) */
    double max_dev;     /* max deviation from the programmed polyline (mm) */
    double jump_dv;     /* max velocity jump at junction (mm/s) */
    double jump_da;     /* max acceleration jump at junction (mm/s²) */
    double max_j;       /* |j⃗| analytical max (mm/s³) */
} variant_t;

/* Planes, samples and measures a variation; exports “x y” by tick if
 * `xy_file` is provided (to draw the two paths on top of each other). */
static int run_variant(const char *mode_line, const planner_config_t *cfg,
                       double dt, const char *xy_file, variant_t *out)
{
    char program[512];
    snprintf(program, sizeof(program), CORNER_GCODE_FMT, mode_line);

    gcode_block_t blocks[32];
    int n_blocks = parse_program(program, blocks, 32);

    static cnc_segment_t segs[64];
    int n = planner_plan(blocks, (size_t)n_blocks, cfg, segs, 64);
    if (n <= 0)
        return -1;

    memset(out, 0, sizeof(*out));
    out->n_segments = n;
    out->v_corner = -1.0;

    int i;
    for (i = 0; i < n; i++) {
        out->t_cycle += segs[i].t_total;
        if (segs[i].is_clothoid)
            out->n_clothoid++;
        if (i + 1 < n && (out->v_corner < 0.0 || segs[i].v_end < out->v_corner))
            out->v_corner = segs[i].v_end;
    }

    FILE *fp = xy_file ? fopen(xy_file, "w") : NULL;

    cnc_interpolator_t itp;
    interpolator_init(&itp, segs, (size_t)n, dt);

    cnc_sample_t prev;
    memset(&prev, 0, sizeof(prev));
    int have_prev = 0, running = 1;
    long tick = 0;

    while (tick < 200000) {
        running = interpolator_tick(&itp);

        cnc_sample_t s;
        if (cnc_tb_read(&itp.output, &s)) {
            if (fp)
                fprintf(fp, "%.6f %.6f\n", s.pos.x, s.pos.y);

            double jn = cnc_vec_norm(&s.jrk);
            if (jn > out->max_j)
                out->max_j = jn;

            /* Deviation from the PROGRAMMED path: minimum on the edges of the
             * polyline, maximum on samples. This is exactly the
             * tolerance criterion of G64 P. */
            double dev = -1.0;
            int e;
            for (e = 0; e + 1 < 6; e++) {
                double d = dist_pt_seg(&s.pos, &CORNER_PROG[e],
                                       &CORNER_PROG[e + 1]);
                if (dev < 0.0 || d < dev)
                    dev = d;
            }
            if (dev > out->max_dev)
                out->max_dev = dev;

            if (have_prev && s.segment_id != prev.segment_id) {
                cnc_vec3_t dv, da;
                cnc_vec_sub(&s.vel, &prev.vel, &dv);
                cnc_vec_sub(&s.acc, &prev.acc, &da);
                double dvn = cnc_vec_norm(&dv);
                double dan = cnc_vec_norm(&da);
                if (dvn > out->jump_dv) out->jump_dv = dvn;
                if (dan > out->jump_da) out->jump_da = dan;
            }

            prev = s;
            have_prev = 1;
        }

        tick++;
        if (!running)
            break;
    }

    if (fp)
        fclose(fp);

    return 0;
}

static void corner_blending_demo(const planner_config_t *base, double dt)
{
    /* A “soft” jerk machine makes the phenomenon legible: it is the jerk,
     * and not the acceleration, which decides the velocity of passage of a blend. */
    planner_config_t cfg = *base;
    cfg.v_max = 100.0;
    cfg.a_max = 1000.0;
    cfg.j_max = 10000.0;
    cfg.blend_velocity = 5.0;

    printf("\n=== Blending of corners by clothoid (G64 P) ===\n");
    printf("Staircase from 4 corners to 90°, steps from 20 mm, F20 mm/s\n");
    printf("(v_max %.0f a_max %.0f j_max %.0f blend_velocity %.1f)\n\n",
           cfg.v_max, cfg.a_max, cfg.j_max, cfg.blend_velocity);

    struct { const char *label; const char *mode; const char *xy; } cases[] = {
        { "G61 (exact stop)", "G61",      NULL              },
        { "G64 (sharp corner)",    "G64",      "corner_exact.txt" },
        { "G64 P0.2 (blended)",    "G64 P0.2", NULL              },
        { "G64 P0.5 (blended)",    "G64 P0.5", "corner_blend.txt" },
        { "G64 P1.0 (blended)",    "G64 P1.0", NULL              },
    };
    const int NC = (int)(sizeof(cases) / sizeof(cases[0]));

    printf("%-26s %4s %4s %8s %8s %8s %8s %9s\n",
           "mode", "seg", "blend", "cycle(s)", "v_corner", "deviation", "|Δv|jct", "|Δa|jct");

    double t_ref = 0.0;
    int c;
    for (c = 0; c < NC; c++) {
        variant_t v;
        if (run_variant(cases[c].mode, &cfg, dt, cases[c].xy, &v) != 0) {
            printf("%-26s planning not possible\n", cases[c].label);
            continue;
        }
        if (c == 1)
            t_ref = v.t_cycle;   /* the bare G64 is the gain reference */

        printf("%-26s %4d %4d %8.4f %8.2f %8.4f %8.3f %9.2f\n",
               cases[c].label, v.n_segments, v.n_clothoid,
               v.t_cycle, v.v_corner, v.max_dev, v.jump_dv, v.jump_da);

        if (c > 1 && t_ref > 0.0)
            printf("%-26s → gain on G64: %+.1f %%"
                   "(|j| max %.0f <= j_max %.0f)\n",
                   "", 100.0 * (t_ref - v.t_cycle) / t_ref, v.max_j, cfg.j_max);
    }

    printf("\n Reading: in G64 the corner costs a jump in velocity (bounded by \n"
           "blend_velocity) and an acceleration jump; in G64 P both\n"
           "collapse to the level of a tick — path is\n"
           "continuous in tangent AND in curvature — at the cost of a bounded deviation\n"
           "by P, and only if the blend SAVES time (otherwise le\n"
           "planner keeps the exact corner, cf. `corner_time_penalty`).\n");
    printf("Reserve: this profitability criterion is evaluated CORNER BY CORNER. About\n"
           "a STRING of close corners, a blend can therefore be accepted\n"
           "while the cumulative effect is slightly unfavorable (visible here at \n"
           "P = 0,2 mm). Wider tolerance or longer segments\n"
           "return the gain.\n");
    printf("Export: corner_exact.txt and corner_blend.txt (“x y” per tick).\n");

}


int main(int argc, char *argv[])

{
    const char *gcode_file = NULL;

    if (argc > 1)
        gcode_file = argv[1];

    /* --- 1. Parser ------------------------------------------------------------ */
    gcode_block_t blocks[CNC_MAX_BLOCKS];
    int n_blocks;

    if (gcode_file) {
        n_blocks = gcode_parse_file(gcode_file, blocks, CNC_MAX_BLOCKS);
        if (n_blocks < 0) {
            fprintf(stderr, "Error: unable to parse file %s\n", gcode_file);
            return 1;
        }
    } else {
        /* Uses built-in demo G-code */
        char buf[CNC_MAX_LINE_LEN];
        const char *p = DEMO_GCODE;
        const char *nl;

        n_blocks = 0;
        while (*p && n_blocks < CNC_MAX_BLOCKS) {
            nl = strchr(p, '\n');
            size_t len = nl ? (size_t)(nl - p) : strlen(p);
            if (len >= sizeof(buf))
                len = sizeof(buf) - 1;
            memcpy(buf, p, len);
            buf[len] = '\0';

            if (gcode_parse_line(buf, &blocks[n_blocks]) == 0)
                n_blocks++;

            p = nl ? nl + 1 : p + len;
        }
    }

    printf("===Motion Controller CNC ===\n");
    printf("Parsed G-code blocks: %d\n", n_blocks);

    /* --- 2. Planner --------------------------------------------------------- */
    planner_config_t cfg;
    planner_config_init(&cfg);
    cfg.v_max = 1500.0;
    cfg.a_max = 2000.0;
    cfg.j_max = 3000.0;
    cfg.tool_radius = 3.0;
    cfg.blend_velocity = 5.0;

    static cnc_segment_t segments[CNC_MAX_SEGMENTS];
    int n_segments = planner_plan(blocks, (size_t)n_blocks, &cfg,
                                  segments, CNC_MAX_SEGMENTS);
    if (n_segments < 0) {
        fprintf(stderr, "Error: scheduling impossible\n");
        return 1;
    }

    printf("Planned segments: %d\n", n_segments);
    for (int i = 0; i < n_segments; i++) {
        const cnc_segment_t *s = &segments[i];
        printf("[%d] %-6s L=%8.3fmm v %6.2f→%6.2f (%6.2f peak)"
               "a+ %7.1f a- %7.1f duration=%.3fs\n",
               i, segment_kind(s),
               s->length, s->v_start, s->v_end, s->v_max,
               s->a_acc, s->a_dec, s->t_total);
        printf("phases=[%.4f %.4f %.4f %.4f %.4f %.4f %.4f]\n",
               s->t_phase[0], s->t_phase[1], s->t_phase[2], s->t_phase[3],
               s->t_phase[4], s->t_phase[5], s->t_phase[6]);
        /* A blend is entirely described by (κ₀, σ): the curvature varies
         * linearly from κ₀ to κ₀ + σ·L. */
        if (s->is_clothoid)
            printf("clothoid: k0=%.6f sigma=%+.6f"
                   "k_end=%.6f (1/mm, 1/mm²)\n",
                   s->clothoid.k0, s->clothoid.sigma,
                   s->clothoid.k0 + s->clothoid.sigma * s->clothoid.length);
    }


    /* Checks the geometric continuity of the chain of segments */
    double max_gap = 0.0;
    for (int i = 1; i < n_segments; i++) {
        const cnc_point_t *a = &segments[i - 1].p1;
        const cnc_point_t *b = &segments[i].p0;
        double d = sqrt((a->x - b->x) * (a->x - b->x)
                      + (a->y - b->y) * (a->y - b->y)
                      + (a->z - b->z) * (a->z - b->z));
        if (d > max_gap)
            max_gap = d;
    }
    printf("\nMaximum geometric distance between segments: %.3e mm\n", max_gap);

    /* --- 3. Interpolator ------------------------------------------------------ */
    cnc_interpolator_t itp;
    double tick_duration = 0.001;  /* 1 ms — RT thread frequency */
    interpolator_init(&itp, segments, (size_t)n_segments, tick_duration);

    printf("\n=== Interpolation to %d Hz (tick = %.1f ms) ===\n",
           (int)(1.0 / tick_duration), tick_duration * 1000.0);

    /* --- 4. Export values ​​in 9 files ------------------------------ */
    const char *filenames[9] = {
        "position_x.txt", "position_y.txt", "position_z.txt",
        "velocity_x.txt",  "velocity_y.txt",  "velocity_z.txt",
        "accel_x.txt",    "accel_y.txt",    "accel_z.txt"
    };
    FILE *files[9];
    int f;

    for (f = 0; f < 9; f++) {
        files[f] = fopen(filenames[f], "w");
        if (!files[f]) {
            fprintf(stderr, "Error: Unable to create %s\n", filenames[f]);
            return 1;
        }
    }

    /* Loop simulating RT thread 1 ms.
     * `interpolator_tick` publishes the sample of the current moment THEN advances
     * time: we therefore read at each iteration, including the one which ends the
     * path (it publishes the exact final position). */
    continuity_t cont;
    memset(&cont, 0, sizeof(cont));

    cnc_sample_t prev;
    int have_prev = 0;
    long tick = 0;
    int running = 1;

    double a_jump_lim = (cfg.a_jump_max > 0.0)
                      ? cfg.a_jump_max
                      : cfg.j_max * CNC_DEFAULT_AJUMP_TIME;


    while (tick < 200000) {
        running = interpolator_tick(&itp);

        cnc_sample_t sample;
        if (cnc_tb_read(&itp.output, &sample)) {
            fprintf(files[0], "%.6f\n", sample.pos.x);
            fprintf(files[1], "%.6f\n", sample.pos.y);
            fprintf(files[2], "%.6f\n", sample.pos.z);
            fprintf(files[3], "%.6f\n", sample.vel.x);
            fprintf(files[4], "%.6f\n", sample.vel.y);
            fprintf(files[5], "%.6f\n", sample.vel.z);
            fprintf(files[6], "%.6f\n", sample.acc.x);
            fprintf(files[7], "%.6f\n", sample.acc.y);
            fprintf(files[8], "%.6f\n", sample.acc.z);

            if (have_prev)
                continuity_update(&cont, &prev, &sample, tick, tick_duration);

            prev = sample;
            have_prev = 1;
        }

        tick++;
        if (!running)
            break;
    }

    for (f = 0; f < 9; f++)
        fclose(files[f]);

    /* --- 5. Regularity check ---------------------------------------- */
    double lim_dp = cfg.v_max * tick_duration;
    double lim_dv = cfg.a_max * tick_duration;
    double lim_da = cfg.j_max * tick_duration;

    printf("\n=== Continuity INSIDE segments ===\n");
    printf("position: %10.6f mm (terminal v dt = %8.4f) %s [tick %ld]\n",
           cont.max_dp, lim_dp,
           cont.max_dp <= lim_dp * 1.001 + 1e-9 ? "Okay" : "LEAP !", cont.at_dp);
    printf("velocity: %10.6f mm/s (terminal a·dt = %8.4f) %s [tick %ld]\n",
           cont.max_dv, lim_dv,
           cont.max_dv <= lim_dv * 1.05 + 1e-9 ? "Okay" : "DISCONTINUOUS!", cont.at_dv);
    /* On an arc, the centripetal acceleration v²·κ varies with the velocity: its
     * rate of variation (2·v·a·κ) is added to the tangential jerk j·dt. */
    printf("acceleration: %10.6f mm/s² (terminal j·dt = %8.4f) %s [tick %ld]\n",
           cont.max_da, lim_da * 1.05,
           cont.max_da <= lim_da * 1.05 + 1e-9 ? "Okay" : "DISCONTINUOUS!", cont.at_da);

    printf("\n=== Jumps TO JUNCTIONS (G64: passage at non-zero velocity) ===\n");
    printf("|Δv| junction: %10.6f mm/s (blend_velocity = %8.4f) %s [tick %ld]\n",
           cont.jump_dv, cfg.blend_velocity,
           cont.jump_dv <= cfg.blend_velocity * 1.001 + lim_dv + 1e-9
               ? "Okay" : "EXCEEDING !", cont.at_jump_dv);
    printf("|Δa| junction: %10.6f mm/s² (a_jump_max = %8.4f) %s [tick %ld]\n",
           cont.jump_da, a_jump_lim,
           cont.jump_da <= a_jump_lim * 1.01 + lim_da + 1e-9
               ? "Okay" : "EXCEEDING !", cont.at_jump_da);

    printf("\n=== Respect of machine limits ===\n");
    printf("|v| max: %10.4f mm/s (v_max = %8.2f) %s\n",
           cont.max_v, cfg.v_max,
           cont.max_v <= cfg.v_max * 1.001 ? "Okay" : "EXCEEDING !");
    printf("|a| max: %10.4f mm/s² (a_max = %8.2f) %s\n",
           cont.max_a, cfg.a_max,
           cont.max_a <= cfg.a_max * 1.001 ? "Okay" : "EXCEEDING !");
    /* Total ANALYTICAL jerk: S-curve profile + frame rotation (κ²v³) +
     * acceleration/curvature coupling (3κav). This is exactly the size that
     * the coupled resolution (v, a, j) of the planner bounded by j_max. */
    printf("|j| max: %10.4f mm/s³ (j_max = %8.2f) %s [tick %ld]\n",
           cont.max_j, cfg.j_max,
           cont.max_j <= cfg.j_max * 1.001 ? "Okay" : "EXCEEDING !", cont.at_j);
    printf("→ of which measured by |Δa|/dt intra-segment: %10.4f mm/s³\n",
           cont.max_j_fd);


    printf("\nExport done: 9 files created (position/velocity/acceleration × x/y/z)\n");
    printf("Demo done: %ld ticks, %d segments executed\n", tick, n_segments);

    /* --- 6. Corner blending (G64 P) ----------------------------------
     * Second demonstration, on a dedicated contour: the main path
     * only connects straight lines and TANGENT arcs, where there is no corner
     * to blend. */
    corner_blending_demo(&cfg, tick_duration);

    return 0;
}

