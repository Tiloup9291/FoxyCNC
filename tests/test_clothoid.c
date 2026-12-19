/* =============================================================================
 * test_clothoid.c — UNIT tests of clothoid geometry
 *
 * Depends only on common/: this test is therefore compiled regardless of the
 * selection of modules. This is voluntary — geometry must be proven BEFORE
 * to be plugged into the planner and the interpolator.
 *
 * Three families of checks:
 *   1. DEGENERATED CASES have a known exact solution (σ=κ₀=0 → right,
 *      σ=0 → circle): they test quadrature against analytics;
 *   2. the DERIVATIVES announced as analytical are confronted with
 *      finite differences in position — this is the only way to detect a
 *      missing term or an inverted sign in P2/P3;
 *   3. the SIZING of the blend is checked by actually rebuilding
 *      the pair of spirals and MEASURING the deviation from the path
 *      programmed, instead of trusting the same closed formulas again.
 * ============================================================================= */
#include "cnc_clothoid.h"
#include "cnc_math.h"

#include <stdio.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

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
        if (!(fabs((a) - (b)) <= (tol))) { \
            printf("FAILED: %s (%.12g != %.12g, deviation %.3g > %.3g)\n", \
                   msg, (double)(a), (double)(b), \
                   fabs((double)(a) - (double)(b)), (double)(tol)); \
            failures++; \
        } else { \
            printf("OK: %s\n", msg); \
        } \
    } while (0)

/* Silent variant: for checks carried out in a loop, where no
 * wants one result line per test and not one per iteration. */
static int quiet_fail = 0;
#define QCHECK(cond) do { if (!(cond)) quiet_fail++; } while (0)
#define QNEAR(a, b, tol) QCHECK(fabs((double)(a) - (double)(b)) <= (tol))

static double vnorm(const cnc_vec3_t *v)
{
    return sqrt(v->x * v->x + v->y * v->y + v->z * v->z);
}

static double pdist(const cnc_point_t *a, const cnc_point_t *b)
{
    double dx = a->x - b->x, dy = a->y - b->y, dz = a->z - b->z;
    return sqrt(dx * dx + dy * dy + dz * dz);
}

/* Distance from a point to the SEGMENT [a,b] (and not to the line which carries it) */
static double dist_point_seg(const cnc_point_t *p,
                             const cnc_point_t *a, const cnc_point_t *b)
{
    double dx = b->x - a->x, dy = b->y - a->y, dz = b->z - a->z;
    double len2 = dx * dx + dy * dy + dz * dz;

    if (len2 <= 0.0)
        return pdist(p, a);

    double t = ((p->x - a->x) * dx + (p->y - a->y) * dy + (p->z - a->z) * dz) / len2;
    if (t < 0.0) t = 0.0;
    if (t > 1.0) t = 1.0;

    cnc_point_t q;
    q.x = a->x + t * dx;
    q.y = a->y + t * dy;
    q.z = a->z + t * dz;
    return pdist(p, &q);
}

/* --- 1. Fresnel integrals ------------------------------------------------ */

/* Independent reference: Simpson at very fine step on ∫₀¹ cos/sin(φu²)du.
 * Deliberately written differently than the implementation (serial): two methods
 * different ones that match 1e-12 do not share the same error. */
static void fresnel_reference(double phi, double *cx, double *cy)
{
    const int N = 200000;          /* even: required by Simpson */
    double h = 1.0 / (double)N;
    double sc = 0.0, ss = 0.0;
    int i;

    for (i = 0; i <= N; i++) {
        double u = (double)i * h;
        double w = (i == 0 || i == N) ? 1.0 : ((i & 1) ? 4.0 : 2.0);
        double a = phi * u * u;
        sc += w * cos(a);
        ss += w * sin(a);
    }

    *cx = sc * h / 3.0;
    *cy = ss * h / 3.0;
}

static void test_fresnel(void)
{
    printf("test_fresnel:\n");

    static const double PHI[] = { 0.0, 1e-6, 0.01, 0.1, 0.5, M_PI / 4.0,
                                  1.0, 1.3, 1.4835 };
    const int N = (int)(sizeof(PHI) / sizeof(PHI[0]));
    int i;

    quiet_fail = 0;
    for (i = 0; i < N; i++) {
        double cx, cy, rx, ry;
        cnc_clothoid_fresnel_cxy(PHI[i], &cx, &cy);
        fresnel_reference(PHI[i], &rx, &ry);
        QNEAR(cx, rx, 1e-12);
        QNEAR(cy, ry, 1e-12);
    }
    CHECK(quiet_fail == 0, "Cx/Cy series == Simpson reference (9 values ​​of φ)");

    /* Exact limit values */
    double cx, cy;
    cnc_clothoid_fresnel_cxy(0.0, &cx, &cy);
    CHECK_NEAR(cx, 1.0, 1e-15, "Cx(0) = 1");
    CHECK_NEAR(cy, 0.0, 1e-15, "Cy(0) = 0");

    /* Limited developments, pushed to the order where truncation passes
     * under double. The coefficients are written here in plain text (1/10, 1/216,
     * 1/42, 1/1320) while the implementation CALCULATES them by induction:
     * an error in the recurrence of the factorials would therefore be detected. */
    double phi = 0.02;
    double p2 = phi * phi;
    cnc_clothoid_fresnel_cxy(phi, &cx, &cy);
    CHECK_NEAR(cx, 1.0 - p2 / 10.0 + p2 * p2 / 216.0, 1e-14,
               "Cx(φ) = 1 − φ²/10 + φ⁴/216");
    CHECK_NEAR(cy, phi * (1.0 / 3.0 - p2 / 42.0 + p2 * p2 / 1320.0), 1e-15,
               "Cy(φ) = φ/3 − φ³/42 + φ⁵/1320");


}

/* --- 2. Degenerate cases with exact solution -------------------------------------- */

static void test_degenerate_line(void)
{
    printf("test_degenerate_line:\n");

    cnc_clothoid_t cl;
    memset(&cl, 0, sizeof(cl));
    cl.origin.x = 3.0; cl.origin.y = -1.0; cl.origin.z = 2.0;
    cl.e1.x = 0.0; cl.e1.y = 0.0; cl.e1.z = 1.0;
    cl.e2.x = 1.0; cl.e2.y = 0.0; cl.e2.z = 0.0;
    cl.k0 = 0.0;
    cl.sigma = 0.0;
    cl.length = 10.0;

    /* κ₀ = σ = 0: the clothoid IS a straight line, the quadrature must be exact */
    quiet_fail = 0;
    int i;
    for (i = 0; i <= 20; i++) {
        double s = cl.length * (double)i / 20.0;
        cnc_point_t p;
        cnc_vec3_t P1, P2, P3;
        cnc_clothoid_eval(&cl, s, &p, &P1, &P2, &P3);

        QNEAR(p.x, 3.0, 1e-14);
        QNEAR(p.y, -1.0, 1e-14);
        QNEAR(p.z, 2.0 + s, 1e-14);
        QNEAR(vnorm(&P2), 0.0, 1e-15);
        QNEAR(vnorm(&P3), 0.0, 1e-15);
        QNEAR(P1.z, 1.0, 1e-15);
    }
    CHECK(quiet_fail == 0, "κ₀ = σ = 0 → exact line (position, P2 = P3 = 0)");
}

static void test_degenerate_arc(void)
{
    printf("test_degenerate_arc:\n");

    /* σ = 0, κ₀ = 1/r: the clothoid IS a circular arc of radius r.
     * The center is at origin + r·e₂ (κ > 0 turns from e₁ to e₂). */
    const double r = 25.0;
    cnc_clothoid_t cl;
    memset(&cl, 0, sizeof(cl));
    cl.e1.x = 1.0;
    cl.e2.y = 1.0;
    cl.k0 = 1.0 / r;
    cl.sigma = 0.0;
    cl.length = r * (M_PI / 2.0);       /* quarter circle */

    cnc_point_t center = { 0.0, r, 0.0 };

    quiet_fail = 0;
    int i;
    for (i = 0; i <= 40; i++) {
        double s = cl.length * (double)i / 40.0;
        cnc_point_t p;
        cnc_vec3_t P1, P2;
        cnc_clothoid_eval(&cl, s, &p, &P1, &P2, NULL);

        QNEAR(pdist(&p, &center), r, 1e-12);      /* on the circle */
        QNEAR(vnorm(&P1), 1.0, 1e-15);            /* unit tangent */
        QNEAR(vnorm(&P2), 1.0 / r, 1e-15);        /* |κ| = 1/r */
        QNEAR(P1.x * P2.x + P1.y * P2.y, 0.0, 1e-15);  /* T⟂N */
    }
    CHECK(quiet_fail == 0, "σ = 0 → exact arc of circle (radius, |κ| = 1/r, T ⟂ N)");

    /* The quarter circle must arrive exactly at the top */
    cnc_point_t pend;
    cnc_vec3_t tend;
    cnc_clothoid_eval(&cl, cl.length, &pend, &tend, NULL, NULL);
    CHECK_NEAR(pend.x, r, 1e-12, "quarter circle: x(L) = r");
    CHECK_NEAR(pend.y, r, 1e-12, "quarter circle: y(L) = r");
    CHECK_NEAR(tend.x, 0.0, 1e-14, "quarter circle: final tangent ⟂ e₁");
    CHECK_NEAR(tend.y, 1.0, 1e-14, "quarter circle: final tangent = e₂");
}

/* --- 3. Analytical derivatives vs finite differences --------------------------- */

static void test_derivatives(void)
{
    printf("test_derivatives:\n");

    /* Frank 3D Clothoid: oblique frame, κ₀ and σ non-zero, so that none
     * term cannot hide behind a zero. */
    cnc_clothoid_t cl;
    memset(&cl, 0, sizeof(cl));
    cl.origin.x = -2.0; cl.origin.y = 5.0; cl.origin.z = 1.0;
    cl.e1.x = 1.0 / sqrt(2.0); cl.e1.y = 1.0 / sqrt(2.0); cl.e1.z = 0.0;
    cl.e2.x = -1.0 / sqrt(3.0); cl.e2.y = 1.0 / sqrt(3.0); cl.e2.z = 1.0 / sqrt(3.0);
    cl.k0 = 0.02;
    cl.sigma = 0.004;
    cl.length = 12.0;

    /* Well orthonormal frame (otherwise the test would prove nothing) */
    CHECK_NEAR(vnorm(&cl.e1), 1.0, 1e-15, "test frame: |e₁| =1");
    CHECK_NEAR(vnorm(&cl.e2), 1.0, 1e-15, "test frame: |e₂| =1");
    CHECK_NEAR(cnc_vec_dot(&cl.e1, &cl.e2), 0.0, 1e-15, "test frame: e₁ ⟂ e₂");

    const double h = 0.01;
    quiet_fail = 0;
    int i;

    for (i = 1; i < 20; i++) {
        double s = cl.length * (double)i / 20.0;
        if (s - 2.0 * h < 0.0 || s + 2.0 * h > cl.length)
            continue;

        cnc_point_t pm2, pm1, p0, pp1, pp2;
        cnc_vec3_t P1, P2, P3;
        cnc_clothoid_eval(&cl, s - 2.0 * h, &pm2, NULL, NULL, NULL);
        cnc_clothoid_eval(&cl, s - h, &pm1, NULL, NULL, NULL);
        cnc_clothoid_eval(&cl, s, &p0, &P1, &P2, &P3);
        cnc_clothoid_eval(&cl, s + h, &pp1, NULL, NULL, NULL);
        cnc_clothoid_eval(&cl, s + 2.0 * h, &pp2, NULL, NULL, NULL);

        /* dp/ds: centered difference of order 4 */
        double d1x = (-pp2.x + 8.0 * pp1.x - 8.0 * pm1.x + pm2.x) / (12.0 * h);
        double d1y = (-pp2.y + 8.0 * pp1.y - 8.0 * pm1.y + pm2.y) / (12.0 * h);
        double d1z = (-pp2.z + 8.0 * pp1.z - 8.0 * pm1.z + pm2.z) / (12.0 * h);
        QNEAR(d1x, P1.x, 1e-9);
        QNEAR(d1y, P1.y, 1e-9);
        QNEAR(d1z, P1.z, 1e-9);

        /* d²p/ds²: centered difference of order 4 */
        double d2x = (-pp2.x + 16.0 * pp1.x - 30.0 * p0.x + 16.0 * pm1.x - pm2.x)
                   / (12.0 * h * h);
        double d2y = (-pp2.y + 16.0 * pp1.y - 30.0 * p0.y + 16.0 * pm1.y - pm2.y)
                   / (12.0 * h * h);
        double d2z = (-pp2.z + 16.0 * pp1.z - 30.0 * p0.z + 16.0 * pm1.z - pm2.z)
                   / (12.0 * h * h);
        QNEAR(d2x, P2.x, 1e-8);
        QNEAR(d2y, P2.y, 1e-8);
        QNEAR(d2z, P2.z, 1e-8);

        /* d³p/ds³: centered difference of order 2 */
        double d3x = (pp2.x - 2.0 * pp1.x + 2.0 * pm1.x - pm2.x) / (2.0 * h * h * h);
        double d3y = (pp2.y - 2.0 * pp1.y + 2.0 * pm1.y - pm2.y) / (2.0 * h * h * h);
        double d3z = (pp2.z - 2.0 * pp1.z + 2.0 * pm1.z - pm2.z) / (2.0 * h * h * h);
        QNEAR(d3x, P3.x, 1e-6);
        QNEAR(d3y, P3.y, 1e-6);
        QNEAR(d3z, P3.z, 1e-6);
    }
    CHECK(quiet_fail == 0,
          "P1, P2, P3 analytical == finite differences of the position");

    /* Structural properties: |P1| = 1 (parameterization by arc length),
     * P1 ⟂ P2, |P2| = |κ(s)|, and P3 = σ·N − κ²·T decomposes correctly. */
    quiet_fail = 0;
    for (i = 0; i <= 30; i++) {
        double s = cl.length * (double)i / 30.0;
        cnc_vec3_t P1, P2, P3;
        cnc_clothoid_eval(&cl, s, NULL, &P1, &P2, &P3);

        double k = cnc_clothoid_curvature(&cl, s);
        QNEAR(vnorm(&P1), 1.0, 1e-15);
        QNEAR(cnc_vec_dot(&P1, &P2), 0.0, 1e-15);
        QNEAR(vnorm(&P2), fabs(k), 1e-15);

        /* Tangential component of P3 = −κ², normal component = σ */
        QNEAR(cnc_vec_dot(&P3, &P1), -k * k, 1e-13);
        if (fabs(k) > 1e-12) {
            cnc_vec3_t N;
            cnc_vec_scale(&P2, 1.0 / k, &N);       /* N⃗ = P2/κ, unitary */
            QNEAR(cnc_vec_dot(&P3, &N), cl.sigma, 1e-13);
        }
    }
    CHECK(quiet_fail == 0,
          "|P1| = 1, P1 ⟂ P2, |P2| = |κ(s)|, P3·T = −κ², P3·N = σ");

    /* Parameter setting by arc length: the arc length traveled between
     * s and s+ds equals ds. This is what allows the interpolator to confuse
     * arc length and parameter. */
    quiet_fail = 0;
    double s_acc = 0.0;
    const int NS = 4000;
    cnc_point_t prev;
    cnc_clothoid_eval(&cl, 0.0, &prev, NULL, NULL, NULL);
    for (i = 1; i <= NS; i++) {
        cnc_point_t p;
        cnc_clothoid_eval(&cl, cl.length * (double)i / NS, &p, NULL, NULL, NULL);
        s_acc += pdist(&prev, &p);
        prev = p;
    }
    CHECK_NEAR(s_acc, cl.length, 1e-6,
               "length of the polyline == length (curvilinear setting)");

    /* κ affine → max of |κ| at the ends */
    CHECK_NEAR(cnc_clothoid_max_curvature(&cl),
               fabs(cl.k0 + cl.sigma * cl.length), 1e-15,
               "max_curvature = |κ(L)| when σ and κ₀ have the same sign");
}

/* --- 4. Continuity of position in s -------------------------------------- */

static void test_position_continuity(void)
{
    printf("test_position_continuity:\n");

    /* Case designed to force quadrature PANELING
     * (variation of θ much greater than CNC_CLOTHOID_PANEL_TURN).
     * The issue: the quadrature rule must not depend on s, otherwise the
     * position would jump at each panel border. */
    cnc_clothoid_t cl;
    memset(&cl, 0, sizeof(cl));
    cl.e1.x = 1.0;
    cl.e2.y = 1.0;
    cl.k0 = 0.0;
    cl.sigma = 0.05;
    cl.length = 30.0;   /* θ(L) = σL²/2 = 22,5 rad → ~23 panels */

    double turn = 0.5 * cl.sigma * cl.length * cl.length;
    CHECK(turn > 5.0 * CNC_CLOTHOID_PANEL_TURN,
          "test case: θ(L) imposes several panels");

    /* Not very fine: a rule jump would produce a |Δp| >>ds */
    const int N = 20000;
    double ds = cl.length / (double)N;
    double max_step = 0.0;
    cnc_point_t prev;
    int i;

    cnc_clothoid_eval(&cl, 0.0, &prev, NULL, NULL, NULL);
    for (i = 1; i <= N; i++) {
        cnc_point_t p;
        cnc_clothoid_eval(&cl, (double)i * ds, &p, NULL, NULL, NULL);
        double step = pdist(&prev, &p);
        if (step > max_step)
            max_step = step;
        prev = p;
    }

    /* |Δp| <= ds up to the curvature: no value must exceed ds more
     * of a digital epsilon. */
    CHECK(max_step <= ds * (1.0 + 1e-9),
          "continuous position in s despite the division into panels");
}

/* --- 5. Frame from a corner ------------------------------------------------------ */

static void test_corner_frame(void)
{
    printf("test_corner_frame:\n");

    cnc_vec3_t t_in, t_out, e1, e2;

    /* Corner at 90° in XY: +X then +Y */
    t_in.x = 1.0; t_in.y = 0.0; t_in.z = 0.0;
    t_out.x = 0.0; t_out.y = 1.0; t_out.z = 0.0;
    double turn = cnc_clothoid_corner_frame(&t_in, &t_out, &e1, &e2);
    CHECK_NEAR(turn, M_PI / 2.0, 1e-15, "corner 90°: turn angle = π/2");
    CHECK_NEAR(e1.x, 1.0, 1e-15, "corner 90°: e₁ = incoming tangent");
    CHECK_NEAR(e2.y, 1.0, 1e-15, "corner 90°: e₂ = side of the turn");

    /* Turn right: e₂ must be reversed, the angle remains positive */
    t_out.y = -1.0;
    turn = cnc_clothoid_corner_frame(&t_in, &t_out, &e1, &e2);
    CHECK_NEAR(turn, M_PI / 2.0, 1e-15, "turn right: angle always >= 0");
    CHECK_NEAR(e2.y, -1.0, 1e-15, "turn right: e₂ reversed");

    /* Collinear: no plane, therefore nothing to blend */
    t_out.x = 1.0; t_out.y = 0.0;
    turn = cnc_clothoid_corner_frame(&t_in, &t_out, &e1, &e2);
    CHECK(turn < 0.0, "collinear tangents: refusal (no blend plane)");

    /* Exact Reversal: also degenerate (no defined plane) */
    t_out.x = -1.0;
    turn = cnc_clothoid_corner_frame(&t_in, &t_out, &e1, &e2);
    CHECK(turn < 0.0, "exact reversal: refusal");

    /* Almost collinear corner: this is where acos(dot) would collapse.
     * atan2(|perp|, dot) keeps all precision. */
    double eps = 1e-7;
    t_out.x = cos(eps); t_out.y = sin(eps); t_out.z = 0.0;
    turn = cnc_clothoid_corner_frame(&t_in, &t_out, &e1, &e2);
    CHECK_NEAR(turn, eps, 1e-19, "corner of 1e-7 rad: exact angle (atan2, not acos)");

    /* Any 3D Corner: the frame must be orthonormal and contain both
     * tangents — no reference to G17/G18/G19. */
    t_in.x = 1.0; t_in.y = 2.0; t_in.z = -1.0;
    t_out.x = -1.0; t_out.y = 1.0; t_out.z = 3.0;
    turn = cnc_clothoid_corner_frame(&t_in, &t_out, &e1, &e2);
    CHECK(turn > 0.0, "3D corner: defined angle");
    CHECK_NEAR(vnorm(&e1), 1.0, 1e-15, "3D corner: |e₁| =1");
    CHECK_NEAR(vnorm(&e2), 1.0, 1e-15, "3D corner: |e₂| =1");
    CHECK_NEAR(cnc_vec_dot(&e1, &e2), 0.0, 1e-15, "3D corner: e₁ ⟂ e₂");

    /* The outgoing tangent must be cos(turn)·e₁ + sin(turn)·e₂ */
    cnc_vec3_t u;
    cnc_vec_normalize(&t_out, &u);
    CHECK_NEAR(cnc_vec_dot(&u, &e1), cos(turn), 1e-14,
               "3D corner: t_out·e₁ = cos(turn)");
    CHECK_NEAR(cnc_vec_dot(&u, &e2), sin(turn), 1e-14,
               "3D corner: t_out·e₂ = sin(turn)");
}

/* --- 6. Sizing a blend: measurement, not rereading ---------------- */

/* Reconstruct the pair of spirals of a corner and MEASURE the actual deviation at the
 * programmed path A → V → B. Also enters the point and the tangent
 * output, to check that the blend closes well on the second
 * right. */
static double measure_corner(const cnc_clothoid_corner_t *co,
                             const cnc_vec3_t *e1, const cnc_vec3_t *e2,
                             cnc_point_t *b_out, cnc_vec3_t *t_out_end,
                             double *vertex_dist_out)

{
    cnc_point_t A = { 0.0, 0.0, 0.0 };

    /* First half: κ from 0 to k_max */
    cnc_clothoid_t c1;
    memset(&c1, 0, sizeof(c1));
    c1.origin = A;
    c1.e1 = *e1;
    c1.e2 = *e2;
    c1.k0 = 0.0;
    c1.sigma = co->sigma;
    c1.length = co->length;

    cnc_point_t M;
    cnc_vec3_t T1, K1;
    cnc_clothoid_eval(&c1, c1.length, &M, &T1, &K1, NULL);

    /* Second half: same curvature at start (C² continuity), opposite σ.
     * Its frame is (T, N) at the end of the first: this is what guarantees
     * the continuity of the tangent AND of the curvature vector. */
    cnc_vec3_t N1;
    double k_end = cnc_clothoid_curvature(&c1, c1.length);
    cnc_vec_scale(&K1, 1.0 / k_end, &N1);

    cnc_clothoid_t c2;
    memset(&c2, 0, sizeof(c2));
    c2.origin = M;
    c2.e1 = T1;
    c2.e2 = N1;
    c2.k0 = co->k_max;
    c2.sigma = -co->sigma;
    c2.length = co->length;

    cnc_point_t B;
    cnc_clothoid_eval(&c2, c2.length, &B, t_out_end, NULL, NULL);
    *b_out = B;

    /* Top of corner: A + trim·e₁ */
    cnc_point_t V;
    V.x = A.x + co->trim * e1->x;
    V.y = A.y + co->trim * e1->y;
    V.z = A.z + co->trim * e1->z;
    *vertex_dist_out = pdist(&V, &M);

    /* Maximum deviation from the programmed POLYLINE A → V → B */
    double max_dev = 0.0;
    const int NS = 3000;
    int i;

    for (i = 0; i <= NS; i++) {
        double s = 2.0 * co->length * (double)i / NS;
        cnc_point_t p;

        if (s <= co->length)
            cnc_clothoid_eval(&c1, s, &p, NULL, NULL, NULL);
        else
            cnc_clothoid_eval(&c2, s - co->length, &p, NULL, NULL, NULL);

        double d1 = dist_point_seg(&p, &A, &V);
        double d2 = dist_point_seg(&p, &V, &B);
        double d = (d1 < d2) ? d1 : d2;
        if (d > max_dev)
            max_dev = d;
    }

    return max_dev;
}

static void test_fit_corner(void)
{
    printf("test_fit_corner:\n");

    static const double DEG[] = { 1.0, 5.0, 15.0, 30.0, 45.0, 90.0, 120.0,
                                  150.0, 169.0 };
    static const double TOL[] = { 0.005, 0.05, 0.5 };
    const int ND = (int)(sizeof(DEG) / sizeof(DEG[0]));
    const int NT = (int)(sizeof(TOL) / sizeof(TOL[0]));

    cnc_vec3_t e1 = { 1.0, 0.0, 0.0 };
    cnc_vec3_t e2 = { 0.0, 1.0, 0.0 };
    int d, t;

    quiet_fail = 0;
    for (d = 0; d < ND; d++) {
        for (t = 0; t < NT; t++) {
            double turn = DEG[d] * M_PI / 180.0;
            cnc_clothoid_corner_t co;

            /* Non-binding place: here we test the TOLERANCE terminal */
            QCHECK(cnc_clothoid_fit_corner(turn, TOL[t], 1e9, &co) == 1);

            /* Internal consistency of sizing */
            QNEAR(co.sigma * co.length, co.k_max, 1e-12 * co.k_max);
            QNEAR(0.5 * co.sigma * co.length * co.length, 0.5 * turn, 1e-12);
            QNEAR(co.deviation, TOL[t], 1e-12 * TOL[t]);

            /* And above all: the MEASURED deviation on the reconstructed curve */
            cnc_point_t B;
            cnc_vec3_t Tend;
            double vd;
            double dev = measure_corner(&co, &e1, &e2, &B, &Tend, &vd);

            QNEAR(dev, TOL[t], 1e-6 * TOL[t]);

            QNEAR(vd, co.vertex_dist, 1e-9 * co.vertex_dist);

            /* Output tangent = programmed tangent of the second segment */
            QNEAR(Tend.x, cos(turn), 1e-12);
            QNEAR(Tend.y, sin(turn), 1e-12);
            QNEAR(Tend.z, 0.0, 1e-15);

            /* The blend closes on the second line: B = V + trim·t_out */
            QNEAR(B.x, co.trim * (1.0 + cos(turn)), 1e-9);
            QNEAR(B.y, co.trim * sin(turn), 1e-9);
        }
    }
    CHECK(quiet_fail == 0,
          "9 angles × 3 tolerances: deviation MEASURED = tol, tangent and point of"
          "exact output");

    /* Deviation and trim are LINEAR in L: doubling the tolerance doubles the
     * blend. This is what makes closed-form sizing possible. */
    cnc_clothoid_corner_t a, b;
    cnc_clothoid_fit_corner(M_PI / 2.0, 0.05, 1e9, &a);
    cnc_clothoid_fit_corner(M_PI / 2.0, 0.10, 1e9, &b);
    CHECK_NEAR(b.length, 2.0 * a.length, 1e-12, "L ∝ tol");
    CHECK_NEAR(b.trim, 2.0 * a.trim, 1e-12, "trim ∝ tol");
    CHECK_NEAR(b.k_max, 0.5 * a.k_max, 1e-12, "κ_max ∝ 1/tol");
    CHECK_NEAR(b.sigma, 0.25 * a.sigma, 1e-12, "σ ∝ 1/tol²");

    /* SIGN invariants of the dimensioning, over the entire range of angles.
     *
     * `trim > X` says the top of the corner is beyond the middle of the blend.
     * This is the safeguard against the classic error on T = X + Y·tan φ: with
     * an inverted sign (T = X − Y · tan φ), we would obtain T < X, the “blend”
     * would go past the corner and the path would go back and forth.
     *
     * `vertex_dist >= deviation` translates the factor 1/cos φ between the distance
     * at the top and the actual deviation at the path, with equality at zero angle. */
    quiet_fail = 0;
    for (d = 0; d < ND; d++) {
        double turn = DEG[d] * M_PI / 180.0;
        cnc_clothoid_corner_t co;
        double cx, cy;
        cnc_clothoid_fit_corner(turn, 0.05, 1e9, &co);
        cnc_clothoid_fresnel_cxy(0.5 * turn, &cx, &cy);

        QCHECK(co.trim > co.length * cx);
        QCHECK(co.vertex_dist >= co.deviation);
        QNEAR(co.vertex_dist, co.deviation / cos(0.5 * turn), 1e-12);
        QCHECK(co.k_max > 0.0 && co.sigma > 0.0 && co.length > 0.0);
    }
    CHECK(quiet_fail == 0,
          "trim > = deviation/cos φ >= deviation, κ_max and σ > 0 (9 angles)");

    /* Asymptotic: at low angle, the trim tends towards the length of a
     * half-clothoid (the blend becomes a straight line traveled straight on) and
     * the deviation towards L·φ/3, since Cy(φ) → φ/3. The residue is in relative O(φ²),
     * hence the relative tolerance of 1e-4 for φ = 0,5°. */
    cnc_clothoid_corner_t small;
    double turn_small = 1.0 * M_PI / 180.0;
    cnc_clothoid_fit_corner(turn_small, 0.05, 1e9, &small);
    CHECK_NEAR(small.trim / small.length, 1.0, 1e-4,
               "corner of 1°: trim → L (almost rectilinear blend)");
    CHECK_NEAR(small.deviation, small.length * (turn_small / 2.0) / 3.0,
               1e-4 * small.deviation, "corner of 1°: deviation → L·φ/3");

}


static void test_fit_corner_limits(void)
{
    printf("test_fit_corner_limits:\n");

    cnc_clothoid_corner_t co;

    CHECK(cnc_clothoid_fit_corner(0.0, 0.1, 100.0, &co) == 0,
          "corner collinear: refusal");
    CHECK(cnc_clothoid_fit_corner(1e-9, 0.1, 100.0, &co) == 0,
          "corner under CNC_CLOTHOID_MIN_TURN: refusal");
    CHECK(cnc_clothoid_fit_corner(M_PI, 0.1, 100.0, &co) == 0,
          "reversal: refusal (the deviation would diverge)");
    CHECK(cnc_clothoid_fit_corner(179.0 * M_PI / 180.0, 0.1, 100.0, &co) == 0,
          "179°: refusal (beyond CNC_CLOTHOID_MAX_TURN_DEG)");
    CHECK(cnc_clothoid_fit_corner(M_PI / 2.0, 0.0, 100.0, &co) == 0,
          "zero tolerance (G64 without P): refusal, exact corner preserved");
    CHECK(cnc_clothoid_fit_corner(M_PI / 2.0, -1.0, 100.0, &co) == 0,
          "negative tolerance: refusal");
    CHECK(cnc_clothoid_fit_corner(M_PI / 2.0, 0.1, 0.0, &co) == 0,
          "no place on neighboring segments: refusal");
    CHECK(cnc_clothoid_fit_corner(M_PI / 2.0, 0.1, 1e-9, &co) == 0,
          "ridiculous place: refusal (L under CNC_CLOTHOID_MIN_LENGTH)");
    CHECK(cnc_clothoid_fit_corner(M_PI / 2.0, 0.1, 100.0, NULL) == 0,
          "NULL output: refusal without crash");

    /* Clipping by the available room: the deviation obtained must be SMALLER
     * than tolerance, never greater. */
    CHECK(cnc_clothoid_fit_corner(M_PI / 2.0, 10.0, 1.0, &co) == 1,
          "large tolerance + reduced space: blend clipped, not refused");
    CHECK_NEAR(co.trim, 1.0, 1e-12, "clipped blend: trim == available room");
    CHECK(co.deviation < 10.0, "clipped blend: deviation < requested tolerance");

    cnc_vec3_t e1 = { 1.0, 0.0, 0.0 };
    cnc_vec3_t e2 = { 0.0, 1.0, 0.0 };
    cnc_point_t B;
    cnc_vec3_t Tend;
    double vd;
    double dev = measure_corner(&co, &e1, &e2, &B, &Tend, &vd);
    CHECK_NEAR(dev, co.deviation, 1e-6 * co.deviation,
               "clipped blend: deviation measured == deviation announced");

}

static void test_fit_corner_3d(void)
{
    printf("test_fit_corner_3d:\n");

    /* The same blend, in an oblique plane: the measurements must be
     * identical to the planar case — geometry does not know the machine axes. */
    cnc_vec3_t t_in = { 1.0, 1.0, 0.0 };
    cnc_vec3_t t_out = { 0.0, 1.0, 1.0 };
    cnc_vec3_t e1, e2;

    double turn = cnc_clothoid_corner_frame(&t_in, &t_out, &e1, &e2);
    CHECK(turn > 0.0, "3D corner: defined turn angle");
    CHECK_NEAR(turn, M_PI / 3.0, 1e-14, "corner 3D: turn of 60°");

    cnc_clothoid_corner_t co;
    CHECK(cnc_clothoid_fit_corner(turn, 0.05, 1e9, &co) == 1,
          "3D corner: dimensioned blend");

    cnc_point_t B;
    cnc_vec3_t Tend;
    double vd;
    double dev = measure_corner(&co, &e1, &e2, &B, &Tend, &vd);
    CHECK_NEAR(dev, 0.05, 1e-8, "3D corner: measured deviation = tolerance");

    CHECK_NEAR(vnorm(&Tend), 1.0, 1e-14, "3D corner: unit output tangent");

    /* The exit tangent must be collinear at all_out */
    cnc_vec3_t u;
    cnc_vec_normalize(&t_out, &u);
    CHECK_NEAR(cnc_vec_dot(&Tend, &u), 1.0, 1e-12,
               "corner 3D: exit tangent == direction of the second segment");

    /* The blend remains in the plane of the corner: no out-of-plane component */
    cnc_vec3_t n;
    cnc_vec_cross(&e1, &e2, &n);
    CHECK_NEAR(cnc_vec_dot(&Tend, &n), 0.0, 1e-14,
               "3D corner: the blend remains in the plane of the corner");
    CHECK_NEAR(B.x * n.x + B.y * n.y + B.z * n.z, 0.0, 1e-12,
               "3D corner: exit point in the corner plane");
}

/* --- Hand ------------------------------------------------------------------- */

/* =============================================================================
 * GENERAL junction blend (phases 2 and 3)
 * ========================================================================== */

/* The constant curvature support must restore EXACTLY a straight line when
 * k = 0, and a circle when k ≠ 0 — including in the area where the closed form
 * (sin(th0+ku) − sin th0)/k vanishes catastrophically. This is precisely where
 * the shift towards serial development must be invisible: a test which
 * would only experience |k·u| ~ 1 would allow a discontinuity to pass at the
 * border of the two branches. */
static void test_support_eval(void)
{
    printf("test_support_eval:\n");

    /* k = 0: exact straight line, in any direction */
    {
        double th0 = 0.7, x, y, th;
        cnc_clothoid_support_eval(th0, 0.0, 12.5, &x, &y, &th);
        CHECK_NEAR(x, 12.5 * cos(th0), 1e-14, "k=0: x = u·cos θ₀");
        CHECK_NEAR(y, 12.5 * sin(th0), 1e-14, "k=0: y = u·sin θ₀");
        CHECK_NEAR(th, th0, 1e-15, "k=0: the tangent does not rotate");
    }

    /* k ≠ 0: the point remains on the circle of radius 1/|k| centered at N(θ₀)/k */
    {
        double th0 = -0.4, k = 1.0 / 25.0;
        double cx = -sin(th0) / k, cy = cos(th0) / k;
        int i, bad = 0;

        for (i = -40; i <= 40; i++) {
            double u = 1.5 * (double)i;   /* up to ±60 mm, i.e. ±2,4 rad */
            double x, y, th;
            cnc_clothoid_support_eval(th0, k, u, &x, &y, &th);
            if (fabs(hypot(x - cx, y - cy) - 25.0) > 1e-12)
                bad++;
            if (fabs(th - (th0 + k * u)) > 1e-15)
                bad++;
        }
        CHECK(bad == 0, "k≠0: 81 points on the circle, tangent = θ₀ + k·u");
    }

    /* Continuity at the border of the two branches (|k·u| = 1e-6).
     * The series and the closed form must coincide at the level of the double, otherwise
     * the position would micro-jump depending on the regime — exactly the kind of
     * default that the rest of the controller prohibits. */
    {
        double th0 = 1.1, k = 1.0 / 25.0;
        double u_lo = 0.999e-6 / k;      /* just under the threshold: series */
        double u_hi = 1.001e-6 / k;      /* just above: closed form */
        double x1, y1, x2, y2;

        cnc_clothoid_support_eval(th0, k, u_lo, &x1, &y1, NULL);
        cnc_clothoid_support_eval(th0, k, u_hi, &x2, &y2, NULL);

        /* Over an interval of 2e-6/k mm, the move is |Δu| : the rest
         * must be zero except for noise. */
        double du = u_hi - u_lo;
        CHECK_NEAR(hypot(x2 - x1, y2 - y1), du, 1e-14 * (1.0 + du),
                   "series and closed form blend at the double level");
    }
}

/* The distance to the support must be exact, and above all CLIPPED at the ends:
 * it is this which measures the deviation of the blend from the programmed path, and a
 * Missing clipping would overestimate the deviation off the portion actually
 * programmed (therefore would refuse perfectly legal blends). */
static void test_support_distance(void)
{
    printf("test_support_distance:\n");

    /* Straight along +X, portion u ∈ [0, 10] */
    CHECK_NEAR(cnc_clothoid_support_distance(0.0, 0.0, 0.0, 10.0, 5.0, 3.0),
               3.0, 1e-14, "right: distance = |y| for an interior projection");
    CHECK_NEAR(cnc_clothoid_support_distance(0.0, 0.0, 0.0, 10.0, 20.0, 0.0),
               10.0, 1e-14, "right: projected outside portion => clipped at u_hi");
    CHECK_NEAR(cnc_clothoid_support_distance(0.0, 0.0, 0.0, 10.0, -4.0, 3.0),
               5.0, 1e-14, "right: clipped to u_lo (distance to start point)");

    /* Circle with radius 25, center (0, 25): a point at the center of the circle is at
     * 25 mm of the entire support. */
    {
        double k = 1.0 / 25.0;
        CHECK_NEAR(cnc_clothoid_support_distance(0.0, k, 0.0, 40.0, 0.0, 25.0),
                   25.0, 1e-9, "arc: the center is at r of the arc");

        /* A point on the radius, 30 mm from the center: distance = 5 mm */
        CHECK_NEAR(cnc_clothoid_support_distance(0.0, k, 0.0, 40.0, 0.0, -5.0),
                   5.0, 1e-9, "arc: outer radial point => |d(C) − r|");
    }
}

/* Consistency of the two dimensioners on their COMMON DOMAIN.
 *
 * `fit_corner` (closed form) and `fit_joint` (Newton) solve the same
 * problem when κ_in = κ_out = 0. They must therefore agree — and this is the
 * only test that can prove it, since they have no code in common: one
 * passes through Fresnel integrals, the other through a quadrature and a Newton.
 * A disagreement would signal an error in one of the two, without any test
 * isolated has seen it. */
static void test_fit_joint_matches_fit_corner(void)
{
    printf("test_fit_joint_matches_fit_corner:\n");

    static const double TURN[] = { 0.3, M_PI / 4.0, M_PI / 2.0, 2.0 };
    const int NT = (int)(sizeof(TURN) / sizeof(TURN[0]));
    int t, agree = 0, tried = 0;

    for (t = 0; t < NT; t++) {
        cnc_clothoid_corner_t co;
        cnc_clothoid_joint_req_t req;
        cnc_clothoid_joint_t jo;
        double tol = 0.5, avail = 1e6;   /* unlimited space: tolerance decides */

        if (!cnc_clothoid_fit_corner(TURN[t], tol, avail, &co))
            continue;

        memset(&req, 0, sizeof(req));
        req.k_in = 0.0;
        req.k_out = 0.0;
        req.turn = TURN[t];
        req.len_in = 1e6;
        req.len_out = 1e6;
        req.trim_in_max = avail;
        req.trim_out_max = avail;
        req.tol = tol;

        tried++;
        if (!cnc_clothoid_fit_joint(&req, &jo))
            continue;

        printf("turn = %.4f rad: closed L=%.4f trim=%.4f km=%.5f |"
               "Newton L=%.4f trim=%.4f km=%.5f\n",
               TURN[t], co.length, co.trim, co.k_max,
               jo.len1, jo.trim_in, jo.k_mid);

        /* 1 % de tolerance: the scale scan of `fit_joint` stops as soon as
         * that the deviation lies within the tolerance, it therefore does not saturate it
         * last digit as the closed form does. */
        if (fabs(jo.len1 - co.length) <= 0.01 * co.length
         && fabs(jo.trim_in - co.trim) <= 0.01 * co.trim
         && fabs(jo.trim_out - co.trim) <= 0.01 * co.trim
         && fabs(jo.k_mid - co.k_max) <= 0.02 * co.k_max)
            agree++;
    }

    CHECK(tried == NT, "the general solver processes all right↔right corners");
    CHECK(agree == tried,
          "closed form and Newton agree to 1 pourcent on the common domain");
}

/* The blend of a TANGENT junction: this is the case that the closed form does not know
 * not process at all, and the core of phases 2 and 3.
 *
 * We check the property that makes the blend so interesting — curvature
 * MARRY that of the supports at its two ends — then we REBUILD the
 * pair and we measure the real deviation. Rebuilding is essential: check them
 * fields rendered by the solver with the solver formulas would not prove anything.
 */
static void test_fit_joint_tangent(void)
{
    printf("test_fit_joint_tangent:\n");

    struct { const char *name; double k_in, k_out; } cases[] = {
        { "right -> arc r=25",  0.0,        1.0 / 25.0 },
        { "arc r=25 -> right",  1.0 / 25.0, 0.0        },
        { "arc r=20 -> arc r=40", 1.0 / 20.0, 1.0 / 40.0 },
        { "inflection r=25",      1.0 / 25.0, -1.0 / 25.0 }
    };
    const int NC = 4;
    const double TOL = 0.5;
    int c;

    for (c = 0; c < NC; c++) {
        cnc_clothoid_joint_req_t req;
        cnc_clothoid_joint_t jo;

        memset(&req, 0, sizeof(req));
        req.k_in = cases[c].k_in;
        req.k_out = cases[c].k_out;
        req.turn = 0.0;                 /* junction TANGENT */
        req.len_in = 78.0;
        req.len_out = 78.0;
        req.trim_in_max = 0.45 * 78.0;
        req.trim_out_max = 0.45 * 78.0;
        req.tol = TOL;

        char msg[192];
        snprintf(msg, sizeof(msg), "%s: dimensioned blend", cases[c].name);
        if (!cnc_clothoid_fit_joint(&req, &jo)) {
            CHECK(0, msg);
            continue;
        }
        CHECK(1, msg);

        /* (1) The curvature starts from κ_in and arrives at κ_out — EXACTLY.
         * Without this, the curvature step would not be eliminated but
         * only moved to the entrance of the blend. */
        double k_start = req.k_in + jo.sigma1 * 0.0;
        double k_hinge_1 = req.k_in + jo.sigma1 * jo.len1;
        double k_hinge_2 = jo.k_mid;
        double k_end = jo.k_mid + jo.sigma2 * jo.len2;

        snprintf(msg, sizeof(msg), "%s: κ(0) = κ_in", cases[c].name);
        CHECK_NEAR(k_start, req.k_in, 1e-15, msg);

        snprintf(msg, sizeof(msg), "%s: κ continues at the hinge",
                 cases[c].name);
        CHECK_NEAR(k_hinge_1, k_hinge_2, 1e-12, msg);

        snprintf(msg, sizeof(msg), "%s: κ(L) = κ_out", cases[c].name);
        CHECK_NEAR(k_end, req.k_out, 1e-12, msg);

        /* (2) Independent reconstruction: we rebuild the two clothoids in
         * the plane and we check that the end of the blend falls on the support
         * downstream trimmed, in position AND tangent. */
        cnc_clothoid_t c1, c2;
        cnc_point_t pm, pe;
        cnc_vec3_t te;

        memset(&c1, 0, sizeof(c1));
        c1.origin.x = jo.x_in;
        c1.origin.y = jo.y_in;
        c1.e1.x = cos(jo.theta_in);  c1.e1.y = sin(jo.theta_in);
        c1.e2.x = -sin(jo.theta_in); c1.e2.y = cos(jo.theta_in);
        c1.k0 = req.k_in;
        c1.sigma = jo.sigma1;
        c1.length = jo.len1;
        cnc_clothoid_eval(&c1, jo.len1, &pm, NULL, NULL, NULL);

        memset(&c2, 0, sizeof(c2));
        c2.origin = pm;
        c2.e1.x = cos(jo.theta_mid);  c2.e1.y = sin(jo.theta_mid);
        c2.e2.x = -sin(jo.theta_mid); c2.e2.y = cos(jo.theta_mid);
        c2.k0 = jo.k_mid;
        c2.sigma = jo.sigma2;
        c2.length = jo.len2;
        cnc_clothoid_eval(&c2, jo.len2, &pe, &te, NULL, NULL);

        double xr, yr, thr;
        cnc_clothoid_support_eval(req.turn, req.k_out, jo.trim_out,
                                  &xr, &yr, &thr);

        snprintf(msg, sizeof(msg),
                 "%s: the end of the blend falls on the downstream support (%.2e mm)",
                 cases[c].name, hypot(pe.x - xr, pe.y - yr));
        CHECK(hypot(pe.x - xr, pe.y - yr) < 1e-9, msg);

        snprintf(msg, sizeof(msg), "%s: output tangent aligned",
                 cases[c].name);
        CHECK(fabs(te.x - cos(thr)) < 1e-9 && fabs(te.y - sin(thr)) < 1e-9, msg);

        /* (3) The MEASURED deviation is within the tolerance. */
        snprintf(msg, sizeof(msg), "%s: deviation %.4f <= P = %.2f mm",
                 cases[c].name, jo.deviation, TOL);
        CHECK(jo.deviation <= TOL * (1.0 + 1e-9), msg);

        /* (4) The trims fit within the allocated space and are positive:
         * a negative trim would mean a blend that starts AFTER the
         * summit, therefore a path that goes back. */
        snprintf(msg, sizeof(msg),
                 "%s: trims %.3f / %.3f in the available room",
                 cases[c].name, jo.trim_in, jo.trim_out);
        CHECK(jo.trim_in > 0.0 && jo.trim_out > 0.0
              && jo.trim_in <= req.trim_in_max
              && jo.trim_out <= req.trim_out_max, msg);
    }
}

/* Expected refusals: they guarantee graceful degradation. */
static void test_fit_joint_refused(void)
{
    printf("test_fit_joint_refused:\n");

    cnc_clothoid_joint_req_t req;
    cnc_clothoid_joint_t jo;

    memset(&req, 0, sizeof(req));
    req.k_in = 1.0 / 25.0;
    req.k_out = 1.0 / 25.0;
    req.turn = 0.0;
    req.len_in = 50.0;
    req.len_out = 50.0;
    req.trim_in_max = 20.0;
    req.trim_out_max = 20.0;
    req.tol = 0.5;

    /* Continuous tangent AND curvature: there is NO discontinuity, therefore
     * nothing to blend. Inserting a blend here would degrade the path for
     * no gain — this is the case of two consecutive concentric arcs. */
    CHECK(!cnc_clothoid_fit_joint(&req, &jo),
          "junction already continuous (Δt = 0, Δκ = 0): refused");

    /* Zero tolerance: G61, or G64 without P */
    req.k_out = -1.0 / 25.0;
    req.tol = 0.0;
    CHECK(!cnc_clothoid_fit_joint(&req, &jo), "zero tolerance: refused");

    /* No place */
    req.tol = 0.5;
    req.trim_in_max = 0.0;
    CHECK(!cnc_clothoid_fit_joint(&req, &jo), "zero room upstream: refused");

    /* Reversal: you do not cross it while driving */
    req.trim_in_max = 20.0;
    req.turn = 179.0 * M_PI / 180.0;
    CHECK(!cnc_clothoid_fit_joint(&req, &jo),
          "reversal (179°): refused, the junction remains exact");

    /* Robustness to null pointers */
    CHECK(!cnc_clothoid_fit_joint(NULL, &jo), "req = NULL: refused without crash");
    CHECK(!cnc_clothoid_fit_joint(&req, NULL), "out = NULL: refused without crash");
}

int main(void)
{
    printf("=== Clothoid tests (common/) ===\n\n");


    test_fresnel();
    printf("\n");
    test_degenerate_line();
    printf("\n");
    test_degenerate_arc();
    printf("\n");
    test_derivatives();
    printf("\n");
    test_position_continuity();
    printf("\n");
    test_corner_frame();
    printf("\n");
    test_fit_corner();
    printf("\n");
    test_fit_corner_limits();
    printf("\n");
    test_fit_corner_3d();

    /* General junction blend (phases 2 and 3) */
    printf("\n");
    test_support_eval();
    printf("\n");
    test_support_distance();
    printf("\n");
    test_fit_joint_matches_fit_corner();
    printf("\n");
    test_fit_joint_tangent();
    printf("\n");
    test_fit_joint_refused();

    printf("\n=== %s ===\n", failures ? "FAILED" : "ALL TESTS PASS");

    return failures ? 1 : 0;
}
