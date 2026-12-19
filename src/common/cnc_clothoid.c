/* =============================================================================
 * cnc_clothoid.c — Clothoid geometry implementation
 * See cnc_clothoid.h for conventions and rationale for choices.
 * ============================================================================= */
#include "cnc_clothoid.h"

#include <math.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Blend sizing debugging trace (phases 2 and 3).
 *
 * Compiled to ZERO by default — no printf, no include stdio, no cost.
 * The blend solver is the only place in the controller where a rejection can
 * have five different causes (Newton, space, length, tolerance,
 * profitability): without a way to distinguish them, diagnose “no blend
 * inserted” is a matter of divination. Recompile with
 * -DCNC_CLOTHOID_JOINT_DEBUG=1 displays them. */
#if defined(CNC_CLOTHOID_JOINT_DEBUG) && CNC_CLOTHOID_JOINT_DEBUG
#include <stdio.h>
#define JDBG(...) fprintf(stderr, __VA_ARGS__)
#else
#define JDBG(...) ((void)0)
#endif


/* --- Gauss-Legendre quadrature -------------------------------------------- */

/* The node table is written in hard copy: changing it requires writing the table
 * corresponding. The safeguard prevents us from believing that we have gained in precision
 * simply by redefining the macro. */
#if CNC_CLOTHOID_GL_NODES != 10
#error "CNC_CLOTHOID_GL_NODES: only the rule with 10 nodes is tabulated here."
#endif

/* Gauss-Legendre 10 points on [-1, 1]: exact up to the degree 19.
 * Symmetric table, stored by half (positive nodes). */
static const double GL_X[5] = {
    0.1488743389816312, 0.4333953941292472, 0.6794095682990244,
    0.8650633666889845, 0.9739065285171717
};
static const double GL_W[5] = {
    0.2955242247147529, 0.2692667193099963, 0.2190863625159820,
    0.1494513491505806, 0.0666713443086881
};

/* Number of quadrature panels of the ENTIRE clothoid.
 *
 * It is deduced from the complete curve and not from the requested abscissa: the rule
 * quadrature is therefore the SAME for all the s of the same segment. This is what
 * which guarantees that the position is a continuous function of s — a number of
 * panels which would depend on s would produce a micro-jump in position at each
 * change of rule, exactly the kind of discontinuity that everything else
 * of the controller strives to eliminate. */
static int panel_count(const cnc_clothoid_t *cl)
{
    double L = cl->length;

    /* Major of the total variation of θ on [0, L]:
     * θ' = κ = κ₀ + σ·s, therefore ∫|κ| <= |κ₀|·L + |σ|·L²/2. */
    double turn = fabs(cl->k0) * L + 0.5 * fabs(cl->sigma) * L * L;

    int n = (int)ceil(turn / CNC_CLOTHOID_PANEL_TURN);
    if (n < 1)
        n = 1;
    if (n > CNC_CLOTHOID_MAX_PANELS)
        n = CNC_CLOTHOID_MAX_PANELS;
    return n;
}

/* Accumulate ∫[a,b] cos θ and ∫[a,b] sin θ by the rule at 10 nodes */
static void gl_panel(const cnc_clothoid_t *cl, double a, double b,
                     double *X, double *Y)
{
    double half = 0.5 * (b - a);
    double mid = 0.5 * (a + b);
    double sx = 0.0, sy = 0.0;
    int i;

    if (half <= 0.0)
        return;

    for (i = 0; i < 5; i++) {
        double dt = half * GL_X[i];
        double t1 = mid + dt;
        double t2 = mid - dt;
        double th1 = cl->k0 * t1 + 0.5 * cl->sigma * t1 * t1;
        double th2 = cl->k0 * t2 + 0.5 * cl->sigma * t2 * t2;

        sx += GL_W[i] * (cos(th1) + cos(th2));
        sy += GL_W[i] * (sin(th1) + sin(th2));
    }

    *X += half * sx;
    *Y += half * sy;
}

/* Local coordinates (X, Y) of the abscissa point s */
static void integrate_xy(const cnc_clothoid_t *cl, double s,
                         double *X, double *Y)
{
    int npan = panel_count(cl);
    double h = cl->length / (double)npan;
    int p;

    *X = 0.0;
    *Y = 0.0;

    for (p = 0; p < npan; p++) {
        double pa = (double)p * h;
        double pb = (p + 1 == npan) ? cl->length : (double)(p + 1) * h;

        if (pa >= s)
            break;
        if (pb > s)
            pb = s;   /* last panel, partial: same rule, so continue */

        gl_panel(cl, pa, pb, X, Y);
    }
}

/* --- Scalar quantities ---------------------------------------------------- */

static double clamp_s(const cnc_clothoid_t *cl, double s)
{
    if (s < 0.0)
        return 0.0;
    if (s > cl->length)
        return cl->length;
    return s;
}

double cnc_clothoid_theta(const cnc_clothoid_t *cl, double s)
{
    if (!cl)
        return 0.0;
    s = clamp_s(cl, s);
    return cl->k0 * s + 0.5 * cl->sigma * s * s;
}

double cnc_clothoid_curvature(const cnc_clothoid_t *cl, double s)
{
    if (!cl)
        return 0.0;
    s = clamp_s(cl, s);
    return cl->k0 + cl->sigma * s;
}

double cnc_clothoid_max_curvature(const cnc_clothoid_t *cl)
{
    if (!cl)
        return 0.0;

    /* κ is AFFINE in s: the maximum of |κ| is at one of the two ends. */
    double k_a = fabs(cl->k0);
    double k_b = fabs(cl->k0 + cl->sigma * cl->length);
    return (k_a > k_b) ? k_a : k_b;
}

/* --- Assessment ------------------------------------------------------------- */

void cnc_clothoid_eval(const cnc_clothoid_t *cl, double s,
                       cnc_point_t *pos,
                       cnc_vec3_t *P1, cnc_vec3_t *P2, cnc_vec3_t *P3)
{
    if (!cl)
        return;

    s = clamp_s(cl, s);

    double th = cl->k0 * s + 0.5 * cl->sigma * s * s;
    double c = cos(th);
    double sn = sin(th);
    double k = cl->k0 + cl->sigma * s;
    double sg = cl->sigma;

    const cnc_vec3_t *e1 = &cl->e1;
    const cnc_vec3_t *e2 = &cl->e2;

    /* T⃗ = cos θ·e₁ + sin θ·e₂ (unitary), N⃗ = −sin θ·e₁ + cos θ·e₂ */
    double tx = c * e1->x + sn * e2->x;
    double ty = c * e1->y + sn * e2->y;
    double tz = c * e1->z + sn * e2->z;

    double nx = -sn * e1->x + c * e2->x;
    double ny = -sn * e1->y + c * e2->y;
    double nz = -sn * e1->z + c * e2->z;

    if (P1) {
        P1->x = tx;
        P1->y = ty;
        P1->z = tz;
    }

    /* d²p/ds² = κ·N⃗ */
    if (P2) {
        P2->x = k * nx;
        P2->y = k * ny;
        P2->z = k * nz;
    }

    /* d³p/ds³ = σ·N⃗ − κ²·T⃗ */
    if (P3) {
        P3->x = sg * nx - k * k * tx;
        P3->y = sg * ny - k * k * ty;
        P3->z = sg * nz - k * k * tz;
    }

    /* Position is the ONLY quantity that costs a quadrature. */
    if (pos) {
        double X, Y;
        integrate_xy(cl, s, &X, &Y);

        pos->x = cl->origin.x + X * e1->x + Y * e2->x;
        pos->y = cl->origin.y + X * e1->y + Y * e2->y;
        pos->z = cl->origin.z + X * e1->z + Y * e2->z;
    }
}

void cnc_clothoid_tangent(const cnc_clothoid_t *cl, double s, cnc_vec3_t *out)
{
    if (!cl || !out)
        return;
    cnc_clothoid_eval(cl, s, NULL, out, NULL, NULL);
}

void cnc_clothoid_curvature_vector(const cnc_clothoid_t *cl, double s,
                                   cnc_vec3_t *out)
{
    if (!cl || !out)
        return;
    cnc_clothoid_eval(cl, s, NULL, NULL, out, NULL);
}

/* --- Normalized Fresnel integrals -------------------------------------- */

void cnc_clothoid_fresnel_cxy(double phi, double *cx, double *cy)
{
    /* Serial development, exact term by term:
     *
     *   ∫₀¹ cos(φu²)du = Σ (−1)^k φ^{2k} / ((2k)!·(4k+1))
     *   ∫₀¹ sin(φu²)du = Σ (−1)^k φ^{2k+1} / ((2k+1)!·(4k+3))
     *
     * On a blend, φ = α/2 <= 1,48 rad: the series converges into a handle
     * of terms and remains unconditionally stable (no cancellation
     * catastrophic, the terms decrease in factorial). */
    double phi2 = phi * phi;
    double tc = 1.0;      /* φ^{2k} / (2k)!   */
    double ts = phi;      /* φ^{2k+1} / (2k+1)! */
    double sc = 0.0, ss = 0.0;
    int k;

    for (k = 0; k < 40; k++) {
        double dc = tc / (4.0 * k + 1.0);
        double ds = ts / (4.0 * k + 3.0);

        if (k & 1) {
            sc -= dc;
            ss -= ds;
        } else {
            sc += dc;
            ss += ds;
        }

        if (fabs(dc) < 1e-19 && fabs(ds) < 1e-19)
            break;

        tc *= phi2 / ((2.0 * k + 1.0) * (2.0 * k + 2.0));
        ts *= phi2 / ((2.0 * k + 2.0) * (2.0 * k + 3.0));
    }

    if (cx)
        *cx = sc;
    if (cy)
        *cy = ss;
}

/* --- Frame from a corner ------------------------------------------------------- */

double cnc_clothoid_corner_frame(const cnc_vec3_t *t_in, const cnc_vec3_t *t_out,
                                 cnc_vec3_t *e1, cnc_vec3_t *e2)
{
    if (!t_in || !t_out || !e1 || !e2)
        return -1.0;

    double n_in = sqrt(t_in->x * t_in->x + t_in->y * t_in->y + t_in->z * t_in->z);
    double n_out = sqrt(t_out->x * t_out->x + t_out->y * t_out->y +
                        t_out->z * t_out->z);

    if (n_in < 1e-12 || n_out < 1e-12)
        return -1.0;

    cnc_vec3_t a, b;
    a.x = t_in->x / n_in;
    a.y = t_in->y / n_in;
    a.z = t_in->z / n_in;
    b.x = t_out->x / n_out;
    b.y = t_out->y / n_out;
    b.z = t_out->z / n_out;

    double d = a.x * b.x + a.y * b.y + a.z * b.z;
    if (d > 1.0)  d = 1.0;
    if (d < -1.0) d = -1.0;

    /* Component of the OUTGOING tangent orthogonal to the incoming: it gives
     * the side towards which we turn, therefore e₂ — and it at the same time defines the
     * blend plane, without reference to G17/G18/G19. */
    cnc_vec3_t perp;
    perp.x = b.x - d * a.x;
    perp.y = b.y - d * a.y;
    perp.z = b.z - d * a.z;

    double np = sqrt(perp.x * perp.x + perp.y * perp.y + perp.z * perp.z);
    if (np < 1e-12)
        return -1.0;   /* collinear (or exact reversal): nothing to blend */

    *e1 = a;
    e2->x = perp.x / np;
    e2->y = perp.y / np;
    e2->z = perp.z / np;

    /* Turn angle in [0, π]: atan2 is more precise here than acos(d),
     * which loses all resolution for almost collinear corners — but these are
     * precisely those where the sizing of the blend is the most sensitive. */
    return atan2(np, d);
}

/* --- Sizing a corner blend ----------------------------------- */

int cnc_clothoid_fit_corner(double turn, double tol, double t_avail,
                            cnc_clothoid_corner_t *out)
{
    if (!out)
        return 0;

    memset(out, 0, sizeof(*out));

    const double MAX_TURN = CNC_CLOTHOID_MAX_TURN_DEG * M_PI / 180.0;

    if (!(turn > CNC_CLOTHOID_MIN_TURN))
        return 0;       /* corner already tangent: nothing to blend */
    if (turn > MAX_TURN)
        return 0;       /* close to the reversal: the deviation would diverge */
    if (!(tol > 0.0) || !(t_avail > 0.0))
        return 0;       /* no tolerance requested, or no space */

    double phi = 0.5 * turn;      /* angle turned by EACH half */
    double cx, cy;
    cnc_clothoid_fresnel_cxy(phi, &cx, &cy);

    double cphi = cos(phi);
    if (cy <= 1e-15 || cphi <= 1e-9)
        return 0;

    /* Factors per unit of length L:
     *   deviation from the programmed path = cy (reached in the middle)
     *   tangential trim = cx + cy·tan φ
     *   distance to the top = cy/cos φ                        */
    double dev_fac = cy;
    double trim_fac = cx + cy * (sin(phi) / cphi);
    if (trim_fac <= 1e-15)
        return 0;

    /* Two ceilings: the requested tolerance, and the actually free space on
     * neighboring lines. The most restrictive wins — the deviation obtained is
     * then SMALLER than `tol`, never larger. */
    double l_tol = tol / dev_fac;
    double l_room = t_avail / trim_fac;
    double L = (l_tol < l_room) ? l_tol : l_room;

    if (L < CNC_CLOTHOID_MIN_LENGTH)
        return 0;

    out->length = L;
    out->k_max = turn / L;          /* κ(L) = σ·L, with σ·L²/2 = φ = turn/2 */
    out->sigma = turn / (L * L);
    out->trim = L * trim_fac;
    out->deviation = L * dev_fac;
    out->vertex_dist = L * cy / cphi;

    return 1;
}

/* =============================================================================
 * GENERAL junction blend (phases 2 and 3: at least one arc)
 * See cnc_clothoid.h for the equation and justification of the choice
 * “two halves of the SAME LENGTH” which makes the system square AND regular.
 * ========================================================================== */


/* --- Constant curvature support ------------------------------------------ */

void cnc_clothoid_support_eval(double th0, double k, double u,
                               double *x, double *y, double *theta)
{
    double t1 = th0 + k * u;
    double c0 = cos(th0), s0 = sin(th0);

    if (theta)
        *theta = t1;
    if (!x && !y)
        return;

    /* The closed form (sin(t1) − sin(th0))/k vanishes catastrophically when
     * k·u → 0: the numerator loses all its significant figures while the
     * The result tends properly towards u·cos(th0). We therefore switch to the
     * serial development as soon as |k·u| is small — 4 terms are sufficient, the
     * next value u·(ku)⁴/120. */
    double ku = k * u;

    if (fabs(ku) < 1e-6) {
        double u2 = u * u;
        double xx = u * c0
                  - 0.5 * k * u2 * s0
                  - (k * k * u2 * u / 6.0) * c0
                  + (k * k * k * u2 * u2 / 24.0) * s0;
        double yy = u * s0
                  + 0.5 * k * u2 * c0
                  - (k * k * u2 * u / 6.0) * s0
                  - (k * k * k * u2 * u2 / 24.0) * c0;
        if (x) *x = xx;
        if (y) *y = yy;
        return;
    }

    if (x) *x = (sin(t1) - s0) / k;
    if (y) *y = (c0 - cos(t1)) / k;
}

double cnc_clothoid_support_distance(double th0, double k,
                                     double u_lo, double u_hi,
                                     double qx, double qy)
{
    double x, y, best, d, u;

    if (u_hi < u_lo) {
        double t = u_lo;
        u_lo = u_hi;
        u_hi = t;
    }

    /* Both ends are always candidates: this is what makes the
     * correct result when the projected falls outside the useful portion. */
    cnc_clothoid_support_eval(th0, k, u_lo, &x, &y, NULL);
    best = hypot(qx - x, qy - y);
    cnc_clothoid_support_eval(th0, k, u_hi, &x, &y, NULL);
    d = hypot(qx - x, qy - y);
    if (d < best)
        best = d;

    if (fabs(k) < 1e-12) {
        /* Right: orthogonal projection, clipped. */
        u = qx * cos(th0) + qy * sin(th0);
        if (u < u_lo) u = u_lo;
        if (u > u_hi) u = u_hi;
        cnc_clothoid_support_eval(th0, k, u, &x, &y, NULL);
        d = hypot(qx - x, qy - y);
        return (d < best) ? d : best;
    }

    /* Arc: the center of curvature is in N(th0)/k with N = (−sin, cos).
     * The point of abscissa u is seen from the center under the angle ψ(u) = th0 + k·u ∓ π/2
     * (− if k > 0, + if k < 0), therefore dψ/du = k: the parameter of the most
     * close is obtained by a simple difference in angles. */
    {
        double cx = -sin(th0) / k;
        double cy =  cos(th0) / k;
        double wx = qx - cx, wy = qy - cy;
        int m;

        if (hypot(wx, wy) < 1e-15)
            return best;            /* in the center: all the abscissa are worth */

        double off = (k > 0.0) ? (-0.5 * M_PI) : (0.5 * M_PI);
        double dpsi = atan2(wy, wx) - (th0 + off);

        while (dpsi >  M_PI) dpsi -= 2.0 * M_PI;
        while (dpsi < -M_PI) dpsi += 2.0 * M_PI;

        /* An arc can sweep more than one revolution: neighboring revolutions are
         * legitimate candidates once clipped. */
        for (m = -1; m <= 1; m++) {
            u = (dpsi + m * 2.0 * M_PI) / k;
            if (u < u_lo) u = u_lo;
            if (u > u_hi) u = u_hi;
            cnc_clothoid_support_eval(th0, k, u, &x, &y, NULL);
            d = hypot(qx - x, qy - y);
            if (d < best)
                best = d;
        }
    }

    return best;
}

/* --- Solver --------------------------------------------------------------- */

/* Clothoid auxiliary plane (XY plane, z = 0): allows you to reuse
 * AS IS the quadrature of cnc_clothoid_eval for the 2D solver. The
 * blend finally inserted in the path will be evaluated by the SAME
 * function: the Newton residue is therefore measured with the evaluator which will be used
 * really, and not with an ideal integral that would never be played again. */
static void joint_mk2d(cnc_clothoid_t *cl, double x, double y, double th,
                       double k0, double sigma, double L)
{
    cl->origin.x = x;
    cl->origin.y = y;
    cl->origin.z = 0.0;
    cl->e1.x =  cos(th);
    cl->e1.y =  sin(th);
    cl->e1.z =  0.0;
    cl->e2.x = -sin(th);
    cl->e2.y =  cos(th);
    cl->e2.z =  0.0;
    cl->k0 = k0;
    cl->sigma = sigma;
    cl->length = (L > 0.0) ? L : 0.0;
}

/* Blend geometry for a set of unknowns v = (trim_in, trim_out, k_mid),
 * and RESIDUE to the three constraints:
 *
 *   res[0], res[1]: POSITION deviation between the end of the blend and the point where
 *                    the downstream support has been trimmed (mm)
 *   res[2]: tangent ANGLE deviation at the same location (rad)
 *
 * The angle reached by the blend is calculated ANALYTICALLY (∫κ ds = sum of
 * two trapezoids) and not by atan2 of the tangent: no folding modulo 2π
 * to manage, and the derivative seen by the Newton remains clean. */
static void joint_residual(const cnc_clothoid_joint_req_t *req, double half_len,
                           const double v[3],
                           double res[3], cnc_clothoid_joint_t *g)
{
    double d_in = v[0], d_out = v[1], km = v[2];
    cnc_clothoid_t c1, c2;
    cnc_point_t p;
    double turn1, turn2;
    double xr, yr, thr;

    g->trim_in = d_in;
    g->trim_out = d_out;
    g->k_mid = km;

    /* Start of the blend: we raise the upstream support of d_in (negative u). */
    cnc_clothoid_support_eval(0.0, req->k_in, -d_in,
                              &g->x_in, &g->y_in, &g->theta_in);

    /* BOTH halves are the same length; it is the σ which differ.
     * See cnc_clothoid.h: it is this choice, and not “common σ”, which makes
     * `k_mid` effective. */
    g->len1 = half_len;
    g->len2 = half_len;
    g->sigma1 = (km - req->k_in) / half_len;
    g->sigma2 = (req->k_out - km) / half_len;
    g->sigma = fabs(g->sigma1);
    if (fabs(g->sigma2) > g->sigma)
        g->sigma = fabs(g->sigma2);

    /* ∫κ ds on a clothoid = half-sum of curvatures × length (exact,
     * κ being affine). The total turn is therefore worth
     *
     *     turn_blend = L·(κ_in + 2·k_mid + κ_out)/2
     *
     * AFFINE in k_mid, with slope L: the angle equation is therefore frankly
     * sensitive to the unknown of hinge. This is the exact contrast with the
     * parametrization with common σ, where this same turn is worth (κ_out²−κ_in²)/(2σ),
     * independent of k_mid. */
    turn1 = 0.5 * (req->k_in + km) * g->len1;
    turn2 = 0.5 * (km + req->k_out) * g->len2;
    g->theta_mid = g->theta_in + turn1;
    g->theta_end = g->theta_mid + turn2;


    joint_mk2d(&c1, g->x_in, g->y_in, g->theta_in,
               req->k_in, g->sigma1, g->len1);
    cnc_clothoid_eval(&c1, g->len1, &p, NULL, NULL, NULL);
    g->x_mid = p.x;
    g->y_mid = p.y;

    joint_mk2d(&c2, g->x_mid, g->y_mid, g->theta_mid,
               km, g->sigma2, g->len2);
    cnc_clothoid_eval(&c2, g->len2, &p, NULL, NULL, NULL);
    g->x_end = p.x;
    g->y_end = p.y;

    /* REQUIRED point and angle: d_out trimmed downstream support. */
    cnc_clothoid_support_eval(req->turn, req->k_out, d_out, &xr, &yr, &thr);

    res[0] = g->x_end - xr;
    res[1] = g->y_end - yr;
    res[2] = g->theta_end - thr;

    g->k_abs_max = fabs(req->k_in);
    if (fabs(km) > g->k_abs_max)          g->k_abs_max = fabs(km);
    if (fabs(req->k_out) > g->k_abs_max)  g->k_abs_max = fabs(req->k_out);
}

/* Solving a 3×3 by partial pivot Gaussian elimination.
 * The pivot is compared to the SCALE of the matrix and not to an absolute epsilon:
 * the three equations do not have the same unit (mm, mm, rad), therefore a threshold
 * absolute would randomly reject or accept depending on the size of the blend. */
static int joint_solve3(const double A[3][3], const double b[3], double x[3])
{
    double m[3][4], scale = 0.0;
    int i, j, k;

    for (i = 0; i < 3; i++) {
        for (j = 0; j < 3; j++) {
            m[i][j] = A[i][j];
            if (fabs(A[i][j]) > scale)
                scale = fabs(A[i][j]);
        }
        m[i][3] = b[i];
    }
    if (scale <= 0.0)
        return 0;

    for (k = 0; k < 3; k++) {
        int piv = k;
        for (i = k + 1; i < 3; i++)
            if (fabs(m[i][k]) > fabs(m[piv][k]))
                piv = i;
        if (fabs(m[piv][k]) < 1e-13 * scale)
            return 0;               /* degenerate system: no blend */
        if (piv != k) {
            for (j = 0; j < 4; j++) {
                double t = m[k][j];
                m[k][j] = m[piv][j];
                m[piv][j] = t;
            }
        }
        for (i = k + 1; i < 3; i++) {
            double f = m[i][k] / m[k][k];
            for (j = k; j < 4; j++)
                m[i][j] -= f * m[k][j];
        }
    }

    for (i = 2; i >= 0; i--) {
        double s = m[i][3];
        for (j = i + 1; j < 3; j++)
            s -= m[i][j] * x[j];
        x[i] = s / m[i][i];
    }
    return 1;
}

static double joint_res_norm(const double res[3], double ang_weight)
{
    return fabs(res[0]) + fabs(res[1]) + ang_weight * fabs(res[2]);
}

/* Newton damped on (trim_in, trim_out, k_mid), at half-length imposed.
 * Jacobian by finite differences: the residues pass through a quadrature,
 * an analytical derivative would not provide anything more exact and would cost a lot
 * of code.
 *
 * Depreciation (linear search on the norm of the residual) is necessary:
 * the position equations are strongly nonlinear in `k_mid` (they
 * pass through the Fresnel integrals), and a complete Newton step can
 * send the hinge to an absurd curvature from which the iteration does not return.
 *
 * The standard mixes millimeters and radians: the angle is therefore weighted by
 * the half-length of the blend, which brings it down to an arc length. Without this
 * homogenization, linear search would arbitrarily favor one of the
 * two families of constraints depending on the size of the blend. */
static int joint_newton(const cnc_clothoid_joint_req_t *req, double half_len,
                        double v[3], cnc_clothoid_joint_t *g,
                        double ang_weight)
{
    double res[3];
    int it;

    joint_residual(req, half_len, v, res, g);


    for (it = 0; it < CNC_CLOTHOID_JOINT_NEWTON_ITER; it++) {
        double J[3][3], dx[3], vtry[3], rtry[3];
        double n0 = joint_res_norm(res, ang_weight);
        double lam;
        int k, accepted = 0;
        cnc_clothoid_joint_t gt;

        if (fabs(res[0]) < CNC_CLOTHOID_JOINT_POS_TOL &&
            fabs(res[1]) < CNC_CLOTHOID_JOINT_POS_TOL &&
            fabs(res[2]) < CNC_CLOTHOID_JOINT_ANG_TOL)
            return 1;

        for (k = 0; k < 3; k++) {
            double h = 1e-7 * (1.0 + fabs(v[k]));
            int q;

            for (q = 0; q < 3; q++)
                vtry[q] = v[q];
            vtry[k] += h;
            joint_residual(req, half_len, vtry, rtry, &gt);
            J[0][k] = (rtry[0] - res[0]) / h;
            J[1][k] = (rtry[1] - res[1]) / h;
            J[2][k] = (rtry[2] - res[2]) / h;
        }

        if (!joint_solve3(J, res, dx))
            return 0;

        for (lam = 1.0; lam > 1.0 / 64.0; lam *= 0.5) {
            int q;
            for (q = 0; q < 3; q++)
                vtry[q] = v[q] - lam * dx[q];
            joint_residual(req, half_len, vtry, rtry, &gt);
            if (joint_res_norm(rtry, ang_weight) < n0) {
                for (q = 0; q < 3; q++)
                    v[q] = vtry[q];
                res[0] = rtry[0];
                res[1] = rtry[1];
                res[2] = rtry[2];
                *g = gt;
                accepted = 1;
                break;
            }
        }

        if (!accepted)
            return 0;   /* no more direction of descent: we give up */
    }

    joint_residual(req, half_len, v, res, g);
    return (fabs(res[0]) < CNC_CLOTHOID_JOINT_POS_TOL &&
            fabs(res[1]) < CNC_CLOTHOID_JOINT_POS_TOL &&
            fabs(res[2]) < CNC_CLOTHOID_JOINT_ANG_TOL);
}

/* MEASURED deviation of the blend from the programmed path.
 *
 * No closed form is available here: the argument of `fit_corner` (“the
 * closest point on the programmed line is always the projected one")
 * assumes a RECTILINEAR support. With an arc, the deviation can be achieved
 * anywhere on the blend. We therefore sample, and we take for each
 * samples the distance to the CLOSEST of the two supports — this is indeed the
 * definition of the deviation from the programmed path, which is their meeting.
 *
 * --- Why EACH HALF is sampled separately --------------------
 *
 * This detail is not one: it decides the accuracy of the measurement.
 *
 * The deviation is maximum at the HINGE, where the curvature is extreme. Or a
 * uniform scanning of the entire blend in `ns` intervals does not fall on the
 * hinge only if `ns` is even AND the two halves of the same length: with
 * ns = 33, the middle corresponds to i = 16,5 and is never visited.
 *
 * The lack is not trivial, because Y(s) grows as s³ near the start:
 * miss 3 % de the abscissa underestimates the deviation by almost 9%. The solver
 * would then believe to have margin and would make a blend 9 % too large, which
 * WOULD VIOLATE the requested tolerance — exactly what G64 P promises not to
 * do. Sampling half by half ensures that s = len1 is visited. */
static double joint_deviation(const cnc_clothoid_joint_req_t *req,
                              const cnc_clothoid_joint_t *g)
{
    cnc_clothoid_t half[2];
    double dev = 0.0;
    int h, i;
    const int ns = CNC_CLOTHOID_JOINT_SAMPLES;

    if (g->len1 + g->len2 <= 0.0)
        return 0.0;

    joint_mk2d(&half[0], g->x_in, g->y_in, g->theta_in,
               req->k_in, g->sigma1, g->len1);
    joint_mk2d(&half[1], g->x_mid, g->y_mid, g->theta_mid,
               g->k_mid, g->sigma2, g->len2);

    for (h = 0; h < 2; h++) {
        double L = half[h].length;

        if (L <= 0.0)
            continue;

        for (i = 0; i <= ns; i++) {
            double s = L * (double)i / (double)ns;
            cnc_point_t p;
            double d1, d2, d;

            cnc_clothoid_eval(&half[h], s, &p, NULL, NULL, NULL);

            d1 = cnc_clothoid_support_distance(0.0, req->k_in,
                                               -req->len_in, 0.0, p.x, p.y);
            d2 = cnc_clothoid_support_distance(req->turn, req->k_out,
                                               0.0, req->len_out, p.x, p.y);
            d = (d1 < d2) ? d1 : d2;
            if (d > dev)
                dev = d;
        }
    }

    return dev;
}


/* Blend test at a given HALF-LENGTH `half_len` (mm).
 *
 * The scale is the length of each half — directly, without passing through σ.
 * The entire blend therefore measures 2·half_len, and it is this parameter that
 * `cnc_clothoid_fit_joint` sweeps: the larger it is, the more the blend is
 * spread out, so the greater the deviation from the programmed path, the more σ is
 * small (so the higher the passage velocity).
 *
 * --- Primers, and why you need several ----------------------------
 *
 * The hinge is searched around the “flat” value (κ_in+κ_out)/2, then
 * offset by TWO terms of different nature:
 *
 *   turn/L the hinge of a pure right↔right corner (fit_corner: κ_max =
 *             turn/L). It dominates as soon as the tangent is discontinuous.
 *   Δκ the curvature scale of the junction. It is HE who unlocks the
 *             junctions TANGENTS, and it is not optional.
 *
 * The second deserves its explanation, because its absence caused the whole thing to fail.
 * case of inflection. On a tangent junction (turn = 0) the flat value is
 * exactly the point where σ₁ = σ₂: the two halves then form a SINGLE
 * clothoid, the hinge no longer has any geometric effect, and the system
 * becomes overdetermined (3 equations, 2 effective parameters). It is not about
 * of a default of convergence but of an absence of solution IN this
 * subfamily: this is the classic result according to which a simple clothoid
 * only connects two circles if they are “shifted” (the *shift* of the plot
 * railway), while here they are exactly tangent.
 *
 * The solution therefore exists, but it is necessarily ASYMMETRIC: the
 * hinge must come out of the flat gap. The primers shifted by ±Δκ are
 * which allows Newton to reach it. */
static int joint_try(const cnc_clothoid_joint_req_t *req, double half_len,
                     cnc_clothoid_joint_t *out)
{
    double k_mid_flat = 0.5 * (req->k_in + req->k_out);
    double dk = req->k_out - req->k_in;
    double ang_weight = half_len;
    int attempt;
    const int n_guess = 12;

    /* (upstream trim, downstream trim, turn factor/L, Δκ factor) */
    static const double GUESS[12][4] = {
        { 1.00, 1.00,  1.00,  0.00 },
        { 1.00, 1.00,  0.00,  0.50 },
        { 1.00, 1.00,  0.00, -0.50 },
        { 1.00, 1.00,  0.00,  1.00 },
        { 1.00, 1.00,  0.00, -1.00 },
        { 1.30, 1.30,  1.30,  0.00 },
        { 0.70, 0.70,  0.70,  0.00 },
        { 1.00, 1.00,  1.00,  0.50 },
        { 1.00, 1.00,  1.00, -0.50 },
        { 1.00, 1.00,  2.00,  0.00 },
        { 1.00, 1.00, -1.00,  0.00 },
        { 1.60, 0.60,  1.00,  0.50 }
    };

    if (!(half_len > 0.0))
        return 0;

    for (attempt = 0; attempt < n_guess; attempt++) {
        cnc_clothoid_joint_t g;
        double v[3];

        v[0] = GUESS[attempt][0] * half_len;
        v[1] = GUESS[attempt][1] * half_len;
        v[2] = k_mid_flat + GUESS[attempt][2] * (req->turn / half_len)
                          + GUESS[attempt][3] * dk;


        if (!joint_newton(req, half_len, v, &g, ang_weight)) {
            JDBG("L=%.4f try%d: Newton KO\n", half_len, attempt);
            continue;
        }

        /* --- Validation: space, curvature, tolerance ---------------------- */
        if (!(g.trim_in > 0.0) || !(g.trim_out > 0.0)) {
            JDBG("L=%.4f try%d: negative trim (%.4f/%.4f)\n",
                 half_len, attempt, g.trim_in, g.trim_out);
            continue;
        }
        if (g.trim_in > req->trim_in_max || g.trim_out > req->trim_out_max) {
            JDBG("L=%.4f try%d: no space (%.4f>%.4f or %.4f>%.4f)\n",
                 half_len, attempt, g.trim_in, req->trim_in_max,
                 g.trim_out, req->trim_out_max);
            continue;
        }

        /* Shape safeguard: the blend must not roll up. If one half
         * rotates by more than π, the Newton has converged towards a solution which makes
         * a loop — geometrically valid, but absurd like blend (and
         * the measurement of deviation by sampling would lose its meaning). */
        if (fabs(g.k_mid) * half_len > M_PI) {
            JDBG("L=%.4f try%d: winding (|km|*L = %.3f)\n",
                 half_len, attempt, fabs(g.k_mid) * half_len);
            continue;
        }

        g.deviation = joint_deviation(req, &g);
        if (!(g.deviation <= req->tol)) {
            JDBG("L=%.4f try%d: deviation %.5f > tol %.5f\n",
                 half_len, attempt, g.deviation, req->tol);
            continue;
        }

        JDBG("L=%.4f try%d: OK dev=%.5f trims=%.4f/%.4f km=%.6f"
             "sigma=%.6f/%.6f\n",
             half_len, attempt, g.deviation, g.trim_in, g.trim_out, g.k_mid,
             g.sigma1, g.sigma2);

        *out = g;
        return 1;
    }

    return 0;
}


int cnc_clothoid_fit_joint(const cnc_clothoid_joint_req_t *req,
                           cnc_clothoid_joint_t *out)
{
    const double MAX_TURN = CNC_CLOTHOID_MAX_TURN_DEG * M_PI / 180.0;
    cnc_clothoid_joint_t best;
    double dk, l_max, l_ok = 0.0, l_bad = 0.0, l;
    int found = 0, step;

    if (!req || !out)
        return 0;

    memset(out, 0, sizeof(*out));
    memset(&best, 0, sizeof(best));

    if (!(req->tol > 0.0))
        return 0;
    if (!(req->trim_in_max > 0.0) || !(req->trim_out_max > 0.0))
        return 0;
    if (fabs(req->turn) > MAX_TURN)
        return 0;       /* reversal: you do not cross it while driving */

    dk = fabs(req->k_out - req->k_in);
    if (fabs(req->turn) <= CNC_CLOTHOID_MIN_TURN && dk <= CNC_CLOTHOID_MIN_DKAPPA)
        return 0;       /* tangent AND curvature already continuous: nothing to do */

    /* The scale of the blend cannot exceed the available room: the
     * trims are of the same order as its length. */
    l_max = (req->trim_in_max < req->trim_out_max)
          ? req->trim_in_max : req->trim_out_max;
    if (l_max <= CNC_CLOTHOID_MIN_LENGTH)
        return 0;

    /* Sweeping from the LARGER blend to the smallest: the first one that fits
     * in tolerance and in the place is retained. Going in this direction is this
     * which exploits the tolerance granted rather than wasting it. */
    l = l_max;
    for (step = 0; step < 48 && l > CNC_CLOTHOID_MIN_LENGTH; step++) {
        cnc_clothoid_joint_t g;

        if (joint_try(req, l, &g)) {
            best = g;
            l_ok = l;
            found = 1;
            break;
        }
        l_bad = l;
        l /= CNC_CLOTHOID_JOINT_SCALE_STEP;
    }

    if (!found)
        return 0;

    /* Refinement: we go back to the largest scale still admissible,
     * to consume tolerance instead of leaving it on the table. */
    if (l_bad > l_ok) {
        double lo = l_ok, hi = l_bad;
        int it;

        for (it = 0; it < 20; it++) {
            double mid = 0.5 * (lo + hi);
            cnc_clothoid_joint_t g;

            if (joint_try(req, mid, &g)) {
                best = g;
                lo = mid;
            } else {
                hi = mid;
            }
        }
    }

    *out = best;
    return 1;
}


