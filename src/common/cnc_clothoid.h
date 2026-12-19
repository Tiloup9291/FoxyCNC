/* =============================================================================
 * cnc_clothoid.h — Geometry of the clothoid (Cornu spiral)
 * Always included (independent of selected modules).
 *
 * The clothoid is the curve whose CURVATURE VARYS LINEARLY with
 * arc length:
 *
 *     κ(s) = κ₀ + σ·s σ = dκ/ds (1/mm²)
 *     θ(s) = κ₀·s + σ·s²/2 (tangent angle, θ(0) = 0)
 *
 * This is exactly what is needed to blend two paths including the
 * curvature is discontinuous: instead of a normal acceleration step
 * (a⃗ₙ = v²·κ⃗), the clothoid causes the curvature to rise PROGRESSIVELY, so
 * acceleration too. The speed of passage no longer needs to be restricted
 * by `a_jump_max`.
 *
 * --- Why this file is in common/ ------------------------------------
 * The planner needs it (tangent and curvature at the ends, sizing
 * of a blend) and the interpolator too (position and derivatives at time t).
 * The two modules do not include each other: the geometry must therefore
 * live in common/. This file remains PURE geometry — it does not include
 * cnc_segment.h nor any module header.
 *
 * --- Frame local ------------------------------------------------------------
 * The curve is plane, but its plane is ANY in space (it is the one
 * defined by the two tangents of the corner to blend, not necessarily
 * G17/G18/G19). It is therefore described by an orthonormal local frame:
 *
 *     p(s) = origin + X(s)·e₁ + Y(s)·e₂
 *     X(s) = ∫₀ˢ cos θ(t) dt Y(s) = ∫₀ˢ sin θ(t) dt
 *
 * `e₁` is the unit tangent in s = 0 and `e₂` the unit normal in the
 * plane of the curve. The SIGN of κ₀ and σ is relative to this frame: κ > 0
 * means that the curve turns from e₁ to e₂.
 *
 * --- What is exact, what is quadratured ---------------------------------
 * Only POSITION requires an integral (Fresnel integrals do not have
 * of elementary closed form). All DERIVATIVES with respect to s are
 * analytical:
 *
 *     T⃗ = dp/ds = cos θ·e₁ + sin θ·e₂ (unitary by construction)
 *     N⃗ = −sin θ·e₁ + cos θ·e₂ (normal, T⃗ × N⃗ constant)
 *     d²p/ds² = κ(s)·N⃗
 *     d³p/ds³ = σ·N⃗ − κ(s)²·T⃗
 *
 * Reported in the chain derivation formulas of the interpolator
 * (p'' = P1·a + P2·v², p''' = P1·j + 3·P2·a·v + P3·v³), they give
 *
 *     |a⃗|² = a² + (κv²)²
 *     j⃗ = (j − κ²v³)·T⃗ + (3κav + σv³)·N⃗
 *
 * The term `σ·v³` is SPECIAL to the clothoid: it is the jerk produced by the
 * variation of curvature itself. It imposes an additional hard bound
 * v ≤ (j_max/σ)^⅓: the shorter the blend, the greater σ, the greater the
 * passage velocity falls. Ignoring it would be like planning with a jerk
 * and replay another one — the trap documented in the README.
 *
 * The position is calculated by Gauss-Legendre quadrature at
 * CNC_CLOTHOID_GL_NODES nodes. This choice is dictated by real time:
 * evaluation is STATELESS and deterministic, so `cnc_clothoid_eval(cl, s)`
 * always returns exactly the same value for the same s (random access,
 * no error accumulation, re-entrant, no allocation).
 * ============================================================================= */
#ifndef CNC_CLOTHOID_H
#define CNC_CLOTHOID_H

#include "cnc_types.h"
#include "cnc_config.h"

/* Clothoid described in its local frame. */
typedef struct {
    cnc_point_t origin;     /* p(0) — start point (mm) */
    cnc_vec3_t e1;          /* Unit tangent in s = 0 */
    cnc_vec3_t e2;          /* Unit normal in the plane of the curve */
    double k0;              /* Curvature in s = SIGNED 0, in (e₁,e₂) (1/mm) */
    double sigma;           /* dκ/ds, SIGNED (1/mm²) */
    double length;          /* Curvilinear length (mm) */
} cnc_clothoid_t;

/* Sizing a corner blend by SYMMETRICAL PAIR of spirals.
 * The pair measures 2·`length`: the first half increases the curvature of 0
 * to `k_max`, the second brings it back to 0. */
typedef struct {
    double length;      /* Length of EACH clothoid (mm) — pair = 2 length */
    double k_max;       /* Curvature in the middle of the blend (1/mm) */
    double sigma;       /* |dκ/ds| of the two spirals (1/mm²) */
    double trim;        /* Trim to apply along EACH tangent,
                         * measured from the top of the corner (mm) */
    double deviation;   /* Maximum deviation from the PROGRAMMED path (mm),
                         * in the sense ISO of G64 P. Reached exactly in the middle
                         * of the blend. See cnc_clothoid_fit_corner. */
    double vertex_dist; /* Distance from the top of the corner to the middle of the blend (mm)
                         * = deviation / cos(turn/2). Informed as
                         * geometric; this is NOT the criterion of tolerance. */
} cnc_clothoid_corner_t;


/* --- Scalar quantities ---------------------------------------------------- */

/* Angle of the tangent to the abscissa s (rad), relative to e₁ */
double cnc_clothoid_theta(const cnc_clothoid_t *cl, double s);

/* Curvature signed at the abscissa s (1/mm) */
double cnc_clothoid_curvature(const cnc_clothoid_t *cl, double s);

/* Larger |κ| encountered on [0, length] (1/mm).
 * κ being AFFINE in s, the maximum is reached at one of the two ends:
 * so there is nothing to sample. */
double cnc_clothoid_max_curvature(const cnc_clothoid_t *cl);

/* --- Evaluation ------------------------------------------------------------
 * Returns the position and derivatives with respect to arc length s.
 * All output pointers are optional (NULL = do not calculate);
 * the position is the only one to cost a quadrature.
 * `s` is bounded in [0, length]. */
void cnc_clothoid_eval(const cnc_clothoid_t *cl, double s,
                       cnc_point_t *pos,
                       cnc_vec3_t *P1, cnc_vec3_t *P2, cnc_vec3_t *P3);

/* Unit tangent (dp/ds) at abscissa s — shortened without quadrature */
void cnc_clothoid_tangent(const cnc_clothoid_t *cl, double s, cnc_vec3_t *out);

/* Curvature vector κ⃗ = κ(s)·N⃗ at abscissa s (1/mm) — without quadrature.
 * It is this vector which determines the normal acceleration a⃗ₙ = v²·κ⃗, and therefore
 * the acceleration jump at a junction. */
void cnc_clothoid_curvature_vector(const cnc_clothoid_t *cl, double s,
                                   cnc_vec3_t *out);

/* --- Normalized Fresnel integrals --------------------------------------
 *
 *     Cx(φ) = ∫₀¹ cos(φ·u²) du Cy(φ) = ∫₀¹ sin(φ·u²) du
 *
 * For a clothoid starting from κ = 0 and rotating by φ over a length L
 * (so θ(s) = φ·(s/L)²), the arrival point is, in the local frame,
 * X = L·Cx(φ) and Y = L·Cy(φ): the entire dimensioning of a blend is expressed
 * with these two functions. */
void cnc_clothoid_fresnel_cxy(double phi, double *cx, double *cy);

/* --- Frame from a corner -------------------------------------------------------
 *
 * Constructs the frame (e₁, e₂) of the blend from the two tangents of the corner
 * and returns the TURN ANGLE in [0, π] (0 = collinear, π = reversal),
 * or a negative value if the corner does not define a plane (tangents
 * collinear or null) — in which case there is nothing to blend.
 *
 * `e₁` is the normalized incoming tangent and `e₂` the component of the tangent
 * OUTPUT orthogonal to `e₁`, normalized: this is the side towards which we turn.
 * The plane of the blend is therefore that of the corner itself, without any reference to the
 * work plane G17/G18/G19 — any 3D corner is treated by the same
 * code.
 *
 * The angle is calculated by `atan2(|perp|, dot)` and not by `acos(dot)`: for a
 * corner almost collinear, `dot` is worth 1 − ε²/2 and `acos` loses half of its
 * significant figures. But these are exactly the corners where the sizing
 * of the blend (L ∝ 1/Cy(α/2) ≈ 6/α) is the most sensitive. */
double cnc_clothoid_corner_frame(const cnc_vec3_t *t_in, const cnc_vec3_t *t_out,
                                 cnc_vec3_t *e1, cnc_vec3_t *e2);

/* --- Sizing a corner blend -----------------------------------
 *
 * TURN corner corner `turn` (rad, 0 = collinear, π = reversal) between
 * two straight lines, to blend deviating at most `tol` mm from the path
 * PROGRAMMED (ISO semantics of G64 P).
 *
 * In local frame (start of the blend at the origin, e₁ = incoming tangent), the
 * pair is symmetrical with respect to the axis which passes through the vertex V of the corner
 * and which is PERPENDICULAR to the tangent in the middle M of the blend (the reflection
 * exchanges the two spirals and returns this tangent). By setting φ = turn/2
 * the angle rotated by each half, M = (X, Y) = L·(Cx(φ), Cy(φ)) and it comes
 * immediately, without any digital search:
 *
 *     tangential trim T = X + Y tan φ (T > X, vertex is AFTER M)
 *     distance to vertex |VM| = Y / cos φ
 *     deviation from the programmed path = Y ← the criterion of G64 P
 *
 * The last point deserves demonstration, because it is he who fixes L.
 * On the first half, Y(s) increases (θ ∈ [0,φ] ⊂ [0,π/2[ therefore sin θ >= 0) and
 * X(s) <= X < T: the closest point on the programmed line AV is therefore
 * always the projected (X(s), 0), at distance Y(s). The deviation therefore increases
 * strictly along the blend and reaches its MAXIMUM in the middle M, where it is worth
 * exactly Y — the second half being symmetrical. Hence
 *
 *     L = tol / Cy(φ), κ_max = turn/L, σ = turn/L².
 *
 * Use |VM| instead of Y would be correct but unnecessarily conservative
 * (by a factor 1/cos φ, i.e. ×1,4 to 90° and ×11 to 170°): the blend would be
 * tighter than requested, therefore σ greater, therefore the passage velocity greater
 * bass. Might as well respect the tolerance exactly.
 *
 * `t_avail` limits the trim T: this is the length actually available on
 * each of the two neighboring lines. If tolerance would require a blend
 * too large, L is clipped — the blend is then tighter than `tol`, never
 * wider.
 *
 * Returns 1 if an exploitable blend has been dimensioned, 0 otherwise (corner
 * quasi-collinear, reversal beyond CNC_CLOTHOID_MAX_TURN_DEG,
 * tolerance or zero room, length under CNC_CLOTHOID_MIN_LENGTH). A 0 is not
 * not an error: it means “keep the exact corner”, which remains always
 * correct — only slower.
 */

int cnc_clothoid_fit_corner(double turn, double tol, double t_avail,
                            cnc_clothoid_corner_t *out);

/* --- GENERAL junction blend (phases 2 and 3) -----------------------------
 *
 * `cnc_clothoid_fit_corner` above only knows how to blend a corner between two
 * STRAIGHTS: the curvature is 0 on both sides, the pair is symmetrical and
 * everything closes with Fresnel integrals alone. As soon as an ARC is
 * involved, three things change:
 *
 *   1. the curvature at the ends is no longer zero (κ_in, κ_out imposed);
 *   2. trims an arc ROTATES its tangent (by an angle d/r), while
 *      trimming a line changes nothing — the trims and lengths of the
 *      blend therefore become coupled;
 *   3. the discontinuity can be purely CURVATURE (tangent junction:
 *      right↔arc, arc↔arc, inflection G2↔G3), case the turn angle does not
 *      not described at all.
 *
 * --- What the blend must satisfy ---------------------------------------
 * We work in the plane of the junction, origin at SUMMIT V, `e₁` = tangent
 * INPUT in V. The two supports (straight or arc) have a CONSTANT curvature
 * signed κ_in and κ_out, and the tangent rotates by `turn` crossing V.
 *
 * We remove `trim_in` upstream and `trim_out` downstream, and we insert a PAIR of
 * clothoids κ_in → κ_mid → κ_out. At both ends, position, tangent AND
 * curvature must stick to the trimmed supports:
 *
 *     position: 2 equations
 *     tangent: 1 equation
 *     curvature: imposed by construction (κ₀ = κ_in, κ(L) = κ_out)
 *
 * i.e. 3 equations for unknown 3 (`trim_in`, `trim_out`, `k_mid`) once
 * fixed |dκ/ds| = σ, common to both halves. This choice of common σ is what
 * makes the system square; it restores EXACTLY the symmetrical pair of
 * `fit_corner` when κ_in = κ_out = 0 (then k_mid = ±√(σ·turn),
 * len1 = len2 = √(turn/σ) and σ = turn/L², the closed formula).
 *
 * --- Why a digital resolution here, and not there ------------------------
 * The position equations contain the Fresnel integrals of TWO
 * clothoids whose lengths depend on the unknown `k_mid`: there does not exist
 * no closed form. The system is solved by Newton (Jacobian by
 * finite differences), σ serving as a swept scale parameter to exploit
 * tolerance at best.
 *
 * It's PLANNING calculation, not a tick: the real-time evaluation of the
 * blend remains the stateless quadrature of `cnc_clothoid_eval`. The solver does not
 * never runs in the RT thread.
 *
 * The deviation from the programmed path also does not have a closed form (the
 * demonstration of `fit_corner` — “the projected is always the most
 * close" — falls as soon as a support is curved): it is MEASURED by
 * sampling of the blend against the two supports.
 * --------------------------------------------------------------------------- */

/* Blend request. All quantities are expressed in the frame plane
 * (e₁, e₂) of the junction, origin at the vertex, `e₁` = incoming tangent. The
 * SIGNS of `k_in`, `k_out` and `turn` are relative to this frame (positive =
 * turns from e₁ to e₂). */
typedef struct {
    double k_in;          /* Signed curvature of the INCOMING support (1/mm) */
    double k_out;         /* Signed curvature of the OUTCOMING support (1/mm) */
    double turn;          /* Turn SIGNED from tangent to vertex (rad) */
    double len_in;        /* Length of incoming support upstream of the top (mm) */
    double len_out;       /* Length of support exiting downstream of the top (mm) */
    double trim_in_max;   /* Maximum trim allowed upstream (mm) */
    double trim_out_max;  /* Maximum trim allowed downstream (mm) */
    double tol;           /* Deviation maximum allowed (G64 P, mm) */
} cnc_clothoid_joint_req_t;

/* Blend sized. The coordinates (x, y) and angles θ are in the
 * frame plane of the junction: the planner just has to transpose them into 3D. */
typedef struct {
    double trim_in;       /* Effective trim upstream (mm) */
    double trim_out;      /* Effective trim downstream (mm) */
    double k_mid;         /* Curvature signed at the hinge of the two halves */
    double sigma;         /* |dκ/ds| common to both halves (1/mm²) */
    double sigma1;        /* dκ/ds SIGNED of the first half */
    double sigma2;        /* dκ/ds SIGNED from the second half */
    double len1, len2;    /* Lengths of the two spirals (mm) */
    double theta_in;      /* Angle of tangent to START of the blend (rad) */
    double theta_mid;     /* Angle of tangent to the hinge (rad) */
    double theta_end;     /* Tangent angle at the END of the blend (rad) */
    double x_in, y_in;    /* Blend start, frame plane (mm) */
    double x_mid, y_mid;  /* Hinge */
    double x_end, y_end;  /* END */
    double deviation;     /* Deviation MEASURED at the programmed path (mm) */
    double k_abs_max;     /* max |κ| on the blend (1/mm) */
} cnc_clothoid_joint_t;

/* Size the blend. Returns 1 on success, 0 otherwise — and 0 is not
 * never an error: it means “keep the exact junction”, which remains
 * correct (only slower, the speed of passage remaining restricted by
 * `blend_velocity` and `a_jump_max`).
 *
 * Possible refusals: nothing to blend (tangent AND curvature already continuous),
 * reversal beyond CNC_CLOTHOID_MAX_TURN_DEG, tolerance or place
 * zero, Newton not converged, trims outside the requested limits, length
 * of one of the two halves under CNC_CLOTHOID_MIN_LENGTH. */
int cnc_clothoid_fit_joint(const cnc_clothoid_joint_req_t *req,
                           cnc_clothoid_joint_t *out);

/* --- Constant curvature support (straight or arc), in frame plane ------------
 *
 * Position and tangent angle of a CONSTANT curvature support `k` passing
 * by ORIGIN with tangent angle `th0`, arc length `u`
 * (negative = upstream of the origin):
 *
 *     x(u) = ∫₀ᵘ cos(th0 + k·t) dt y(u) = ∫₀ᵘ sin(th0 + k·t) dt
 *
 * A single formula for the line (k = 0) and the arc (k ≠ 0): the transition to
 * limit is ensured by a series expansion when |k·u| is small, which
 * avoids the catastrophic cancellation of (sin(th0+ku) − sin th0)/k.
 *
 * Exposed because it is the common brick for sizing the blend and
 * the measurement of deviation, and because it can be tested alone. */
void cnc_clothoid_support_eval(double th0, double k, double u,
                               double *x, double *y, double *theta);

/* Distance of a point (qx, qy) to the support above, restricted to
 * u ∈ [u_lo, u_hi]. Exact (analytical projection on the line or the circle,
 * then clipping at the ends). It is she who measures the deviation of the blend from the
 * programmed path, in the sense ISO of G64 P. */
double cnc_clothoid_support_distance(double th0, double k,
                                     double u_lo, double u_hi,
                                     double qx, double qy);

#endif /* CNC_CLOTHOID_H */

