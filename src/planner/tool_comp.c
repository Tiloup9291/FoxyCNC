/* =============================================================================
 * tool_comp.c — Implementing tool radius compensation (G41/G42)
 *
 * All calculations are done in the local frame (u, v) of the work plane
 * active. As (u, v, n) is a right-handed triad, the “left normal” of
 * direction segment (du, dv) is written always (-dv, du) in this frame,
 * whatever the plane — the same formula is therefore used for G17, G18 and G19.
 * ============================================================================= */
#include "tool_comp.h"
#include "cnc_math.h"

#include <math.h>

int tool_comp_normal(const cnc_point_t *p0, const cnc_point_t *p1,
                     cnc_plane_t plane, cnc_vec3_t *normal)
{
    int au, av, an;
    cnc_plane_axes(plane, &au, &av, &an);

    double du = cnc_point_get(p1, au) - cnc_point_get(p0, au);
    double dv = cnc_point_get(p1, av) - cnc_point_get(p0, av);
    double len = sqrt(du * du + dv * dv);

    normal->x = 0.0;
    normal->y = 0.0;
    normal->z = 0.0;

    if (len < CNC_EPSILON)
        return 0;   /* move purely normal to the plane */

    /* Left normal in (u,v): (-dv, du) / len */
    cnc_vec_set(normal, au, -dv / len);
    cnc_vec_set(normal, av,  du / len);
    cnc_vec_set(normal, an,  0.0);

    return 1;
}

void tool_comp_offset_line(const cnc_point_t *p0, const cnc_point_t *p1,
                           double radius, comp_dir_t dir, cnc_plane_t plane,
                           cnc_point_t *out)
{
    cnc_vec3_t n;

    *out = *p0;

    if (!tool_comp_normal(p0, p1, plane, &n))
        return;   /* no normal: no offset possible */

    /* G41 (left): offset +n, G42 (right): offset -n */
    double sign = (dir == COMP_LEFT) ? 1.0 : -1.0;

    out->x = p0->x + sign * radius * n.x;
    out->y = p0->y + sign * radius * n.y;
    out->z = p0->z + sign * radius * n.z;
}

int tool_comp_intersect(const cnc_point_t *a0, const cnc_point_t *a1,
                        const cnc_point_t *b0, const cnc_point_t *b1,
                        double radius, comp_dir_t dir, cnc_plane_t plane,
                        cnc_point_t *out)
{
    int au, av, an;
    cnc_plane_axes(plane, &au, &av, &an);

    cnc_vec3_t na, nb;
    if (!tool_comp_normal(a0, a1, plane, &na))
        return 0;
    if (!tool_comp_normal(b0, b1, plane, &nb))
        return 0;

    double sign = (dir == COMP_LEFT) ? 1.0 : -1.0;

    /* Offset ends, expressed in the plane (u,v) */
    double a0u = cnc_point_get(a0, au) + sign * radius * cnc_vec_get(&na, au);
    double a0v = cnc_point_get(a0, av) + sign * radius * cnc_vec_get(&na, av);
    double a1u = cnc_point_get(a1, au) + sign * radius * cnc_vec_get(&na, au);
    double a1v = cnc_point_get(a1, av) + sign * radius * cnc_vec_get(&na, av);

    double b0u = cnc_point_get(b0, au) + sign * radius * cnc_vec_get(&nb, au);
    double b0v = cnc_point_get(b0, av) + sign * radius * cnc_vec_get(&nb, av);
    double b1u = cnc_point_get(b1, au) + sign * radius * cnc_vec_get(&nb, au);
    double b1v = cnc_point_get(b1, av) + sign * radius * cnc_vec_get(&nb, av);

    /* Intersection of the two lines in (u,v) */
    double du1 = a1u - a0u, dv1 = a1v - a0v;
    double du2 = b1u - b0u, dv2 = b1v - b0v;

    double denom = du1 * dv2 - dv1 * du2;
    if (fabs(denom) < CNC_EPSILON)
        return 0;   /* parallel segments */

    double t = ((b0u - a0u) * dv2 - (b0v - a0v) * du2) / denom;

    *out = *a0;
    cnc_point_set(out, au, a0u + t * du1);
    cnc_point_set(out, av, a0v + t * dv1);
    /* The normal component follows that of segment A */
    cnc_point_set(out, an,
                  cnc_point_get(a0, an)
                  + t * (cnc_point_get(a1, an) - cnc_point_get(a0, an)));

    return 1;
}

int tool_comp_arc_radius(double radius, double tool_r, comp_dir_t dir,
                         int arc_dir, double *out)
{
    if (!out || radius <= 0.0)
        return 0;

    /* G41 (tool on the left) on a clockwise arc (G2): the tool is on the side
     * interior → reduced radius. The other combinations are deduced by
     * symmetry of the sign. */
    double s = (dir == COMP_LEFT) ? 1.0 : -1.0;
    double t = (arc_dir > 0) ? -1.0 : 1.0;

    double r = radius + s * t * tool_r;
    if (r <= CNC_EPSILON)
        return 0;   /* the tool is wider than the arc: impossible */

    *out = r;
    return 1;
}
