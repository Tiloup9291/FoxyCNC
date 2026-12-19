/* =============================================================================
 * cnc_math.c — Implementation of 3D vector math
 * ============================================================================= */
#include "cnc_math.h"
#include "cnc_config.h"

#include <math.h>

double cnc_vec_norm(const cnc_vec3_t *v)
{
    return sqrt(v->x * v->x + v->y * v->y + v->z * v->z);
}

double cnc_point_norm(const cnc_point_t *p)
{
    return sqrt(p->x * p->x + p->y * p->y + p->z * p->z);
}

double cnc_point_distance(const cnc_point_t *a, const cnc_point_t *b)
{
    double dx = b->x - a->x;
    double dy = b->y - a->y;
    double dz = b->z - a->z;
    return sqrt(dx * dx + dy * dy + dz * dz);
}

double cnc_vec_dot(const cnc_vec3_t *a, const cnc_vec3_t *b)
{
    return a->x * b->x + a->y * b->y + a->z * b->z;
}

void cnc_vec_cross(const cnc_vec3_t *a, const cnc_vec3_t *b, cnc_vec3_t *out)
{
    out->x = a->y * b->z - a->z * b->y;
    out->y = a->z * b->x - a->x * b->z;
    out->z = a->x * b->y - a->y * b->x;
}

void cnc_vec_add(const cnc_vec3_t *a, const cnc_vec3_t *b, cnc_vec3_t *out)
{
    out->x = a->x + b->x;
    out->y = a->y + b->y;
    out->z = a->z + b->z;
}

void cnc_vec_sub(const cnc_vec3_t *a, const cnc_vec3_t *b, cnc_vec3_t *out)
{
    out->x = a->x - b->x;
    out->y = a->y - b->y;
    out->z = a->z - b->z;
}

void cnc_vec_scale(const cnc_vec3_t *a, double s, cnc_vec3_t *out)
{
    out->x = a->x * s;
    out->y = a->y * s;
    out->z = a->z * s;
}

void cnc_point_sub(const cnc_point_t *a, const cnc_point_t *b, cnc_vec3_t *out)
{
    out->x = a->x - b->x;
    out->y = a->y - b->y;
    out->z = a->z - b->z;
}

void cnc_point_add_vec(const cnc_point_t *p, const cnc_vec3_t *v, cnc_point_t *out)
{
    out->x = p->x + v->x;
    out->y = p->y + v->y;
    out->z = p->z + v->z;
}

int cnc_vec_normalize(const cnc_vec3_t *v, cnc_vec3_t *out)
{
    double n = cnc_vec_norm(v);
    if (n < CNC_EPSILON)
        return 0;
    cnc_vec_scale(v, 1.0 / n, out);
    return 1;
}

double cnc_vec_angle(const cnc_vec3_t *a, const cnc_vec3_t *b)
{
    double na = cnc_vec_norm(a);
    double nb = cnc_vec_norm(b);
    if (na < CNC_EPSILON || nb < CNC_EPSILON)
        return 0.0;
    double cos_theta = cnc_vec_dot(a, b) / (na * nb);
    if (cos_theta > 1.0) cos_theta = 1.0;
    if (cos_theta < -1.0) cos_theta = -1.0;
    return acos(cos_theta);
}

/* --- Indexed access to components -------------------------------------------- */

double cnc_vec_get(const cnc_vec3_t *v, int axis)
{
    switch (axis) {
        case CNC_AXIS_X: return v->x;
        case CNC_AXIS_Y: return v->y;
        case CNC_AXIS_Z: return v->z;
        default:         return 0.0;
    }
}

void cnc_vec_set(cnc_vec3_t *v, int axis, double value)
{
    switch (axis) {
        case CNC_AXIS_X: v->x = value; break;
        case CNC_AXIS_Y: v->y = value; break;
        case CNC_AXIS_Z: v->z = value; break;
        default: break;
    }
}

double cnc_point_get(const cnc_point_t *p, int axis)
{
    switch (axis) {
        case CNC_AXIS_X: return p->x;
        case CNC_AXIS_Y: return p->y;
        case CNC_AXIS_Z: return p->z;
        default:         return 0.0;
    }
}

void cnc_point_set(cnc_point_t *p, int axis, double value)
{
    switch (axis) {
        case CNC_AXIS_X: p->x = value; break;
        case CNC_AXIS_Y: p->y = value; break;
        case CNC_AXIS_Z: p->z = value; break;
        default: break;
    }
}

void cnc_plane_axes(cnc_plane_t plane, int *u, int *v, int *n)
{
    int au, av, an;

    switch (plane) {
        case CNC_PLANE_ZX:  /* G18: ZX plane, normal +Y (Z × X = Y) */
            au = CNC_AXIS_Z; av = CNC_AXIS_X; an = CNC_AXIS_Y;
            break;
        case CNC_PLANE_YZ:  /* G19: YZ plane, normal +X (Y × Z = X) */
            au = CNC_AXIS_Y; av = CNC_AXIS_Z; an = CNC_AXIS_X;
            break;
        case CNC_PLANE_XY:  /* G17: XY plane, normal +Z (X × Y = Z) */
        default:
            au = CNC_AXIS_X; av = CNC_AXIS_Y; an = CNC_AXIS_Z;
            break;
    }

    if (u) *u = au;
    if (v) *v = av;
    if (n) *n = an;
}
