/* =============================================================================
 * cnc_math.h — 3D Vector Math
 * Always included (independent of selected modules).
 * ============================================================================= */
#ifndef CNC_MATH_H
#define CNC_MATH_H

#include "cnc_types.h"

/* Euclidean norm of a vector */
double cnc_vec_norm(const cnc_vec3_t *v);

/* Euclidean norm of a point (distance from the origin) */
double cnc_point_norm(const cnc_point_t *p);

/* Distance between two points */
double cnc_point_distance(const cnc_point_t *a, const cnc_point_t *b);

/* Dot product of two vectors */
double cnc_vec_dot(const cnc_vec3_t *a, const cnc_vec3_t *b);

/* Cross product of two vectors */
void cnc_vec_cross(const cnc_vec3_t *a, const cnc_vec3_t *b, cnc_vec3_t *out);

/* Addition of two vectors */
void cnc_vec_add(const cnc_vec3_t *a, const cnc_vec3_t *b, cnc_vec3_t *out);

/* Subtraction of two vectors */
void cnc_vec_sub(const cnc_vec3_t *a, const cnc_vec3_t *b, cnc_vec3_t *out);

/* Multiplication of a vector by a scalar */
void cnc_vec_scale(const cnc_vec3_t *a, double s, cnc_vec3_t *out);

/* Subtraction of two points (result = vector) */
void cnc_point_sub(const cnc_point_t *a, const cnc_point_t *b, cnc_vec3_t *out);

/* Addition of a point and a vector (result = point) */
void cnc_point_add_vec(const cnc_point_t *p, const cnc_vec3_t *v, cnc_point_t *out);

/* Normalization of a vector (returns 0 if norm zero) */
int cnc_vec_normalize(const cnc_vec3_t *v, cnc_vec3_t *out);

/* Angle between two vectors (radians) */
double cnc_vec_angle(const cnc_vec3_t *a, const cnc_vec3_t *b);

/* --- Indexed access to components --------------------------------------------
 * Allows you to write a geometric algorithm independent of the work plane
 * (G17/G18/G19) without wiring x/y/z. `axis` is CNC_AXIS_X/Y/Z. */

double cnc_vec_get(const cnc_vec3_t *v, int axis);
void   cnc_vec_set(cnc_vec3_t *v, int axis, double value);

double cnc_point_get(const cnc_point_t *p, int axis);
void   cnc_point_set(cnc_point_t *p, int axis, double value);

/* Returns the axis indices (u, v, n) of the right-handed triad associated with the plane.
 * See cnc_types.h for convention. Any invalid value falls to G17. */
void cnc_plane_axes(cnc_plane_t plane, int *u, int *v, int *n);

#endif /* CNC_MATH_H */