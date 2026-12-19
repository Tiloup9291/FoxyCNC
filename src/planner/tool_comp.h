/* =============================================================================
 * tool_comp.h — Tool radius compensation (G41/G42)
 * Independent module: only includes common/.
 *
 * The compensation applies in the active WORK PLANE (G17/G18/G19).
 * All functions therefore take the plane as a parameter: the offset is
 * calculated in the local frame (u, v) of this plane, and the normal component
 * remains unchanged. See cnc_types.h for the (u, v, n) convention.
 * ============================================================================= */
#ifndef TOOL_COMP_H
#define TOOL_COMP_H

#include "cnc_build_config.h"

#if defined(CNC_HAVE_PLANNER)

#include "cnc_types.h"
#include "cnc_config.h"

/* Clearing direction */
typedef enum {
    COMP_OFF = 0,   /* G40: cancel */
    COMP_LEFT,      /* G41: tool to the left of the path */
    COMP_RIGHT      /* G42: tool to the right of the path */
} comp_dir_t;

/* Unit normal to the left of the segment p0→p1, in the `plane` plane.
 * Returns 1 if the normal is defined, 0 if the segment is of zero length
 * in this plane (movement purely normal to the plane). */
int tool_comp_normal(const cnc_point_t *p0, const cnc_point_t *p1,
                     cnc_plane_t plane, cnc_vec3_t *normal);

/* Calculates the offset point of a linear segment.
 *
 * Settings:
 *   p0, p1: start and end points of the segment (mm)
 *   radius: tool radius (mm)
 *   dir: compensation direction (left/right)
 *   plane: active work plane
 *   out: offset point, corresponding to p0 (mm)
 */
void tool_comp_offset_line(const cnc_point_t *p0, const cnc_point_t *p1,
                           double radius, comp_dir_t dir, cnc_plane_t plane,
                           cnc_point_t *out);

/* Calculates the intersection point of two offset segments.
 * Returns 1 if intersection found, 0 otherwise (parallel segments).
 *
 * Settings:
 *   a0, a1: segment A (mm)
 *   b0, b1: segment B (mm)
 *   radius: tool radius (mm)
 *   dir: compensation direction
 *   plane: active work plane
 *   out: intersection point (mm)
 */
int tool_comp_intersect(const cnc_point_t *a0, const cnc_point_t *a1,
                        const cnc_point_t *b0, const cnc_point_t *b1,
                        double radius, comp_dir_t dir, cnc_plane_t plane,
                        cnc_point_t *out);

/* Compensated radius of an arc.
 *
 * The center of the arc does not move: it is the radius which is adjusted according to whether
 * the tool is on the convex or concave side.
 *
 * Settings:
 *   radius: radius of the programmed arc (mm)
 *   tool_r: tool radius (mm)
 *   dir: compensation direction
 *   arc_dir: +1 = G2 (clockwise), -1 = G3 (counterclockwise)
 *   out: compensated radius (mm)
 * Returns 1 if the compensated radius is valid (> 0), 0 otherwise.
 */
int tool_comp_arc_radius(double radius, double tool_r, comp_dir_t dir,
                         int arc_dir, double *out);

#endif /* CNC_HAVE_PLANNER */

#endif /* TOOL_COMP_H */
