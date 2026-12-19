/* =============================================================================
 * cnc_types.h — Shared base types
 * Always included (independent of selected modules).
 * ============================================================================= */
#ifndef CNC_TYPES_H
#define CNC_TYPES_H

/* Axis index (allows indexed access to components) */
enum {
    CNC_AXIS_X = 0,
    CNC_AXIS_Y = 1,
    CNC_AXIS_Z = 2,
    CNC_AXIS_COUNT = 3
};

/* Work plane of arcs (G17/G18/G19).
 *
 * Each plane corresponds to a right-handed triad (u, v, n):
 *
 *   CNC_PLANE_XY (G17): u = X, v = Y, n = Z (X × Y = Z)
 *   CNC_PLANE_ZX (G18): u = Z, v = X, n = Y (Z × X = Y)
 *   CNC_PLANE_YZ (G19): u = Y, v = Z, n = X (Y × Z = X)
 *
 * The three triples being right-handed, a single rule is sufficient for all
 * planes: G2 (clockwise seen from +n) = DECREASING angle in (u,v),
 * G3 (counterclockwise) = INCREASING angle.
 *
 * Please note: the ISO standard names the G18 plane “ZX” and not “XZ”.
 * Reading the axes in the order X then Z would reverse the direction of rotation;
 * This is the classic error that the above convention avoids by construction.
 */
typedef enum {
    CNC_PLANE_XY = 0,   /* G17 */
    CNC_PLANE_ZX = 1,   /* G18 */
    CNC_PLANE_YZ = 2    /* G19 */
} cnc_plane_t;

/* 3D point (position) */
typedef struct {
    double x;
    double y;
    double z;
} cnc_point_t;

/* 3D vector (velocity, acceleration, jerk) */
typedef struct {
    double x;
    double y;
    double z;
} cnc_vec3_t;

#endif /* CNC_TYPES_H */
