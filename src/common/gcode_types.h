/* =============================================================================
 * gcode_types.h — Exchange types parser ↔ planner
 * Included only if CNC_HAVE_PARSER or CNC_HAVE_PLANNER is defined.
 * ============================================================================= */
#ifndef GCODE_TYPES_H
#define GCODE_TYPES_H

#include "cnc_build_config.h"

#if defined(CNC_HAVE_PARSER) || defined(CNC_HAVE_PLANNER)

#include "cnc_types.h"

/* G commands supported */
typedef enum {
    GCODE_G0 = 0,   /* Fast move */
    GCODE_G1,       /* Linear interpolation */
    GCODE_G2,       /* Arc clockwise */
    GCODE_G3,       /* Arc counterclockwise */
    GCODE_G4,       /* Break (dwell) */
    GCODE_G17,      /* Work plane XY */
    GCODE_G18,      /* Work plane ZX */
    GCODE_G19,      /* Work plane YZ */
    GCODE_G90,      /* Absolute positioning */
    GCODE_G91,      /* Relative positioning */
    GCODE_G40,      /* Cancellation compensation */
    GCODE_G41,      /* Left compensation */
    GCODE_G42,      /* Right compensation */
    GCODE_G61,      /* Exact stop */
    GCODE_G64,      /* Path blending */
    GCODE_UNKNOWN
} gcode_cmd_t;

/* Arguments of a G-code block */
typedef struct {
    int has_x, has_y, has_z;      /* Contact details present */
    int has_f, has_e, has_p;      /* Feedrate, acceleration, parameter */
    int has_i, has_j, has_k;      /* Arc center (relative) */
    int has_r;                    /* Arc radius */
    double x, y, z;               /* Coordinates (mm) */
    double f;                     /* Feed rate (mm/s) */
    double e;                     /* Acceleration (mm/s²) */
    double p;                     /* Parameter (e.g.: pause duration G4 in s) */
    double i, j, k;               /* Relative arc center (mm) */
    double r;                     /* Arc radius (mm) */
} gcode_args_t;

/* Complete G-code block */
typedef struct {
    gcode_cmd_t cmd;              /* Main command */
    gcode_cmd_t mode;             /* Mode (G17/G18/G19/G90/G91/G40/G41/G42/
                                   * G61/G64) or GCODE_UNKNOWN */
    gcode_args_t args;            /* Arguments */
    int line_number;              /* Source line number */
} gcode_block_t;

#endif /* CNC_HAVE_PARSER || CNC_HAVE_PLANNER */

#endif /* GCODE_TYPES_H */