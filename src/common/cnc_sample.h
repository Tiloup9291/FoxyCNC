/* =============================================================================
 * cnc_sample.h — Interpolator output sample
 * Included only if CNC_HAVE_INTERPOLATOR is set.
 * ============================================================================= */
#ifndef CNC_SAMPLE_H
#define CNC_SAMPLE_H

#include "cnc_build_config.h"

#if defined(CNC_HAVE_INTERPOLATOR)

#include "cnc_types.h"

#include <stdint.h>

/* Full sample produced by the interpolator every tick */
typedef struct {
    cnc_point_t pos;        /* Position (mm) */
    cnc_vec3_t vel;         /* Velocity (mm/s) */
    cnc_vec3_t acc;         /* Acceleration (mm/s²) */
    cnc_vec3_t jrk;         /* Jerk (mm/s³) */
    uint64_t timestamp;     /* Timestamp (cycles or ns) */
    uint32_t segment_id;    /* Current segment identifier */
    uint32_t phase;         /* Current phase (0-6) */
    double t_segment;       /* Time in segment(s) */
    int valid;              /* 1 = valid data */
} cnc_sample_t;

#endif /* CNC_HAVE_INTERPOLATOR */

#endif /* CNC_SAMPLE_H */