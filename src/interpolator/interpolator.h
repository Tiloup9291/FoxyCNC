/* =============================================================================
 * interpolator.h — Path interpolator
 * Independent module: only includes common/.
 * Samples S-curve segments at the tick rate of the calling thread.
 * ============================================================================= */
#ifndef INTERPOLATOR_H
#define INTERPOLATOR_H

#include "cnc_build_config.h"

#if defined(CNC_HAVE_INTERPOLATOR)

#include "cnc_segment.h"
#include "cnc_sample.h"
#include "cnc_triple_buffer.h"

#include <stddef.h>
#include <stdint.h>

/* Interpolator */
typedef struct {
    const cnc_segment_t *segments;  /* List of planned segments */
    size_t n_segments;              /* Number of segments */
    size_t current_segment;         /* Current segment */
    double t_in_segment;            /* Time in current segment (s) */
    double tick_duration;           /* Duration of a tick(s) */
    cnc_triple_buffer_t output;     /* Triple output buffer */
    uint64_t tick_count;            /* Tick ​​counter */
    int finished;                   /* 1 = final sample already released */
} cnc_interpolator_t;

/* Initializes the interpolator with segments and tick duration */
void interpolator_init(cnc_interpolator_t *itp,
                       const cnc_segment_t *segments, size_t n,
                       double tick_duration);

/* Publish the sample of the current instant in the triple buffer, then
 * advances time by one tick.
 * The first call publishes the state at t = 0; the call that returns 0 publishes
 * the exact final state (arrival position, zero velocity and acceleration).
 * Returns 1 if a segment is in progress, 0 if the path is done. */
int interpolator_tick(cnc_interpolator_t *itp);

/* Right-handed analytical evaluation (for testing / debugging) */
void interpolator_sample(const cnc_segment_t *seg, double t, cnc_sample_t *out);
void interpolator_position(const cnc_segment_t *seg, double t, cnc_point_t *pos);
void interpolator_velocity(const cnc_segment_t *seg, double t, cnc_vec3_t *vel);
void interpolator_acceleration(const cnc_segment_t *seg, double t, cnc_vec3_t *acc);
void interpolator_jerk(const cnc_segment_t *seg, double t, cnc_vec3_t *jrk);

/* Arc length, velocity and scalar acceleration along the segment */
double interpolator_arc_length(const cnc_segment_t *seg, double t);
double interpolator_speed(const cnc_segment_t *seg, double t);

/* Returns the total duration of a segment */
double interpolator_duration(const cnc_segment_t *seg);

#endif /* CNC_HAVE_INTERPOLATOR */

#endif /* INTERPOLATOR_H */
