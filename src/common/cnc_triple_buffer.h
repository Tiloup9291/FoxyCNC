/* =============================================================================
 * cnc_triple_buffer.h — 3 point antispinlock mechanism (triple buffer)
 * Included only if CNC_HAVE_INTERPOLATOR is set.
 *
 * Principle: 3 data slots, atomic exchange of indices.
 * - The producer writes in a free slot (never the reading one)
 * - The consumer always reads a complete and coherent slot
 * - No spinlock, no mutex — O(1), non-blocking
 * ============================================================================= */
#ifndef CNC_TRIPLE_BUFFER_H
#define CNC_TRIPLE_BUFFER_H

#include "cnc_build_config.h"

#if defined(CNC_HAVE_INTERPOLATOR)

#include "cnc_sample.h"

#include <stdatomic.h>

/* Triple anti-spinlock buffer */
typedef struct {
    _Atomic int write_idx;      /* Slot currently being written (producer) */
    _Atomic int publish_idx;    /* Slot published (ready to read) */
    _Atomic int read_idx;       /* Slot currently being read (consumer) */
    cnc_sample_t slots[3];      /* 3 data slots */
} cnc_triple_buffer_t;

/* Initializes the triple buffer */
void cnc_tb_init(cnc_triple_buffer_t *tb);

/* Posts a sample (called by producer) */
void cnc_tb_publish(cnc_triple_buffer_t *tb, const cnc_sample_t *sample);

/* Reads the last published sample (called by the consumer)
 * Returns 1 if a valid sample was read, 0 otherwise. */
int cnc_tb_read(cnc_triple_buffer_t *tb, cnc_sample_t *out);

#endif /* CNC_HAVE_INTERPOLATOR */

#endif /* CNC_TRIPLE_BUFFER_H */