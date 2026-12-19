/* =============================================================================
 * cnc_triple_buffer.c — Triple buffer antispinlock implementation
 * ============================================================================= */
#include "cnc_triple_buffer.h"

#include <string.h>

void cnc_tb_init(cnc_triple_buffer_t *tb)
{
    atomic_init(&tb->write_idx, 0);
    atomic_init(&tb->publish_idx, 0);
    atomic_init(&tb->read_idx, 0);
    memset(tb->slots, 0, sizeof(tb->slots));
}

void cnc_tb_publish(cnc_triple_buffer_t *tb, const cnc_sample_t *sample)
{
    int read_idx = atomic_load_explicit(&tb->read_idx, memory_order_acquire);
    int publish_idx = atomic_load_explicit(&tb->publish_idx, memory_order_relaxed);

    /* Chooses a free slot: never the reading one, never the published one */
    int write_idx = (publish_idx + 1) % 3;
    if (write_idx == read_idx)
        write_idx = (write_idx + 1) % 3;

    /* Writes data to the chosen slot */
    tb->slots[write_idx] = *sample;

    /* Atomic Publication */
    atomic_store_explicit(&tb->write_idx, write_idx, memory_order_release);
    atomic_store_explicit(&tb->publish_idx, write_idx, memory_order_release);
}

int cnc_tb_read(cnc_triple_buffer_t *tb, cnc_sample_t *out)
{
    int publish_idx = atomic_load_explicit(&tb->publish_idx, memory_order_acquire);

    /* Mark the slot as reading */
    atomic_store_explicit(&tb->read_idx, publish_idx, memory_order_release);

    /* Copy the data */
    *out = tb->slots[publish_idx];

    return out->valid ? 1 : 0;
}