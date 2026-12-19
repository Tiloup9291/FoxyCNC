/* =============================================================================
 * gcode_parser.h — G-code parser
 * Independent module: only includes common/.
 * ============================================================================= */
#ifndef GCODE_PARSER_H
#define GCODE_PARSER_H

#include "cnc_build_config.h"

#if defined(CNC_HAVE_PARSER)

#include "gcode_types.h"
#include "cnc_config.h"

#include <stddef.h>

/* Parse a G-code line → a block.
 * Returns 0 if successful, -1 if syntax error, 1 if empty line/comment. */
int gcode_parse_line(const char *line, gcode_block_t *block);

/* Parse a G-code file → list of blocks.
 * Returns the number of blocks, or -1 if error. */
int gcode_parse_file(const char *path, gcode_block_t *blocks, size_t max_blocks);

/* Frees the blocks (if dynamic allocation used) */
void gcode_free_blocks(gcode_block_t *blocks, size_t count);

#endif /* CNC_HAVE_PARSER */

#endif /* GCODE_PARSER_H */