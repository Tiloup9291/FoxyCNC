/* =============================================================================
 * gcode_parser.c — G code parser implementation
 * ============================================================================= */
#include "gcode_parser.h"

#include <ctype.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* --- Internal functions ------------------------------------------------------ */

/* Skip spaces and tabs */
static const char *skip_ws(const char *s)
{
    while (*s && isspace((unsigned char)*s))
        s++;
    return s;
}

/* Parse a floating point number, advance the pointer */
static int parse_number(const char **s, double *out)
{
    const char *p = *s;
    char *end = NULL;
    double val = strtod(p, &end);
    if (end == p)
        return -1;  /* no number */
    *s = end;
    *out = val;
    return 0;
}

/* Parse a G code (e.g.: "G1", "G90") */
static int parse_g_code(const char **s, gcode_cmd_t *cmd)
{
    const char *p = *s;
    if (*p != 'G' && *p != 'g')
        return -1;
    p++;
    if (!isdigit((unsigned char)*p))
        return -1;

    int code = 0;
    while (isdigit((unsigned char)*p)) {
        code = code * 10 + (*p - '0');
        p++;
    }

    switch (code) {
        case 0:  *cmd = GCODE_G0;  break;
        case 1:  *cmd = GCODE_G1;  break;
        case 2:  *cmd = GCODE_G2;  break;
        case 3:  *cmd = GCODE_G3;  break;
        case 4:  *cmd = GCODE_G4;  break;
        case 17: *cmd = GCODE_G17; break;
        case 18: *cmd = GCODE_G18; break;
        case 19: *cmd = GCODE_G19; break;
        case 90: *cmd = GCODE_G90; break;
        case 91: *cmd = GCODE_G91; break;
        case 40: *cmd = GCODE_G40; break;
        case 41: *cmd = GCODE_G41; break;
        case 42: *cmd = GCODE_G42; break;
        case 61: *cmd = GCODE_G61; break;
        case 64: *cmd = GCODE_G64; break;
        default: *cmd = GCODE_UNKNOWN; break;
    }

    *s = p;
    return 0;
}

/* Parse an argument (X, Y, Z, F, E, P, I, J, K, R) */
static int parse_arg(const char **s, gcode_args_t *args)
{
    const char *p = *s;
    char letter = toupper((unsigned char)*p);
    p++;

    double val;
    if (parse_number(&p, &val) != 0)
        return -1;

    switch (letter) {
        case 'X': args->has_x = 1; args->x = val; break;
        case 'Y': args->has_y = 1; args->y = val; break;
        case 'Z': args->has_z = 1; args->z = val; break;
        case 'F': args->has_f = 1; args->f = val; break;
        case 'E': args->has_e = 1; args->e = val; break;
        case 'P': args->has_p = 1; args->p = val; break;
        case 'I': args->has_i = 1; args->i = val; break;
        case 'J': args->has_j = 1; args->j = val; break;
        case 'K': args->has_k = 1; args->k = val; break;
        case 'R': args->has_r = 1; args->r = val; break;
        default: return -1;  /* unknown letter */
    }

    *s = p;
    return 0;
}

/* --- Public API --------------------------------------------------------------- */

int gcode_parse_line(const char *line, gcode_block_t *block)
{
    if (!line || !block)
        return -1;

    /* Initialize the block */
    memset(block, 0, sizeof(*block));
    block->cmd = GCODE_UNKNOWN;
    block->mode = GCODE_UNKNOWN;

    const char *p = skip_ws(line);

    /* Empty line or comment */
    if (*p == '\0' || *p == ';' || *p == '(')
        return 1;

    /* Parse the words in the line */
    while (*p) {
        p = skip_ws(p);
        if (*p == '\0')
            break;

        /* Comment at the end of the line */
        if (*p == ';' || *p == '(')
            break;

        if (*p == 'G' || *p == 'g') {
            gcode_cmd_t cmd;
            if (parse_g_code(&p, &cmd) != 0)
                return -1;

            if (cmd == GCODE_UNKNOWN)
                return -1;

            /* Distinguishes command and mode */
            switch (cmd) {
                case GCODE_G0:
                case GCODE_G1:
                case GCODE_G2:
                case GCODE_G3:
                case GCODE_G4:
                    block->cmd = cmd;
                    break;
                case GCODE_G17:
                case GCODE_G18:
                case GCODE_G19:
                case GCODE_G90:
                case GCODE_G91:
                case GCODE_G40:
                case GCODE_G41:
                case GCODE_G42:
                case GCODE_G61:
                case GCODE_G64:
                    block->mode = cmd;
                    break;
                default:
                    return -1;
            }
        } else if (isalpha((unsigned char)*p)) {
            if (parse_arg(&p, &block->args) != 0)
                return -1;
        } else {
            return -1;  /* unexpected character */
        }
    }

    /* A line must have at least one command or mode */
    if (block->cmd == GCODE_UNKNOWN && block->mode == GCODE_UNKNOWN)
        return 1;

    return 0;
}

int gcode_parse_file(const char *path, gcode_block_t *blocks, size_t max_blocks)
{
    if (!path || !blocks || max_blocks == 0)
        return -1;

    FILE *fp = fopen(path, "r");
    if (!fp)
        return -1;

    char line[CNC_MAX_LINE_LEN];
    size_t count = 0;
    int line_num = 0;

    while (fgets(line, sizeof(line), fp)) {
        line_num++;

        /* Remove final '\n' */
        size_t len = strlen(line);
        if (len > 0 && line[len - 1] == '\n')
            line[len - 1] = '\0';

        gcode_block_t block;
        int ret = gcode_parse_line(line, &block);
        if (ret < 0) {
            fclose(fp);
            return -1;
        }
        if (ret == 0) {
            if (count >= max_blocks) {
                fclose(fp);
                return -1;  /* too many blocks */
            }
            block.line_number = line_num;
            blocks[count++] = block;
        }
    }

    fclose(fp);
    return (int)count;
}

void gcode_free_blocks(gcode_block_t *blocks, size_t count)
{
    /* No dynamic allocation — nothing to release */
    (void)blocks;
    (void)count;
}