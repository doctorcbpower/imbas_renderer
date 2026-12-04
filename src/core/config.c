/*
 * config.c — YAML configuration file loader for render_image.
 *
 * Depends on libyaml (linked via the Makefile's YAML_OPTS).
 *
 * All keys match CLI flag names (minus the leading '-'), plus
 * YAML-only keys for Hermite interpolation:
 *
 *   2-snapshot mode:
 *     snap_a: <path>   — left  endpoint (t=0)
 *     snap_b: <path>   — right endpoint (t=1)
 *
 *   3/4-snapshot Catmull-Rom mode (snap_prev triggers this):
 *     snap_prev: <path>  — snapshot before snap_a (tangent at A, required)
 *     snap_a:    <path>  — left  endpoint (t=0)
 *     snap_b:    <path>  — right endpoint (t=1)
 *     snap_next: <path>  — snapshot after snap_b  (tangent at B, optional)
 *
 * Example config.yml for 3-snapshot mode:
 *   snap_prev: /data/snap_091/snap_091
 *   snap_a:    /data/snap_092/snap_092
 *   snap_b:    /data/snap_093/snap_093
 *   interp_frac: 0.5
 *
 * Example config.yml for 4-snapshot mode:
 *   snap_prev: /data/snap_091/snap_091
 *   snap_a:    /data/snap_092/snap_092
 *   snap_b:    /data/snap_093/snap_093
 *   snap_next: /data/snap_094/snap_094
 *   interp_frac: 0.5
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <yaml.h>

#include "config.h"
#include "args.h"

/* ------------------------------------------------------------------ */
/* Public API                                                           */
/* ------------------------------------------------------------------ */

int load_yaml_config(const char *path, cli_args_t *args)
{
    FILE *fp = fopen(path, "r");
    if (!fp) {
        fprintf(stderr, "config: cannot open '%s': ", path);
        perror(NULL);
        return -1;
    }

    yaml_parser_t parser;
    if (!yaml_parser_initialize(&parser)) {
        fprintf(stderr, "config: failed to initialise YAML parser\n");
        fclose(fp);
        return -1;
    }
    yaml_parser_set_input_file(&parser, fp);

    typedef enum { STATE_KEY, STATE_VALUE, STATE_SEQ } parse_state_t;
    parse_state_t state = STATE_KEY;
    char pending_key[128] = "";

    yaml_event_t ev;
    int ok = 1;
    int bad = 0;

    while (ok) {
        if (!yaml_parser_parse(&parser, &ev)) {
            fprintf(stderr,
                    "config: YAML parse error in '%s' at line %zu\n",
                    path, parser.problem_mark.line + 1);
            ok = 0;
            break;
        }

        switch (ev.type) {

        case YAML_STREAM_END_EVENT:
        case YAML_DOCUMENT_END_EVENT:
            yaml_event_delete(&ev);
            goto done;

        case YAML_SCALAR_EVENT: {
            const char *val = (const char *)ev.data.scalar.value;
            if (state == STATE_KEY) {
                snprintf(pending_key, sizeof(pending_key), "%s", val);
                state = STATE_VALUE;
            } else if (state == STATE_VALUE) {
                if (apply_option(args, pending_key, val) != 0) bad = 1;
                state = STATE_KEY;
            } else if (state == STATE_SEQ) {
                if (apply_option(args, pending_key, val) != 0) bad = 1;
            }
            break;
        }

        case YAML_SEQUENCE_START_EVENT:
            if (state == STATE_VALUE) state = STATE_SEQ;
            break;

        case YAML_SEQUENCE_END_EVENT:
            state = STATE_KEY;
            break;

        case YAML_MAPPING_START_EVENT:
        case YAML_MAPPING_END_EVENT:
        case YAML_DOCUMENT_START_EVENT:
        case YAML_STREAM_START_EVENT:
        case YAML_NO_EVENT:
        default:
            break;
        }

        yaml_event_delete(&ev);
    }

done:
    yaml_parser_delete(&parser);
    fclose(fp);
    return (ok && !bad) ? 0 : -1;
}
