/*
 * args.c — CLI argument parsing for render_image.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <errno.h>
#include <limits.h>

#include "args.h"
#include "colormap.h"

/* ------------------------------------------------------------------ */
/* Defaults                                                             */
/* ------------------------------------------------------------------ */

void cli_args_default(cli_args_t *args)
{
    memset(args, 0, sizeof(*args));

    args->ptype_mask  = (1 << 1);   /* dark matter */
    args->xcen        = 0.5;
    args->ycen        = 0.5;
    args->zcen        = 0.5;
    args->itmax       = 1;
    args->zoom_factor = 0.5f;
    args->rot_axis[0] = 0.0f;
    args->rot_axis[1] = 0.0f;
    args->rot_axis[2] = 1.0f;       /* z-axis */
    args->num_ngb     = 32;
    args->sph_eta     = 1.2f;
    args->image_nx    = 0;          /* 0: the mode's default size */
    args->image_ny    = 0;
    args->subsample   = 1;
    args->frame_last  = -1;         /* no upper limit */

    /* Hermite snapshot paths — all empty by default.
     * memset above zeroes snap_prev/snap_a/snap_b/snap_next,
     * so hermite_mode() and hermite3_mode() both return 0. */

    render_config_default(&args->rcfg);
}

/* ------------------------------------------------------------------ */
/* Particle type selection (non-static so config.c can call it)        */
/* ------------------------------------------------------------------ */

void select_ptype(cli_args_t *args, int type)
{
    if (type < 0 || type >= (int)(sizeof(int) * 8)) return;
    if (!args->ptype_explicit) {
        args->ptype_mask     = 0;
        args->ptype_explicit = 1;
    }
    args->ptype_mask |= (1 << type);
}

/* ------------------------------------------------------------------ */
/* Scene preset (non-static so config.c can call it)                   */
/* ------------------------------------------------------------------ */

int apply_scene_preset(cli_args_t *args, const char *scene)
{
    if (strcmp(scene, "cluster") == 0) {
        args->rcfg.auto_pct_lo  = 0.05f;
        args->rcfg.auto_pct_hi  = 1.0f;
        args->rcfg.opacity_func = OPACITY_SQRT;
        args->rcfg.global_alpha = 1.0f;
        args->rcfg.colormap     = CMAP_MAGMA;
        args->rcfg.log_scale    = 1;
    } else if (strcmp(scene, "scattered") == 0) {
        args->rcfg.auto_pct_lo  = 0.10f;
        args->rcfg.auto_pct_hi  = 1.0f;
        args->rcfg.opacity_func = OPACITY_FLAT;
        args->rcfg.global_alpha = 1.0f;
        args->rcfg.colormap     = CMAP_PLASMA;
        args->rcfg.log_scale    = 1;
    } else if (strcmp(scene, "filament") == 0) {
        args->rcfg.auto_pct_lo   = 0.02f;
        args->rcfg.auto_pct_hi   = 1.0f;
        args->rcfg.opacity_func  = OPACITY_POWER;
        args->rcfg.opacity_gamma = 0.5f;
        args->rcfg.global_alpha  = 1.0f;
        args->rcfg.colormap      = CMAP_INFERNO;
        args->rcfg.log_scale     = 1;
    } else {
        fprintf(stderr,
                "Unknown scene '%s'. Options: cluster, scattered, filament\n",
                scene);
        return -1;
    }
    return 0;
}

/* ------------------------------------------------------------------ */
/* Values                                                               */
/* ------------------------------------------------------------------ */

static int to_double(const char *s, double *out)
{
    char *end;
    errno = 0;
    double v = strtod(s, &end);
    while (*end == ' ' || *end == '\t') end++;
    /* reject "nan" and "inf" by spelling: -ffast-math removes isfinite() */
    if (end == s || *end != '\0' || errno == ERANGE || strpbrk(s, "nN")) return -1;
    *out = v;
    return 0;
}

static int to_int(const char *s, int *out)
{
    char *end;
    errno = 0;
    long v = strtol(s, &end, 10);
    while (*end == ' ' || *end == '\t') end++;
    if (end == s || *end != '\0' || errno == ERANGE ||
        v < INT_MIN || v > INT_MAX) return -1;
    *out = (int)v;
    return 0;
}

static int to_bool(const char *s, int *out)
{
    if (!strcmp(s, "true") || !strcmp(s, "yes") || !strcmp(s, "on") ||
        !strcmp(s, "1")) { *out = 1; return 0; }
    if (!strcmp(s, "false") || !strcmp(s, "no") || !strcmp(s, "off") ||
        !strcmp(s, "0")) { *out = 0; return 0; }
    return -1;
}

static int to_string(char *dst, size_t len, const char *val)
{
    size_t n = strlen(val);
    while (n > 0 && (val[n-1] == ' ' || val[n-1] == '\t')) n--;
    if (n >= len) return -1;
    memcpy(dst, val, n);
    dst[n] = '\0';
    return 0;
}

static int one_of(const char *val, const char *const *names)
{
    for (; *names; names++)
        if (strcmp(val, *names) == 0) return 1;
    return 0;
}

int is_flag_key(const char *key)
{
    static const char *const flags[] = {
        "isHDF5", "all_types", "gas", "dark_matter", "stars",
        "reverse_colormap", "linear_scale", "no_auto_levels", "lock_levels",
        "fast_smooth", "dry_run", NULL };
    return one_of(key, flags);
}

/* ------------------------------------------------------------------ */
/* One key, from either the command line or the YAML file              */
/* ------------------------------------------------------------------ */

#define KEY(name)   (strcmp(key, name) == 0)
#define CHECK(expr) do { if ((expr) != 0) goto bad_value; } while (0)

#define STR(name, field) \
    if (KEY(name)) { CHECK(to_string(args->field, sizeof(args->field), val)); return 0; }
#define INT(name, field) \
    if (KEY(name)) { CHECK(to_int(val, &args->field)); return 0; }
#define DBL(name, field) \
    if (KEY(name)) { CHECK(to_double(val, &d)); args->field = d; return 0; }
#define RCFG_NUM(name) \
    if (KEY(name)) { CHECK(to_double(val, &d)); \
        return render_config_parse_arg(&args->rcfg, name, val); }

int apply_option(cli_args_t *args, const char *key, const char *val)
{
    double d;
    int b = 0;

    if (is_flag_key(key)) {
        CHECK(to_bool(val, &b));
        if (KEY("isHDF5"))           args->isHDF5 = b;
        else if (KEY("lock_levels")) args->lock_levels = b;
        else if (KEY("fast_smooth")) args->fast_smooth = b;
        else if (KEY("dry_run"))     args->dry_run = b;
        else if (!b)                 return 0;   /* "false" keeps the default */
        else if (KEY("all_types"))   { args->ptype_mask = -1; args->ptype_explicit = 1; }
        else if (KEY("gas"))         select_ptype(args, 0);
        else if (KEY("dark_matter")) select_ptype(args, 1);
        else if (KEY("stars"))       select_ptype(args, 4);
        else if (KEY("reverse_colormap")) args->rcfg.reverse = 1;
        else if (KEY("linear_scale"))     args->rcfg.log_scale = 0;
        else if (KEY("no_auto_levels"))   args->rcfg.auto_levels = 0;
        return 0;
    }

    STR("input",     file_root)
    STR("output",    image_file_root)
    STR("snap_prev", snap_prev)
    STR("snap_a",    snap_a)
    STR("snap_b",    snap_b)
    STR("snap_next", snap_next)
    STR("sph_cache", sph_cache)
    STR("layers",    layers_file)
    STR("camera",    camera_file)

    INT("units",     boxunits)
    INT("itmax",     itmax)
    INT("zoom",      zoom)
    INT("num_ngb",   num_ngb)
    INT("ngrid_z",   ngrid_z)
    INT("layer_ngb", layer_ngb)
    INT("subsample", subsample)

    DBL("xc",          xcen)
    DBL("yc",          ycen)
    DBL("zc",          zcen)
    DBL("lbox",        lbox)
    DBL("rot_dangle",  rot_dangle)
    DBL("sph_eta",     sph_eta)
    DBL("interp_frac", interp_frac)
    DBL("snap_dt",     snap_dt)
    DBL("depth",       depth)
    DBL("spin",        spin)
    DBL("tilt",        tilt)
    DBL("gas_support", gas_support)
    DBL("sphere",      sphere)

    RCFG_NUM("opacity")
    RCFG_NUM("opacity_gamma")
    RCFG_NUM("opacity_threshold")
    RCFG_NUM("vmin")
    RCFG_NUM("vmax")
    RCFG_NUM("auto_pct_lo")
    RCFG_NUM("auto_pct_hi")

    if (KEY("zoom_factor")) {
        CHECK(to_double(val, &d));
        if (d <= 0.0 || d >= 1.0) goto bad_value;
        args->zoom_factor = (float)d;
        return 0;
    }
    if (KEY("rot_axis")) {
        float x, y, z;
        if (sscanf(val, "%f,%f,%f", &x, &y, &z) != 3) goto bad_value;
        float len = sqrtf(x*x + y*y + z*z);
        if (!(len > 0.0f)) goto bad_value;
        args->rot_axis[0] = x / len;
        args->rot_axis[1] = y / len;
        args->rot_axis[2] = z / len;
        return 0;
    }
    if (KEY("ptype")) {
        int t;
        CHECK(to_int(val, &t));
        if (t < 0 || t >= (int)(sizeof(int) * 8)) goto bad_value;
        select_ptype(args, t);
        return 0;
    }
    if (KEY("image_size")) {
        if (sscanf(val, "%d,%d", &args->image_nx, &args->image_ny) != 2 ||
            args->image_nx <= 0 || args->image_ny <= 0) goto bad_value;
        return 0;
    }
    if (KEY("frames")) {
        if (sscanf(val, "%d,%d", &args->frame_first, &args->frame_last) != 2)
            goto bad_value;
        return 0;
    }
    if (KEY("scene")) return apply_scene_preset(args, val);
    if (KEY("colormap")) {
        static const char *const names[] = {
            "viridis", "magma", "inferno", "plasma", "hot", "fire", "ice",
            "grayscale", "coolwarm", "custom", NULL };
        if (!one_of(val, names)) goto bad_value;
        return render_config_parse_arg(&args->rcfg, key, val);
    }
    if (KEY("opacity_func")) {
        static const char *const names[] = {
            "flat", "linear", "sqrt", "power", "log", "threshold", NULL };
        if (!one_of(val, names)) goto bad_value;
        return render_config_parse_arg(&args->rcfg, key, val);
    }
    if (KEY("colormap_file")) {
        CHECK(to_string(args->colormap_file, sizeof(args->colormap_file), val));
        CHECK(render_config_parse_arg(&args->rcfg, key, args->colormap_file));
        return 0;
    }
    if (KEY("bg_color")) {
        CHECK(render_config_parse_arg(&args->rcfg, key, val));
        return 0;
    }

    fprintf(stderr, "Error: unknown option '%s'\n", key);
    return -1;

bad_value:
    fprintf(stderr, "Error: bad value '%s' for option '%s'\n", val, key);
    return -1;
}

/* ------------------------------------------------------------------ */
/* Command line                                                         */
/* ------------------------------------------------------------------ */

/* Returns 0, or -1 after reporting every bad option */
int parse_args(int argc, char *argv[], cli_args_t *args)
{
    int status = 0;
    for (int i = 1; i < argc; i++) {
        if (argv[i][0] != '-') {
            fprintf(stderr, "Error: unexpected argument '%s'\n", argv[i]);
            status = -1;
            continue;
        }
        const char *key = argv[i] + 1;
        if (is_flag_key(key)) {
            if (apply_option(args, key, "true") != 0) status = -1;
            continue;
        }
        if (i + 1 >= argc) {
            fprintf(stderr, "Error: option '%s' needs a value\n", argv[i]);
            return -1;
        }
        const char *val = argv[++i];
        if (strcmp(key, "config") == 0)      /* already loaded by main() */
            snprintf(args->config_path, sizeof(args->config_path), "%s", val);
        else if (apply_option(args, key, val) != 0)
            status = -1;
    }
    return status;
}

/* ------------------------------------------------------------------ */
/* Checks and provenance                                               */
/* ------------------------------------------------------------------ */

static int snapshot_exists(const char *root, int isHDF5)
{
    const char *suffix[2] = { isHDF5 ? ".hdf5" : "", isHDF5 ? ".0.hdf5" : ".0" };
    for (int i = 0; i < 2; i++) {
        char path[1024];
        snprintf(path, sizeof(path), "%s%s", root, suffix[i]);
        FILE *fp = fopen(path, "r");
        if (fp) { fclose(fp); return 1; }
    }
    fprintf(stderr, "Error: cannot find snapshot '%s' (tried '%s%s' and '%s%s')\n",
            root, root, suffix[0], root, suffix[1]);
    return 0;
}

#define REQUIRE(cond, msg) \
    do { if (!(cond)) { fprintf(stderr, "Error: %s\n", msg); status = -1; } } while (0)

/* Everything that can be checked before particles are read */
int validate_args(const cli_args_t *args)
{
    int status = 0;
    int interp = hermite_mode(args) || hermite3_mode(args);
    int layers = args->layers_file[0] != '\0';

    REQUIRE(!args->snap_a[0] == !args->snap_b[0], "snap_a and snap_b go together");
    REQUIRE(!args->snap_prev[0] || args->snap_a[0], "snap_prev needs snap_a and snap_b");
    REQUIRE(!args->snap_next[0] || args->snap_prev[0], "snap_next needs snap_prev");
    REQUIRE(interp || args->file_root[0], "no input snapshot (-input)");
    REQUIRE(layers || args->image_file_root[0], "no output name (-output)");
    REQUIRE(args->lbox > 0 || (layers && args->camera_file[0]), "-lbox must be positive");
    REQUIRE(args->itmax >= 1, "-itmax must be at least 1");
    REQUIRE(args->zoom >= 0, "-zoom must not be negative");
    REQUIRE(args->subsample >= 1, "-subsample must be at least 1");
    REQUIRE(!layers || args->subsample == 1, "-subsample is not available in layers mode");
    REQUIRE(!interp || args->isHDF5, "snapshot interpolation needs -isHDF5");

    if (interp) {
        const char *roots[4] = { args->snap_prev, args->snap_a,
                                 args->snap_b, args->snap_next };
        for (int i = 0; i < 4; i++)
            if (roots[i][0] && !snapshot_exists(roots[i], args->isHDF5)) status = -1;
    } else if (args->file_root[0]) {
        if (!snapshot_exists(args->file_root, args->isHDF5)) status = -1;
    }

    if (args->camera_file[0]) {
        FILE *fp = fopen(args->camera_file, "r");
        REQUIRE(fp != NULL, "cannot open the camera file");
        if (fp) fclose(fp);
    }
    return status;
}

/* Write the resolved settings as YAML that -config accepts */
void write_args_yaml(FILE *fp, const cli_args_t *a)
{
    static const char *const cmaps[] = {
        "coolwarm", "viridis", "magma", "inferno", "plasma",
        "hot", "grayscale", "fire", "ice", "custom" };
    static const char *const funcs[] = {
        "flat", "linear", "sqrt", "power", "log", "threshold" };
    const render_config_t *r = &a->rcfg;

#define OUT_S(k, v) do { if ((v)[0]) { fprintf(fp, "%s: '", k); \
    for (const char *c = (v); *c; c++) { if (*c == '\'') fputc('\'', fp); fputc(*c, fp); } \
    fputs("'\n", fp); } } while (0)
#define OUT_B(k, v) fprintf(fp, "%s: %s\n", k, (v) ? "true" : "false")
#define OUT_I(k, v) fprintf(fp, "%s: %d\n", k, (v))
#define OUT_G(k, v) fprintf(fp, "%s: %.17g\n", k, (double)(v))

    OUT_S("input", a->file_root);
    OUT_S("output", a->image_file_root);
    OUT_S("snap_prev", a->snap_prev);
    OUT_S("snap_a", a->snap_a);
    OUT_S("snap_b", a->snap_b);
    OUT_S("snap_next", a->snap_next);
    OUT_B("isHDF5", a->isHDF5);
    OUT_I("units", a->boxunits);
    OUT_G("xc", a->xcen);
    OUT_G("yc", a->ycen);
    OUT_G("zc", a->zcen);
    OUT_G("lbox", a->lbox);
    OUT_I("itmax", a->itmax);
    OUT_I("zoom", a->zoom);
    OUT_G("zoom_factor", a->zoom_factor);
    OUT_G("rot_dangle", a->rot_dangle);
    fprintf(fp, "rot_axis: '%.9g,%.9g,%.9g'\n",
            a->rot_axis[0], a->rot_axis[1], a->rot_axis[2]);

    if (a->ptype_mask == -1) {
        OUT_B("all_types", 1);
    } else {
        fputs("ptype: [", fp);
        for (int t = 0, n = 0; t < (int)(sizeof(int) * 8); t++)
            if ((unsigned)a->ptype_mask & (1u << t))
                fprintf(fp, "%s%d", n++ ? ", " : "", t);
        fputs("]\n", fp);
    }

    /* colormap_file first: loading it also selects the custom palette */
    OUT_S("colormap_file", a->colormap_file);
    fprintf(fp, "colormap: %s\n", cmaps[r->colormap]);
    OUT_B("reverse_colormap", r->reverse);
    fprintf(fp, "bg_color: '%.9g,%.9g,%.9g,%.9g'\n", r->bg_r, r->bg_g, r->bg_b, r->bg_a);
    OUT_G("opacity", r->global_alpha);
    fprintf(fp, "opacity_func: %s\n", funcs[r->opacity_func]);
    OUT_G("opacity_gamma", r->opacity_gamma);
    OUT_G("opacity_threshold", r->opacity_threshold);
    OUT_B("linear_scale", !r->log_scale);
    OUT_B("no_auto_levels", !r->auto_levels);
    OUT_G("vmin", r->vmin);
    OUT_G("vmax", r->vmax);
    OUT_G("auto_pct_lo", r->auto_pct_lo);
    OUT_G("auto_pct_hi", r->auto_pct_hi);
    OUT_B("lock_levels", a->lock_levels);

    OUT_I("num_ngb", a->num_ngb);
    OUT_G("sph_eta", a->sph_eta);
    OUT_S("sph_cache", a->sph_cache);
    OUT_B("fast_smooth", a->fast_smooth);
    OUT_G("interp_frac", a->interp_frac);
    OUT_G("snap_dt", a->snap_dt);
    OUT_I("ngrid_z", a->ngrid_z);
    OUT_I("subsample", a->subsample);
    if (a->image_nx > 0)
        fprintf(fp, "image_size: '%d,%d'\n", a->image_nx, a->image_ny);

    if (a->layers_file[0]) {
        OUT_S("layers", a->layers_file);
        OUT_S("camera", a->camera_file);
        OUT_G("depth", a->depth);
        OUT_G("spin", a->spin);
        OUT_G("tilt", a->tilt);
        OUT_I("layer_ngb", a->layer_ngb);
        OUT_G("gas_support", a->gas_support);
        OUT_G("sphere", a->sphere);
        if (a->frame_first != 0 || a->frame_last >= 0)
            fprintf(fp, "frames: '%d,%d'\n", a->frame_first, a->frame_last);
    }
}
