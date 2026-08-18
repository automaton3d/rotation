/*
 * continuous_rotation.c -- Continuous 3D rotation (z-axis) as a TRUE dual-grid CA
 *
 * Paeth 3-shear decomposition with in-cell Bresenham accumulators.
 * NO external arrays -- ALL mutable state lives in the cells.
 *
 * Each macro-tick = 3 CA ticks (phases 0, 1, 2):
 *   Phase 0: advance acc_x, apply x-shear if fires
 *   Phase 1: advance acc_y, apply y-shear if fires
 *   Phase 2: reapply x-shear (same fire decision as phase 0)
 *
 * Key CA property: during shifts, only the `active` field is copied
 * from the neighbor cell.  All other fields (acc, inc, dir) are copied
 * from SELF, so accumulators remain positional (Eulerian).
 *
 * Fire detection in phase 2 (without storing a flag):
 *   After phase 0: if fired, acc = old+inc-TAN_Q in [0, inc-1]  -> acc < inc
 *                  if not,   acc = old+inc        in [inc, TAN_Q-1] -> acc >= inc
 *   Therefore: fired_in_phase0 <=> (inc > 0 && acc < inc)
 *
 * Angular resolution: sin(dth) = 1/L (maximum for grid size L).
 * One revolution ~ 2*pi*L macro-ticks = 6*pi*L CA ticks.
 *
 * Build (MSVC):
 *   cl /Ox /W3 continuous_rotation.c /I"E:\vcpkg\..." SDL3.lib /link /SUBSYSTEM:CONSOLE
 * Build (headless, no SDL):
 *   cl /Ox /W3 /DNO_SDL continuous_rotation.c
 *   gcc -O2 -DNO_SDL -o continuous_rotation continuous_rotation.c -lm
 *
 * Usage:
 *   continuous_rotation          (SDL interactive)
 *   continuous_rotation [ticks]  (headless, NO_SDL -- macro-tick count)
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#ifndef NO_SDL
#include <SDL3/SDL.h>
#endif

#ifndef L
#define L 256
#endif

#define MID (L / 2)
#define TOTAL_CELLS ((size_t)L * L * L)
#define IDX(x, y, z) ((size_t)(z) * L * L + (size_t)(y) * L + (size_t)(x))

/* ------------------------------------------------------------------ */
/*  Cell: ALL state in cells, no external arrays                      */
/* ------------------------------------------------------------------ */
typedef struct {
    uint8_t active;       /* data bit -- only this field moves */
    int32_t acc_x;        /* x-shear Bresenham accumulator     */
    int32_t acc_y;        /* y-shear Bresenham accumulator     */
    int32_t inc_x;        /* |y-MID| * tan_p  (constant)      */
    int32_t inc_y;        /* |x-MID| * sin_p  (constant)      */
    int8_t  dir_x;        /* x-shear direction for row y       */
    int8_t  dir_y;        /* y-shear direction for col x       */
} ACCell;

typedef enum {
    VIEW_ISO = 0,
    VIEW_TOP_XY,
    VIEW_FRONT_XZ,
    VIEW_SIDE_YZ
} ViewMode;

static ACCell *grid_curr;
static ACCell *grid_next;

static int TAN_Q;         /* x-shear Bresenham threshold (rule constant) */
static int SIN_Q;         /* y-shear Bresenham threshold (rule constant) */
static int global_phase;  /* 0, 1, 2 -- shared clock                    */

static ViewMode current_view = VIEW_TOP_XY;

/* ------------------------------------------------------------------ */
/*  Integer square root (bit-by-bit)                                  */
/* ------------------------------------------------------------------ */
static int isqrt_int(long long n)
{
    if (n <= 0) return 0;
    long long r = 0, bit = 1LL << 60;
    while (bit > n) bit >>= 2;
    while (bit) {
        if (n >= r + bit) { n -= r + bit; r = (r >> 1) + bit; }
        else              { r >>= 1; }
        bit >>= 2;
    }
    return (int)r;
}

/* ------------------------------------------------------------------ */
/*  Initialization: compute Paeth constants, fill cell fields         */
/* ------------------------------------------------------------------ */
static void init_grid(void)
{
    /* Paeth parameters with L-scaling: sin(dth) = 1/L */
    long long sp = (long long)L;           /* sin_p * L = 1 * L */
    long long sq = (long long)L * L;       /* sin_q * L = L * L */
    int cos_num  = isqrt_int(sq * sq - sp * sp);

    TAN_Q = (int)sq + cos_num;             /* tan-half threshold */
    SIN_Q = (int)sq;                       /* sin threshold      */
    int tan_p  = (int)sp;                  /* tan-half numerator */
    int sin_ps = (int)sp;                  /* sin numerator      */

    grid_curr = (ACCell *)calloc(TOTAL_CELLS, sizeof(ACCell));
    grid_next = (ACCell *)calloc(TOTAL_CELLS, sizeof(ACCell));
    if (!grid_curr || !grid_next) {
        fprintf(stderr, "Out of memory (L=%d, need %zu MB)\n",
                L, 2 * TOTAL_CELLS * sizeof(ACCell) / (1024 * 1024));
        exit(1);
    }

    int half  = L / 4;
    int start = MID - half;
    int end   = start + L / 2;

    for (int z = 0; z < L; z++) {
        for (int y = 0; y < L; y++) {
            int dy  = y - MID;
            int ady = dy < 0 ? -dy : dy;
            int ix  = ady * tan_p;
            int dx_sign = (dy > 0) ? -1 : (dy < 0) ? 1 : 0;

            for (int x = 0; x < L; x++) {
                int dx  = x - MID;
                int adx = dx < 0 ? -dx : dx;

                size_t idx  = IDX(x, y, z);
                ACCell *c   = &grid_curr[idx];

                c->acc_x = 0;
                c->acc_y = 0;
                c->inc_x = ix;
                c->inc_y = adx * sin_ps;
                c->dir_x = (int8_t)dx_sign;
                c->dir_y = (dx > 0) ? 1 : (dx < 0) ? -1 : 0;

                c->active = 0;
                if (x >= start && x < end &&
                    y >= start && y < end &&
                    z >= start && z < end)
                    c->active = 1;

                /* asymmetric antenna for visual orientation */
                if (z >= start && z < start + 2 &&
                    y >= start && y < start + 2 &&
                    x >= end   && x < end + 3 && x < L)
                    c->active = 1;
            }
        }
    }

    global_phase = 0;
}

static int count_bits(void)
{
    int n = 0;
    for (size_t i = 0; i < TOTAL_CELLS; i++)
        n += grid_curr[i].active;
    return n;
}

/* ------------------------------------------------------------------ */
/*  CA step: one phase of the 3-phase macro-tick                      */
/*                                                                    */
/*  Rule for every cell (x,y,z):                                      */
/*    - Read own state + one neighbor's `active`                      */
/*    - Write ALL fields to grid_next[x][y][z]                        */
/*    - acc/inc/dir always copied from SELF (Eulerian)                */
/*    - active copied from neighbor IF fire, else from self           */
/* ------------------------------------------------------------------ */
static void step_ca(void)
{
    for (int z = 0; z < L; z++) {
        for (int y = 0; y < L; y++) {
            for (int x = 0; x < L; x++) {
                size_t idx   = IDX(x, y, z);
                ACCell *me   = &grid_curr[idx];
                ACCell *out  = &grid_next[idx];

                /* Positional fields: always copy from self */
                out->inc_x = me->inc_x;
                out->inc_y = me->inc_y;
                out->dir_x = me->dir_x;
                out->dir_y = me->dir_y;

                switch (global_phase) {

                case 0: { /* x-shear 1: advance acc_x, shift if fires */
                    out->acc_y = me->acc_y;
                    int new_acc = me->acc_x + me->inc_x;
                    int fire = 0;
                    if (new_acc >= TAN_Q) {
                        new_acc -= TAN_Q;
                        fire = 1;
                    }
                    out->acc_x = new_acc;
                    if (fire && me->dir_x) {
                        int sx = ((x - me->dir_x) % L + L) % L;
                        out->active = grid_curr[IDX(sx, y, z)].active;
                    } else {
                        out->active = me->active;
                    }
                    break;
                }

                case 1: { /* y-shear: advance acc_y, shift if fires */
                    out->acc_x = me->acc_x;
                    int new_acc = me->acc_y + me->inc_y;
                    int fire = 0;
                    if (new_acc >= SIN_Q) {
                        new_acc -= SIN_Q;
                        fire = 1;
                    }
                    out->acc_y = new_acc;
                    if (fire && me->dir_y) {
                        int sy = ((y - me->dir_y) % L + L) % L;
                        out->active = grid_curr[IDX(x, sy, z)].active;
                    } else {
                        out->active = me->active;
                    }
                    break;
                }

                case 2: { /* x-shear 2: reuse fire from phase 0 */
                    out->acc_x = me->acc_x;
                    out->acc_y = me->acc_y;
                    /*
                     * Derive fire from accumulator state:
                     *   Phase 0 set acc = old+inc-TAN_Q if fired (acc < inc)
                     *                   = old+inc       if not   (acc >= inc)
                     */
                    int fire = (me->inc_x > 0 && me->acc_x < me->inc_x) ? 1 : 0;
                    if (fire && me->dir_x) {
                        int sx = ((x - me->dir_x) % L + L) % L;
                        out->active = grid_curr[IDX(sx, y, z)].active;
                    } else {
                        out->active = me->active;
                    }
                    break;
                }
                }
            }
        }
    }

    ACCell *tmp = grid_curr;
    grid_curr = grid_next;
    grid_next = tmp;

    global_phase = (global_phase + 1) % 3;
}

/* ================================================================== */
/*  SDL3 Rendering                                                    */
/* ================================================================== */
#ifndef NO_SDL

static void project_view(int x, int y, int z,
                          float x_off, float y_off, float size,
                          float *out_x, float *out_y)
{
    switch (current_view) {
    case VIEW_TOP_XY:
        *out_x = x_off - (L * size * 0.5f) + (float)x * size;
        *out_y = y_off - (L * size * 0.5f) + (float)y * size + (L * size * 0.5f);
        break;
    case VIEW_FRONT_XZ:
        *out_x = x_off - (L * size * 0.5f) + (float)x * size;
        *out_y = y_off - (L * size * 0.5f) + (float)(L - z) * size + (L * size * 0.5f);
        break;
    case VIEW_SIDE_YZ:
        *out_x = x_off - (L * size * 0.5f) + (float)y * size;
        *out_y = y_off - (L * size * 0.5f) + (float)(L - z) * size + (L * size * 0.5f);
        break;
    case VIEW_ISO:
    default:
        *out_x = x_off + (float)(x - y) * size;
        *out_y = y_off + (float)(x + y) * (size * 0.5f)
                       + (float)(L - z) * (size * 0.85f);
        break;
    }
}

static void draw_axes(SDL_Renderer *renderer, float x_off, float y_off, float size)
{
    float ox, oy, px, py;
    project_view(0, 0, 0, x_off, y_off, size, &ox, &oy);

    project_view(L, 0, 0, x_off, y_off, size, &px, &py);
    SDL_SetRenderDrawColor(renderer, 245, 65, 65, 255);
    SDL_RenderLine(renderer, ox, oy, px, py);

    project_view(0, L, 0, x_off, y_off, size, &px, &py);
    SDL_SetRenderDrawColor(renderer, 65, 245, 65, 255);
    SDL_RenderLine(renderer, ox, oy, px, py);

    project_view(0, 0, L, x_off, y_off, size, &px, &py);
    SDL_SetRenderDrawColor(renderer, 65, 125, 255, 255);
    SDL_RenderLine(renderer, ox, oy, px, py);
}

static void draw_cell_shape(SDL_Renderer *renderer,
                             float cx, float cy, float size,
                             uint8_t r, uint8_t g, uint8_t b)
{
    if (current_view != VIEW_ISO) {
        SDL_FRect rect = { cx - size * 0.5f, cy - size * 0.5f,
                           size + 0.5f, size + 0.5f };
        SDL_SetRenderDrawColor(renderer, r, g, b, 255);
        SDL_RenderFillRect(renderer, &rect);
    } else {
        SDL_Vertex verts[4];
        float c[4] = { r / 255.0f, g / 255.0f, b / 255.0f, 1.0f };
        verts[0] = (SDL_Vertex){{ cx,        cy - size * 0.5f }, { c[0], c[1], c[2], c[3] }};
        verts[1] = (SDL_Vertex){{ cx + size,  cy              }, { c[0], c[1], c[2], c[3] }};
        verts[2] = (SDL_Vertex){{ cx,        cy + size * 0.5f }, { c[0], c[1], c[2], c[3] }};
        verts[3] = (SDL_Vertex){{ cx - size,  cy              }, { c[0], c[1], c[2], c[3] }};
        int idx[6] = { 0, 1, 2, 0, 2, 3 };
        SDL_RenderGeometry(renderer, NULL, verts, 4, idx, 6);
    }
}

#endif /* NO_SDL */

/* ================================================================== */
/*  Main                                                               */
/* ================================================================== */
int main(int argc, char **argv)
{
    (void)argc; (void)argv;

    printf("Continuous rotation CA  (Paeth 3-shear, TRUE dual-grid)\n");
    printf("L=%d  sin(dth)=1/%d  (max resolution)\n", L, L);
    printf("Cell state: ALL in cells, no external arrays\n");

    init_grid();

    int bits0 = count_bits();
    printf("Initial bits: %d\n", bits0);
    printf("TAN_Q=%d  SIN_Q=%d\n", TAN_Q, SIN_Q);
    printf("Cell size: %zu bytes  Grid: %zu MB x2\n\n",
           sizeof(ACCell), TOTAL_CELLS * sizeof(ACCell) / (1024 * 1024));

#ifdef NO_SDL
    /* ---- Headless: run N macro-ticks (each = 3 CA ticks) ---- */
    int macro_ticks = 6 * L;
    if (argc >= 2) macro_ticks = atoi(argv[1]);

    printf("Running %d macro-ticks (%d CA ticks) ...\n\n", macro_ticks, macro_ticks * 3);
    printf("  macro    bits  delta\n");
    printf("  -----   -----  -----\n");

    int intv = macro_ticks > 100 ? macro_ticks / 20 : 1;
    int bit_errs = 0;

    for (int mt = 1; mt <= macro_ticks; mt++) {
        step_ca();  /* phase 0: x-shear 1 */
        step_ca();  /* phase 1: y-shear   */
        step_ca();  /* phase 2: x-shear 2 */

        int bits = count_bits();
        if (bits != bits0) bit_errs++;
        if (mt % intv == 0 || mt == macro_ticks || mt == 1) {
            printf("  %5d   %5d  %+4d\n", mt, bits, bits - bits0);
        }
    }

    printf("\nBit errors: %d / %d macro-ticks\n", bit_errs, macro_ticks);
    printf("Final bits: %d (delta %+d)\n", count_bits(), count_bits() - bits0);

#else
    /* ---- SDL3 interactive ---- */
    if (!SDL_Init(SDL_INIT_VIDEO)) {
        fprintf(stderr, "SDL init failed\n");
        return 1;
    }

    int win_w = 900, win_h = 700;
    SDL_Window *window = SDL_CreateWindow(
        "Continuous Rotation CA (TRUE dual-grid)", win_w, win_h, 0);
    SDL_Renderer *renderer = SDL_CreateRenderer(window, NULL);

    float iso_size = 2.8f;
    float x_off = (float)win_w / 2.0f;
    float y_off = (float)win_h / 5.0f;
    int running = 1, step = 0, paused = 0;
    SDL_Event event;

    printf("=== CONTROLS ===\n");
    printf("[I] Isometric  [X] Top XY  [Y] Front XZ  [Z] Side YZ\n");
    printf("[SPACE] Pause/Resume  [R] Reset  [ESC] Quit\n\n");

    while (running) {
        while (SDL_PollEvent(&event)) {
            if (event.type == SDL_EVENT_QUIT) {
                running = 0;
            } else if (event.type == SDL_EVENT_KEY_DOWN) {
                switch (event.key.key) {
                case SDLK_I: current_view = VIEW_ISO; break;
                case SDLK_X: current_view = VIEW_TOP_XY; break;
                case SDLK_Y: current_view = VIEW_FRONT_XZ; break;
                case SDLK_Z: current_view = VIEW_SIDE_YZ; break;
                case SDLK_SPACE: paused = !paused; break;
                case SDLK_R:
                    free(grid_curr); free(grid_next);
                    init_grid();
                    step = 0;
                    printf("Reset!  bits=%d\n", count_bits());
                    break;
                case SDLK_ESCAPE: running = 0; break;
                default: break;
                }
            }
        }

        if (!paused) {
            step_ca(); step_ca(); step_ca();  /* one macro-tick */
            step++;
            if (step % 50 == 0) {
                int bits = count_bits();
                printf("macro %5d  bits=%d  delta=%+d\n",
                       step, bits, bits - bits0);
            }
        }

        SDL_SetRenderDrawColor(renderer, 12, 12, 18, 255);
        SDL_RenderClear(renderer);
        draw_axes(renderer, x_off, y_off, iso_size);

        for (int z = L - 1; z >= 0; z--)
            for (int y = 0; y < L; y++)
                for (int x = 0; x < L; x++)
                    if (grid_curr[IDX(x, y, z)].active) {
                        float sx, sy;
                        project_view(x, y, z, x_off, y_off, iso_size,
                                     &sx, &sy);
                        draw_cell_shape(renderer, sx, sy, iso_size,
                                        40, 180, 100);
                    }

        SDL_RenderPresent(renderer);
        SDL_Delay(16);
    }

    free(grid_curr); free(grid_next);
    SDL_DestroyRenderer(renderer);
    SDL_DestroyWindow(window);
    SDL_Quit();
#endif /* NO_SDL */

    return 0;
}
