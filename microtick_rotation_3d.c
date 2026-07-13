/*
 * microtick_rotation_3d.c -- Cell-local microtick realization of the closed
 * telescopic rotation cycle (z-axis, 3D), with SDL3 visualization.
 *
 * Relation to telescopic_rotation_3d.c
 * ------------------------------------
 * The telescopic prototype proved that advancing the state by the relative
 * transform
 *
 *     G_{j+1} = (R_{j+1} R_j^{-1}) G_j,   R_0 = R_N = I,
 *
 * conserves bits exactly and returns G_N = G_0 after every revolution.  There
 * each shear was a *direct* per-line circular shift: one destination read a
 * source cell up to L/2 columns away.  That is not a strict cellular automaton
 * (it is not neighbour-only) and its control lived in global tables.
 *
 * This file keeps the SAME permutations R_j but realizes every shear with
 * MICROTICKS: each microtick moves the data bit at most ONE cell, reading only
 * an immediate neighbour (x-1 / x+1 / y-1 / y+1, toroidal).  The per-line shift
 * count and direction are stored IN THE CELLS (rem, dir) and are decremented
 * locally, one unit per microtick, until the line has moved its target amount.
 * A small control word (which shear of the current orientation is running)
 * plays the role of a synchronous control wave.
 *
 * Crucial identity that makes this possible with a SINGLE local primitive:
 * an exact 90-degree turn is itself three shears
 *
 *     Q = X(-y) . Y(+x) . X(-y)          (mod L, verified for all L),
 *
 * so quarter turns AND the Paeth residual both reduce to x-/y-shears.  Every
 * shear then reduces to neighbour moves.  Because the microtick engine realizes
 * exactly the same permutation as the direct shear, the telescopic closure and
 * the exact per-revolution return are preserved bit-for-bit (checked by the
 * built-in equivalence test against the direct implementation).
 *
 * What is now strictly cell-local:
 *   - data motion: neighbour-only, one cell per microtick (dual grid);
 *   - per-line shift counters and directions: stored per cell, decremented in
 *     place, never read from a distance.
 * What is still a global schedule (documented, not hidden):
 *   - the shift MAGNITUDES for orientation j come from the angular clock j.
 *     Making the magnitudes themselves emerge from a propagating wave is a
 *     further refinement and is orthogonal to neighbour-only motion.
 *
 * Build (headless):
 *   gcc -O2 -DNO_SDL -DL=32 -o microtick_rotation_3d microtick_rotation_3d.c -lm
 *   ./microtick_rotation_3d [revolutions]
 * Build (headless equivalence + fidelity test):
 *   gcc -O2 -DNO_SDL -DTEST_MICROTICK -DL=24 -o mt_test microtick_rotation_3d.c -lm
 *   ./mt_test
 * Build (MSVC, SDL):
 *   cl /Ox /W3 microtick_rotation_3d.c /I"...SDL3\include" SDL3.lib /link /SUBSYSTEM:CONSOLE
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>

#ifndef NO_SDL
#include <SDL3/SDL.h>
#endif

#ifndef L
#define L 128
#endif

#define MID (L / 2)
#define TOTAL_CELLS ((size_t)L * L * L)
#define IDX(x, y, z) ((size_t)(z) * L * L + (size_t)(y) * L + (size_t)(x))

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef enum { VIEW_ISO = 0, VIEW_TOP_XY, VIEW_FRONT_XZ, VIEW_SIDE_YZ } ViewMode;

/* ------------------------------------------------------------------ */
/*  Cell state.  `active` is the physical bit; `rem`/`dir` are the     */
/*  in-cell shift accumulator and direction for the shear in progress. */
/* ------------------------------------------------------------------ */
typedef struct {
    uint8_t active;
    int16_t rem;      /* microticks still owed by this cell's line   */
    int8_t  dir;      /* +1 / -1 move direction for the current shear */
} Cell;

static Cell *grid_curr;
static Cell *grid_next;

static int N_ORI;                 /* orientations per revolution */
static int sx_j[L], sy_j[L];      /* residual shifts of R_j     */
static int sx_n[L], sy_n[L];      /* residual shifts of R_{j+1} */
static int q_j, q_n;              /* quarter turns              */
static int phase_j;               /* current orientation index  */

#ifndef NO_SDL
static ViewMode current_view = VIEW_ISO;
#endif

/* ------------------------------------------------------------------ */
/*  Angle -> quarter turns + residual Paeth shift tables              */
/* ------------------------------------------------------------------ */
static int paeth_shifts(double theta, int sx[L], int sy[L])
{
    int q = (int)lround(theta * (2.0 / M_PI));
    double delta = theta - q * (M_PI / 2.0);   /* |delta| <= pi/4 */
    q = ((q % 4) + 4) % 4;

    double tan_half = tan(delta / 2.0);
    double sin_full = sin(delta);
    for (int i = 0; i < L; i++) {
        int d = i - MID;
        sx[i] = (int)lround(-tan_half * d);
        sy[i] = (int)lround( sin_full * d);
    }
    return q;
}

static void swap_grids(void)
{
    Cell *t = grid_curr; grid_curr = grid_next; grid_next = t;
}

/* ------------------------------------------------------------------ */
/*  Microtick shear primitives                                        */
/*                                                                    */
/*  A shear along X shifts every row (y,z) circularly by shift[y].    */
/*  We load the per-line residual count |shift| and sign into each    */
/*  cell (rem,dir), then repeatedly move the data bit ONE cell along  */
/*  x while rem>0, reading only the immediate neighbour x-dir.        */
/* ------------------------------------------------------------------ */
static int norm_shift(int s, int *dir)
{
    int e = ((s % L) + L) % L;      /* 0..L-1 */
    if (e > L / 2) { e -= L; }      /* nearest: (-L/2 , L/2]  */
    *dir = (e > 0) - (e < 0);
    return e >= 0 ? e : -e;         /* microtick count */
}

/* one neighbour-only micro-move of every x-row that still owes ticks */
static int microtick_x(void)
{
    int busy = 0;
    for (int z = 0; z < L; z++)
        for (int y = 0; y < L; y++) {
            Cell *row = &grid_curr[IDX(0, y, z)];
            int r = row->rem, d = row->dir;
            if (r > 0) {
                busy = 1;
                for (int x = 0; x < L; x++) {
                    int src = ((x - d) % L + L) % L;   /* |x-src| == 1 */
                    Cell *out = &grid_next[IDX(x, y, z)];
                    out->active = grid_curr[IDX(src, y, z)].active;
                    out->rem = r - 1;
                    out->dir = d;
                }
            } else {
                for (int x = 0; x < L; x++) {
                    Cell *out = &grid_next[IDX(x, y, z)];
                    out->active = grid_curr[IDX(x, y, z)].active;
                    out->rem = 0; out->dir = 0;
                }
            }
        }
    swap_grids();
    return busy;
}

static int microtick_y(void)
{
    int busy = 0;
    for (int z = 0; z < L; z++)
        for (int x = 0; x < L; x++) {
            Cell *col = &grid_curr[IDX(x, 0, z)];
            int r = col->rem, d = col->dir;
            if (r > 0) {
                busy = 1;
                for (int y = 0; y < L; y++) {
                    int src = ((y - d) % L + L) % L;   /* |y-src| == 1 */
                    Cell *out = &grid_next[IDX(x, y, z)];
                    out->active = grid_curr[IDX(x, src, z)].active;
                    out->rem = r - 1;
                    out->dir = d;
                }
            } else {
                for (int y = 0; y < L; y++) {
                    Cell *out = &grid_next[IDX(x, y, z)];
                    out->active = grid_curr[IDX(x, y, z)].active;
                    out->rem = 0; out->dir = 0;
                }
            }
        }
    swap_grids();
    return busy;
}

/* Load per-line counters, then drain them one micro-move at a time. */
static void shear_x(const int shift[L])
{
    for (int z = 0; z < L; z++)
        for (int y = 0; y < L; y++) {
            int dir, cnt = norm_shift(shift[y], &dir);
            for (int x = 0; x < L; x++) {
                grid_curr[IDX(x, y, z)].rem = (int16_t)cnt;
                grid_curr[IDX(x, y, z)].dir = (int8_t)dir;
            }
        }
    while (microtick_x()) { /* one neighbour move per iteration */ }
}

static void shear_y(const int shift[L])
{
    for (int z = 0; z < L; z++)
        for (int x = 0; x < L; x++) {
            int dir, cnt = norm_shift(shift[x], &dir);
            for (int y = 0; y < L; y++) {
                grid_curr[IDX(x, y, z)].rem = (int16_t)cnt;
                grid_curr[IDX(x, y, z)].dir = (int8_t)dir;
            }
        }
    while (microtick_y()) { /* one neighbour move per iteration */ }
}

/* Exact +90 deg turn as three shears: Q = X(-y) . Y(+x) . X(-y). */
static void quarter_turn_once(void)
{
    int t[L];
    for (int i = 0; i < L; i++) t[i] = -i;   /* X shear: row y by -y   */
    shear_x(t);
    for (int i = 0; i < L; i++) t[i] =  i;   /* Y shear: col x by +x   */
    shear_y(t);
    for (int i = 0; i < L; i++) t[i] = -i;   /* X shear: row y by -y   */
    shear_x(t);
}

static void quarter_turn(int times)
{
    times = ((times % 4) + 4) % 4;
    for (int t = 0; t < times; t++) quarter_turn_once();
}

static void neg(const int in[L], int out[L])
{
    for (int i = 0; i < L; i++) out[i] = -in[i];
}
static void diff(const int a[L], const int b[L], int out[L])
{
    for (int i = 0; i < L; i++) out[i] = a[i] - b[i];
}

/* G_j -> G_{j+1}, identical shear list to the direct telescopic version. */
static void advance(void)
{
    int tmp[L];

    quarter_turn(-q_j);
    neg(sx_j, tmp);        shear_x(tmp);
    neg(sy_j, tmp);        shear_y(tmp);
    diff(sx_n, sx_j, tmp); shear_x(tmp);
                            shear_y(sy_n);
                            shear_x(sx_n);
    quarter_turn(q_n);

    memcpy(sx_j, sx_n, sizeof(sx_j));
    memcpy(sy_j, sy_n, sizeof(sy_j));
    q_j = q_n;
    phase_j = (phase_j + 1) % N_ORI;
}

static void prepare_next(void)
{
    int jn = phase_j + 1;
    double th_next = (jn >= N_ORI) ? 0.0 : 2.0 * M_PI * jn / N_ORI;
    q_n = paeth_shifts(th_next, sx_n, sy_n);
}

/* ------------------------------------------------------------------ */
static void init_grid(void)
{
    grid_curr = (Cell *)calloc(TOTAL_CELLS, sizeof(Cell));
    grid_next = (Cell *)calloc(TOTAL_CELLS, sizeof(Cell));
    if (!grid_curr || !grid_next) { fprintf(stderr, "OOM\n"); exit(1); }

    int half  = L / 4;
    int start = MID - half;
    int end   = start + L / 2;

    for (int z = start; z < end; z++)
        for (int y = start; y < end; y++)
            for (int x = start; x < end; x++)
                grid_curr[IDX(x, y, z)].active = 1;

    /* asymmetric marker for orientation */
    for (int z = start; z < start + 2; z++)
        for (int y = start; y < start + 2; y++)
            for (int x = end; x < end + 3 && x < L; x++)
                grid_curr[IDX(x, y, z)].active = 1;

    N_ORI  = (int)lround(2.0 * M_PI * L);
    phase_j = 0;
    q_j = paeth_shifts(0.0, sx_j, sy_j);   /* R_0 = I */
}

static int count_bits(void)
{
    int n = 0;
    for (size_t i = 0; i < TOTAL_CELLS; i++) n += grid_curr[i].active;
    return n;
}

/* ================================================================== */
#ifdef TEST_MICROTICK
/* Reference direct shears on a plain byte grid (multi-cell copy), used
 * only to certify that the microtick engine realizes the SAME permutation. */
static uint8_t *ref_curr, *ref_next;
static void ref_swap(void){ uint8_t *t=ref_curr; ref_curr=ref_next; ref_next=t; }
static void ref_shear_x(const int shift[L]){
    for(int z=0;z<L;z++)for(int y=0;y<L;y++){int s=((shift[y]%L)+L)%L;
        for(int x=0;x<L;x++){int src=((x-s)%L+L)%L; ref_next[IDX(x,y,z)]=ref_curr[IDX(src,y,z)];}}
    ref_swap();
}
static void ref_shear_y(const int shift[L]){
    for(int z=0;z<L;z++)for(int x=0;x<L;x++){int s=((shift[x]%L)+L)%L;
        for(int y=0;y<L;y++){int src=((y-s)%L+L)%L; ref_next[IDX(x,y,z)]=ref_curr[IDX(x,src,z)];}}
    ref_swap();
}
static void ref_quarter(int times){
    times=((times%4)+4)%4;
    for(int t=0;t<times;t++){
        for(int z=0;z<L;z++)for(int y=0;y<L;y++)for(int x=0;x<L;x++){
            int nx=(L-y)%L; ref_next[IDX(nx,x,z)]=ref_curr[IDX(x,y,z)];}
        ref_swap();
    }
}
static void ref_advance(void){
    int tmp[L];
    ref_quarter(-q_j);
    neg(sx_j,tmp); ref_shear_x(tmp);
    neg(sy_j,tmp); ref_shear_y(tmp);
    diff(sx_n,sx_j,tmp); ref_shear_x(tmp);
    ref_shear_y(sy_n);
    ref_shear_x(sx_n);
    ref_quarter(q_n);
}

int main(void)
{
    printf("Microtick fidelity/equivalence test  L=%d\n", L);
    init_grid();
    ref_curr = (uint8_t*)malloc(TOTAL_CELLS);
    ref_next = (uint8_t*)malloc(TOTAL_CELLS);
    for (size_t i=0;i<TOTAL_CELLS;i++) ref_curr[i]=grid_curr[i].active;

    int bits0 = count_bits();
    uint8_t *initial = (uint8_t*)malloc(TOTAL_CELLS);
    for (size_t i=0;i<TOTAL_CELLS;i++) initial[i]=grid_curr[i].active;

    int mism = 0, bit_err = 0;
    /* one full revolution: microtick vs direct reference, every orientation */
    for (int j = 0; j < N_ORI; j++) {
        prepare_next();
        ref_advance();      /* uses q_j,sx_j,... BEFORE advance updates them */
        advance();
        for (size_t i=0;i<TOTAL_CELLS;i++)
            if (grid_curr[i].active != ref_curr[i]) { mism++; break; }
        if (count_bits() != bits0) bit_err++;
    }
    int match = 1;
    for (size_t i=0;i<TOTAL_CELLS;i++)
        if (grid_curr[i].active != initial[i]) { match = 0; break; }

    printf("orientations tested : %d\n", N_ORI);
    printf("microtick == direct : %s (%d mismatched orientations)\n",
           mism==0 ? "YES" : "NO", mism);
    printf("bit count invariant : %s\n", bit_err==0 ? "YES":"NO");
    printf("exact return G_N=G_0: %s\n", match ? "YES":"NO");
    printf("RESULT: %s\n", (mism==0 && bit_err==0 && match) ? "PASS":"FAIL");

    free(initial); free(ref_curr); free(ref_next);
    free(grid_curr); free(grid_next);
    return (mism==0 && bit_err==0 && match) ? 0 : 1;
}

#else  /* ------- normal headless / SDL entry point ------- */

#ifndef NO_SDL
static void project_view(int x, int y, int z, float x_off, float y_off,
                          float size, float *out_x, float *out_y)
{
    switch (current_view) {
    case VIEW_TOP_XY:
        *out_x = x_off - (L * size * 0.5f) + x * size;
        *out_y = y_off - (L * size * 0.5f) + y * size + (L * size * 0.5f);
        break;
    case VIEW_FRONT_XZ:
        *out_x = x_off - (L * size * 0.5f) + x * size;
        *out_y = y_off - (L * size * 0.5f) + (L - z) * size + (L * size * 0.5f);
        break;
    case VIEW_SIDE_YZ:
        *out_x = x_off - (L * size * 0.5f) + y * size;
        *out_y = y_off - (L * size * 0.5f) + (L - z) * size + (L * size * 0.5f);
        break;
    case VIEW_ISO:
    default:
        *out_x = x_off + (x - y) * size;
        *out_y = y_off + (x + y) * (size * 0.5f) + (L - z) * (size * 0.85f);
        break;
    }
}
#endif

int main(int argc, char **argv)
{
    (void)argc; (void)argv;

    printf("Microtick rotation CA (z-axis, neighbour-only, closed cycle)\n");
    init_grid();
    int bits0 = count_bits();
    printf("L=%d  N=%d orientations/rev  bits0=%d\n", L, N_ORI, bits0);

#ifdef NO_SDL
    int revolutions = (argc >= 2) ? atoi(argv[1]) : 3;
    uint8_t *initial = (uint8_t *)malloc(TOTAL_CELLS);
    for (size_t i = 0; i < TOTAL_CELLS; i++) initial[i] = grid_curr[i].active;

    int bit_err = 0;
    for (int rev = 0; rev < revolutions; rev++) {
        for (int j = 0; j < N_ORI; j++) {
            prepare_next();
            advance();
            if (count_bits() != bits0) bit_err++;
        }
        int match = 0;
        for (size_t i = 0; i < TOTAL_CELLS; i++)
            if (grid_curr[i].active == initial[i]) match++;
        printf("Rev %2d end: bits=%d delta=%+d  exact_return=%s\n",
               rev + 1, count_bits(), count_bits() - bits0,
               (match == (int)TOTAL_CELLS) ? "YES" : "NO");
    }
    printf("Bit errors: %d\n", bit_err);
    free(initial);
    free(grid_curr); free(grid_next);
#else
    if (!SDL_Init(SDL_INIT_VIDEO)) { fprintf(stderr, "SDL init failed\n"); return 1; }
    int win_w = 900, win_h = 700;
    SDL_Window *window = SDL_CreateWindow(
        "Microtick Rotation CA (neighbour-only)", win_w, win_h, 0);
    SDL_Renderer *renderer = SDL_CreateRenderer(window, NULL);

    float iso_size = 2.8f;
    float x_off = win_w / 2.0f, y_off = win_h / 5.0f;
    int running = 1, paused = 0, step = 0;
    SDL_Event event;

    printf("=== CONTROLS ===\n");
    printf("[I] Iso [X] Top [Y] Front [Z] Side  [SPACE] Pause [R] Reset [ESC] Quit\n");

    while (running) {
        while (SDL_PollEvent(&event)) {
            if (event.type == SDL_EVENT_QUIT) running = 0;
            else if (event.type == SDL_EVENT_KEY_DOWN) {
                switch (event.key.key) {
                case SDLK_I: current_view = VIEW_ISO; break;
                case SDLK_X: current_view = VIEW_TOP_XY; break;
                case SDLK_Y: current_view = VIEW_FRONT_XZ; break;
                case SDLK_Z: current_view = VIEW_SIDE_YZ; break;
                case SDLK_SPACE: paused = !paused; break;
                case SDLK_R:
                    free(grid_curr); free(grid_next);
                    init_grid(); step = 0;
                    printf("Reset! bits=%d\n", count_bits());
                    break;
                case SDLK_ESCAPE: running = 0; break;
                default: break;
                }
            }
        }

        if (!paused) {
            prepare_next();
            advance();
            step++;
            if (step % 50 == 0)
                printf("phase %5d/%d  bits=%d delta=%+d\n",
                       phase_j, N_ORI, count_bits(), count_bits() - bits0);
        }

        SDL_SetRenderDrawColor(renderer, 12, 12, 18, 255);
        SDL_RenderClear(renderer);
        for (int z = L - 1; z >= 0; z--)
            for (int y = 0; y < L; y++)
                for (int x = 0; x < L; x++)
                    if (grid_curr[IDX(x, y, z)].active) {
                        float sx, sy;
                        project_view(x, y, z, x_off, y_off, iso_size, &sx, &sy);
                        SDL_FRect r = { sx - iso_size * 0.5f, sy - iso_size * 0.5f,
                                        iso_size + 0.5f, iso_size + 0.5f };
                        SDL_SetRenderDrawColor(renderer, 40, 180, 100, 255);
                        SDL_RenderFillRect(renderer, &r);
                    }
        SDL_RenderPresent(renderer);
        SDL_Delay(16);
    }
    free(grid_curr); free(grid_next);
    SDL_DestroyRenderer(renderer);
    SDL_DestroyWindow(window);
    SDL_Quit();
#endif
    return 0;
}
#endif /* TEST_MICROTICK */
