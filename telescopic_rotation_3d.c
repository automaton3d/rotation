/*
 * telescopic_rotation_3d.c -- Closed telescopic cycle of discrete z-axis
 * rotations in 3D, with SDL3 visualization.
 *
 * Rotation is about the z-axis, so every z-plane rotates independently by
 * the same 2D transform.  The angular schedule is a closed cycle of N
 * orientations theta_j = 2*pi*j/N, j = 0..N (N ~ 2*pi*L), with R_0 = R_N = I.
 *
 * The current state is advanced by the *relative* transform
 *
 *     G_{j+1} = (R_{j+1} R_j^{-1}) G_j,
 *
 * with each R_k = Q^{q_k} . P(delta_k):
 *   Q            exact 90 deg turn about the centre (integer, bijective);
 *   q_k          quarter turns from theta = q*(pi/2) + delta, |delta|<=pi/4;
 *   P(delta)     Paeth 3-shear X.Y.X on the small residual delta.
 *
 * Every shear / turn is an exact bijection, so R_j^{-1} R_j = I as a
 * permutation and, by induction, G_j = R_j G_0.  Therefore:
 *   - bits are conserved exactly;
 *   - after each revolution G_N = G_0 bit-for-bit (no crumbling);
 *   - the geometric error at any phase is the fixed rasterization error of
 *     R_j and does NOT accumulate over revolutions.
 *
 * Each step is applied as dual-grid updates grid_curr -> grid_next -> swap.
 * Only the `active` bit moves; every destination reads a single source cell
 * (toroidal wrap).
 *
 * NOTE: the per-line shift tables are a deterministic function of the global
 * clock j alone (a rotation *schedule*), not grid-derived state.  A fully
 * cell-local variant would realise each shear with a control wave and
 * in-cell accumulators; that refinement is orthogonal to the telescopic
 * closure demonstrated here.
 *
 * Build (MSVC, SDL):
 *   cl /Ox /W3 telescopic_rotation_3d.c /I"...SDL3\include" SDL3.lib /link /SUBSYSTEM:CONSOLE
 * Build (headless):
 *   cl /Ox /W3 /DNO_SDL telescopic_rotation_3d.c
 *   gcc -O2 -DNO_SDL -o telescopic_rotation_3d telescopic_rotation_3d.c -lm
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

static uint8_t *grid_curr;
static uint8_t *grid_next;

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

/* ------------------------------------------------------------------ */
/*  Dual-grid primitives                                              */
/* ------------------------------------------------------------------ */
static void swap_grids(void)
{
    uint8_t *t = grid_curr; grid_curr = grid_next; grid_next = t;
}

/* x-shear: for every (y,z), row is circularly shifted by shift[y]. */
static void shear_x(const int shift[L])
{
    for (int z = 0; z < L; z++)
        for (int y = 0; y < L; y++) {
            int s = ((shift[y] % L) + L) % L;
            for (int x = 0; x < L; x++) {
                int src = ((x - s) % L + L) % L;
                grid_next[IDX(x, y, z)] = grid_curr[IDX(src, y, z)];
            }
        }
    swap_grids();
}

/* y-shear: for every (x,z), column is circularly shifted by shift[x]. */
static void shear_y(const int shift[L])
{
    for (int z = 0; z < L; z++)
        for (int x = 0; x < L; x++) {
            int s = ((shift[x] % L) + L) % L;
            for (int y = 0; y < L; y++) {
                int src = ((y - s) % L + L) % L;
                grid_next[IDX(x, y, z)] = grid_curr[IDX(x, src, z)];
            }
        }
    swap_grids();
}

/* Exact +90 deg turn about MID in each z-plane: (x,y) -> ((L-y)%L, x). */
static void quarter_turn(int times)
{
    times = ((times % 4) + 4) % 4;
    for (int t = 0; t < times; t++) {
        for (int z = 0; z < L; z++)
            for (int y = 0; y < L; y++)
                for (int x = 0; x < L; x++) {
                    int nx = (L - y) % L;
                    grid_next[IDX(nx, x, z)] = grid_curr[IDX(x, y, z)];
                }
        swap_grids();
    }
}

static void neg(const int in[L], int out[L])
{
    for (int i = 0; i < L; i++) out[i] = -in[i];
}
static void diff(const int a[L], const int b[L], int out[L])
{
    for (int i = 0; i < L; i++) out[i] = a[i] - b[i];
}

/* G_j -> G_{j+1} = Q^{q_{j+1}} P(d_{j+1}) P(d_j)^{-1} Q^{-q_j} G_j. */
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

/* Prepare tables for the next macro-step. */
static void prepare_next(void)
{
    int jn = phase_j + 1;
    double th_next = (jn >= N_ORI) ? 0.0 : 2.0 * M_PI * jn / N_ORI;
    q_n = paeth_shifts(th_next, sx_n, sy_n);
}

/* ------------------------------------------------------------------ */
static void init_grid(void)
{
    grid_curr = (uint8_t *)calloc(TOTAL_CELLS, 1);
    grid_next = (uint8_t *)calloc(TOTAL_CELLS, 1);
    if (!grid_curr || !grid_next) { fprintf(stderr, "OOM\n"); exit(1); }

    int half  = L / 4;
    int start = MID - half;
    int end   = start + L / 2;

    for (int z = start; z < end; z++)
        for (int y = start; y < end; y++)
            for (int x = start; x < end; x++)
                grid_curr[IDX(x, y, z)] = 1;

    /* asymmetric marker for orientation */
    for (int z = start; z < start + 2; z++)
        for (int y = start; y < start + 2; y++)
            for (int x = end; x < end + 3 && x < L; x++)
                grid_curr[IDX(x, y, z)] = 1;

    N_ORI  = (int)lround(2.0 * M_PI * L);
    phase_j = 0;
    q_j = paeth_shifts(0.0, sx_j, sy_j);   /* R_0 = I */
}

static int count_bits(void)
{
    int n = 0;
    for (size_t i = 0; i < TOTAL_CELLS; i++) n += grid_curr[i];
    return n;
}

/* ================================================================== */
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

/* ================================================================== */
#ifndef TEST_TELESCOPIC
int main(int argc, char **argv)
{
    (void)argc; (void)argv;

    printf("Telescopic rotation CA (z-axis, closed cycle)\n");
    init_grid();
    int bits0 = count_bits();
    printf("L=%d  N=%d orientations/rev  bits0=%d\n", L, N_ORI, bits0);

#ifdef NO_SDL
    int revolutions = (argc >= 2) ? atoi(argv[1]) : 3;
    uint8_t *initial = (uint8_t *)malloc(TOTAL_CELLS);
    memcpy(initial, grid_curr, TOTAL_CELLS);

    int bit_err = 0;
    for (int rev = 0; rev < revolutions; rev++) {
        for (int j = 0; j < N_ORI; j++) {
            prepare_next();
            advance();
            if (count_bits() != bits0) bit_err++;
        }
        int match = 0;
        for (size_t i = 0; i < TOTAL_CELLS; i++)
            if (grid_curr[i] == initial[i]) match++;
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
        "Telescopic Rotation CA (closed cycle)", win_w, win_h, 0);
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
                    if (grid_curr[IDX(x, y, z)]) {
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
#endif /* TEST_TELESCOPIC */
