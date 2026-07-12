/*
 * telescopic_rotation.c -- Closed telescopic cycle of discrete rotations (2D)
 *
 * Idea
 * ----
 * Pick N orientations theta_j = 2*pi*j/N, j = 0..N, with N ~ 2*pi*L.
 * For each orientation define a bijective permutation R_j built from
 * integer Paeth shears (three shears: X, Y, X).  Impose R_0 = R_N = I.
 *
 * We never store the original grid.  We keep only the current state and
 * advance it with the *relative* transform
 *
 *     G_{j+1} = (R_{j+1} R_j^{-1}) G_j.
 *
 * Because every shear is an exact circular shift, R_j^{-1} R_j = I as a
 * permutation, so by induction G_j = R_j G_0 for every j.  Hence:
 *
 *   - bits are conserved exactly (each shear is a bijection);
 *   - after a full revolution R_N = I, so G_N = G_0 bit-for-bit;
 *   - the geometric error at phase j is exactly the rasterization error
 *     of R_j, which is bounded and does NOT accumulate across revolutions.
 *
 * Each R_{j+1} R_j^{-1} expands to five shears (the two adjacent X shears
 * merge):
 *
 *   X(-sx_j) . Y(-sy_j) . X(sx_{j+1}-sx_j) . Y(sy_{j+1}) . X(sx_{j+1})
 *
 * where sx_k[y] = round(-tan(theta_k/2) * (y-MID))  (x-shear of row y)
 *       sy_k[x] = round( sin(theta_k)   * (x-MID))  (y-shear of col x).
 *
 * Each shear is applied as a dual-grid update grid_curr -> grid_next -> swap,
 * reading a single shifted source cell per destination (toroidal wrap).
 *
 * This file is the 2D validation prototype (single plane).  A 3D / SDL
 * version follows once the closure and bounded-error properties hold.
 *
 * Build (headless):
 *   gcc -O2 -DL=128 -o telescopic_rotation telescopic_rotation.c -lm
 * Run:
 *   ./telescopic_rotation [revolutions]
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>

#ifndef L
#define L 128
#endif

#define MID (L / 2)
#define TOTAL ((size_t)L * L)
#define IDX(x, y) ((size_t)(y) * L + (size_t)(x))

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static uint8_t *grid_curr;
static uint8_t *grid_next;

/* Per-line shift arrays for the residual rotation P(delta). */
static int sx_j[L],  sy_j[L];    /* residual of R_j     */
static int sx_n[L],  sy_n[L];    /* residual of R_{j+1} */
static int q_j;                  /* quarter turns of R_j     */
static int q_n;                  /* quarter turns of R_{j+1} */

/* ------------------------------------------------------------------ */
/*  Quarter-turn reduction: theta = q*(pi/2) + delta, |delta|<=pi/4   */
/*  Returns q in {0,1,2,3}; writes the residual Paeth shifts.         */
/* ------------------------------------------------------------------ */
static int paeth_shifts(double theta, int sx[L], int sy[L])
{
    double two_over_pi = 2.0 / M_PI;
    int q = (int)lround(theta * two_over_pi);
    double delta = theta - q * (M_PI / 2.0);   /* |delta| <= pi/4 */
    q = ((q % 4) + 4) % 4;

    double tan_half = tan(delta / 2.0);
    double sin_full = sin(delta);
    for (int i = 0; i < L; i++) {
        int d = i - MID;
        sx[i] = (int)lround(-tan_half * d);   /* x-shear of row i    */
        sy[i] = (int)lround( sin_full * d);   /* y-shear of column i */
    }
    return q;
}

/* ------------------------------------------------------------------ */
/*  Dual-grid shears (exact circular shifts => bijections)            */
/* ------------------------------------------------------------------ */
static void swap_grids(void)
{
    uint8_t *t = grid_curr; grid_curr = grid_next; grid_next = t;
}

/* x-shear: row y is circularly shifted by shift[y] along x. */
static void shear_x(const int shift[L])
{
    for (int y = 0; y < L; y++) {
        int s = ((shift[y] % L) + L) % L;
        for (int x = 0; x < L; x++) {
            int src = x - s;
            src = ((src % L) + L) % L;
            grid_next[IDX(x, y)] = grid_curr[IDX(src, y)];
        }
    }
    swap_grids();
}

/* y-shear: column x is circularly shifted by shift[x] along y. */
static void shear_y(const int shift[L])
{
    for (int x = 0; x < L; x++) {
        int s = ((shift[x] % L) + L) % L;
        for (int y = 0; y < L; y++) {
            int src = y - s;
            src = ((src % L) + L) % L;
            grid_next[IDX(x, y)] = grid_curr[IDX(x, src)];
        }
    }
    swap_grids();
}

static void neg(const int in[L], int out[L])
{
    for (int i = 0; i < L; i++) out[i] = -in[i];
}

static void diff(const int a[L], const int b[L], int out[L])
{
    for (int i = 0; i < L; i++) out[i] = a[i] - b[i];
}

/* Exact +90 deg turn about MID on the torus: (x,y) -> ((L-y)%L, x). */
static void quarter_turn(int times)
{
    times = ((times % 4) + 4) % 4;
    for (int t = 0; t < times; t++) {
        for (int y = 0; y < L; y++)
            for (int x = 0; x < L; x++) {
                int nx = ((L - y) % L);
                int ny = x;
                grid_next[IDX(nx, ny)] = grid_curr[IDX(x, y)];
            }
        swap_grids();
    }
}

/*
 * Advance G_j -> G_{j+1} = R_{j+1} R_j^{-1} G_j, with
 *   R_k = Q^{q_k} . P(delta_k),   P = X.Y.X (Paeth on residual).
 * So R_{j+1} R_j^{-1} =
 *   Q^{q_{j+1}} . [P(delta_{j+1}) P(delta_j)^{-1}] . Q^{-q_j}.
 */
static void advance(void)
{
    int tmp[L];

    quarter_turn(-q_j);                          /* Q^{-q_j}            */

    neg(sx_j, tmp);        shear_x(tmp);         /* X(-sx_j)            */
    neg(sy_j, tmp);        shear_y(tmp);         /* Y(-sy_j)            */
    diff(sx_n, sx_j, tmp); shear_x(tmp);         /* X(sx_{j+1}-sx_j)    */
                            shear_y(sy_n);       /* Y(sy_{j+1})         */
                            shear_x(sx_n);       /* X(sx_{j+1})         */

    quarter_turn(q_n);                           /* Q^{q_{j+1}}         */
}

/* ------------------------------------------------------------------ */
/*  Initial shape                                                     */
/* ------------------------------------------------------------------ */
static void init_shape(void)
{
    grid_curr = (uint8_t *)calloc(TOTAL, 1);
    grid_next = (uint8_t *)calloc(TOTAL, 1);
    if (!grid_curr || !grid_next) { fprintf(stderr, "OOM\n"); exit(1); }

    int half  = L / 4;
    int start = MID - half;
    int end   = start + L / 2;

    for (int y = start; y < end; y++)
        for (int x = start; x < end; x++)
            grid_curr[IDX(x, y)] = 1;

    /* asymmetric marker so orientation is visible */
    for (int y = start; y < start + 2; y++)
        for (int x = end; x < end + 3 && x < L; x++)
            grid_curr[IDX(x, y)] = 1;
}

static int count_bits(void)
{
    int n = 0;
    for (size_t i = 0; i < TOTAL; i++) n += grid_curr[i];
    return n;
}

/* Ground-truth nearest-neighbour rotation of a saved shape by theta. */
static int displaced_vs_ideal(const uint8_t *ref, double theta)
{
    double c = cos(theta), s = sin(theta);
    uint8_t *ideal = (uint8_t *)calloc(TOTAL, 1);
    for (int y = 0; y < L; y++) {
        for (int x = 0; x < L; x++) {
            if (!ref[IDX(x, y)]) continue;
            double dx = x - MID, dy = y - MID;
            int rx = (int)lround(c * dx - s * dy) + MID;
            int ry = (int)lround(s * dx + c * dy) + MID;
            rx = ((rx % L) + L) % L;
            ry = ((ry % L) + L) % L;
            ideal[IDX(rx, ry)] = 1;
        }
    }
    int diffc = 0;
    for (size_t i = 0; i < TOTAL; i++)
        if (grid_curr[i] != ideal[i]) diffc++;
    free(ideal);
    return diffc;
}

/* ------------------------------------------------------------------ */
int main(int argc, char **argv)
{
    int revolutions = 3;
    if (argc >= 2) revolutions = atoi(argv[1]);

    int N = (int)lround(2.0 * M_PI * L);   /* orientations per revolution */

    init_shape();
    int bits0 = count_bits();

    uint8_t *initial = (uint8_t *)malloc(TOTAL);
    memcpy(initial, grid_curr, TOTAL);

    printf("Telescopic rotation prototype (2D)\n");
    printf("L=%d  N=%d orientations/rev  bits0=%d\n\n", L, N, bits0);

    /* Probe phases where we record the geometric error each revolution,
     * to confirm the error at a given phase is identical every revolution. */
    int probes[4] = { N / 8, N / 4, N / 2, (3 * N) / 4 };
    int probe_err[4][64];
    int max_rev_store = revolutions < 64 ? revolutions : 64;

    int worst_disp = 0;
    int bit_err = 0;

    for (int rev = 0; rev < revolutions; rev++) {
        q_j = paeth_shifts(0.0, sx_j, sy_j);   /* R_0 = I */

        for (int j = 0; j < N; j++) {
            double th_next = 2.0 * M_PI * (j + 1) / N;
            if (j + 1 == N) th_next = 0.0;    /* force R_N = I exactly */
            q_n = paeth_shifts(th_next, sx_n, sy_n);

            advance();

            if (count_bits() != bits0) bit_err++;

            /* copy next -> current orientation tables */
            memcpy(sx_j, sx_n, sizeof(sx_j));
            memcpy(sy_j, sy_n, sizeof(sy_j));
            q_j = q_n;

            for (int p = 0; p < 4; p++) {
                if (j + 1 == probes[p] && rev < max_rev_store) {
                    double th = 2.0 * M_PI * probes[p] / N;
                    int d = displaced_vs_ideal(initial, th);
                    probe_err[p][rev] = d;
                    if (d > worst_disp) worst_disp = d;
                }
            }
        }

        /* End of revolution: must match initial exactly. */
        int match = 0;
        for (size_t i = 0; i < TOTAL; i++)
            if (grid_curr[i] == initial[i]) match++;
        int exact = (match == (int)TOTAL);
        printf("Rev %2d end: bits=%d delta=%+d  exact_return=%s (match=%d/%zu)\n",
               rev + 1, count_bits(), count_bits() - bits0,
               exact ? "YES" : "NO", match, TOTAL);
    }

    printf("\nBit errors across all steps: %d\n", bit_err);
    printf("Worst mid-revolution displacement vs ideal: %d cells "
           "(%.2f%% of object)\n",
           worst_disp, 100.0 * worst_disp / (2.0 * bits0));

    printf("\nGeometric error at fixed phases (should be identical every rev):\n");
    printf("  phase(deg) |");
    for (int rev = 0; rev < max_rev_store; rev++) printf("  rev%-2d", rev + 1);
    printf("\n");
    for (int p = 0; p < 4; p++) {
        printf("  %8.1f  |", 360.0 * probes[p] / N);
        for (int rev = 0; rev < max_rev_store; rev++)
            printf("  %5d", probe_err[p][rev]);
        printf("\n");
    }

    free(initial);
    free(grid_curr);
    free(grid_next);
    return 0;
}
