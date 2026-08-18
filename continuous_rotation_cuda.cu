/*
 * continuous_rotation_cuda.cu — Versão corrigida e funcional
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <cuda_runtime.h>

#ifndef NO_SDL
#include <SDL3/SDL.h>
#endif

#ifndef L
#define L 160
#endif

#define MID (L / 2)
#define TOTAL_CELLS ((size_t)L * L * L)
#define IDX(x, y, z) ((size_t)(z) * L * L + (size_t)(y) * L + (size_t)(x))

typedef struct {
    uint8_t active;
    int32_t acc_x, acc_y;
    int32_t inc_x, inc_y;
    int8_t  dir_x, dir_y;
} ACCell;

typedef enum { VIEW_ISO, VIEW_TOP_XY, VIEW_FRONT_XZ, VIEW_SIDE_YZ } ViewMode;

static int TAN_Q, SIN_Q, global_phase = 0;
static ViewMode current_view = VIEW_ISO;

static ACCell *d_curr = NULL, *d_next = NULL, *h_grid = NULL;

static int isqrt_int(long long n) {
    if (n <= 0) return 0;
    long long r = 0, bit = 1LL<<60;
    while (bit > n) bit >>= 2;
    while (bit) {
        if (n >= r + bit) { n -= r + bit; r = (r>>1) + bit; }
        else r >>= 1;
        bit >>= 2;
    }
    return (int)r;
}

__global__ void init_kernel(ACCell* grid, int tan_p, int sin_ps) {
    int x = blockIdx.x*blockDim.x + threadIdx.x;
    int y = blockIdx.y*blockDim.y + threadIdx.y;
    int z = blockIdx.z*blockDim.z + threadIdx.z;
    if (x>=L || y>=L || z>=L) return;

    size_t idx = IDX(x,y,z);
    ACCell* c = &grid[idx];
    int m = L/2;
    int dy = y-m, dx = x-m;
    c->acc_x = c->acc_y = 0;
    c->inc_x = abs(dy)*tan_p;
    c->inc_y = abs(dx)*sin_ps;
    c->dir_x = (dy>0)? -1 : (dy<0)? 1 : 0;
    c->dir_y = (dx>0)? 1 : (dx<0)? -1 : 0;
    c->active = (abs(x-m)<L/4 && abs(y-m)<L/4 && abs(z-m)<L/4) ? 1 : 0;
}

/*
__global__ void step_kernel(ACCell* curr, ACCell* next, int phase, int tq, int sq) {
    int x = blockIdx.x*blockDim.x + threadIdx.x;
    int y = blockIdx.y*blockDim.y + threadIdx.y;
    int z = blockIdx.z*blockDim.z + threadIdx.z;
    if (x>=L||y>=L||z>=L) return;

    size_t idx = IDX(x,y,z);
    ACCell me = curr[idx];
    ACCell* out = &next[idx];

    out->inc_x = me.inc_x; out->inc_y = me.inc_y;
    out->dir_x = me.dir_x; out->dir_y = me.dir_y;

    int fire = 0, na;
    switch (phase) {
    case 0:
        out->acc_y = me.acc_y;
        na = me.acc_x + me.inc_x;
        fire = (na >= tq);
        if (fire) na -= tq;
        out->acc_x = na;
        break;
    case 1:
        out->acc_x = me.acc_x;
        na = me.acc_y + me.inc_y;
        fire = (na >= sq);
        if (fire) na -= sq;
        out->acc_y = na;
        break;
    case 2:
        out->acc_x = me.acc_x; out->acc_y = me.acc_y;
        fire = (me.inc_x > 0 && me.acc_x < me.inc_x);
        break;
    }
    if (fire && ((phase==0 || phase==2) ? me.dir_x : me.dir_y)) {
        int s = (phase==1) ? (y - me.dir_y + L)%L : (x - me.dir_x + L)%L;
        out->active = (phase==1) ? curr[IDX(x,s,z)].active : curr[IDX(s,y,z)].active;
    } else {
        out->active = me.active;
    }
}
    */

__global__ void step_kernel(ACCell* curr, ACCell* next, int phase, int tq, int sq) {
    int x = blockIdx.x * blockDim.x + threadIdx.x;
    int y = blockIdx.y * blockDim.y + threadIdx.y;
    int z = blockIdx.z * blockDim.z + threadIdx.z;
    if (x >= L || y >= L || z >= L) return;

    size_t idx = IDX(x, y, z);
    ACCell me = curr[idx];
    ACCell* out = &next[idx];

    // Ancoragem cinemática original da malha
    out->inc_x = me.inc_x; out->inc_y = me.inc_y;
    out->dir_x = me.dir_x; out->dir_y = me.dir_y;

    int fire = 0, na;
    switch (phase) {
    case 0:
        out->acc_y = me.acc_y;
        na = me.acc_x + me.inc_x;
        fire = (na >= tq);
        if (fire) na -= tq;
        out->acc_x = na;
        break;
    case 1:
        out->acc_x = me.acc_x;
        na = me.acc_y + me.inc_y;
        fire = (na >= sq);
        if (fire) na -= sq;
        out->acc_y = na;
        break;
    case 2:
        out->acc_x = me.acc_x; out->acc_y = me.acc_y;
        fire = (me.inc_x > 0 && me.acc_x < me.inc_x);
        break;
    }

    // Transporte original (Pull puro) - Garante reversibilidade e massa constante
    if (fire && ((phase == 0 || phase == 2) ? me.dir_x : me.dir_y)) {
        int s = (phase == 1) ? (y - me.dir_y + L) % L : (x - me.dir_x + L) % L;
        out->active = (phase == 1) ? curr[IDX(x, s, z)].active : curr[IDX(s, y, z)].active;
    } else {
        out->active = me.active;
    }
}

static void cuda_setup() {
    cudaMalloc(&d_curr, TOTAL_CELLS*sizeof(ACCell));
    cudaMalloc(&d_next, TOTAL_CELLS*sizeof(ACCell));
    h_grid = (ACCell*)calloc(TOTAL_CELLS, sizeof(ACCell));

    dim3 b(16,8,4), g((L+15)/16, (L+7)/8, (L+3)/4);

    long long sp = L, sq = (long long)L*L;
    TAN_Q = sq + isqrt_int(sq*sq - sp*sp);
    SIN_Q = sq;

    init_kernel<<<g,b>>>(d_curr, sp, sp);
    cudaDeviceSynchronize();
    cudaMemcpy(d_next, d_curr, TOTAL_CELLS*sizeof(ACCell), cudaMemcpyDeviceToDevice);
}

static void step_ca_cuda() {
    dim3 b(16,8,4), g((L+15)/16, (L+7)/8, (L+3)/4);
    step_kernel<<<g,b>>>(d_curr, d_next, global_phase, TAN_Q, SIN_Q);

    ACCell* tmp = d_curr; d_curr = d_next; d_next = tmp;
    global_phase = (global_phase + 1) % 3;
}

static void copy_to_host() {
    cudaMemcpy(h_grid, d_curr, TOTAL_CELLS*sizeof(ACCell), cudaMemcpyDeviceToHost);
}

static int count_bits_host() {
    int n = 0;
    for (size_t i = 0; i < TOTAL_CELLS; i++) n += h_grid[i].active;
    return n;
}

/* Rendering */
/* ====================== RENDERING ====================== */
/* ====================== RENDERING ====================== */
#ifndef NO_SDL
static void project_view(int x, int y, int z, float xo, float yo, float s, float* ox, float* oy) {
    float scale = s * (180.0f / L);   // normalização de tamanho

    switch (current_view) {
    case VIEW_ISO:
        *ox = xo + (x - y) * scale;
        *oy = yo + (x + y) * (scale * 0.5f) + (L - z) * (scale * 0.75f);
        break;
    case VIEW_TOP_XY:
        *ox = xo - L*scale*0.5f + x * scale;
        *oy = yo - L*scale*0.5f + y * scale;
        break;
    case VIEW_FRONT_XZ:
        *ox = xo - L*scale*0.5f + x * scale;
        *oy = yo - L*scale*0.5f + (L - z) * scale;
        break;
    case VIEW_SIDE_YZ:
        *ox = xo - L*scale*0.5f + y * scale;
        *oy = yo - L*scale*0.5f + (L - z) * scale;
        break;
    }
}

static void draw_axes(SDL_Renderer *renderer, float x_off, float y_off, float size) {
    float ox, oy, px, py;
    project_view(0, 0, 0, x_off, y_off, size, &ox, &oy);

    project_view(L, 0, 0, x_off, y_off, size, &px, &py);
    SDL_SetRenderDrawColor(renderer, 255, 80, 80, 255);
    SDL_RenderLine(renderer, ox, oy, px, py);

    project_view(0, L, 0, x_off, y_off, size, &px, &py);
    SDL_SetRenderDrawColor(renderer, 80, 255, 80, 255);
    SDL_RenderLine(renderer, ox, oy, px, py);

    project_view(0, 0, L, x_off, y_off, size, &px, &py);
    SDL_SetRenderDrawColor(renderer, 80, 160, 255, 255);
    SDL_RenderLine(renderer, ox, oy, px, py);
}

static void draw_cell_shape(SDL_Renderer* ren, float cx, float cy, float s, uint8_t r, uint8_t g, uint8_t b) {
    SDL_FRect rect = {cx - s*0.5f, cy - s*0.5f, s, s};
    SDL_SetRenderDrawColor(ren, r, g, b, 255);
    SDL_RenderFillRect(ren, &rect);
}
#endif

int main(int argc, char** argv) {
    printf("Continuous Rotation CA - CUDA (L=%d)\n", L);
    cuda_setup();

    copy_to_host();
    printf("Initial bits: %d\n", count_bits_host());

/* Dentro do main(), substitua a parte SDL por esta: */

#ifndef NO_SDL
    if (!SDL_Init(SDL_INIT_VIDEO)) {
        fprintf(stderr, "SDL_Init falhou: %s\n", SDL_GetError());
        return 1;
    }

    SDL_Window *window = SDL_CreateWindow("Continuous Rotation CA - CUDA", 1000, 820, SDL_WINDOW_RESIZABLE);
    if (!window) {
        fprintf(stderr, "SDL_CreateWindow falhou\n");
        return 1;
    }

    SDL_Renderer *renderer = SDL_CreateRenderer(window, NULL);
    if (!renderer) {
        fprintf(stderr, "SDL_CreateRenderer falhou\n");
        SDL_DestroyWindow(window);
        SDL_Quit();
        return 1;
    }

    float base_size = 3.6f;
    float x_off = 500.0f;
    float y_off = -100.0f; // Inicializado para a vista isométrica

    int running = 1, paused = 0, frame_skip = 0;
    SDL_Event event;

    printf("Controles:\n I = Isométrico\n X = Topo XY\n Y = Frontal XZ\n Z = Lateral YZ\n SPACE = Pause | ESC = Sair\n");

    while (running) {
        while (SDL_PollEvent(&event)) {
            if (event.type == SDL_EVENT_QUIT) running = 0;
            else if (event.type == SDL_EVENT_KEY_DOWN) {
                switch (event.key.key) {
                case SDLK_ESCAPE: running = 0; break;
                case SDLK_SPACE: paused = !paused; break;
                case SDLK_I: current_view = VIEW_ISO; break;
                case SDLK_X: current_view = VIEW_TOP_XY; break;
                case SDLK_Y: current_view = VIEW_FRONT_XZ; break;
                case SDLK_Z: current_view = VIEW_SIDE_YZ; break;
                }
            }
        }

        if (!paused) {
            step_ca_cuda(); step_ca_cuda(); step_ca_cuda();
        }

        if (++frame_skip % 5 == 0) {
            SDL_SetRenderDrawColor(renderer, 8, 8, 22, 255);
            SDL_RenderClear(renderer);

            // Ajuste dinâmico dos offsets de tela baseados no modo de visualização
            if (current_view == VIEW_ISO) {
                x_off = 500.0f;
                y_off = -100.0f; // Preserva o ajuste manual para o Isométrico
            } else {
                x_off = 500.0f;  // Centro horizontal da tela (1000 / 2)
                y_off = 410.0f;  // Centro vertical da tela (820 / 2)
            }

            copy_to_host();
            draw_axes(renderer, x_off, y_off, base_size);

            float cell_size = base_size * (190.0f / L);

            for (int z = L-1; z >= 0; z -= 2)
                for (int y = 0; y < L; y += 2)
                    for (int x = 0; x < L; x += 2)
                        if (h_grid[IDX(x,y,z)].active) {
                            float sx, sy;
                            project_view(x, y, z, x_off, y_off, base_size, &sx, &sy);
                            draw_cell_shape(renderer, sx, sy, cell_size, 75, 235, 155);
                        }

            SDL_RenderPresent(renderer);
        }
        SDL_Delay(1);
    }

    SDL_DestroyRenderer(renderer);
    SDL_DestroyWindow(window);
    SDL_Quit();
#endif

    cudaFree(d_curr);
    cudaFree(d_next);
    free(h_grid);
    return 0;
}