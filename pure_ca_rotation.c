#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <SDL3/SDL.h>

#define L 128
#define MID (L / 2)
#define TOTAL_CELLS ((size_t)L * L * L)

typedef enum {
    PHASE_SHEAR1 = 0,
    PHASE_SHEAR2,
    PHASE_SHEAR3,
    PHASE_FINISHED
} ACPhase;

typedef struct {
    uint8_t active;      
    uint8_t phase;       
    int16_t target_disp; 
} ACCell;

typedef enum {
    VIEW_ISO = 0,
    VIEW_TOP_XY,   // Tecla X
    VIEW_FRONT_XZ, // Tecla Y
    VIEW_SIDE_YZ   // Tecla Z
} ViewMode;

ACCell *grid_curr;
ACCell *grid_next;

int global_p = 1; 
int global_q = 2;
ViewMode current_view = VIEW_ISO;

#define IDX(x, y, z) ((size_t)(z) * L * L + (size_t)(y) * L + (size_t)(x))

int get_paeth_displacement(int dist, int p, int q) {
    int acc = 0, steps = 0;
    for (int i = 0; i < dist; i++) {
        acc += p;
        if (acc >= q) { acc -= q; steps++; }
    }
    return steps;
}

int is_entire_grid_ready(ACPhase current_phase) {
    for (size_t i = 0; i < TOTAL_CELLS; i++) {
        if (grid_curr[i].active && grid_curr[i].phase == current_phase && grid_curr[i].target_disp != 0) {
            return 0; 
        }
    }
    return 1;
}

void step_pure_ca() {
    ACPhase active_phase = PHASE_FINISHED;
    for (size_t i = 0; i < TOTAL_CELLS; i++) {
        if (grid_curr[i].active && grid_curr[i].phase < active_phase) {
            active_phase = grid_curr[i].phase;
        }
    }

    if (active_phase != PHASE_FINISHED && is_entire_grid_ready(active_phase)) {
        for (size_t i = 0; i < TOTAL_CELLS; i++) {
            if (grid_curr[i].active && grid_curr[i].phase == active_phase) {
                int x = (int)(i % L);
                int y = (int)((i % (L * L)) / L);
                
                grid_curr[i].phase++;
                grid_curr[i].target_disp = 0;

                if (grid_curr[i].phase == PHASE_SHEAR2) {
                    int dir_y = (x > MID) ? 1 : -1;
                    grid_curr[i].target_disp = get_paeth_displacement(abs(x - MID), global_p, global_q) * dir_y;
                } else if (grid_curr[i].phase == PHASE_SHEAR3) {
                    int dir_x = (y > MID) ? -1 : 1;
                    grid_curr[i].target_disp = get_paeth_displacement(abs(y - MID), global_p, global_q) * dir_x;
                }
            }
        }
        return;
    }

    for (int z = 0; z < L; z++) {
        for (int y = 0; y < L; y++) {
            for (int x = 0; x < L; x++) {
                size_t idx = IDX(x, y, z);
                ACCell *next = &grid_next[idx];
                
                next->active = 0;
                next->phase = grid_curr[idx].phase;
                next->target_disp = grid_curr[idx].target_disp;

                if (active_phase == PHASE_FINISHED) {
                    next->active = grid_curr[idx].active;
                    continue;
                }

                int ox = x;
                int oy = y;
                int should_check_move = 0;

                if (active_phase == PHASE_SHEAR1 || active_phase == PHASE_SHEAR3) {
                    int dist_y = abs(y - MID);
                    int total_disp = get_paeth_displacement(dist_y, global_p, global_q);
                    int dir_x = (y > MID) ? -1 : 1;
                    
                    if (total_disp > 0) {
                        ox = x - dir_x;
                        should_check_move = 1;
                    }
                } else if (active_phase == PHASE_SHEAR2) {
                    int dist_x = abs(x - MID);
                    int total_disp = get_paeth_displacement(dist_x, global_p, global_q);
                    int dir_y = (x > MID) ? 1 : -1;

                    if (total_disp > 0) {
                        oy = y - dir_y;
                        should_check_move = 1;
                    }
                }

                if (should_check_move) {
                    if (ox >= 0 && ox < L && oy >= 0 && oy < L) {
                        ACCell orig = grid_curr[IDX(ox, oy, z)];
                        if (orig.active && orig.phase == active_phase && orig.target_disp != 0) {
                            next->active = 1;
                            next->phase = orig.phase;
                            int step_dir = (orig.target_disp > 0) ? 1 : -1;
                            next->target_disp = orig.target_disp - step_dir;
                        }
                    }

                    ACCell curr = grid_curr[idx];
                    if (curr.active && (curr.target_disp == 0 || curr.phase != active_phase) && next->active == 0) {
                        next->active = 1;
                    }
                } else {
                    next->active = grid_curr[idx].active;
                }
            }
        }
    }

    ACCell *tmp = grid_curr; grid_curr = grid_next; grid_next = tmp;
}

void init_cube_ca() {
    grid_curr = (ACCell *)calloc(TOTAL_CELLS, sizeof(ACCell));
    grid_next = (ACCell *)calloc(TOTAL_CELLS, sizeof(ACCell));

    int half = L / 4;
    int start = MID - half;
    int end = start + L / 2;

    for (int z = start; z < end; z++) {
        for (int y = start; y < end; y++) {
            for (int x = start; x < end; x++) {
                size_t idx = IDX(x, y, z);
                grid_curr[idx].active = 1;
                grid_curr[idx].phase = PHASE_SHEAR1;
                
                int dir_x = (y > MID) ? -1 : 1;
                grid_curr[idx].target_disp = get_paeth_displacement(abs(y - MID), global_p, global_q) * dir_x;
            }
        }
    }

    // Antena indicadora tridimensional
    for (int z = end; z < end + 20 && z < L; z++) {
        for (int y = MID - 2; y < MID + 2; y++) {
            for (int x = MID - 2; x < MID + 2; x++) {
                size_t idx = IDX(x, y, z);
                grid_curr[idx].active = 1;
                grid_curr[idx].phase = PHASE_SHEAR1;
                grid_curr[idx].target_disp = get_paeth_displacement(abs(y - MID), global_p, global_q) * ((y > MID) ? -1 : 1);
            }
        }
    }
}

// Projeção Unificada (Isométrica + Ortográficas)
void project_view(int x, int y, int z, float x_offset, float y_offset, float size, float *out_x, float *out_y) {
    switch (current_view) {
        case VIEW_TOP_XY:   // Planta (X, Y)
            *out_x = x_offset - (L * size * 0.5f) + (float)x * size;
            *out_y = y_offset - (L * size * 0.5f) + (float)y * size + (L * size * 0.5f);
            break;
        case VIEW_FRONT_XZ: // Elevação Frontal (X, Z)
            *out_x = x_offset - (L * size * 0.5f) + (float)x * size;
            *out_y = y_offset - (L * size * 0.5f) + (float)(L - z) * size + (L * size * 0.5f);
            break;
        case VIEW_SIDE_YZ:  // Perfil Lateral (Y, Z)
            *out_x = x_offset - (L * size * 0.5f) + (float)y * size;
            *out_y = y_offset - (L * size * 0.5f) + (float)(L - z) * size + (L * size * 0.5f);
            break;
        case VIEW_ISO:
        default:            // Isométrica
            *out_x = x_offset + (float)(x - y) * size;
            *out_y = y_offset + (float)(x + y) * (size * 0.5f) + (float)(L - z) * (size * 0.85f);
            break;
    }
}

// Desenha os eixos adaptando-se dinamicamente à vista ativa
void draw_dynamic_axes(SDL_Renderer *renderer, float x_offset, float y_offset, float size) {
    float ox, oy, px, py;
    
    // Origem comum (0, 0, 0)
    project_view(0, 0, 0, x_offset, y_offset, size, &ox, &oy);

    // Eixo X (Vermelho)
    project_view(L, 0, 0, x_offset, y_offset, size, &px, &py);
    SDL_SetRenderDrawColor(renderer, 245, 65, 65, 255); 
    SDL_RenderLine(renderer, ox, oy, px, py);

    // Eixo Y (Verde)
    project_view(0, L, 0, x_offset, y_offset, size, &px, &py);
    SDL_SetRenderDrawColor(renderer, 65, 245, 65, 255); 
    SDL_RenderLine(renderer, ox, oy, px, py);

    // Eixo Z (Azul)
    project_view(0, 0, L, x_offset, y_offset, size, &px, &py);
    SDL_SetRenderDrawColor(renderer, 65, 125, 255, 255); 
    SDL_RenderLine(renderer, ox, oy, px, py);
}

void draw_cell_shape(SDL_Renderer *renderer, float cx, float cy, float size, uint8_t r, uint8_t g, uint8_t b) {
    if (current_view != VIEW_ISO) {
        SDL_FRect rect = {cx - size*0.5f, cy - size*0.5f, size + 0.5f, size + 0.5f};
        SDL_SetRenderDrawColor(renderer, r, g, b, 255);
        SDL_RenderFillRect(renderer, &rect);
    } else {
        SDL_Vertex vertices[4];
        vertices[0] = (SDL_Vertex){{cx, cy - size * 0.5f}, {r/(float)255, g/(float)255, b/(float)255, 1.0f}};
        vertices[1] = (SDL_Vertex){{cx + size, cy}, {r/(float)255, g/(float)255, b/(float)255, 1.0f}};
        vertices[2] = (SDL_Vertex){{cx, cy + size * 0.5f}, {r/(float)255, g/(float)255, b/(float)255, 1.0f}};
        vertices[3] = (SDL_Vertex){{cx - size, cy}, {r/(float)255, g/(float)255, b/(float)255, 1.0f}};
        int indices[6] = {0, 1, 2, 0, 2, 3};
        SDL_RenderGeometry(renderer, NULL, vertices, 4, indices, 6);
    }
}

int main(int argc, char **argv) {
    if (argc >= 3) { global_p = atoi(argv[1]); global_q = atoi(argv[2]); }
    if (!SDL_Init(SDL_INIT_VIDEO)) return 1;

    int win_w = 900; int win_h = 700;
    SDL_Window *window = SDL_CreateWindow("Multi-View 3D CA Analyzer", win_w, win_h, 0);
    SDL_Renderer *renderer = SDL_CreateRenderer(window, NULL);

    init_cube_ca();

    int running = 1;
    SDL_Event event;
    float iso_size = 2.8f; 
    float x_offset = (float)win_w / 2.0f;
    float y_offset = (float)win_h / 5.0f;

    printf("\n=== CONTROLES DE ANALISE ===\n");
    printf("[I] Vista Isometrica 3D\n");
    printf("[X] Vista Ortografica TOP (Plano X/Y)\n");
    printf("[Y] Vista Ortografica FRONT (Plano X/Z)\n");
    printf("[Z] Vista Ortografica SIDE (Plano Y/Z)\n===\n");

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
                    case SDLK_ESCAPE: running = 0; break;
                }
            }
        }

        step_pure_ca();

        SDL_SetRenderDrawColor(renderer, 12, 12, 18, 255);
        SDL_RenderClear(renderer);

        // Desenha os eixos projetados corretamente antes do cubo
        draw_dynamic_axes(renderer, x_offset, y_offset, iso_size);

        for (int z = L - 1; z >= 0; z--) {
            for (int y = 0; y < L; y++) {
                for (int x = 0; x < L; x++) {
                    ACCell c = grid_curr[IDX(x, y, z)];
                    if (c.active) {
                        float screen_x, screen_y;
                        project_view(x, y, z, x_offset, y_offset, iso_size, &screen_x, &screen_y);
                        
                        uint8_t r = 40, g = 180, b = 100;
                        if (c.phase == PHASE_SHEAR2) { r = 220; g = 140; b = 30; }
                        else if (c.phase == PHASE_SHEAR3) { r = 30; g = 120; b = 230; }
                        else if (c.phase == PHASE_FINISHED) { r = 150; g = 60; b = 200; }

                        draw_cell_shape(renderer, screen_x, screen_y, iso_size, r, g, b);
                    }
                }
            }
        }
        SDL_RenderPresent(renderer);
        SDL_Delay(16);
    }

    free(grid_curr); free(grid_next);
    SDL_DestroyRenderer(renderer); SDL_DestroyWindow(window); SDL_Quit();
    return 0;
}