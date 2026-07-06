#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <SDL3/SDL.h>

#define L 256
#define MID (L / 2)
#define TOTAL_CELLS ((size_t)L * L * L)

typedef struct {
    uint8_t active;
    int16_t rx;
    int16_t ry;
    int16_t target_rx;
    int16_t target_ry;
    uint8_t phase;
    uint8_t age;
} ACCell;

typedef enum {
    VIEW_ISO = 0,
    VIEW_TOP_XY,
    VIEW_FRONT_XZ,
    VIEW_SIDE_YZ
} ViewMode;

ACCell *grid_curr;
ACCell *grid_next;

int global_p = 1;
int global_q = 4;
ViewMode current_view = VIEW_TOP_XY;

#define IDX(x, y, z) ((size_t)(z) * L * L + (size_t)(y) * L + (size_t)(x))

// ============================================================
// MODO 1: ROTAÇÃO TANGENCIAL COM AMORTECEDOR
// ============================================================
void step_orbital_rotation_fixed() {
    memset(grid_next, 0, TOTAL_CELLS * sizeof(ACCell));

    for (int z = 0; z < L; z++) {
        for (int y = 0; y < L; y++) {
            for (int x = 0; x < L; x++) {
                size_t idx = IDX(x, y, z);
                ACCell curr = grid_curr[idx];
                
                if (!curr.active) continue;

                int cm_x = curr.rx, cm_y = curr.ry;
                int count = 1;
                
                int dx[] = {1, -1, 0, 0};
                int dy[] = {0, 0, 1, -1};
                
                for (int i = 0; i < 4; i++) {
                    int nx = x + dx[i];
                    int ny = y + dy[i];
                    if (nx >= 0 && nx < L && ny >= 0 && ny < L) {
                        ACCell neighbor = grid_curr[IDX(nx, ny, z)];
                        if (neighbor.active) {
                            cm_x += neighbor.rx;
                            cm_y += neighbor.ry;
                            count++;
                        }
                    }
                }
                
                cm_x = (cm_x + count/2) / count;
                cm_y = (cm_y + count/2) / count;
                
                int vx = curr.rx - cm_x;
                int vy = curr.ry - cm_y;
                
                if (vx == 0 && vy == 0) {
                    grid_next[idx].active = 1;
                    grid_next[idx].rx = curr.rx;
                    grid_next[idx].ry = curr.ry;
                    grid_next[idx].phase = curr.phase;
                    grid_next[idx].age = curr.age;
                    continue;
                }
                
                int fx = -vy;
                int fy = vx;
                
                int step_x = 0, step_y = 0;
                if (fx > 0) step_x = 1;
                else if (fx < 0) step_x = -1;
                if (fy > 0) step_y = 1;
                else if (fy < 0) step_y = -1;
                
                int nx = x + step_x;
                int ny = y + step_y;
                int new_rx = curr.rx + step_x;
                int new_ry = curr.ry + step_y;
                int dist_nova = new_rx * new_rx + new_ry * new_ry;
                
                int max_dist = 900;
                int pode_mover = 1;
                
                if (dist_nova > max_dist) {
                    pode_mover = 0;
                }
                
                if (pode_mover && nx >= 0 && nx < L && ny >= 0 && ny < L) {
                    size_t nidx = IDX(nx, ny, z);
                    if (!grid_next[nidx].active) {
                        grid_next[nidx].active = 1;
                        grid_next[nidx].rx = new_rx;
                        grid_next[nidx].ry = new_ry;
                        grid_next[nidx].phase = (curr.phase + 1) % 4;
                        grid_next[nidx].age = curr.age + 1;
                    } else {
                        grid_next[idx].active = 1;
                        grid_next[idx].rx = curr.rx;
                        grid_next[idx].ry = curr.ry;
                        grid_next[idx].phase = curr.phase;
                        grid_next[idx].age = curr.age;
                    }
                } else {
                    grid_next[idx].active = 1;
                    grid_next[idx].rx = curr.rx;
                    grid_next[idx].ry = curr.ry;
                    grid_next[idx].phase = curr.phase;
                    grid_next[idx].age = curr.age;
                }
            }
        }
    }

    ACCell *tmp = grid_curr;
    grid_curr = grid_next;
    grid_next = tmp;
}

// ============================================================
// MODO 2: GRADIENTE
// ============================================================
void step_gradient_rotation() {
    memset(grid_next, 0, TOTAL_CELLS * sizeof(ACCell));

    for (int z = 0; z < L; z++) {
        for (int y = 0; y < L; y++) {
            for (int x = 0; x < L; x++) {
                size_t idx = IDX(x, y, z);
                ACCell curr = grid_curr[idx];
                
                if (!curr.active) continue;

                int grad_x = 0, grad_y = 0;
                int count = 0;
                
                int dx[] = {1, -1, 0, 0};
                int dy[] = {0, 0, 1, -1};
                
                for (int i = 0; i < 4; i++) {
                    int nx = x + dx[i];
                    int ny = y + dy[i];
                    if (nx >= 0 && nx < L && ny >= 0 && ny < L) {
                        ACCell neighbor = grid_curr[IDX(nx, ny, z)];
                        if (neighbor.active) {
                            grad_x += neighbor.rx - curr.rx;
                            grad_y += neighbor.ry - curr.ry;
                            count++;
                        }
                    }
                }
                
                if (count == 0) {
                    grid_next[idx].active = 1;
                    grid_next[idx].rx = curr.rx;
                    grid_next[idx].ry = curr.ry;
                    grid_next[idx].phase = curr.phase;
                    grid_next[idx].age = curr.age;
                    continue;
                }
                
                grad_x = (grad_x + count/2) / count;
                grad_y = (grad_y + count/2) / count;
                
                int fx = -grad_y;
                int fy = grad_x;
                
                int step_x = 0, step_y = 0;
                if (fx > 0) step_x = 1;
                else if (fx < 0) step_x = -1;
                if (fy > 0) step_y = 1;
                else if (fy < 0) step_y = -1;
                
                int nx = x + step_x;
                int ny = y + step_y;
                
                if (nx >= 0 && nx < L && ny >= 0 && ny < L) {
                    size_t nidx = IDX(nx, ny, z);
                    if (!grid_next[nidx].active) {
                        grid_next[nidx].active = 1;
                        grid_next[nidx].rx = curr.rx + step_x;
                        grid_next[nidx].ry = curr.ry + step_y;
                        grid_next[nidx].phase = (curr.phase + 1) % 4;
                        grid_next[nidx].age = curr.age + 1;
                    } else {
                        grid_next[idx].active = 1;
                        grid_next[idx].rx = curr.rx;
                        grid_next[idx].ry = curr.ry;
                        grid_next[idx].phase = curr.phase;
                        grid_next[idx].age = curr.age;
                    }
                } else {
                    grid_next[idx].active = 1;
                    grid_next[idx].rx = curr.rx;
                    grid_next[idx].ry = curr.ry;
                    grid_next[idx].phase = curr.phase;
                    grid_next[idx].age = curr.age;
                }
            }
        }
    }

    ACCell *tmp = grid_curr;
    grid_curr = grid_next;
    grid_next = tmp;
}

// ============================================================
// MODO 3: ONDA DE FASE
// ============================================================
void step_wave_rotation() {
    memset(grid_next, 0, TOTAL_CELLS * sizeof(ACCell));

    for (int z = 0; z < L; z++) {
        for (int y = 0; y < L; y++) {
            for (int x = 0; x < L; x++) {
                size_t idx = IDX(x, y, z);
                ACCell curr = grid_curr[idx];
                
                if (!curr.active) continue;

                int phase_diff = 0;
                int dx[] = {1, -1, 0, 0};
                int dy[] = {0, 0, 1, -1};
                
                for (int i = 0; i < 4; i++) {
                    int nx = x + dx[i];
                    int ny = y + dy[i];
                    if (nx >= 0 && nx < L && ny >= 0 && ny < L) {
                        ACCell neighbor = grid_curr[IDX(nx, ny, z)];
                        if (neighbor.active) {
                            int diff = neighbor.phase - curr.phase;
                            if (diff > 2) diff -= 4;
                            if (diff < -2) diff += 4;
                            phase_diff += diff;
                        }
                    }
                }
                
                int step_x = 0, step_y = 0;
                
                if (phase_diff > 0) {
                    if (curr.ry > 0) step_x = -1;
                    else if (curr.ry < 0) step_x = 1;
                    if (curr.rx < 0) step_y = -1;
                    else if (curr.rx > 0) step_y = 1;
                } else if (phase_diff < 0) {
                    if (curr.ry > 0) step_x = 1;
                    else if (curr.ry < 0) step_x = -1;
                    if (curr.rx < 0) step_y = 1;
                    else if (curr.rx > 0) step_y = -1;
                }
                
                int nx = x + step_x;
                int ny = y + step_y;
                
                if (nx >= 0 && nx < L && ny >= 0 && ny < L) {
                    size_t nidx = IDX(nx, ny, z);
                    if (!grid_next[nidx].active) {
                        grid_next[nidx].active = 1;
                        grid_next[nidx].rx = curr.rx + step_x;
                        grid_next[nidx].ry = curr.ry + step_y;
                        grid_next[nidx].phase = (curr.phase + 1) % 4;
                        grid_next[nidx].age = curr.age + 1;
                    } else {
                        grid_next[idx].active = 1;
                        grid_next[idx].rx = curr.rx;
                        grid_next[idx].ry = curr.ry;
                        grid_next[idx].phase = curr.phase;
                        grid_next[idx].age = curr.age;
                    }
                } else {
                    grid_next[idx].active = 1;
                    grid_next[idx].rx = curr.rx;
                    grid_next[idx].ry = curr.ry;
                    grid_next[idx].phase = curr.phase;
                    grid_next[idx].age = curr.age;
                }
            }
        }
    }

    ACCell *tmp = grid_curr;
    grid_curr = grid_next;
    grid_next = tmp;
}

// ============================================================
// MODO 4: CARRINHO (movimento circular em 4 passos)
// ============================================================
void step_cart_rotation() {
    memset(grid_next, 0, TOTAL_CELLS * sizeof(ACCell));

    for (int z = 0; z < L; z++) {
        for (int y = 0; y < L; y++) {
            for (int x = 0; x < L; x++) {
                size_t idx = IDX(x, y, z);
                ACCell curr = grid_curr[idx];
                
                if (!curr.active) continue;

                int cm_x = curr.rx, cm_y = curr.ry;
                int count = 1;
                
                int dx[] = {1, -1, 0, 0};
                int dy[] = {0, 0, 1, -1};
                
                for (int i = 0; i < 4; i++) {
                    int nx = x + dx[i];
                    int ny = y + dy[i];
                    if (nx >= 0 && nx < L && ny >= 0 && ny < L) {
                        ACCell neighbor = grid_curr[IDX(nx, ny, z)];
                        if (neighbor.active) {
                            cm_x += neighbor.rx;
                            cm_y += neighbor.ry;
                            count++;
                        }
                    }
                }
                
                cm_x = (cm_x + count/2) / count;
                cm_y = (cm_y + count/2) / count;
                
                int rx = curr.rx;
                int ry = curr.ry;
                
                int step_x = 0, step_y = 0;
                int phase = curr.phase % 4;
                
                if (phase == 0) {
                    if (ry > 0) step_x = 1;
                    else step_x = -1;
                } else if (phase == 1) {
                    if (rx > 0) step_y = 1;
                    else step_y = -1;
                } else if (phase == 2) {
                    if (ry > 0) step_x = -1;
                    else step_x = 1;
                } else {
                    if (rx > 0) step_y = -1;
                    else step_y = 1;
                }
                
                int new_rx = rx + step_x;
                int new_ry = ry + step_y;
                int dist = new_rx * new_rx + new_ry * new_ry;
                
                if (dist > 600) {
                    step_x = 0;
                    step_y = 0;
                }
                
                int nx = x + step_x;
                int ny = y + step_y;
                
                if (nx >= 0 && nx < L && ny >= 0 && ny < L) {
                    size_t nidx = IDX(nx, ny, z);
                    if (!grid_next[nidx].active) {
                        grid_next[nidx].active = 1;
                        grid_next[nidx].rx = rx + step_x;
                        grid_next[nidx].ry = ry + step_y;
                        grid_next[nidx].phase = (phase + 1) % 4;
                        grid_next[nidx].age = curr.age + 1;
                    } else {
                        grid_next[idx].active = 1;
                        grid_next[idx].rx = rx;
                        grid_next[idx].ry = ry;
                        grid_next[idx].phase = phase;
                        grid_next[idx].age = curr.age;
                    }
                } else {
                    grid_next[idx].active = 1;
                    grid_next[idx].rx = rx;
                    grid_next[idx].ry = ry;
                    grid_next[idx].phase = phase;
                    grid_next[idx].age = curr.age;
                }
            }
        }
    }

    ACCell *tmp = grid_curr;
    grid_curr = grid_next;
    grid_next = tmp;
}

// ============================================================
// INICIALIZAÇÃO
// ============================================================
void init_cube() {
    grid_curr = (ACCell *)calloc(TOTAL_CELLS, sizeof(ACCell));
    grid_next = (ACCell *)calloc(TOTAL_CELLS, sizeof(ACCell));

    int half = 20;
    int start = MID - half;
    int end = MID + half;

    for (int z = start; z < end; z++) {
        for (int y = start; y < end; y++) {
            for (int x = start; x < end; x++) {
                size_t idx = IDX(x, y, z);
                grid_curr[idx].active = 1;
                grid_curr[idx].rx = x - MID;
                grid_curr[idx].ry = y - MID;
                grid_curr[idx].target_rx = x - MID;
                grid_curr[idx].target_ry = y - MID;
                grid_curr[idx].phase = 0;
                grid_curr[idx].age = 0;
            }
        }
    }
}

// ============================================================
// PROJEÇÃO E DESENHO
// ============================================================
void project_view(int x, int y, int z, float x_offset, float y_offset, float size, float *out_x, float *out_y) {
    switch (current_view) {
        case VIEW_TOP_XY:
            *out_x = x_offset - (L * size * 0.5f) + (float)x * size;
            *out_y = y_offset - (L * size * 0.5f) + (float)y * size + (L * size * 0.5f);
            break;
        case VIEW_FRONT_XZ:
            *out_x = x_offset - (L * size * 0.5f) + (float)x * size;
            *out_y = y_offset - (L * size * 0.5f) + (float)(L - z) * size + (L * size * 0.5f);
            break;
        case VIEW_SIDE_YZ:
            *out_x = x_offset - (L * size * 0.5f) + (float)y * size;
            *out_y = y_offset - (L * size * 0.5f) + (float)(L - z) * size + (L * size * 0.5f);
            break;
        case VIEW_ISO:
        default:
            *out_x = x_offset + (float)(x - MID - (y - MID)) * size;
            *out_y = y_offset + (float)(x - MID + y - MID) * (size * 0.5f) - (float)(z - MID) * (size * 0.85f);
            break;
    }
}

void draw_axes(SDL_Renderer *renderer, float x_offset, float y_offset, float size) {
    float ox, oy, px, py;
    project_view(MID, MID, MID, x_offset, y_offset, size, &ox, &oy);

    project_view(MID + 30, MID, MID, x_offset, y_offset, size, &px, &py);
    SDL_SetRenderDrawColor(renderer, 245, 65, 65, 255);
    SDL_RenderLine(renderer, ox, oy, px, py);

    project_view(MID, MID + 30, MID, x_offset, y_offset, size, &px, &py);
    SDL_SetRenderDrawColor(renderer, 65, 245, 65, 255);
    SDL_RenderLine(renderer, ox, oy, px, py);

    project_view(MID, MID, MID + 30, x_offset, y_offset, size, &px, &py);
    SDL_SetRenderDrawColor(renderer, 65, 125, 255, 255);
    SDL_RenderLine(renderer, ox, oy, px, py);

    SDL_SetRenderDrawColor(renderer, 255, 255, 255, 200);
    SDL_FRect circle = {ox - 3, oy - 3, 6, 6};
    SDL_RenderFillRect(renderer, &circle);
}

void draw_cell(SDL_Renderer *renderer, float cx, float cy, float size, uint8_t r, uint8_t g, uint8_t b) {
    if (current_view != VIEW_ISO) {
        SDL_FRect rect = {cx - size * 0.5f, cy - size * 0.5f, size + 0.5f, size + 0.5f};
        SDL_SetRenderDrawColor(renderer, r, g, b, 255);
        SDL_RenderFillRect(renderer, &rect);
    } else {
        float half = size * 0.5f;
        SDL_Vertex vertices[4];
        vertices[0] = (SDL_Vertex){{cx, cy - half}, {r / 255.0f, g / 255.0f, b / 255.0f, 1.0f}};
        vertices[1] = (SDL_Vertex){{cx + size, cy}, {r / 255.0f, g / 255.0f, b / 255.0f, 1.0f}};
        vertices[2] = (SDL_Vertex){{cx, cy + half}, {r / 255.0f, g / 255.0f, b / 255.0f, 1.0f}};
        vertices[3] = (SDL_Vertex){{cx - size, cy}, {r / 255.0f, g / 255.0f, b / 255.0f, 1.0f}};
        int indices[6] = {0, 1, 2, 0, 2, 3};
        SDL_RenderGeometry(renderer, NULL, vertices, 4, indices, 6);
    }
}

// ============================================================
// MAIN
// ============================================================
int main(int argc, char **argv) {
    printf("\n=== ROTAÇÃO EMERGENTE COM VIZINHANÇA VON NEUMANN ===\n");
    printf("Apenas 4 vizinhos: cima, baixo, esquerda, direita\n");
    printf("================================================\n\n");

    if (!SDL_Init(SDL_INIT_VIDEO)) {
        fprintf(stderr, "Erro ao inicializar SDL\n");
        return 1;
    }

    int win_w = 900, win_h = 800;
    SDL_Window *window = SDL_CreateWindow("Rotação Emergente - Von Neumann", win_w, win_h, 0);
    if (!window) {
        fprintf(stderr, "Erro ao criar janela\n");
        SDL_Quit();
        return 1;
    }

    SDL_Renderer *renderer = SDL_CreateRenderer(window, NULL);
    if (!renderer) {
        fprintf(stderr, "Erro ao criar renderizador\n");
        SDL_DestroyWindow(window);
        SDL_Quit();
        return 1;
    }

    init_cube();

    int running = 1, step = 0;
    SDL_Event event;
    float size = 1.2f;
    float x_off = (float)win_w / 2.0f;
    float y_off = (float)win_h / 2.0f;

    printf("=== CONTROLES ===\n");
    printf("[1] Orbital (tangencial com amortecedor)\n");
    printf("[2] Gradiente\n");
    printf("[3] Onda de fase\n");
    printf("[4] Carrinho (circular em 4 passos)\n");
    printf("[X] Vista TOP (XY)\n");
    printf("[I] Vista Isométrica\n");
    printf("[SPACE] Resetar\n");
    printf("[ESC] Sair\n");
    printf("================\n\n");

    int mode = 1;

    while (running) {
        while (SDL_PollEvent(&event)) {
            if (event.type == SDL_EVENT_QUIT) {
                running = 0;
            } else if (event.type == SDL_EVENT_KEY_DOWN) {
                switch (event.key.key) {
                    case 49: // '1'
                        mode = 1;
                        printf("Modo: Orbital (tangencial com amortecedor)\n");
                        break;
                    case 50: // '2'
                        mode = 2;
                        printf("Modo: Gradiente\n");
                        break;
                    case 51: // '3'
                        mode = 3;
                        printf("Modo: Onda de fase\n");
                        break;
                    case 52: // '4'
                        mode = 4;
                        printf("Modo: Carrinho (circular em 4 passos)\n");
                        break;
                    case 120: case 88: // X
                        current_view = VIEW_TOP_XY;
                        printf("Vista TOP\n");
                        break;
                    case 105: case 73: // I
                        current_view = VIEW_ISO;
                        printf("Vista Isométrica\n");
                        break;
                    case 121: case 89: // Y
                        current_view = VIEW_FRONT_XZ;
                        printf("Vista FRONT\n");
                        break;
                    case 122: case 90: // Z
                        current_view = VIEW_SIDE_YZ;
                        printf("Vista SIDE\n");
                        break;
                    case 32: // SPACE
                        free(grid_curr);
                        free(grid_next);
                        init_cube();
                        step = 0;
                        printf("Resetado!\n");
                        break;
                    case 27: // ESC
                        running = 0;
                        break;
                }
            }
        }

        // Executa 5 passos por frame
        for (int i = 0; i < 5; i++) {
            if (mode == 1) step_orbital_rotation_fixed();
            else if (mode == 2) step_gradient_rotation();
            else if (mode == 3) step_wave_rotation();
            else if (mode == 4) step_cart_rotation();
            step++;
        }

        SDL_SetRenderDrawColor(renderer, 12, 12, 18, 255);
        SDL_RenderClear(renderer);
        draw_axes(renderer, x_off, y_off, size);

        for (int z = L - 1; z >= 0; z--) {
            for (int y = 0; y < L; y++) {
                for (int x = 0; x < L; x++) {
                    if (grid_curr[IDX(x, y, z)].active) {
                        float sx, sy;
                        project_view(x, y, z, x_off, y_off, size, &sx, &sy);

                        uint8_t age = grid_curr[IDX(x, y, z)].age;
                        uint8_t r = 40 + age * 3;
                        uint8_t g = 180 - age * 2;
                        uint8_t b = 100 + age * 2;

                        draw_cell(renderer, sx, sy, size, r, g, b);
                    }
                }
            }
        }

        SDL_RenderPresent(renderer);
        SDL_Delay(16);
    }

    free(grid_curr);
    free(grid_next);
    SDL_DestroyRenderer(renderer);
    SDL_DestroyWindow(window);
    SDL_Quit();
    return 0;
}