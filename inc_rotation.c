#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>

#define L 64
#define MID (L/2)
#define TOTAL_CELLS ((size_t)L*L)

typedef struct {
    uint8_t active;
    int disp_x;
    int disp_y;
} Cell;

Cell *grid_curr;
Cell *grid_next;

// deslocamento discreto estilo Paeth
int discrete_step(int dist, int p, int q) {
    int acc = 0, steps = 0;
    for (int i = 0; i < dist; i++) {
        acc += p;
        if (acc >= q) {
            acc -= q;
            steps++;
        }
    }
    return steps;
}

void step_isotropic_ca(int p, int q) {
    for (int y = 0; y < L; y++) {
        for (int x = 0; x < L; x++) {
            size_t idx = (size_t)y*L + x;
            grid_next[idx].active = 0;
        }
    }

    for (int y = 0; y < L; y++) {
        for (int x = 0; x < L; x++) {
            size_t idx = (size_t)y*L + x;
            if (grid_curr[idx].active) {
                int dx = x - MID;
                int dy = y - MID;

                // deslocamentos discretos em x e y
                int disp_x = discrete_step(abs(dx), p, q);
                int disp_y = discrete_step(abs(dy), p, q);

                int nx = (dx >= 0 ? MID + disp_x : MID - disp_x);
                int ny = (dy >= 0 ? MID + disp_y : MID - disp_y);

                if (nx >= 0 && nx < L && ny >= 0 && ny < L) {
                    size_t nidx = (size_t)ny*L + nx;
                    grid_next[nidx].active = 1;
                }
            }
        }
    }

    Cell *tmp = grid_curr; grid_curr = grid_next; grid_next = tmp;
}

void init_grid() {
    grid_curr = (Cell*)calloc(TOTAL_CELLS, sizeof(Cell));
    grid_next = (Cell*)calloc(TOTAL_CELLS, sizeof(Cell));

    // quadrado inicial no centro
    for (int y = MID-5; y <= MID+5; y++) {
        for (int x = MID-5; x <= MID+5; x++) {
            grid_curr[y*L + x].active = 1;
        }
    }
}

void print_grid() {
    for (int y = 0; y < L; y++) {
        for (int x = 0; x < L; x++) {
            printf("%c", grid_curr[y*L + x].active ? '#' : '.');
        }
        printf("\n");
    }
    printf("\n");
}

int main(int argc, char **argv) {
    if (argc < 3) {
        printf("Uso: %s p q\n", argv[0]);
        return 1;
    }
    int p = atoi(argv[1]);
    int q = atoi(argv[2]);

    init_grid();
    print_grid();

    for (int step = 0; step < 10; step++) {
        step_isotropic_ca(p, q);
        print_grid();
    }

    free(grid_curr); free(grid_next);
    return 0;
}
