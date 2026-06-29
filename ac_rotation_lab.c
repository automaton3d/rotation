#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>

typedef uint8_t Cell;

typedef struct {
    Cell* grid_a;
    Cell* grid_b;
    int L;
    int stride_y;
    int stride_z;
} CARotation;

static inline int get_bit(Cell cell) { return cell & 1; }
static inline void set_bit(Cell* cell, int value) {
    if (value) *cell |= 1; else *cell &= ~1;
}

void init_ca(CARotation* ca, int L) {
    ca->L = L;
    ca->stride_y = L;
    ca->stride_z = L * L;
    
    size_t total = (size_t)L * L * L;
    ca->grid_a = (Cell*)calloc(total, sizeof(Cell));
    ca->grid_b = (Cell*)calloc(total, sizeof(Cell));
    
    int center = L / 2;
    int cube_size = L / 2; // <-- CUBO L/2
    int start = center - cube_size / 2;
    int end = start + cube_size;
    
    // Cubo base
    for (int z = start; z < end; z++) {
        for (int y = start; y < end; y++) {
            for (int x = start; x < end; x++) {
                int idx = z * ca->stride_z + y * ca->stride_y + x;
                ca->grid_a[idx] = 1;
            }
        }
    }
    
    // Bandeira assimétrica
    for (int z = start; z < start + 2; z++) {
        for (int y = start; y < start + 2; y++) {
            for (int x = end; x < end + 3 && x < L; x++) {
                int idx = z * ca->stride_z + y * ca->stride_y + x;
                ca->grid_a[idx] = 1;
            }
        }
    }
    printf("Objeto inicializado (Cubo %dx%dx%d)\n", cube_size, cube_size, cube_size);
}

void generate_y_counter(CARotation* ca) {
    int L = ca->L, stride_y = ca->stride_y, stride_z = ca->stride_z;
    for (int z = 0; z < L; z++)
        for (int x = 0; x < L; x++)
            ca->grid_b[z * stride_z + 0 * stride_y + x] = 0;
            
    for (int z = 0; z < L; z++) {
        for (int y = 1; y < L; y++) {
            for (int x = 0; x < L; x++) {
                int idx = z * stride_z + y * stride_y + x;
                int idx_above = z * stride_z + (y - 1) * stride_y + x;
                int counter = (ca->grid_b[idx_above] >> 1) & 3;
                ca->grid_b[idx] = (((counter + 1) & 3) << 1);
            }
        }
    }
}

void shear_x(CARotation* ca) {
    Cell* src = ca->grid_a;
    Cell* dst = (Cell*)calloc((size_t)ca->L * ca->L * ca->L, sizeof(Cell));
    int L = ca->L, stride_y = ca->stride_y, stride_z = ca->stride_z;
    
    for (int z = 1; z < L - 1; z++) {
        for (int y = 1; y < L - 1; y++) {
            for (int x = 1; x < L - 1; x++) {
                int idx = z * stride_z + y * stride_y + x;
                if (!get_bit(src[idx])) continue;
                int counter = (ca->grid_b[idx] >> 1) & 3;
                int dx = (counter == 1 || counter == 2) ? 1 : 0;
                int dest_x = x + dx;
                set_bit(&dst[z * stride_z + y * stride_y + (dest_x < L - 1 ? dest_x : x)], 1);
            }
        }
    }
    size_t total = (size_t)L * L * L;
    for (size_t i = 0; i < total; i++) ca->grid_a[i] = dst[i];
    free(dst);
}

void generate_x_counter(CARotation* ca) {
    int L = ca->L, stride_y = ca->stride_y, stride_z = ca->stride_z;
    for (int z = 0; z < L; z++)
        for (int y = 0; y < L; y++)
            ca->grid_b[z * stride_z + y * stride_y + 0] = 0;
            
    for (int z = 0; z < L; z++) {
        for (int y = 0; y < L; y++) {
            for (int x = 1; x < L; x++) {
                int idx = z * stride_z + y * stride_y + x;
                int idx_left = z * stride_z + y * stride_y + (x - 1);
                int counter = (ca->grid_b[idx_left] >> 1) & 3;
                ca->grid_b[idx] = (((counter + 1) & 3) << 1);
            }
        }
    }
}

void shear_y(CARotation* ca) {
    Cell* src = ca->grid_a;
    Cell* dst = (Cell*)calloc((size_t)ca->L * ca->L * ca->L, sizeof(Cell));
    int L = ca->L, stride_y = ca->stride_y, stride_z = ca->stride_z;
    
    for (int z = 1; z < L - 1; z++) {
        for (int y = 1; y < L - 1; y++) {
            for (int x = 1; x < L - 1; x++) {
                int idx = z * stride_z + y * stride_y + x;
                if (!get_bit(src[idx])) continue;
                int counter = (ca->grid_b[idx] >> 1) & 3;
                int dy = (counter == 1 || counter == 2) ? 1 : 0;
                int dest_y = y + dy;
                set_bit(&dst[z * stride_z + (dest_y < L - 1 ? dest_y : y) * stride_y + x], 1);
            }
        }
    }
    size_t total = (size_t)L * L * L;
    for (size_t i = 0; i < total; i++) ca->grid_a[i] = dst[i];
    free(dst);
}

void rotate_paeth(CARotation* ca) {
    generate_y_counter(ca); shear_x(ca);
    generate_x_counter(ca); shear_y(ca);
    generate_y_counter(ca); shear_x(ca);
}

int count_bits(Cell* grid, int L) {
    int count = 0;
    size_t total = (size_t)L * L * L;
    for (size_t i = 0; i < total; i++) count += get_bit(grid[i]);
    return count;
}

void save_state(Cell* grid, int L, const char* filename) {
    FILE* f = fopen(filename, "w");
    fprintf(f, "# L = %d\n# Bits: %d\nx y z\n", L, count_bits(grid, L));
    for (int z = 0; z < L; z++)
        for (int y = 0; y < L; y++)
            for (int x = 0; x < L; x++)
                if (get_bit(grid[z * L * L + y * L + x]))
                    fprintf(f, "%d %d %d\n", x, y, z);
    fclose(f);
}

int main() {
    CARotation ca;
    int L = 128; // <-- L=128
    
    init_ca(&ca, L);
    save_state(ca.grid_a, L, "before_rotation.dat");
    printf("Bits antes: %d\n", count_bits(ca.grid_a, L));
    
    rotate_paeth(&ca);
    
    save_state(ca.grid_a, L, "after_rotation.dat");
    printf("Bits depois: %d\n", count_bits(ca.grid_a, L));
    
    free(ca.grid_a);
    free(ca.grid_b);
    return 0;
}