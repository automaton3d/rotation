/*
 * cellular_rotation_3d.c -- Fully cell-clocked microtick realization of the
 * closed telescopic rotation cycle (z-axis, 3D), with SDL3 visualization.
 *
 * Every item of MUTABLE simulation control is cell state:
 *
 *   active  physical bit
 *   rem     neighbour moves still owed by the current line
 *   dir     direction of those moves
 *   phase   absolute discrete orientation j
 *   stage   shear within R_{j+1} R_j^{-1}
 *   micro   microtick within that shear
 *
 * The external engine calls only ca_tick().  There is no mutable global phase,
 * no mutable shift table, no global "busy" reduction, and no distant data read.
 * Every data move reads self or one immediate toroidal neighbour.
 *
 * The immutable RuleTable is part of the CA transition law, not simulation
 * state.  It maps (phase, line coordinate) to the integer Paeth shifts.  It is
 * constructed once from L and never modified during evolution.  Each cell uses
 * its own phase/stage fields to consult this rule.
 *
 * A shear lasts exactly 1 + floor(L/2) CA ticks:
 *   micro=0       load this line's (rem,dir) from the immutable rule;
 *   micro=1..L/2  move one neighbour step while rem>0, otherwise hold.
 * Every circular displacement is normalized to [-L/2,L/2], so this fixed local
 * duration is sufficient and all cells advance stage without a global barrier.
 *
 * Exact +90 degree turns use three integer shears:
 *
 *     Q = X(-y) . Y(+x) . X(-y)             (mod L).
 *
 * Therefore the complete telescopic transform is made only of local shears.
 * Since this engine realizes exactly the same R_j permutations as the direct
 * prototype, G_{j+1}=R_{j+1}R_j^{-1}G_j still closes at G_N=G_0 bit-for-bit.
 *
 * Build (headless):
 *   gcc -O2 -DNO_SDL -DL=32 -o cellular_rotation_3d cellular_rotation_3d.c -lm
 *   ./cellular_rotation_3d [revolutions]
 * Fidelity test:
 *   gcc -O2 -DNO_SDL -DTEST_CELLULAR -DL=16 -o cellfid cellular_rotation_3d.c -lm
 *   ./cellfid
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
#if L < 4
#error L must be at least 4
#endif

#define MID (L / 2)
#define SHEAR_MICROTICKS (L / 2)
#define TOTAL_CELLS ((size_t)L * L * L)
#define IDX(x, y, z) ((size_t)(z) * L * L + (size_t)(y) * L + (size_t)(x))

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef enum { AXIS_X = 0, AXIS_Y = 1 } Axis;
typedef enum { VIEW_ISO = 0, VIEW_TOP_XY, VIEW_FRONT_XZ, VIEW_SIDE_YZ } ViewMode;

typedef struct {
    uint8_t active;
    int8_t dir;
    uint8_t stage;
    int32_t rem;
    uint32_t phase;
    uint32_t micro;
} Cell;

/* Immutable after build_rule().  This is transition-law data, not CA state. */
typedef struct {
    uint32_t count;
    uint8_t *q;
    int32_t *sx;
    int32_t *sy;
} RuleTable;

static Cell *grid_curr;
static Cell *grid_next;
static RuleTable rule;

#ifndef NO_SDL
static ViewMode current_view = VIEW_ISO;
#endif

static int32_t *rule_sx(uint32_t phase)
{
    return &rule.sx[(size_t)phase * L];
}

static int32_t *rule_sy(uint32_t phase)
{
    return &rule.sy[(size_t)phase * L];
}

static void build_rule(void)
{
    rule.count = (uint32_t)lround(2.0 * M_PI * L);
    rule.q = (uint8_t *)malloc(rule.count * sizeof(*rule.q));
    rule.sx = (int32_t *)malloc((size_t)rule.count * L * sizeof(*rule.sx));
    rule.sy = (int32_t *)malloc((size_t)rule.count * L * sizeof(*rule.sy));
    if (!rule.q || !rule.sx || !rule.sy) { fprintf(stderr, "OOM rule\n"); exit(1); }

    for (uint32_t phase = 0; phase < rule.count; phase++) {
        double theta = 2.0 * M_PI * phase / rule.count;
        int q = (int)lround(theta * (2.0 / M_PI));
        double delta = theta - q * (M_PI / 2.0);
        double tan_half = tan(delta / 2.0);
        double sin_full = sin(delta);
        rule.q[phase] = (uint8_t)(((q % 4) + 4) % 4);
        for (int i = 0; i < L; i++) {
            int d = i - MID;
            rule_sx(phase)[i] = (int32_t)lround(-tan_half * d);
            rule_sy(phase)[i] = (int32_t)lround( sin_full * d);
        }
    }
}

static void free_rule(void)
{
    free(rule.q); free(rule.sx); free(rule.sy);
    memset(&rule, 0, sizeof(rule));
}

static uint8_t stage_count(uint32_t phase)
{
    uint32_t next = (phase + 1) % rule.count;
    int inverse_turns = (4 - rule.q[phase]) % 4;
    return (uint8_t)(3 * inverse_turns + 5 + 3 * rule.q[next]);
}

/* Return the axis and line displacement for one cell's current stage. */
static void stage_spec(uint32_t phase, uint8_t stage, int x, int y,
                       Axis *axis, int *shift)
{
    uint32_t next = (phase + 1) % rule.count;
    int inverse_turns = (4 - rule.q[phase]) % 4;
    int inverse_stages = 3 * inverse_turns;

    if (stage < inverse_stages) {
        switch (stage % 3) {
        case 0: *axis = AXIS_X; *shift = -y; return;
        case 1: *axis = AXIS_Y; *shift =  x; return;
        default:*axis = AXIS_X; *shift = -y; return;
        }
    }

    int residual = stage - inverse_stages;
    if (residual < 5) {
        switch (residual) {
        case 0: *axis = AXIS_X; *shift = -rule_sx(phase)[y]; return;
        case 1: *axis = AXIS_Y; *shift = -rule_sy(phase)[x]; return;
        case 2: *axis = AXIS_X;
                *shift = rule_sx(next)[y] - rule_sx(phase)[y]; return;
        case 3: *axis = AXIS_Y; *shift =  rule_sy(next)[x]; return;
        default:*axis = AXIS_X; *shift =  rule_sx(next)[y]; return;
        }
    }

    switch ((residual - 5) % 3) {
    case 0: *axis = AXIS_X; *shift = -y; return;
    case 1: *axis = AXIS_Y; *shift =  x; return;
    default:*axis = AXIS_X; *shift = -y; return;
    }
}

static int normalized_count(int shift, int *dir)
{
    int effective = ((shift % L) + L) % L;
    if (effective > L / 2) effective -= L;
    *dir = (effective > 0) - (effective < 0);
    return effective >= 0 ? effective : -effective;
}

static void swap_grids(void)
{
    Cell *tmp = grid_curr; grid_curr = grid_next; grid_next = tmp;
}

/* One complete synchronous CA update. */
static void ca_tick(void)
{
    for (int z = 0; z < L; z++)
        for (int y = 0; y < L; y++)
            for (int x = 0; x < L; x++) {
                size_t at = IDX(x, y, z);
                Cell in = grid_curr[at];
                Cell *out = &grid_next[at];
                Axis axis;
                int shift;
                stage_spec(in.phase, in.stage, x, y, &axis, &shift);
                *out = in;

                if (in.micro == 0) {
                    int dir;
                    out->rem = normalized_count(shift, &dir);
                    out->dir = (int8_t)dir;
                    out->micro = 1;
                    continue;
                }

                if (in.rem > 0) {
                    int sx = x, sy = y;
                    if (axis == AXIS_X) sx = ((x - in.dir) % L + L) % L;
                    else                sy = ((y - in.dir) % L + L) % L;
                    out->active = grid_curr[IDX(sx, sy, z)].active;
                    out->rem = in.rem - 1;
                }

                if (in.micro == SHEAR_MICROTICKS) {
                    out->rem = 0;
                    out->dir = 0;
                    out->micro = 0;
                    if ((uint8_t)(in.stage + 1) == stage_count(in.phase)) {
                        out->stage = 0;
                        out->phase = (in.phase + 1) % rule.count;
                    } else {
                        out->stage = (uint8_t)(in.stage + 1);
                    }
                } else {
                    out->micro = in.micro + 1;
                }
            }
    swap_grids();
}

#ifndef TEST_CELLULAR
/* UI batching only: physics itself advances exclusively through ca_tick(). */
static uint64_t advance_orientation(void)
{
    uint32_t start = grid_curr[0].phase;
    uint64_t ticks = 0;
    do { ca_tick(); ticks++; } while (grid_curr[0].phase == start);
    return ticks;
}
#endif

static void init_grid(void)
{
    grid_curr = (Cell *)calloc(TOTAL_CELLS, sizeof(Cell));
    grid_next = (Cell *)calloc(TOTAL_CELLS, sizeof(Cell));
    if (!grid_curr || !grid_next) { fprintf(stderr, "OOM grid\n"); exit(1); }

    int half = L / 4;
    int start = MID - half;
    int end = start + L / 2;
    for (int z = start; z < end; z++)
        for (int y = start; y < end; y++)
            for (int x = start; x < end; x++)
                grid_curr[IDX(x, y, z)].active = 1;

    for (int z = start; z < start + 2; z++)
        for (int y = start; y < start + 2; y++)
            for (int x = end; x < end + 3 && x < L; x++)
                grid_curr[IDX(x, y, z)].active = 1;
}

static int count_bits(void)
{
    int total = 0;
    for (size_t i = 0; i < TOTAL_CELLS; i++) total += grid_curr[i].active;
    return total;
}

#if defined(NO_SDL) || defined(TEST_CELLULAR)
static int controller_consensus(void)
{
    Cell c = grid_curr[0];
    for (size_t i = 1; i < TOTAL_CELLS; i++)
        if (grid_curr[i].phase != c.phase ||
            grid_curr[i].stage != c.stage ||
            grid_curr[i].micro != c.micro)
            return 0;
    return 1;
}
#endif

/* ================================================================== */
#ifdef TEST_CELLULAR
static uint8_t *ref_curr, *ref_next;
static void ref_swap(void){ uint8_t *t=ref_curr; ref_curr=ref_next; ref_next=t; }
static void ref_shear_x(const int32_t shift[L]){
    for(int z=0;z<L;z++)for(int y=0;y<L;y++){int s=((shift[y]%L)+L)%L;
        for(int x=0;x<L;x++){int src=((x-s)%L+L)%L;
            ref_next[IDX(x,y,z)]=ref_curr[IDX(src,y,z)];}}
    ref_swap();
}
static void ref_shear_y(const int32_t shift[L]){
    for(int z=0;z<L;z++)for(int x=0;x<L;x++){int s=((shift[x]%L)+L)%L;
        for(int y=0;y<L;y++){int src=((y-s)%L+L)%L;
            ref_next[IDX(x,y,z)]=ref_curr[IDX(x,src,z)];}}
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
static void ref_advance(uint32_t phase){
    uint32_t next=(phase+1)%rule.count;
    int32_t tmp[L];
    ref_quarter(-rule.q[phase]);
    for(int i=0;i<L;i++) tmp[i]=-rule_sx(phase)[i];
    ref_shear_x(tmp);
    for(int i=0;i<L;i++) tmp[i]=-rule_sy(phase)[i];
    ref_shear_y(tmp);
    for(int i=0;i<L;i++) tmp[i]=rule_sx(next)[i]-rule_sx(phase)[i];
    ref_shear_x(tmp);
    ref_shear_y(rule_sy(next));
    ref_shear_x(rule_sx(next));
    ref_quarter(rule.q[next]);
}

int main(void)
{
    build_rule(); init_grid();
    printf("Cell-clocked CA fidelity test  L=%d  N=%u\n", L, rule.count);

    ref_curr=(uint8_t*)malloc(TOTAL_CELLS); ref_next=(uint8_t*)malloc(TOTAL_CELLS);
    uint8_t *initial=(uint8_t*)malloc(TOTAL_CELLS);
    for(size_t i=0;i<TOTAL_CELLS;i++){
        ref_curr[i]=grid_curr[i].active; initial[i]=grid_curr[i].active;
    }
    int bits0=count_bits(), bit_errors=0, control_errors=0, mismatches=0;
    uint64_t microticks=0;

    for(uint32_t j=0;j<rule.count;j++){
        uint32_t phase=grid_curr[0].phase;
        ref_advance(phase);
        uint64_t expected=(uint64_t)stage_count(phase)*(SHEAR_MICROTICKS+1);
        for(uint64_t t=0;t<expected;t++){
            ca_tick(); microticks++;
            if(count_bits()!=bits0) bit_errors++;
            if(!controller_consensus()) control_errors++;
        }
        if(grid_curr[0].phase!=(phase+1)%rule.count) control_errors++;
        for(size_t i=0;i<TOTAL_CELLS;i++)
            if(grid_curr[i].active!=ref_curr[i]){mismatches++;break;}
    }

    int exact=1;
    for(size_t i=0;i<TOTAL_CELLS;i++)
        if(grid_curr[i].active!=initial[i]){exact=0;break;}

    printf("microticks executed  : %llu\n", (unsigned long long)microticks);
    printf("cell control consensus: %s\n", control_errors==0?"YES":"NO");
    printf("bits every microtick  : %s\n", bit_errors==0?"INVARIANT":"CHANGED");
    printf("cellular == direct    : %s (%d mismatched orientations)\n",
           mismatches==0?"YES":"NO", mismatches);
    printf("exact return G_N=G_0 : %s\n", exact?"YES":"NO");
    printf("RESULT: %s\n",
           (control_errors==0&&bit_errors==0&&mismatches==0&&exact)?"PASS":"FAIL");

    free(initial);free(ref_curr);free(ref_next);free(grid_curr);free(grid_next);free_rule();
    return (control_errors==0&&bit_errors==0&&mismatches==0&&exact)?0:1;
}

#else
#ifndef NO_SDL
static void project_view(int x,int y,int z,float xo,float yo,float size,float *ox,float *oy)
{
    switch(current_view){
    case VIEW_TOP_XY:*ox=xo-L*size*.5f+x*size;*oy=yo-L*size*.5f+y*size+L*size*.5f;break;
    case VIEW_FRONT_XZ:*ox=xo-L*size*.5f+x*size;*oy=yo-L*size*.5f+(L-z)*size+L*size*.5f;break;
    case VIEW_SIDE_YZ:*ox=xo-L*size*.5f+y*size;*oy=yo-L*size*.5f+(L-z)*size+L*size*.5f;break;
    default:*ox=xo+(x-y)*size;*oy=yo+(x+y)*(size*.5f)+(L-z)*(size*.85f);break;
    }
}
#endif

int main(int argc,char **argv)
{
#ifndef NO_SDL
    (void)argc; (void)argv;
#endif
    build_rule(); init_grid();
    int bits0=count_bits();
    printf("Cell-clocked rotation CA (all mutable control in cells)\n");
    printf("L=%d  N=%u orientations/rev  bits0=%d\n",L,rule.count,bits0);

#ifdef NO_SDL
    int revolutions=(argc>=2)?atoi(argv[1]):3;
    uint8_t *initial=(uint8_t*)malloc(TOTAL_CELLS);
    for(size_t i=0;i<TOTAL_CELLS;i++)initial[i]=grid_curr[i].active;
    int bit_errors=0,control_errors=0;
    uint64_t ticks=0;
    for(int rev=0;rev<revolutions;rev++){
        for(uint32_t j=0;j<rule.count;j++){
            ticks+=advance_orientation();
            if(count_bits()!=bits0)bit_errors++;
            if(!controller_consensus())control_errors++;
        }
        int match=1;
        for(size_t i=0;i<TOTAL_CELLS;i++)if(grid_curr[i].active!=initial[i]){match=0;break;}
        printf("Rev %2d end: bits=%d delta=%+d exact_return=%s phase=%u\n",
               rev+1,count_bits(),count_bits()-bits0,match?"YES":"NO",grid_curr[0].phase);
    }
    printf("Microticks: %llu  bit errors: %d  control errors: %d\n",
           (unsigned long long)ticks,bit_errors,control_errors);
    free(initial);
#else
    if(!SDL_Init(SDL_INIT_VIDEO)){fprintf(stderr,"SDL init failed\n");return 1;}
    int ww=900,wh=700,running=1,paused=0,steps=0;float size=2.8f,xo=ww/2.0f,yo=wh/5.0f;
    SDL_Window *window=SDL_CreateWindow("Cell-clocked Rotation CA",ww,wh,0);
    SDL_Renderer *renderer=SDL_CreateRenderer(window,NULL);SDL_Event event;
    printf("[I] Iso [X] Top [Y] Front [Z] Side [SPACE] Pause [R] Reset [ESC] Quit\n");
    while(running){
        while(SDL_PollEvent(&event)){
            if(event.type==SDL_EVENT_QUIT)running=0;
            else if(event.type==SDL_EVENT_KEY_DOWN)switch(event.key.key){
                case SDLK_I:current_view=VIEW_ISO;break;case SDLK_X:current_view=VIEW_TOP_XY;break;
                case SDLK_Y:current_view=VIEW_FRONT_XZ;break;case SDLK_Z:current_view=VIEW_SIDE_YZ;break;
                case SDLK_SPACE:paused=!paused;break;
                case SDLK_R:free(grid_curr);free(grid_next);init_grid();steps=0;break;
                case SDLK_ESCAPE:running=0;break;default:break;
            }
        }
        if(!paused){advance_orientation();steps++;if(steps%50==0)
            printf("phase %u/%u bits=%d delta=%+d\n",grid_curr[0].phase,rule.count,
                   count_bits(),count_bits()-bits0);}
        SDL_SetRenderDrawColor(renderer,12,12,18,255);SDL_RenderClear(renderer);
        for(int z=L-1;z>=0;z--)for(int y=0;y<L;y++)for(int x=0;x<L;x++)
            if(grid_curr[IDX(x,y,z)].active){float sx,sy;project_view(x,y,z,xo,yo,size,&sx,&sy);
                SDL_FRect r={sx-size*.5f,sy-size*.5f,size+.5f,size+.5f};
                SDL_SetRenderDrawColor(renderer,40,180,100,255);SDL_RenderFillRect(renderer,&r);}
        SDL_RenderPresent(renderer);SDL_Delay(16);
    }
    SDL_DestroyRenderer(renderer);SDL_DestroyWindow(window);SDL_Quit();
#endif
    free(grid_curr);free(grid_next);free_rule();return 0;
}
#endif /* TEST_CELLULAR */
