/*
 * DALAI_GA internal header: constants, shared state and module interfaces.
 *
 * The algorithm keeps its state in globals, as the original single-file
 * program did. Each global is defined in the module named in its comment.
 */
#ifndef DGA_H
#define DGA_H

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "DGA2.h"

/**********************/
/** Defines          **/
/**********************/

/* Uniform random number in [0,1]. Deliberately NOT parenthesised: callers such
   as OBJ_RATE*l*randale and (B-A)*randale rely on the resulting precedence
   ((x*rand())/(RAND_MAX+1.0f)), and changing it changes the GA trajectory. */
#define randale rand()/(RAND_MAX+1.0f)

/* Fallback only. glibc provides the exact value in the default gnu mode; a
   strict -std=c99 build would hide it and silently use this rounded one. */
#ifndef M_PI
#define M_PI 3.141592
#endif
#define PI2 2*M_PI

#define POP 1000                   /* population size */
#define SMAX 512                   /* Maximum number of points in scattering pattern */
#define MAXPAIRBOL MAXBOL*MAXBOL/2 /* Max pair spheres-spheres */
#define MAXPAIRTIP MAXBOL/3        /* Max distinct pair distances */
#define NumOGA (6+1)               /* operator statistics are reported for codes 1..6 */
#define LOGNORM 1E10
#define MAX_RES_BEAD 2

/* OGA codes stored in chromosome.OGA: 0 surviving parent, 1 crossover,
   3 objcrossover, 4 surfmut, 5 flipflop, 6 objmutation, 7-9 seeded after a
   mask/initialisation. Statistics are reported for 1..NumOGA-1 only, but the
   duplicate counters are bumped for every code, so opga[] covers 0..9. */
#define MAX_OGA_CODE 9

struct GA_statistics
{
	float trials;
	float dupl;
	float pdupl;
	float vdupl;
	float credit;
	float maxfit;
	float stdfit;
	float topfit;
};

/**********************************************/
/** params.c: run parameters (dalai_ga.ini)  **/
/**********************************************/
extern char filemodel[80];   /* search-space PDB, or "none" for an ellipsoid */
extern char fileinput1[80];  /* target SAXS profile */
extern int skiprows;
extern int SEED_SET;         /* 0: seed from the clock */
extern unsigned SEED;
extern float a, b, c;        /* ellipsoid size (A); in beads once the lattice is built */
extern float RADIUS, DENSITY, END_RADIUS, DELTA_RADIUS;
extern float TURNOVER, ELITIST, SELECT, GENERATIONS;
extern float W_MUT, W_OBJMUT, W_FLIPFLOP, MUT_RATE, OBJ_RATE, FLIPFLOP_RATE, W_SURFMUT;
extern float W_OBJCROSS, W_BOXCRO, W_CRO, OBJ_CRO_RATE, CRO_RATE;
extern int BOX_CROSSPOINTS, BOX_CROSSDIST, BOX_CROSSMASS, BOX_CROSSPOINTS_EFFECTIVE;
extern int INIT_MASS_MAX, INIT_MASS_MIN;
extern int NSAV, NDISPLAY;
extern int NCONVERGE, NLATENT, NCONVERGE_END, NLATENT_END;
extern int DISPLAY, FITN;
extern float INIT_FIT_MIN, RG_TARGET, RG_DELTA;

void init_file(void);          /* read dalai_ga.ini */
int read_line(FILE *f, char *line, int size); /* 0 at end of file */

/**********************************************/
/** lattice.c: bead search space             **/
/**********************************************/
extern struct bead cube[MAXBOL];         /* bead centres of the search space */
extern struct vecinos2r vecinos[MAXBOL]; /* nearest neighbours of each bead */
extern unsigned NATOM;                   /* beads in the search space = chromosome length */
extern int centerbol;                    /* bead closest to the centre */
extern float VOL, mass_norm;
extern float DIST_typ[MAXPAIRTIP];       /* 2*pi*distance of each pair-distance type */
extern float Rg_term[MAXPAIRTIP];        /* squared distance of each type */
extern unsigned DIST_TYPES;
extern unsigned PAIR_TYPE_DIST[MAXPAIRBOL];

struct box { float xmin,xmax,ymin,ymax,zmin,zmax; };

int pos(int n,int m);                    /* index of pair (n,m) in PAIR_TYPE_DIST */
void set_bead_volume(void);
void hex_site(unsigned i, unsigned j, unsigned k, float xo, float yo, float zo, struct bead *s);
unsigned hex_index(unsigned i, unsigned j, unsigned k);
void hex_lattice_box(struct box *bx);
void box_reset(struct box *bx);
void box_add(struct box *bx, const struct bead *p);
void box_center(struct box *bx, float *xtot, float *ytot, float *ztot);
void hexagonal_packet(void);
void init_con_from_file(void);
void pair_pair_distances(void);

/**********************************************/
/** mask.c: finer search space from the best **/
/**********************************************/
void mask(float delta);

/**********************************************/
/** saxs.c: SAXS data and fitness            **/
/**********************************************/
extern float S_vector[SMAX], INPUT_int[SMAX];
extern unsigned NPOINT, MAXPOINT;

void open_int(void);
void form_factor(void);
float fitness(char genes[MAXBOL]);
void score(struct chromosome *ch);       /* fit, nato, RG, Rf, rms */
void score_shape(struct chromosome *ch); /* fit, nato, RG only */
void saxs_write_fit(FILE *f);

/**********************************************/
/** operators.c: genetic operators           **/
/**********************************************/
/* The child produced by the last operator; soon2 is its sibling in the
   two-parent operators. */
extern struct chromosome soon, soon2;

void del_bead(char genes[MAXBOL]);
void prune_and_score(struct chromosome *ch);
void crossover(int ma, int pa);
void objcrossover(int ma, int pa);
void objmutation(int ma);
void flipflop(int ma);
void surfmut(int ma);
/* DEAD CODE: no branch of the operator dispatch calls these. */
void boxcrossover(int ma, int pa);
void mutation(int ma);

/**********************************************/
/** population.c                             **/
/**********************************************/
extern struct chromosome pop[POP], newpop[POP];

int randa(float A, float B);
void init_pop(void);
void ordenar(void);
void recolocar(void);
void remove_dupl(void);
void remove_dupl2(void);
void refine_population(void);
void seed_newpop_from_pop(unsigned oga);
void set_init_mass_window(unsigned nato, double hi, int hi_add, double lo, int lo_sub);
void select_parents(int *ma, int *pa);

/**********************************************/
/** output.c: PDB / profile / report files   **/
/**********************************************/
void open_reports(void);
void close_reports(void);
void save_pdb(char genes[MAXBOL],int estilo);
void save_int(char genes[MAXBOL],int estilo);
void stat(void);
/* DEAD CODE: never called. */
void save_con(char genes[MAXBOL]);
void save_xyz(char genes[MAXBOL]);

/**********************************************/
/** engine.c: generation loop                **/
/**********************************************/
extern float tiempo;           /* current generation */
extern float tiempo2;          /* generations at the current radius */
extern float tconverge;        /* generations without improving the top 10 */
extern struct GA_statistics opga[MAX_OGA_CODE+1];

#endif /* DGA_H */
