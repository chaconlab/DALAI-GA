/*
 * DALAI_GA public interface: data structures and the embedding API.
 *
 * The program (main.c) reads dalai_ga.ini, calls dalai_initAlgo() and then
 * dalai_nextGeneration() once per generation. A host application can do the
 * same through dalai_initParam(), which sets the parameters directly.
 */
#ifndef DGA2_H
#define DGA2_H

#define MAXBOL 5000 /* Maximum number of spheres = maximum chromosome length */

/**********************/
/** Structs          **/
/**********************/

struct bead
{
	float x;
	float y;
	float z;
};

struct chromosome
{
	char gen[MAXBOL];      /* 1 = bead present in the model */
	float fit,RG,rms,Rf;   /* fitness, radius of gyration, log-RMS, Rf */
	unsigned int nato;     /* number of beads present */
	unsigned int OGA;      /* operator that produced it (see MAX_OGA_CODE) */
};

typedef struct chromosome dalai_chromosome;

/* Nearest neighbours of one bead of the search space. */
struct vecinos2r {
	unsigned int somos;      /* number of neighbours */
	unsigned int portal[12]; /* their bead indices */
};

/*****************************/
/**  Function Declarations  **/
/*****************************/

/**
 * init the parameters that otherwise would come from the ini file,
 * then initialise the algorithm (calls dalai_initAlgo)
 */
void dalai_initParam(char* pFile, char* pFileModel,
		     float fA, float fB, float fC,
		     float fRadius, float fDeltaRadius, float fEndRadius,
		     int iInitMassMax, int iInitMassMin, int ifitn,
		     float fRgTarget, float fRgDelta,
		     float fNLatent, float fNConverge, float fNLatentEnd, float fNConvergeEnd);

/**
 * init the algorithm from the current parameters:
 * search space, SAXS data, report files and the initial population
 */
void dalai_initAlgo(void);

/**
 * stop the algo (closes the report files)
 */
void dalai_stop(void);

/**
 * calculate the next generation
 */
void dalai_nextGeneration(void);

/**
 * get the number of the current generation
 * \return num of current generation
 */
int dalai_getNumGeneration(void);

#endif /* DGA2_H */
