/*
 * Generation loop: initialisation, operator dispatch, convergence and the
 * switch to a finer bead radius.
 */
#include <time.h>
#include "dga.h"

typedef  char palabro[16];

/* DEAD: operator names, never printed */
palabro Listopa[8] =
{
	"crossover      ",
	"boxcrossover   ",
	"objcrossover   ",
	"boxobjcrossover",
	"mutation       ",
	"selctmut       ",
	"objmutation    "
};

/* DEAD: lattice bead counts per box-crossover distance, used only to set
   BOX_CROSSDIST for the unreachable boxcrossover() */
int NvsDIST[18] =
{
	13,19,43,55,79,87,135,141,177,201,225,249,321,369,381,429,459,481
};

float tiempo={0};
float tiempo2,tconverge;
struct GA_statistics opga[MAX_OGA_CODE+1];

/* zero the per-radius operator statistics (and the trial counts if asked) */
static void reset_operator_stats(int with_trials)
{
	int m;

	for (m=1;m<NumOGA;m++)
	{
		if (with_trials)
			opga[m].trials=0;
		opga[m].pdupl=0;
		opga[m].vdupl=0;
		opga[m].credit=0;
		opga[m].maxfit=0;
		opga[m].stdfit=0;
		opga[m].topfit=0;
	}
}

/**
 * init the algorithm
 */
void dalai_initAlgo(void)
{
	time_t t;
	int n;
	float dump;

	TURNOVER=POP-ELITIST;

	/* random seed */
	srand(SEED_SET ? SEED : (unsigned) time(&t));

	/* Read input files ...*/
	if(strstr(filemodel,"none")!=NULL)
	{
		hexagonal_packet();
		pair_pair_distances();
	} else {
		init_con_from_file();
		mask(0);
	}

	open_int();

	/* DEAD: BOX_CROSSDIST & BOX_CROSSPOINTS_EFFECTIVE from BOX_CROSSPOINTS & NATOM,
	   only used by boxcrossover() */
	BOX_CROSSMASS=NATOM/(BOX_CROSSPOINTS+1);
	dump=5000;
	for (n=0;n<18;n++)
		if (fabs(NvsDIST[n]-BOX_CROSSMASS)< dump )
		{
			dump=fabs(NvsDIST[n]-BOX_CROSSMASS);
			BOX_CROSSDIST=n;
		}

	BOX_CROSSPOINTS_EFFECTIVE = (int)(floor(BOX_CROSSPOINTS/2.0)+1);

	open_reports();

	/* random initial population */
	if (DISPLAY)
		printf (" == Generating initial random generation\n");
	init_pop();
	ordenar();
	remove_dupl2();
	ordenar();

	/* second round, with the mass window around the best of the first */
	seed_newpop_from_pop(1);
	set_init_mass_window(newpop[0].nato,1.2,5,0.8,5);

	init_pop();
	refine_population();
	stat();
	save_pdb(pop[0].gen,1);

	reset_operator_stats(1);
	tiempo2=0;
	tconverge=0;
}

/**
 * stop the algo
 */
void dalai_stop(void)
{
	close_reports();
}

/**
 * get the number of the current generation
 * \return num of current generation
 */
int dalai_getNumGeneration(void)
{
	return (int)(tiempo);
}

/* Is soon a copy of a parent? The children of two-parent operators (OGA<4)
   are compared with both. */
static int is_parent_copy(int ma, int pa)
{
	if (!memcmp(pop[ma].gen,soon.gen,NATOM))
		return 1;
	return soon.OGA<4 && !memcmp(pop[pa].gen,soon.gen,NATOM);
}

/* Converged at this radius: save the best, then move to a finer one. */
static void next_radius(void)
{
	tiempo2=0;
	tconverge=0;
	save_pdb(pop[0].gen,1);
	save_int(pop[0].gen,1);

	mask(DELTA_RADIUS);

	if (RADIUS==END_RADIUS)
	{
		NLATENT=NLATENT_END;
		NCONVERGE=NCONVERGE_END;
	}
	reset_operator_stats(0);
}

/* Credit the operators whose children reached the top 10, the selection
   pool or the best fitness (every NSAV generations). */
static void credit_operators(float best_fit)
{
	int n;

	for (n=0;n<TURNOVER;n++)
	{
		if (newpop[n].fit>pop[10].fit) opga[newpop[n].OGA].topfit++;
		if (newpop[n].fit>pop[(int)(SELECT-1)].fit) opga[newpop[n].OGA].stdfit++;
		if (newpop[n].fit==best_fit)
		{
			opga[newpop[n].OGA].maxfit++;
			opga[newpop[n].OGA].credit+=(newpop[n].fit-pop[0].fit);
		}
	}
}

/* GA OPERATOR APLICATION: build soon from the parents with the operator the
   roulette value rana falls on. */
static void apply_operator(float rana, int ma, int pa)
{
	/*** roullete wheel genetic operators **/
	if (rana<=W_CRO )
	{
		crossover(ma,pa);
		soon.OGA=1;
	}
	else if (rana<=W_CRO+W_OBJCROSS)
	{
		objcrossover(ma,pa);
		soon.OGA=3;
	} else if (rana<=W_CRO+W_OBJCROSS+W_SURFMUT)
	{
		surfmut(ma);
		soon.OGA=4;
	} else if (rana<=W_CRO+W_OBJCROSS+W_SURFMUT+W_FLIPFLOP)
	{
		flipflop(ma);
		soon.OGA=5;
	} else if (rana<=W_CRO+W_OBJCROSS+W_SURFMUT+W_FLIPFLOP+W_OBJMUT)
	{
		objmutation(ma);
		soon.OGA=6;
	}
}

/* Fill newpop[0..TURNOVER) with children. Returns the index of the last one
   that raised *best_fit, or 50000 if none did. */
static int breed_children(float *best_fit)
{
	int n,ma,pa,best_fit_n;
	float rana;

	best_fit_n=50000;

	for (n=0;n<TURNOVER;n++)
	{
		select_parents(&ma,&pa);

		rana=randale;

		apply_operator(rana,ma,pa);

		/* opga stat */
		opga[soon.OGA].trials++;

		/* check parent duplicates & copy in newpop*/
		if (is_parent_copy(ma,pa))
		{
			/* rejected: retry this slot. Skipping the max-fit check below
			   avoids reading newpop[-1] when the first child is rejected. */
			n--;
			opga[soon.OGA].pdupl++;
			continue;
		}
		newpop[n] = soon;

		/* check new max fit*/
		if (*best_fit<newpop[n].fit)
		{
			*best_fit=newpop[n].fit;
			best_fit_n=n;
			if (DISPLAY)
				printf(" === New Max FIT %.4f N %d ===\n",
				       newpop[n].fit,newpop[n].nato);
		}
	}

	return best_fit_n;
}

/**
 * calculate the next generation
 */
void dalai_nextGeneration(void)
{
	int n,best_fit_n;
	float best_fit;

	/* DEAD CODE: population averages were accumulated here every
	   generation (average_fit, _std, _top10, _select) but never read. */

	tiempo2++;
	if (tiempo2>NLATENT)
		tconverge++;
	if ((tconverge>NCONVERGE)||(tiempo2>10000))
		next_radius();

	best_fit=pop[0].fit;
	best_fit_n=breed_children(&best_fit);

	/* save best new max fit*/
	if (best_fit_n<50000)
	{
		save_pdb(newpop[best_fit_n].gen,0);
		save_int(newpop[best_fit_n].gen,0);
	}

	/* upgrade the population */
	remove_dupl();

	/* Check convergence */
	for (n=0;n<TURNOVER;n++)
		if (newpop[n].fit>pop[9].fit)
			tconverge=0;

	/* stats things */
	if (fmod(tiempo,(NSAV*1.0))==0.00)
		credit_operators(best_fit);

	recolocar();
	remove_dupl2();
	ordenar();

	if (fmod(tiempo,(NSAV*1.0))==0.00)
	{
		save_pdb(pop[0].gen,1);
		save_int(pop[0].gen,1);
	}
	if (fmod(tiempo,(NDISPLAY*1.0))==0.00)
		stat();
}
