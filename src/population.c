/*
 * Population: random initialisation, ranking, parent selection and
 * duplicate removal.
 */
#include "dga.h"

struct chromosome pop[POP],newpop[POP];

/* random integer in [A,B) */
int randa(float A, float B)
{
	return (unsigned)(A+(B-A)*randale);
}

/* State of the model being grown by grow_model(). */
struct walk
{
	int current_pos[MAXBOL]; /* beads in the order they were placed */
	int cont_bal;            /* beads placed */
	int retroceso;           /* how far the dead-end back-track has gone */
};

/* The neighbours of site that genes does not have yet; returns how many. */
static int free_neighbours(const char *genes, int site, int *positions)
{
	int p,s;

	s=0;
	for (p=0;p<vecinos[site].somos;p++)
		if(genes[vecinos[site].portal[p]]==0)
		{
			positions[s]=vecinos[site].portal[p];
			s++;
		}
	return s;
}

/* Dead end: back-track through the beads already placed until one has a free
   neighbour and add it (or restart from a random bead of the model once the
   whole walk is exhausted). Returns the site the walk continues from. */
static int back_track(char *genes, struct walk *w, int *positions)
{
	int site,l,s;

	do
	{
		site=w->current_pos[w->cont_bal - w->retroceso];

		s=free_neighbours(genes,site,positions);
		if (s>=1)
		{
			l=randa(0,s-1);
			site=positions[l];
			genes[site]=1;
			w->current_pos[w->cont_bal]=site;
			w->cont_bal++;
			w->retroceso=1;
		} else {
			w->retroceso++;
			if (w->retroceso==w->cont_bal-1)
			{
				do
				{
					site=randa(0,NATOM-1);
				} while (genes[site]==0);
				genes[site]=1;
				w->current_pos[w->cont_bal]=site;
				w->retroceso=1;
				w->cont_bal++;
				s=1;
			}
		}
	} while (s==0);

	return site;
}

/* A random compact model of target beads, grown bead by bead from a random (or
   the central) one through nearest neighbours. */
static void grow_model(char genes[MAXBOL], int target)
{
	struct walk w;
	int site=0,l,s,kidx;
	int positions[40];

	w.cont_bal=0;
	w.retroceso=0;
	for (kidx=0;kidx<NATOM;kidx++)
	{
		genes[kidx]=0;
		w.current_pos[kidx]=0;
	}

	do
	{
		if (w.cont_bal==0)
		{
			if (randale>0.50)
				site=randa(0,NATOM-1);
			else
				site=centerbol;
			if (genes[site]!=1)
			{
				genes[site]=1;
				w.retroceso=0;
				w.current_pos[w.cont_bal]=site;
				w.cont_bal++;
			}
		} else if (randale>0.80)
			site=w.current_pos[randa(0,w.cont_bal-1)];

		s=free_neighbours(genes,site,positions);

		if (s==0)
			site=back_track(genes,&w,positions);
		else {
			if (s==1)
				l=0;
			else
				l=randa(0,s-1);
			site=positions[l];
			if ( genes[site]==0)
				genes[site]=1;
			w.current_pos[w.cont_bal]=site;
			w.cont_bal++;
			w.retroceso=1;
		}
	} while (target>w.cont_bal);
}

/*****************************/
/***  INITIAL POPULATION   ***/
/*****************************/
/*
 * Fill pop[] with POP random compact models: each one grows bead by bead
 * from a random (or the central) bead through nearest neighbours up to a
 * random mass in [INIT_MASS_MIN,INIT_MASS_MAX). Models outside
 * RG_TARGET+-RG_DELTA or below INIT_FIT_MIN are discarded; both limits are
 * relaxed when too many are discarded.
 */
void init_pop(void)
{
	int cont_pop,D_RG,D_FIT,target;
	float RG_AVE,FIT_AVE;

	/// stefan
	RG_DELTA=RG_TARGET*0.20;

	D_RG=0;
	D_FIT=0;
	RG_AVE=0;
	FIT_AVE=0;
	cont_pop=0;

	do
	{
		/* select the natom of cont_pop configuration*/
		target=randa(INIT_MASS_MIN,INIT_MASS_MAX);

		grow_model(pop[cont_pop].gen,target);

		prune_and_score(&pop[cont_pop]);

		if ((pop[cont_pop].RG>RG_TARGET+RG_DELTA)||(pop[cont_pop].RG<RG_TARGET-RG_DELTA))
		{
			D_RG++;
			if (D_RG>2*POP)
				RG_DELTA=RG_DELTA*1.0001;
		} else
			if ((pop[cont_pop].fit<INIT_FIT_MIN))
			{
				D_FIT++;
				if (D_FIT>2*POP)
					INIT_FIT_MIN=INIT_FIT_MIN*0.001;
			} else {
				RG_AVE+=pop[cont_pop].RG/POP;
				FIT_AVE+=pop[cont_pop].fit/POP;
				cont_pop++;
			}

	} while (cont_pop<POP);


	if (DISPLAY)
	{
		printf("     DISCART RG  %d  FIT %d\n",D_RG,D_FIT);
		printf("     AVE RG  %2.2f  FIT %.2f\n",RG_AVE,FIT_AVE);
	}
}

/*****************************/
/***  SHORT POPULATION    ***/
/****************************/
/* sort pop[] by decreasing fitness */
void ordenar(void)
{
	struct chromosome swp;
	int i,j;

	for(i=0;i<POP;i++)
		for(j=i+1;j<POP;j++)
			if (pop[j].fit>pop[i].fit)
			{
				swp=pop[i];
				pop[i]=pop[j];
				pop[j]=swp;
			}
}

/*********************************/
/*****  SELECT_PARENTS       ****/
/********************************/
/* two distinct parents among the SELECT best, differing in more than 3 genes */
void select_parents(int *ma, int *pa)
{
	int i,j,ident;
	unsigned int k;

	/*** random selection based on the  rank ***/
	i=randa(0,SELECT);
	do
	{
		do j=randa(0,SELECT); while (j==i);
		ident=0;
		for (k=0;k<NATOM;k++)
			if (pop[i].gen[k]!=pop[j].gen[k]) ident++;
	} while (ident<=3);

	*ma=i;
	*pa=j;
}

/*********************************/
/*****   SHORt POP+NEWPOP      ****/
/***********************************/
/* sort pop[] followed by newpop[0..TURNOVER) as one list: the best POP end in pop */
void recolocar(void)
{
	struct chromosome swp;
	int i,j;

	for(i=0;i<POP+TURNOVER;i++)
		for(j=i+1;j<POP+TURNOVER;j++)
		{
			if ((i<POP)&&(j<POP)&&(pop[j].fit>pop[i].fit))
			{
				swp=pop[i];
				pop[i]=pop[j];
				pop[j]=swp;
			} else if ((i>=POP)&&(j>=POP)&&(newpop[j-POP].fit>newpop[i-POP].fit))
			{
				swp=newpop[i-POP];
				newpop[i-POP]=newpop[j-POP];
				newpop[j-POP]=swp;
			} else if ((i>=POP)&&(j<POP)&&(pop[j].fit>newpop[i-POP].fit))
			{
				swp=newpop[i-POP];
				newpop[i-POP]=pop[j];
				pop[j]=swp;
			} else if ((i<POP)&&(j>=POP)&&(newpop[j-POP].fit>pop[i].fit))
			{
				swp=pop[i];
				pop[i]=newpop[j-POP];
				newpop[j-POP]=swp;
			}
		}
}

/*****************************/
/***  REMOVE DUPLICATES   ***/
/****************************/
/* replace exact duplicates in pop[] by members of newpop[] */
void remove_dupl2(void)
{
	unsigned int i,j,k,p,dup;
	dup=0;
	for(i=0;i<POP;i++)
		if (pop[i].fit!=0.00)
			for(j=i+1;j<POP;j++)
				if ((pop[j].fit==pop[i].fit)&&(pop[j].fit!=0.00))
				{
					p=1;
					for (k=0;k<NATOM;k++)
						if (pop[j].gen[k]!=pop[i].gen[k])
						{
							p=0;
							break;
						}
					if (p)
					{
						pop[j]=newpop[dup];
						dup++;
						opga[pop[j].OGA].dupl++;
					}
				}
}

/* zero the fitness of children equal in fitness to another child or a parent */
void remove_dupl(void)
{
	unsigned int i,j,dupl,idupl;
	idupl=0;
	for(i=0;i<TURNOVER;i++)
		if (newpop[i].fit!=0.00)
			for(j=i+1;j<TURNOVER;j++)
				if ((newpop[j].fit==newpop[i].fit)&&(newpop[j].fit!=0.00))
				{
					newpop[j].fit=0;
					idupl++;
					opga[newpop[j].OGA].vdupl++;
				}


	dupl=0;
	for(j=0;j<TURNOVER;j++)
		if (newpop[j].fit!=0.00)
			for(i=0;i<POP;i++)
				if ((pop[i].fit==newpop[j].fit)&&(pop[i].fit!=0.00))
				{
					newpop[j].fit=0;
					dupl++;
					opga[newpop[j].OGA].dupl++;
				}
}

/* sort, de-duplicate and merge pop[] with newpop[] */
void refine_population(void)
{
	ordenar();
	remove_dupl2();
	ordenar();
	recolocar();
	remove_dupl();
	ordenar();
}

/* newpop[] := pop[] tagged with oga; INIT_FIT_MIN := mean fitness */
void seed_newpop_from_pop(unsigned oga)
{
	int i;

	INIT_FIT_MIN=0;
	for(i=0;i<POP;i++)
	{
		newpop[i]=pop[i];
		newpop[i].OGA=oga;
		pop[i].OGA=0;
		INIT_FIT_MIN+=(newpop[i].fit/POP);
	}
}

/* init_pop() mass range around nato: [nato*lo-lo_sub, nato*hi+hi_add) */
void set_init_mass_window(unsigned nato, double hi, int hi_add, double lo, int lo_sub)
{
	INIT_MASS_MAX=(int)(nato*hi)+hi_add;
	INIT_MASS_MIN=(int)(nato*lo)-lo_sub;
	if (INIT_MASS_MAX>NATOM-1)
		INIT_MASS_MAX=NATOM-5;
	if (INIT_MASS_MIN<=1)
		INIT_MASS_MIN=5;
}
