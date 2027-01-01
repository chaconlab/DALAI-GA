/*
 * Genetic operators. Each one builds a child from pop[ma] (and pop[pa]) in
 * the global soon, removes isolated beads and scores it.
 */
#include "dga.h"

struct chromosome soon,soon2;

/*******************************/
/*** REMOVED ISOLATED BEAD   ***/
/*******************************/
void del_bead (char genes[MAXBOL])
{
	int mut,m,k;

	for (k=0;k<NATOM;k++)
		if (genes[k]==1)
		{
			mut=0;
			for (m=0;m<vecinos[k].somos;m++)
				if (genes[vecinos[k].portal[m]]==0)
					mut++;
			if (mut==vecinos[k].somos)
				genes[k]=0;
		}

}

void prune_and_score(struct chromosome *ch)
{
	del_bead(ch->gen);
	score(ch);
}

/************************/
/*** CROSSOVER       ****/
/************************/

/*
 * One half of crossover(): the sites where base has a bead that donor lacks,
 * or where a neighbour of a base bead differs between the two, may take the
 * donor's gene (each with probability CRO_RATE, up to CRO_RATE of them).
 * Returns how many genes of child changed.
 */
static unsigned int cross_toward(const char *base, const char *donor, char *child)
{
	char mask[MAXBOL];
	unsigned int k,m,ident,mut,tries;

	for (k=0;k<NATOM;k++)
		mask[k]=0;

	mut=0;
	for (k=0;k<NATOM;k++)
		if (base[k]==1)
		{
			if (donor[k]==0)  { mask[k]=1;  mut++;}

			for (m=0;m<vecinos[k].somos;m++)
				if (base[vecinos[k].portal[m]]!=donor[vecinos[k].portal[m]])
				{
					mut++; mask[vecinos[k].portal[m]]=1;
				}
		}

	ident=0;
	tries=0;
	do
	{
		for (k=0;k<NATOM;k++)
			if ((mask[k]==1)&&(CRO_RATE>randale)&&(child[k]!=donor[k]))
			{
				ident++;
				child[k]=donor[k];
				if (ident> floor(CRO_RATE*mut)) break;
			}
		tries++;
		if (tries>10) break;
	} while (ident==0);

	return ident;
}

void crossover(int ma, int pa)
{
	unsigned int k,ident,ident2;

	for (k=0;k<NATOM;k++)
	{
		soon.gen[k]=pop[ma].gen[k];
		soon2.gen[k]=pop[pa].gen[k];
	}

	ident2=cross_toward(pop[ma].gen,pop[pa].gen,soon.gen);
	prune_and_score(&soon);

	ident=cross_toward(pop[pa].gen,pop[ma].gen,soon2.gen);

	/* when the first half changed nothing, the child is the second one */
	if (ident2==0)
	{
		prune_and_score(&soon2);
		soon=soon2;
	}
	else if (ident!=0) {
		prune_and_score(&soon2);
		if (soon2.fit>soon.fit)
			soon=soon2;
	}
}

/*************************/
/***   BOX CROSSOVER   ***/
/************************/
/* DEAD CODE: no branch of the operator dispatch calls boxcrossover()
   (W_BOXCRO=0). Kept for reference. */
void boxcrossover(int ma, int pa)
{
	unsigned int box_crosspoints[100],check,m,ident,i,k;

	printf ("boxcross\n");

	/*** select the BOX_CROSSPOINTS position ***/
	do
	{
		ident=0;
		box_crosspoints[0]=randa(0,NATOM);
		for (k=1;k<BOX_CROSSPOINTS_EFFECTIVE;k++)
			do
			{
				box_crosspoints[k]=randa(0,NATOM);
				check=0;
				for (i=0;i<k;i++)
					if (box_crosspoints[k]==box_crosspoints[i])
						check=1;
			} while (check);

		/**
		exchange between ma y pa in the BOX_CROSSPOINTS points
		selected previously at a distance <= BOX_CROSSDIST*RADIUS
		**/

		for (k=0;k<NATOM;k++)
			for (m=0;m<BOX_CROSSPOINTS;m++)
			{
				if ( DIST_typ[PAIR_TYPE_DIST[pos(k, box_crosspoints[m])]]==BOX_CROSSDIST)
				{
					if (pop[ma].gen[k]!=pop[pa].gen[k])
						ident++;

					soon.gen[k]=pop[ma].gen[k];
					soon2.gen[k]=pop[pa].gen[k];
				} else {
					soon.gen[k]=pop[pa].gen[k];
					soon2.gen[k]=pop[ma].gen[k];
				}
			}
	} while (ident==0);

	prune_and_score(&soon);
	prune_and_score(&soon2);
	if (soon2.fit>soon.fit)
		soon=soon2;
}

/************************/
/***  OBJ CROSSOVER   ***/
/************************/

/* A random bead present in genes (each with probability 1/n per sweep). */
static unsigned int pick_bead(const char *genes, unsigned int n)
{
	unsigned int k,p;

	p=NATOM*2;
	do
	{
		for (k=0;k<NATOM;k++)
			if ((genes[k]==1)&&(1.0/n>randale))
			{
				p=k;
				break;
			}
	} while (p==NATOM*2);
	return p;
}

/* Swap the neighbourhoods of one random bead of each parent. */
void objcrossover (int ma, int pa)
{
	unsigned int l,l2,k,m,ident,p_ma,p_pa,tries;
	float mut1;

	for (k=0;k<NATOM;k++)
	{
		soon.gen[k]=pop[ma].gen[k];
		soon2.gen[k]=pop[pa].gen[k];
	}

	l=pop[ma].nato;
	l2=pop[pa].nato;

	ident=0;
	mut1=OBJ_CRO_RATE*l*randale;

	tries=0;
	do
	{
		/* NOTE: l is reused below, so later sweeps pick with 1/l of the
		   previous neighbourhood size, not 1/nato. */
		p_ma=pick_bead(pop[ma].gen,l);
		p_pa=pick_bead(pop[pa].gen,l2);

		if (vecinos[p_pa].somos>vecinos[p_ma].somos)
			l=vecinos[p_ma].somos;
		else
			l=vecinos[p_pa].somos;

		for (m=0;m<l;m++)
		{
			if (pop[ma].gen[vecinos[p_ma].portal[m]]!=pop[pa].gen[vecinos[p_pa].portal[m]])
			{
				ident++;
				soon.gen[vecinos[p_ma].portal[m]]=pop[pa].gen[vecinos[p_pa].portal[m]];
				soon2.gen[vecinos[p_pa].portal[m]]=pop[ma].gen[vecinos[p_ma].portal[m]];
				if (ident>=mut1)
					break;
			}
		}
		tries++; if (tries>10) break;
	} while ((ident==0)||(ident<=mut1));

	prune_and_score(&soon);
	prune_and_score(&soon2);

	if (soon2.fit>soon.fit)
		soon=soon2;
}

/************************/
/***   BIT MUTATION   ***/
/************************/
/* DEAD CODE: no branch of the operator dispatch calls mutation()
   (W_MUT=0). Kept for reference. */
void mutation (int ma)
{
	int mut;
	unsigned int k;
	MUT_RATE=1-(1.0/NATOM);

	do
	{
		mut=0;
		for (k=0;k<NATOM;k++)
			if (MUT_RATE<randale)
			{
				mut++;
				if (pop[ma].gen[k]==0)
					soon.gen[k]=1;
				else if (pop[ma].gen[k]==1)
					soon.gen[k]=0;
			} else
				soon.gen[k]=pop[ma].gen[k];


	} while (mut==0);

	score(&soon);
}

/************************/
/***   OBJ MUTATION   ***/
/************************/
/* Flip genes on and around the model's beads. */
void objmutation (int ma)
{
	char mask[MAXBOL];
	unsigned int l,m,mut,k;
	float relative_mut_rate,mut1;

	for (k=0;k<NATOM;k++)
	{
		soon.gen[k]=pop[ma].gen[k];
		mask[k]=0;
	}
	for (k=0;k<NATOM;k++)
		if (pop[ma].gen[k]==1)
		{
			mask[k]=1;
			for (m=0;m<vecinos[k].somos;m++)
				mask[vecinos[k].portal[m]]=1;
		}

	l=0;
	for (k=0;k<NATOM;k++)
		if (mask[k]==1) l++;

	relative_mut_rate=1.0/(l*1.0);
	mut1=OBJ_RATE*l*randale;
	if (mut1==0) mut1=1;
	mut=0;
	do
	{
		for (k=0;k<NATOM;k++)
			if ((mask[k]==1)&&(relative_mut_rate>randale)&&(pop[ma].gen[k]==soon.gen[k]))
			{
				mut++;
				if (pop[ma].gen[k]==0)
					soon.gen[k]=1;
				else
					soon.gen[k]=0;
				if (mut==mut1) break;
			}
	} while ((mut==0)||(mut<mut1));

	prune_and_score(&soon);
}

/* mask 1: empty site touching the model; mask 2: bead touching an empty site.
   prob_uno counts the mask-2 beads, prob_cero the mask-1 sites. mask[] must
   come in zeroed. */
static void surface_mask(const char *genes, char *mask, float *prob_uno, float *prob_cero)
{
	unsigned int m,k,mut;

	*prob_uno=0;
	*prob_cero=0;
	for (k=0;k<NATOM;k++)
		if (genes[k]==0)
		{
			mut=0;
			for (m=0;m<vecinos[k].somos;m++)
				if (genes[vecinos[k].portal[m]]==1)
				{
					mut++;
					if (mask[vecinos[k].portal[m]]==0) {mask[vecinos[k].portal[m]]=2; (*prob_uno)++;}
				}
			if (mut>0) {
				mask[k]=1; (*prob_cero)++;
			}
		}
}

/* Set genes[k]=value on one random site of the given mask kind (each taken with
   probability 1/prob per sweep). */
static void set_random_site(char *genes, const char *mask, char kind, float prob, char value)
{
	unsigned int k;
	char check;

	check=0;
	do
	{
		for (k=0;k<NATOM;k++)
			if ((mask[k]==kind)&&(1.0/prob>randale))
			{
				genes[k]=value;
				check=1;
				break;
			}
	} while (check==0);
}

/******************************/
/***     FLIPFLOP         ***/
/******************************/
/* Move surface beads: switch on empty sites next to the model and switch
   off model beads next to empty sites, mut_tot pairs at a time. */
void flipflop (int ma)
{
	char  mask[MAXBOL];
	unsigned int k,mut;
	float prob_uno,prob_cero,mut_tot;

	for (k=0;k<NATOM;k++)
	{
		soon.gen[k]=pop[ma].gen[k];
		mask[k]=0;
	}

	surface_mask(pop[ma].gen,mask,&prob_uno,&prob_cero);

	mut_tot=floor( (prob_cero+prob_uno)*FLIPFLOP_RATE*randale);
	if (mut_tot<1)
		mut_tot=1;

	mut=0;

	do
	{
		set_random_site(soon.gen,mask,1,prob_cero,1);
		set_random_site(soon.gen,mask,2,prob_uno,0);

		mut++;

	} while ((mut==0)||(mut<mut_tot));

	prune_and_score(&soon);
}

/*************************/
/***   SURF MUTATION   ***/
/************************/
/* Flip neighbours of model beads, restricted to beads on the surface. */
void surfmut(int ma)
{
	int k,m,mut;
	float relative_mut_rate;
	char mask[MAXBOL];

	for (k=0;k<NATOM;k++)
		mask[k]=0;

	for (k=0;k<NATOM;k++)
		if (pop[ma].gen[k]==0)
		{
			mut=0;
			for (m=0;m<vecinos[k].somos;m++)
				if (pop[ma].gen[vecinos[k].portal[m]]==1)
				{
					mut++;
					mask[vecinos[k].portal[m]]=1;
				}
			if (mut>0)
				mask[k]=1;
		}

	relative_mut_rate=0.02;

	for (k=0;k<NATOM;k++)
		soon.gen[k]=pop[ma].gen[k];

	mut=0;
	do
	{
		for (k=0;k<NATOM;k++)
			if ((relative_mut_rate>randale)&&(pop[ma].gen[k]==1))
				for (m=0;m<vecinos[k].somos;m++)
					if ((relative_mut_rate>randale)&&(mask[k]==1))
					{
						mut++;
						if (pop[ma].gen[vecinos[k].portal[m]]==0)
							soon.gen[vecinos[k].portal[m]]=1;
						else
							soon.gen[vecinos[k].portal[m]]=0;
					}

	} while ((mut==0));

	prune_and_score(&soon);
}
