/*
 * Regression tests for the bugs of ISSUES.md that live inside the GA.
 * Usage: test_issues <name>; exit status 0 means pass. It writes its scratch
 * files in the current directory.
 * engine.c is included, not linked, to reach its static functions.
 */
#include "../../src/engine.c"

#define CHECK(cond, ...) do { if (!(cond)) { printf("FAIL: " __VA_ARGS__); printf("\n"); return 1; } } while (0)

/* A search space of n beads with its pair-distance types and neighbours. */
static void make_space(const struct bead *beads, unsigned n)
{
	unsigned i;

	for (i=0;i<n;i++)
		cube[i]=beads[i];
	NATOM=n;
	DISPLAY=0;
	RADIUS=5;
	set_bead_volume();
	pair_pair_distances();
}

/* n beads on a jittered helix: every pair distance is its own type. */
static void make_helix(unsigned n)
{
	struct bead h[64];
	unsigned i;

	for (i=0;i<n;i++)
	{
		h[i].x=12*cos(0.9*i)+0.13*i*i;
		h[i].y=12*sin(0.9*i);
		h[i].z=3.7*i;
	}
	make_space(h,n);
}

static void load_curve(void)
{
	FILE *f;
	int i;

	f=fopen("curve.int","w");
	for (i=0;i<20;i++)
		fprintf(f,"%f %f\n",0.002*(i+1),exp(-0.15*i));
	fclose(f);
	strcpy(fileinput1,"curve.int");
	open_int();
}

/* Replace the neighbour graph of the space. */
static void clear_graph(void)
{
	unsigned i;
	for (i=0;i<NATOM;i++)
		vecinos[i].somos=0;
}

static void link_beads(unsigned i, unsigned j)
{
	vecinos[i].portal[vecinos[i].somos++]=j;
	vecinos[j].portal[vecinos[j].somos++]=i;
}

/* issue 1: a child equal to its second parent is a parent copy */
static int parent_copy(void)
{
	NATOM=6;
	memcpy(pop[0].gen,"\1\1\1\0\0\0",6);
	memcpy(pop[1].gen,"\0\0\0\1\1\1",6);

	memcpy(soon.gen,pop[1].gen,6);
	soon.OGA=1;
	CHECK(is_parent_copy(0,1),"copy of the second parent accepted");

	soon.OGA=4;
	CHECK(!is_parent_copy(0,1),"one-parent child compared with a second parent");

	memcpy(soon.gen,pop[0].gen,6);
	soon.OGA=1;
	CHECK(is_parent_copy(0,1),"copy of the first parent accepted");

	memcpy(soon.gen,"\1\0\0\0\0\1",6);
	CHECK(!is_parent_copy(0,1),"new child rejected");
	return 0;
}

/* issue 2: a child as fit as a parent is dropped, whatever pop[j] holds */
static int remove_dupl_parent(void)
{
	TURNOVER=2;
	newpop[0].fit=5;
	newpop[1].fit=7;
	pop[3].fit=5;    /* pop[0] and pop[1] stay at fitness 0 */
	remove_dupl();
	CHECK(newpop[0].fit==0,"duplicate of pop[3] kept (fit %f)",newpop[0].fit);
	CHECK(newpop[1].fit==7,"unique child dropped");
	return 0;
}

/* issue 4: the new grid depends on the best model only, not on where the
   beads outside it were */
static unsigned masked_grid(int ascending, struct bead *out)
{
	unsigned i;
	struct bead old[40];

	for (i=0;i<20;i++)
	{
		float r = ascending ? 1.0f+i : 20.0f-i;
		old[i].x=r; old[i].y=r; old[i].z=r;
	}
	for (i=20;i<30;i++) /* the model: an irregular blob */
	{
		old[i].x=40+4.3*(i-20)+((i*7)%5)*1.9;
		old[i].y=((i*3)%4)*5.3;
		old[i].z=((i*5)%3)*6.1;
	}
	for (i=30;i<40;i++)
	{
		old[i].x=-30.0-i; old[i].y=10.0; old[i].z=10.0;
	}

	for (i=0;i<40;i++)
		cube[i]=old[i];
	NATOM=40;
	memset(pop[0].gen,0,sizeof(pop[0].gen));
	for (i=20;i<30;i++)
		pop[0].gen[i]=1;
	DISPLAY=0;
	RADIUS=5;
	END_RADIUS=1;
	centerbol=0;
	tiempo=0;
	mask(1);

	memcpy(out,cube,NATOM*sizeof(*out));
	return NATOM;
}

static int mask_centre(void)
{
	static struct bead g1[MAXBOL],g2[MAXBOL];
	unsigned n1,n2;

	n1=masked_grid(1,g1);
	n2=masked_grid(0,g2);
	CHECK(n1==n2 && !memcmp(g1,g2,n1*sizeof(*g1)),
	      "grid depends on beads outside the model (%u vs %u beads)",n1,n2);
	return 0;
}

/* issue 5: FITN 2 sums each point once, like the Rf that FITN 1 reports */
static int rf_once(void)
{
	struct chromosome ch;
	float rf1,rf2,fit2;

	make_helix(8);
	load_curve();
	memset(ch.gen,0,sizeof(ch.gen));
	memset(ch.gen,1,6);

	FITN=1; score(&ch); rf1=ch.Rf;
	FITN=2; score(&ch); rf2=ch.Rf; fit2=ch.fit;

	CHECK(rf1>0,"degenerate test curve");
	CHECK(fabs(rf2-rf1)<=1e-5*rf1,"Rf %g with FITN 2, %g with FITN 1",rf2,rf1);
	CHECK(fabs(fit2*rf1-1)<=1e-5,"FITN 2 fitness %g is not 1/Rf",fit2);
	return 0;
}

/* issue 9: a child taken from the second half of crossover is scored */
static int crossover_scored(void)
{
	unsigned i,n;

	srand(1);
	make_helix(8);
	load_curve();
	clear_graph();
	for (i=0;i<7;i++)
		link_beads(i,i+1);
	memset(pop[0].gen,0,sizeof(pop[0].gen)); /* empty: the first half exchanges nothing */
	memset(pop[1].gen,0,sizeof(pop[1].gen));
	memset(pop[1].gen,1,6);
	soon.nato=soon2.nato=999;

	crossover(0,1);

	for (n=0,i=0;i<NATOM;i++)
		n+=soon.gen[i];
	CHECK(soon.nato==n,"child has %u beads but is scored as %u",n,soon.nato);
	return 0;
}

/* issue 10: the surface bead to switch off is drawn among all of them */
static int flipflop_draws(void)
{
	unsigned i,j,t,off[5]={0};

	srand(1);
	make_helix(6);
	load_curve();
	clear_graph();
	for (i=0;i<5;i++)          /* beads 0-4: all linked, all touching site 5 */
	{
		for (j=i+1;j<5;j++)
			link_beads(i,j);
		link_beads(i,5);
	}
	memset(pop[0].gen,0,sizeof(pop[0].gen));
	memset(pop[0].gen,1,5);
	FLIPFLOP_RATE=0;           /* exactly one pair per call */

	for (t=0;t<400;t++)
	{
		flipflop(0);
		for (i=0;i<5;i++)
			if (!soon.gen[i])
				off[i]++;
	}
	for (i=0;i<5;i++)
		CHECK(off[i]>0,"bead %u never drawn (counts %u %u %u %u %u)",i,off[0],off[1],off[2],off[3],off[4]);
	return 0;
}

int main(int argc, char **argv)
{
	static const struct { const char *name; int (*run)(void); } tests[] = {
		{"parent_copy",parent_copy},
		{"remove_dupl_parent",remove_dupl_parent},
		{"mask_centre",mask_centre},
		{"rf_once",rf_once},
		{"crossover_scored",crossover_scored},
		{"flipflop_draws",flipflop_draws},
	};
	unsigned i;

	for (i=0;i<sizeof(tests)/sizeof(tests[0]);i++)
		if (argc==2 && !strcmp(argv[1],tests[i].name))
			return tests[i].run();
	printf("usage: %s <test name>\n",argv[0]);
	return 2;
}
