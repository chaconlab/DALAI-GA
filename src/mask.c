/*
 * MASK procedure: once a radius has converged, build a finer search space
 * (beads of RADIUS-delta) covering the best model plus a margin, then project
 * the SELECT best models onto it to seed the new population.
 */
#include "dga.h"

/* Copy the beads present in genes (coordinates from src) into dst and
   return how many there are; their bounding box goes to bx. */
static unsigned collect_beads(const char genes[MAXBOL], const struct bead *src, unsigned n,
			      struct bead *dst, struct box *bx)
{
	unsigned m,r;

	box_reset(bx);
	r=0;
	for (m=0;m<n;m++)
		if (genes[m]==1)
		{
			dst[r]=src[m];
			box_add(bx,&src[m]);
			r++;
		}
	return r;
}

/* Index of the bead of pts[0..n) closest to p (last one on ties). */
static unsigned closest_bead(const struct bead *pts, unsigned n, const struct bead *p, unsigned found)
{
	unsigned m;
	float distance,centerdis;

	centerdis=10e5;
	for (m=0;m<n;m++)
	{
		distance=sqrt((p->x-pts[m].x)*(p->x-pts[m].x)+(p->y-pts[m].y)*(p->y-pts[m].y)+(p->z-pts[m].z)*(p->z-pts[m].z));
		if (distance<=centerdis)
		{
			centerdis=distance; found=m;
		}
	}
	return found;
}

/* Shift the n beads of pts by -(x,y,z). */
static void translate(struct bead *pts, unsigned n, float x, float y, float z)
{
	unsigned m;

	for (m=0;m<n;m++)
	{
		pts[m].x-=x;
		pts[m].y-=y;
		pts[m].z-=z;
	}
}

/* Genes of ch: the beads of the new space within dist of any of the
   natom beads in best. */
static void fill_within(struct chromosome *ch, const struct bead *best, unsigned natom, float dist)
{
	unsigned m,n;
	float distance;

	for (m=0;m<NATOM;m++)
	{
		ch->gen[m]=0;
		for (n=0;n<natom;n++)
		{
			distance=sqrt((best[n].x-cube[m].x)*(best[n].x-cube[m].x)+(best[n].y-cube[m].y)*(best[n].y-cube[m].y)+(best[n].z-cube[m].z)*(best[n].z-cube[m].z));
			if (distance< dist)
			{
				ch->gen[m]=1;
				break;
			}
		}
	}
}

/* Bisect the inclusion distance around the model in best for the fittest
   projection into ch: k=0 tries dist_min, k=1,2 dist_max, then halve towards
   the better fit. Uses the global soon as the best found so far. */
static void bisect_inclusion(struct chromosome *ch, const struct bead *best, unsigned natom, float delta)
{
	unsigned k;
	float dist_max,dist_min,dist_mid=0;

	dist_max=(RADIUS+delta)*1.4;
	dist_min=(RADIUS+delta)*1.01;

	for (k=0;k<10;k++)
	{
		if (k==0)
			dist_mid=dist_min;
		else if (k==1)
			dist_mid=dist_max;

		fill_within(ch,best,natom,dist_mid);
		score_shape(ch);
		ch->OGA=9;

		if (k>2)
		{
			if (ch->fit>soon.fit)
			{
				dist_max=dist_mid;
				soon=*ch;
			}
			if (ch->fit<soon.fit)
				dist_min=dist_mid;
			dist_mid=(dist_max+dist_min)/2.0;
		} else
			soon=*ch;
	}
}

/*
 * Project each of the SELECT best models of the old space (cube_old) onto the
 * new one: align its central bead with the closest new bead, then bisect the
 * inclusion distance for the best fitness. Results go to newpop[0..SELECT).
 * Returns the bead count of the best projection; the bead closest to the
 * centre of the new space comes back in *center_new.
 */
static unsigned project_selected(const struct bead *cube_old, unsigned NATOM_OLD, float delta,
				 struct bead *cube_best, unsigned *center_new)
{
	struct box bx;
	unsigned p,natom,scale=0,centerbol2=*center_new;
	float xtot,ytot,ztot;
	struct bead origin={0,0,0};

	for (p=0;p<SELECT;p++)
	{
		/** coordinates of the best fits in the precedent grid **/
		natom=collect_beads(pop[p].gen,cube_old,NATOM_OLD,cube_best,&bx);
		box_center(&bx,&xtot,&ytot,&ztot);

		/* center */
		translate(cube_best,natom,xtot,ytot,ztot);
		centerbol=closest_bead(cube_best,natom,&origin,centerbol);
		centerbol2=closest_bead(cube,NATOM,&cube_best[centerbol],centerbol2);

		xtot=cube_best[centerbol].x-cube[centerbol2].x;
		ytot=cube_best[centerbol].y-cube[centerbol2].y;
		ztot=cube_best[centerbol].z-cube[centerbol2].z;

		translate(cube_best,natom,xtot,ytot,ztot);

		bisect_inclusion(&newpop[p],cube_best,natom,delta);

		if (p==0)
		{
			scale=p;
			soon=newpop[0];
			INIT_FIT_MIN=newpop[0].fit/SELECT;
		} else  {
			if (newpop[p].fit>newpop[scale].fit)
			{
				scale=p; soon=newpop[p];
			}
			INIT_FIT_MIN+=(newpop[p].fit/SELECT);
		}
	}

	*center_new=centerbol2;
	return newpop[scale].nato;
}

/* New population after a mask: three rounds of random initialisation, each
   narrowing the mass window around the best model of the previous round. */
static void reseed_population(void)
{
	init_pop();
	ordenar();
	recolocar();
	remove_dupl2();
	ordenar();

	seed_newpop_from_pop(8);
	set_init_mass_window(newpop[0].nato,1.5,5,0.7,5);

	init_pop();
	refine_population();

	seed_newpop_from_pop(7);
	set_init_mass_window(newpop[0].nato,1.3,5,0.7,5);
	if (DISPLAY)
		printf("     AVERAGE INIT_FIT_MIN %f %d %d \n",INIT_FIT_MIN,INIT_MASS_MAX,INIT_MASS_MIN );
	init_pop();
	refine_population();
	stat();
}

/* Grid dimensions a b c (in beads, odd) covering bx plus distmask a side. */
static void grid_dimensions(const struct box *bx, float distmask)
{
	/* obtain a b c from best fit */
	a=2*bx->xmax+2*distmask;
	b=2*bx->ymax+2*distmask;
	c=2*bx->zmax+2*distmask;
	a=floor(a/(2.0*RADIUS));
	b=floor(b/(RADIUS*sqrt(3.0)));
	c=floor(c/(RADIUS*sqrt(8.0/3.0)));
	if (fmod(a,2)==0.0)
		a++;
	if (fmod(b,2)==0.0)
		b++;
	if (fmod(c,2)==0.0)
		c++;
}

/* Shift the grid offset so a lattice site sits on target. Returns the index of
   the site closest to target before the shift. */
static unsigned align_grid(const struct bead *target, float *xtot, float *ytot, float *ztot)
{
	struct bead normal,s;
	unsigned int i,j,k,site=0;
	float distance,centerdis;

	centerdis=10e5;
	normal.x=normal.y=normal.z=0;
	for (k=0;k<=c;k++)
		for (j=0;j<=b;j++)
			for (i=0;i<=a;i++)
			{
				hex_site(i,j,k,*xtot,*ytot,*ztot,&s);
				distance=sqrt((s.x-target->x)*(s.x-target->x)+(s.y-target->y)*(s.y-target->y)+(s.z-target->z)*(s.z-target->z) );
				if (distance<=centerdis)
				{
					centerdis=distance;
					site=hex_index(i,j,k);
					normal=s;
				}
			}

	*xtot+=normal.x-target->x;
	*ytot+=normal.y-target->y;
	*ztot+=normal.z-target->z;
	return site;
}

/* GENERATE NEW GRID: fill cube[] with the lattice sites within distmask of any
   of the natom beads in best; returns how many. */
static unsigned select_sites(const struct bead *best, unsigned natom, float distmask,
			     float xtot, float ytot, float ztot)
{
	struct bead s;
	unsigned int i,j,k,n,newj;
	float distance;

	newj=0;
	for (k=0;k<=c;k++)
		for (j=0;j<=b;j++)
			for (i=0;i<=a;i++)
			{
				hex_site(i,j,k,xtot,ytot,ztot,&s);
				for (n=0;n<natom;n++)
				{
					distance=sqrt((best[n].x-s.x)*(best[n].x-s.x)+(best[n].y-s.y)*(best[n].y-s.y)+(best[n].z-s.z)*(best[n].z-s.z));
					if (distance<=distmask)
					{
						cube[newj]=s;
						newj++;
						if (newj>=MAXBOL)
						{
							printf("\n    Mask search space exceeds %d beads (MAXBOL)\n",MAXBOL);
							exit(1);
						}
						break;
					}
				}
			}
	return newj;
}

/* Centre the search space on the midpoint of its bounding box. */
static void center_space(void)
{
	struct box bx;
	unsigned int m;
	float xtot,ytot,ztot;

	box_reset(&bx);
	for (m=0;m<NATOM;m++)
		box_add(&bx,&cube[m]);
	box_center(&bx,&xtot,&ytot,&ztot);
	translate(cube,NATOM,xtot,ytot,ztot);
}

/* Seed the population on the new grid from the SELECT best models of the old
   one, then run the post-mask initialisation. */
static void seed_from_mask(const struct bead *cube_old, unsigned NATOM_OLD, float delta,
			   struct bead *cube_best, unsigned centerbol2)
{
	unsigned scale;

	form_factor();
	scale=project_selected(cube_old,NATOM_OLD,delta,cube_best,&centerbol2);

	RG_DELTA=RG_TARGET*0.20;
	set_init_mass_window(scale,1.3,10,0.7,10);

	if (DISPLAY)
	{
		printf("      init max/min %d/%d  target natom %u\n",INIT_MASS_MAX,INIT_MASS_MIN,scale);
		printf("      init RG/RG_DELTA %2.2f/%2.2f\n",RG_TARGET,RG_DELTA);
		printf("      mask conf Natom %4d RG %2.2f FIT %f\n",soon.nato,soon.RG,INIT_FIT_MIN);
	}

	centerbol=centerbol2;

	/* init population after mask */
	reseed_population();

	tiempo++;
	save_pdb(pop[0].gen,1);
	tiempo--;
}

/****************************************************/
/****  MASK                                   ******/
/****************************************************/
void mask(float delta)
{
	struct bead cube_best[MAXBOL],cube_old[MAXBOL];
	struct bead origin={0,0,0};
	struct box bx;
	unsigned int m,p,natom,NATOM_OLD,centerbol2,last_site;
	float xtot,ytot,ztot,distmask;

	for (m=0;m<NATOM;m++)
	{
		cube_old[m]=cube[m];
		for (p=0;p<SELECT;p++)
			newpop[p].gen[m]=0;
	}
	NATOM_OLD=NATOM;

	/** save de best configuration in cube_best **/
	natom=collect_beads(pop[0].gen,cube,NATOM,cube_best,&bx);

	/* center cube_best */
	box_center(&bx,&xtot,&ytot,&ztot);
	translate(cube_best,natom,xtot,ytot,ztot);
	centerbol=closest_bead(cube_best,natom,&origin,centerbol);

	/*new parameters*/
	if (tiempo>2)
		distmask=2.0*RADIUS*1.2;
	else
		distmask=RADIUS*1.01;
	RADIUS-=delta;

	/* check Radius */
	if (RADIUS<END_RADIUS)
	{
		printf("\n\n== The next tentative Radius is RADIUS=%2.2f\n and the limit radius is=%2.2f\n So, BYE and enjoy with the results",RADIUS,END_RADIUS);
		exit(0);
	}

	grid_dimensions(&bx,distmask);
	last_site=(int)((c*(b+1)+b)*(a+1)+a);
	if (DISPLAY)
	{
		printf("\n    ==  MASK PROCEDURE\n");
	}

	/******* MASK  *******/

	/* center new grid */
	hex_lattice_box(&bx);
	box_center(&bx,&xtot,&ytot,&ztot);

	/* align the new grid so a site sits on the central bead of the best model */
	centerbol2=align_grid(&cube_best[centerbol],&xtot,&ytot,&ztot);

	NATOM=select_sites(cube_best,natom,distmask,xtot,ytot,ztot);

	if (DISPLAY)
		printf("    %d hexagonal beads from box %d of best config with %d \n",NATOM,last_site,natom);

	/* center new grid*/
	center_space();

	set_bead_volume();

	pair_pair_distances();

	/* save initial search space */
	save_pdb(pop[0].gen,3);

	if (tiempo>2)
		seed_from_mask(cube_old,NATOM_OLD,delta,cube_best,centerbol2);
}
