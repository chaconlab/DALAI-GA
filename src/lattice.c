/*
 * Bead search space: hexagonal close-packed lattice (or beads read from a
 * PDB file), pair-distance types for the Debye formula and nearest neighbours.
 */
#include "dga.h"

struct bead cube [MAXBOL];    /* MAX SEARCH SPACE=MAX CRHOMOSOME LENGHT */
struct vecinos2r vecinos[MAXBOL];
unsigned NATOM;							/* Number of beads of initial configuration=lengh chromosome*/
int centerbol;
float VOL;                  /* VOL  */
float mass_norm;			/*normalization mass*/
float DIST_typ[MAXPAIRTIP]; /* types of pair-pair distances */
float Rg_term[MAXPAIRTIP];  /* square DIST_typ*/
unsigned DIST_TYPES;					/* Distance Types */
unsigned PAIR_TYPE_DIST[MAXPAIRBOL];	/* Distances */

/* index of the pair (n,m) in the packed upper triangle PAIR_TYPE_DIST */
int pos(int n,int m)
{
	int l,dum;
	dum=0;
	if (m==n) return 0;
	else if (m>n) {
		for (l=0;l<n;l++)
			dum+=NATOM-l-1;
		return dum+m-n-1; }
	else {
		for (l=0;l<m;l++)
			dum+=NATOM-l-1;
		return dum+n-m-1; }
}

/* Volume and squared mass of one bead of the current RADIUS. */
void set_bead_volume(void)
{
	VOL=DENSITY*RADIUS*RADIUS*RADIUS*4/3*M_PI;
	mass_norm =RADIUS*RADIUS*RADIUS*4.0/3.0*M_PI;
	mass_norm = mass_norm*mass_norm;
}

/*******
 Sites of the cubic packet ABCABCABCABC of an HEXAGONAL NET, a x b x c beads
 (globals a, b, c once they hold bead counts). Rows alternate by one radius;
 layers cycle through the three ABC offsets.
*******/
static void hex_shifts(unsigned j, unsigned k, float *shift, float *shift2, float *shift3)
{
	if (fmod(k+3,3)==0.0)
	{
		*shift3=0;
		*shift2=0;
	} else if (fmod(k+2,3)==0.0)
	{
		*shift2=RADIUS;
		*shift3=RADIUS*sqrt(3.0)/3.0;
	} else
	{
		*shift2=0;
		*shift3=RADIUS*2.0*sqrt(3.0)/3.0;
	}
	if (fmod(j+2,2)==0.0)
		*shift=0;
	else
		*shift=RADIUS;
}

/* Centre of lattice site (i,j,k), translated by -(xo,yo,zo). */
void hex_site(unsigned i, unsigned j, unsigned k, float xo, float yo, float zo, struct bead *s)
{
	float shift,shift2,shift3;
	hex_shifts(j,k,&shift,&shift2,&shift3);
	s->x=-a*RADIUS+2*RADIUS*i+shift+shift2-xo;
	s->y=-b*RADIUS*sqrt(3)/2.0+RADIUS*j*sqrt(3)+shift3-yo;
	s->z=-c*RADIUS*sqrt(8.0/3.0)/2.0+RADIUS*k*sqrt(8.0/3.0)-zo;
}

/* Linear index of lattice site (i,j,k) in the full (a+1)x(b+1)x(c+1) box. */
unsigned hex_index(unsigned i, unsigned j, unsigned k)
{
	return (int)((k*(b+1)+j)*(a+1)+i);
}

/* Bounding box of the untranslated (a+1)x(b+1)x(c+1) lattice. */
void hex_lattice_box(struct box *bx)
{
	unsigned i,j,k;
	struct bead s;

	box_reset(bx);
	for (k=0;k<=c;k++)
		for (j=0;j<=b;j++)
			for (i=0;i<=a;i++)
			{
				hex_site(i,j,k,0,0,0,&s);
				box_add(bx,&s);
			}
}

void box_reset(struct box *bx)
{
	bx->xmax=-3000;
	bx->ymax=-3000;
	bx->zmax=-3000;
	bx->xmin=3000;
	bx->ymin=3000;
	bx->zmin=3000;
}

void box_add(struct box *bx, const struct bead *p)
{
	if (p->x>bx->xmax)
		bx->xmax=p->x;
	if (p->y>bx->ymax)
		bx->ymax=p->y;
	if (p->z>bx->zmax)
		bx->zmax=p->z;
	if (p->x<bx->xmin)
		bx->xmin=p->x;
	if (p->y<bx->ymin)
		bx->ymin=p->y;
	if (p->z<bx->zmin)
		bx->zmin=p->z;
}

/* Midpoint of the box; the box itself is re-expressed around it. */
void box_center(struct box *bx, float *xtot, float *ytot, float *ztot)
{
	*xtot=bx->xmax-(bx->xmax-bx->xmin)/2.0;
	*ytot=bx->ymax-(bx->ymax-bx->ymin)/2.0;
	*ztot=bx->zmax-(bx->zmax-bx->zmin)/2.0;
	bx->xmax-=*xtot;bx->ymax-=*ytot;bx->zmax-=*ztot;
	bx->xmin-=*xtot;bx->ymin-=*ytot;bx->zmin-=*ztot;
}

/****************************************************/
/****        Generation of the search            ****/
/****          configurational space             ****/
/****************************************************/
void hexagonal_packet(void)
{
	struct box bx;
	struct bead s;
	unsigned int i,j,k,m;
	float xtot,ytot,ztot;

	if (DISPLAY)
	{
		printf("\n  ==  INITIAL CONFIGURATIONAL SPACE:\n\n");
	}

	set_bead_volume();

	/*******
	Max dimension of the box search
	configurational space
	******/

	if (fmod(a,2.0*RADIUS)<0.5)
		a=ceil(a/(2.0*RADIUS));
	else
		a=floor(a/(2.0*RADIUS));

	if (fmod(b,RADIUS*sqrt(3.0))< 0.5)
		b=ceil(b/(RADIUS*sqrt(3.0)));
	else
		b=floor(b/(RADIUS*sqrt(3.0)));

	if (fmod(c,RADIUS*sqrt(8.0/3.0))< 0.5)
		c=ceil(c/(RADIUS*sqrt(8.0/3.0)));
	else
		c=floor(c/(RADIUS*sqrt(8.0/3.0)));

	/*******
	Number of Atoms of the configurtional space
	is = to chromosome lenght
	*******/

	NATOM=(int)((c*(b+1)+b)*(a+1)+a);

	if (NATOM>=MAXBOL)
	{
		printf("\n\n EXIT PROGRAM!!!!\n\n Hexagonal packet %d beads limit %d\n",NATOM,MAXBOL);
		printf("\n -->Reduce the dimensions or resolution\n\n\n");
		exit(1);
	}

	/* center new grid */
	hex_lattice_box(&bx);
	box_center(&bx,&xtot,&ytot,&ztot);

	/* keep the sites inside the ellipsoid (one extra site per axis) */
	m=0;
	for (k=0;k<=c+1;k++)
		for (j=0;j<=b+1;j++)
			for (i=0;i<=a+1;i++)
			{
				hex_site(i,j,k,xtot,ytot,ztot,&s);
				if ((s.x*s.x/(a*a*4.0)+s.y*s.y/(b*b*3.0)+s.z*s.z/(c*c*8.0/3.0))<2*RADIUS)
				{
					if (m>=MAXBOL)
					{
						printf("\n\n EXIT PROGRAM!!!!\n\n Ellipsoid exceeds %d beads\n",MAXBOL);
						exit(1);
					}
					cube[m]=s;
					m++;
				}
			}

	NATOM=m;

	if (DISPLAY)
	{
		printf("    %d spheres (ELLIPSOID %.0fx%.0fx%.0f)  of radius %f \n\n",NATOM,a,b,c,RADIUS);
		printf("    Box %f X %f X %f \n\n    volumen %f \n", a*2*RADIUS,b*RADIUS*sqrt(3),c*RADIUS*sqrt(8.0/3.0), NATOM*4*M_PI/3*RADIUS*RADIUS*RADIUS);
		printf(" -------------------------------------\n");
	}

	if (NATOM>500)
	{
		printf("\n\n WARNING PROGRAM!!!\n\n  N>500 INCREASE SIZE RADIUS o REDUCE DIMENSIONS!!!\n\n\n");
	}

	save_pdb(pop[0].gen,3);
}

/****************************************************/
/****        Generation of the search            ****/
/****         Space from file	                 ****/
/****************************************************/
void init_con_from_file(void)
{
	FILE *cc;
	char Residue[16],Elem[16];
	char atom[16],line[256];
	int m,lineno;
	unsigned j;
	float x,y,z,dump;

	if (( cc = fopen(filemodel, "r")) == NULL)
	{
		printf("\n\n  Mask file error!! \n");
		printf("\n  can't open %s\n",filemodel);
		printf("\n\n Press key to exit\n\n");
		getchar();
		exit(1);
	}
	for (lineno=0;lineno<2;lineno++)
		if (!read_line(cc,line,sizeof(line)))
			break;
	j=0;
	while (read_line(cc,line,sizeof(line)))
	{
		lineno++;
		if (sscanf(line,"%15s",atom)!=1 || atom[0]!='A')
			continue;
		/* the 9th column (written as the radius by save_pdb) sets RADIUS */
		if (sscanf(line,"%15s %d %15s %15s %d  %f %f %f %f", atom,&m, Elem, Residue,&m,&x,&y,&z,&dump)!=9)
		{
			printf("\n  %s line %d: bad bead record '%s'\n",filemodel,lineno,line);
			exit(1);
		}
		if (j>=MAXBOL)
		{
			printf("\n  %s has more than %d beads (MAXBOL)\n",filemodel,MAXBOL);
			exit(1);
		}
		cube[j].x=x;
		cube[j].y=y;
		cube[j].z=z;
		RADIUS=dump;
		j++;
	}
	fclose(cc);

	if (j<2)
	{
		printf("\n  %s needs at least 2 beads\n",filemodel);
		exit(1);
	}

	/* Atoms number */
	NATOM=j;
	set_bead_volume();

	for (j=0;j<NATOM;j++)
		pop[0].gen[j]=1;

	if (DISPLAY)
	{
		printf("\n\n == INITIAL CONFIGURATIONAL SPACE:\n");
		printf("\n    FROM FILE:  %s\n",filemodel);
		printf("    %d spheres  of radius %f \n",NATOM,RADIUS);
		printf("       volumen %.0f \n",VOL*NATOM);

	}
}

/****************************************************/
/****		Calculus and short of 		 ****/
/****		all pair-pair distances		 ****/
/****  also: nearest neighbours and centring    ****/
/****************************************************/
/* Assign every bead pair k<j to a distance type; distances within RADIUS/10000
   of each other share one. Fills PAIR_TYPE_DIST (pair -> type) and DIST_typ
   (type -> distance), returns the number of types and leaves the sum of the
   squared distances in *sum_sq. */
static unsigned int classify_pair_distances(double *sum_sq)
{
	unsigned int l,i,j,k,tip,igual;
	float binsize,dump;
	double sumadist,dump1;

	/* binsize */
	binsize=RADIUS/10000.0;

	/* reset to cero */
	i=0;
	for (k=0;k<NATOM;k++)
		for (j=k+1;j<NATOM;j++)
		{
			PAIR_TYPE_DIST[i]=0;
			i++;
		}

	for (k=0;k<MAXPAIRTIP;k++)
		DIST_typ[k]=0.0;

	DIST_typ[0]= sqrt((cube[0].x- cube[1].x)*(cube[0].x- cube[1].x)+(cube[0].y- cube[1].y)*(cube[0].y- cube[1].y)+(cube[0].z- cube[1].z)*(cube[0].z- cube[1].z));

	PAIR_TYPE_DIST[0]=0;

	l=0;
	tip=1;
	igual=1;
	sumadist=0;

	for (k=0;k<NATOM;k++)
	{
		for (j=k+1;j<NATOM;j++)
		{
			/* calculate pair distance */
			dump1 = ((cube[k].x- cube[j].x)*(cube[k].x- cube[j].x)+(cube[k].y- cube[j].y)*(cube[k].y- cube[j].y)+(cube[k].z- cube[j].z)*(cube[k].z- cube[j].z));
			dump = sqrt(dump1);
			sumadist+=dump1;
			igual = 1;
			for (i=0;i<tip;i++)
				if ( (dump>(DIST_typ[i]-binsize) ) && (dump<(DIST_typ[i]+binsize) )  )
				{
					igual=0;
					PAIR_TYPE_DIST[l]=i;
					/* same type of pair distance */
					DIST_typ[i]=(DIST_typ[i]+dump)/2.0;
				}

			if (igual)
			{
				/* new type of pair distance */
				if ((tip>=MAXPAIRTIP)||(l>=MAXPAIRBOL))
				{
					printf ("Pair-PAir distance %d > MAXPAIRBOL %d\n",l,MAXPAIRBOL);
					printf ("Pair types %d > MAXPAIRTIP %d\n",tip,MAXPAIRTIP);
					exit(1);
				}
				DIST_typ[tip]=dump;
				PAIR_TYPE_DIST[l]=tip;
				tip++;
			}
			l++;
		}
	}
	*sum_sq=sumadist;
	return tip;
}

/* Renumber the distance types by increasing distance. Per type, leaves the
   squared distance in Rg_term and 2*pi*distance in DIST_typ. */
static void sort_distance_types(void)
{
	unsigned int i,j,k;
	float dump;
	float DIST_typ2[MAXPAIRTIP];
	int shorttip[MAXPAIRTIP];

	/*** short all the matrix as funtion of distances */
	for (i=0;i<DIST_TYPES;i++)
	{
		DIST_typ2[i]=DIST_typ[i];
		shorttip[i]=i;
	}

	for (i=0;i<DIST_TYPES;i++)
		for (j=i+1;j<DIST_TYPES;j++)
			if (DIST_typ2[i]>DIST_typ2[j])
			{
				dump=DIST_typ2[i];
				DIST_typ2[i]=DIST_typ2[j];
				DIST_typ2[j]=dump;
			}

	/* new rank ...*/
	for (i=0;i<DIST_TYPES;i++)
		for (j=0;j<DIST_TYPES;j++)
			if (fabs(DIST_typ2[j]-DIST_typ[i])<=0.0001)
				shorttip[i]=j;
	for (k=0;k<NATOM;k++)
		for (j=k+1;j<NATOM;j++)
			PAIR_TYPE_DIST[pos(k,j)]=shorttip[PAIR_TYPE_DIST[pos(k,j)]];

	/*** pair-pair types matrix ****/
	for (i=0;i<DIST_TYPES;i++)
	{
		Rg_term[i]=DIST_typ2[i]*DIST_typ2[i];
		DIST_typ[i]=(2.0*M_PI*DIST_typ2[i]);
	}
}

/* nearest neighbours: beads at the shortest pair distance */
static void find_neighbours(void)
{
	unsigned int l,j,k;

	for (k=0;k<NATOM;k++)
	{
		l=0;
		for (j=0;j<NATOM;j++)
			if (j!=k)
				if (PAIR_TYPE_DIST[pos(k,j)]==0)
				{
					vecinos[k].portal[l]=j;
					l++;
				}
		vecinos[k].somos=l;
	}

	for (k=NATOM;k<MAXBOL;k++)
		vecinos[k].somos=0;
}

/* Move the beads to their mean position and set centerbol to the closest one. */
static void center_beads(void)
{
	unsigned int k;
	double sumx, sumy, sumz,dis,centerdis;

	/**** center boll ****/
	sumx=0;
	sumy=0;
	sumz=0;
	for (k=0;k<NATOM;k++)
	{
		sumx+=cube[k].x;
		sumy+=cube[k].y;
		sumz+=cube[k].z;
	}
	sumx/=(NATOM*1.0);
	sumy/=(NATOM*1.0);
	sumz/=(NATOM*1.0);

	centerdis=10e5;
	for (k=0;k<NATOM;k++)
	{
		cube[k].x-=sumx;
		cube[k].y-=sumy;
		cube[k].z-=sumz;
		dis=sqrt((cube[k].x)*(cube[k].x)+(cube[k].y)*(cube[k].y)+(cube[k].z)*(cube[k].z));
		if (dis<=centerdis)
		{
			centerdis=dis;
			centerbol=k;
		}
	}
}

void pair_pair_distances(void)
{
	double sumadist;

	DIST_TYPES=classify_pair_distances(&sumadist);
	if (DISPLAY)
		printf("    PAIR-PAIR TYPES %d\n",DIST_TYPES);

	sort_distance_types();
	find_neighbours();

	/**** Rg calculation ******/
	if (DISPLAY)
	{
		printf("    RG %.2lf MassNorm %.0f \n\n",sqrt(sumadist/(NATOM*NATOM*1.0)),mass_norm );
	}

	center_beads();
}
