/*
 * SAXS data, bead form factor and the fitness function (Debye formula).
 */
#include "dga.h"

float Sini,Send,Sinter;     /* Scattering vector range */
float FORMF[SMAX];          /* Form Factor */
float S_vector[SMAX];       /* S vector */
float INPUT_int[SMAX];      /* Exp I  */
float logint_target[SMAX];
float model_int[SMAX];      /* CAL I */
float logint_model[SMAX];
float idf_cte;              /* DEAD: accumulated in form_factor, never read */
unsigned NPOINT,MAXPOINT;				/* Number of point of sattering pattern */

/* Statistics of the last fitness() call */
static int numatom;         /* beads present */
static float Rg;            /* radius of GYRATION */
static double rms,Rf;

/****************************************************/
/****        INPUT intensity file                ****/
/****      calculation of Form Factor            ****/
/****************************************************/
void open_int(void)
{
	FILE *cc;
	char line[1024];
	int j,lineno=0;

	/* get configuration */
	if (( cc = fopen(fileinput1, "r")) == NULL)
	{
		printf("\n\n   Target SAXS file error!!\n");
		printf("   can't open %s\n",fileinput1);
		printf("\n\n Press key to exit\n\n");
		getchar();
		exit(1);
	}

	for (j=0;j<skiprows && read_line(cc,line,sizeof(line));j++)
		lineno++;

	/* one "S I" pair per line; further columns are ignored */
	j=0;
	while (read_line(cc,line,sizeof(line)))
	{
		lineno++;
		if (line[strspn(line," \t")]=='\0')
			continue;
		if (j>=SMAX)
		{
			printf("\n   %s has more than %d points (SMAX)\n",fileinput1,SMAX);
			exit(1);
		}
		if (sscanf(line,"%f %f",&S_vector[j],&INPUT_int[j])!=2)
		{
			printf("\n   %s line %d: expected S and I, got '%s'\n",fileinput1,lineno,line);
			exit(1);
		}
		j++;
	}
	fclose(cc);

	if (!j)
	{
		printf("\n   %s has no data points\n",fileinput1);
		exit(1);
	}

	MAXPOINT=j;
	Sini=S_vector[0];
	Send=S_vector[MAXPOINT-1];
	Sinter=(Send-Sini)/MAXPOINT;

	if (DISPLAY)
	{
		printf("\n == SAXS DATA\n\n    Opened %s ......  %d point read \n    Srange %f - %f inter %f \n\n", fileinput1,
		MAXPOINT ,Sini,Send,Sinter);
	}

	form_factor();
}

/****************************************************/
/****        FROM FACTOR & SRANGE CALCULATION    ****/
/****************************************************/
void form_factor(void)
{
	double h;
	float limitS,limitR;
	int j,i;

	/****** CHECK RESOLUTION LIMIT ******/
	limitS=1.0/(2.0*S_vector[MAXPOINT-1]);
	limitR=1.0/(4.0*RADIUS);

	if (limitS<=2*RADIUS)
	{
		if (DISPLAY)
		{
			printf("\n    WARNING!!!\n    Nominal SAXS resolution limit at R=%f\n", limitS/2);
			printf("    For radius %f Smax=%f\n",RADIUS, limitR);
		}
		for (i=0;i<MAXPOINT;i++)
			if (S_vector[i]<=limitR)
				NPOINT=i+1;

		Send=S_vector[NPOINT-1];
		Sinter=(Send-Sini)/NPOINT;
		if (DISPLAY)
			printf("    New Srange with %d points \n    ->Smin-Smax %f - %f inter %f \n\n", NPOINT ,Sini,Send,Sinter);
	} else
		NPOINT=MAXPOINT;

	/****  calculate log experimental I ****/
	for (i=0;i<NPOINT;i++)
	{
		if (INPUT_int[i]<=1E-8)
			INPUT_int[i]=1E-8;

		logint_target[i]=log10(LOGNORM*INPUT_int[i]);
		idf_cte+=logint_target[i]*S_vector[i]*S_vector[i];
	}

	/* form factor for one atom is a constant for a given R and Density */
	for (j=0;j<NPOINT;j++)
	{
		h=PI2*S_vector[j]*RADIUS;
		if (h==0.0)
			FORMF[j]=VOL;
		else
			FORMF[j]=VOL*3*(sin(h)-h*cos(h))/(h*h*h);

		FORMF[j]*=FORMF[j];
	}
}

/****************************************************/
/****           FITNESS FUNCTION                 ****/
/****       Calculation of SAXS pattern          ****/
/****         using  DEBYE FORMULA               ****/
/****************************************************/
/* Sets numatom, the beads present in genes, and type_count, how many bead
   pairs of each distance type the model has. */
static void count_pair_types(const char genes[MAXBOL], double *type_count)
{
	unsigned int k,i,j;

	for (j=0;j<DIST_TYPES;j++)
		type_count[j]=0;

	/* count the number of differnts pair-pair distances*/
	i=0;
	for (k=0;k<NATOM;k++)
		if (genes[k]==1) {
			numatom++; /* count number of beads in configuration */
			for (j=k+1;j<NATOM;j++)
			{
				if (genes[j]==1) type_count[PAIR_TYPE_DIST[i]]++;
				i++;
			}
		} else   i+=(NATOM-k-1);
}

/* Debye sum over the distance types (into suma[0..NPOINT)); also sets Rg. */
static void debye_sum(const double *type_count, double *suma)
{
	double h;
	unsigned int k,i;

	for (k=0;k<DIST_TYPES;k++)
		if (type_count[k]>0)
		{
			Rg+=Rg_term[k]*type_count[k];
			if (S_vector[0]==0.0)  suma[0]+=type_count[k];
			else {
				h=DIST_typ[k]*S_vector[0];
				suma[0]+=type_count[k]*sin(h)/h;
			}

			for (i=1;i<NPOINT;i++) {
				h=DIST_typ[k]*S_vector[i];
				suma[i]+=(type_count[k])*sin(h)/h;
			}
		}

	Rg=sqrt(Rg/(numatom*numatom*1.0));
}

/* Model intensity from the Debye sum, plus the fit statistics: accumulates rms
   and Rf, and the numerator/denominator of the merit in *idf and *sumiRf. */
static void model_profile(const double *suma, double *idf, double *sumiRf)
{
	double normfactor,h;
	unsigned int i;

	normfactor=mass_norm*numatom*numatom;

	for (i=0;i<NPOINT;i++) {
		model_int[i]=(FORMF[i]*(numatom+2*suma[i]))/(normfactor);
		if (model_int[i]<=1E-9) model_int[i]=1E-9;
		logint_model[i]=log10(LOGNORM*model_int[i]);

		if (FITN==0) {
			h=INPUT_int[i]*S_vector[i]*S_vector[i];
			*sumiRf+=h*h;

			h=(model_int[i]-INPUT_int[i])*S_vector[i]*S_vector[i];
			*idf+=h*h;
		} else if (FITN==3)
			*idf+=(S_vector[i]/S_vector[NPOINT-1])*(logint_target[i]-logint_model[i])*(logint_target[i]-logint_model[i]);

		rms+=sqrt((logint_target[i]-logint_model[i])*
			  (logint_target[i]-logint_model[i]));
		Rf+= fabs((logint_target[i]-logint_model[i])/logint_target[i]);
	}
}

/* The fitness selected by FITN (see fitness()); turns rms into its mean. */
static float merit(double idf, double sumiRf)
{
	double fit;

	switch(FITN) {
	case 0:   /* RF2  linear scale / Porod weighting -> Svergun*/
		fit=sqrt(idf/sumiRf);
		rms/=NPOINT;
		if (fit==0) return  1E10;
		return 1/fit;

	case 1:   /* RMS Logscale*/
		rms/=NPOINT;
		if (rms==0) return  1E10;
		return 1/rms;

	case 2:   /* Rf */
		if (Rf==0) return  1E10;
		rms/=NPOINT;
		return  1/Rf;

	default:  /* 3: power 1 experimental */
		rms/=NPOINT;
		idf=sqrt(idf/NPOINT);
		if (idf==0) return  1E10;
		return  1/idf;
	}
}

/*
 * Returns the fitness of the bead model genes (larger is better) according to
 * FITN, and leaves model_int/logint_model and the statistics (numatom, Rg,
 * Rf, rms) of this model in the module state. An empty model scores 0.
 *   FITN 0: 1/Rf2, linear scale with Porod weighting (as Svergun)
 *   FITN 1: 1/RMS of the log intensities
 *   FITN 2: 1/Rf of the log intensities
 *   FITN 3: 1/RMS of the log intensities weighted by S
 */
float fitness(char genes[MAXBOL])
{
	double suma[SMAX],sumiRf,type_count[MAXPAIRTIP],idf;
	unsigned int j;

	/* reset to zero */
	for (j=0;j<NPOINT;j++)
		suma[j]=0;

	rms=0;
	Rf=0;
	numatom=0;
	Rg=0;

	/* DEBYE FORMULA */
	count_pair_types(genes,type_count);

	if (!numatom)
		return 0.00;

	debye_sum(type_count,suma);

	if ((FITN<0)||(FITN>3))
	{
		printf("\n  Unknown fitness function FITN=%d (valid: 0-3)\n",FITN);
		exit(1);
	}

	/* model profile and the fit statistics */
	sumiRf=0.0; idf=0.0;
	model_profile(suma,&idf,&sumiRf);

	return merit(idf,sumiRf);
}

/* Evaluate ch->gen and store fitness, bead count, Rg, Rf and rms. */
void score(struct chromosome *ch)
{
	ch->fit=fitness(ch->gen);
	ch->nato=numatom;
	ch->RG=Rg;
	ch->Rf=Rf;
	ch->rms=rms;
}

/* As score(), but leaves ch->Rf and ch->rms untouched (as the mask
   projection always did; those values are later shown in the report). */
void score_shape(struct chromosome *ch)
{
	ch->fit=fitness(ch->gen);
	ch->nato=numatom;
	ch->RG=Rg;
}

/* Write S, model I, target I and their logs for the last fitness() call. */
void saxs_write_fit(FILE *f)
{
	unsigned i;

	for (i=0;i<NPOINT;i++)
		fprintf(f,"%1.7e %1.7e %1.7e %1.7e %1.7e\n",S_vector[i],model_int[i],INPUT_int[i],logint_model[i],logint_target[i]);
}
