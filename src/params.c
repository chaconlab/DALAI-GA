/*
 * Run parameters: defaults, dalai_ga.ini parsing and the embedding setter.
 */
#include <ctype.h>
#include "dga.h"

/*------------------------------------------------------------*/
/*         		INIT PARAMETER 								  */
/*------------------------------------------------------------*/

char fileinput0[80]={"init_conf.pdb"};     /* DEAD: never read */
char filemodel[80]={"none"};
char fileinput1[80]={"norm.int"};			/* INT FILE */
int skiprows={0};
int SEED_SET={0};                           /* SEED given in the ini file */
unsigned SEED;

float a={60.0},b={60.0},c={50.0};			/* Max box dimensions */

float RADIUS={6.0};							/* Bead radius */
float DENSITY={1.0};						/* DENSITYity  */
float END_RADIUS={3.0};

float TURNOVER;
float ELITIST={POP*0.8},
SELECT=POP*0.5,
GENERATIONS=80000;

/*** BIT-MUTATION (7) ***/  /*** OBJ-MUTATION (6) ***/  /***  FLIP-FLOP  (5) ***/
float
W_MUT=0.0f,		         W_OBJMUT=0.05f,      		  W_FLIPFLOP=0.05f,
MUT_RATE=0.99f, 	         OBJ_RATE=0.05f,	  	       FLIPFLOP_RATE=0.1f,

/*** SURF-MUTATION (4) ***/
W_SURFMUT={0.2f};

/*** OBJ-CROSSOVER (3) ***/  /*** BOX-CROSSOVER (2) ***/ /*** CROSSOVER (1) ***/
float W_OBJCROSS =0.30f, W_BOXCRO=0.0f, W_CRO=0.40f, OBJ_CRO_RATE =0.05f, CRO_RATE =0.50f;
/* W_MUT, MUT_RATE, W_BOXCRO and BOX_CROSS*: DEAD, used only by the
   unreachable mutation() and boxcrossover() operators. */
int BOX_CROSSPOINTS =15, BOX_CROSSDIST=4, BOX_CROSSMASS, BOX_CROSSPOINTS_EFFECTIVE;

/** INITIAL CONDITIONS **/
int INIT_MASS_MAX={100};
int INIT_MASS_MIN={24};
int NORM_POINT={0};                         /* DEAD: never read */
int NSAV={1000};
int NDISPLAY={10};
int NCONVERGE={1000},NLATENT={2000},NCONVERGE_END={1000},NLATENT_END={2000};
int DISPLAY={1};
int FITN ={1};

float INIT_FIT_MIN={1};
float DELTA_RADIUS={2};
float RG_TARGET={15.5};
float RG_DELTA;

/* Next line of f, without its end of line, into line (the part that does not
   fit is dropped). Returns 0 at end of file. */
int read_line(FILE *f, char *line, int size)
{
	int ch;

	if (!fgets(line,size,f))
		return 0;
	if (!strchr(line,'\n'))
		while ((ch=fgetc(f))!=EOF && ch!='\n')
			;
	line[strcspn(line,"\r\n")]='\0';
	return 1;
}

/* A file name of at most 79 characters. */
static int read_name(const char *args, char *name)
{
	int end=0;

	return sscanf(args," %79s%n",name,&end)==1 &&
	       (args[end]=='\0' || isspace((unsigned char)args[end]));
}

/* The keywords of dalai_ga.ini; the first REQUIRED_KEYS must be present. */
static const char *const ini_keys[] = {
	"ELLSIZE","RADIUS","DELTA_R","END_R","MASS+/-","RG+/-","NL/NC","DISPLAY","FTINESS",
	"FILEINPUT","FILEMODEL","SEED"
};
#define REQUIRED_KEYS 9
#define NUM_KEYS (sizeof(ini_keys)/sizeof(ini_keys[0]))

/* Store the values of keyword ini_keys[key]; 0 if they cannot be read. */
static int read_values(unsigned key, const char *args)
{
	switch (key)
	{
	case 0:  return sscanf(args,"%f %f %f",&a,&b,&c)==3;
	case 1:  return sscanf(args,"%f",&RADIUS)==1;
	case 2:  return sscanf(args,"%f",&DELTA_RADIUS)==1;
	case 3:  return sscanf(args,"%f",&END_RADIUS)==1;
	case 4:  return sscanf(args,"%d %d",&INIT_MASS_MAX,&INIT_MASS_MIN)==2;
	case 5:  return sscanf(args,"%f %f",&RG_TARGET,&RG_DELTA)==2;
	case 6:  return sscanf(args,"%d %d %d %d",&NLATENT,&NCONVERGE,&NLATENT_END,&NCONVERGE_END)==4;
	case 7:  return sscanf(args,"%d",&DISPLAY)==1;
	case 8:  return sscanf(args,"%d",&FITN)==1;
	case 9:  return read_name(args,fileinput1);
	case 10: return read_name(args,filemodel);
	default: return SEED_SET=(sscanf(args,"%u",&SEED)==1);
	}
}

/***********************/
/***** INIT_FILE   ****/
/**********************/
/* dalai_ga.ini holds one "KEYWORD values" line per parameter, in any order. */
void init_file(void)
{
	FILE *INI;
	char linea[180],word[18];
	unsigned key,seen=0;
	int lineno=0,end;

	if (( INI= fopen("dalai_ga.ini", "r")) == NULL)
	{
		printf("\n\n  -->dalai_ga.ini file error!!\n\n");
		exit(1);
	}

	while (read_line(INI,linea,sizeof(linea)))
	{
		lineno++;
		if (sscanf(linea,"%17s%n",word,&end)!=1)
			continue;
		if (!strcmp(word,"FITNESS"))
			strcpy(word,"FTINESS");
		for (key=0;key<NUM_KEYS;key++)
			if (!strcmp(word,ini_keys[key]))
				break;
		if (key==NUM_KEYS)
		{
			fprintf(stderr,"dalai_ga.ini line %d: '%s' ignored\n",lineno,word);
			continue;
		}
		if (!read_values(key,linea+end))
		{
			printf("\n  dalai_ga.ini line %d: bad value for %s\n",lineno,word);
			exit(1);
		}
		seen|=1u<<key;
	}
	fclose(INI);

	for (key=0;key<REQUIRED_KEYS;key++)
		if (!(seen&(1u<<key)))
		{
			printf("\n  dalai_ga.ini: missing parameter %s\n",ini_keys[key]);
			exit(1);
		}

	if (RADIUS<MAX_RES_BEAD)
	{
		printf("This is low resolution, beads radius limit =<2\n");
	}
}

/**
 * init the parameters that otherwise would come from the ini file
 */
void dalai_initParam(char* pFile, char* pFileModel,
		     float fA, float fB, float fC,
		     float fRadius, float fDeltaRadius, float fEndRadius,
		     int iInitMassMax, int iInitMassMin,int ifitn,
		     float fRgTarget, float fRgDelta,
		     float fNLatent, float fNConverge, float fNLatentEnd, float fNConvergeEnd)
{
	strcpy(fileinput1, pFile);
	strcpy(filemodel, pFileModel);

	a = fA;
	b = fB;
	c = fC;

	RADIUS = fRadius;
	DELTA_RADIUS = fDeltaRadius;
	END_RADIUS = fEndRadius;

	INIT_MASS_MAX = iInitMassMax;
	INIT_MASS_MIN = iInitMassMin;

	RG_TARGET = fRgTarget;
	RG_DELTA = fRgDelta;

	NLATENT = fNLatent;
	NCONVERGE = fNConverge;
	NLATENT_END = fNLatentEnd;
	NCONVERGE_END = fNConvergeEnd;
	FITN=ifitn;
	DISPLAY = 1;

	dalai_initAlgo();
}
