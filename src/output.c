/*
 * Output: bead models (PDB), fitted profiles and the report/statistics files.
 */
#include "dga.h"

static FILE *AVEF;   /* report.dat: best and elite averages per stat() call */
static FILE *ADAP;   /* adap.dat: operator statistics every 100 generations */

void open_reports(void)
{
	if (( ADAP= fopen("adap.dat", "w")) == NULL)
	{
		printf("Fitness average file error!! \n");
		exit(1);
	}
	if (( AVEF= fopen("report.dat", "w")) == NULL)
	{
		printf("Fitness average file error!! \n");
		exit(1);
	}
}

void close_reports(void)
{
	fclose(AVEF);
	fclose(ADAP);
}

/****************************************************/
/****  Save the configuration in a PDB File    ******/
/****************************************************/
/* estilo 0: best.pdb, 1: best_<generation>.pdb,
   otherwise init_confR<radius>.pdb with every bead of the search space */
void save_pdb(char genes[MAXBOL],int estilo)
{
	FILE *Fpdb;
	char file_pdb[64];
	char Residue[4]={"SPH"},Elem[4]={' ', 'C', ' ', ' ' };
	char empty[4]={' ', ' ', ' ', ' ' };
	unsigned char group={' '};
	int m,j;

	if (estilo==0)
		snprintf(file_pdb,sizeof(file_pdb),"best.pdb");
	else if (estilo==1)
		snprintf(file_pdb,sizeof(file_pdb),"best_%.0f.pdb",tiempo);
	else
		snprintf(file_pdb,sizeof(file_pdb),"init_confR%.1f.pdb",RADIUS);

	if (( Fpdb = fopen(file_pdb, "w")) == NULL)
	{
		printf("Input file %s error!! \n",file_pdb);
		exit(1);
	}

	fprintf (Fpdb,"DELPHI PDB\nFORMAT NUMBER=1\n");

	j=0;
	for (m=0;m<NATOM;m++)
	{
		if ((genes[m]==1)||(estilo==3))
		{
			fprintf(Fpdb, "ATOM  %5d %.4s %3s %c%4d   %8.2f%8.2f%8.2f%6.2f %6.3f\n",j+1, Elem, Residue,group,j+1,cube[m].x,cube[m].y,cube[m].z,RADIUS,0.00);
			j++;
		}
	}

	fprintf(Fpdb, "TER   %5d      %.3s %c%4d \n", j+1, empty, group,j);
	fclose(Fpdb);

	if (DISPLAY) printf("    -->Saved PDB %s\n",file_pdb);
}

/*****************************************************/
/****  Save the configuration in a LEGO File    ******/
/****************************************************/
/* DEAD CODE: never called. Kept for reference. */
void save_con(char genes[MAXBOL])
{
	int m,j;
	char fileinput[18]={"best.con"};
	FILE *cc1;

	if (( cc1 = fopen(fileinput, "w")) == NULL)
	{
		printf("Input file error!! \n");
		exit(1);
	}

	fprintf(cc1,"     0.00000    0.00000    0.00000    0.00000    0.00000    0.00000\n title: \n        X         Y         Z         B      TYPE \n");
	j=0;
	for (m=0;m<NATOM;m++)
		if (genes[m]==1)
		{
			fprintf(cc1,"  %8.4f  %8.4f  %8.4f  %8.3f    2    %4d    1.000 GLY   1   C\n", cube[m].x,cube[m].y,cube[m].z,RADIUS,j+1);
			j++;
		}

	fclose(cc1);
}

/*****************************************************/
/****  Save the configuration in a XYZ File    ******/
/****************************************************/
/* DEAD CODE: never called. Kept for reference. */
void save_xyz(char genes[MAXBOL])
{
	int m;
	char fileinput[18]={"best.xyz"};
	FILE *cc1;

	if (( cc1 = fopen(fileinput, "w")) == NULL)
	{
		printf("Input file error!! \n");
		exit(1);
	}

	for (m=0;m<NATOM;m++)
		if (genes[m]==1)
			fprintf(cc1,"  %4.9f  %4.9f  %4.9f %4.4f\n",cube[m].x,cube[m].y,cube[m].z,RADIUS);
	fclose(cc1);
}

/*****************************************************/
/****  Save intensity file                      ******/
/****************************************************/
/* estilo 0: best.dat, otherwise best_<generation>.dat */
void save_int(char genes[MAXBOL],int estilo)
{
	FILE *Fint;
	int i;
	char file_int[64];

	if (estilo>=1)
		snprintf(file_int,sizeof(file_int),"best_%.0f.dat",tiempo);
	else
		snprintf(file_int,sizeof(file_int),"best.dat");

	if (( Fint = fopen(file_int, "w")) == NULL)
	{
		printf("Output file %s error!!\n",file_int);
		exit(1);
	}

	/* evaluated through soon.gen, as before: soon's genes are shared state */
	for (i=0;i<NATOM;i++)
		soon.gen[i]=genes[i];

	fitness(soon.gen);
	saxs_write_fit(Fint);

	fclose(Fint);

	if (DISPLAY) printf("     ->Saved SAXS %s\n",file_int);
}

/****************************/
/***      STATISTICS      ***/
/****************************/
void stat(void)
{
	int j,m;
	float ave_fit,ave_nato,ave_RG,total_trials;

	if  (fmod(tiempo,100)==0.00)
	{
		total_trials=0;   /* DEAD: computed, never written */
		for (m=1;m<NumOGA;m++)
			total_trials+=opga[m].trials;

		fprintf(ADAP,"%7.0f\n",tiempo);

		for (m=1;m<NumOGA;m++)
		{
			fprintf(ADAP,"%1d %6.0f %6.0f %6.0f %6.0f %6.0f %6.0f %6.0f   %4.6f\n",
			m,opga[m].trials,opga[m].pdupl,opga[m].vdupl,opga[m].dupl,opga[m].stdfit,opga[m].topfit,
			opga[m].maxfit,opga[m].credit);
		}
		fprintf(ADAP,"\n");
	}

	if (DISPLAY)
	{
		printf("\n-------------------------------------------------------------\n");
		printf("-------------------------------------------------------------\n");
		printf("\n Overall time... %.0f | Time R=%2.1f %.0f | Converge time %.0f \n ",tiempo,RADIUS,tiempo2,NCONVERGE-tconverge);

		printf("\n  Pos    Fv       N    Rg    OGA     Rf          RMS\n");

		for (j=0;j<10;j++)
			printf("%4d  %8.4f %4d %8.4f  %1d   %1.4e  %1.4e\n", j+1,pop[j].fit,pop[j].nato,pop[j].RG,pop[j].OGA,pop[j].Rf, pop[j].rms);

		printf("\n Best configuration:\n\n");
		for (m=0;m<NATOM;m++)
		{
			printf("%d",pop[0].gen[m]);
			if (fmod(m+1,51.0)==0.00)
				printf("\n");
		}
		printf("\n");
	}

	ave_fit=0;
	ave_nato=0;
	ave_RG=0;
	for (j=0;j<ELITIST;j++)
	{
		ave_fit+=pop[j].fit;
		ave_nato+=pop[j].nato;
		ave_RG+=pop[j].RG;
	}

	ave_fit/=ELITIST;
	ave_nato/=ELITIST;
	ave_RG/=ELITIST;

	fprintf(AVEF,"%5.0f %1.5e %4d %3.2f %1.5e %1.5e %1.5e %1.5e %1.5e\n",tiempo,pop[0].fit,pop[0].nato,pop[0].RG,pop[0].Rf,pop[0].rms,ave_fit,ave_nato,ave_RG);
}
