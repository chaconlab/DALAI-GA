/*
 * DALAI_GA: ab initio bead models from X-ray solution scattering with a
 * genetic algorithm. Reads dalai_ga.ini from the working directory.
 */
#include "dga.h"

int  main(void)
{
	if (DISPLAY)
	{
		printf("\n  ========================================================\n");
		printf("  ==                                                    ==\n");
		printf("  ==            DALAI_GA2 v2   Update 1/4/04          ==\n");
		printf("  ==                                                    ==\n");
		printf("  ========================================================\n");
	}

	init_file();

	dalai_initAlgo();

	/* main loop (in practice the run ends inside mask(), with exit(1),
	   once the next radius would fall below END_R) */
	for (tiempo=1;tiempo<GENERATIONS;tiempo++)
	{
		dalai_nextGeneration();
	}

	dalai_stop();
	return 0;
}
