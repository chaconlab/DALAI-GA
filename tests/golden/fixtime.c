/* LD_PRELOAD shim: pins time() so srand(time(...)) gives a reproducible run. */
#include <time.h>
time_t time(time_t *t) { if (t) *t = 424242; return 424242; }
