#ifndef GATETOFERMAT_H
#define THEPATH "/home/sander/MyFiles/Programs/fermat/ferl"
#define GATETOFERMAT_H 1
#define MAX_FERMAT_EXE 1024
#define MAX_THREADS 64
//#include <vector>
#include <cstdio>
#ifdef __cplusplus
extern "C" {
#endif

/*mustCleanup == 0 -- no allocated memory free:*/
void closeCalc();

char *calc(const char *,int thread_number);

/* Make some initializetions and start Fermat. pvars is a
   list of polynomial variables separated by '\n', like: "a\nb\nc"
   or "a\nb\nc\n\n":*/
int iniCalc(const char *path,const char *pvars,int threads);

#ifdef __cplusplus
}
#endif
#endif
