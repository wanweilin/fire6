/*
This file is a part of the program gateToFermat.
Copyright (C) Mikhail Tentyukov <tentukov@physik.uni-bielefeld.de>

This program is free software; you can redistribute it and/or modify
it under the terms of the GNU General Public License version 2 as
published by the Free Software Foundation.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.
*/

#include <stdlib.h>
#include <stdio.h>
#include <unistd.h>
#include <string.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <errno.h>
#include <signal.h>

#include "gateToFermat.h"

/*
This is the wrapper to the program FERMAT
http://www.bway.net/~lewis

There are the following environment variables recognized by the program:

GTF_THEPATH - full path to the Fermat executable.

GTF_FASTPOLYGCD  - if 0, then the  fastest shortcut polygcd is off;
otherwise, it is on (default) (it is buggy in fermat-3.6.4!)
*/

#define DELTA_OUT 128
#define FROMFERMATBUFSIZE 1024

static const char *g_thepath = THEPATH;
static int g_fermatExecNum = 0;/*number of running Fermats*/

/*The output buffer (baseout) and related control p_refers.
stopout p_refs to the end of allocated space, fullout p_refs to
the end of space filled by an actual content:*/
static char *g_baseout[MAX_THREADS];
static char *g_fullout[MAX_THREADS];
static char *g_stopout[MAX_THREADS];
static FILE *g_to[MAX_THREADS];
static FILE *g_from[MAX_THREADS];
static pid_t g_childpid[MAX_THREADS];
static char *g_fbuf[MAX_THREADS];


/*The inline function places one char to the output buffer with possible
expansion of the buffer:*/
static void addtoout(char ch, int thread_number) {
    if (g_fullout[thread_number] >= g_stopout[thread_number]) {
        int l = g_stopout[thread_number] - g_baseout[thread_number] + DELTA_OUT;
        char *ptr = (char *) realloc(g_baseout[thread_number], l);
        if (ptr == NULL) {
            exit(2);
        }
        g_fullout[thread_number] = ptr + (g_fullout[thread_number] - g_baseout[thread_number]);
        g_stopout[thread_number] = ptr + l;
        g_baseout[thread_number] = ptr;
    }/*if (g_fullout[thread_number] >= g_stopout[thread_number])*/
    *g_fullout[thread_number]++ = ch;
}/*addtoout*/


/*
M.Tentyukov, 30.07.2008 -- the problem with Fermat running from the
program communicating via MathLink: Fermat ignores SIGPIPE so it
continues to run after the main program dies.

atexit() does not help: the main program may be terminated abnormally.

So we fork out the guard process which is listening to the main
program through the pipe.  The guard ignores SIGPIPE, so after it
returns form the reading the pipe this means that the main program
is dead. The guard kill Fermat and exit.

The main program sets SIGCHLD handler so that if the guard is killed,
it kills Fermat and exit.
*/

/*intSIGHANDLER : some systems require a signal handler to return an integer,
so define the macro intSIGHANDLER if compiler fails:*/
#ifdef intSIGHANDLER
static int sigCHL(int i)
#else

static void sigCHL(int i)
#endif
{
    /*This handler triggered when the child dies.
    The program has only two children, Fermat and the guard.
    If one if them dies, this Fermat has to be killed.
    */
    for (int thread_number = 0; thread_number != g_fermatExecNum; ++thread_number) {
        kill(g_childpid[thread_number], SIGKILL);
    }
    exit(0);
#ifdef intSIGHANDLER
    return 0;
#endif
}/*sigCHL*/

/*The function startGuard returns 0 on success, or -1.*/

static int startGuard(void) {
    int fdin[2];
    pid_t childpid;
    if (pipe(fdin) < 0) {
        perror("pipe");
        return (-1);
    }
    if ((childpid = fork()) == -1) {
        perror("fork");
        return (-1);
    }/*if((childpid = fork()) == -1)*/

    if (childpid == 0) {
        /* Child process closes up input side of pipe */
        close(fdin[1]);
        /*Now we may read from fdin[0]*/
        /* if compiler fails here, try to define intSIGHANDLER
        in the beginning of this file:*/
        signal(SIGPIPE, SIG_IGN);/*Survive on the pipe closing*/
        /*Use childpid as a buffer -- we need not it anymore:*/
        if (read(fdin[0], &childpid, sizeof(pid_t)) < 0) {
            perror("read");
            return (-1);
        }
        /*The father newer writes to the fdin[1] so if we here
        then the father is dead.*/
        for (int thread_number = 0; thread_number != g_fermatExecNum; ++thread_number) {
            kill(g_childpid[thread_number], SIGKILL);
        }

        exit(0);
    }/*if(childpid == 0)*/

    /* Parent process closes up output side of pipe */
    close(fdin[0]);
    signal(SIGCHLD, sigCHL);
    return (0);
}/*startGuard*/

/*Starts Fermat and swallows its stdin/stdout:*/
static pid_t openprogram(FILE **to, FILE **from) {
    int fdin[2], fdout[2];
    pid_t childpid;
    if (pipe(fdin) < 0) {
        perror("pipe");
        return (0);
    }
    if (pipe(fdout) < 0) {
        perror("pipe");
        return (0);
    }

    if ((childpid = fork()) == -1) {
        perror("fork");
        return (0);
    }/*if((childpid = fork()) == -1)*/

    if (childpid == 0) {
        /* Child process closes up input side of pipe */
        close(fdin[1]);
        close(fdout[0]);

        /*reopen stdin:*/
        close(0);
        if (dup(fdin[0]) < 0) {
            perror("dup");
            return (0);
        }
        /*reopen stdout:*/
        close(1);
        if (dup(fdout[1]) < 0) {
            perror("dup");
            return (0);
        }
        /*stderr > /dev/null*/
        close(2);/*close stderr*/
        open("/dev/null", O_WRONLY); /* reopen stderr*/
        /*argc[0] = must be the same as g_thepath:
        Fermat uses it to find the full path:*/
        execlp(g_thepath, g_thepath, NULL);
        /*perror? -nonsense! stdout > /dev/null!*/
        /*perror("execlp");*/

        /*Error?*/
        /*30.07.08, M.Tentyukov: return here is a nonsense! Exit!*/
        /*return(0);*/
        exit(0);
    } else { /* Parent process closes up output side of pipe */
        close(fdin[0]);
        close(fdout[1]);
        if ((*to = fdopen(fdin[1], "w")) == NULL) {
            kill(childpid, SIGKILL);
            return (0);
        }/*if (  (*to=fdopen(fdin[1],"w"))==NULL)*/
        if ((*from = fdopen(fdout[0], "r")) == NULL) {
            fclose(*to);
            kill(childpid, SIGKILL);
            return (0);
        }/*if (  (*from=fdopen(fdout[0],"r"))==NULL)*/
    }
    return childpid;
}/*openprogram*/

/*reads the stream 'from' up to the line 'terminator' (only 'thesize' first
characters are compared):*/
static void readup(FILE *from, const char *terminator, int thesize, int thread_number) {
    char *c;
    for (;;) {
        do {
            for (c = fgets(g_fbuf[thread_number], FROMFERMATBUFSIZE, g_from[thread_number]); *c <= ' '; c++)
                if (*c == '\0')break;
        } while (*c <= ' ');
        if (strncmp(terminator, c, thesize) == 0)
            return;
    }
}/*readup*/

/*Starts Fermat and makes some initializations:*/
static pid_t initFermat(FILE **to, FILE **from, const char *pvars, int thread_number) {
    pid_t childpid;
    char *ch;
    childpid = openprogram(to, from);
    if (childpid == 0)
        return -1;
    /*Fermat is running*/

    /*Switch off floating point representation:*/
    fputs("&d\n0\n", *to);

    /*Set prompt as '\n':*/
    fputs("&(M=' ')\n", *to);
    fflush(*to);

    readup(*from, "> Prompt", 8, thread_number);
    readup(*from, "Elapsed", 7, thread_number);
    char *res;
    res = fgets(g_fbuf[thread_number], FROMFERMATBUFSIZE, *from);

    /*Switch off timing:*/
    fputs("&(t=0)\n", *to);
    fflush(*to);
    readup(*from, "0", 1, thread_number);
    res = fgets(g_fbuf[thread_number], FROMFERMATBUFSIZE, *from);

    /*Switch on "ugly" printing: no spaces in int integers;
    do not omit '*' for multiplication:*/
    fputs("&U\n", *to);
    fflush(*to);
    readup(*from, "0", 1, thread_number);
    res = fgets(g_fbuf[thread_number], FROMFERMATBUFSIZE, *from);

    /*NEW*/
    /*Switch off suppression of output to terminal of int polys.:*/
    fputs("&(_s=0)\n", *to);
    fflush(*to);
    readup(*from, "0", 1, thread_number);
    res = fgets(g_fbuf[thread_number], FROMFERMATBUFSIZE, *from);


    /*Set polymomial variables:*/
    /*pvars looks like "a\nb\nc\n\n":*/
    while (*pvars > '\n') {
        /*Copy the variable up to '\n' into g_fbuf[thread_number]:*/
        /* Modification by A.Smirnov: for compatibility with Mathematica*/
        for (*(ch = g_fbuf[thread_number]) = '\0'; ((*ch = *pvars) > '\n' && (*ch = *pvars) != ','); ch++, pvars++) {
            if (ch - g_fbuf[thread_number] >= FROMFERMATBUFSIZE) {
                return -2;
            }
        }
        *ch = '\0';
        if (*pvars != '\0')pvars++;
        /*Set g_fbuf[thread_number] as a polymomial variable:*/
        fprintf(*to, "&(J=%s)\n", g_fbuf[thread_number]);
        fflush(*to);
        readup(*from, "0", 1, thread_number);
        res = fgets(g_fbuf[thread_number], FROMFERMATBUFSIZE, *from);
    }/*while( *pvars > '\n')*/

    /*Switch off fastest shortcut polygcd method (it is buggy in fermat-3.6.4!):*/
    fputs("&(_t=0)\n", *to);
    fflush(*to);
    readup(*from, "0", 1, thread_number);

    /*Set the number of bits for each symbol power. Fermat provides 128 bits in total.
          We choose 16 bits per symbol here, for a maximum of 128/16 = 8 symbols.
          If the problem exceeds this, Fermat reverts to the slow method.
          The default is 9 bits, for a maximum power of 511. This is *not* sufficient!
          16 bits allows a maximum symbol power of 65535, which "should be" sufficient.*/
    fprintf(*to, "&(_o=16)\n");
    fflush(*to);
    readup(*from, "0", 1, thread_number);
    res = fgets(g_fbuf[thread_number], FROMFERMATBUFSIZE, *from);
    return childpid;
}/*initFermat*/

/*Public function:*/
/* Make some initializations and start Fermat. pvars is a
list of polynomial variables separated by '\n', like: "a\nb\nc"*/
int iniCalc(const char *path, const char *pvars, int threads) {
    char *ch;
    if (((ch = getenv("GTF_THEPATH")) != NULL) &&
        (*ch != '\0')
            ) {
        g_thepath = ch;
    }
    if (*path != '\0') {
        g_thepath = path;
    }

    g_fermatExecNum = threads;
    for (int thread_number = 0; thread_number != g_fermatExecNum; ++thread_number) {
        g_baseout[thread_number] = NULL;
        g_fullout[thread_number] = NULL;
        g_stopout[thread_number] = NULL;
        g_to[thread_number] = NULL;
        g_from[thread_number] = NULL;
        g_childpid[thread_number] = 0;
        g_fbuf[thread_number] = (char *) malloc(FROMFERMATBUFSIZE);

        if ((g_childpid[thread_number] = initFermat(&g_to[thread_number], &g_from[thread_number], pvars,
                                                    thread_number)) < 0) {/*Error?*/
            return (int) g_childpid[thread_number];
        }
        /*Allocate output buffer:*/
        if ((g_baseout[thread_number] = (char *) malloc(DELTA_OUT)) != NULL) {
            g_fullout[thread_number] = g_baseout[thread_number];
            g_stopout[thread_number] = g_baseout[thread_number] + DELTA_OUT;
        } else {/*Memory allocation error, kill started program and exit:*/
            kill(g_childpid[thread_number], SIGKILL);
            waitpid(g_childpid[thread_number], NULL, 0);
            return -1;
        }
    }
    return 0;
}/*initCalc*/

/*Public function:*/
char *calc(const char *buf, int thread_number) {
    const char *c;
    /*Feed the buffer to Fermat:*/
    for (c = buf; *c != '\0'; c++) {
        if (putc(*c, g_to[thread_number]) != *c) {
            fprintf(stderr, "\n!\n%s\nFermat crash on fputc!\n", buf);
            printf("\n!\n%s\nFermat crash on fputc!\n", buf);
            throw 1;
        }
    }
    if (putc('\n', g_to[thread_number]) != '\n') {
        fprintf(stderr, "\n!\n%s\nFermat crash on fputc 2!\n", buf);
        printf("\n!\n%s\nFermat crash on fputc 2!\n", buf);
        throw 1;
    };/*stroke the line*/
    fflush(g_to[thread_number]);/*Now Fermat starts to work*/

    /*Read the Fermat answer (up to "\n\n") and collect everything into the output buffer:*/
    /*Ignore leading empty lines:*/
    do {
        c = fgets(g_fbuf[thread_number], FROMFERMATBUFSIZE, g_from[thread_number]);
        if (c == NULL) {
            fprintf(stderr, "\n!\n%s\nFermat crash on fgets!\n", buf);
            printf("\n!\n%s\nFermat crash on fgets!\n", buf);
            throw 1;
        };
        while (*c <= ' ') {
            if (*c == '\0')break;
            c++;
        }
    } while (*c <= ' ');


    /*initialize the output buffer:*/
    g_fullout[thread_number] = g_baseout[thread_number];

    do {
        while (*c != '\n') {
            if (*c == '\0') break;
            /*ignore '`' and spaces:*/
            if ((*c != ' ') && (*c != '`')) { addtoout(*c, thread_number); }
            c++;
        }

        if (*c == '\0') break;

        c = fgets(g_fbuf[thread_number], FROMFERMATBUFSIZE, g_from[thread_number]);

        if (c == NULL) {
            fprintf(stderr, "\n!\n%s\nFermat crash on fgets 2!\n", buf);
            printf("\n!\n%s\nFermat crash on fgets 2!\n", buf);
            throw 1;
        };

    } while (*c != '\n');
    /*the empty line is the Fermat prompt*/

    addtoout('\0', thread_number);/*Complete the line*/
    return (g_baseout[thread_number]);
}/*calc*/

/*Public function:*/
/*mustCleanup == 0 -- no allocated memory free:*/
void closeCalc() {
    /*Stop Fermat:*/
    for (int thread_number = 0; thread_number != g_fermatExecNum; ++thread_number) {
        fputs("&q\n", g_to[thread_number]);
        fflush(g_to[thread_number]);
        fclose(g_to[thread_number]);
        fclose(g_from[thread_number]);
        kill(g_childpid[thread_number], SIGKILL);
        waitpid(g_childpid[thread_number], NULL, 0);
        free(g_baseout[thread_number]);
        g_baseout[thread_number] = NULL,
                g_fullout[thread_number] = NULL,
                g_stopout[thread_number] = NULL;
    }
}/*closeCalc*/
