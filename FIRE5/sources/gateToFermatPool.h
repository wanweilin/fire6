/*
    Copyright (C) Alexander Smirnov and Mikhail Tentyukov.
    This file is part of the program gateToFermatPool.
    The program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License version 2 as
    published by the Free Software Foundation.

    The program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.
*/
#ifndef GATETOFERMATPOOL_H
#define GATETOFERMATPOOL_H 1
#define THEPATH "/users/ttp/tentukov/frm/ASmirnov/fermat/ferl"
#define MAX_FERMAT_EXE 1024

#ifdef __cplusplus
extern "C" {
#endif

#ifndef my_int
#include <stdint.h>
#define my_int uint32_t
#endif

#define DELTA_OUT 4096
#define DELTA_POOL 512

/*
#define DELTA_OUT 4
#define DELTA_POOL 4
*/
typedef struct {
   unsigned long l;
   char *buf;
}buf_t;

typedef struct {
   my_int key;
   buf_t *buf;
}cell_t;

/* Make some initializations and start nFermat exemplars of Fermat.
   pvars is a list of polynomial variables separated by '\n', like:
   "a\nb\nc". treminator is a string terminator (instead of '\0').*/
int ini_calc(const int nFermat,const char* path,const char *pvars, char terminator);

#define get_buf(c) (c->buf->buf)

#define get_key(c) (c->key)

int get_pending(void);

int collect_garbage(void);
/*
Extracts the cell from g_outputQ, puts it into g_processedQ
and returns the pointer to the cell.
If the queue g_outputQ is empty semantics depend on the argument
timeout.  If timeout==0, the method returns NULL. If timeout>0, the
metod will wait somebody but not longer than timeout (in
millisecs). If timeout<0, then:
if number of pending jobs is >= abs(timeout), the method
will wait somebody forever, otherwise it returns NULL.
So, if timeout=-1, the method will wait while somebody is ready if at
least one job is in process, if timeout=-2, the method returns NULL if
only one job is running< or no jobs at all, and will wait while
somebody is ready, otherwise:
*/
cell_t *get_result(int timeout);

/*
asks a new cell from g_freeQ, if no, asks newPoolCell() and re-call the queue.
Then it puts its argument to cell->buf and queues the cell to the input queue
(g_inputQ) and signals to a thread pool.
*/
int submit(my_int key,const char *buf);

void close_calc(void);

/*
   goes through the queue g_processedQ. It extracts each cell, take off a
   buffer and puts it to g_bufQ, and finally puts the cell with buf=NULL
   to g_freeQ. Returns 0 in success.
*/
int release_results(void);

#ifdef __cplusplus
}
#endif

#endif
