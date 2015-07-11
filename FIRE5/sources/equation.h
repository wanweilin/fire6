/* equation.h by Alexander Smirnov
 * This file is a part of the FIRE package
 */

#ifndef EQUATION_H_INCLUDED
#define EQUATION_H_INCLUDED

#include "point.h"
#include "gateToFermat.h"
#include <semaphore.h>


/*
 * equations are temporary equations not stored in final tables
 * usually equations are generated IBP's 
 * the equations are NOT stored in databases
 */

class equation{
    public:

    // used to store requested initial integrals
    static map<vector<t_index>,point*> initial;
    
    // mutexes, semaphores and threads
    static pthread_mutex_t f_submit_mutex[MAX_THREADS];
    static pthread_mutex_t f_receive_mutex[MAX_THREADS];
    static sem_t* f_submit_sem[MAX_THREADS];
    static sem_t* f_receive_sem[MAX_THREADS];
    static pthread_t f_threads[MAX_THREADS];
    
    //sector jobs
    static list<pair<int,pair<point*,string> > > f_jobs[MAX_THREADS];
    
    // indication to stop fermas
    static bool f_stop;
    
    //results from fermat
    static list<pair<point*,string> >f_result[MAX_THREADS];
    

    equation();

    // the list of points in the equation
    vector<point*> vmonoms;
    // all coefficients with separators
    string coeff;
    // the size of the equation
    int length;
};

// for function implementations see equation.cpp
void eq_free(equation*);
void eq_get(const equation*,string&,vector<point*>&);
void eq_set(equation*,const string&,const vector<point*>&);


void p_free(point*);
bool p_is_empty(point*);
void p_get(point*,string&,vector<point*>&);
void p_set(point*,const string&,const vector<point*>&,unsigned char level);  // we will be storing the level, we need it up to
vector<point*> p_get_monoms(point *);

bool p2iput(const vector<t_index>& v,char* kbuf,point* p);
point** p2iget(const vector<t_index>& v,char* kbuf);


point* point_reference(const vector<t_index>& v);

bool Sort6(const pair<point*,string>& lhs, const pair<point*,string>& rhs);
void calc_wrapper(string& s,unsigned short thread_number);// if null, not clearing
void normalize(string& s,vector<point*>& m,unsigned short thread_number);

// a way to compare point pointers by their values
struct indirect_more
{
  bool operator()(point* lhs, point* rhs) const
  {
    return (*rhs)<(*lhs);
  }
};

// params for the backward reduction stage
struct pass_back_wrapper_params {
        unsigned short thread_number;
        unsigned short fermat_number;
};

static pass_back_wrapper_params params2[MAX_THREADS];

void* f_worker(void * par);



#endif // EQUATION_H_INCLUDED
