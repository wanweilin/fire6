/* equation.h by Alexander Smirnov
 * This file is a part of the FIRE package
 */

#ifndef EQUATION_H_INCLUDED
#define EQUATION_H_INCLUDED

#include "point.h"
#include "gateToFermat.h"
#include <semaphore.h>

#include "FSBAllocator.hh"
#define ALLOCATOR1 FSBAllocator2<pair<const point, vector<pair<point,COEFF> > > >
#define ALLOCATOR2 FSBAllocator2<pair<point,COEFF> >

/*
 * equations are temporary equations not stored in final tables
 * usually equations are generated IBP's
 * the equations are NOT stored in databases
 */

class equation{
    public:

    // used to store requested initial integrals
    static map<vector<t_index>,point> initial;

    // mutexes, semaphores and threads
    static pthread_mutex_t f_submit_mutex[MAX_THREADS];
    static pthread_mutex_t f_receive_mutex[MAX_THREADS];
    static sem_t* f_submit_sem[MAX_THREADS];
    static sem_t* f_receive_sem[MAX_THREADS];
    static pthread_t f_threads[MAX_THREADS];

    //sector jobs
    static list<pair<int,pair<point,string> > > f_jobs[MAX_THREADS];

    // indication to stop fermas
    static bool f_stop;

    //results from fermat
    static list<pair<point,string> >f_result[MAX_THREADS];



    equation() {cout<<"no default construction for equation"<<endl; throw 1;}
    equation(unsigned int n) {
        this->length = 0; // not setting length
        this->terms = (MONOM**)malloc(sizeof(MONOM*)*n);
        this->data = new MONOM[n];
        for (unsigned int i=0;i!=n;++i) terms[i] = data+i;
        // only creating an array of pointers.
        // length is not set because it's a capacity. Length has to be set later;
    }
    ~equation() {
        //for(unsigned int i=0;i!=this->length;++i) delete this->terms[i];
        delete [](this->data);
        free(this->terms);
    };
    //equation(const vector<pair<point,COEFF> >&);


    //vector<pair<point,COEFF> > terms;
    MONOM** terms;
    MONOM* data; // the actual terms. The terms members are initially pointing at data members;

    pair<point_fast,unsigned short> source; // ibp indication;

    // the list of points in the equation
    //vector<point> vmonoms;
    // all coefficients with separators
    //vector<COEFF> coeffs;
//    string coeff;
    // the size of the equation
    unsigned int length;
};

// for function implementations see equation.cpp

bool pair_point_COEFF_smaller(const pair<point,COEFF>& lhs, const pair<point,COEFF>& rhs);

bool p_is_empty(const point&,unsigned short fixed_database_sector = 0);
void p_get(const point&,vector<pair<point,COEFF> >& terms,unsigned short fixed_database_sector = 0);
void p_set(const point&,const vector<pair<point,COEFF> >& terms,unsigned char level,unsigned short fixed_database_sector = 0);
void p_set(const point&,const list<pair<point,COEFF>,ALLOCATOR2 >& terms,unsigned char level,unsigned short fixed_database_sector = 0);
template<class I>
void p_set(const point&,unsigned int n,I termsB,I termsE,
            unsigned char level,unsigned short fixed_database_sector);
vector<point> p_get_monoms(const point&,unsigned short fixed_database_sector = 0);


bool Sort6(const pair<point,string>& lhs, const pair<point,string>& rhs);

void calc_wrapper(string& s,unsigned short thread_number);// if null, not clearing
#ifndef PRIME
void normalize_k(vector<pair<point,COEFF> >& terms,unsigned short thread_number);
void normalize(vector<pair<point,COEFF> >&,unsigned short thread_number);
void normalize_eq(equation* eq,unsigned short thread_number);
#endif

point point_reference(const vector<t_index>& v);
point point_reference_fast(const point_fast& v,unsigned int n);

bool point_fast_smaller_in_sector(point_fast pf1,point_fast pf2,unsigned int n,SECTOR s);

// a way to compare point pointers by their values
struct indirect_more
{
  bool operator()(point lhs, point rhs) const
  {
    return (rhs)<(lhs);
  }
};

// params for the backward reduction stage
struct fermat_worker_params {
        unsigned short queue_number;
        unsigned short fermat_number;
};

static fermat_worker_params paramsF[MAX_THREADS];

void* f_worker(void * par);



#endif // EQUATION_H_INCLUDED
