#ifndef EQUATION_H_INCLUDED
#define EQUATION_H_INCLUDED

#include "point.h"
#include "gateToFermat.h"
#include <semaphore.h>




class equation{
    public:

static map<vector<t_index>,point*> initial;

static pthread_mutex_t f_submit_mutex[MAX_THREADS];
static pthread_mutex_t f_receive_mutex[MAX_THREADS];
static sem_t f_submit_sem[MAX_THREADS];
static sem_t f_receive_sem[MAX_THREADS];
static list<pair<int,pair<point*,string> > > f_jobs[MAX_THREADS];
static bool f_stop;
static list<pair<point*,string> >f_result[MAX_THREADS];
static pthread_t f_threads[MAX_THREADS];
//static bool use_symmetries_in_point_reference;
 //   static vector<equation* > equations;
    equation();
    //point** monoms;
    vector<point*> vmonoms;
    string coeff;
    int length;
};

void eq_free(equation*);
void eq_get(const equation*,string&,vector<point*>&);
void eq_set(equation*,const string&,const vector<point*>&);


void p_free(point*);
void p_get(point*,string&,vector<point*>&);
void p_set(point*,const string&,const vector<point*>&);
vector<point*> p_get_monoms(point *);

bool p2iput(const vector<t_index>& v,char* kbuf,point* p);
point** p2iget(const vector<t_index>& v,char* kbuf);


point* point_reference(const vector<t_index>& v);

bool Sort6(const pair<point*,string>& lhs, const pair<point*,string>& rhs);
void calc_wrapper(string& s,unsigned short thread_number);
void normalize(string& s,vector<point*>& m,unsigned short thread_number);

struct indirect_more
{
  bool operator()(point* lhs, point* rhs) const
  {
    //return *(point::points[rhs])<*(point::points[lhs]);
    return (*rhs)<(*lhs);
  }
};

struct pass_back_wrapper_params {
     //   unsigned short sector_number;
        unsigned short thread_number;
        unsigned short fermat_number;
    //    set<point*,indirect_more> needed;
};

static pass_back_wrapper_params params2[MAX_THREADS];

void* f_worker(void * par);

//void increase_atomic_double(atomic<double>* current,double shift);

#endif // EQUATION_H_INCLUDED
