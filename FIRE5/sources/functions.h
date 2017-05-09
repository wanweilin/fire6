/* functions.h by Alexander Smirnov
* This file is a part of the FIRE package
*/


#ifndef FUNCTIONS_H_INCLUDED
#define FUNCTIONS_H_INCLUDED

#include "equation.h"
#include "FSBAllocator.hh"

#define ALLOCATOR FSBAllocator2<pair<point,vector<pair<const point,COEFF> > > >

//compare point pointers by their values
struct indirect_less
{
    bool operator()(point& lhs, point& rhs) const
    {
        return (lhs)<(rhs);
    }
};

// for function implementations see functions.cpp
void run_child(int* pipe_from_child,int* pipe_to_child,int test_sector,int thread_ready);
void watch_child(int* pipe_from_child,int* pipe_to_child,int test_sector,int thread_ready,pid_t pid);

void* pass_back_wrapper(void* par);

string GBsize(int64_t size);
int64_t realsize(KCDB* db);
void process_mem_usage(bool silent=false);
void print_memory(__uint64_t mem,int power_level);
string mem_symbol(int power_level);

bool add_problem(const unsigned short,const char*);
void normalize(string&,vector<point>&,unsigned short thread_number);

void apply_table(vector<pair<point,COEFF> >& terms,bool forward_mode,bool fixed_last,unsigned short fixed_database_sector,unsigned short sector_level) ;

set<point,indirect_more>::reverse_iterator expressed_by(set<point,indirect_more> &, const set<point> & no, unsigned short sector_number,bool* has_high);
bool express_and_pass_back(map<point,vector<pair<point,COEFF> >,indirect_more,ALLOCATOR >& to_test,const set<point>& no, unsigned short sector);
void pass_back(int thread_number,const set<point,indirect_more> &,set<point,indirect_more>::const_reverse_iterator ritr,bool forward_mode,unsigned short fixed_database_sector = 0);

#ifdef PRIME
    void split(list<pair<point,COEFF>,FSBAllocator2<pair<point,COEFF> > >&,unsigned short sector_number);
#else
    void split(vector<pair<point,COEFF> >&,unsigned short sector_number);
#endif

vector<t_index>  apply_find_highest (const vector<vector<t_index> >& m,SECTOR sector);

#ifdef PRIME
    void add_to(list<pair<point,COEFF>,FSBAllocator2<pair<point,COEFF> > >& terms1,const vector<pair<point,COEFF> >& terms2,const COEFF& coeff,bool skip_last=false);
#else
    void add_to(vector<pair<point,COEFF> >& terms1,const vector<pair<point,COEFF> >& terms2,vector<pair<point,COEFF> >& rterms,const COEFF& coeff,bool skip_last=false);
#endif

void apply(const vector<vector<COEFF> >& cc,const vector<point_fast>& m,point_fast,const SECTOR ssector,const unsigned int n,equation** equation);


point_fast lowest_in_sector_orbit_fast(point_fast p,unsigned int n,SECTOR s, vector<vector<vector<t_index> > >& sym);

void Laporta(unsigned short thread_number,unsigned short ssector_number);
void Laporta_reverse(unsigned short thread_number,unsigned short ssector_number);
void perform_substitution(unsigned short thread_number,unsigned short ssector_number);

void Evaluate();
void Evaluate_reverse(map<unsigned short,set<vector<unsigned int> > > global_levels);
void work_with_master();

int s2i(const char* digit, int& result);
int s2v(const char* digit, vector<t_index>& result);
int s2vv(const char* digit, vector<vector<t_index> >& result);
int s2vvv(const char* digit, vector<vector<vector<t_index> > >& result);


set<point_fast> level_points_fast(unsigned short dimension,point_fast s,const unsigned int pos,const unsigned int neg);
unsigned int generate_ibps(point&,const set<vector<unsigned int> > current_levels,equation***,vector<point_fast >& IBPdegree,vector<vector<vector<COEFF> > >& sscc,vector<vector<point_fast > >& mm);

unsigned int sort_ibps(point&,const set<vector<unsigned int> > current_levels,multimap<point,pair<point_fast,unsigned short> >& ibps,vector<point_fast >& IBPdegree,vector<point_fast >& IBPdegreeFull,vector<vector<vector<COEFF> > >& sscc,vector<vector<point_fast > >& mm);

struct reduce_in_level_params {
    point Corner;
    set<vector<unsigned int> > current_levels;
    vector<point_fast > IBPdegree;
    vector<point_fast > IBPdegreeFull;
    vector<vector<vector<COEFF> > > sscc;
    vector<vector<point_fast > > mm;
    set<point> masters;
};

void* reduce_in_level(void * par);

void mark_master_integrals(point&,const unsigned int,const unsigned int,set<point>& masters);
vector<vector<unsigned int> > under_levels(const unsigned int, const unsigned int);
vector<unsigned int> needed_level(const unsigned int, const unsigned int);


int parse_config(const char* filename,set<point,indirect_more>&,string&,int sector,bool force_no_send_to_parent=false);
void add_needed(map<unsigned short,set<point> >& needed_lower,point p);




void clear_sector(unsigned short sn,set<point,indirect_more>* ivpl);



bool sort_pair_point_coeff_by_point(const pair<point,COEFF>& lhs, const pair<point,COEFF>& rhs);
vector<pair<point,COEFF> > group_equal_in_sorted(const vector<pair<point,COEFF> >& mon);


#endif // FUNCTIONS_H_INCLUDED
