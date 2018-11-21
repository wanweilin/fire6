/* functions.h by Alexander Smirnov
* This file is a part of the FIRE package
*/


#ifndef FUNCTIONS_H_INCLUDED
#define FUNCTIONS_H_INCLUDED

#include "equation.h"
#include "FSBAllocator.hh"


// for function implementations see functions.cpp
void run_child(int *pipe_from_child, int *pipe_to_child, int test_sector, int thread_ready);

void watch_child(int *pipe_from_child, int *pipe_to_child, int test_sector, int thread_ready, pid_t pid);

string GBsize(int64_t size);

int64_t realsize(KCDB *db);

void process_mem_usage(bool silent = false);

void print_memory(__uint64_t mem, int power_level, int silent = 0);

string mem_symbol(int power_level);

bool add_problem(const unsigned short problem_number, const char *cc, const unsigned short sector); //TODO: This is implemented in parser.cpp, probably should be moved there

void apply_table(const vector<pair<point, COEFF> > &terms, bool forward_mode, bool fixed_last,
                 unsigned short fixed_database_sector, unsigned short sector_level, unsigned int thread_number,
                 bool kira_norm);

set<point, indirect_more>::reverse_iterator
expressed_by(set<point, indirect_more> &, const set<point> &no, unsigned short sector_number, bool *has_high);

bool express_and_pass_back(map<point, vector<pair<point, COEFF> >, indirect_more, ALLOCATOR1 > &to_test,
                           unsigned short sector, unsigned int thread_number);

void pass_back(const set<point, indirect_more> &, set<point, indirect_more>::const_reverse_iterator ritr,
          unsigned short fixed_database_sector);

#ifdef PRIME
void split(list<pair<point, COEFF>, ALLOCATOR2 > &, unsigned short sector_number);
#else
void split(vector<pair<point, COEFF> > &, unsigned short sector_number);
#endif

vector<t_index> apply_find_highest(const vector<vector<t_index> > &m, SECTOR sector);

#ifdef PRIME
void add_to(list<pair<point, COEFF>, FSBAllocator2<pair<point, COEFF> > > &terms1,
        const vector<pair<point, COEFF> > &terms2, const COEFF &coeff, bool skip_last);
#else
void add(const vector<pair<point, COEFF> > &terms1, const vector<pair<point, COEFF> > &terms2,
         vector<pair<point, COEFF> > &rterms, const COEFF &coeff, bool skip_last, bool kira_norm);
#endif

void apply(const vector<vector<COEFF> > &cc, const vector<point_fast> &m, point_fast v, const SECTOR ssector_fast,
           const unsigned int n, equation **eq, unsigned int thread_number);

point_fast lowest_in_sector_orbit_fast(const point_fast &p, unsigned int n, SECTOR s,
                                       const vector<vector<vector<t_index> > > &sym);

void Laporta(unsigned short thread_number, unsigned short ssector_number);

void perform_substitution(unsigned short thread_number, unsigned short ssector_number);

void Evaluate();

void work_with_master();

//TODO: This \/ is implemented (and mostly used) in parser.cpp, probably should be moved there
int s2i(const char *digit, int &result); // this is used in many places

int s2v(const char *digit, vector<t_index> &result);

int s2vv(const char *digit, vector<vector<t_index> > &result);

int s2vvv(const char *digit, vector<vector<vector<t_index> > > &result);
//TODO: This /\ is implemented in parser.cpp, probably should be moved there

unsigned int sort_ibps(const point &, const set<vector<unsigned int> > &current_levels,
                       vector<pair<point, pair<point_fast, unsigned short> > > &ibps,
                       const vector<point_fast> &IBPdegree,
                       const vector<point_fast> &IBPdegreeFull);

void make_master(const point &);

struct reduce_in_level_params {
    point Corner;
    vector<point_fast> IBPdegree;
    vector<point_fast> IBPdegreeFull;
    vector<vector<vector<COEFF> > > sscc;
    vector<vector<point_fast> > mm;
    unsigned int thread_number;
};

void *reduce_in_level(void *par);

void mark_master_integrals(const point &, const unsigned int, const unsigned int);

vector<vector<unsigned int> > under_levels(const unsigned int, const unsigned int);

int parse_config(const char *filename, set<point, indirect_more> &, string &, int sector,
                 bool force_no_send_to_parent = false); //TODO: This is implemented in parser.cpp, probably should be moved there

void add_needed(map<unsigned short, set<point> > &needed_lower, const point &p);

void clear_sector(unsigned short sn, set<point, indirect_more> *ivpl);

bool sort_pair_point_coeff_by_point(const pair<point, COEFF> &lhs, const pair<point, COEFF> &rhs);

vector<pair<point, COEFF> > group_equal_in_sorted(const vector<pair<point, COEFF> > &mon);

#endif // FUNCTIONS_H_INCLUDED
