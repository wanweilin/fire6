/* functions.h by Alexander Smirnov
 * This file is a part of the FIRE package
 */


#ifndef FUNCTIONS_H_INCLUDED
#define FUNCTIONS_H_INCLUDED

#include "equation.h"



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
	
        point apply_table(int thread_number,string& s,vector<point>& m,bool* changed,unsigned short sector_number = 0,point* save=NULL,unsigned int* virts_number=NULL,set<point,indirect_more>* ivpl=NULL,set<point,indirect_more>::iterator* ivpl_counter=NULL,unsigned short fixed_database_sector = 0) ;
	
        set<point,indirect_more> expressed_by(const set<point,indirect_more> &, const set<point> & no, unsigned short sector_number,bool* has_high,bool fixed_sector = false);

	void pass_back(int thread_number,const set<point,indirect_more> &,unsigned short sector = 0,unsigned int* virts_number=NULL,set<point,indirect_more>* ivpl=NULL,set<point,indirect_more>::iterator* ivpl_counter=NULL
	    ,unsigned short fixed_database_sector = 0
	);
        void split(string&,vector<point>&,unsigned short sector_number,unsigned int* virts_number=NULL,set<point,indirect_more>* ivpl=NULL,set<point,indirect_more>::iterator* ivpl_counter=NULL);
        vector<t_index>  apply_find_highest (const string& s,const vector<vector<t_index> >& m,const vector<t_index>& vz,unsigned short thread_number);


        void add_to(string& s1,vector<point>& m1,const string& s2,const vector<point> m2,const string& coeff,bool skip_last=false);

        void apply(const string& s,const vector<vector<t_index> >& m,const vector<t_index>&,const vector<t_index>& ssector,string& ss,vector<point>& mm,bool no_symmetries,unsigned short thread_number);

	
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


        set<point> level_points(point&,const unsigned int,const unsigned int);
        void generate_ibps(point&,const unsigned int,const unsigned int,vector<equation* >&,unsigned short thread_number);
        void mark_master_integrals(point&,const unsigned int,const unsigned int,set<point>& masters);
        vector<vector<unsigned int> > under_levels(const unsigned int, const unsigned int);
        vector<unsigned int> needed_level(const unsigned int, const unsigned int);


	int parse_config(const char* filename,set<point,indirect_more>&,string&,int sector,bool force_no_send_to_parent=false);
	void add_needed(map<unsigned short,set<point> >& needed_lower,point p);



	
	void clear_sector(unsigned short sn,set<point,indirect_more>* ivpl);


	

#endif // FUNCTIONS_H_INCLUDED
