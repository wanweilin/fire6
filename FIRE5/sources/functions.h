#ifndef FUNCTIONS_H_INCLUDED
#define FUNCTIONS_H_INCLUDED

#include "equation.h"

/*
class MyDB : public kyotocabinet::PolyDB {
    private:
        kyotocabinet::BasicDB* db__;
    public:
        kyotocabinet::BasicDB* getDB() {
            db__=db_;
            return db__;
        }
};
*/


struct Laporta_params {
        unsigned short sector_number;
        unsigned short thread_number;
        set<point*> needed;
};


struct indirect_less
{
  bool operator()(point* lhs, point* rhs) const
  {
//    return *(point::points[lhs])<*(point::points[rhs]);
    return (*lhs)<(*rhs);
  }
};







void* pass_back_wrapper(void* par);

string GBsize(int64_t size);
int64_t realsize(KCDB* db);
void process_mem_usage(double& vm_usage, double& resident_set);

        bool add_problem(const unsigned short,const char*);
        void normalize(string&,vector<point*>&,unsigned short thread_number);
        point* apply_table(int thread_number,string& s,vector<point*>& m,bool* changed,point** pp=NULL,point** save=NULL,unsigned int* virts_number=NULL,set<point*,indirect_more>* ivpl=NULL,set<point*,indirect_more>::iterator* ivpl_counter=NULL) ;

        set<point*,indirect_more> expressed_by(const set<point*,indirect_more> &, const set<point*> & no=set<point*>(),bool return_all=false, point** sector=NULL,bool* has_high=NULL);
        void pass_back(int thread_number,const set<point*,indirect_more> &,point** pp=NULL,unsigned int* virts_number=NULL,set<point*,indirect_more>* ivpl=NULL,set<point*,indirect_more>::iterator* ivpl_counter=NULL);
        void split(string&,vector<point*>&,    point* p,unsigned int* virts_number=NULL,set<point*,indirect_more>* ivpl=NULL,set<point*,indirect_more>::iterator* ivpl_counter=NULL);
        vector<t_index>  apply_find_highest (const string& s,const vector<vector<t_index> >& m,const vector<t_index>& vz,unsigned short thread_number);


        void add_to(string& s1,vector<point*>& m1,const string& s2,const vector<point*> m2,const string& coeff,bool skip_last=false);

        void apply(const string& s,const vector<vector<t_index> >& m,const vector<t_index>&,const vector<t_index>& ssector,string& ss,vector<point*>& mm,bool no_symmetries,unsigned short thread_number);
  //      void Laporta(point*);
//        void Laporta(const set<point*,indirect_more>&);
void* Laporta(void*);

        void Evaluate(point*);
        void Evaluate(set<point*,indirect_more>&);

int s2i(const char* digit, int& result);
int s2v(const char* digit, vector<t_index>& result);
int s2vv(const char* digit, vector<vector<t_index> >& result);
int s2vvv(const char* digit, vector<vector<vector<t_index> > >& result);


        set<point*> level_points(point*,const unsigned int,const unsigned int);
        void generate_ibps(point*,const unsigned int,const unsigned int,vector<equation* >&,unsigned short thread_number);
        void mark_master_integrals(point*,const unsigned int,const unsigned int,set<point*>& masters,unsigned short thread_number);
        vector<vector<unsigned int> > under_levels(const unsigned int, const unsigned int);
        vector<unsigned int> needed_level(const unsigned int, const unsigned int);


int parse_config(const char* filename,set<point*,indirect_more>&,string&);




//double CalcDeterminant( float **mat, int order);
// calculate the cofactor of element (row,col)
//int GetMinor(float **src, float **dest, int row, int col, int order);

// matrix inversioon
// the result is put in Y
//void MatrixInversion(float **A, int order, float **Y);


//int detrm(int[MAX_IND][MAX_IND],int);  //to find the determinant of the matrix
//void cofact(int[MAX_IND][MAX_IND],int); //to find the cofactors of the matrix
//void trans(int[MAX_IND][MAX_IND],int[MAX_IND][MAX_IND],int); /*to find the transpose of the cofactors of the matrix*/


void clear_garbage(set<unsigned short> this_sectors);
void clear_sector(unsigned short sn);


bool optimize_database(bool optimize_now,bool *needs_restart2);

void sync_test(int i,bool finished);

#endif // FUNCTIONS_H_INCLUDED
