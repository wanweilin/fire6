#ifndef COMMON_H_INCLUDED
#define COMMON_H_INCLUDED
#define MAX_THREADS 64
#define _XOPEN_SOURCE 600
#include <unistd.h>
#include <fcntl.h>
//#include <atomic>
#define MAX_SECTORS 128*256
//#define __GXX_EXPERIMENTAL_CXX0X__ 1
// the sector bytes allow up to


#include <iostream>
#include <fstream>
#include <string>
#include <map>
#include <list>
#include <set>
#include <vector>
#include <unistd.h>
#include <sys/time.h>
#include <algorithm>
#define private public // mean trick
#include <kclangc.h>
#include <kcpolydb.h>
#include <kcdb.h>
#include <kchashdb.h>
#include <stdint.h>
#include <snappy.h>
#include <kcutil.h>

#define t_index char
#define MAX_IND 21
// 5-loop propagator = 20
// 6-loop bubble = 21
// max_level is set to 15 - this is the maximum for the 6-loop bubble
// but if needed, we might start storing not the level, but the difference with




using namespace std;

static bool TCDEBUG=false;
//static int needed_up_to[MAX_IND+1];
static set<unsigned short> needed_in[MAX_SECTORS+1];
static set<unsigned short> needed_for[MAX_SECTORS+1];

class SnappyCompressor : public kyotocabinet::Compressor {
private:
  char* compress(const void* buf, size_t size, size_t* sp) {
    _assert_(buf && size <= MEMMAXSIZ && sp);
    *sp = snappy::MaxCompressedLength(size);
    char *out = new char[*sp+1];
    snappy::RawCompress((const char*)buf, size, out, sp);
    out[*sp]='\0';
    return out;
  }
  char* decompress(const void* buf, size_t size, size_t* sp) {
    _assert_(buf && size <= MEMMAXSIZ && sp);
    if (!snappy::GetUncompressedLength((const char*)buf, size, sp)) {
        return NULL;
    }
    char *out = new char[*sp+1];
    if (!snappy::RawUncompress((const char*)buf, size, out)) {
	delete[] out;
        return NULL;
    }
    out[*sp]='\0';
    return out;
  }
};




int positive_index(vector<t_index>);
        bool over(const vector<t_index>&,const vector<t_index>&);
        vector<t_index> sector(const vector<t_index>&);
        vector<t_index> corner(const vector<t_index>&);
        vector<t_index> degree(const vector<t_index>&);
        vector<t_index> sector_degree(const vector<t_index>&,const vector<t_index>&,const vector<t_index>&);
        vector<unsigned int> level(const vector<t_index>&);
        void print_vector(const vector<t_index>& v);
        void print_vector(const vector<unsigned int>& v);
        void print_2vector(const vector<vector<t_index> >& v);
    void Orbit(const vector<t_index>& v2,vector<vector<t_index> >& orbit,vector<vector<vector<t_index> > >&);
    vector<vector<t_index> > make_ordering(vector<t_index>&);
    vector<vector<t_index> > all_sectors(unsigned int d,int positive,int positive_start);
    vector<vector<t_index> >& ordering(vector<t_index>&);
    unsigned short sector_number(const vector<t_index>&);
    vector<t_index> make_vector(t_index const *);
    void make_array(vector<t_index>&,t_index*);
string int2string(int);

class common{
public:

static int virtual_sector;

static bool autoopen;
static int autoopen_counter;

static int64_t total_realsize;

static int abs_max_level;
static int abs_min_level;

static int max_level;

static int abs_min_sector;
static int abs_max_sector;
static int max_sector;

static int current_level;
static bool only_masters;
static KCDB *points[MAX_SECTORS+1];
static bool points_open[MAX_SECTORS+1];
static int64_t db_size1[MAX_SECTORS+1];
static int64_t db_size2[MAX_SECTORS+1];
static int64_t db_size3[MAX_SECTORS+1];
static int buckets[MAX_SECTORS+1];
static int64_t buckets_full[MAX_SECTORS+1];
static int64_t entries[MAX_SECTORS+1];
static bool memory_db;

static string FIRE_folder;
//static map<char,KCDB *> points;
static int msiz;

    static map<unsigned short,vector<bool> > ehandle_has;

    static uint64_t c_time;
    static uint64_t thread_time;
    static unsigned long points_total;
    static unsigned long points_cur;
    static unsigned long points_max;
    static unsigned long virt_total;
    static unsigned long virt_cur;
    static unsigned long virt_max;
    static unsigned long eqs_total;
    static unsigned long eqs_cur;
    static unsigned long eqs_max;

    static string path;




    static map<unsigned short,vector<pair<string,vector<vector<t_index> > > > > ibps;
    static map<pair<unsigned short,vector<t_index> >,vector<pair<pair<pair<string,vector<vector<t_index> > > ,vector<vector<t_index> > >,pair<vector<t_index>,vector<vector<t_index> > > > > > sbases;
    static map<pair<unsigned short,vector<t_index> >,vector<vector<t_index> > >  orderings;
    static map<pair<unsigned short,unsigned short>,vector<vector<t_index> > >  iorderings;
    static map<pair<unsigned short,vector<t_index> >,unsigned short> sector_numbers;
    static map<unsigned short,vector<vector<t_index> > > sectors;
    static map<unsigned short,vector<vector<vector<t_index> > > > symmetries;

    static set<pair<unsigned short,vector<t_index> > > lsectors; //lower than others in their level

    static set<pair<pair<unsigned short,vector<t_index> >,pair<int,int> > > used_ibps;
    static map<pair<unsigned short,unsigned short>,
            vector<
                pair<vector<
                        pair<vector<t_index>,
                            pair<short,bool>
                        >
                    >,
                    vector<
                        pair<string,vector<pair<
                                            vector<t_index>,
                                            short
                                            >
                                        >
                        >
                    >
                >
            >
           > lbases;
    static map<pair<unsigned short,unsigned short>,
             pair<vector<t_index>,
                vector<
                    pair<
                        vector<
                            pair<string,vector<t_index> >
                            >,
                    t_index>
                >
              >
           > dbases;

    static unsigned short global_pn;
    static int threads_number;
    static int f_number;
};

void clear_database(int number);

void open_database(KCDB** db,int msiz,int number);

void reopen_database(KCDB** db,int msiz,int number);

void close_database(KCDB** db,int number);


bool in_lsectors(unsigned short test_sector);






#endif // COMMON_H_INCLUDED
