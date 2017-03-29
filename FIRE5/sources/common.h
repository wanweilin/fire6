/* common.h by Alexander Smirnov
 * This file is a part of the FIRE package
 * It contains multiple definitions of static variables
 * (class common)
 */

#include <fcntl.h>

#ifndef COMMON_H_INCLUDED
#define COMMON_H_INCLUDED
#define MAX_THREADS 64
//#define _XOPEN_SOURCE 700
#include <unistd.h>


#define MAX_SECTORS 128*256
#define MAX_SOCKET_THREADS 64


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
//#define private public // mean trick
#include <kclangc.h>
#include <kcpolydb.h>
#include <kcdb.h>
#include <kchashdb.h>
#include <stdint.h>
#include <lz4.h>
#include <lz4hc.h>
#include <kcutil.h>

#define t_index char
#define MAX_IND 22

// 5-loop propagator = 20
// 6-loop bubble = 21
// max_level is set to 15 - this is the maximum for the 6-loop bubble
// but if needed, we might start storing not the level, but the difference with

#define SECTOR uint32_t
// we need a bit for each sector coordinate.

struct COEFF {
    std::string s;
    unsigned long long n;
};


using namespace std;

enum t_compressor {
    C_NONE = 0,
    C_SNAPPY = 1,
    C_ZLIB = 2,
    C_LZO = 3,
    C_LZ4 = 4,
    C_LZ4HC = 5,
};


// sectors that use the given sector in tables
static set<unsigned short> needed_for[MAX_SECTORS+1];

#ifdef WITH_SNAPPY

#include <snappy.h>

// snappy compressor extension for the kyotocabinet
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

#endif

class LZ4Compressor : public kyotocabinet::Compressor {
private:
   //char workmem[LZ4_MEM_COMPRESS];

   char* compress(const void* buf, size_t size, size_t* sp) {
    _assert_(buf && size <= MEMMAXSIZ && sp);
    *sp =  LZ4_COMPRESSBOUND(size);
    char *out = new char[*sp+2];

    *sp = LZ4_compress_default(((const char*)buf),out+1,size,*sp);
    if ((*sp)<=0) {
 	delete[] out;
	fprintf(stderr,"Can't compress\n");
        return NULL;
    }

    unsigned char ratio = ((unsigned int) size) / ((unsigned int) *sp);
    ++ratio;
    ++(*sp);
//    cout<<size<<" -> "<<*sp<<endl;
  //  ++ratio;
    ((unsigned char*) out)[0] = ratio;
    out[*sp+1]='\0';
    return out;
  }
  char* decompress(const void* buf, size_t size, size_t* sp) {
    _assert_(buf && size <= MEMMAXSIZ && sp);
      //cout<<*sp<<" <- "<<size<<endl;
    unsigned int lim = size*(((unsigned char*) buf)[0]);

    char *out = new char[lim];
    *sp = LZ4_decompress_safe (((char*)buf)+1, out, size-1, lim);
    if ((*sp)<=0) {
	delete[] out;
	fprintf(stderr,"Can't decompress\n");
        return NULL;
    }
    out[*sp]='\0';
    return out;
  }

};

class LZ4HCCompressor : public kyotocabinet::Compressor {
private:
   //char workmem[LZ4_MEM_COMPRESS];

   char* compress(const void* buf, size_t size, size_t* sp) {
    _assert_(buf && size <= MEMMAXSIZ && sp);
    *sp =  LZ4_COMPRESSBOUND(size);
    char *out = new char[*sp+2];

    *sp = LZ4_compress_HC(((const char*)buf),out+1,size,*sp,9);
    if ((*sp)<=0) {
 	delete[] out;
	fprintf(stderr,"Can't compress\n");
        return NULL;
    }

    unsigned char ratio = ((unsigned int) size) / ((unsigned int) *sp);
    ++ratio;
    ++(*sp);
//    cout<<size<<" -> "<<*sp<<endl;
  //  ++ratio;
    ((unsigned char*) out)[0] = ratio;
    out[*sp+1]='\0';
    return out;
  }
  char* decompress(const void* buf, size_t size, size_t* sp) {
    _assert_(buf && size <= MEMMAXSIZ && sp);
      //cout<<*sp<<" <- "<<size<<endl;
    unsigned int lim = size*(((unsigned char*) buf)[0]);

    char *out = new char[lim];
    *sp = LZ4_decompress_safe (((char*)buf)+1, out, size-1, lim);
    if ((*sp)<=0) {
	delete[] out;
	fprintf(stderr,"Can't decompress\n");
        return NULL;
    }
    out[*sp]='\0';
    return out;
  }

};


  // declarations of functions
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
  void make_ordering(t_index *,vector<t_index>&);
  vector<vector<t_index> > all_sectors(unsigned int d,int positive,int positive_start);
  vector<vector<t_index> >& ordering(vector<t_index>&);
  unsigned short sector_number(const vector<t_index>&);
  vector<t_index> make_vector(t_index const *);
  void make_array(vector<t_index>&,t_index*);
  string int2string(int);

  // fast versions
  SECTOR sector_fast(const vector<t_index>&);

  // common class - only static members
  class common{
  public:


    static unsigned short* sector_numbers_fast;
    static t_index* orderings_fast; // a sequence of MAX_IND * MAX_IND matrixes


    static bool reverse;

    // compressor for entries
    static t_compressor compressor;

    // the number of a non-sector - the highest one that is used for all global symmetry mappings
    static int virtual_sector;

    // maximal and minimal levels and sectors encountered
    static int abs_max_level;
    static int abs_min_level;
    static int max_level;
    static int abs_min_sector;
    static int abs_max_sector;
    static int max_sector;

    // the current level during reduction
    static int current_level;

    //whether to save only masters
    static bool only_masters;

    //whether not to lock the database
    static bool nolock;

    static char username[128];

    //database handlers
    static KCDB *points[MAX_SECTORS+1];

    // database bucket settings and sizes
    static int buckets[MAX_SECTORS+1];
    static int64_t buckets_full[MAX_SECTORS+1];
    static int64_t entries[MAX_SECTORS+1];

    // with equations those
    static int64_t entries_max[MAX_SECTORS+1];
    static int64_t entries_tot[MAX_SECTORS+1];
    static int64_t entries_eqs[MAX_SECTORS+1];

    // whether it is a RAM database
    static bool memory_db;

    // pipes for expression communication
    static FILE* child_stream_from_child;
    static FILE* child_stream_to_child;
    static bool receive_from_child;
    static bool send_to_parent;

    static unsigned short port;

    // keep all entries
    static bool keep_all;

    // it's the FLAME binary called with 0
    static bool remote_worker;

    // folder with input and output
    static string FIRE_folder;

    static string config_file;

    // database tuning
    static int msiz;


    // variables for statistics
    static uint64_t c_time;
    static uint64_t thread_time;
    static unsigned long eqs_total;
    static unsigned long eqs_cur;
    static unsigned long eqs_max;

    // databse path
    static string path;

    // for copies of databases
    static string cpath;

    // use all ibps
    static bool all_ibps;

    // integration by part relations (without substituting indices)
    static map<unsigned short,vector<pair<string,vector<vector<t_index> > > > > ibps;

    // sbases (the groebner approach)
    static map<pair<unsigned short,vector<t_index> >,vector<pair<pair<pair<string,vector<vector<t_index> > > ,vector<vector<t_index> > >,pair<vector<t_index>,vector<vector<t_index> > > > > > sbases;

    // orderings in sectors and their inverse
    static map<pair<unsigned short,vector<t_index> >,vector<vector<t_index> > >  orderings;
    static map<pair<unsigned short,unsigned short>,vector<vector<t_index> > >  iorderings;

    // maps sectors (as vectors) to numbers) and backwards
    static map<pair<unsigned short,vector<t_index> >,unsigned short> sector_numbers;
    static map<unsigned short,vector<vector<t_index> > > sectors;

    // global symmetries
    static map<unsigned short,vector<vector<vector<t_index> > > > symmetries;

    //lower than others in their level
    static set<pair<unsigned short,vector<t_index> > > lsectors;


    // Lee bases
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

    // Lee symmetries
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

    // Lee internal symmetries
    static map<pair<unsigned short,unsigned short>,
	    vector< // because there can be multiple
             pair<vector<t_index>,
                vector<
                    pair<
                        vector<
                            pair<string,vector<t_index> >
                            >,
                    t_index>
                >
              >
            >
           > ibases;


    // the diagram number in use
    static unsigned short global_pn;

    // the number of threads
    static int threads_number;

    // substitution threads; should be decreased in case of
    // terminate called after throwing an instance of 'std::runtime_error'
    // what():  pthread_key_create
    static int sthreads_number;

    // the number of fermat processes
    static int f_number;

    // the number of fermat separate queues
    // 1 by default which means all sectors use same fermat queue
    static int f_queues;

    static bool save_external;
    static int print_step;
    static uint64_t prime;
    static string minus_one;
    static map<string,string> variable_replacements;
};


// some more function declarations
bool database_exists(int number);
void clear_database(int number);
void open_database(KCDB** db,int msiz,int number,bool reorganize=false);
void reopen_database(KCDB** db,int msiz,int number);
void close_database(KCDB** db,int number);
bool in_lsectors(unsigned short test_sector);
void read_from_stream(char** buf, int* buf_size, FILE* stream_from_child);
void file_not_needed(string path);
void copy_database(unsigned short number,bool from_storage);
uint64_t mul_inv(uint64_t a, uint64_t b);
string mod(string s, uint64_t b); //bring to the mod range
string ReplaceAll(string str, const string& from, const string& to);
string ReplaceAllVariables(string str);

#endif // COMMON_H_INCLUDED
