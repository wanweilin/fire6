/* common.h by Alexander Smirnov
 * This file is a part of the FIRE package
 * It contains multiple definitions of static variables
 * (class common)
 */


#ifndef COMMON_H_INCLUDED
#define COMMON_H_INCLUDED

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
#include <kclangc.h>
#include <kcpolydb.h>
#include <kcdb.h>
#include <kchashdb.h>
#include <cstdint>
#include <lz4.h>
#include <lz4hc.h>
#include <kcutil.h>
#include <pwd.h>
#include <fcntl.h>

#define t_index char
#define MAX_IND 22
#define MAX_THREADS 64
#define MAX_SECTORS 128*256
#define MAX_SOCKET_THREADS 64
typedef __int128 int128_t;
typedef unsigned __int128 uint128_t;

// 5-loop propagator = 20
// 6-loop bubble = 21
// max_level is set to 15 - this is the maximum for the 6-loop bubble
// but if needed, we might start storing not the level, but the difference with

#define SECTOR uint32_t
// we need a bit for each sector coordinate.

struct COEFF {
#ifdef PRIME
    unsigned long long n;
#else
    std::string s;
#endif
};



using namespace std;

enum t_compressor {
    C_NONE = 0,
    C_SNAPPY = 1,
    C_ZLIB = 2,
    C_LZ4FAST = 3,
    C_LZ4 = 4,
    C_LZ4HC = 5,
};


// sectors that use the given sector in tables
static set<unsigned short> needed_for[MAX_SECTORS + 1];

#ifdef WITH_SNAPPY

#include <snappy.h>

// snappy compressor extension for the kyotocabinet
class SnappyCompressor : public kyotocabinet::Compressor {
private:
    char *compress(const void *buf, size_t size, size_t *sp) {
        _assert_(buf && size <= MEMMAXSIZ && sp);
        *sp = snappy::MaxCompressedLength(size);
        char *out = new char[*sp + 1];
        snappy::RawCompress((const char *) buf, size, out, sp);
        out[*sp] = '\0';
        return out;
    }

    char *decompress(const void *buf, size_t size, size_t *sp) {
        _assert_(buf && size <= MEMMAXSIZ && sp);
        if (!snappy::GetUncompressedLength((const char *) buf, size, sp)) {
            return nullptr;
        }
        char *out = new char[*sp + 1];
        if (!snappy::RawUncompress((const char *) buf, size, out)) {
            delete[] out;
            return nullptr;
        }
        out[*sp] = '\0';
        return out;
    }
};
#endif

class LZ4FastCompressor : public kyotocabinet::Compressor {
private:
    char *compress(const void *buf, size_t size, size_t *sp) override {
        _assert_(buf && size <= MEMMAXSIZ && sp);
        *sp = LZ4_COMPRESSBOUND(size);
        char *out = new char[*sp + 2];
        int written_bytes = LZ4_compress_fast(((const char *) buf), out + 1, size, *sp, 5);
        if (written_bytes == 0) {
            delete[] out;
            fprintf(stderr, "Can't compress\n");
            return nullptr;
        }
        *sp = static_cast<size_t>(written_bytes);
        auto ratio = static_cast<unsigned char>(((unsigned int) size) / ((unsigned int) *sp));
        ++ratio;
        ++(*sp);
        ((unsigned char *) out)[0] = ratio;
        out[*sp + 1] = '\0';
        return out;
    }

    char *decompress(const void *buf, size_t size, size_t *sp) override {
        _assert_(buf && size <= MEMMAXSIZ && sp);
        auto lim = static_cast<unsigned int>(size * (((unsigned char *) buf)[0]));
        char *out = new char[lim];
        int decompressed_bytes = LZ4_decompress_safe(((char *) buf) + 1, out, size - 1, lim);
        if (decompressed_bytes < 0) {
            delete[] out;
            fprintf(stderr, "Can't decompress\n");
            return nullptr;
        }
        *sp = static_cast<size_t>(decompressed_bytes);
        out[*sp] = '\0';
        return out;
    }
};

class LZ4Compressor : public kyotocabinet::Compressor {
private:
    char *compress(const void *buf, size_t size, size_t *sp) override {
        _assert_(buf && size <= MEMMAXSIZ && sp);
        *sp = LZ4_COMPRESSBOUND(size);
        char *out = new char[*sp + 2];
        int written_bytes = LZ4_compress_default(((const char *) buf), out + 1, size, *sp);
        if (written_bytes == 0) {
            delete[] out;
            fprintf(stderr, "Can't compress\n");
            return nullptr;
        }
        *sp = static_cast<size_t>(written_bytes);
        auto ratio = static_cast<unsigned char>(((unsigned int) size) / ((unsigned int) *sp));
        ++ratio;
        ++(*sp);
        ((unsigned char *) out)[0] = ratio;
        out[*sp + 1] = '\0';
        return out;
    }

    char *decompress(const void *buf, size_t size, size_t *sp) override {
        _assert_(buf && size <= MEMMAXSIZ && sp);
        auto lim = static_cast<unsigned int>(size * (((unsigned char *) buf)[0]));
        char *out = new char[lim];
        int decompressed_bytes = LZ4_decompress_safe(((char *) buf) + 1, out, size - 1, lim);
        if (decompressed_bytes < 0) {
            delete[] out;
            fprintf(stderr, "Can't decompress\n");
            return nullptr;
        }
        *sp = static_cast<size_t>(decompressed_bytes);
        out[*sp] = '\0';
        return out;
    }
};

class LZ4HCCompressor : public kyotocabinet::Compressor {
private:
    char *compress(const void *buf, size_t size, size_t *sp) override {
        _assert_(buf && size <= MEMMAXSIZ && sp);
        *sp = LZ4_COMPRESSBOUND(size);
        char *out = new char[*sp + 2];
        int written_bytes = LZ4_compress_HC(((const char *) buf), out + 1, size, *sp, 9);
        if (written_bytes == 0) {
            delete[] out;
            fprintf(stderr, "Can't compress\n");
            return nullptr;
        }
        *sp = static_cast<size_t>(written_bytes);
        auto ratio = static_cast<unsigned char>(((unsigned int) size) / ((unsigned int) *sp));
        ++ratio;
        ++(*sp);
        ((unsigned char *) out)[0] = ratio;
        out[*sp + 1] = '\0';
        return out;
    }

    char *decompress(const void *buf, size_t size, size_t *sp) override {
        _assert_(buf && size <= MEMMAXSIZ && sp);
        auto lim = static_cast<unsigned int>(size * (((unsigned char *) buf)[0]));
        char *out = new char[lim];
        int decompressed_bytes = LZ4_decompress_safe(((char *) buf) + 1, out, size - 1, lim);
        if (decompressed_bytes < 0) {
            delete[] out;
            fprintf(stderr, "Can't decompress\n");
            return nullptr;
        }
        *sp = static_cast<size_t>(decompressed_bytes);
        out[*sp] = '\0';
        return out;
    }
};

// declarations of functions
int positive_index(vector<t_index>);

vector<t_index> sector(const vector<t_index> &);

vector<t_index> corner(const vector<t_index> &);

vector<t_index> degree(const vector<t_index> &);

vector<unsigned int> level(const vector<t_index> &);

void print_vector(const vector<t_index> &v);
void print_sector_fast(const SECTOR &sf);

void Orbit(const vector<t_index> &v, vector<vector<t_index> > &orbit, vector<vector<vector<t_index> > > &);

void make_ordering(t_index *, const vector<t_index> &);

vector<vector<t_index> > all_sectors(unsigned int d, int positive, int positive_start);

vector<vector<t_index> > &ordering(vector<t_index> &);

string int2string(int);

// fast versions
SECTOR sector_fast(const vector<t_index> &);

// common class - only static members
class common {
public:
    static unsigned int pos_pref;
    static unsigned short *sector_numbers_fast;
    static t_index **orderings_fast; // now it will be an array of pointers to matrices, NULL initially
    static unsigned short dimension;

    static bool ftool;


    static string tables_prefix;
    static vector<unsigned short> var_values_from_arv;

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

    // database wrapper things
    static pthread_mutex_t wrapper_mutex;
    static pthread_mutex_t wrapper_submitter_mutex;
    static pthread_t wrapper_thread;
    static pthread_cond_t wrapper_cond;
    static int database_request;
    static bool wrap_databases;
    static bool wrapper_result;

    //whether to save only masters
    static bool only_masters;

    //whether not to lock the database
    static bool nolock;

    static bool silent;

    static char username[128];

    //database handlers
    static KCDB *points[MAX_SECTORS + 1];

    // database bucket settings and sizes
    static int buckets[MAX_SECTORS + 1];
    static int64_t buckets_full[MAX_SECTORS + 1];

    // whether it is a RAM database
    static bool memory_db;

    // pipes for expression communication
    static FILE *child_stream_from_child;
    static FILE *child_stream_to_child;
    static bool receive_from_child;
    static bool send_to_parent;

    static unsigned short port;

    // keep all entries
    static bool keep_all;

    // it's the FLAME binary called with 0
    static bool remote_worker;

    // if run from mpi executable
    static bool mpi_series;

    // folder with input and output
    static string FIRE_folder;

    static string config_file;

    // database tuning
    static int msiz;

    // variables for statistics
    static uint64_t c_time;
    static uint64_t thread_time;
    static unsigned long eqs_total;
    static unsigned long eqs_max;

    // database path
    static string path;

    // for copies of databases
    static string cpath;

    static bool cpath_on_substitutions;

    // use all ibps
    static bool all_ibps;

    static bool ksub;

    // integration by part relations (without substituting indices)
    static map<unsigned short, vector<pair<string, vector<vector<t_index> > > > > ibps;

    // orderings in sectors and their inverse
    static map<pair<unsigned short, unsigned short>, vector<vector<t_index> > > iorderings;

    // maps sectors (as vectors) to numbers) and backwards
    static vector<vector<t_index> > ssectors;

    // global symmetries
    static map<unsigned short, vector<vector<vector<t_index> > > > symmetries;

    //lower than others in their level
    static set<SECTOR> lsectors;

    // Lee bases
    static map<pair<unsigned short, unsigned short>,
            vector<
                    pair<
                            vector<
                                    pair<
                                            vector<t_index>,
                                            pair<short, bool>
                                    >
                            >,
                            vector<
                                    pair<
                                            string,
                                            vector<
                                                    pair< vector<t_index>, short>
                                            >
                                    >
                            >
                    >
            >
    > lbases;

    // the diagram number in use
    static unsigned short global_pn;

    // the number of threads
    static unsigned int threads_number;

    // level workers inside a sector (threads_number)
    static unsigned int lthreads_number;

    // substitution threads; should be decreased in case of
    // terminate called after throwing an instance of 'std::runtime_error'
    // what():  pthread_key_create
    static unsigned int sthreads_number;

    // the number of fermat processes
    static unsigned int f_number;

    // the number of fermat separate queues
    // 1 by default which means all sectors use same fermat queue
    static unsigned int f_queues;

    static int print_step;
    static uint64_t prime;
    static unsigned short prime_number;


    static map<string, string> variable_replacements;
    static bool small;
    static bool hint;
    static string hint_path;

    static pthread_t socket_listen;
};


// some more function declarations
bool database_exists(int number);

void clear_database(int number);

void open_database(KCDB **db, int msiz, int number, bool reorganize = false);

void reopen_database(KCDB **db, int msiz, int number);

void close_database(KCDB **db, int number);

bool in_lsectors(unsigned short test_sector);

void read_from_stream(char **buf, int *buf_size, FILE *stream_from_child);

void file_not_needed(string path);

void copy_database(unsigned short number, bool from_storage);

bool database_to_file_or_back(int number, bool back);

int128_t mul_inv(int128_t a, int128_t b);

unsigned long long mod(string &s, bool positive_number_in_range = false); //bring to the mod range by common::prime
// the second option if set to true means that we are reading a POSITIVE number.
// hence if it is read negative, it means, we should add 2^32 to it.
// if it is false, then the number is small, negative is negative, so we are adding common::prime

string ReplaceAll(string str, const string &from, const string &to);

string ReplaceAllVariables(string str);

void getUserName(char *buf);


#endif // COMMON_H_INCLUDED
