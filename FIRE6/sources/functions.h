/** @file functions.h
 * @author Alexander Smirnov
 *
 * This file is a part of the FIRE package
*/


#ifndef FUNCTIONS_H_INCLUDED
#define FUNCTIONS_H_INCLUDED

#include "equation.h"
#include "FSBAllocator.hh"

// for function implementations see functions.cpp
/**
 * Fork and run the FLAME child on sector.
 */
void run_child(int *pipe_from_child, int *pipe_to_child, int test_sector, int thread_ready);

/**
 * Master thread watching the child and using fermat for it.
 */
void watch_child(int *pipe_from_child, int *pipe_to_child, int test_sector, int thread_ready, pid_t pid);

/**
 * Formatting size for output.
 */
string GBsize(int64_t size);

/**
 * Get real database size on disk.
 */
int64_t realsize(KCDB *db);

/**
 * UNIX way to read memory usage.
 */
void process_mem_usage(bool silent = false);

/**
 * Print used memory.
 * @param mem memory ammount measured in bytes
 * @param power_level make output in: 0=bytes, 1=kilo, 2=mega, 3=giga
 * @param silent 1 - force silent, -1 - force non-silent, 0 - executable default (common::silent)
 */
void print_memory(__uint64_t mem, int power_level, int silent = 0);

/**
 * @return abbreviation of used unit of memory measurement
 */
string mem_symbol(int power_level);

/**
 * Substitute lower table values into a given table expression.
 */
void apply_table(const vector<pair<point, COEFF> > &terms, bool forward_mode, bool fixed_last,
                 unsigned short fixed_database_sector, unsigned short sector_level, unsigned int thread_number);

/**
 * The whole list of integrals "recursively" obtained by table forward pass from a given integral.
 */
set<point, indirect_more>::reverse_iterator
expressed_by(set<point, indirect_more> &, const set<point> &no, unsigned short sector_number, bool *has_high);

/**
 * Obtain the list of integrals a given integral is expressed by,
 * then substitute everything possible starting from smallest integrals.
 * Works in a sector. With forward mode masks lower points with split.
 */
bool express_and_pass_back(map<point, vector<pair<point, COEFF> >, indirect_more, ALLOCATOR1 > &to_test,
                           unsigned short sector, unsigned int thread_number);

/**
 * Backward reduction stage, either for a single integral, or after the whole reduction.
 */
void pass_back(const set<point, indirect_more> &, set<point, indirect_more>::const_reverse_iterator ritr,
          unsigned short fixed_database_sector);

#if defined(PRIME) || defined(DOXYGEN_DOCUMENTATION)
/**
 * @brief Create tail masking and virtual integrals.
 *
 * The table expression for an integral is split into two parts -
 * the terms corresponding to the same sector and lower terms, the tail;
 * a new virtual integral is introduced and its table is set to be equal to the tail.
 * The tail in the original expression is replaced by this new integral.
 * Used in PRIME version of FIRE.
 * @return iterator indicating the first element of the list to be left
 */
list<pair<point, COEFF>, ALLOCATOR2 >::iterator
split(list<pair<point, COEFF>, ALLOCATOR2 > &, unsigned short sector_number);
#endif
#if !defined(PRIME) || defined(DOXYGEN_DOCUMENTATION)
/**
 * @brief Create tail masking and virtual integrals.
 *
 * The table expression for an integral is split into two parts -
 * the terms corresponding to the same sector and lower terms, the tail;
 * a new virtual integral is introduced and its table is set to be equal to the tail.
 * The tail in the original expression is replaced by this new integral.
 * Used in non-PRIME version of FIRE.
 */
void split(vector<pair<point, COEFF> > &, unsigned short sector_number);
#endif

/**
 * Find highest term in applied IBP (index substitution) relative to current sector.
 */
vector<t_index> apply_find_highest(const vector<vector<t_index> > &m, SECTOR sector);

#if defined(PRIME) || defined(DOXYGEN_DOCUMENTATION)
/**
 * Wrapper for templated add_to(), for case when the added terms are in vector. Only in PRIME version of FIRE.
 */
void add_to(list<pair<point, COEFF>, ALLOCATOR2 > &terms1, const vector<pair<point, COEFF> > &terms2, const COEFF &coeff, bool skip_last);

/**
 * Wrapper for templated add_to(), for case when the added terms are in list. Only in PRIME version of FIRE.
 */
void add_to(list<pair<point, COEFF>, ALLOCATOR2 > &terms1, const list<pair<point, COEFF>, ALLOCATOR2 > &terms2, const COEFF &coeff, bool skip_last);

/**
 * Add terms starting at termsB and ending at termsE to terms1.
 * It is assumed, that termsB and termsE are beginning and end of the same STL container.
 * Only in PRIME version of FIRE.
 */
template<class I>
void add_to(list<pair<point, COEFF>, ALLOCATOR2 > &terms1, I termsB, I termsE, const COEFF &coeff, bool skip_last);
#endif
#if !defined(PRIME) || defined(DOXYGEN_DOCUMENTATION)
/**
 * Sum terms1 and terms2 and write result to rterms.
 * Used in non-PRIME version of FIRE.
 */
void add(const vector<pair<point, COEFF> > &terms1, const vector<pair<point, COEFF> > &terms2,
         vector<pair<point, COEFF> > &rterms, const COEFF &coeff, bool skip_last);
#endif

/**
 * Apply an IBP (index substitution).
 */
void apply(const vector<vector<COEFF> > &cc, const vector<point_fast> &m, point_fast v, const SECTOR ssector_fast,
           const unsigned int n, equation **eq, unsigned int thread_number);

/**
 * Fast way to find lowest in sector under the assumption that it is the lowest sector in orbit.
 * @param p point in question
 * @param n length of p (the number of indices)
 * @param s a sector corresponding to p
 * @param sym symmetries
 * @return lowest point in sector
 */
point_fast lowest_in_sector_orbit_fast(const point_fast &p, unsigned int n, SECTOR s,
                                       const vector<vector<vector<t_index> > > &sym);


/**
 * This function is used for the forward reduction, that can be different
 * In case LiteRed rules (covering all the sector) or LiteRed external symmetries are found, they are used
 * Otherwise it used the Laporta algorithm for reduction.
 */
void forward_stage(unsigned short thread_number, unsigned short ssector_number);

/**
 * This function is used for the backward substitution.
 * It is pretty strainforward, simply substituting integrals in theis accending order.
 * However with multple variables this can be pretty memory-consuming.
 */
void perform_substitution(unsigned short thread_number, unsigned short ssector_number);

/**
 * Main evaluation routine used in the main FIRE process.
 * First goes downward, running the FLAME processes that use forward_stage.
 * Then goes upwards, and called FLAME processes use perform_substitution.
 */
void Evaluate();

/**
 * Main payload of FLAME binary, implements connection to master process and setting up all
 * communication threads and worker threads.
 */
void work_with_master();

/**
 * Sort IBPs using all relevant information.
 */
unsigned int sort_ibps(const point &, const set<vector<unsigned int> > &current_levels,
                       vector<pair<point, pair<point_fast, unsigned short> > > &ibps,
                       const vector<point_fast> &IBPdegree,
                       const vector<point_fast> &IBPdegreeFull);


/**
 * Print “new master integral message”, add the integral to preferred,
 * create a rule mapping it to sector 1.
 * As a result the master integral will be masked during the forward stage.
 */
void make_master(const point &);

/**
 * Parameters for calling level threads inside a sector.
 */
struct reduce_in_level_params {
    point Corner; /**< the corner point of the sector */
    vector<point_fast> IBPdegree; /**< vector of highest term shifts for IBPs, but without negative shifts corresponding to the current sector */
    vector<point_fast> IBPdegreeFull; /**< vector of highest term shifts for IBPs */
    vector<vector<vector<COEFF> > > sscc; /**< split IBP coefficients */
    vector<vector<point_fast> > mm; /**< IBP monoms */
    unsigned int thread_number; /**< thread number to separate fermat requests */
};

/**
 * Thread routine, works in a particular level (here in means the number of dots and the number of numerators)
 * Performs actual Laporta reduction with ibps generated in this level.
 * Mostyl independent from other level workers, but they share the database and the virtual number.
 */
void *reduce_in_level(void *par);

/**
 * Run through points of corresponding levels and call make_master for those that do not have tables.
 * This is called when there is no more chance to obtan a table for those.
 */
void mark_master_integrals(const point &, const unsigned int, const unsigned int);

/**
 * Get complexity levels less than the current one.
 */
vector<vector<unsigned int> > under_levels(const unsigned int, const unsigned int);

/**
 * Add the point to the list of points needed in lower sectors.
 * They will be passed to lower databases and used there as a list of points for reduction.
 */
void add_needed(map<unsigned short, set<point> > &needed_lower, const point &p);

/**
 * Remove unneeded integrals after the sector is over.
 */
void clear_sector(unsigned short sn, set<point, indirect_more> *ivpl);

/**
 * Functor for comparing monoms (pair of point and coeff) by point.
 */
bool sort_pair_point_coeff_by_point(const pair<point, COEFF> &lhs, const pair<point, COEFF> &rhs);

/**
 * Join monoms that have same point and update coefficient by it.
 * Return vector of grouped monoms, meaning there are no two elements in it with the same point.
 * Works on sorted vector of monoms.
 */
vector<pair<point, COEFF> > group_equal_in_sorted(const vector<pair<point, COEFF> > &mon);

/**
 * Calculate difference between two time stamps.
 */
int timeval_subtract(timeval *result, timeval *x, timeval *y);

#endif // FUNCTIONS_H_INCLUDED
