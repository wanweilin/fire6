/* point.h by Alexander Smirnov
 * This file is a part of the FIRE package
 * It contains the basic point class corresponding to a Feynman integral
 */


#ifndef _points_h_
#define _points_h_

#include "common.h"

#define virt_t uint32_t

#include <semaphore.h>
#include <iomanip>

class point_fast;

class point {
public:
    // preferred points - masters and those in rules
    static vector<set<vector<t_index> > > preferred;
    static vector<set<point_fast> > preferred_fast;
    static bool print_g;
    static unsigned char masked_level;

    point();

    point(const point &);

    point(const point_fast &, unsigned short, virt_t virt = 0, SECTOR ssector = -1);

    point(const point &, unsigned short, const point_fast &, SECTOR ssector, bool not_preferred);

    point &operator=(const point &);

    point(const vector<t_index> &, virt_t virt = 0, SECTOR ssector = -1);

    point(char *buf);  // constructor using a buffer produced in save_string

/* h1
 * 15 top bits for the sector number
 * 1 bit for the "shift" value at the moment of point initializations
 * hence some points are lower (virt among them)
 * virtual points are not real integrals, but some masking expressions of tails in lower sectors
 */


/* ww
 * for normal points it stores the point degrees already multiplied by the ordering matrix;
 * the terminator is 127
 * for virtual points it starts with -126, then has 4 bits for the virtual number, then has 127 as a separator
 */

    unsigned char ww[MAX_IND];   //22
    unsigned short h1;           //2
    // only 24 bytes now!!!

    // output number for tables
    string number() const;

    // retrieve the sector number from h1
    unsigned short s_number() const { return (h1 >> 1); }

    // whether the point is virtual
    bool virt() const { return (ww[MAX_IND - 1] == 0); }

    // the level of the point
    int level() const;

    // buf should be already allocated with 48 bytes
    // it's a string with no special symbols that can be piped
    void safe_string(char *buf) const;

    // get the real point indices
    vector<t_index> get_vector() const;

    bool is_zero() const;

    friend bool operator==(const point &, const point &);

    friend bool operator!=(const point &, const point &);

    friend bool operator<=(const point &, const point &);

    friend bool operator<(const point &, const point &);

    friend ostream &operator<<(ostream &, const point &);

    // Lee internal symmetries
    static map<pair<unsigned short, unsigned short>,
            vector< // because there can be multiple
                    pair<vector<t_index>,
                            vector<
                                    pair<
                                            vector<
                                                    pair<COEFF, point_fast>
                                            >,
                                            t_index>
                            >
                    >
            >
    > ibases;

    // Lee symmetries
    static map<pair<unsigned short, unsigned short>,
            pair<vector<t_index>,
                    vector<
                            pair<
                                    vector<
                                            pair<COEFF, point_fast>
                                    >,
                                    t_index>
                    >
            >
    > dbases;

    // may be later
    // vector<pair<vector<vector<COEFF> >,vector<point_fast > > > ibps_fast;
    // each ibp is a pair, where the first and second are vectors of same size
    // each i-i term corresponds to a term in ibp
    // first part is a vector of coefficients, where the 0 term is free, and others are coefficient at a[j]. The second part is a point shift
};

class point_fast {
public:
    ~point_fast();

    point_fast();

    point_fast(const point_fast &);

    point_fast(const point &);

    point_fast(const vector<t_index> &);

    point_fast &operator=(const point_fast &);

    //point_fast(char* buf);
    friend bool operator==(const point_fast &, const point_fast &);

    friend bool operator!=(const point_fast &, const point_fast &);

    friend bool operator<=(const point_fast &, const point_fast &);

    friend bool operator<(const point_fast &, const point_fast &);

    friend point_fast operator+(const point_fast &, const point_fast &);

    point_fast degree(size_t max) const;

    SECTOR sector_fast(size_t max) const;

    t_index buf[MAX_IND];
};

bool over_fast(const point_fast &, const point_fast &);


struct MONOM {
    point p;
    COEFF c;
};

set<point_fast>
level_points_fast(unsigned short dimension, point_fast s, const unsigned int pos, const unsigned int neg);

#endif
