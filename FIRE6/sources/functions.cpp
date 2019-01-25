/* functions.cpp by Alexander Smirnov
* This file is a part of the FIRE package
*/

#include "functions.h"
#include "common.h"
#include "parser.h"
#include <algorithm>
#include <sys/stat.h>
#include <sys/wait.h>
#include <sys/socket.h>
#include <netinet/in.h>
#include <netdb.h>
#include <arpa/inet.h>

uint64_t total_size = 0;
// counting database size

reduce_in_level_params level_params[MAX_THREADS];

// mutex things, laporta worker threads and their options
pthread_mutex_t worker_mutex = PTHREAD_MUTEX_INITIALIZER;
sem_t *worker_sem; // when there is some job to do
sem_t *worker_done_sem; // job is done
pthread_t worker[MAX_THREADS];
bool worker_stop = false; // time to stop for all workers
bool child_stop = false; // time to stop for child jobs
list<int> worker_tasks; // protected by the worker_mutex


pthread_mutex_t level_mutex = PTHREAD_MUTEX_INITIALIZER;
pthread_t level_worker[MAX_THREADS];
list<vector<unsigned short> > level_tasks;
bool level_stop = false;
sem_t *level_sem; // when there is some level to work with
sem_t *level_done_sem; // level is done


__uint64_t max_vsize = 0;
__uint64_t max_rss = 0;


__uint64_t max_vsi_main = 0;
__uint64_t max_rss_main = 0;
__uint64_t max_vsi_est = 0;
__uint64_t max_rss_est = 0;


// counts substitution points
int64_t total_substituted = 0;

uint64_t virts_number = 1;
uint64_t eqs_number_global = 0;
uint64_t used_number_global = 0;

uint64_t eqs_number_global_total = 0;
uint64_t used_number_global_total = 0;

// formatting size for output
string GBsize(int64_t size) {
    stringstream ss(stringstream::out);
    ss << (((double) size) / (1024 * 1024 * 1024)) << " GB";
    return ss.str();
}


// get real database size on disk
int64_t realsize(KCDB *db) {
    auto *pdb = (kyotocabinet::PolyDB *) db;
    kyotocabinet::BasicDB *bdb = pdb->reveal_inner_db();
    std::map<std::string, std::string> status;
    if (bdb->status(&status)) {
        int64_t realsize = kyotocabinet::atoi(status["realsize"].c_str());
        return realsize;
    } else {
        cout << "Can't get real size" << endl;
        throw 1;
    }
}


inline char digit2char(const int i) {
    if (0 <= i && i <= 9) {
        return static_cast<char>('0' + i);
    }
    throw 2;
}


inline unsigned int char2digit(const char i) {
    if ('0' <= i && i <= '9') {
        return static_cast<unsigned int>(i - '0');
    }
    throw 2;
}


// substitute indices into a coefficient string (no fermat call, just string operations!) (lee sbases)
void subs2(string &str, const vector<t_index> &v) {
    size_t length = str.size();
    for (unsigned int i = 0; i != length; ++i) {
        if ((i + 2) >= length) { continue; }
        if (!((str[i] == 'a') && (str[i + 1] == 'a'))) { continue; }
        unsigned int ind = 0;
        if ((str[i] == 'a') &&
            (str[i + 1] == 'a') &&
            (str[i + 2] == 'a') &&
            (str[i + 3] == '(') &&
            (str[i + 5] == ')')) {
            ind = char2digit(str[i + 4]);
        } else if ((str[i] == 'a') &&
                   (str[i + 1] == 'a') &&
                   (str[i + 2] == 'a') &&
                   (str[i + 3] == '(') &&
                   (str[i + 6] == ')')) {
            ind = (10 * char2digit(str[i + 4])) + char2digit(str[i + 5]);
            str[i] = ' ';
            i++;
        }
        if (ind == 0) {
            cout << "subs2 error" << endl;
            cout << str << endl;
            cout << i << endl;
            throw 1;
        }
        ind--;
        str[i] = '(';
        if (v[ind] >= 100) {
            str[i + 1] = ' ';
            str[i + 2] = digit2char(v[ind] / 100);
            str[i + 3] = digit2char((v[ind] % 100) / 10);
            str[i + 4] = digit2char(v[ind] % 10);
        } else if (v[ind] >= 10) {
            str[i + 1] = ' ';
            str[i + 2] = ' ';
            str[i + 3] = digit2char(v[ind] / 10);
            str[i + 4] = digit2char(v[ind] % 10);
        } else if (v[ind] >= 0) {
            str[i + 1] = ' ';
            str[i + 2] = ' ';
            str[i + 3] = ' ';
            str[i + 4] = digit2char(v[ind]);
        } else if (v[ind] <= -100) {
            str[i + 1] = '-';
            str[i + 2] = digit2char(-v[ind] / 100);
            str[i + 3] = digit2char((-v[ind] % 100) / 10);
            str[i + 4] = digit2char(-v[ind] % 10);
        } else if (v[ind] <= -10) {
            str[i + 1] = ' ';
            str[i + 2] = '-';
            str[i + 3] = digit2char(-v[ind] / 10);
            str[i + 4] = digit2char(-v[ind] % 10);
        } else {
            str[i + 1] = ' ';
            str[i + 2] = ' ';
            str[i + 3] = '-';
            str[i + 4] = digit2char(-v[ind]);
        }
        i += 5;
    }
}


// sort pairs of points and coefficients using only points
bool MONOM_smaller(const MONOM *lhs, const MONOM *rhs) {
    return (lhs->p) < (rhs->p);
}


// applies an IBP (index substitution)
void apply(const vector<vector<COEFF> > &cc, const vector<point_fast> &m, point_fast v, const SECTOR ssector_fast,
           unsigned int n, equation **eq, unsigned int thread_number) {
    *eq = new equation(m.size());
    unsigned int length = 0;
    auto citr = cc.begin();
    for (auto read = m.begin(); read != m.end(); ++read, ++citr) {
        point_fast new_v = (*read) + v;
        SECTOR s1 = new_v.sector_fast(n);

        if ((s1 != ssector_fast) && (~(ssector_fast | (~s1)))) { continue; }
        //bitwise not to s1, or ssector_fast is full of 1 if sector_fast is over s1. now again bitwise not, and it should become 0 only if sector_fast is over s1
        point new_p = point_reference_fast(new_v, n);

        if (new_p.is_zero()) { continue; }
#ifdef PRIME
        int128_t res = (*citr)[0].n;
        t_index *pos = v.buf;
        for (unsigned short i = 0; i != n; ++i, ++pos) {
            res += ((int128_t) (*pos) * (*citr)[i + 1].n);
        }
        res %= common::prime;
        if (res < 0) res += common::prime;
        if (res) {
            COEFF c;
            c.n = res;
            (*eq)->terms[length]->p = new_p;
            (*eq)->terms[length]->c = c;
            ++length;
        }
#else
        string cfast = (*citr)[0].s; // the free coefficient;
        if (cfast.empty()) cfast = "0";
        t_index *pos = v.buf;
        char buf[16];
        for (unsigned short i = 0; i != n; ++i, ++pos) {
            if (!(*citr)[i + 1].s.empty()) {
                cfast += "+(";
                cfast += (*citr)[i + 1].s;
                cfast += ")*";
                sprintf(buf, "%d", (int) (*pos));
                cfast += "(";
                cfast += buf;
                cfast += ") ";
            }
        }
        if (cfast != "0") {
            COEFF c;
            c.s = cfast;
            (*eq)->terms[length]->p = new_p;
            (*eq)->terms[length]->c = c;
            ++length;
        }
#endif
    }

    (*eq)->length = length;
    sort((*eq)->terms, (*eq)->terms + length, MONOM_smaller);

    unsigned int k = 0; // k is where we write to; i is where we read from;
    for (unsigned int i = 0; i != (*eq)->length; ++i, ++k) {
        if (k != i) {
            (*eq)->terms[k] = (*eq)->terms[i]; // just changing the pointer to another portion of data
        }

        while (((i + 1) != (*eq)->length) && ((*eq)->terms[i + 1]->p == (*eq)->terms[k]->p)) {
            // the next term is equal
#ifdef PRIME
            uint128_t nB = (*eq)->terms[k]->c.n;
            nB += (*eq)->terms[i + 1]->c.n;
            nB %= common::prime;
            (*eq)->terms[k]->c.n = nB;
            if ((*eq)->terms[k]->c.n == 0) {
                --k;
                break; // out of the internal cycle. we will anyway increase i and k
            }
#else
            (*eq)->terms[k]->c.s += "+(" + (*eq)->terms[i + 1]->c.s + ")";
            if ((*eq)->terms[k]->c.s == "0") {
                --k;
                break; // out of the internal cycle. we will anyway increase i and k
            }
#endif
            ++i;
        }
    }
    (*eq)->length -= ((*eq)->length - k);

#ifndef PRIME
    normalize_eq(*eq, thread_number);
    sort((*eq)->terms, (*eq)->terms + length, MONOM_smaller);
#endif

    if (((*eq)->length) == 0) {
        delete *eq;
        *eq = nullptr;
    }
}

// sort to vectors of indices
// Sort 9 always compares in the same sector
// so let's pass this sector
bool vector_smaller_in_sector(const vector<t_index> &lhs, const vector<t_index> &rhs, SECTOR s) {
    if (lhs == rhs){
        return false;
    }
    t_index *ordering_now = common::orderings_fast[s];
    size_t n = lhs.size();
    vector<t_index> d1;
    vector<t_index> d2;
    SECTOR bit = 1u << (n - 1);
    for (unsigned int i = 0; i != n; ++i, bit >>= 1) {
        if (s & bit) {
            d1.push_back(lhs[i]);
            d2.push_back(rhs[i]);
        } else {
            d1.push_back(-lhs[i]);
            d2.push_back(-rhs[i]);
        }
    }

    for (unsigned int i = 0; i != n; ++i) {
        int pr = 0;
        for (unsigned int j = 0; j != n; ++j) {
            if (ordering_now[i * common::dimension + j] == 1) pr += (d1[j] - d2[j]);
        }
        if (pr < 0) return true;
        if (pr > 0) return false;
    }
    return false;
}


// find highest term in applied IBP (index substitution) relative to current sector
vector<t_index> apply_find_highest(const vector<vector<t_index> > &m, SECTOR sector) {
    bool first = true;
    vector<t_index> highest;
    for (const auto &p : m) {
        if (first) {
            highest = p;
            first = false;
        } else if (vector_smaller_in_sector(highest, p, sector)) {
            highest = p;
        }
    }
    return highest;
}


map<point_fast, COEFF> calculate_product(const list<vector<pair<COEFF, point_fast> > > &product, unsigned int n) {
    // let's calculate the product
    map<point_fast, COEFF> local_coeffs;
    for (const auto &v1 : product) {
        map<point_fast, COEFF> new_local_coeffs;
        if (local_coeffs.empty()) {
            for (const auto &i1 : v1) {
                new_local_coeffs.emplace(i1.second, i1.first);
            }
        } else {
            for (const auto &i1 : v1) {
                for (const auto &local_coeff : local_coeffs) {
                    point_fast new_v;
                    for (unsigned short u = 0; u != n; u++) {
                        new_v.buf[u] = i1.second.buf[u] + local_coeff.first.buf[u];
                    }
                    const auto i3 = new_local_coeffs.find(new_v);
#ifdef PRIME
                    if (i3 == new_local_coeffs.end()) {
                        COEFF new_c;
                        uint128_t nB = i1.first.n;
                        nB *= (uint128_t) local_coeff.second.n;
                        nB %= common::prime;
                        new_c.n = nB;
                        new_local_coeffs.emplace_hint(i3, new_v, new_c);
                    } else {
                        uint128_t nB = i1.first.n;
                        nB *= (uint128_t) local_coeff.second.n;
                        nB += i3->second.n;
                        nB %= common::prime;
                        i3->second.n = nB;
                    }
#else
                    if (i3 == new_local_coeffs.end()) {
                        COEFF new_c;
                        new_c.s = "((" + i1.first.s + ")*(" + local_coeff.second.s + "))";
                        new_local_coeffs.emplace_hint(i3, new_v, new_c);
                    } else {
                        i3->second.s = i3->second.s + "+" + "(" + "(" + i1.first.s + ")*(" + local_coeff.second.s + ")" + ")";
                    }
#endif
                }
            }
        }
        local_coeffs.clear();
        for (auto &&new_local_coeff : new_local_coeffs) {
#ifdef PRIME
            if (new_local_coeff.second.n) {
                local_coeffs.insert(new_local_coeff);
            }
#else
            string &ss = new_local_coeff.second.s;
            calc_wrapper(ss, 0);
            if (ss != "0") {
                local_coeffs.insert(new_local_coeff);
            }
#endif
        }
    }
    return local_coeffs;
}


// writes Lee symmetries with the given complexity level to the database
int write_symmetries(const point &p_start, const unsigned int pos, const unsigned int neg, int sector_level) {
    int result = 0;
    int n = p_start.get_vector().size();
    auto iitr = point::ibases.find(pair<unsigned short, unsigned short>(common::global_pn, p_start.s_number()));
    if (iitr != point::ibases.end()) {
        point_fast p_fast = point_fast(p_start);
        set<point_fast> s = level_points_fast(n, p_fast, pos, neg);
        if (neg == 1) {
            set<point_fast> s2 = level_points_fast(n, p_fast, pos, 0);
            for (const auto &pp : s2) s.insert(pp);
        }
        if (pos == 1) {
            set<point_fast> s2 = level_points_fast(n, p_fast, 0, neg);
            for (const auto &pp : s2) s.insert(pp);
        }
        if ((neg == 1) && (pos == 1)) {
            set<point_fast> s2 = level_points_fast(n, p_fast, 0, 0);
            for (const auto &pp : s2) s.insert(pp);
        }
        for (const auto &pp : s) {
            // go through points
            // no need for symmetries here more
            // y is pp.buf
            point p = point_reference_fast(pp, n);
            if (!p_is_empty(p)) {
                continue;
            }

            for (const auto &ibasis : iitr->second) {
                // go through symmetries

                list<vector<pair<COEFF, point_fast> > > product;
                point_fast new_pp;
                for (int j = 0; j != n; ++j) {  // here we use the permutation
                    if (ibasis.first[j] == 0) {
                        new_pp.buf[j] = 0;
                    } else {
                        new_pp.buf[j] = pp.buf[ibasis.first[j] - 1];
                    }
                }
                vector<pair<COEFF, point_fast> > new_term;
                COEFF c;
#ifdef PRIME
                c.n = 1;
#else
                c.s = "1";
#endif
                new_term.emplace_back(c, new_pp);
                product.push_back(new_term);  // starting a product, next parts will be in a cycle

                for (const auto &pitr : ibasis.second) {
                    int power = -pp.buf[pitr.second - 1];
                    if (power < 0) {
                        cout << "Wrong internal symmetry rule: " << p << endl;
                        throw 1;
                    }
                    for (int j = 0; j != power; j++) {
                        product.push_back(pitr.first);
                    }
                }
                map<point_fast, COEFF> local_coeffs = calculate_product(product, n); // this is a shared function in external and internal symmetry generation

                // product calculated, now it is time to get the rule
                // let's add -p right here
                auto itr = local_coeffs.find(pp);
                if (itr == local_coeffs.end()) {
                    COEFF coeff;
#ifdef PRIME
                    coeff.n = common::prime - 1;
#else
                    coeff.s = "-1";
#endif
                    local_coeffs.emplace(pp, coeff);
                } else {
#ifdef PRIME
                    if (itr->second.n)
                        itr->second.n = (itr->second.n - 1) % common::prime;
                    else
                        itr->second.n = (common::prime - 1);
#else
                    itr->second.s = itr->second.s + " -1";
#endif
                }

                // now we will convert here to strings, but...
                vector<pair<point, COEFF> > mon;
                mon.reserve(local_coeffs.size());

                for (const auto &local_coeff : local_coeffs) {
#ifdef PRIME
                    if (local_coeff.second.n != 0)
#else
                    if (local_coeff.second.s != "0")
#endif
                    {
                        point new_p = point_reference_fast(local_coeff.first, n);
                        if (new_p.is_zero()) continue;
                        if (new_p.s_number() == 1) { // it can send to sector 1???
                            cout << "Incorrect internal symmetry for " << p << endl;
                            cout << "Sending to " << new_p << endl;
                            throw 1;
                        }

                        if ((new_p.s_number() != p.s_number())) { // internal symmetry should not map to another sector of same level?
                            if (new_p.level() >= p.level()) {
                                cout << "Incorrect internal symmetry for " << p << endl;
                                cout << "Sending to " << new_p << endl;
                                throw 1;
                            }
                        }
                        mon.emplace_back(new_p, local_coeff.second);
                    }
                }

                // product ready, now sorting, joining, evaluating
                sort(mon.begin(), mon.end(), sort_pair_point_coeff_by_point);
                mon = group_equal_in_sorted(mon);
#ifndef PRIME
                normalize(mon, 0);  // symmetries are written in main thread, so no need to pass number
#endif
                if ((mon.empty()) || mon[mon.size() - 1].first != p) {
                    continue;
                    // trivial or sending higher symmetries are simply ignored
                }
                p_set(p, mon, 2 * sector_level);
                ++result;
            }
        }
    }
    return result;
}


// fast way to find lowest in sector under the assumption that it is the lowest sector in orbit
// s should be always passed as sector corresponding to p
// n should be the length of p (the number of indices)
point_fast lowest_in_sector_orbit_fast(const point_fast &p, unsigned int n, SECTOR s,
                                       const vector<vector<vector<t_index> > > &sym) {
    point_fast result = p;
    for (const auto &values : sym) {
        const vector<t_index> &permutation = values[0];
        point_fast p_new;

        for (unsigned int i = 0; i != n; ++i) { p_new.buf[i] = p.buf[permutation[i] - 1]; }

        // we only use the first part of symmetries, but I do not even know whether the other parts used to work properly
        // part 3 can be added only at parser time and means something related to part 2 = conditional symmetries
        // part 1 i odd symmetries, but they did not work properly even in earlier versions

        // now we need to compare the points and choose the lowest
        if ((p_new.sector_fast(n) == s) && point_fast_smaller_in_sector(p_new, result, n, s)) {
            result = p_new;
        }
    }
    return result;
}


// to compare ibps applied in a sector according to Lee rules
struct ibp_comparator {
    SECTOR s;
    bool operator()(pair<string, vector<vector<t_index> > > lhs, pair<string, vector<vector<t_index> > > rhs) {
        const vector<vector<t_index> > &m1 = rhs.second;
        const vector<vector<t_index> > &m2 = lhs.second;
        return vector_smaller_in_sector(apply_find_highest(m1, s), apply_find_highest(m2, s), s);
    }
} ibpcompare;


unsigned int sort_ibps(const point &p, const set<vector<unsigned short> > &current_levels,
                       vector<pair<point, pair<point_fast, unsigned short> > > &ibps,
                       const vector<point_fast> &IBPdegree,
                       const vector<point_fast> &IBPdegreeFull) {
    unsigned short dimension = p.get_vector().size();
    point_fast p_fast(p);
    SECTOR sector = p_fast.sector_fast(dimension);
    set<point_fast> s_fast;
    for (const auto &current_level : current_levels) {
        const unsigned int pos = current_level[0];
        const unsigned int neg = current_level[1];
        set<point_fast> s0 = level_points_fast(dimension, p_fast, pos, neg);
        for (const auto &fp : s0) { s_fast.insert(fp); }
        if (neg == 1) {
            set<point_fast> s2 = level_points_fast(dimension, p_fast, pos, 0);
            for (const auto &fp : s2) s_fast.insert(fp);
        }
        if (pos == 1) {
            set<point_fast> s2 = level_points_fast(dimension, p_fast, 0, neg);
            for (const auto &fp : s2) s_fast.insert(fp);
        }
        if ((neg == 1) && (pos == 1)) {
            set<point_fast> s2 = level_points_fast(dimension, p_fast, 0, 0);
            for (const auto &fp : s2) s_fast.insert(fp);
        }
    }

    auto f = common::symmetries.find(common::global_pn);

    if ((f != common::symmetries.end()) && (f->second.size() > 1)) {  //there are symmetries
        vector<vector<vector<t_index> > > &sym = f->second;
        set<point_fast> s_new_fast;

        // now taking only lowest in orbits
        for (const auto &fp : s_fast) {
            s_new_fast.insert(lowest_in_sector_orbit_fast(fp, dimension, sector, sym));
        }
        s_fast = s_new_fast;
    }

    ibps.reserve(s_fast.size() * IBPdegree.size());
    unsigned int counter = 0;

    for (const auto &fp : s_fast) {
        point_fast deg = fp.degree(dimension);
        for (unsigned int i = 0; i != IBPdegree.size(); ++i) {
            vector<pair<point, COEFF> > terms;
            point_fast highest_fast;
            for (unsigned short j = 0; j != dimension; ++j) {
                highest_fast.buf[j] = fp.buf[j] + IBPdegreeFull[i].buf[j];
            }
            SECTOR bit = 1u << (dimension - 1);
            for (unsigned int j = 0; j < dimension; ++j, bit >>= 1) {
                if (sector & bit) {
                    highest_fast.buf[j] = max(highest_fast.buf[j], (char) 1);
                } else {
                    highest_fast.buf[j] = min(highest_fast.buf[j], (char) 0);
                }
            }
            ibps.emplace_back(point(highest_fast, dimension), make_pair(fp, (unsigned short) i));
            ++counter;
            if (!common::all_ibps) {
                if (over_fast(deg, IBPdegree[i])) break;
            }
        }
    }
    sort(ibps.begin(), ibps.end(), [](const pair<point, pair<point_fast, unsigned short> > &a,
                                      const pair<point, pair<point_fast, unsigned short> > &b) -> bool {
        return a.first < b.first;
    });
    return counter;
};


// complexity levels less than the current one
vector<vector<unsigned short> > under_levels(const unsigned short p0, const unsigned short m0) {
    unsigned int p = p0;
    unsigned int m = m0;
    vector<vector<unsigned short> > result;
    while ((m > 0) || (p > 0)) {
        while (p > 0) {
            vector<unsigned short> now;
            now.push_back(p);
            now.push_back(m);
            if ((p <= p0) && (m <= m0) && (p > 0) && (m > 0)) {
                result.push_back(now);
            }
            p--;
            m++;
        }
        vector<unsigned short> now;
        now.push_back(p);
        now.push_back(m);
        if ((p <= p0) && (m <= m0) && (p > 0) && (m > 0)) {
            result.push_back(now);
        }
        p = m - 1;
        m = 0;
    }
    vector<unsigned short> now;
    now.push_back(p);
    now.push_back(m);
    if ((p <= p0) && (m <= m0) && (p > 0) && (m > 0)) {
        result.push_back(now);
    }
    return result;
}

void make_master(const point &p) {
    if (!common::silent) {
        cout << "New master integral: " << p << endl;
    }

    if (common::one_pass_mode == USING_ONE_PASS_FOLDER) {
        return;
    }

    vector<t_index> v2 = p.get_vector();
    v2.insert(v2.begin(), 1); // sector 1
    point p2 = point_reference(v2);
    COEFF one;
    COEFF minus_one;
#ifdef PRIME
    one.n = 1;
    minus_one.n = common::prime - 1;
#else
    one.s = "1";
    minus_one.s = "-1";
#endif
    vector<pair<point, COEFF> > t;
    t.emplace_back(p2, one);
    t.emplace_back(p, minus_one);
    p_set(p, t, 255, p.s_number());
}


// adds encountered masters in1 a sector to the list
void mark_master_integrals(const point &Corner, const unsigned int pos, const unsigned int neg) {
    unsigned short n = Corner.get_vector().size();
    SECTOR s = point_fast(Corner).sector_fast(n);
    if ((pos > 0) && (neg > 0)) {
        set<point_fast> p_refs_fast = level_points_fast(n, point_fast(Corner), pos - 1, neg - 1);
        // now taking lower orbit values
        auto f = common::symmetries.find(common::global_pn);
        if ((f != common::symmetries.end()) && (f->second.size() > 1)) {  //there are symmetries
            vector<vector<vector<t_index> > > &sym = f->second;
            set<point_fast> p_refs_fast_new;
            // now taking only lowest in orbits
            for (const auto &fp : p_refs_fast) {
                point_fast lowest = lowest_in_sector_orbit_fast(fp, n, s, sym);
                p_refs_fast_new.insert(lowest);
            }
            p_refs_fast = p_refs_fast_new;
        }
        for (const auto &fp : p_refs_fast) {
            point p = point(fp, n, 0, s);
            if (p_is_empty(p)) {
                make_master(p);
            }
        }
    }
}


// compare levels of points (dots and numerators)
struct level_smaller {
    bool operator()(const vector<unsigned short> &lhs, const vector<unsigned short> &rhs) const {
        if (lhs[0] + lhs[1] < rhs[0] + rhs[1]) return true;
        if (lhs[0] + lhs[1] > rhs[0] + rhs[1]) return false;
        return lhs[0] < rhs[0];
    }
};


// difference between two time stamps
int timeval_subtract(timeval *result, timeval *x, timeval *y) {
    /* Perform the carry for the later subtraction by updating y. */
    if (x->tv_usec < y->tv_usec) {
        int nsec = (y->tv_usec - x->tv_usec) / 1000000 + 1;
        y->tv_usec -= 1000000 * nsec;
        y->tv_sec += nsec;
    }
    if (x->tv_usec - y->tv_usec > 1000000) {
        int nsec = (x->tv_usec - y->tv_usec) / 1000000;
        y->tv_usec += 1000000 * nsec;
        y->tv_sec -= nsec;
    }

    /* Compute the time remaining to wait.
    tv_usec is certainly positive. */
    result->tv_sec = x->tv_sec - y->tv_sec;
    result->tv_usec = x->tv_usec - y->tv_usec;

    /* Return 1 if result is negative. */
    return x->tv_sec < y->tv_sec;
}


// adding the point to the list of needed
void add_needed(map<unsigned short, set<point> > &needed_lower, const point &p) {
    unsigned short new_sector = p.s_number();
    auto itr = needed_lower.find(new_sector);
    if (itr == needed_lower.end()) {
        set<point> s;
        s.insert(p);
        needed_lower.emplace(new_sector, s);
    } else {
        itr->second.insert(p);
    }
}

timeval thread_start_time, thread_stop_time;


void finish_sector(const set<point> &needed_lower_temp, unsigned short test_sector) {
    if (!needed_lower_temp.empty()) {
        auto *points = (point *) malloc(sizeof(point) * needed_lower_temp.size());
        int i = 0;
        for (auto sitr = needed_lower_temp.begin(); sitr != needed_lower_temp.end(); ++sitr, ++i) {
            points[i] = *sitr;
        }

        if (!kcdbset(common::points[test_sector], "lower", 5, (const char *) points, needed_lower_temp.size() * sizeof(point))) {
            cerr << "Can't write" << endl;
            throw 1;
        }
        free(points);
    }

    kcdbincrint(common::points[test_sector], "eqs_max", 7, used_number_global_total, INT64_MAX);
    kcdbincrint(common::points[test_sector], "eqs_tot", 7, eqs_number_global_total, INT64_MAX);

    // INT64_MAX means override anyway
    kcdbincrint(common::points[test_sector], "lower_size", 10, needed_lower_temp.size(), INT64_MAX);

    process_mem_usage(true);
    kcdbincrint(common::points[test_sector], "mem_vsi", 7, max_vsize, INT64_MAX);
    kcdbincrint(common::points[test_sector], "mem_rss", 7, max_rss, INT64_MAX);

    close_database(common::points + test_sector, test_sector);
    double c_time_here = (round(common::c_time / 1000)) / 1000;

    gettimeofday(&thread_stop_time, nullptr);
    int64_t thread_time = 1000000 * (thread_stop_time.tv_sec - thread_start_time.tv_sec) +
                          (thread_stop_time.tv_usec - thread_start_time.tv_usec);
    double thread_time_here = (round(thread_time / 1000)) / 1000;

    if (!common::silent) {
        cout << "Fermat/total reduction time in sector " << test_sector << ": " << c_time_here << "/" << thread_time_here << endl;
    }

    if (!common::silent) {
        cout << "Memory usage by sector " << test_sector << " (virtual|resident): ";
    }
    print_memory(max_vsize, 0);
    if (!common::silent) {
        cout << " | ";
    }
    print_memory(max_rss, 1);
    if (!common::silent) {
        cout << endl;
    }

    //set_needed_lower_sector is not currently used, but it could be another entry
    if (common::cpath != "") {
        copy_database(test_sector, false);
    }
}


/* main worker in a sector
* tries different methods
* such as searching for an sbasis or lbases
* if nothing uses Laporta
*/
void Laporta(unsigned short thread_number, unsigned short ssector_number) {
    if (!common::silent) {
        cout << "STARTING THREAD " << thread_number << " for {" << common::global_pn << ",";
    }
    print_vector(common::ssectors[ssector_number]);
    if (!common::silent) {
        cout << "} " << ssector_number << endl;
    }

    //  thread number is now purely for printing information
    common::c_time = 0; // track fermat
    gettimeofday(&thread_start_time, nullptr); // laporta in sector
    open_database(common::points + ssector_number, common::msiz, ssector_number);

    if (common::wrap_databases) {
        remove((common::path + int2string(ssector_number) + ".tmp").c_str());
    }

    set<point> set_needed_lower;
    set<unsigned short> set_needed_lower_sector;

    vector<t_index> ssector = common::ssectors[ssector_number];
    unsigned short sector_level = static_cast<unsigned short>(std::count_if(ssector.begin(), ssector.end(),
            [&](const t_index &elem) {
                return elem == 1;
            }));

    auto *pdb = (kyotocabinet::PolyDB *) common::points[ssector_number];

    class VisitorImpl : public kyotocabinet::DB::Visitor {
        // call back function for an existing record
        const char *visit_full(const char *kbuf, size_t ksiz, const char *vbuf, size_t vsiz, size_t *sp) override {
            if (ksiz < sizeof(point)) {
                return NOP;
            }
            const point test = *reinterpret_cast<const point *>(kbuf);
            if ((test.virt()) || (test.s_number() != sector)) {
                return NOP;
            }
            if (((unsigned char *) vbuf)[2] > 2 * sector_level) {
                needed.insert(test);
            }
            // if it is a lower sector that is needed for a symmetry sector, it surely happens
            // if it is a higher symmetry sector it is also ok, because they are never needed for their level, only for higher
            return NOP;
        }

        // call back function for an empty record space
        const char *visit_empty(const char *kbuf, size_t ksiz, size_t *sp) override {
            return NOP;
        }

    public:
        set<point> needed;
        unsigned short sector{};
        unsigned short sector_level{};
    } visitor;

    visitor.sector_level = sector_level;
    visitor.sector = ssector_number;

    if (!pdb->iterate(&visitor, false)) {
        cerr << "Iterate error on Laporta start: " << ssector_number << endl;
        throw 1;
    }

    set<point> *needed = &visitor.needed;
    point Corner = point_reference(corner(ssector));
    unsigned int n = ssector.size();
    bool first_pass = true;

    set<vector<unsigned short> > finished_levels;

    while (!needed->empty()) {
        set<point, indirect_more> ivpl;
        set<point>::iterator ivpl_counter;
        {
            for (const auto &read : *needed) {
                ivpl.insert(read);
            }
            bool done = true;
            for (ivpl_counter = ivpl.begin(); ivpl_counter != ivpl.end(); ++ivpl_counter) {
                point p = *ivpl_counter;
                vector<point> monoms = p_get_monoms(p);
                if (!monoms.empty()) {
                    for (const auto &monom : monoms) {
                        if (monom.s_number() == ssector_number) {
                            ivpl.insert(ivpl_counter, monom);
                        }
                    }
                } else {
                    done = false;
                    break;
                }
            }
            if (done) {
                if (!common::silent) {
                    cout << "Thread " << thread_number << ": nothing to do." << endl;
                }
                ivpl.clear();
                for (const auto &read : *needed) {
                    ivpl.insert(read);
                }
                for (ivpl_counter = ivpl.begin(); ivpl_counter != ivpl.end(); ++ivpl_counter) {
                    point p = *ivpl_counter;
                    vector<point> monoms = p_get_monoms(p);
                    if (!monoms.empty()) {
                        for (const auto &monom : monoms) {
                            if (monom.s_number() == ssector_number) {
                                ivpl.insert(ivpl_counter, monom);
                            }
                            if (p.s_number() != monom.s_number()) {
                                set_needed_lower.insert(monom);
                                set_needed_lower_sector.insert(monom.s_number());
                            }
                        }
                    }
                }
                clear_sector(ssector_number, &ivpl);
                finish_sector(set_needed_lower, ssector_number);
                return;
            }
        }
        set<vector<unsigned short> > input_levels;
        set<vector<unsigned short> > real_input_levels;
        for (const auto &read : *needed) {
            const vector<t_index> v = read.get_vector();
            vector<unsigned short> l = level(v);
            if (l[0] == 0) {
                l[0] = 1;
            }
            if (l[1] == 0) {
                l[1] = 1;
            }
            real_input_levels.insert(l);
            l = level(v);
            // using needed_level right here
            if (first_pass) {
                l[0] = l[0] + 1;
                if (l[1] == 0) {
                    l[1] = 1;
                }
            } else {
                l[0] = l[0] + 1;
                l[1] = l[1] + 1;
            }
            input_levels.insert(l);
            ivpl.insert(read);
        }

        // now checking for a new LBASIS
        auto litr = common::lbases.find(pair<unsigned short, unsigned short>(common::global_pn, ssector_number));

        if (litr != common::lbases.end()) {
            if (!common::silent) {
                cout << "L-basis found." << endl;
            }
            vector<pair<vector<pair<vector<t_index>, pair<short, bool> > >, vector<pair<string, vector<pair<vector<t_index>, short> > > > > > lbasis = litr->second;
            for (ivpl_counter = ivpl.begin(); ivpl_counter != ivpl.end(); ++ivpl_counter) {
                point p = *ivpl_counter;
                if (!p_is_empty(p)) {
                    continue;
                }
                vector<t_index> y = p.get_vector();
                bool made_table = false;
                for (const auto &elem : lbasis) {
                    vector<pair<vector<t_index>, pair<short, bool> > > conditions = elem.first;
                    bool satisfies = true;
                    for (const auto &condition : conditions) {
                        int sum = condition.second.first;
                        for (unsigned int i = 0; i != n; ++i) {
                            sum += (y[i] * (condition.first[i]));
                        }
                        if ((sum == 0) && condition.second.second == false) satisfies = false;
                        if ((sum != 0) && condition.second.second == true) satisfies = false;
                        if (!satisfies) {
                            break;
                        }
                    }
                    if (satisfies) { //rule satisfies all conditions
                        vector<pair<point, COEFF> > mon;
                        vector<pair<string, vector<pair<vector<t_index>, short> > > > terms = elem.second;
                        mon.reserve(terms.size());
                        map<vector<t_index>, string> local_coeffs;
                        for (const auto &term : terms) {
                            vector<t_index> new_v;
                            for (unsigned int i = 0; i != n; ++i) {
                                t_index sum = term.second[i].second;
                                for (unsigned int j = 0; j != n; ++j) {
                                    sum += (y[j] * term.second[i].first[j]);
                                }
                                new_v.push_back(sum);
                            }
                            string coeff = term.first;
                            subs2(coeff, y);
                            if (coeff != "0") {
                                auto local_coeffs_itr = local_coeffs.find(new_v);
                                if (local_coeffs_itr == local_coeffs.end()) {
                                    local_coeffs.emplace_hint(local_coeffs_itr, new_v, "(" + coeff + ")");
                                } else {
                                    local_coeffs_itr->second = local_coeffs_itr->second + "+" + "(" + coeff + ")";
                                }
                            }
                        }  // substituted all terms, joining equal
                        for (auto &&local_coeff : local_coeffs) {
                            string &ss = local_coeff.second;
                            calc_wrapper(ss, 0);   // we are not using thread number here
#ifdef PRIME
                            unsigned long long n = mod(ss);
                            char res[32];
                            sprintf(res, "%lld", n);
                            ss = (string) res;
#endif
                            if (ss != "0") {
                                point new_p = point_reference(local_coeff.first);
                                if (new_p.is_zero()) {
                                    continue;
                                }
                                if (new_p.s_number() == 1) {
                                    cout << "Incorrect l-basis-rule for " << p << endl;
                                    cout << "Sending to " << new_p << endl;
                                    throw 1;
                                }
                                if (new_p.s_number() != p.s_number()) {
                                    if (new_p.level() >= p.level()) {
                                        cout << "Incorrect l-basis-rule for " << p << endl;
                                        cout << "Sending to " << new_p << endl;
                                        throw 1;
                                    }
                                }
#ifdef PRIME
                                COEFF c;
                                long long num;
                                sscanf(ss.c_str(), "%lld", &num);
                                while (num < 0) num += common::prime;
                                num %= common::prime;
                                c.n = num;
                                if (c.n) mon.emplace_back(new_p, c);
#else
                                COEFF c;
                                c.s = ss;
                                mon.emplace_back(new_p, c);
#endif
                            }
                        }
                        COEFF minus_one;
#ifdef PRIME
                        minus_one.n = common::prime - 1;
#else
                        minus_one.s = "-1";
#endif
                        mon.emplace_back(p, minus_one);
                        sort(mon.begin(), mon.end(), pair_point_COEFF_smaller);

                        if ((mon.empty()) || mon[mon.size() - 1].first != p) {
                            cout << "LBasis ordering error: " << p << " -> " << endl;
                            for (const auto &it : mon) {
                                cout << it.first << ", " << endl;
                            }
                            throw 1;
                        }
                        made_table = true;
                        p_set(p, mon, 2 * sector_level);
                        for (unsigned int j = 0; j != mon.size(); ++j) {
                            if (p.s_number() != mon[j].first.s_number()) {
                                set_needed_lower.insert(mon[j].first);
                                set_needed_lower_sector.insert(mon[j].first.s_number());
                            }
                            if ((mon[j].first != p) && (mon[j].first.s_number() == ssector_number)) {
                                ivpl.insert(ivpl_counter, mon[j].first);
                            }
                        }
                        break;
                    }  // if satisfies
                } // rule cycle
                if (!made_table) {
                    make_master(p);
                }
            }
            clear_sector(ssector_number, nullptr);
            finish_sector(set_needed_lower, ssector_number);
            return;
        }

        // should not we change ivpl to point_fast ???
        auto ditr = point::dbases.find(pair<unsigned short, unsigned short>(common::global_pn, ssector_number));
        if (ditr != point::dbases.end()) {
            pair<vector<t_index>, vector<pair<vector<pair<COEFF, point_fast> >, t_index> > > dbasis = ditr->second;
            if (!common::silent) {
                cout << "L-symmetry found." << endl;
            }
            for (ivpl_counter = ivpl.begin(); ivpl_counter != ivpl.end(); ++ivpl_counter) {
                point p = *ivpl_counter;
                if (!p_is_empty(p)) continue;
                point_fast y = point_fast(p);
                list<vector<pair<COEFF, point_fast> > > product;
                point_fast new_y;
                for (unsigned int j = 0; j != n; j++) {
                    if (dbasis.first[j] == 0) {
                        new_y.buf[j] = 0;
                    } else {
                        new_y.buf[j] = y.buf[dbasis.first[j] - 1];
                    }
                }
                vector<pair<COEFF, point_fast> > new_term;
                COEFF c1;
#ifdef PRIME
                c1.n = 1;
#else
                c1.s = "1";
#endif
                new_term.emplace_back(c1, new_y); // we start building a product of sums. first term is without sum
                product.push_back(new_term);

                for (const auto &pitr : dbasis.second) {
                    int power = -y.buf[pitr.second - 1];
                    if (power < 0) {
                        cout << "Wrong delayed rule: " << p << endl;
                        throw 1;
                    }
                    for (int j = 0; j != power; j++) {
                        product.push_back(pitr.first);  // product is created from lbases. coefficients are strings
                    }
                }

                map<point_fast, COEFF> local_coeffs = calculate_product(product,
                                                                        n); // this is a shared function in external and internal symmetry generation

                // let's add -y right here
                auto itr = local_coeffs.find(y);
                if (itr == local_coeffs.end()) {
                    COEFF c;
#ifdef PRIME
                    c.n = common::prime - 1;
#else
                    c.s = "-1";
#endif
                    local_coeffs.insert(make_pair(y, c));
                } else {
#ifdef PRIME
                    if (itr->second.n)
                        itr->second.n = (itr->second.n - 1) % common::prime;
                    else
                        itr->second.n = (common::prime - 1);
#else
                    itr->second.s = itr->second.s + " -1";
#endif
                }

                vector<pair<point, COEFF> > mon;
                mon.reserve(local_coeffs.size());

                for (const auto &local_coeff : local_coeffs) {
#ifdef PRIME
                    if (local_coeff.second.n != 0)
#else
                    if (local_coeff.second.s != "0")
#endif
                    {
                        point new_p = point_reference_fast(local_coeff.first, n);
                        if (new_p.is_zero()) {
                            continue;
                        }
                        if (new_p.s_number() == 1) {
                            cout << "Incorrect l-rule for " << p << endl;
                            cout << "Sending to " << new_p << endl;
                            throw 1;
                        }
                        if ((new_p.s_number() == p.s_number()) && (new_p != p)) {
                            cout << "Incorrect l-rule for " << p << endl;
                            cout << "Sending to " << new_p << endl;
                            throw 1;
                        }
                        if (new_p.s_number() != p.s_number()) {
                            if (new_p.level() > p.level()) {
                                cout << "Incorrect l-rule for " << p << endl;
                                cout << "Sending to " << new_p << endl;
                                throw 1;
                            }
                            if (new_p.level() == p.level()) {
                                if (common::lsectors.find(pair<unsigned short, vector<t_index> >(common::global_pn,
                                                                                                 sector(new_p.get_vector()))) ==
                                    common::lsectors.end()) {
                                    cout << "Incorrect l-rule for " << p << endl;
                                    cout << "Sending to " << new_p << endl;
                                    throw 1;
                                }
                            }
                        }
                        mon.emplace_back(new_p, local_coeff.second);
                    }
                }

                // product ready, now sorting, joining, evaluating
                sort(mon.begin(), mon.end(), sort_pair_point_coeff_by_point);
                mon = group_equal_in_sorted(mon);;
                if ((mon.empty()) || mon[mon.size() - 1].first != p) {
                    cout << "LSymmetry ordering error: " << p << " -> " << endl;
                    for (const auto &it : mon) {
                        cout << it.first << ", " << endl;
                    }
                    throw 1;
                }

                p_set(p, mon, 2 * sector_level + 1);
                for (unsigned int j = 0; j != mon.size(); ++j) {
                    if (p.s_number() != mon[j].first.s_number()) {
                        set_needed_lower.insert(mon[j].first);
                        set_needed_lower_sector.insert(mon[j].first.s_number());
                    }
                    if ((mon[j].first != p) && (mon[j].first.s_number() == ssector_number)) {
                        ivpl.insert(ivpl_counter, mon[j].first);
                    }
                }
            } // writing symmetry done
            clear_sector(ssector_number, nullptr);
            finish_sector(set_needed_lower, ssector_number);
            return;
        }

        // ok, back to Laporta
        if (!common::silent) {
            cout << "Thread " << thread_number << " really requested: ";
            for (const auto &current_level : real_input_levels) {
                cout << "(" << current_level[0] << "," << current_level[1] << ") ";
            }
            cout << endl;
        }

        set<vector<unsigned short>, level_smaller> levels;
        for (const auto &input_level : input_levels) {
            vector<vector<unsigned short> > here_levels = under_levels(input_level[0], input_level[1]);
            for (const auto &current_level : here_levels) {
                char buf[128];
                sprintf(buf, "$USED_%d_%d", current_level[0], current_level[1]);
                size_t size;
                levels.insert(current_level);  // we will be using all levels, and it's ok
                if (common::keep_all) {
                    char *res = kcdbget(common::points[ssector_number], buf, strlen(buf), &size);
                    if (res == nullptr) {
                        levels.insert(current_level);
                    } else {
                        kcfree(res);
                    }
                }
            }
        }

        if (levels.empty()) {
            if (!common::silent) {
                cout << "No levels" << endl;
            }
            finish_sector(set_needed_lower, ssector_number);
            return;
        }

        // ----------------------          ibp (without indices) preparation start
        point_fast p_fast(Corner);
        SECTOR sector_fast = p_fast.sector_fast(n);

        vector<pair<string, vector<vector<t_index> > > > ibps = common::ibps.find(common::global_pn)->second;

        //sort ibps in a high point
        ibpcompare.s = sector_fast;
        sort(ibps.begin(), ibps.end(), ibpcompare);

        vector<point_fast> IBPdegree;
        vector<point_fast> IBPdegreeFull;
        vector<vector<vector<COEFF> > > sscc;
        vector<vector<point_fast> > mm;

        for (const auto &ibp : ibps) {
            // we fill IBPdegree, sscc and mm based of ibps
            point_fast p;
            vector<t_index> ah = apply_find_highest(ibp.second, sector_fast);
            SECTOR bit = 1u << (n - 1);
            for (unsigned int i = 0; i < n; ++i, bit >>= 1)
                if (sector_fast & bit) {
                    p.buf[i] = max(ah[i], (char) 0);
                } else {
                    p.buf[i] = max(-ah[i], 0);
                }

            IBPdegreeFull.emplace_back(ah);
            IBPdegree.push_back(p);

            vector<point_fast> m;
            m.resize(ibp.second.size());
            std::copy(ibp.second.begin(), ibp.second.end(), m.begin()); //should be faster than lots of push_back

            // now splitting the string coeff into a vector of strings
            vector<vector<COEFF> > scc = split_coeffs(ibp.first); // with individual coeffs at a[i]
            sscc.push_back(scc);
            mm.push_back(m);
        }
        // ----------------------          ibp (without indices) preparation done

        // creating threads for level reduction
        // the catch is that goto start will take us above
        for (unsigned int i = 0; i != common::lthreads_number; ++i) {
            level_params[i].Corner = Corner;
            level_params[i].IBPdegree = IBPdegree;
            level_params[i].IBPdegreeFull = IBPdegreeFull;
            level_params[i].sscc = sscc;
            level_params[i].mm = mm;
            level_params[i].thread_number = i;
        }

        int pid = (int) getpid();
        char level_sem_name[128];
        char level_done_sem_name[128];
        sprintf(level_sem_name, "%s:FIRE_level_%d", common::username, pid);
        level_sem = sem_open(level_sem_name, O_CREAT | O_EXCL, 0666, 0);
        sprintf(level_done_sem_name, "%s:FIRE_level_done_%d", common::username, pid);
        level_done_sem = sem_open(level_done_sem_name, O_CREAT | O_EXCL, 0666, 0);

        for (unsigned int i = 0; i != common::lthreads_number; ++i) {
            pthread_create(level_worker + i, nullptr, reduce_in_level, (void *) (level_params + i));
        }

        auto itr = levels.begin();
        for (unsigned int current_sum = 2; (itr != levels.end()); ++current_sum) {
            set<vector<unsigned short> > current_levels;
            while ((itr != levels.end()) && (((*itr)[0]) + ((*itr)[1]) <= current_sum)) {
                vector<unsigned short> current_level = *itr;
                pair<pair<unsigned short, vector<t_index> >, pair<int, int> > triple = pair<pair<unsigned short, vector<t_index> >, pair<int, int> >
                        (pair<unsigned short, vector<t_index> >(common::global_pn, ssector),
                         pair<int, int>(current_level[0], current_level[1]));

                current_levels.insert(current_level);
                ++itr;
            }
            if (current_levels.empty()) {
                continue;
            }

            // time to check if database reopen is needed
            int64_t entries = kcdbcount(common::points[ssector_number]);
            if (2 * entries > common::buckets_full[ssector_number]) {
                common::buckets[ssector_number]++;
                reopen_database(common::points + ssector_number, common::msiz, ssector_number);
            }

            if (!common::silent) {
                cout << "Thread " << thread_number << " (sector " << ssector_number << "): ";
                for (const auto &current_level : current_levels) {
                    cout << "(" << current_level[0] << "," << current_level[1] << ") ";
                }
                cout << endl;
            }
            for (const auto &current_level : current_levels) {
                finished_levels.insert(current_level);
            }

            // current_levels is a list of different levels
            // (1,1) is minimal and unique at level 1
            timeval start_time{};
            gettimeofday(&start_time, nullptr);

            int symmetries = 0;
            for (const auto &current_level : current_levels) {
                if ((current_level[0] <= common::pos_pref) && (current_level[1] == 1)) {
                    symmetries += write_symmetries(Corner, current_level[0], current_level[1], sector_level);
                }
            }
            if (symmetries != 0) {
                if (!common::silent)
                    cout << "Thread " << thread_number << ", sector " << ssector_number << ": wrote " << symmetries
                         << " symmetries." << endl;
            }

            // finished writing symmetries --- directly to database

            eqs_number_global = 0;
            used_number_global = 0;

            pthread_mutex_lock(&level_mutex); // we will be putting tasks
            for (auto level_itr = current_levels.rbegin(); level_itr != current_levels.rend(); ++level_itr) {
                level_tasks.push_back(*level_itr);
                sem_post(level_sem);
            }
            pthread_mutex_unlock(&level_mutex); // mutex released, now we can start signalling

            for (auto level_itr = current_levels.rbegin(); level_itr != current_levels.rend(); ++level_itr) {
                sem_wait(level_done_sem); // waiting for all work to be done
            }

            timeval stop_time{};
            gettimeofday(&stop_time, nullptr);
            timeval diff_time{};
            timeval_subtract(&diff_time, &stop_time, &start_time);
            if (!common::silent) {
                cout << "Thread " << thread_number << " (sector " << ssector_number << "): ";
                cout << "Equations: " << eqs_number_global << ", ";
                cout << "used: " << used_number_global << ", ";
                cout << "reduction time: " << (double) diff_time.tv_sec + ((double) diff_time.tv_usec / 1000000.0)
                     << endl;
            }

            eqs_number_global_total += eqs_number_global;
            used_number_global_total += used_number_global;

            for (const auto &current_level : current_levels) {
                if (common::keep_all) {
                    char buf[128];
                    sprintf(buf, "$USED_%d_%d", current_level[0], current_level[1]);
                    kcdbset(common::points[ssector_number], buf, strlen(buf), "True", 4);
                }
                mark_master_integrals(Corner, current_level[0], current_level[1]);
            }

            ivpl.clear();
            for (const auto &read : *needed) {
                ivpl.insert(read);
            }
            bool done = true;
            for (ivpl_counter = ivpl.begin(); ivpl_counter != ivpl.end(); ++ivpl_counter) {
                point p = *ivpl_counter;
                vector<point> monoms = p_get_monoms(p);
                if (!monoms.empty()) {
                    for (const auto &monom : monoms) {
                        if (monom.s_number() == ssector_number) {
                            ivpl.insert(ivpl_counter, monom);
                        }
                    }
                } else {
                    done = false;
                    break;
                }
            }

            if (done) {
                // we can stop the level queues here
                level_stop = true;
                for (unsigned int i = 0; i != common::lthreads_number; ++i) {
                    sem_post(level_sem); // signal level threads to get them out of waiting
                }
                for (unsigned int i = 0; i != common::lthreads_number; ++i) {
                    pthread_join(level_worker[i], nullptr); // join all the level threads
                    // we do not use the retval
                }

                sem_unlink(level_sem_name);
                sem_unlink(level_done_sem_name);

                ivpl.clear();
                for (const auto &read : *needed) {
                    ivpl.insert(read);
                }
                for (ivpl_counter = ivpl.begin(); ivpl_counter != ivpl.end(); ++ivpl_counter) {
                    point p = *ivpl_counter;
                    vector<point> monoms = p_get_monoms(p);
                    if (!monoms.empty()) {
                        for (const auto &monom : monoms) {
                            if (monom.s_number() == ssector_number) {
                                ivpl.insert(ivpl_counter, monom);
                            }
                            if (p.s_number() != monom.s_number()) {
                                set_needed_lower.insert(monom);
                                set_needed_lower_sector.insert(monom.s_number());
                            }
                        }
                    } else {
                        make_master(p);
                    }
                }
                clear_sector(ssector_number, &ivpl);
                finish_sector(set_needed_lower, ssector_number);

                if (common::one_pass_mode == CREATING_ONE_PASS_FOLDER) {
                    fstream one_pass_file;
                    char buf[256];
                    sprintf(buf,"%s/%04hu.levels",common::one_pass_folder.c_str(),ssector_number);
                    one_pass_file.open(buf, fstream::out);
                    one_pass_file << "{" << endl;
                    for (const auto &level : finished_levels) {
                        one_pass_file << "{" << level[0] <<"," << level[1] << "}"<< "," <<endl;
                    }
                    one_pass_file << "{0,0}" << endl << "}" << endl;
                    one_pass_file.close();
                }

                return;
            }
        }

        if (!common::silent) {
            cout << "Thread " << thread_number << ": ";
            cout << "FAILED TO RESOLVE ALL INTEGRALS, STARTING NEW PASS." << endl;
        }

        ivpl.clear();
        for (const auto &read : *needed) {
            ivpl.insert(read);
        }

        for (ivpl_counter = ivpl.begin(); ivpl_counter != ivpl.end(); ++ivpl_counter) {
            point p = *ivpl_counter;
            vector<point> monoms = p_get_monoms(p);
            if (!monoms.empty()) {
                for (const auto &monom : monoms) {
                    if (monom.s_number() == ssector_number) {
                        ivpl.insert(ivpl_counter, monom);
                    }
                }
            } else {
                needed->insert(p);
            }
        }

        // we can stop the level queues here
        level_stop = true;
        for (unsigned int i = 0; i != common::lthreads_number; ++i) {
            sem_post(level_sem); // signal level threads to get them out of waiting
        }
        for (unsigned int i = 0; i != common::lthreads_number; ++i) {
            pthread_join(level_worker[i], nullptr); // join all the level threads
            // we do not use the retval
        }
        level_stop = false;

        sem_unlink(level_sem_name);
        sem_unlink(level_done_sem_name);

        first_pass = false;
    }
    finish_sector(set_needed_lower, ssector_number);
}


bool Smaller2(const equation *lhs, const equation *rhs) {
    int i = lhs->length;
    int j = rhs->length;
    while ((i != 0) && (j != 0)) {
        const point &p1 = lhs->terms[i - 1]->p;
        const point &p2 = rhs->terms[j - 1]->p;
        if ((p1) < (p2)) return true;
        if ((p2) < (p1)) return false;
        --i;
        --j;
    }
    return i == 0;
}




// remove unneeded integrals after the sector is over
void clear_sector(unsigned short sn, set<point, indirect_more> *ivpl) {
    // if we do not clear, there are too many extra entries in the database for relations we started solving
    // and they hurt at the substitution stage... unless we rewrite it with finding a list of needed for higher and then building the tree
    // and since we clear, the rules points are marked as absolutely needed
    int64_t records2;
    records2 = kcdbcount(common::points[sn]);
    double records2log;
    records2log = log2(records2);
    if (common::memory_db && !common::silent) {
        cout << "Database " << sn << " has size " << GBsize(realsize(common::points[sn])) << " and " << records2
             << " entries (log = " << records2log << ")" << endl;
    }
    if (common::keep_all) {
        return;
    }

    if (ivpl != nullptr) {
        auto *pdb = (kyotocabinet::PolyDB *) common::points[sn];
        class VisitorImpl : public kyotocabinet::DB::Visitor {
            // call back function for an existing record
            const char *visit_full(const char *kbuf, size_t ksiz, const char *vbuf, size_t vsiz, size_t *sp) override {
                if (ksiz < 24) {
                    return NOP;
                }
                const point test = *reinterpret_cast<const point *>(kbuf);
                if ((ivpl->find(test) == ivpl->end()) && (!common::only_masters || (((unsigned char *) vbuf)[2] != 255))) {
                    // should not clean masters and absolutely needed anyway
                    return REMOVE;
                } else {
                    return NOP;
                }
            }

            // call back function for an empty record space
            const char *visit_empty(const char *kbuf, size_t ksiz, size_t *sp) override {
                return NOP;
            }

        public:
            unsigned short sn{};
            set<point, indirect_more> *ivpl{};

        } visitor;

        visitor.sn = sn;
        visitor.ivpl = ivpl;

        if (!pdb->iterate(&visitor, false)) {
            cerr << "iterate error: " << sn << endl;
            throw 1;
        }
    };
}


void perform_substitution(unsigned short thread_number, unsigned short ssector_number) {
    timeval start_timeP{}, stop_timeP{};
    gettimeofday(&start_timeP, nullptr);

    if (!common::silent) cout << "THREAD " << thread_number << ": ";
    if (!common::silent) cout << "Substituting in {" << common::global_pn << ",";
    print_vector(common::ssectors[ssector_number]);
    if (!common::silent) cout << "} " << ssector_number << endl;

    open_database(common::points + ssector_number, common::msiz, ssector_number);
    if (common::wrap_databases) {
        remove((common::path + int2string(ssector_number) + ".tmp").c_str());
    }

    auto *pdb = (kyotocabinet::PolyDB *) common::points[ssector_number];
    class VisitorImpl : public kyotocabinet::DB::Visitor {
        // call back function for an existing record
        const char *visit_full(const char *kbuf, size_t ksiz, const char *vbuf, size_t vsiz, size_t *sp) override {
            if (print_step != 0) {
                ++print_counter;
                if (print_counter % print_step == 0) {
                    if (!common::silent) {
                        cout << "Thread " << thread_number << ", sector " << ssector_number << ": " << print_counter
                             << "/" << total << endl;
                    }
                }
            }
            if (ksiz < sizeof(point)) {
                return NOP;
            }
            const point test = *reinterpret_cast<const point *>(kbuf);
            if (((unsigned char *) vbuf)[2] <= level) {
                return NOP;
            }
            if (test.s_number() == ssector_number) {
                s.insert(test);
            }
            return NOP;
        }

        const char *visit_empty(const char *kbuf, size_t ksiz, size_t *sp) override {
            return NOP;
        }

    public:
        int print_counter{};
        set<point, indirect_more> s;
        unsigned short ssector_number{};
        unsigned short level{};
        int print_step{};
        int total{};
        unsigned short thread_number{};
    } visitor;

    if (common::keep_all) {
        visitor.level = (1 - in_lsectors(ssector_number)) + 2 * positive_index(common::ssectors[ssector_number]);
    } else {
        visitor.level = 0;
        // if we do not keep all entries, we just can pick all
    }
    visitor.ssector_number = ssector_number;
    visitor.print_counter = 0;
    visitor.print_step = common::print_step;
    visitor.total = pdb->count();
    visitor.thread_number = thread_number;
    if (!pdb->iterate(&visitor, false)) {
        cerr << "iterate error: " << ssector_number << endl;
        throw 1;
    }
    set<point, indirect_more> &needed = visitor.s;
    set<point> no;
    set<point, indirect_more>::reverse_iterator ritr;
    if (common::keep_all) {
        ritr = expressed_by(needed, no, ssector_number, nullptr);  // if all entries are kept we have to pick the remaining
    } else {
        ritr = needed.rbegin();
    }
    pass_back(needed, ritr, ssector_number);

    // clearing here
    gettimeofday(&stop_timeP, nullptr);
    if (!common::silent) {
        cout << "THREAD " << thread_number << " (" << needed.size() << " integrals): substituted ("
             << ((stop_timeP.tv_sec - start_timeP.tv_sec) +
                 (double) (stop_timeP.tv_usec - start_timeP.tv_usec) / 1000000.0) << " seconds)." << endl;
    }

    start_timeP = stop_timeP;
    process_mem_usage(true);
    if (!common::silent) cout << "Memory by thread " << thread_number << " on substitutions: ";
    print_memory(max_vsize, 0);
    if (!common::silent) cout << " | ";
    print_memory(max_rss, 1);
    if (!common::silent) cout << endl;

    class ClearingVisitorImpl : public kyotocabinet::DB::Visitor {
        // call back function for an existing record
        const char *visit_full(const char *kbuf, size_t ksiz, const char *vbuf, size_t vsiz, size_t *sp) override {
            if (print_step != 0) {
                ++print_counter;
                if (print_counter % print_step == 0) {
                    if (!common::silent) {
                        cout << "Thread " << thread_number << ", sector " << ssector_number << ": " << print_counter
                             << "/" << total << endl;
                    }
                }
            }
            if (ksiz < sizeof(point)) {
                return NOP;
            }
            if (((unsigned char *) vbuf)[2] <= level) {
                ++removed;
                return REMOVE;
            }
            return NOP;
        }

        const char *visit_empty(const char *kbuf, size_t ksiz, size_t *sp) override {
            return NOP;
        }

    public:
        int print_counter{};
        set<point, indirect_more> s;
        unsigned short ssector_number{};
        unsigned short level{};
        int print_step{};
        int total{};
        int removed{};
        unsigned short thread_number{};
    } clearing_visitor;

    if (common::keep_all) {
        clearing_visitor.level = 0;
    } else {
        clearing_visitor.level = (1 - in_lsectors(ssector_number)) + 2 * positive_index(common::ssectors[ssector_number]);
        // if we do not keep all entries, we just can pick all
    }
    clearing_visitor.ssector_number = ssector_number;
    clearing_visitor.print_counter = 0;
    clearing_visitor.print_step = common::print_step;
    clearing_visitor.total = pdb->count();
    clearing_visitor.thread_number = thread_number;
    clearing_visitor.removed = 0;
    if (!pdb->iterate(&clearing_visitor, false)) {
        cerr << "iterate error on clearing: " << ssector_number << endl;
        throw 1;
    }
    close_database(common::points + ssector_number, ssector_number);

    if (common::cpath != "") {
        if (common::cpath_on_substitutions) {
            copy_database(ssector_number, false);
        }
    }

    gettimeofday(&stop_timeP, nullptr);
    if (!common::silent) {
        cout << "THREAD " << thread_number << " (" << needed.size() << " integrals): removed "
             << clearing_visitor.removed << " (" << ((stop_timeP.tv_sec - start_timeP.tv_sec) +
                                                     (double) (stop_timeP.tv_usec - start_timeP.tv_usec) / 1000000.0)
             << " seconds)." << endl;
        }
}


// runs the flame child
void run_child(int *pipe_from_child, int *pipe_to_child, int test_sector, int thread_ready) {
    close(pipe_from_child[0]);
    close(pipe_to_child[1]);


    char par[32][256];
    unsigned short count = 0;

    #ifdef PRIME
        strcpy(par[count], (common::FIRE_folder + "FLAME6p").c_str());
    #else
        strcpy(par[count], (common::FIRE_folder + "FLAME6").c_str());
    #endif

    ++count;
    sprintf(par[count], "-c");
    ++count;
    strcpy(par[count], common::config_file.c_str());
    ++count;

    if (common::tables_prefix!="") {
        sprintf(par[count], "-variables");
        ++count;
        sprintf(par[count], "%s", common::tables_prefix.c_str());
        ++count;
    }

    sprintf(par[count], "-sector");
    ++count;
    sprintf(par[count], "%d", test_sector);
    ++count;

    sprintf(par[count], "-database");
    ++count;
    sprintf(par[count], "%s", common::path.c_str());
    ++count;

    if (common::mpi_series) {
        sprintf(par[count], "-parallel");
        ++count;
    }

    if (common::silent) {
        sprintf(par[count], "-silent");
        ++count;
    }

    sprintf(par[count], "-thread");
    ++count;
    sprintf(par[count], "%d", thread_ready);
    ++count;

    sprintf(par[count], "-out");
    ++count;
    sprintf(par[count], "%d", pipe_from_child[1]);
    ++count;

    sprintf(par[count], "-in");
    ++count;
    sprintf(par[count], "%d", pipe_to_child[0]);
    ++count;

    par[count][0] = '\0';
    ++count;

    char *nargv[32];
    for (int i=0; i!= count; ++i) {
        nargv[i] = (char*)par + (256*i);
        //cout<<(string)(nargv[i])<<endl;
    }

    int rc = execv(par[0], nargv);

    printf("CHILD LAUNCH ERROR: rc = %d, errno = %d\n", rc, errno);
    perror("execve");
    throw 1;
}


// that is the master thread watching the child and using fermat for it
void watch_child(int *pipe_from_child, int *pipe_to_child, int test_sector, int thread_ready, pid_t pid) {
    int status;
    close(pipe_from_child[1]);
    close(pipe_to_child[0]);
    FILE *stream_from_child = fdopen(pipe_from_child[0], "r");
    if (stream_from_child == nullptr) {
        cerr << "Could not open stream from child" << endl;
        throw 1;
    }
    FILE *stream_to_child = fdopen(pipe_to_child[1], "w");
    if (stream_to_child == nullptr) {
        cerr << "Could not open stream to child" << endl;
        throw 1;
    }

    string in;
    int buf_size = 3;
    char *buf = (char *) malloc(buf_size);

    while (true) {
        read_from_stream(&buf, &buf_size, stream_from_child);
        if (feof(stream_from_child)) break;
        int len;
        s2i(buf, len);
        list<pair<int, pair<point, string> > > to_submit;

        // creating list to submit
        for (int i = 0; i != len; ++i) {
            read_from_stream(&buf, &buf_size, stream_from_child);
            buf[strlen(buf) - 1] = '\0';
            string ss = (buf + sizeof(point) * 2);
            to_submit.emplace_back(thread_ready, pair<point, string>(point(buf), ss));
        }

        // submitting all
        pthread_mutex_lock(equation::f_submit_mutex + (thread_ready % common::f_queues));
        for (const auto &itr : to_submit) {
            equation::f_jobs[(thread_ready % common::f_queues)].push_back(itr);
        }
        pthread_mutex_unlock(equation::f_submit_mutex + (thread_ready % common::f_queues));

        // indicate the f workers they can start
        for (int i = 0; i != len; ++i) {
            sem_post(equation::f_submit_sem[(thread_ready % common::f_queues)]);
        }

        // waiting for results and sending them back
        while (len != 0) {
            sem_wait(equation::f_receive_sem[thread_ready]);
            pthread_mutex_lock(equation::f_receive_mutex + thread_ready);
            pair<point, string> res = *(equation::f_result[thread_ready].begin());
            equation::f_result[thread_ready].pop_front();
            pthread_mutex_unlock(equation::f_receive_mutex + thread_ready);

            char rbuf[49];
            rbuf[48] = '\0';
            res.first.safe_string(rbuf);

            fputs(rbuf, stream_to_child);
            fputs(res.second.c_str(), stream_to_child);
            fputs("\n", stream_to_child);
            fflush(stream_to_child);
            --len;
        }
    }
    free(buf);

    pid_t return_value = waitpid(pid, &status, 0);
    if ((return_value == -1) || (!WIFEXITED(status)) || (WEXITSTATUS(status))) {
        cerr << "Child " << test_sector << " exited abnormally" << endl << "Status: " << status << endl;
        cout << "Signaled is " << WIFSIGNALED(status) << endl;
        cout << "Signal is " << WTERMSIG(status) << endl;
        cout << "Exited is " << WIFEXITED(status) << endl;
        cout << "Stopped is " << WIFSTOPPED(status) << endl;
        cout << "Exit status is " << WEXITSTATUS(status) << endl;
        throw 1;
    }

    if (common::wrap_databases) {
        database_to_file_or_back(abs(test_sector), true);
    }

    fclose(stream_from_child);
    fclose(stream_to_child);
}


list<int> remote_done_sectors; // in child only

// worker. either forward reduction or substitution  // it is inside the main routine, remote or local
void *worker_thread(void *par) {
    int test_sector;
    unsigned short thread_ready = ((unsigned short *) par)[0];
    string pid_folder = "/" + to_string(getpid());
    while (true) {
        sem_wait(worker_sem); // we wait until there is some job
        if (worker_stop) {
            break; // time to stop
        }
        pthread_mutex_lock(&worker_mutex); // we lock the mutex to work with the list
        test_sector = *(worker_tasks.begin()); // take the sector to work with
        worker_tasks.pop_front(); // remove it from the queue
        pthread_mutex_unlock(&worker_mutex); // we unlock it. other threads can pick up jobs
        if ((common::cpath != "" && common::cpath != pid_folder) && (common::remote_worker)) {   // we need the file here locally
            copy_database(abs(test_sector), true);
        }
        if (common::wrap_databases) {
            database_to_file_or_back(abs(test_sector), false);
        }

        timeval start_timeA{}, stop_timeA{};
        gettimeofday(&start_timeA, nullptr);

        int pipe_from_child[2];
        int pipe_to_child[2];
        if (pipe(pipe_from_child) < 0) {
            perror("pipe");
            cout << "pipe" << endl;
            throw 1;
        }
        if (pipe(pipe_to_child) < 0) {
            perror("pipe");
            cout << "pipe" << endl;
            throw 1;
        }

        pid_t pid = fork();
        if (pid == -1) {
            cerr << "Error on fork" << endl;
            throw 1;
        } else if (pid > 0) {
            watch_child(pipe_from_child, pipe_to_child, test_sector, thread_ready, pid);
        } else {
            run_child(pipe_from_child, pipe_to_child, test_sector, thread_ready);
            // we do not get out here
        }

        if (common::remote_worker) {
            pthread_mutex_lock(&worker_mutex); // we lock the mutex to work with the list
            remote_done_sectors.push_back(test_sector); // fill the list of done sectors for the remote
            pthread_mutex_unlock(&worker_mutex); // we unlock it. other threads can pick up jobs
        }

        gettimeofday(&stop_timeA, nullptr);
        __sync_fetch_and_add_8(&common::thread_time, 1000000 * (stop_timeA.tv_sec - start_timeA.tv_sec) +
                                                     (stop_timeA.tv_usec - start_timeA.tv_usec));
        sem_post(worker_done_sem); // job is done
    }
    pthread_exit(nullptr);
}


// when we start it, socket_reader always waits for "Done" from the child, indicating that another work is done
// the socket_writer always waits fora job to appear, when it is ready, writes it to the child
//
// in the end we set worker_stop, connect to ourself and send "Done" to the socket listen_thread
// it writes posts sem_worker for each socket_writer
// the socket_writer sends 0 to the child and stops
// master_receiver_thread on child recieve 0, breaks from the cycle, sets worker_stop, posts worker_done_sem (adding 0 to the list of done)
// work_with_master still send "0" to the parent, breaks from the cycle, joins master_receiver
// the child ends
// socket_reader receives "done", but because of worker_done breaks from the cycle and stops
// socket_listen_thread joins both
// evaluate joins socket_listen

map<int, set<int> > remote_tasks; // first in map is socket number
map<int, pthread_cond_t *> remote_signals; // the remote thread has free workers

void *socket_reader_thread(void *par) {   // parent reading from child
    char buffer[256];
    bzero(buffer, 256);
    int current_socket = *((int *) par);
    while (true) {
        char *pos = buffer;
        bzero(buffer, 256);
        while (true) {
            //if (!recv(current_socket, buffer, sizeof(buffer), MSG_PEEK | MSG_DONTWAIT) == 0) {
            if (!read(current_socket, pos, 1)) {
                cout << "Child communication closed on socket reader"<<endl;
                pthread_exit(nullptr);
                    //throw 1;
            }
            if (*pos == '\n') {
                *pos = '\0';
                break;
            }
            ++pos;
        }
        int current_sector;
        s2i(buffer, current_sector);
        if (current_sector == 0) {
            break;
        }
        cout << ">>>>>>>> Child finished job " << current_sector << endl;
        if (worker_stop) {
            break;
        }
        if ((common::cpath != "")) {   // we need the file here back again after the child put it to the storage and finished
            copy_database(abs(current_sector), true);
        }
        sem_post(worker_done_sem);      // work finished by socket worker
        pthread_mutex_lock(&worker_mutex); // we will reduce the set of remote jobs
        auto itr = remote_tasks.find(current_socket);
        set<int> temp = itr->second;
        if (temp.size() == common::threads_number) {  // the child was full and now has a slot
            auto remote_signal = remote_signals.find(current_socket);
            pthread_cond_signal(remote_signal->second); // signal the submitter that it can again wait for a job
        }
        temp.erase(current_sector);  // the done sector
        itr->second = temp;
        pthread_mutex_unlock(&worker_mutex);
    }
    cout<<"Socket reader thread received 0 and finished"<<endl;
    pthread_exit(nullptr);
}


void *socket_writer_thread(void *par) {  // parent writing to child
    char buffer[256];
    bzero(buffer, 256);
    int current_socket = *((int *) par);
    while (true) {
        sem_wait(worker_sem); // we wait until there is some job
        if (worker_stop || child_stop) { // time to stop
            if (child_stop) {
                sem_post(worker_sem); // if it is the child job it refuses the task and sends it further
            }
            sprintf(buffer, "0\n"); // indication to stop for the worker
            if (!write(current_socket, buffer, strlen(buffer))) { // write it
                cout << "Child communication error"<<endl;
            }
            break;
        }

        pthread_mutex_lock(&worker_mutex); // we lock the mutex to work with the list
        int test_sector = *(worker_tasks.begin()); // take the sector to work with
        worker_tasks.pop_front(); // remove it from the queue
        pthread_mutex_unlock(&worker_mutex); // unlock for now, we need to copy the file

        if (common::cpath != "") {
            copy_database(abs(test_sector), false);
        }

        pthread_mutex_lock(&worker_mutex); // lock again
        cout << ">>>>>>>> Going to send job to child" << endl;
        set<int> temp;
        if (test_sector != 0) {
            //  we have to store the number
            auto itr = remote_tasks.find(current_socket);
            temp = itr->second;
            temp.insert(test_sector);
            itr->second = temp;
        }
        sprintf(buffer, "%d\n", test_sector); // prepare sector number as a string
        if (!write(current_socket, buffer, strlen(buffer))) {
            cout << "Child communication error"<<endl;
        }; // write it to the socket
        cout << ">>>>>>>> Sent job " << test_sector << " to child" << endl;
        if (temp.size() == common::threads_number) {
            auto itr = remote_signals.find(current_socket);
            cout << ">>>>>>>> Child cannot accept more jobs" << endl;
            pthread_cond_wait(itr->second, &worker_mutex);  // we simultaneously unlock the mutex and start waiting on the signal, that will be produced by a reader on the first "done"
            cout << ">>>>>>>> Child ready to accept again" << endl;
        }   // upon receiving the signal we will lock the mutex again
        pthread_mutex_unlock(&worker_mutex); // we unlock it. other threads can pick up jobs
    }
    cout<<"Socket writer thread finished"<<endl;
    pthread_exit(nullptr);
}


void *socket_listen_thread(void *par) {
    struct sockaddr_in serv_addr{};
    int sockfd;
    sockfd = socket(AF_INET, SOCK_STREAM, 0);
    if (sockfd < 0) {
        cout << "ERROR opening socket" << endl;
        throw 1;
    }
    int enable = 1;
    if (setsockopt(sockfd, SOL_SOCKET, SO_REUSEADDR, &enable, sizeof(int)) < 0) {
        cout << "ERROR setting reuse" << endl;
        throw 1;
    }

    bzero((char *) &serv_addr, sizeof(serv_addr));
    serv_addr.sin_family = AF_INET;
    serv_addr.sin_addr.s_addr = INADDR_ANY;
    serv_addr.sin_port = htons(common::port);

    if (bind(sockfd, (struct sockaddr *) &serv_addr, sizeof(serv_addr)) < 0) {
        cout << "ERROR on binding port " << common::port << ", we won't be accepting child connections!" << endl;
        return nullptr;
    }
    listen(sockfd, 5);

    struct sockaddr_in cli_addr[MAX_SOCKET_THREADS];
    socklen_t clilen[MAX_SOCKET_THREADS];
    int newsockfd[MAX_SOCKET_THREADS];
    pthread_t socket_writer[MAX_SOCKET_THREADS];
    pthread_t socket_reader[MAX_SOCKET_THREADS];
    pthread_cond_t socket_signals[MAX_SOCKET_THREADS];

    int current_node = 0;

    while (true) {
        clilen[current_node] = sizeof(cli_addr[current_node]);
        newsockfd[current_node] = accept(sockfd, (struct sockaddr *) cli_addr + current_node, clilen + current_node);
        if (newsockfd[current_node] < 0) {
            cout << "ERROR on accept" << endl;
            throw 1;
        }

        char buffer[256];
        bzero(buffer, 256);
        if (!read(newsockfd[current_node], buffer, 255)) {
            cout << "ERROR on read" << endl;
            throw 1;
        }

        if (!strcmp(buffer, "Stop")) {
            break;
        } else if (strcmp(buffer, "FIRE!!!") != 0) {
            cout << "!!!!Unexpected greeting from the worker, waiting for FIRE!!!" << endl;
            cout << "Greeting was " << buffer << endl;
            break;
        }
        set<int> temp_set;
        remote_tasks.emplace(newsockfd[current_node], temp_set);
        remote_signals.emplace(newsockfd[current_node], socket_signals + current_node);

        pthread_create(socket_writer + current_node, nullptr, socket_writer_thread, (void *) (newsockfd + current_node));
        pthread_create(socket_reader + current_node, nullptr, socket_reader_thread, (void *) (newsockfd + current_node));
        ++current_node;
    }
    close(newsockfd[current_node]);

    for (int i = 0; i != current_node; ++i) {
        sem_post(worker_sem);   // for socket_worker to stop
    }

    for (int i = 0; i != current_node; ++i) {
        pthread_join(socket_writer[i], nullptr);
        pthread_join(socket_reader[i], nullptr);
    }

    for (int i = 0; i != current_node; ++i) {
        close(newsockfd[i]);
    }
    close(sockfd);
    return nullptr;
}


void *master_receiver_thread(void *par) {   // child reads from parent
    int sockfd = *((int *) par);
    while (true) {
        char buffer[256];
        bzero(buffer, 256);
        char *pos = buffer;
        while (true) {
            if (!read(sockfd, pos, 1)) {
                cout << "Connection with master lost"<<endl;
                sprintf(buffer,"%s","0");
                break;
            };
            if (*pos == '\n') {
                *pos = '\0';
                break;
            }
            ++pos;
        }
        int current_sector;
        s2i(buffer, current_sector);
        if (current_sector == 0) {
            cout << "Stopping remote worker" << endl;
            cout << "Received message: " << buffer << endl;
            break;
        }
        cout << "Remote worker received sector " << current_sector << endl;

        // each time we receive something from the socket, we put it as a task for the worker
        pthread_mutex_lock(&worker_mutex);
        worker_tasks.push_back(current_sector);
        pthread_mutex_unlock(&worker_mutex);
        sem_post(worker_sem);
    }
    if (common::remote_worker) {
        pthread_mutex_lock(&worker_mutex);
        remote_done_sectors.push_back(0);
        pthread_mutex_unlock(&worker_mutex);
    }

    worker_stop = true;
    sem_post(worker_done_sem);  // to get the master thread out of the cycle
    pthread_exit(nullptr);
}

void work_with_master() {
    int pid = (int) getpid();
    char sname[128];
    char rname[128];
    sprintf(sname, "%s:FIRE_w%d", common::username, pid);
    worker_sem = sem_open(sname, O_CREAT | O_EXCL, 0666, 0);
    sprintf(rname, "%s:FIRE_d%d", common::username, pid);
    worker_done_sem = sem_open(rname, O_CREAT | O_EXCL, 0666, 0);

    int just_i[MAX_THREADS];

    // we open the child threads like in evaluate
    for (unsigned int i = 0; i != common::threads_number; ++i) {
        just_i[i] = i;
    }
    for (unsigned int i = 0; i != common::threads_number; ++i) {
        pthread_create(worker + i, nullptr, worker_thread, (void *) (just_i + i));
    }

    // connect to master process at another node
    int sockfd;
    struct sockaddr_in serv_addr{};

    sockfd = socket(AF_INET, SOCK_STREAM, 0);
    if (sockfd < 0) {
        cout << "ERROR opening socket" << endl;
        throw 1;
    }

    string filename;
    if (common::cpath != "") {
        filename = common::cpath + "IP";
    } else {
        filename = common::path + "IP";
    }

    string fbuffer;
    while (true) {
        FILE *file = fopen(filename.c_str(), "r");
        if (file) {
            fclose(file);
            ifstream src(filename.c_str(), ios::binary);
            getline(src, fbuffer);
            int result = inet_pton(AF_INET, fbuffer.c_str(), &serv_addr.sin_addr);
            if (result == 1) {
                break;
            } else {
                cout << "Incorrect IP" << endl;
            }
        } else {
            cout << "Waiting for IP file" << endl;
        }
        sleep(1);
    }
    cout << "Read from IP file: " << fbuffer << endl;

    serv_addr.sin_family = AF_INET;
    serv_addr.sin_port = htons(common::port);

    while (connect(sockfd, (struct sockaddr *) &serv_addr, sizeof(serv_addr)) < 0) {
        cout << "Waiting for connection" << endl;
        sleep(1);
    }

    // create a thread for receiving tasks from master
    pthread_t master_receiver;
    pthread_create(&master_receiver, nullptr, master_receiver_thread, (void *) &sockfd);

    char buffer[256];
    bzero(buffer, sizeof(buffer));
    sprintf(buffer, "FIRE!!!");
    ssize_t n = write(sockfd, buffer, 8);
    if (n!=8) {
        cout<< "Cannot start connection" <<endl;
        throw 1;
    }
    while (true) {
        cout << "Waiting..." << endl;
        sem_wait(worker_done_sem);  // we wait while the worker says it's done

        pthread_mutex_lock(&worker_mutex); // we lock the mutex to work with the list
        int test_sector = *(remote_done_sectors.begin()); // fill the list of done sectors for the remote
        remote_done_sectors.pop_front();
        pthread_mutex_unlock(&worker_mutex); // we unlock it. other threads can pick up jobs

        cout << "Going to send done " << test_sector << " to parent" << endl;
        sprintf(buffer, "%d\n", test_sector);    // and send it to the master node; even at the end to stop the master
        n = write(sockfd, buffer, strlen(buffer));
        cout << "Sent done to parent" << endl;

        if (worker_stop) {
            break;
        }
    }

    // close the receiver thread
    pthread_join(master_receiver, nullptr);

    // we close the child worker threads
    for (unsigned int i = 0; i != common::threads_number; ++i) {
        sem_post(worker_sem);
    }
    for (unsigned int i = 0; i != common::threads_number; ++i) {
        pthread_join(worker[i], nullptr);
    }
    sem_unlink(sname);
    sem_unlink(rname);
}


// main evaluation routine
void Evaluate() {
    common::eqs_max = 0;

    if (common::port != 0) {
        pthread_create(&common::socket_listen, nullptr, socket_listen_thread, (void *) nullptr);
    }

    int pid = (int) getpid();
    char sname[128];
    char rname[128];
    sprintf(sname, "%s:FIRE_w%d", common::username, pid);
    worker_sem = sem_open(sname, O_CREAT | O_EXCL, 0666, 0);
    sprintf(rname, "%s:FIRE_d%d", common::username, pid);
    worker_done_sem = sem_open(rname, O_CREAT | O_EXCL, 0666, 0);

    int just_i[MAX_THREADS];
    for (unsigned int i = 0; i != common::threads_number; ++i) {
        just_i[i] = i;
    }
    for (unsigned int i = 0; i != common::threads_number; ++i) {
        pthread_create(worker + i, nullptr, worker_thread, (void *) (just_i + i));
    }
    int last_level = common::max_level;

    timeval start_time{}, subst_time{}, stop_time{};
    gettimeofday(&start_time, nullptr);

    // forward reduction level by level
    while (last_level >= common::abs_min_level) {
        int inlsectors = 1;
        while (inlsectors != -1) {
            bool inlsectorsbool = (inlsectors == 0);
            inlsectors--;

            // list of sectors of this level
            set<unsigned short> sector_set_this_level;
            set<unsigned short>::reverse_iterator sector_set_this_level_itr;
            for (unsigned short test_sector = 2; test_sector <= common::max_sector; ++test_sector) {
                vector<t_index> ssector = common::ssectors[test_sector];

                unsigned short current_level = static_cast<unsigned short>(std::count_if(ssector.begin(), ssector.end(),
                        [&](const t_index &elem) {
                            return elem == 1;
                        }));
                if ((inlsectorsbool == in_lsectors(test_sector)) && (current_level == last_level) &&
                    database_exists(test_sector)) {
                    sector_set_this_level.insert(test_sector);
                }
            }

            if (!common::silent) {
                cout << "STARTING LEVEL " << last_level << "." << inlsectors + 1 << endl;
            }

            pthread_mutex_lock(&worker_mutex);
            for (sector_set_this_level_itr = sector_set_this_level.rbegin();
                 sector_set_this_level_itr != sector_set_this_level.rend(); ++sector_set_this_level_itr) {
                worker_tasks.push_back(*sector_set_this_level_itr);  // we created the list of jobs
            }
            pthread_mutex_unlock(&worker_mutex);

            for (sector_set_this_level_itr = sector_set_this_level.rbegin(); sector_set_this_level_itr != sector_set_this_level.rend(); ++sector_set_this_level_itr) {
                sem_post(worker_sem); // we told the workers they can start
            }

            for (sector_set_this_level_itr = sector_set_this_level.rbegin(); sector_set_this_level_itr != sector_set_this_level.rend(); ++sector_set_this_level_itr) {
                sem_wait(worker_done_sem); // we need to wait until all are ready
            }

            // here we will be writing the integral requests into lower sector databases
            map<unsigned short, set<point> > needed_lower;

            // let's estimate memory usage during level
            uint64_t vsi[1024];
            uint64_t rss[1024];
            size_t count = 0;

            for (sector_set_this_level_itr = sector_set_this_level.rbegin(); sector_set_this_level_itr != sector_set_this_level.rend(); ++sector_set_this_level_itr) {
                unsigned short test_sector = (*sector_set_this_level_itr);

                // first we need the needed list from each higher level database and add it to the map
                if (common::wrap_databases) {
                    database_to_file_or_back(test_sector, false);
                }
                open_database(common::points + test_sector, common::msiz, test_sector);

                // we want to read out the original entry;
                int64_t new_size = kcdbincrint(common::points[test_sector], "lower_size", 10, 0, INT64_MIN);

                if (new_size > 0) {
                    auto *points = (point *) malloc(sizeof(point) * new_size);
                    if (!kcdbgetbuf(common::points[test_sector], "lower", 5, (char *) points, new_size * sizeof(point))) {
                        cerr << "Can't read" << endl;
                        throw 1;
                    }
                    for (int i = 0; i != new_size; ++i) {
                        add_needed(needed_lower, points[i]);
                    }
                    free(points);
                }

                common::eqs_max += kcdbincrint(common::points[test_sector], "eqs_max", 7, 0, INT64_MIN);
                common::eqs_total += kcdbincrint(common::points[test_sector], "eqs_tot", 7, 0, INT64_MIN);
                vsi[count] = 0;
                rss[count] = 0;
                vsi[count] += kcdbincrint(common::points[test_sector], "mem_vsi", 7, 0, INT64_MIN);
                rss[count] += kcdbincrint(common::points[test_sector], "mem_rss", 7, 0, INT64_MIN);
                ++count;

                close_database(common::points + test_sector, test_sector);
                if (common::wrap_databases) {
                    database_to_file_or_back(test_sector, true);
                }
            }

            qsort(vsi, count, sizeof(uint64_t),
                  [](const void *p1, const void *p2) -> int { return *static_cast<const uint64_t *>(p1) - *static_cast<const uint64_t *>(p2); });
            qsort(rss, count, sizeof(uint64_t),
                  [](const void *p1, const void *p2) -> int { return *static_cast<const uint64_t *>(p1) - *static_cast<const uint64_t *>(p2); });

            uint64_t vsi_tot = 0;
            uint64_t rss_tot = 0;

            for (size_t i = ((count < common::threads_number) ? 0 : (count - common::threads_number)); i != count; ++i) {
                vsi_tot += vsi[i];
                rss_tot += rss[i];
            }

            for (const auto &sector : needed_lower) {
                // now we go through all sectors and fill the lower-level databases with required input
                if (common::wrap_databases) {
                    database_to_file_or_back(sector.first, false);
                }
                open_database(common::points + sector.first, common::msiz, sector.first);

                vector<pair<point, COEFF> > t;
                for (const auto &pnt : sector.second) {
                    p_set(pnt, t, 2 * last_level + inlsectors + 1);
                }
                close_database(common::points + sector.first, sector.first);

                if (common::wrap_databases) {
                    database_to_file_or_back(sector.first, true);
                }
                if (common::cpath != "") {
                    copy_database(sector.first, false);
                }
            }
            if (count) {
                process_mem_usage(true);
                if (!common::silent) cout << "Memory by main thread (virtual|resident): ";
                print_memory(max_vsize, 0);
                if (!common::silent) cout << " | ";
                print_memory(max_rss, 1);
                if (!common::silent) cout << endl;
                if (!common::silent) {
                    cout << "Thread memory usage estimation (forward) by top " << common::threads_number
                         << " sectors (virtual|resident): ";
                }
                print_memory(vsi_tot, 0);
                if (!common::silent) cout << " | ";
                print_memory(rss_tot, 1);
                if (!common::silent) cout << endl;

                if (max_vsize > max_vsi_main) max_vsi_main = max_vsize;
                if (max_rss > max_rss_main)   max_rss_main = max_rss;
                if (vsi_tot > max_vsi_est)    max_vsi_est = vsi_tot;
                if (rss_tot > max_rss_est)    max_rss_est = rss_tot;
            }

            if (!common::silent) {
                cout << "FINISHED LEVEL " << last_level << "." << inlsectors + 1 << endl;
            }
        }
        last_level--;
    }

    gettimeofday(&subst_time, nullptr);

    if (common::sthreads_number != common::threads_number) {
        // stopping
        worker_stop = true;
        for (unsigned int i = 0; i != common::threads_number; ++i) {
            sem_post(worker_sem);
        }
        for (unsigned int i = 0; i != common::threads_number; ++i) {
            pthread_join(worker[i], nullptr);
        }
        worker_stop = false;

        // starting
        for (unsigned int i = 0; i != common::sthreads_number; ++i) {
            just_i[i] = i;
        }
        for (unsigned int i = 0; i != common::sthreads_number; ++i) {
            pthread_create(worker + i, nullptr, worker_thread, (void *) (just_i + i));
        }
    }

    // backward substitutions level by level
    if (not common::only_masters) {
        if (!common::cpath_on_substitutions) child_stop = true; // no storage on substitutions means no child communication
        while (last_level <= common::max_level) {
            int inlsectors = 0;
            while (inlsectors != 2) {
                bool inlsectorsbool = (inlsectors == 0);

                // list of sectors of this level
                set<unsigned short> sector_set_this_level;
                set<unsigned short>::iterator sector_set_this_level_itr;

                for (int i = common::abs_min_sector; i != common::max_sector + 1; i++) {
                    if (database_exists(i) && (positive_index(common::ssectors[i]) == last_level) && (in_lsectors(i) == inlsectorsbool)) {
                        sector_set_this_level.insert(i);
                    }
                }

                inlsectors++;
                if (sector_set_this_level.empty()) {
                    continue;
                }

                fflush(stdout);

                timeval start_timeP{}, stop_timeP{};
                gettimeofday(&start_timeP, nullptr);

                for (sector_set_this_level_itr = sector_set_this_level.begin(); sector_set_this_level_itr != sector_set_this_level.end(); ++sector_set_this_level_itr) {
                    unsigned short test_sector = *sector_set_this_level_itr;
                    if (common::wrap_databases) {
                        database_to_file_or_back(test_sector, false);
                    }
                    open_database(common::points + test_sector, common::msiz, test_sector);
                    __sync_fetch_and_add(&total_substituted, kcdbcount(common::points[test_sector]));
                    map<unsigned short, set<point> > needed_lower;

                    // here we read and fill needed_for for the current sector
                    int64_t new_size = kcdbincrint(common::points[test_sector], "lower_size", 10, 0, INT64_MIN);
                    if (new_size > 0) {
                        auto *points = (point *) malloc(sizeof(point) * new_size);
                        if (!kcdbgetbuf(common::points[test_sector], "lower", 5, (char *) points, new_size * sizeof(point))) {
                            cerr << "Can't read" << endl;
                            throw 1;
                        }
                        for (int i = 0; i != new_size; ++i) {
                            needed_for[test_sector].insert(points[i].s_number());
                            add_needed(needed_lower, points[i]);
                        }
                        free(points);
                    }

                    // we are moving entries from lower database to higher
                    for (const auto &sector : needed_lower) {
                        if (common::wrap_databases) {
                            database_to_file_or_back(sector.first, false);
                        }
                        open_database(common::points + sector.first, common::msiz, sector.first);
                        total_size += realsize(common::points[test_sector]);
                        for (const auto &p : sector.second) {
                            size_t size;
                            char *res = kcdbget(common::points[sector.first], (const char *) &p, sizeof(point), &size);
                            if (res == nullptr) {
                                cerr << "Error on point transfer: " << p.s_number() << p
                                     << ((string) kcdbemsg(common::points[sector.first])) << endl;
                                throw 1;
                            }
                            if (!kcdbset(common::points[test_sector], (const char *) &p, sizeof(point), res, size)) {
                                cerr << "Can't write on point transfer" << endl;
                                throw 1;
                            }
                            kcfree(res);
                        }
                        close_database(common::points + sector.first, sector.first);
                        if (common::wrap_databases) {
                            database_to_file_or_back(sector.first, true);
                        }
                    }
                    close_database(common::points + test_sector, test_sector);
                    if (common::wrap_databases) {
                        database_to_file_or_back(test_sector, true);
                    }
                    if (common::cpath != "") {
                        if (common::cpath_on_substitutions) copy_database(test_sector, false);
                    }
                }

                gettimeofday(&stop_timeP, nullptr);

                if (!common::silent) {
                    cout << "Copying results from lower sectors";
                    cout << ": " << ((stop_timeP.tv_sec - start_timeP.tv_sec) +
                                     (double) (stop_timeP.tv_usec - start_timeP.tv_usec) / 1000000.0) << " seconds."
                         << endl;
                }

                pthread_mutex_lock(&worker_mutex);
                for (sector_set_this_level_itr = sector_set_this_level.begin(); sector_set_this_level_itr != sector_set_this_level.end(); ++sector_set_this_level_itr) {
                    worker_tasks.push_back(-(*sector_set_this_level_itr));  // we created the list of jobs
                }
                pthread_mutex_unlock(&worker_mutex);

                for (sector_set_this_level_itr = sector_set_this_level.begin(); sector_set_this_level_itr != sector_set_this_level.end(); ++sector_set_this_level_itr) {
                    sem_post(worker_sem); // we told the workers they can start
                }

                for (sector_set_this_level_itr = sector_set_this_level.begin(); sector_set_this_level_itr != sector_set_this_level.end(); ++sector_set_this_level_itr) {
                    sem_wait(worker_done_sem); // we need to wait until all are ready
                }

                if (inlsectorsbool) {
                    if (!common::silent) cout << "STARTING HIGHER SECTORS OF SAME LEVEL" << endl;
                }

            }

            if (!common::silent) {
                cout << "FINISHED LEVEL " << last_level << endl;
            }
            process_mem_usage();
            last_level++;
        }

        if (!common::silent) {
            cout << "Totally substituted " << total_substituted << " points" << endl;
        }
    }  // if making substitutions

    gettimeofday(&stop_time, nullptr);
    double thread_time_here = (round(common::thread_time / 1000)) / 1000;

    cout << "STATISTICS" << endl;
    cout << "Total time: "
         << ((stop_time.tv_sec - start_time.tv_sec) + (double) (stop_time.tv_usec - start_time.tv_usec) / 1000000.0)
         << endl;
    cout << "Substitution time: "
         << ((stop_time.tv_sec - subst_time.tv_sec) + (double) (stop_time.tv_usec - subst_time.tv_usec) / 1000000.0)
         << endl;
    cout << "Thread time: " << thread_time_here << endl;
    cout << "Eqs (total/used): " << common::eqs_total << " | " << common::eqs_max << endl;
    cout << "Maximal memory by the main process (virtual|resident): ";
    print_memory(max_vsi_main, 0, -1);
    cout << " | ";
    print_memory(max_rss_main, 1, -1);
    cout << endl;
    cout << "Thread memory usage estimation by top " << common::sthreads_number << " sectors (virtual|resident): ";
    print_memory(max_vsi_est, 0, -1);
    cout << " | ";
    print_memory(max_rss_est, 1, -1);
    cout << endl;

    if (!common::memory_db) {
        cout << "Maximum total size of databases: " << GBsize(total_size) << endl;
    }

    child_stop = true;
    worker_stop = true;
    for (unsigned int i = 0; i != common::sthreads_number; ++i) {
        sem_post(worker_sem);
    }
    for (unsigned int i = 0; i != common::sthreads_number; ++i) {
        pthread_join(worker[i], nullptr);
    }

    sem_unlink(sname);
    sem_unlink(rname);
}

bool express_and_pass_back(map<point, vector<pair<point, COEFF> >, indirect_more, ALLOCATOR1 > &to_test,
                           const unsigned short sector, const unsigned int thread_number) {
    bool has_high = false;
    auto ritr = to_test.rbegin();
    for (auto itr = to_test.begin(); itr != to_test.end();) {
        const point &p = itr->first;
        if ((p.s_number() != sector) || (p.virt())) {
            ritr = map<point, vector<pair<point, COEFF> >, indirect_more, ALLOCATOR1 >::reverse_iterator(itr);
            break;
        }
        p_get(p, itr->second, sector);
        if (!itr->second.empty()) {
            auto insert_itr = itr;
            vector<pair<point, COEFF> >::const_reverse_iterator mitr = itr->second.rbegin(); // the highest, that will be skipped
            for (++mitr; mitr != itr->second.rend(); ++mitr) {
                // last is equal to p. not to check it all the time
                if ((mitr->first.s_number() == sector) && (!mitr->first.virt())) {
                    vector<pair<point, COEFF> > v;
                    insert_itr = to_test.insert(insert_itr, make_pair(mitr->first, v)); // we keep moving to lower entries, they will come later
                } else {
                    break; // as soon as we see something out of the sector, there is no need to search more
                }
            }
            ++itr;
        } else {
            has_high = true;
            // it's been an empty table, but we don't change anything, it will be skipped on the back pass
            ++itr;
        }
    }

    if (!has_high) {
        return false;
    }

    //pass_back
    for (auto itr = ritr; itr != to_test.rend(); ++itr) {
        vector<pair<point, COEFF> > &terms = itr->second;
        if (!terms.empty()) {
            apply_table(terms, common::one_pass_mode != USING_ONE_PASS_FOLDER, true, sector, 0, thread_number, false);
        }
    }
    return true;
}


// the whole list of integrals "recursively" obtained by table forward pass from a given integral
set<point, indirect_more>::reverse_iterator
expressed_by(set<point, indirect_more> &to_test, const set<point> &no, unsigned short sector_number, bool *has_high) {
    //returns a return iterator from where to start substitutions
    if (has_high != nullptr) {
        *has_high = false;
    }
    for (auto itr = to_test.begin(); itr != to_test.end(); ) {
        point p = *itr;
        if ((p.s_number() != sector_number) || (p.virt() && (has_high != nullptr))) {
            return set<point, indirect_more>::reverse_iterator(itr);
        }
        vector<point> monoms = p_get_monoms(p, sector_number);
        if (!monoms.empty()) {
            auto last = monoms.end();
            last--;
            for (auto mitr = monoms.begin(); mitr != last; ++mitr) {
                // last is equal to p. not to check it all the time
                if ((mitr->s_number() == sector_number) && ((!mitr->virt()) || (has_high == nullptr))) {
                    to_test.insert(itr, (*mitr));
                }
            }
            ++itr;
        } else {
            if (no.find(p) == no.end()) {
                if (has_high != nullptr) {
                    *has_high = true;
                }
            }
            to_test.erase(itr++);
        }
    }
    return to_test.rbegin();
}

#ifdef PRIME
//adding a vector to list
void add_to(list<pair<point, COEFF>, ALLOCATOR2 > &terms1, const vector<pair<point, COEFF> > &terms2, const COEFF &coeff, bool skip_last) {
    auto eq2end = terms2.end();
    if (skip_last) {
        eq2end--;
    }
    auto itr1 = terms1.begin();
    auto itr2 = terms2.begin();
    while (itr2 != eq2end) {
        if ((itr1 != terms1.end()) && (itr1->first < itr2->first)) { // first equation only. just adding to result
            ++itr1;
        } else if ((itr1 == terms1.end()) || (itr2->first < itr1->first)) { // second equation only. have to multiply
            uint128_t nB = itr2->second.n;
            nB *= (uint128_t) coeff.n;
            nB %= common::prime;
            if (nB) {
                COEFF c;
                c.n = nB;
                itr1 = terms1.emplace(itr1, make_pair(itr2->first, c));
                ++itr1;
            }
            ++itr2;
        } else { // both equations. have to multiply and add
            uint128_t num1, num2;
            num1 = itr1->second.n;
            num2 = itr2->second.n;
            num2 *= (uint128_t) coeff.n;
            num1 += num2;
            num1 %= common::prime;
            if (num1) {
                itr1->second.n = num1;
                ++itr1;
            } else {
                itr1 = terms1.erase(itr1);
            }
            ++itr2;
        }
    }
}
#else
// adds an equation to another one
void add(const vector<pair<point, COEFF> > &terms1, const vector<pair<point, COEFF> > &terms2,
         vector<pair<point, COEFF> > &rterms, const COEFF &coeff, bool skip_last, bool kira_norm) {
    rterms.reserve(terms1.size() + terms2.size());
    rterms.clear();

    auto eq2end = terms2.end();
    if (skip_last) {
        eq2end--;
    }
    vector<pair<point, COEFF> >::const_iterator itr1;
    vector<pair<point, COEFF> >::const_iterator itr2;
    itr1 = terms1.begin();
    itr2 = terms2.begin();
    while (itr2 != eq2end) {
        if ((itr1 != terms1.end()) && (itr1->first < itr2->first)) { // first equation only. just adding to result
            rterms.emplace_back(*itr1);
            ++itr1;
        } else if ((itr1 == terms1.end()) || (itr2->first < itr1->first)) { // second equation only. have to multiply
            string s;
            s += coeff.s;
            s += "*(";
            s += itr2->second.s;
            s += ")";
            COEFF c;
            c.s = s;
            rterms.emplace_back(make_pair(itr2->first, c));
            ++itr2;
        } else { // both equations. have to multiply and add
            string s;
            s += itr1->second.s;
            if (kira_norm) {
                s += "|"; // separator instead of addition
            }
            else {
                s += "+";
            }
            s += coeff.s;
            s += "*(";
            s += itr2->second.s;
            s += ")";
            COEFF c;
            c.s = s;
            rterms.emplace_back(make_pair(itr2->first, c));
            ++itr1;
            ++itr2;
        }
    }

    while (itr1 != terms1.end()) {
        rterms.emplace_back(*itr1);
        ++itr1;
    }
}
#endif

// this is a substitution of lower table values into a given table expression
bool apply_table(const vector<pair<point, COEFF> > &terms, bool forward_mode, bool fixed_last,
                 unsigned short fixed_database_sector, unsigned short sector_level, unsigned int thread_number,
                 bool kira_norm) {

    bool changed = false;
    auto end = terms.cend();
    if (fixed_last) {
        --end;
    }
#ifdef PRIME
    list<pair<point, COEFF>, ALLOCATOR2 > result;
    for (auto itr = terms.cbegin(); itr != end; ++itr) {
        const point &p = itr->first;
        if (((forward_mode) && ((p.s_number() < fixed_database_sector) || p.virt())) || (p.s_number() == 1)) {
            result.emplace_back(*itr);
        } else {
            vector<pair<point, COEFF> > terms2;
            p_get(p, terms2, fixed_database_sector);
            if (terms2.empty()) {
                result.emplace_back(*itr);  // we just put the monomial at the end with no substitution
            } else {
                changed = true;
                uint128_t num, denum;
                num = itr->second.n;
                denum = terms2.back().second.n;
                num = common::prime - num;
                denum = mul_inv(denum, common::prime);
                num = (num * denum) % common::prime;
                COEFF c;
                c.n = num;
                add_to(result, terms2, c, true); // we add the second expression with the last term killed
            }
        }
    }
    if (fixed_last) {
        result.push_back(terms.back());
    }

    if (!changed) {
        if (!fixed_last) {
            // means that it is a pure equation that should be checked for having at lease something over the corner and set
            point &after = result.back().first;
            if ((after.s_number() >= fixed_database_sector) && (!after.virt())) {
                p_set(after, result, 2 * sector_level, fixed_database_sector);  // p_set_list
                return true;
            }
        }
        return false;
    }

    if (forward_mode) {
        if ((result.back().first.s_number() == fixed_database_sector) && (!(result.back().first.virt()))) {
            split(result, fixed_database_sector);      // split should work with a list
            return true;
        } else return false;
    } else {
        if (result.back().first.s_number() == fixed_database_sector) {
            p_set(result.back().first, result, 2 * sector_level, fixed_database_sector);
            return true;
        } else return false;
    }
#else
    vector<pair<point, COEFF> > rterms1;
    rterms1.reserve(terms.size());
    bool first = true;
    vector<pair<point, COEFF> > rterms2;
    for (auto itr = terms.cbegin(); itr != end; ++itr) {
        const point &p = itr->first;
        if (((forward_mode) && ((p.s_number() < fixed_database_sector) || p.virt())) || (p.s_number() == 1)) {
            if (first) {
                rterms1.push_back(*itr);
            } else {
                rterms2.push_back(*itr);
            }
        } else {
            vector<pair<point, COEFF> > terms2;
            p_get(p, terms2, fixed_database_sector);
            if (terms2.empty()) {
                if (first) {
                    rterms1.push_back(*itr);
                } else {
                    rterms2.push_back(*itr);
                }
            } else {
                changed = true;
                COEFF c;
                c.s = "-(" + itr->second.s + ")/(" + terms2.back().second.s + ")";
                if (first) {
                    add(rterms1, terms2, rterms2, c, true, kira_norm);
                    first = false;
                } else {
                    add(rterms2, terms2, rterms1, c, true, kira_norm);
                    first = true;
                }
            }
        }
    }

    if (fixed_last) {
        if (first) {
            rterms1.push_back(terms.back());
        } else {
            rterms2.push_back(terms.back());
        }
    }

    vector<pair<point, COEFF> > *rterms_p;
    if (first) {
        rterms_p = &rterms1;
    } else {
        rterms_p = &rterms2;
    }

    vector<pair<point, COEFF> > &rterms = *rterms_p;

    if (rterms.empty()) return false;

    if (!changed) {
        if (!fixed_last) {
            // means that it is a pure equation that should be checked for having at lease something over the corner and set
            point &after = rterms.back().first;
            if ((after.s_number() >= fixed_database_sector) && (!after.virt())) {
                p_set(after, rterms, 2 * sector_level, fixed_database_sector);
                return true;
            }
        }
        return false;
    }

    if (kira_norm) {
        normalize_k(rterms, thread_number);
    } else {
        normalize(rterms, thread_number);
    }

    if (rterms.empty()) return false;

    if (forward_mode) {
        if ((rterms.back().first.s_number() == fixed_database_sector) && (!(rterms.back().first.virt()))) {
            split(rterms, fixed_database_sector); // classical split with vectors
            return true;
        } else return false;
    } else {
        //cout<<rterms.back().first<<endl;
        if (rterms.back().first.s_number() == fixed_database_sector) {
            p_set(rterms.back().first, rterms, 2 * sector_level, fixed_database_sector);
            return true;
        } else {
            // this should not happen in case hints are used, and they are really recommended
            /*
            cout<<"--------"<<endl;
            for (const auto &term : rterms) {
                cout<<term.second.s << " | "<<term.first<<" ("<<term.first.s_number()<<")"<<endl;
            }
            cout<<"--------"<<endl;
            */
            //p_set(rterms.back().first, rterms, 2 * sector_level, fixed_database_sector);
            return false;
        }
    }
#endif
return false; // should not get here
}

// this is a substitution of lower table values into a given table expression
bool substitute_table(vector<pair<point, COEFF> > &terms, unsigned short fixed_database_sector, unsigned short sector_level, unsigned int thread_number) {

#ifndef PRIME
    bool changed = false;
    vector<pair<point, COEFF> > rterms1;
    rterms1.reserve(terms.size());
    bool first = true;
    vector<pair<point, COEFF> > rterms2;
    for (auto itr = terms.cbegin(); itr != terms.cend(); ++itr) {
        const point &p = itr->first;
        if (p.s_number() == 1) {
            if (first) {
                rterms1.push_back(*itr);
            } else {
                rterms2.push_back(*itr);
            }
        } else {
            vector<pair<point, COEFF> > terms2;
            p_get(p, terms2, fixed_database_sector);
            if (terms2.empty()) {
                if (first) {
                    rterms1.push_back(*itr);
                } else {
                    rterms2.push_back(*itr);
                }
            } else {
                changed = true;
                COEFF c;
                c.s = "-(" + itr->second.s + ")/(" + terms2.back().second.s + ")";
                if (first) {
                    add(rterms1, terms2, rterms2, c, true, false);
                    first = false;
                } else {
                    add(rterms2, terms2, rterms1, c, true, false);
                    first = true;
                }
            }
        }
    }

    vector<pair<point, COEFF> > *rterms_p;
    if (first) {
        rterms_p = &rterms1;
    } else {
        rterms_p = &rterms2;
    }

    vector<pair<point, COEFF> > &rterms = *rterms_p;

    if (rterms.empty()) return false;

    if (!changed) {
        return false;
    }

    normalize(rterms, thread_number);
    if (rterms.empty()) return false;

    if (rterms.back().first.s_number() == fixed_database_sector) {
        terms = rterms;
        return true;
    }

#endif
    return false;

}



/* this is a backward reduction stage, either for a single integral, or after the whole reduction
* only substitutions are made but they have to be done from lowest integrals upwards
*/
void pass_back(const set<point, indirect_more> &cur_set, set<point, indirect_more>::const_reverse_iterator ritr,
               unsigned short fixed_database_sector) {
    for (auto itr = ritr; itr != cur_set.rend(); ++itr) {
        point p = *itr;
        vector<pair<point, COEFF> > terms;
        p_get(p, terms, fixed_database_sector);
        if (!terms.empty()) {
            apply_table(terms, false, true, fixed_database_sector, 0, 0, common::ksub);  // backward reduction with 0 as sector and 0 as thread_number
        }
    }
}


/* that's a very important function creating tail masking and virtual integrals
* the table expression for an integral is split into two parts -
* the terms corresponding to the same sector and lower terms, the tail;
* a new virtual integral is introduces ans its table is set to be equal to the tail
* the tail in the original expression is replaced by this new integral
*/
#ifdef PRIME
void split(list<pair<point, COEFF>, ALLOCATOR2 > &terms, unsigned short sector_number)
#else
void split(vector<pair<point, COEFF> > &terms, unsigned short sector_number)
#endif
{
    if (terms.empty()) return;
    auto itr = terms.begin();
    size_t size = 0;
    while ((itr->first.s_number() < sector_number) || ((itr->first.virt()))) {
        ++itr;
        ++size;
    }
    if ((itr != terms.begin()) && (itr != terms.end())) {
        // once I tries to remove the splitting in case of size==1
        // but it degrades performance in some cases
        // so do not touch this!

        // starting the split
        uint64_t virts_temp = __sync_fetch_and_add_8(&virts_number, 1);
        // virts_temp gets the old value, then virts_number gets increased

        point p(common::ssectors[sector_number], virts_temp); // virtual

        pair<point, COEFF> save = *itr;
        // the pair at itr position is saved, then used to temporarily store the pair with the new virtual definition

        COEFF c;
#ifdef PRIME
        c.n = common::prime - 1;
#else
        c.s = "-1";
#endif
        *itr = make_pair(p, c);
        ++itr;
#ifdef PRIME
        p_set<list<pair<point, COEFF>, ALLOCATOR2 >::const_iterator>(p, size + 1, terms.begin(), itr, 2 *
                                                                                                      positive_index(
                                                                                                              common::ssectors[sector_number]),
                                                                     0);  // split won't happen in symmetries sector
#else
        p_set<vector<pair<point, COEFF> >::const_iterator>(p, size + 1, terms.begin(), itr,
                                                           2 * positive_index(common::ssectors[sector_number]),
                                                           0);  // split won't happen in symmetries sector
#endif

        --itr;
        *itr = save; // returning the original pair
        --itr;
#ifdef PRIME
        c.n = 1;
#else
        c.s = "1";
#endif
        *itr = make_pair(p, c);

#ifdef PRIME
        p_set<list<pair<point, COEFF>, ALLOCATOR2 >::const_iterator>(terms.back().first, terms.size() - size + 1, itr,
                                                                     terms.end(), 2 * positive_index(
                        common::ssectors[sector_number]), 0);  // split won't happen in symmetries sector
#else
        p_set<vector<pair<point, COEFF> >::const_iterator>(terms.back().first, terms.size() - size + 1, itr,
                                                           terms.end(),
                                                           2 * positive_index(common::ssectors[sector_number]),
                                                           0);  // split won't happen in symmetries sector
#endif
    } else
        p_set(terms.back().first, terms, 2 * positive_index(common::ssectors[sector_number]), 0);  // split won't happen in symmetries sector
}


inline string mem_symbol(int power_level) {
    switch (power_level) {
        case 0:
            return "b";
            break;
        case 1:
            return "Kb";
            break;
        case 2:
            return "Mb";
            break;
        default:
            return "Gb";
            break;
    }
}

// silent == 1 means force silent
// silent == 0 means default: use common::silent
// silent == -1 means force non-silent
void print_memory(__uint64_t mem, int power_level, int silent) {
    if (silent == 1) return;
    if ((silent == 0) && common::silent) return;

    if ((mem < 64) || (power_level == 3)) {
        cout << mem << mem_symbol(power_level);
    } else if (mem < 64 * 1024) {
        cout << setprecision(4) << (mem / 1024.) << setprecision(6) << mem_symbol(power_level + 1);
    } else {
        print_memory(mem / 1024, power_level + 1, silent);
    }
}


// unix way to read out memory usage
void process_mem_usage(bool silent) {
    using std::ios_base;
    using std::ifstream;
    using std::string;

    //  vm_usage     = 0.0;
    //  resident_set = 0.0;

    // 'file' stat seems to give the most reliable results
    //
    ifstream stat_stream("/proc/self/stat", ios_base::in);

    // dummy vars for leading entries in stat that we don't care about
    //
    string pid, comm, state, ppid, pgrp, session, tty_nr;
    string tpgid, flags, minflt, cminflt, majflt, cmajflt;
    string utime, stime, cutime, cstime, priority, nice;
    string O, itrealvalue, starttime;

    // the two fields we want
    //
    __uint64_t vsize;
    __int64_t rss;

    stat_stream >> pid >> comm >> state >> ppid >> pgrp >> session >> tty_nr
                >> tpgid >> flags >> minflt >> cminflt >> majflt >> cmajflt
                >> utime >> stime >> cutime >> cstime >> priority >> nice
                >> O >> itrealvalue >> starttime >> vsize >> rss; // don't care about the rest

    __int32_t page_size_kb = sysconf(_SC_PAGE_SIZE) / 1024; // in case x86-64 is configured to use 2MB pages
    rss *= page_size_kb;

    __uint64_t urss = rss;

    if ((!silent) && (!common::silent)) {
        cout << "Memory (virtual|resident): ";
        print_memory(vsize, 0);
        cout << " | ";
        print_memory(rss, 1);
        cout << endl;
    }

    if (vsize > max_vsize) max_vsize = vsize;
    if (urss > max_rss) max_rss = urss;
    //   vm_usage     = vsize / 1024.0;
    //   resident_set = rss * page_size_kb;
}


bool sort_pair_point_coeff_by_point(const pair<point, COEFF> &lhs, const pair<point, COEFF> &rhs) {
    return lhs.first < rhs.first;
}

vector<pair<point, COEFF> > group_equal_in_sorted(const vector<pair<point, COEFF> > &mon) {
    vector<pair<point, COEFF> > terms;
    terms.reserve(mon.size());
    for (auto read = mon.begin(); read != mon.end(); ++read) {
        // there is already a check here for equal points due to symmetries
        COEFF c = read->second;
        auto read2 = read;
        read2++;
        while ((read2 != mon.end()) && (read2->first == read->first)) {
#ifdef PRIME
            uint128_t nB = c.n;
            nB += read2->second.n;
            nB %= common::prime;
            c.n = nB;
#else
            c.s += "+(" + read2->second.s + ")";
#endif
            read2++;
        }
        read2--;
        read = read2;
#ifdef PRIME
        if (c.n) {
            terms.emplace_back(read->first, c);
        }
#else
        terms.emplace_back(read->first, c);
#endif
    }
    return terms;
}

void Evaluate_one_pass(const map<unsigned short,set<vector<unsigned short> > >& global_levels) {
    // the one-pass version
    // global_levels is a map from the set of sectors to the set of levels in this sector

    // do we need them?
    common::eqs_max = 0;

    pthread_t socket_listen;

    // that's the thread that accepts connections from children
    if (common::port!=0) {
        pthread_create(&socket_listen, NULL, socket_listen_thread, (void*) NULL);
    }

    // semaphores, we need them in the reverse version too
    int pid = (int) getpid();
    char sname[128];
    char rname[128];
    sprintf(sname,"%s:FIRE_w%d",common::username,pid);
    worker_sem = sem_open(sname, O_CREAT|O_EXCL, 0666, 0);
    sprintf(rname,"%s:FIRE_d%d",common::username,pid);
    worker_done_sem = sem_open(rname, O_CREAT|O_EXCL, 0666, 0);



    int just_i[MAX_THREADS];

    for (unsigned int i=0;i!=common::threads_number;++i) just_i[i] = i;
    // now we start the reverse worker thread
    for (unsigned int i=0;i!=common::threads_number;++i) pthread_create(worker+i, NULL, worker_thread, (void*) (just_i+i));


    int last_level=1;  // or should it be some other number ???

    // measure time anyway
    timeval start_time,stop_time;
    gettimeofday(&start_time,NULL);

    while (last_level<=common::max_level) {
        int inlsectors=0;
        while (inlsectors!=2) {
            bool inlsectorsbool=(inlsectors==0);

            // list of sectors of this level
            set<unsigned short> sector_set_this_level;
            set<unsigned short>::iterator sector_set_this_level_itr;




            for (int i=common::abs_min_sector;i!=common::max_sector+1;i++) {
                // the new check version - we work in the sectors needed according to global_levels of the current level
                if ((global_levels.find(i)!=global_levels.end()) && (positive_index(common::ssectors[i])==last_level) && (in_lsectors(i)==inlsectorsbool)) {
                    sector_set_this_level.insert(i);
                }
            }

            inlsectors++;
            if (sector_set_this_level.empty()) continue;

            fflush(stdout);

            timeval start_timeP,stop_timeP;
            gettimeofday(&start_timeP,NULL);

            cout<<"Copying results from lower sectors (start)"<<endl;

            for (sector_set_this_level_itr=sector_set_this_level.begin();sector_set_this_level_itr!=sector_set_this_level.end();++sector_set_this_level_itr) {

                unsigned short test_sector=*sector_set_this_level_itr;

                open_database(common::points+test_sector,common::msiz,test_sector);

                auto gitr = global_levels.find(test_sector);
                auto levels = gitr->second;


                map<unsigned short,pair<set<vector<unsigned short> >,unsigned short> > needed_lower;
                // maps needed sectors (lower) to pairs: set of levels and coordinate that has to be zero

                vector<t_index> svector = common::ssectors[test_sector];
                for (unsigned int i =0;i!=svector.size();++i) {
                    vector<t_index> nvector = svector;
                    if (svector[i]==1) {
                        nvector[i]=-1;
                        unsigned short new_sector = sector_number(nvector);
                        if (new_sector!=0) {
                            // moving down there
                            set<vector<unsigned short> > levels_lower;
                            for (auto litr = levels.begin(); litr != levels.end(); ++litr) {
                                auto llevel = *litr;
                                levels_lower.insert(llevel);
                                llevel[0]++;
                                levels_lower.insert(llevel);
                                llevel[0]--;
                                llevel[1]++;
                                levels_lower.insert(llevel);
                            }

                            needed_lower.insert(make_pair(new_sector,make_pair(levels_lower,i)));
                        }
                    }
                }


                // we are moving entries from lower database to higher
                for (auto itr=needed_lower.begin();itr!=needed_lower.end();++itr) {
                    open_database(common::points+itr->first,common::msiz,itr->first);

                    kyotocabinet::PolyDB* pdb = (kyotocabinet::PolyDB*)common::points[itr->first];

                    class VisitorImpl : public kyotocabinet::DB::Visitor {
                        // call back function for an existing record
                        const char* visit_full(const char* kbuf, size_t ksiz, const char* vbuf, size_t vsiz, size_t *sp) {
                            if (ksiz<24) return NOP;
                            point test= *((point *) kbuf);
                            unsigned short l = ((unsigned char *)vbuf)[0]; // length
                            bool to_copy = false;
                            if (l==0) {
                                to_copy = true; // we copy all masters for consistency
                            } else if (test.s_number() == sector_from) {
                                vector<t_index> v=test.get_vector();
                                if (v[coordinate]==0) { // only those should go up
                                    vector<unsigned short> lev=level(v);
                                    if (lev[0]==0) lev[0]=1;
                                    if (lev[1]==0) lev[1]=1;
                                    if (levels.find(lev)!=levels.end()) {
                                        to_copy = true;
                                    }
                                }
                            }


                            if (to_copy) {
                                if (!kcdbset(common::points[sector],kbuf,ksiz,vbuf,vsiz)) {
                                    cerr<<"Can't write on point transfer"<<endl;
                                    throw 1;
                                }
                                //cout<<test<<" | "<<l<<endl;
                            }

                            return NOP;
                        }
                        // call back function for an empty record space
                        const char* visit_empty(const char* kbuf, size_t ksiz, size_t *sp) {
                            return NOP;
                        }
                    public:
                        set<vector<unsigned short> > levels;
                        unsigned short coordinate;
                        unsigned short sector;
                        unsigned short sector_from;

                    } visitor;  //class

                    visitor.levels = itr->second.first;
                    visitor.coordinate = itr->second.second;
                    visitor.sector = test_sector;
                    visitor.sector_from = itr->first;

                    //cout<<visitor.sector_from<<endl;

                    if (!pdb->iterate(&visitor, false)) {
                        cerr << "Iterate error on point move: " << itr->first << endl;
                        throw 1;
                    }

                    close_database(common::points+itr->first,itr->first);

                } // we are moving entries from lower database to higher

                char* vbuf = (char*) malloc(2*sizeof(unsigned int)*levels.size());
                unsigned int* write = (unsigned int*) vbuf;
                for (auto litr = levels.begin(); litr!=levels.end(); ++litr) {
                    *write = (*litr)[0];
                    write++;
                    *write = (*litr)[1];
                    write++;
                }

                if (!kcdbset(common::points[test_sector],"needed_levels",13,vbuf,2*sizeof(unsigned int)*levels.size())) {
                    cout<< "Cannot set levels list"<<endl;
                    throw 1;
                }


                close_database(common::points+test_sector,test_sector);
                if (common::cpath!="") copy_database(test_sector,false);
            }// for (sector_set_this_level_itr=sector_set_this_level.begin();sector_set_this_level_itr!=sector_set_this_level.end();++sector_set_this_level)


            gettimeofday(&stop_timeP,NULL);

            cout<<"Copying results from lower sectors (end)";
            cout<<": "<<((stop_timeP.tv_sec-start_timeP.tv_sec)+(double)(stop_timeP.tv_usec-start_timeP.tv_usec)/1000000.0)<<" seconds."<<endl;


            pthread_mutex_lock(&worker_mutex);
            for (sector_set_this_level_itr = sector_set_this_level.begin();sector_set_this_level_itr!=sector_set_this_level.end();++sector_set_this_level_itr) {
                worker_tasks.push_back((*sector_set_this_level_itr));  // we created the list of jobs
            }
            pthread_mutex_unlock(&worker_mutex);

            for (sector_set_this_level_itr = sector_set_this_level.begin();sector_set_this_level_itr!=sector_set_this_level.end();++sector_set_this_level_itr) {
                sem_post(worker_sem); // we told the workers they can start
            }

            for (sector_set_this_level_itr = sector_set_this_level.begin();sector_set_this_level_itr!=sector_set_this_level.end();++sector_set_this_level_itr) {
                sem_wait(worker_done_sem); // we need to wait untill all are ready
            }


            if (inlsectorsbool) cout<<"STARTING HIGHER SECTORS OF SAME LEVEL"<<endl;


            //process_mem_usage();

            // let's estimate memory usage during level
            uint64_t vsi[1024];
            uint64_t rss[1024];
            size_t count = 0;

            for (auto sector_set_this_level_itr = sector_set_this_level.rbegin(); sector_set_this_level_itr != sector_set_this_level.rend(); ++sector_set_this_level_itr) {
                unsigned short test_sector = (*sector_set_this_level_itr);

                // first we need the needed list from each higher level database and add it to the map
                if (common::wrap_databases) {
                    database_to_file_or_back(test_sector, false);
                }
                open_database(common::points + test_sector, common::msiz, test_sector);
                common::eqs_max += kcdbincrint(common::points[test_sector], "eqs_max", 7, 0, INT64_MIN);
                common::eqs_total += kcdbincrint(common::points[test_sector], "eqs_tot", 7, 0, INT64_MIN);
                vsi[count] = 0;
                rss[count] = 0;
                vsi[count] += kcdbincrint(common::points[test_sector], "mem_vsi", 7, 0, INT64_MIN);
                rss[count] += kcdbincrint(common::points[test_sector], "mem_rss", 7, 0, INT64_MIN);
                ++count;

                close_database(common::points + test_sector, test_sector);
                if (common::wrap_databases) {
                    database_to_file_or_back(test_sector, true);
                }
            }

            qsort(vsi, count, sizeof(uint64_t),
                  [](const void *p1, const void *p2) -> int { return *static_cast<const uint64_t *>(p1) - *static_cast<const uint64_t *>(p2); });
            qsort(rss, count, sizeof(uint64_t),
                  [](const void *p1, const void *p2) -> int { return *static_cast<const uint64_t *>(p1) - *static_cast<const uint64_t *>(p2); });

            uint64_t vsi_tot = 0;
            uint64_t rss_tot = 0;

            for (size_t i = ((count < common::threads_number) ? 0 : (count - common::threads_number)); i != count; ++i) {
                vsi_tot += vsi[i];
                rss_tot += rss[i];
            }


            if (count) {
                process_mem_usage(true);
                if (!common::silent) cout << "Memory by main thread (virtual|resident): ";
                print_memory(max_vsize, 0);
                if (!common::silent) cout << " | ";
                print_memory(max_rss, 1);
                if (!common::silent) cout << endl;
                if (!common::silent) {
                    cout << "Thread memory usage estimation (forward) by top " << common::threads_number
                         << " sectors (virtual|resident): ";
                }
                print_memory(vsi_tot, 0);
                if (!common::silent) cout << " | ";
                print_memory(rss_tot, 1);
                if (!common::silent) cout << endl;

                if (max_vsize > max_vsi_main) max_vsi_main = max_vsize;
                if (max_rss > max_rss_main)   max_rss_main = max_rss;
                if (vsi_tot > max_vsi_est)    max_vsi_est = vsi_tot;
                if (rss_tot > max_rss_est)    max_rss_est = rss_tot;
            }


        }  //while (inlsectors!=2)


        cout<<"FINISHED LEVEL "<<last_level<<endl;
        last_level++;

    } //while (level<=common::max_level)


    double thread_time_here=((double)round(common::thread_time/1000))/1000;



    gettimeofday(&stop_time,NULL);

    cout<<"STATISTICS"<<endl;


    cout<<"Total time: "<<((stop_time.tv_sec-start_time.tv_sec)+(double)(stop_time.tv_usec-start_time.tv_usec)/1000000.0)<<endl;

    cout<<"Thread time: "<< thread_time_here<<endl;
    //cout<<"Points with eqs: "<<common::eqs_max<<endl;
    // not counting now

    cout<<"Maximal memory by the main process (virtual|resident): ";
    print_memory(max_vsize,0);
    cout<<" | ";
    print_memory(max_rss,1);
    cout<<endl;


    worker_stop = true;
    child_stop = true;

    for (unsigned int i=0;i!=common::threads_number;++i) sem_post(worker_sem);
    for (unsigned int i=0;i!=common::threads_number;++i) pthread_join( worker[i], NULL);

    sem_unlink(sname);
    sem_unlink(rname);

} // Evaluate_reverse


void Laporta_one_pass(unsigned short thread_number, unsigned short ssector_number) {
    if (!common::silent) {
        cout << "STARTING THREAD " << thread_number << " for {" << common::global_pn << ",";
    }
    print_vector(common::ssectors[ssector_number]);
    if (!common::silent) {
        cout << "} " << ssector_number << endl;
    }

    //  thread number is now purely for printing information
    common::c_time = 0; // track fermat
    gettimeofday(&thread_start_time, nullptr); // laporta in sector
    open_database(common::points + ssector_number, common::msiz, ssector_number);

    if (common::wrap_databases) {
        remove((common::path + int2string(ssector_number) + ".tmp").c_str());
    }

    vector<t_index> ssector = common::ssectors[ssector_number];
    unsigned short sector_level = static_cast<unsigned short>(std::count_if(ssector.begin(), ssector.end(),
            [&](const t_index &elem) {
                return elem == 1;
            }));

    // we read the needed levels
    fstream one_pass_file;
    char buf[256];
    sprintf(buf,"%s/%04hu.levels",common::one_pass_folder.c_str(),ssector_number);
    //cout<<buf<<endl;
    one_pass_file.open(buf, fstream::in);
    string line;
    set<vector<unsigned short> > levels;
    while (getline(one_pass_file,line)) {
        //cout<<line<<endl;
        // reading levels line by line
        if (line.size()>2) {
            unsigned short first,second;
            sscanf(line.c_str(),"{%hu,%hu},",&first,&second);
            if (first && second) {
                vector<unsigned short> level;
                level.push_back(first);
                level.push_back(second);
                //cout<<first<<"|"<<second<<endl;
                levels.insert(level);
            }
        }
    }
    one_pass_file.close();

    point Corner = point_reference(corner(ssector));
    unsigned int n = ssector.size();

    // only laporta now
    if (!common::silent) {
        cout << "Thread " << thread_number << " going to use levels: ";
        for (const auto &current_level : levels) {
            cout << "(" << current_level[0] << "," << current_level[1] << ") ";
        }
        cout << endl;
    }

    // ----------------------          ibp (without indices) preparation start
    point_fast p_fast(Corner);
    SECTOR sector_fast = p_fast.sector_fast(n);

    vector<pair<string, vector<vector<t_index> > > > ibps = common::ibps.find(common::global_pn)->second;

    //sort ibps in a high point
    ibpcompare.s = sector_fast;
    sort(ibps.begin(), ibps.end(), ibpcompare);

    vector<point_fast> IBPdegree;
    vector<point_fast> IBPdegreeFull;
    vector<vector<vector<COEFF> > > sscc;
    vector<vector<point_fast> > mm;

    for (const auto &ibp : ibps) {
        // we fill IBPdegree, sscc and mm based of ibps
        point_fast p;
        vector<t_index> ah = apply_find_highest(ibp.second, sector_fast);
        SECTOR bit = 1u << (n - 1);
        for (unsigned int i = 0; i < n; ++i, bit >>= 1)
            if (sector_fast & bit) {
                p.buf[i] = max(ah[i], (char) 0);
            } else {
                p.buf[i] = max(-ah[i], 0);
            }

        IBPdegreeFull.emplace_back(ah);
        IBPdegree.push_back(p);

        vector<point_fast> m;
        m.resize(ibp.second.size());
        std::copy(ibp.second.begin(), ibp.second.end(), m.begin()); //should be faster than lots of push_back

        // now splitting the string coeff into a vector of strings
        vector<vector<COEFF> > scc = split_coeffs(ibp.first); // with individual coeffs at a[i]
        sscc.push_back(scc);
        mm.push_back(m);
    }
    // ----------------------          ibp (without indices) preparation done

    // creating threads for level reduction
    // the catch is that goto start will take us above
    for (unsigned int i = 0; i != common::lthreads_number; ++i) {
        level_params[i].Corner = Corner;
        level_params[i].IBPdegree = IBPdegree;
        level_params[i].IBPdegreeFull = IBPdegreeFull;
        level_params[i].sscc = sscc;
        level_params[i].mm = mm;
        level_params[i].thread_number = i;
    }

    int pid = (int) getpid();
    char level_sem_name[128];
    char level_done_sem_name[128];
    sprintf(level_sem_name, "%s:FIRE_level_%d", common::username, pid);
    level_sem = sem_open(level_sem_name, O_CREAT | O_EXCL, 0666, 0);
    sprintf(level_done_sem_name, "%s:FIRE_level_done_%d", common::username, pid);
    level_done_sem = sem_open(level_done_sem_name, O_CREAT | O_EXCL, 0666, 0);

    for (unsigned int i = 0; i != common::lthreads_number; ++i) {
        pthread_create(level_worker + i, nullptr, reduce_in_level_one_pass, (void *) (level_params + i));
    }

    auto itr = levels.begin();
    for (unsigned int current_sum = 2; (itr != levels.end()); ++current_sum) {
        set<vector<unsigned short> > current_levels;
        while ((itr != levels.end()) && (((*itr)[0]) + ((*itr)[1]) <= current_sum)) {
            auto current_level = *itr;
            pair<pair<unsigned short, vector<t_index> >, pair<int, int> > triple = pair<pair<unsigned short, vector<t_index> >, pair<int, int> >
                    (pair<unsigned short, vector<t_index> >(common::global_pn, ssector),
                     pair<int, int>(current_level[0], current_level[1]));

            current_levels.insert(current_level);
            ++itr;
        }
        if (current_levels.empty()) {
            continue;
        }

        // time to check if database reopen is needed
        int64_t entries = kcdbcount(common::points[ssector_number]);
        if (2 * entries > common::buckets_full[ssector_number]) {
            common::buckets[ssector_number]++;
            reopen_database(common::points + ssector_number, common::msiz, ssector_number);
        }

        if (!common::silent) {
            cout << "Thread " << thread_number << " (sector " << ssector_number << "): ";
            for (const auto &current_level : current_levels) {
                cout << "(" << current_level[0] << "," << current_level[1] << ") ";
            }
            cout << endl;
        }

        // current_levels is a list of different levels
        // (1,1) is minimal and unique at level 1
        timeval start_time{};
        gettimeofday(&start_time, nullptr);

        int symmetries = 0;
        for (const auto &current_level : current_levels) {
            if ((current_level[0] <= common::pos_pref) && (current_level[1] == 1)) {
                symmetries += write_symmetries(Corner, current_level[0], current_level[1], sector_level);
            }
        }
        if (symmetries != 0) {
            if (!common::silent)
                cout << "Thread " << thread_number << ", sector " << ssector_number << ": wrote " << symmetries
                     << " symmetries." << endl;
        }

        // finished writing symmetries --- directly to database

        eqs_number_global = 0;
        used_number_global = 0;

        pthread_mutex_lock(&level_mutex); // we will be putting tasks
        for (auto level_itr = current_levels.rbegin(); level_itr != current_levels.rend(); ++level_itr) {
            level_tasks.push_back(*level_itr);
            sem_post(level_sem);
        }
        pthread_mutex_unlock(&level_mutex); // mutex released, now we can start signalling

        for (auto level_itr = current_levels.rbegin(); level_itr != current_levels.rend(); ++level_itr) {
            sem_wait(level_done_sem); // waiting for all work to be done
        }

        timeval stop_time{};
        gettimeofday(&stop_time, nullptr);
        timeval diff_time{};
        timeval_subtract(&diff_time, &stop_time, &start_time);
        if (!common::silent) {
            cout << "Thread " << thread_number << " (sector " << ssector_number << "): ";
            cout << "Equations: " << eqs_number_global << ", ";
            cout << "used: " << used_number_global << ", ";
            cout << "reduction time: " << (double) diff_time.tv_sec + ((double) diff_time.tv_usec / 1000000.0)
                 << endl;
        }

        eqs_number_global_total += eqs_number_global;
        used_number_global_total += used_number_global;

        for (const auto &current_level : current_levels) {
            if (common::keep_all) {
                char buf[128];
                sprintf(buf, "$USED_%d_%d", current_level[0], current_level[1]);
                kcdbset(common::points[ssector_number], buf, strlen(buf), "True", 4);
            }
            mark_master_integrals(Corner, current_level[0], current_level[1]);
        }

    }

    // we can stop the level queues here
    level_stop = true;
    for (unsigned int i = 0; i != common::lthreads_number; ++i) {
        sem_post(level_sem); // signal level threads to get them out of waiting
    }
    for (unsigned int i = 0; i != common::lthreads_number; ++i) {
        pthread_join(level_worker[i], nullptr); // join all the level threads
        // we do not use the retval
    }

    sem_unlink(level_sem_name);
    sem_unlink(level_done_sem_name);

    const set<point> nothing;
    finish_sector(nothing, ssector_number);

    return;

}



// actually it only writes to database and can change virts_number
void *reduce_in_level_one_pass(void *par) {
    auto *params = reinterpret_cast<reduce_in_level_params *>(par);
    point &Corner = params->Corner;


    vector<vector<vector<COEFF> > > &sscc = params->sscc;
    vector<vector<point_fast> > &mm = params->mm;
    unsigned int thread_number = params->thread_number;
    unsigned short ssector_number = Corner.s_number();
    unsigned short sector_level = 0;
    unsigned short n = common::dimension;
    vector<t_index> v = Corner.get_vector();
    point_fast p_fast(Corner);
    SECTOR sector_fast = p_fast.sector_fast(n);

    sector_level = static_cast<unsigned short>(std::count_if(v.begin(), v.end(),
            [&](const t_index& elem) {
                    return elem == 1;
                }));

    while (true) {
        // waiting for tasks
        sem_wait(level_sem);
        if (level_stop) {
            // no more levels in this sector
            pthread_exit(nullptr); // thread returns
        }

        pthread_mutex_lock(&level_mutex); // to be safe. we lock the mutex to access the std list
        set<vector<unsigned short> > current_levels;
        current_levels.insert(level_tasks.front()); // we take the first task from the queue
        level_tasks.pop_front(); // and pop it from the queue
        pthread_mutex_unlock(&level_mutex); // and unlock the mutex; now we can start working

        fstream out;
        fstream in;
        char readbuf[128];
        char buf[64];
        // we are expecting length 1 in current_levels now, keeping multiple for easy checks

        sprintf(buf, "%s-%d-{%d,%d}.m", common::hint_path.data(), (int) ssector_number,
                (int) (*current_levels.begin()->begin()), (int) (current_levels.begin()->back()));
        in.open(buf, fstream::in);
        if (in.good()) {
            in.getline(readbuf, 64);
            if (strcmp(readbuf, "{") != 0) {
                cout << "incorrect hint" << endl;
                throw 1;
            }//}
        } else {
            in.close();
            cout << "Hint does not exist in one_pass mode "<<endl;
            throw 1;
        }


        vector<pair<point, pair<point_fast, unsigned short> > > ibps_vector; // the first point is just for sorting by sort_ibps; when loaded from file it can be filled with empty
        unsigned int eqs_number;

        // using the hint file to create lists of ibps
        eqs_number = 0;
        ibps_vector.reserve(std::count(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>(), '\n'));
        in.close();
        in.open(buf, fstream::in);
        in.getline(readbuf, 64);
        while (true) {
            in.getline(readbuf, 64);
            point_fast p;
            const char *pos = readbuf;
            if (*pos != '{') {
                cout << "Wrong line start in hint;";
                throw 1;
            } //}
            ++pos;
            if (*pos != '{') {
                cout << "Wrong line start in hint;";
                throw 1;
            } //}
            ++pos;
            int number;
            int i = 0;
            while (true) {
                int move = s2i(pos, number);
                p.buf[i] = number;
                pos += move; //{
                if (*pos == '}') {
                    ++pos;
                    break;
                }
                ++pos; // passing the comma
                ++i;
            }
            if (*pos != ',') {
                cout << "Wrong line middle in hint;";
                throw 1;
            }
            ++pos;
            int move = s2i(pos, number);
            pos += move; //{
            if (*pos != '}') {
                cout << "Wrong line end in hint;";
                throw 1;
            }
            ++pos; //{
            ibps_vector.emplace_back(make_pair(point(), make_pair(p, number)));
            ++eqs_number;
            if (*pos == '}') break; // final closing bracket
        }
        in.close();

        unsigned int used_number = 0;
        equation **eqs = nullptr;

        eqs = (equation **) malloc(sizeof(equation *)*1);

        vector<pair<point,vector<pair<point, COEFF> > > > equations;
        equations.reserve(ibps_vector.size());

        for (const auto& ibp : ibps_vector) {
            // just generating the first equation from hint
            unsigned short i = ibp.second.second;
            const point_fast &p = ibp.second.first;
            apply(sscc[i], mm[i], p, sector_fast, n, eqs, thread_number);

            vector<pair<point, COEFF> > terms;
            terms.reserve(eqs[0]->length);
            for (unsigned int i = 0; i != eqs[0]->length; ++i) {
                terms.emplace_back(eqs[0]->terms[i]->p, eqs[0]->terms[i]->c);
            }

            substitute_table(terms, ssector_number, sector_level, thread_number);

            equations.emplace_back(make_pair(terms.back().first, terms));
            delete eqs[0];
        }
        free(eqs);

        //vector<pair<point,vector<pair<point, COEFF> > > > results;
        //results.reserve(equations.size());

        //set<point> saved;

        while (true) {

            sort(equations.begin(),equations.end(),[](const pair<point,vector<pair<point, COEFF> > > & first, const pair<point,vector<pair<point, COEFF> > > & second) ->
             bool {if (first.first < second.first) return true;
                if (second.first < first.first) return false;
            return (first.second.size() < second.second.size());
        });

            vector<pair<point,vector<pair<point, COEFF> > > > equations2;
            equations2.reserve(equations.size());

            unsigned int different = 0;
            for (auto equation = equations.begin();equation != equations.end(); ++equation) {
                // we do not set now! it will be again in sort
                equations2.push_back(*equation);
                //cout<<"top: "<<equation->first<<endl;
                //++used_number;
                // setting the smallest, applying them to the ones with the same highest
                auto equation2 =equation;
                ++equation2;
                while ((equation2!=equations.end()) && (equation->first==equation2->first)) {
                    // need to apply here
                    vector<pair<point, COEFF> > result;
#ifndef PRIME
                    COEFF c;
                    c.s = "-(" + equation2->second.back().second.s + ")/(" + equation->second.back().second.s + ")";
                    equation2->second.pop_back();
                    add(equation2->second, equation->second, result, c, true, false);
                    normalize(result,thread_number);
#endif
                    //cout<<"after: "<<result.back().first<<endl;
                    equations2.push_back(make_pair(result.back().first,result));
                    ++equation2;
                }
                --equation2;
                equation = equation2;
                ++different;
            }
            //cout<<different<<" | "<<equations.size()<<endl;
            equations = equations2;
            if (different == equations.size()) break;
        }
        // it's upper-triangle now, need to substitute

        for (auto equation = equations.begin();equation != equations.end(); ++equation) {
            //cout<<equation->first<<endl;
            if (apply_table(equation->second, false, false, ssector_number, sector_level, thread_number, false))
            //p_set(equation->second.back().first, equation->second, 2 * sector_level, ssector_number);
            ++used_number;
        }

        __sync_fetch_and_add_8(&eqs_number_global, eqs_number);
        __sync_fetch_and_add_8(&used_number_global, used_number);

        sem_post(level_done_sem);
    }
}


// actually it only writes to database and can change virts_number
void *reduce_in_level(void *par) {
    auto *params = reinterpret_cast<reduce_in_level_params *>(par);
    point &Corner = params->Corner;
    vector<point_fast> &IBPdegree = params->IBPdegree;
    vector<point_fast> &IBPdegreeFull = params->IBPdegreeFull;
    vector<vector<vector<COEFF> > > &sscc = params->sscc;
    vector<vector<point_fast> > &mm = params->mm;
    unsigned int thread_number = params->thread_number;
    unsigned short ssector_number = Corner.s_number();
    unsigned short sector_level = 0;
    unsigned short n = common::dimension;
    vector<t_index> v = Corner.get_vector();
    point_fast p_fast(Corner);
    SECTOR sector_fast = p_fast.sector_fast(n);

    sector_level = static_cast<unsigned short>(std::count_if(v.begin(), v.end(),
            [&](const t_index& elem) {
                    return elem == 1;
                }));

    while (true) {
        // waiting for tasks
        sem_wait(level_sem);
        if (level_stop) {
            // no more levels in this sector
            pthread_exit(nullptr); // thread returns
        }

        pthread_mutex_lock(&level_mutex); // to be safe. we lock the mutex to access the std list
        set<vector<unsigned short> > current_levels;
        current_levels.insert(level_tasks.front()); // we take the first task from the queue
        level_tasks.pop_front(); // and pop it from the queue
        pthread_mutex_unlock(&level_mutex); // and unlock the mutex; now we can start working

        fstream out;
        fstream in;
        char readbuf[128];
        bool hint_exists = false;
        char buf[64];
        // we are expecting length 1 in current_levels now, keeping multiple for easy checks
        if (common::hint) {
            sprintf(buf, "%s-%d-{%d,%d}.m", common::hint_path.data(), (int) ssector_number,
                    (int) (*current_levels.begin()->begin()), (int) (current_levels.begin()->back()));
            in.open(buf, fstream::in);
            if (in.good()) {
                hint_exists = true;
                in.getline(readbuf, 64);
                if (strcmp(readbuf, "{") != 0) {
                    cout << "incorrect hint" << endl;
                    throw 1;
                }//}
            } else {
                in.close();
                out.open(buf, fstream::out);
                out << "{" << endl;//}
            }
        }

        vector<pair<point, pair<point_fast, unsigned short> > > ibps_vector; // the first point is just for sorting by sort_ibps; when loaded from file it can be filled with empty
        unsigned int eqs_number;

        if (common::hint && hint_exists) {
            // using the hint file to create lists of ibps
            eqs_number = 0;
            ibps_vector.reserve(std::count(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>(), '\n'));
            in.close();
            in.open(buf, fstream::in);
            in.getline(readbuf, 64);
            while (true) {
                in.getline(readbuf, 64);
                point_fast p;
                const char *pos = readbuf;
                if (*pos != '{') {
                    cout << "Wrong line start in hint;";
                    throw 1;
                } //}
                ++pos;
                if (*pos != '{') {
                    cout << "Wrong line start in hint;";
                    throw 1;
                } //}
                ++pos;
                int number;
                int i = 0;
                while (true) {
                    int move = s2i(pos, number);
                    p.buf[i] = number;
                    pos += move; //{
                    if (*pos == '}') {
                        ++pos;
                        break;
                    }
                    ++pos; // passing the comma
                    ++i;
                }
                if (*pos != ',') {
                    cout << "Wrong line middle in hint;";
                    throw 1;
                }
                ++pos;
                int move = s2i(pos, number);
                pos += move; //{
                if (*pos != '}') {
                    cout << "Wrong line end in hint;";
                    throw 1;
                }
                ++pos; //{
                ibps_vector.emplace_back(make_pair(point(), make_pair(p, number)));
                ++eqs_number;
                if (*pos == '}') break; // final closing bracket
            }
        } else {
            // preparing ibp lists
            eqs_number = sort_ibps(Corner, current_levels, ibps_vector, IBPdegree, IBPdegreeFull);
        }

        unsigned int used_number = 0;
        int print_counter = 0;
        equation **eqs = nullptr;

        if (hint_exists) {
            eqs = (equation **) malloc(sizeof(equation *)); // no need to all this sorting if we already have a hint
        }
        for (vector<pair<point, pair<point_fast, unsigned short> > >::const_iterator ibps_itr = ibps_vector.begin(); ibps_itr != ibps_vector.end(); ++ibps_itr) {
            if (common::print_step != 0) {
                ++print_counter;
                if (print_counter % common::print_step == 0) {
                    if (!common::silent) {
                        cout << "Sector " << ssector_number << ": " << print_counter << "/" << eqs_number << endl;
                    }
                }
            }
            auto itr2 = ibps_itr;
            int k;
            int write;

            if (hint_exists) {
                // just generating the first equation from hint
                unsigned short i = (ibps_itr)->second.second;
                const point_fast &p = (ibps_itr)->second.first;
                apply(sscc[i], mm[i], p, sector_fast, n, eqs, thread_number);
                write = 1; //there is just one equation
            } else { // moving until the highest member is changed
                int dist = 0;
                write = 0;
                while ((itr2 != ibps_vector.end()) && (itr2->first == ibps_itr->first)) {
                    ++itr2;
                    ++dist;
                }
                eqs = (equation **) malloc(sizeof(equation *) * dist); // with same highest member
                for (k = 0; k != dist; ++k) {
                    unsigned short i = (ibps_itr + k)->second.second;
                    const point_fast &p = (ibps_itr + k)->second.first;
                    eqs[write] = nullptr;
                    // apply will call new
                    apply(sscc[i], mm[i], p, sector_fast, n, eqs + write, thread_number);
                    // generating
                    if (eqs[write]) {
                        eqs[write]->source = (ibps_itr + k)->second;
                        ++write;
                    }
                }
                sort(eqs, eqs + write, Smaller2); // sorting those with same highest member
            }

            for (k = 0; k != write; ++k) {  //cycle of same starting point
                map<point, vector<pair<point, COEFF> >, indirect_more, ALLOCATOR1> to_test;
                for (unsigned int i = 0; i != eqs[k]->length; ++i) {
                    vector<pair<point, COEFF> > v;
                    to_test.emplace(eqs[k]->terms[i]->p, v);
                }
                bool has_high = express_and_pass_back(to_test, ssector_number, thread_number);
                if (!has_high) {
                    delete eqs[k];
                    continue;
                }


                vector<pair<point, COEFF> > terms;
                terms.reserve(eqs[k]->length);
                for (unsigned int i = 0; i != eqs[k]->length; ++i) {
                    terms.emplace_back(eqs[k]->terms[i]->p, eqs[k]->terms[i]->c);
                }

                if (apply_table(terms, common::one_pass_mode != USING_ONE_PASS_FOLDER, false, ssector_number, sector_level, thread_number, false)) {

                    if (common::hint && !hint_exists) {
                        unsigned short i = eqs[k]->source.second;
                        point_fast &p = eqs[k]->source.first;
                        if (used_number) out << "," << endl;
                        out << "{{";
                        for (unsigned j = 0; j + 1 != common::dimension; ++j) {
                            out << (int) p.buf[j] << ",";
                        }
                        out << (int) p.buf[common::dimension - 1] << "}" << "," << i << "}";
                    }
                    ++used_number;
                }
                delete eqs[k];
            }
            if (!hint_exists) {
                free(eqs);
                ibps_itr = itr2;
                --ibps_itr;
            }
        } //equation cycle

        if (hint_exists) {
            free(eqs);
        }

        if (common::hint) {
            if (hint_exists) {
                in.close();
            } else { //{
                out << "}" << endl;
                out.close();
            }
        }

        __sync_fetch_and_add_8(&eqs_number_global, eqs_number);
        __sync_fetch_and_add_8(&used_number_global, used_number);

        sem_post(level_done_sem);
    }
}
