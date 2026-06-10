/** @file equation.cpp
 *  @author Alexander Smirnov
 *
 *  This file is a part of the FIRE package.
 */

#include "equation.h"
#include <mutex>
#include <condition_variable>
#include <chrono>

//initialization of static class members
map<vector<t_index>, point> equation::initial;

mutex equation::f_submit_mutex[MAX_THREADS];
mutex equation::f_receive_mutex[MAX_THREADS];
condition_variable equation::f_submit_cond[MAX_THREADS];
condition_variable equation::f_receive_cond[MAX_THREADS];
list<pair<int, pair<point, string> > > equation::f_jobs[MAX_THREADS];
std::atomic<bool> equation::f_stop{false};
list<pair<point, string> > equation::f_result[MAX_THREADS];
thread equation::f_threads[MAX_THREADS];


// get monoms from a point (Feynman integral). database access used
// ===== fire6-scaling: in-memory sector table (see equation.h) ===========

sector_count_t mem_table_sector = 0;
std::unordered_map<point, mem_table_entry, mem_point_hash, mem_point_eq> mem_table;
std::vector<point> mem_table_doomed;

void mem_table_enable(sector_count_t sector) {
    // VERIFIED NEUTRAL (2026-06-10): byte-identical tables, but no speedup --
    // CacheDB is already an in-memory hash; p_get's cost is dominated by the
    // terms-list construction, which the map path pays too, and the
    // preload+flush round-trip eats the rest. Kept opt-in for research.
    if (!getenv("FIRE_MEMTABLE")) return;
    mem_table.clear();
    mem_table_doomed.clear();

    // preload every point-key entry of the sector DB (the parent's "needed"
    // placeholders plus anything a previous pass left) so that reads never
    // have to fall back to the DB while the table is active
    class PreloadVisitor : public kyotocabinet::DB::Visitor {
        const char *visit_full(const char *kbuf, size_t ksiz, const char *vbuf, size_t vsiz, size_t *sp) override {
            if (ksiz != sizeof(point)) return NOP;  // string keys stay in the DB
            const point &p = *reinterpret_cast<const point *>(kbuf);
            mem_table_entry &e = mem_table[p];
            unsigned short len = reinterpret_cast<const unsigned short *>(vbuf)[0];
            e.level = vbuf[2];
            e.terms.clear();
            e.terms.reserve(len);
            const point *pts = reinterpret_cast<const point *>(vbuf + 3);
            const char *cpos = vbuf + 3 + len * sizeof(point);
            for (unsigned int j = 0; j != len; ++j) {
                COEFF c;
#ifdef PRIME
                c.n = *reinterpret_cast<const unsigned long long *>(cpos);
                cpos += sizeof(unsigned long long);
#else
                const char *end = cpos;
                while (*end != '|') ++end;
                c.s = string(cpos, end - cpos);
                cpos = end + 1;
#endif
                e.terms.emplace_back(pts[j], c);
            }
            return NOP;
        }
        const char *visit_empty(const char *kbuf, size_t ksiz, size_t *sp) override { return NOP; }
    } visitor;

    if (!common::points[sector]->iterate(&visitor, false)) {
        cout << "iterate error on mem_table_enable: " << sector << endl;
        abort();
    }
    mem_table_sector = sector;
}

void mem_table_clear(const set<point, indirect_more> *ivpl) {
    for (auto itr = mem_table.begin(); itr != mem_table.end();) {
        if ((ivpl->find(itr->first) == ivpl->end()) &&
            (!common::only_masters || itr->second.level != 127)) {
            mem_table_doomed.push_back(itr->first);
            itr = mem_table.erase(itr);
        } else {
            ++itr;
        }
    }
}

void mem_table_flush_and_disable() {
    if (mem_table_sector == 0) return;
    sector_count_t sector = mem_table_sector;
    mem_table_sector = 0;  // deactivate FIRST so p_set_db is reached below
    for (const auto &kv : mem_table) {
        p_set_db(kv.first, static_cast<unsigned int>(kv.second.terms.size()),
                 kv.second.terms.begin(), kv.second.terms.end(),
                 kv.second.level, sector);
    }
    for (const auto &p : mem_table_doomed) {
        common::points[sector]->remove(p.ww, sizeof(point));
    }
    mem_table.clear();
    mem_table_doomed.clear();
}

vector<point> p_get_monoms(const point &p, sector_count_t fixed_database_sector) {
    vector<point> result;
    sector_count_t dsector = (fixed_database_sector == 0) ? p.s_number() : fixed_database_sector;

    if (mem_table_on(dsector)) {
        auto itr = mem_table.find(p);
        if (itr == mem_table.end()) return result;
        const auto &terms = itr->second.terms;
        result.reserve(terms.size());
        for (const auto &t : terms) result.emplace_back(t.first);
        if (!terms.empty() && !(p == result.back())) {
            cout << "get_monoms error (mem)" << endl << p << endl;
            abort();
        }
        return result;
    }

    size_t size;
    char *res = common::points[dsector]->get(p.ww, sizeof(point), &size);
    if (res == nullptr) {
        if (common::points[dsector]->error().code() != kyotocabinet::BasicDB::Error::Code::NOREC) {
            cout << p.s_number() << p << string(common::points[dsector]->error().message()) << endl;
            abort();
        }
        return result;
    }

    unsigned short len = reinterpret_cast<unsigned short *>(res)[0];
    result.reserve(len);
    for (unsigned int i = 0; i != len; ++i) {
        result.emplace_back((reinterpret_cast<point *>(res + 3))[i]);
    }

    delete[] res;
    if ((len != 0) && (p != result.back())) {
        cout << "get_monoms error" << endl;
        cout << p << endl;
        cout << result.size() << endl;
        for (const auto & pnt : result) {
            cout << pnt << endl;
        }
        abort();
    }
    return result;
}

bool p_is_empty(const point &p, sector_count_t fixed_database_sector) {
    unsigned short dsector = (fixed_database_sector == 0) ? p.s_number() : fixed_database_sector;
    if (mem_table_on(dsector)) {
        auto itr = mem_table.find(p);
        return itr == mem_table.end() || itr->second.terms.empty();
    }
    size_t size;
    char *res = common::points[dsector]->get(p.ww, sizeof(point), &size);
    if (res == nullptr) {
        if (common::points[dsector]->error().code() != kyotocabinet::BasicDB::Error::Code::NOREC) {
            cout << p.s_number() << p << string(common::points[dsector]->error().message()) << endl;
            abort();
        }
        return true;
    }
    unsigned short len = reinterpret_cast<unsigned short *>(res)[0];
    delete[] res;
    return len == 0;
}

void p_get(const point &p, vector<pair<point, COEFF> > &terms, sector_count_t fixed_database_sector) {
    sector_count_t dsector = (fixed_database_sector == 0) ? p.s_number() : fixed_database_sector;
    if (mem_table_on(dsector)) {
        auto itr = mem_table.find(p);
        if (itr == mem_table.end()) {
            terms.clear();
        } else {
            terms.assign(itr->second.terms.begin(), itr->second.terms.end());
        }
        return;
    }
    size_t size;
    char *res = common::points[dsector]->get(p.ww, sizeof(point), &size);
    if (res == nullptr) {
        if (common::points[dsector]->error().code() != kyotocabinet::BasicDB::Error::Code::NOREC) {
            cout << p.s_number() << p << string(common::points[dsector]->error().message()) << endl;
            abort();
        }
        terms.clear();
        return;
    }

    unsigned short len = reinterpret_cast<unsigned short *>(res)[0];
    if (len == 0) {
        terms.clear();
        delete[] res;
        return;
    } // empty point

    terms.reserve(len);  // this is the only difference! I could not make this with templates in c++11 (only 17 I think)

    p_get_internal(p, terms, dsector, len, res);
}

void p_get(const point &p, list<pair<point, COEFF>, ALLOCATOR2> &terms, sector_count_t fixed_database_sector) {
    sector_count_t dsector = (fixed_database_sector == 0) ? p.s_number() : fixed_database_sector;
    if (mem_table_on(dsector)) {
        auto itr = mem_table.find(p);
        terms.clear();
        if (itr != mem_table.end()) {
            for (const auto &t : itr->second.terms) terms.emplace_back(t);
        }
        return;
    }
    size_t size;
    char *res = common::points[dsector]->get(p.ww, sizeof(point), &size);
    if (res == nullptr) {
        if (common::points[dsector]->error().code() != kyotocabinet::BasicDB::Error::Code::NOREC) {
            cout << p.s_number() << p << string(common::points[dsector]->error().message()) << endl;
            abort();
        }
        terms.clear();
        return;
    }

    unsigned short len = reinterpret_cast<unsigned short *>(res)[0];
    if (len == 0) {
        terms.clear();
        delete[] res;
        return;
    } // empty point

    p_get_internal(p, terms, dsector, len, res);
}

// get monoms and coefficients from a point (Feynman integral). database access used
template<class I>
void p_get_internal(const point &p, I &terms, sector_count_t dsector, unsigned short len, char* res) {

    char *pos = res + 3 + len * sizeof(point);

    for (unsigned int j = 0; j != len; ++j) {
        COEFF c;
#ifdef PRIME
        c.n = *reinterpret_cast<unsigned long long *>(pos);
        pos += sizeof(unsigned long long);
#else
        char *end = pos;
        while (*end != '|') ++end;
        *end = '\0';
        c.s = string(pos);
        pos = end;
        ++pos;
#endif
        terms.emplace_back(reinterpret_cast<point *>(res + 3)[j], c);
    }

    delete[] res;
    if ((len != 0) && (p != terms.back().first)) {
        cout << "p_get error" << endl;
        cout << p << endl;
        cout << terms.size() << endl;
        for (const auto & term : terms) {
            cout << term.first << endl;
        }
        abort();
    }
}

void p_set(const point &p, const vector<pair<point, COEFF> > &terms, unsigned char level, sector_count_t fixed_database_sector) {
    p_set(p, static_cast<unsigned int>(terms.size()), terms.begin(), terms.end(), level, fixed_database_sector);
}

void p_set(const point &p, const list<pair<point, COEFF>, ALLOCATOR2 > &terms, unsigned char level, sector_count_t fixed_database_sector) {
    p_set(p, static_cast<unsigned int>(terms.size()), terms.begin(), terms.end(), level, fixed_database_sector);
}

bool is_lower_in_orbit(const vector<t_index> &lhs, const vector<t_index> &rhs) {
    if (lhs == rhs) return false;
    vector<t_index> s1 = sector(lhs);
    vector<t_index> s2 = sector(rhs);
    if (s1 != s2) {
        sector_count_t sn1 = common::sector_numbers_fast[sector_fast(s1)];
        sector_count_t sn2 = common::sector_numbers_fast[sector_fast(s2)];
        if (sn1 < sn2) return (true);
        if (sn1 > sn2) return (false);
    }

    t_index *ordering_now = common::orderings_fast[sector_fast(lhs)].get();
    vector<t_index> d1 = degree(lhs);
    vector<t_index> d2 = degree(rhs);
    unsigned int n = lhs.size();
    for (unsigned int i = 0; i != n; ++i) {
        int pr = 0;
        for (unsigned int j = 0; j != n; ++j) {
            if (ordering_now[i * common::dimension + j] == 1) {
                pr += (d1[j] - d2[j]);
            }
        }
        if (pr < 0) return true;
        if (pr > 0) return false;
    }
    return false;
}


// sort pairs of points and coefficients using only points
bool pair_point_COEFF_smaller(const pair<point, COEFF> &lhs, const pair<point, COEFF> &rhs) {
    return lhs.first < rhs.first;
}


bool point_fast_smaller_in_sector(const point_fast & pf1, const point_fast & pf2, SECTOR s) {
    if (pf1 == pf2) return false;
    t_index *ordering_now = common::orderings_fast[s].get();
    point_fast d1 = pf1.degree();
    point_fast d2 = pf2.degree();

    for (unsigned int i = 0; i != common::dimension; ++i) {
        int pr = 0;
        for (unsigned int j = 0; j != common::dimension; ++j) {
            if (ordering_now[i * common::dimension + j] == 1) pr += (d1.buf[j] - d2.buf[j]);
        }
        if (pr < 0) return true;
        if (pr > 0) return false;
    }
    cout << "impossible point compare" << endl;
    for (unsigned int i = 0; i != common::dimension; ++i) cout << int(pf1.buf[i]) << ";";
    cout << endl;
    for (unsigned int i = 0; i != common::dimension; ++i) cout << int(pf2.buf[i]) << ";";
    cout << endl;
    cout << "impossible point compare" << endl;
    abort();// this should not happen
}


// point reference version without std
point point_reference_fast(const point_fast &v) {
    SECTOR ssector = v.sector_fast();
    sector_count_t sn = common::sector_numbers_fast[ssector];
    if (sn == 0) {
        return point();
    }
    if (sn == 1) {
        return point(v, ssector);
    }

    if (common::symmetries.size() > 1) {  //there are symmetries
        vector<vector<vector<t_index> > > &sym = common::symmetries;
        point_fast best = v;
        SECTOR best_sector = ssector;
        sector_count_t best_sn = sn;
        for (const auto &values : sym) {
            const vector<t_index> &permutation = values[0];
            point_fast p_new;

            for (unsigned int i = 0; i != common::dimension; ++i) { p_new.buf[i] = v.buf[permutation[i] - 1]; }

            // we only use the first part of symmetries, but I do not even know whether the other parts used to work properly
            // part 3 can be added only at parser time and means something related to part 2 = conditional symmetries
            // part 1 i odd symmetries, but they did not work properly even in earlier versions

            // now we need to compare the points and choose the lowest
            // best_sector is either common::virtual_sector or some good sector;

            SECTOR new_sector = p_new.sector_fast();
            sector_count_t new_sn = common::sector_numbers_fast[new_sector];
            if (new_sn == common::virtual_sector) {
                continue; // it is a higher virtual point
            }

            if (best_sn == common::virtual_sector) { // the old one was virtual, but now a real point comes
                best_sn = new_sn;
                best_sector = new_sector;
                best = p_new;
                continue;
            }

            // here we are left with the case when both new and old are virtual; this means they are in the same sector
            if (point_fast_smaller_in_sector(p_new, best, best_sector)) {
                best = p_new;
            }
        }
        return point(best, best_sector);
    } else {
        return point(v, ssector);
    }
}


// get the right symmetry point by the vector of coordinates
point point_reference(const vector<t_index> &v) {
    SECTOR ssector = sector_fast(v);
    sector_count_t sn = common::sector_numbers_fast[ssector];
    if (sn == 0) {
        return point();
    }
    if (sn == 1) {
        return point(v, 0, ssector);
    }

    if (common::symmetries.size() > 1) {  //there are symmetries
        vector<vector<vector<t_index> > > &sym = common::symmetries;
        vector<vector<t_index> > orbit;
        Orbit(v, orbit, sym);
        vector<t_index> *lowest = &(*orbit.begin());
        auto itr = orbit.begin();
        itr++;
        while (itr != orbit.end()) {
            if (is_lower_in_orbit(*itr, *lowest)) {
                lowest = &(*itr);
            }
            itr++;
        }
        return point(*lowest);
    } else {
        return point(v, 0, ssector);
    }
}

/* time to normalize an equation - to use the GCD everywhere and throw away zero members
* calls to fuel come from here
*/

#ifndef PRIME

void normalize(vector<pair<point, COEFF> > &terms, unsigned short thread_number) {
    vector<pair<point, COEFF> > mon;
    mon.reserve(terms.size());

    if (common::send_to_parent) {
        auto start_time = chrono::steady_clock::now();

        char lbuf[10];
        sprintf(lbuf, "%d\n", int(terms.size()));
        fputs(lbuf, common::child_stream_from_child);
        fflush(common::child_stream_from_child);
        char buf[sizeof(point) * 2 + 1];
        buf[sizeof(point) * 2] = '\0';
        int submitted = 0;


        auto itr = terms.begin();
        while (itr != terms.end()) {
            // we put the point
            itr->first.safe_string(buf);
            fputs(buf, common::child_stream_from_child);
            // we put the coefficient
            fputs(itr->second.s.c_str(), common::child_stream_from_child);
            fputs("\n", common::child_stream_from_child);
            fflush(common::child_stream_from_child);
            submitted++;
            ++itr;
        }

        while (submitted != 0) {
            int buf_size = 3;
            char *bbuf = static_cast<char *>(malloc(static_cast<size_t>(buf_size)));
            if (!bbuf) {
                cout<<"Cannot malloc in normalize"<<endl;
                abort();
            }

            read_from_stream(&bbuf, &buf_size, common::child_stream_to_child);

            bbuf[strlen(bbuf) - 1] = '\0';
            string ss = (bbuf + sizeof(point) * 2);
            if (ss != "0") {
                COEFF c;
                c.s = ss;
                mon.emplace_back(point(bbuf), c);
            }
            submitted--;
            free(bbuf);
        }
        auto stop_time = chrono::steady_clock::now();

        common::fuel_time += chrono::duration_cast<chrono::microseconds>(stop_time - start_time).count();

    } else {
        list<pair<int, pair<point, string> > > to_submit;
        int submitted = 0;
        auto itr = terms.begin();
        while (itr != terms.end()) {
            to_submit.emplace_back(thread_number, pair<point, string>(itr->first, itr->second.s));
            ++itr;
            submitted++;
        }

        {
            lock_guard<mutex> guard(equation::f_submit_mutex[thread_number % common::f_queues]);
            for (auto &f_job : to_submit) {
                equation::f_jobs[(thread_number % common::f_queues)].push_back(f_job);
            }
        }

        equation::f_submit_cond[(thread_number % common::f_queues)].notify_all();

        to_submit.clear();

        while (submitted != 0) {
            auto start_timeA = chrono::steady_clock::now();
            unique_lock<mutex> guard(equation::f_receive_mutex[thread_number]); // mutex is locked
            equation::f_receive_cond[thread_number].wait(guard,[thread_number](){return !equation::f_result[thread_number].empty();});
            // mutex is unlocked while waiting, then locked again
            pair<point, string> res = *(equation::f_result[thread_number].begin()); // take the result
            equation::f_result[thread_number].pop_front(); // remove result from queue
            guard.unlock(); // unlock guard, proceed to work;
            auto stop_timeA = chrono::steady_clock::now();
            common::thread_time -= chrono::duration_cast<chrono::microseconds>(stop_timeA - start_timeA).count();

            if (res.second != "0") {
                COEFF c;
                c.s = res.second;
                mon.emplace_back(res.first, c);
            }
            submitted--;
        }
    }
    sort(mon.begin(), mon.end(), pair_point_COEFF_smaller);
    terms = mon;
}


void normalize_eq(equation *eq, unsigned short thread_number) {
    if (common::send_to_parent) {
        auto start_time = chrono::steady_clock::now();
        char lbuf[10];
        sprintf(lbuf, "%d\n", int(eq->length));
        fputs(lbuf, common::child_stream_from_child);
        fflush(common::child_stream_from_child);
        char buf[sizeof(point) * 2 + 1];
        buf[sizeof(point) * 2] = '\0';
        int submitted = 0;

        MONOM **itr = eq->terms;
        while (itr != eq->terms + eq->length) {
            // we put the point
            (*itr)->p.safe_string(buf);
            fputs(buf, common::child_stream_from_child);
            // we put the coefficient
            fputs((*itr)->c.s.c_str(), common::child_stream_from_child);
            fputs("\n", common::child_stream_from_child);
            fflush(common::child_stream_from_child);
            submitted++;
            ++itr;
        }

        int new_length = 0;
        while (submitted != 0) {
            int buf_size = 3;
            char *bbuf = static_cast<char *>(malloc(static_cast<size_t>(buf_size)));
            if (!bbuf) {
                cout<<"Cannot malloc in normalize_eq"<<endl;
                abort();
            }

            read_from_stream(&bbuf, &buf_size, common::child_stream_to_child);
            bbuf[strlen(bbuf) - 1] = '\0';
            string ss = (bbuf + sizeof(point) * 2);
            if (ss != "0") {
                eq->terms[new_length][0].p = point(bbuf);
                eq->terms[new_length][0].c.s = ss;
                ++new_length;
            }
            submitted--;
            free(bbuf);
        }
        eq->length = new_length;
        auto stop_time = chrono::steady_clock::now();
        common::fuel_time += chrono::duration_cast<chrono::microseconds>(stop_time - start_time).count();

    } else {
        list<pair<int, pair<point, string> > > to_submit;
        int submitted = 0;
        MONOM **itr = eq->terms;
        while (itr != eq->terms + eq->length) {
            to_submit.emplace_back(thread_number, pair<point, string>((*itr)->p, (*itr)->c.s));
            ++itr;
            submitted++;
        }

        {
            lock_guard<mutex> guard(equation::f_submit_mutex[thread_number % common::f_queues]);
            for (const auto &f_job : to_submit) {
                equation::f_jobs[(thread_number % common::f_queues)].push_back(f_job);
            }
        }

        equation::f_submit_cond[(thread_number % common::f_queues)].notify_all();

        to_submit.clear();

        int new_length = 0;
        while (submitted != 0) {

            auto start_timeA = chrono::steady_clock::now();
            unique_lock<mutex> guard(equation::f_receive_mutex[thread_number]); // mutex is locked
            equation::f_receive_cond[thread_number].wait(guard,[thread_number](){return !equation::f_result[thread_number].empty();});
            pair<point, string> res = *(equation::f_result[thread_number].begin());
            equation::f_result[thread_number].pop_front();
            guard.unlock();
            auto stop_timeA = chrono::steady_clock::now();
            common::thread_time -= chrono::duration_cast<chrono::microseconds>(stop_timeA - start_timeA).count();

            if (res.second != "0") {
                eq->terms[new_length][0].p = res.first;
                eq->terms[new_length][0].c.s = res.second;
                ++new_length;
            }
            submitted--;
        }
        eq->length = new_length;
    }
}
#endif


// submit to fuel evaluation queue and wait for the result
void calc_wrapper(string &s, unsigned short thread_number) {
    if (s=="") return;
    if (common::send_to_parent) {
        fputs("1\n", common::child_stream_from_child);
        fflush(common::child_stream_from_child);
        char buf[sizeof(point) * 2 + 1];
        buf[sizeof(point) * 2] = '\0';
        point p;
        p.safe_string(buf);

        fputs(buf, common::child_stream_from_child);
        fputs(s.c_str(), common::child_stream_from_child);
        fputs("\n", common::child_stream_from_child);
        fflush(common::child_stream_from_child);

        int buf_size = 3;
        char *bbuf = static_cast<char *>(malloc(static_cast<size_t>(buf_size)));
        if (!bbuf) {
            cout<<"Cannot malloc in calc_wrapper"<<endl;
            abort();
        }

        read_from_stream(&bbuf, &buf_size, common::child_stream_to_child);
        bbuf[strlen(bbuf) - 1] = '\0';
        s = (bbuf + sizeof(point) * 2);
        free(bbuf);
    } else {
        {
            lock_guard<mutex> guard(equation::f_submit_mutex[thread_number % common::f_queues]);
            equation::f_jobs[(thread_number % common::f_queues)].emplace_back(thread_number, pair<point, string>(point(), s));
        }

        equation::f_submit_cond[(thread_number % common::f_queues)].notify_one(); // one because there is only one evaluation task



        unique_lock<mutex> guard(equation::f_receive_mutex[thread_number]);
        equation::f_receive_cond[thread_number].wait(guard,[thread_number](){return !equation::f_result[thread_number].empty();});
        pair<point, string> res = *(equation::f_result[thread_number].begin());
        equation::f_result[thread_number].pop_front();
        guard.unlock();
        s = res.second;
    }
}


void f_worker(unsigned short fnum, unsigned short qnum) {

    while (true) {
        unique_lock<mutex> guard(equation::f_submit_mutex[qnum]); // it's locked
        equation::f_submit_cond[qnum].wait(guard,[qnum](){return (equation::f_stop || !equation::f_jobs[qnum].empty());});
        // predicate is checked on locked mutex. if we are out, is is still locked, but while we are waiting, it's not
        if (equation::f_stop) {
            break; // time to stop, and the mutex get's unlocked on contex end
        }
        int t_number = equation::f_jobs[qnum].begin()->first;
        pair<point, string> f_submit = equation::f_jobs[qnum].begin()->second;
        equation::f_jobs[qnum].pop_front(); // we take the data out of the queue
        guard.unlock(); // mutex is unlocked for other threads, and we start working

        auto start_time = chrono::steady_clock::now();
        f_submit.second.erase(std::remove(f_submit.second.begin(), f_submit.second.end(), ' '), f_submit.second.end());
        fuel::simplify(f_submit.second, fnum);

        if ((f_submit.second[0] == '0') && (f_submit.second[1] == '/')) {
            f_submit.second = "0";
        }

        auto stop_time = chrono::steady_clock::now();
        common::fuel_time += chrono::duration_cast<chrono::microseconds>(stop_time - start_time).count();

        {
            lock_guard<mutex> receive_guard(equation::f_receive_mutex[t_number]);
            equation::f_result[t_number].push_back(f_submit);
        }
        equation::f_receive_cond[t_number].notify_one(); // only one should be waiting
    }
}
