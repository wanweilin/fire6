/* functions.cpp by Alexander Smirnov
* This file is a part of the FIRE package
*/

#include "functions.h"
#include "common.h"
#include "parser.h"
#include <sys/stat.h>
#include <sys/wait.h>
#include <sys/socket.h>
#include <netinet/in.h>
#include <netdb.h>


#include <arpa/inet.h>

uint64_t total_size=0;
// counting database size

unsigned short thread_numbers[MAX_THREADS];
reduce_in_level_params level_params[MAX_THREADS];

// mutex things, laporta worker threads and their options
pthread_mutex_t worker_mutex = PTHREAD_MUTEX_INITIALIZER;
sem_t* worker_sem; // when there is some job to do
sem_t* worker_done_sem; // job is done
pthread_t worker[MAX_THREADS];
bool worker_stop = false; // time to stop for all workers
bool child_stop = false; // time to stop for child jobs
list<int> worker_tasks; // protected by the worker_mutex


pthread_mutex_t level_mutex = PTHREAD_MUTEX_INITIALIZER;
pthread_t level_worker[MAX_THREADS];
list<vector<unsigned int> > level_tasks;
bool level_stop = false;
sem_t* level_sem; // when there is some level to work with
sem_t* level_done_sem; // level is done


__uint64_t max_vsize=0;
__uint64_t max_rss=0;


map<point_fast,point> point_reference_fast_cache;

// counts substitution points
int64_t total_substituted=0;



// formatting size for output
string GBsize(int64_t size) {
    stringstream ss (stringstream::out);
    ss<<(((double)size)/(1024*1024*1024))<<" GB";
    return ss.str();
}

// get real database size on disk
int64_t realsize(KCDB* db) {
    kyotocabinet::PolyDB* pdb = (kyotocabinet::PolyDB*)db;
    kyotocabinet::BasicDB* bdb = pdb->reveal_inner_db();
    std::map<std::string, std::string> status;
    if (bdb->status(&status)) {
        int64_t realsize = kyotocabinet::atoi(status["realsize"].c_str());
        return realsize;
    } else {
        cout<<"Can't get real size"<<endl;
        throw 1;
    }
}


// sleep function. let's keep it here just in case
void wait ( int seconds )
{
    struct timespec reqtime;
    reqtime.tv_sec = seconds;
    reqtime.tv_nsec = 0;
    nanosleep(&reqtime, NULL);
}







char digit2char(unsigned int i) {
    if (i==0) return '0'; else
    if (i==1) return '1'; else
    if (i==2) return '2'; else
    if (i==3) return '3'; else
    if (i==4) return '4'; else
    if (i==5) return '5'; else
    if (i==6) return '6'; else
    if (i==7) return '7'; else
    if (i==8) return '8'; else
    if (i==9) return '9';
    throw 1;
    return '\0';
}


unsigned int char2digit(unsigned int i) {
    if (i=='0') return 0; else
    if (i=='1') return 1; else
    if (i=='2') return 2; else
    if (i=='3') return 3; else
    if (i=='4') return 4; else
    if (i=='5') return 5; else
    if (i=='6') return 6; else
    if (i=='7') return 7; else
    if (i=='8') return 8; else
    if (i=='9') return 9;
    throw 1;
    return 57;
}


// substitute indices into a coefficient string (no fermat call, just string operations!) (lee sbases)
void subs2(string& str,const vector<t_index>& v) {


    unsigned int length=str.size();
    for (int i=0;i!=length;++i) {
        //cout<<i<<endl;
        if ((i+2)>=length) {continue;}
        if (!((str[i]=='a') && (str[i+1]=='a'))) {continue;}
        unsigned int ind=0;
        //   cout<<str[i]<<str[i+1]<<str[i+2]<<str[i+3]<<str[i+4]<<str[i+5]<<str[i+6]<<endl;
        if ((str[i]=='a') &&
        (str[i+1]=='a') &&
        (str[i+2]=='a') &&
        (str[i+3]=='(') &&
        (str[i+5]==')')) {
            ind=char2digit(str[i+4]);
        } else
        if ((str[i]=='a') &&
        (str[i+1]=='a') &&
        (str[i+2]=='a') &&
        (str[i+3]=='(') &&
        (str[i+6]==')')) {
            ind=(10*char2digit(str[i+4]))+char2digit(str[i+5]);
            str[i]=' ';
            i++;
        }
        if (ind==0) {
            cout<<"subs2 error"<<endl;
            cout<<str<<endl;
            cout<<i<<endl;
            throw 1;
        }
        ind--;
        str[i]='(';
        if(v[ind]>=100) {
            str[i+1]=' ';
            str[i+2]=digit2char(v[ind]/100);
            str[i+3]=digit2char((v[ind]%100)/10);
            str[i+4]=digit2char(v[ind]%10);
        } else
        if(v[ind]>=10) {
            str[i+1]=' ';
            str[i+2]=' ';
            str[i+3]=digit2char(v[ind]/10);
            str[i+4]=digit2char(v[ind]%10);
        } else
        if(v[ind]>=0) {
            str[i+1]=' ';
            str[i+2]=' ';
            str[i+3]=' ';
            str[i+4]=digit2char(v[ind]);
        } else
        if(v[ind]<=-100) {
            str[i+1]='-';
            str[i+2]=digit2char(-v[ind]/100);
            str[i+3]=digit2char((-v[ind]%100)/10);
            str[i+4]=digit2char(-v[ind]%10);
        } else
        if(v[ind]<=-10) {
            str[i+1]=' ';
            str[i+2]='-';
            str[i+3]=digit2char(-v[ind]/10);
            str[i+4]=digit2char(-v[ind]%10);
        } else {
            str[i+1]=' ';
            str[i+2]=' ';
            str[i+3]='-';
            str[i+4]=digit2char(-v[ind]);
        }
        i+=5;
    }


}


// sort pairs of points and coefficients using only points
bool MONOM_smaller(const MONOM* lhs, const MONOM* rhs)
{
    return (lhs->p)<(rhs->p);
}


// applies an IBP (index substitution)
void apply(const vector<vector<COEFF> >& cc,const vector<point_fast>& m,point_fast v,const SECTOR ssector_fast,unsigned int n,equation ** eq,unsigned int thread_number){

    //int n = ssector.size();
    //int pos=0;
    //vector<pair<point,COEFF> > mon;
    //mon.reserve(m.size());
    //SECTOR ssector_fast = sector_ fast(ssector);
    *eq = new equation(m.size());
    unsigned int length = 0;

    //vector<string>::const_iterator vitr = sc.begin();
    vector<vector<COEFF> >::const_iterator citr = cc.begin();

    for(vector<point_fast >::const_iterator read=m.begin();read!=m.end();++read,++citr) {
        point_fast new_v = (*read) + v;
        SECTOR s1=new_v.sector_fast(n);

        if ((s1!=ssector_fast) && (~(ssector_fast | (~s1)))) continue;
        //bitwise not to s1, or ssector_fast is full of 1 if sector_fast is over s1. now again bitwise not, and it should become 0 only if sector_fast is over s1

        /*
        point new_p;
        map<point_fast,point>::iterator itr = point_reference_fast_cache.lower_bound(new_v);
        if (itr != point_reference_fast_cache.end() && !(point_reference_fast_cache.key_comp()(new_v,itr->first))) {
            // key already exists
            new_p = itr->second;
        } else {
            // have to calculate and add to map
            new_p = point_reference_fast(new_v,n);
            point_reference_fast_cache.insert(itr,make_pair(new_v,new_p));
        }
        */
        point new_p = point_reference_fast(new_v,n);

        if (new_p==point()) continue;

        #ifdef PRIME
            int128_t res = (*citr)[0].n;
            t_index* pos = v.buf;
            for (unsigned short i=0;i!=n;++i,++pos) {
                res += ((int128_t)(*pos) * (*citr)[i+1].n);
            }
            res %= common::prime;
            if (res<0) res+= common::prime;
            if (res) {
                COEFF c;
                c.n = res;
                //(*eq)->terms[length] = new MONOM;
                (*eq)->terms[length]->p = new_p;
                (*eq)->terms[length]->c = c;
                ++length;
            }

        #else
            string cfast = (*citr)[0].s; // the free coefficient;
            if (cfast.empty()) cfast="0";
            t_index* pos = v.buf;
            char buf[16];
            for (unsigned short i=0;i!=n;++i,++pos) {
                if (!(*citr)[i+1].s.empty()) {
                    cfast += "+(";
                    cfast += (*citr)[i+1].s;
                    cfast += ")*";
                    sprintf(buf,"%d",(int)(*pos));
                    cfast += "(";
                    cfast += buf;
                    cfast += ") ";
                }
            }
            //calc_wrapper(cfast,0);
            if (cfast!="0") {
                COEFF c;
                c.s = cfast;
                //(*eq)->terms[length] = new MONOM;
                (*eq)->terms[length]->p = new_p;
                (*eq)->terms[length]->c = c;
                ++length;
                //cout<<cfast<<endl;
//                mon.push_back(pair<point,COEFF>(new_p,c));
            }
        #endif



    }

    (*eq)->length = length;
    sort((*eq)->terms,(*eq)->terms+length,MONOM_smaller);

    unsigned int k = 0; // k is where we write to; i is where we read from;
    for (unsigned int i = 0; i!= (*eq)->length;++i,++k) {
        if (k!=i) (*eq)->terms[k] = (*eq)->terms[i]; // just changing the pointer to another portion of data

        while (((i+1)!=(*eq)->length) && ((*eq)->terms[i+1]->p == (*eq)->terms[k]->p)) {
            // the next term is equal
            #ifdef PRIME
                uint128_t nB = (*eq)->terms[k]->c.n;
                nB += (*eq)->terms[i+1]->c.n;
                nB %= common::prime;
                (*eq)->terms[k]->c.n = nB;
                if ((*eq)->terms[k]->c.n == 0) {
                    --k;
                    break; // out of the internal cycle. we will anyway increase i and k
                }
            #else
                (*eq)->terms[k]->c.s+="+("+(*eq)->terms[i+1]->c.s+")";
                //calc_wrapper((*eq)->terms[k]->c.s,0);
                if ((*eq)->terms[k]->c.s == "0") {
                    --k;
                    break; // out of the internal cycle. we will anyway increase i and k
                }
            #endif
            ++i;
        }
    }


    (*eq)->length -= ((*eq)->length-k);

    #ifndef PRIME
        normalize_eq(*eq,thread_number);
        sort((*eq)->terms,(*eq)->terms+length,MONOM_smaller);
    #endif

    if (((*eq)->length)==0) {
        delete *eq;
        *eq = NULL;
    }

}




// sort to vectors of indices
// Sort 9 always compares in the same sector
// so let's pass this sector

bool vector_smaller_in_sector(const vector<t_index>& lhs, const vector<t_index>& rhs,SECTOR s) {
    if (lhs==rhs) return false;
    t_index * ordering_now = common::orderings_fast[s];

    unsigned int n=lhs.size();

    vector<t_index> d1;
    vector<t_index> d2;
    SECTOR bit = 1 << (n-1);
    for (unsigned int i=0;i!=n;++i,bit>>=1) {
        if (s & bit) {
            d1.push_back(lhs[i]);
            d2.push_back(rhs[i]);
        } else {
            d1.push_back(-lhs[i]);
            d2.push_back(-rhs[i]);
        }
    }


    for (unsigned int i=0;i!=n;++i) {
        int pr=0;
        for (unsigned int j=0;j!=n;++j) {
            if (ordering_now[i*common::dimension+j]==1) pr+=(d1[j]-d2[j]);
        }
        if (pr<0) return true;
        if (pr>0) return false;
    }


}



// find highest term in applied IBP (index substitution) relative to current sector

vector<t_index>  apply_find_highest (const vector<vector<t_index> >& mm,SECTOR sector) {
    bool first=true;
    vector<t_index> highest;
    for(vector<vector<t_index> >::const_iterator read=mm.begin();read!=mm.end();++read) {
        const vector<t_index>& p=*read;
        if (first) {
            highest=p;
            first=false;
        }
        else if (vector_smaller_in_sector(highest,p,sector)) highest=p;
    }
    return highest;
}


map<point_fast,COEFF> calculate_product(list<vector<pair<COEFF,point_fast > > > product, unsigned int n) {

    // let's calculate the product

    map<point_fast,COEFF> local_coeffs;


    for(list<vector<pair<COEFF,point_fast > > >::iterator pitr=product.begin();pitr!=product.end();++pitr) {
        map<point_fast,COEFF> new_local_coeffs;
        vector<pair<COEFF,point_fast > > v1=*pitr;
        if (local_coeffs.empty()) {
            for (vector<pair<COEFF,point_fast > >::iterator i1=v1.begin();i1!=v1.end();i1++) {
                new_local_coeffs.insert(pair<point_fast,COEFF>(i1->second,i1->first));
            }
        } else {
            for (vector<pair<COEFF,point_fast > >::iterator i1=v1.begin();i1!=v1.end();i1++) {
                for (map<point_fast,COEFF>::iterator i2=local_coeffs.begin();i2!=local_coeffs.end();i2++) {
                    point_fast new_v;
                    for (unsigned short u=0;u!=n;u++) new_v.buf[u] = i1->second.buf[u]+i2->first.buf[u];
                    map<point_fast,COEFF>::iterator i3=new_local_coeffs.find(new_v);
                    #ifdef PRIME
                        if (i3==new_local_coeffs.end()) {
                            COEFF new_c;
                            uint128_t nB = i1->first.n;
                            nB *= (uint128_t)i2->second.n;
                            nB %= common::prime;
                            new_c.n = nB;
                            new_local_coeffs.insert(i3,pair<point_fast,COEFF>(new_v,new_c));
                        } else {
                            uint128_t nB = i1->first.n;
                            nB *= (uint128_t)i2->second.n;
                            nB += i3->second.n;
                            nB %= common::prime;
                            i3->second.n = nB;
                        }
                    #else
                        if (i3==new_local_coeffs.end()) {
                            COEFF new_c;
                            new_c.s="(("+i1->first.s+")*("+i2->second.s+"))";
                            new_local_coeffs.insert(i3,pair<point_fast,COEFF>(new_v,new_c));
                        } else {
                            i3->second.s=i3->second.s+"+"+"("+"("+i1->first.s+")*("+i2->second.s+")"+")";
                        }
                    #endif
                }
            }
        }
        local_coeffs.clear();
        for (map<point_fast,COEFF>::iterator i3=new_local_coeffs.begin();i3!=new_local_coeffs.end();++i3) {
            #ifdef PRIME
                if (i3->second.n) {
                    local_coeffs.insert(*i3);
                }
            #else
                string &ss=i3->second.s;
                calc_wrapper(ss,0);
                if (ss!="0") {
                    local_coeffs.insert(*i3);
                }
            #endif
        }
        //cout<<local_coeffs.size()<<endl;
    }

    return local_coeffs;
}


// writes Lee symmetries with the given complexity level to the database

int write_symmetries(point& p_start,const unsigned int pos,const unsigned int neg,int sector_level) {

    int result = 0;

    int n = p_start.get_vector().size();

    map<pair<unsigned short,unsigned short>,vector<pair<vector<t_index>,vector<pair<vector<pair<COEFF,point_fast > >,t_index> > > > >::iterator iitr = point::ibases.find(pair<unsigned short,unsigned short>(common::global_pn,p_start.s_number()));
    if (iitr!=point::ibases.end()) {

        point_fast p_fast = point_fast(p_start);
        set<point_fast> s = level_points_fast(n,p_fast,pos,neg);

        if (neg==1) {
            set<point_fast> s2=level_points_fast(n,p_fast,pos,0);
            for(set<point_fast>::iterator itr=s2.begin();itr!=s2.end();++itr) s.insert(*itr);
        }
        if (pos==1) {
            set<point_fast> s2=level_points_fast(n,p_fast,0,neg);
            for(set<point_fast>::iterator itr=s2.begin();itr!=s2.end();++itr) s.insert(*itr);
        }
        if ((neg==1) && (pos==1)) {
            set<point_fast> s2=level_points_fast(n,p_fast,0,0);
            for(set<point_fast>::iterator itr=s2.begin();itr!=s2.end();++itr) s.insert(*itr);
        }

        for(set<point_fast>::iterator itr=s.begin();itr!=s.end();++itr){
            // go through points
            //point p=*itr;
            //
            // no need for symmetries here more
            point_fast pp = *itr; // y is pp.buf
            point p = point_reference_fast(pp,n);
            if (!p_is_empty(p)) continue;

            for (vector<pair<vector<t_index>,vector<pair<vector<pair<COEFF,point_fast > >,t_index> > > >::iterator vitr=iitr->second.begin();vitr!=iitr->second.end();++vitr) {
                // go through symmetries

                list<vector<pair<COEFF,point_fast > > > product;
                pair<vector<t_index>,vector<pair<vector<pair<COEFF,point_fast > >,t_index> > > ibasis=*vitr;
                point_fast new_pp;
                for (int j=0;j!=n;++j) {  // here we use the permutation
                    if (ibasis.first[j]==0) new_pp.buf[j]=0; else new_pp.buf[j] = pp.buf[ibasis.first[j]-1];
                }
                vector<pair<COEFF,point_fast > > new_term;
                COEFF c;
                #ifdef PRIME
                    c.n = 1;
                #else
                    c.s = "1";
                #endif
                new_term.push_back(pair<COEFF,point_fast >(c,new_pp));
                product.push_back(new_term);  // starting a product, next parts will be in a cycle


                for(vector<pair<vector<pair<COEFF,point_fast > >,t_index> >::iterator pitr=ibasis.second.begin();pitr!=ibasis.second.end();pitr++) {
                    int power=-pp.buf[pitr->second-1];
                    if (power<0) {cout<<"Wrong internal symmetry rule: "<<p<<endl;throw 1;}
                    //product.reserve(product.size()+power);
                    for (int j=0;j!=power;j++) {
                        product.push_back(pitr->first);
                    }
                }

                map<point_fast,COEFF> local_coeffs = calculate_product(product,n); // this is a shared function in external and internal symmetry generation

                // product calculated, now it is time to get the rule

                // let's add -p right here

                map<point_fast,COEFF>::iterator itr = local_coeffs.find(pp);
                if (itr == local_coeffs.end()) {
                    COEFF c;
                    #ifdef PRIME
                        c.n = common::prime-1;
                    #else
                        c.s = "-1";
                    #endif
                    local_coeffs.insert(make_pair(pp,c));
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
                vector<pair<point,COEFF> > mon;
                mon.reserve(local_coeffs.size());

                for (map<point_fast,COEFF>::iterator local_coeffs_itr=local_coeffs.begin();local_coeffs_itr!=local_coeffs.end();++local_coeffs_itr) {
                    #ifdef PRIME
                    if (local_coeffs_itr->second.n)
                    #else
                    if (local_coeffs_itr->second.s!="0")
                    #endif
                        {
                        point new_p=point_reference_fast(local_coeffs_itr->first,n);
                        if (new_p==point()) continue;
                        if (new_p.s_number()==1) { // it can send to sector 1???
                            cout<<"Incorrect internal symmetry for "<<p<<endl;
                            cout<<"Sending to "<<new_p<<endl;
                            throw 1;
                        }

                        if ((new_p.s_number()!=p.s_number())) { // internal symmetry should not map to another sector of same level?
                            if (new_p.level()>=p.level()) {
                                cout<<"Incorrect internal symmetry for "<<p<<endl;
                                cout<<"Sending to "<<new_p<<endl;
                                throw 1;
                            }
                        }

                        mon.push_back(pair<point,COEFF>(new_p,local_coeffs_itr->second));
                        //cout<<new_p<<endl;
                    }
                }



                // product ready, now sorting, joining, evaluating

                sort(mon.begin(),mon.end(),sort_pair_point_coeff_by_point);

                mon = group_equal_in_sorted(mon);

                #ifndef PRIME
                    normalize(mon,0);  // symmetries are written in main thread, so no need to pass number
                #endif


                if ((mon.empty()) || mon[mon.size()-1].first!=p) {
                    continue;
                    // trivial or sending higher symmetries are simply ignored
                }

                p_set(p,mon,2*sector_level);

                ++result;

            }    // go through symmetries end
        }  // go through points end


    }

    return result;

}







// fast way to find lowest in sector under the assumption that it is the lowest sector in orbit
// s should be always passed as sector corresponding to p
// n should be the length of p (the number of indices)
point_fast lowest_in_sector_orbit_fast(point_fast p,unsigned int n,SECTOR s, vector<vector<vector<t_index> > >& sym) {
    point_fast result = p;
    for(vector<vector<vector<t_index> > >::iterator itr=sym.begin();itr!=sym.end();++itr) {
        vector<t_index>& permutation=(*itr)[0];
        point_fast p_new;

        for (int i=0;i!=n;++i) {p_new.buf[i] = p.buf[permutation[i]-1];}

        // we only use the first part of symmetries, but I do not even know whether the other parts used to work properly
        // part 3 can be added only at parser time and means something related to part 2 = conditional symmetries
        // part 1 i odd symmetries, but they did not work properly even in earlier versions

        // now we need to compare the points and choose the lowest

        //cout<<point(p_new,n,0,s)<<endl;
        //cout<< p_new.sector_fast(n)<<"|"<<s<<" "<<common::sector_numbers_fast[p_new.sector_fast(n)]<<endl;
        //if ((p_new.sector_fast(n)==s)) cout<<point_fast_smaller_in_sector(p_new,result,n,s)<<endl;

        if ((p_new.sector_fast(n)==s) && point_fast_smaller_in_sector(p_new,result,n,s)) {
        //    cout<<"rapping "<<point(result,n,0,s) <<" to "<<point(p_new,n,0,s) <<endl;
            result = p_new;
        }

    }

    return result;
}



// to compare ibps applied in a sector according to Lee rules
struct ibp_comparator {
  SECTOR s;
  bool operator() (pair<string,vector<vector<t_index> > > lhs,pair<string,vector<vector<t_index> > > rhs)
  {
      const vector<vector<t_index> >& m1=rhs.second;
      const vector<vector<t_index> >& m2=lhs.second;
      return(vector_smaller_in_sector(apply_find_highest(m1,s),apply_find_highest(m2,s),s));
  }
} ibpcompare;



unsigned int sort_ibps(point& p,const set<vector<unsigned int> > current_levels,vector<pair<point,pair<point_fast,unsigned short> > >& ibps,vector<point_fast >& IBPdegree,vector<point_fast >& IBPdegreeFull,vector<vector<vector<COEFF> > >& sscc,vector<vector<point_fast > >& mm) {

    unsigned short dimension = p.get_vector().size();
    point_fast p_fast(p);
    SECTOR sector = p_fast.sector_fast(dimension);
    set<point_fast> s_fast;

    for (set<vector<unsigned int> >::const_iterator litr=current_levels.begin();litr!=current_levels.end();++litr)  {
        vector<unsigned int> current_level=*litr;
        const unsigned int pos = current_level[0];
        const unsigned int neg = current_level[1];
        set<point_fast> s0=level_points_fast(dimension,p_fast,pos,neg);
        for(set<point_fast>::iterator itr=s0.begin();itr!=s0.end();++itr) s_fast.insert(*itr);
        if (neg==1) {
            set<point_fast> s2=level_points_fast(dimension,p_fast,pos,0);
            for(set<point_fast>::iterator itr=s2.begin();itr!=s2.end();++itr) s_fast.insert(*itr);
        }
        if (pos==1) {
            set<point_fast> s2=level_points_fast(dimension,p_fast,0,neg);
            for(set<point_fast>::iterator itr=s2.begin();itr!=s2.end();++itr) s_fast.insert(*itr);
        }
        if ((neg==1) && (pos==1)) {
            set<point_fast> s2=level_points_fast(dimension,p_fast,0,0);
            for(set<point_fast>::iterator itr=s2.begin();itr!=s2.end();++itr) s_fast.insert(*itr);
        }

    }


    map<unsigned short,vector<vector<vector<t_index> > > >::iterator f=common::symmetries.find(common::global_pn);

    if ((f!=common::symmetries.end()) && (f->second.size()>1)) {  //there are symmetries
        vector<vector<vector<t_index> > >& sym=f->second;

        set<point_fast> s_new_fast;

        // now taking only lowest in orbits
        for (set<point_fast>::iterator itr=s_fast.begin();itr!=s_fast.end();++itr) {
            s_new_fast.insert(lowest_in_sector_orbit_fast(*itr,dimension, sector, sym));
        }

        s_fast = s_new_fast;

    }

    ibps.reserve(s_fast.size()*IBPdegree.size());
    unsigned int counter=0;

    for(set<point_fast>::const_iterator itr=s_fast.begin();itr!=s_fast.end();++itr){
        point_fast p = *itr;
        point_fast deg = p.degree(dimension);

        for(unsigned int i=0;i!=IBPdegree.size();++i) {
            vector<pair<point,COEFF> > terms;
            point_fast highest_fast;
            //cout<<point(p,dimension)<<endl;
            for (unsigned short j=0;j!=dimension;++j) highest_fast.buf[j] = p.buf[j] + IBPdegreeFull[i].buf[j];

            SECTOR bit = 1<< (dimension-1);
            for (unsigned int j=0;j<dimension;++j,bit>>=1)
                if (sector & bit)
                    highest_fast.buf[j] = max(highest_fast.buf[j],(char)1);
                else
                    highest_fast.buf[j] = min(highest_fast.buf[j],(char)0);


            ibps.emplace_back(make_pair(point(highest_fast,dimension),make_pair(*itr,(unsigned short)i)));
            ++counter;

            if (!common::all_ibps) {
                if (over_fast(deg,IBPdegree[i])) break;
            }
        }
    }

    sort(ibps.begin(),ibps.end(),[](const pair<point,pair<point_fast,unsigned short> >& a, const pair<point,pair<point_fast,unsigned short> >& b) -> bool{return a.first < b.first;});
    return counter;
};

// needed complexity level ob IBPs for the current integral complexity
vector<unsigned int> needed_level(const unsigned int p0,const unsigned int m0) {
    vector<unsigned int> result;
    result.push_back(p0+1);
    result.push_back(m0+1);
    return result;
}

// complexity levels less than the current one
vector<vector<unsigned int> > under_levels(const unsigned int p0,const unsigned int m0) {
    unsigned int p=p0;
    unsigned int m=m0;

    vector<vector<unsigned int> > result;
    while((m>0) || (p>0)) {
        while (p>0) {
            vector<unsigned int> now;
            now.push_back(p);
            now.push_back(m);
            if ((p<=p0) && (m<=m0) && (p>0) && (m>0)) result.push_back(now);
            p--;
            m++;
        }
        vector<unsigned int> now;
        now.push_back(p);
        now.push_back(m);
        if ((p<=p0) && (m<=m0) && (p>0) && (m>0)) result.push_back(now);
        p=m-1;
        m=0;
    }
    vector<unsigned int> now;
    now.push_back(p);
    now.push_back(m);
    if ((p<=p0) && (m<=m0) && (p>0) && (m>0)) result.push_back(now);
    return result;
}

void make_master(point& p) {
    //cout<<"Thread "<<thread_number<<": ";
    cout<<"New master integral: "<<p<<endl;

    vector<t_index> v2 = p.get_vector();
    v2.insert(v2.begin(),1); // sector 1
    point p2=point_reference(v2);
    COEFF one;
    COEFF minus_one;
    #ifdef PRIME
        one.n = 1;
        minus_one.n = common::prime-1;
    #else
        one.s = "1";
        minus_one.s = "-1";
    #endif

    vector <pair<point,COEFF> > t;
    t.push_back(make_pair(p2,one));
    t.push_back(make_pair(p,minus_one));
    p_set(p,t,254,p.s_number());
}


// adds encountered masters in1 a sector to the list
void mark_master_integrals(point& Corner,const unsigned int pos,const unsigned int neg) {
    unsigned short n = Corner.get_vector().size();

    SECTOR s = point_fast(Corner).sector_fast(n);

    if ((pos>0) && (neg>0)) {

        set<point_fast> p_refs_fast=level_points_fast(n,point_fast(Corner),pos-1,neg-1);

        // now taking lower orbit values
        map<unsigned short,vector<vector<vector<t_index> > > >::iterator f=common::symmetries.find(common::global_pn);
        if ((f!=common::symmetries.end()) && (f->second.size()>1)) {  //there are symmetries

            vector<vector<vector<t_index> > >& sym=f->second;

            set<point_fast> p_refs_fast_new;
            // now taking only lowest in orbits
            for (set<point_fast>::iterator itr=p_refs_fast.begin();itr!=p_refs_fast.end();++itr) {
                point_fast lowest = lowest_in_sector_orbit_fast(*itr,n, s, sym);
                p_refs_fast_new.insert(lowest);
            }

            p_refs_fast = p_refs_fast_new;

        }

        for (set<point_fast>::iterator pitr=p_refs_fast.begin();pitr!=p_refs_fast.end();++pitr) {
            point p = point(*pitr,n,0,s);
            if (p_is_empty(p)) {
                make_master(p);
            }
        }
    }



}


// compare levels of points (dots and numerators)
struct level_smaller
{
    bool operator()(const vector<unsigned int>& lhs, const vector<unsigned int>& rhs) const
    {
        if (lhs[0]+lhs[1]<rhs[0]+rhs[1]) return true;
        if (lhs[0]+lhs[1]>rhs[0]+rhs[1]) return false;
        return lhs[0] < rhs[0];
    }
};



// difference between two time stamps
int timeval_subtract (timeval *result,timeval* x,timeval* y)
//struct timeval *result, *x, *y;
{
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
void add_needed(map<unsigned short,set<point> >& needed_lower,point p) {
    unsigned short new_sector = p.s_number();

    map<unsigned short,set<point> >::iterator itr = needed_lower.find(new_sector);
    if (itr==needed_lower.end()) {
        set<point> s;
        s.insert(p);
        needed_lower.emplace(new_sector,s);
    } else {
        itr->second.insert(p);
    }

}


timeval thread_start_time,thread_stop_time;


void finish_sector(set<point> needed_lower_temp,set<unsigned short> set_needed_lower_sector,unsigned short test_sector) {
    if (needed_lower_temp.size()>0) {
        point *points=(point *)malloc(sizeof(point)*needed_lower_temp.size());
        int i =0;
        for (set<point>::iterator sitr = needed_lower_temp.begin();sitr!=needed_lower_temp.end();++sitr,++i) points[i]=*sitr;

        if (!kcdbset(common::points[test_sector],"lower",5,(const char*)points,needed_lower_temp.size()*sizeof(point))) {
            cerr<<"Can't write"<<endl;
            throw 1;
        }
        free(points);
    }

    // INT64_MAX means override anyway
    kcdbincrint(common::points[test_sector],"lower_size",10,needed_lower_temp.size(),INT64_MAX);

    close_database(common::points+test_sector,test_sector);

    double c_time_here=((double)round(common::c_time/1000))/1000;


    gettimeofday(&thread_stop_time,NULL);

    int64_t thread_time = 1000000*(thread_stop_time.tv_sec-thread_start_time.tv_sec)+(thread_stop_time.tv_usec-thread_start_time.tv_usec);
    double thread_time_here=((double)round(thread_time/1000))/1000;

    cout<<"Fermat/total reduction time in sector "<<test_sector<<": "<<c_time_here<<"/"<<thread_time_here<<endl;
    process_mem_usage(true);
    cout<<"Memory usage by sector "<<test_sector<<" (virtual|resident): ";
    print_memory(max_vsize,0);
    cout<<" | ";
    print_memory(max_rss,1);
    cout<<endl;
    //set_needed_lower_sector is not currently used, but it could be another entry

    if (common::cpath!="") {
        copy_database(test_sector,false);
    }

}


uint64_t virts_number=1;
uint64_t eqs_number_global = 0;
uint64_t used_number_global = 0;

/* main worker in a sector
* tries different methods
* such as searching for an sbasis or lbases
* if nothing uses Laporta
*/

void Laporta(unsigned short thread_number,unsigned short ssector_number) {

    cout<<"STARTING THREAD "<<thread_number<<" for {"<<common::global_pn<<",";
    print_vector(common::ssectors[ssector_number]);
    cout<<"} "<<ssector_number<<endl;


    //  thread number is now purely for printing information
    common::c_time = 0; // track fermat
    gettimeofday(&thread_start_time,NULL); // laporta in sector
    open_database(common::points+ssector_number,common::msiz,ssector_number);
    set<point> set_needed_lower;
    set<unsigned short> set_needed_lower_sector;


    vector<t_index> ssector=common::ssectors[ssector_number];
    unsigned short sector_level = 0;
    for (vector<t_index>::iterator itr = ssector.begin(); itr!=ssector.end(); ++itr) {
        if (*itr==1) ++sector_level;
    }



    kyotocabinet::PolyDB* pdb = (kyotocabinet::PolyDB*)common::points[ssector_number];

    class VisitorImpl : public kyotocabinet::DB::Visitor {
        // call back function for an existing record
        const char* visit_full(const char* kbuf, size_t ksiz, const char* vbuf, size_t vsiz, size_t *sp) {
            if (ksiz<24) return NOP;
            point test= *((point *) kbuf);
            if ((test.virt()) || (test.s_number()!=sector)) return NOP;
            // cout<<test<<"|"<<(int)(((unsigned char *)vbuf)[2])<<endl;
            if (((unsigned char *)vbuf)[2]>2*sector_level) needed.insert(test);
            // if ii is a lower sector that is needed for a symmetry sector, it surely happens
            // if it is a higher symetry sector it is also ok, because they are never needed for their level, only for higher
            return NOP;
        }
        // call back function for an empty record space
        const char* visit_empty(const char* kbuf, size_t ksiz, size_t *sp) {
            return NOP;
        }
    public:
        set<point> needed;
        unsigned short sector;
        unsigned short sector_level;
    } visitor;

    visitor.sector_level = sector_level;
    visitor.sector = ssector_number;

    if (!pdb->iterate(&visitor, false)) {
        cerr << "Iterate error on Laporta start: " << ssector_number << endl;
        throw 1;
    }

    set<point>* needed = &visitor.needed;

    vector<t_index> c=corner(ssector);

    point Corner=point_reference(c);
    int n=ssector.size();



    start:

    size_t size;

    if (needed->size()==0) {
        finish_sector(set_needed_lower,set_needed_lower_sector,ssector_number);
        return;
    }



    set<point,indirect_more> ivpl;
    set<point>::iterator ivpl_counter;



    {
        for (set<point>::iterator read=needed->begin();read!=needed->end();++read) ivpl.insert(*read);
        bool done=true;
        for (ivpl_counter=ivpl.begin();ivpl_counter!=ivpl.end();++ivpl_counter) {
            point p =*ivpl_counter;
            vector<point> monoms=p_get_monoms(p);
            if (!monoms.empty()) {
                for (vector<point>::iterator mitr=monoms.begin();mitr!=monoms.end();++mitr) if((*mitr).s_number()==ssector_number) ivpl.insert(ivpl_counter,(*mitr));
            } else {
                done=false;
                break;
            }
        }
        if (done) {
            cout<<"Thread "<<thread_number<<": nothing to do."<<endl;
            ivpl.clear();
            for (set<point>::iterator read=needed->begin();read!=needed->end();++read) ivpl.insert(*read);
            bool done=true;
            for (ivpl_counter=ivpl.begin();ivpl_counter!=ivpl.end();++ivpl_counter) {
                point p =*ivpl_counter;
                vector<point> monoms=p_get_monoms(p);
                if (!monoms.empty()) {

                    for (vector<point>::iterator mitr=monoms.begin();mitr!=monoms.end();++mitr) {

                        if((*mitr).s_number()==ssector_number) ivpl.insert(ivpl_counter,(*mitr));
                        if (p.s_number()!=(*mitr).s_number()) {
                            set_needed_lower.insert((*mitr));
                            //cout<<"!!!!"<<*mitr<<endl;
                            set_needed_lower_sector.insert((*mitr).s_number());
                        }

                    }
                }
            }


            clear_sector(ssector_number,&ivpl);


            finish_sector(set_needed_lower,set_needed_lower_sector,ssector_number);
            return;

        }
    }






    set<vector<unsigned int> > input_levels;







    for (set<point>::iterator read=needed->begin();read!=needed->end();++read) {
        const vector<t_index> v=(*read).get_vector();
        vector<unsigned int> l=level(v);
        l=needed_level(l[0],l[1]);
        input_levels.insert(l);
        ivpl.insert(*read);
    }








    // now checking for a new LBASIS

    map<pair<unsigned short,unsigned short>,vector<pair<vector<pair<vector<t_index>,pair<short,bool> > >,vector<pair<string,vector<pair<vector<t_index>, short> > > > > > >::iterator litr=common::lbases.find(pair<unsigned short,unsigned short>(common::global_pn,ssector_number));

    if(litr!=common::lbases.end()) {
        cout<<"L-basis found."<<endl;
        vector<pair<vector<pair<vector<t_index>,pair<short,bool> > >,vector<pair<string,vector<pair<vector<t_index>, short> > > > > > lbasis=litr->second;
        for (ivpl_counter=ivpl.begin();ivpl_counter!=ivpl.end();++ivpl_counter) {
            point p=*ivpl_counter;
            if (!p_is_empty(p)) continue;
            vector<t_index> y=p.get_vector();
            bool made_table=false;
            for (vector<pair<vector<pair<vector<t_index>,pair<short,bool> > >,vector<pair<string,vector<pair<vector<t_index>, short> > > > > >::iterator ritr=lbasis.begin();ritr!=lbasis.end();++ritr) {
                //cout<<"starting rule"<<endl;
                vector<pair<vector<t_index>,pair<short,bool> > > conditions=ritr->first;
                bool satisfies=true;
                //cout<<"testing rule"<<endl;
                for (vector<pair<vector<t_index>,pair<short,bool> > >::iterator citr=conditions.begin();citr!=conditions.end();++citr) {
                    //cout<<"testing condition"<<endl;
                    int sum=citr->second.first;
                    for (unsigned int i=0;i!=n;++i) sum+=(y[i]*(citr->first[i]));
                    //cout<<sum<<endl;
                    if ((sum==0) && citr->second.second==false) satisfies=false;
                    if ((sum!=0) && citr->second.second==true) satisfies=false;
                    if (!satisfies) {
                        //cout<<"does not fit"<<endl;
                        break;
                    }
                }
                if (satisfies) { //rule satisfies all conditions
                    vector<pair<point,COEFF> > mon;
                    vector<pair<string,vector<pair<vector<t_index>, short> > > > terms=ritr->second;
                    mon.reserve(terms.size());
                    //int titrc=0;

                    map<vector<t_index>,string> local_coeffs;

                    for (vector<pair<string,vector<pair<vector<t_index>, short> > > >::iterator titr=terms.begin();titr!=terms.end();++titr) {
                        //titrc++;
                        vector<t_index> new_v;
                        for(unsigned int i=0;i!=n;++i) {
                            t_index sum=titr->second[i].second;
                            for(unsigned int j=0;j!=n;++j) {
                                sum+=(y[j]*titr->second[i].first[j]);
                            }
                            new_v.push_back(sum);
                        }
                        //vector<t_index> s1=sector(new_v);
                        string c=titr->first;
                        subs2(c,y);
                        if (c!="0") {
                            map<vector<t_index>,string>::iterator local_coeffs_itr=local_coeffs.find(new_v);
                            if (local_coeffs_itr==local_coeffs.end()) {
                                local_coeffs.insert(local_coeffs_itr,pair<vector<t_index>,string>(new_v,"("+c+")"));
                            } else {
                                local_coeffs_itr->second=local_coeffs_itr->second+"+"+"("+c+")";
                            }
                        }
                    }  // substituted all terms, joining equal
                    for (map<vector<t_index>,string>::iterator local_coeffs_itr=local_coeffs.begin();local_coeffs_itr!=local_coeffs.end();++local_coeffs_itr) {
                        string &ss=local_coeffs_itr->second;
                        calc_wrapper(ss,0);   // we are not using thread number here
                        #ifdef PRIME
                            ss = mod(ss,common::prime);
                        #endif
                        //cout<<ss<<endl;
                        if (ss!="0") {
                            point new_p=point_reference(local_coeffs_itr->first);
                            if (new_p==point()) continue;
                            if (new_p.s_number()==1) {
                                cout<<"Incorrect l-basis-rule for "<<p<<endl;
                                cout<<"Sending to "<<new_p<<endl;
                                throw 1;
                            }
                            if (new_p.s_number()!=p.s_number()) {
                                if (new_p.level()>=p.level()) {
                                    cout<<"Incorrect l-basis-rule for "<<p<<endl;
                                    cout<<"Sending to "<<new_p<<endl;
                                    throw 1;
                                }
                            }
                            #ifdef PRIME
                                COEFF c;
                                long long num;
                                sscanf(ss.c_str(),"%lld",&num);
                                while (num<0) num+=common::prime;
                                num%=common::prime;
                                c.n = num;
                                if (c.n) mon.push_back(make_pair(new_p,c));
                            #else
                                COEFF c;
                                c.s = ss;
                                mon.push_back(make_pair(new_p,c));
                            #endif
                        }
                    }

                    COEFF minus_one;
                    #ifdef PRIME
                        minus_one.n = common::prime - 1;
                    #else
                        minus_one.s = "-1";
                    #endif
                    mon.push_back(make_pair(p,minus_one));
                    sort(mon.begin(),mon.end(),pair_point_COEFF_smaller);

                    if ((mon.empty()) || mon[mon.size()-1].first!=p) {
                        cout<<"LBasis ordering error: "<<p<<" -> "<<endl;
                        for(vector<pair<point,COEFF> >::iterator it=mon.begin();it!=mon.end();++it)
                        cout<<it->first<<", "<< endl;
                        throw 1;
                    }
                    made_table=true;
                    p_set(p,mon,2*sector_level);

                    for (int j=0;j!=mon.size();++j) {
                        point new_p=mon[j].first;
                        if (p.s_number()!=mon[j].first.s_number()) {
                            set_needed_lower.insert(mon[j].first);
                            set_needed_lower_sector.insert(mon[j].first.s_number());
                        }
                        if ((mon[j].first!=p) && (mon[j].first.s_number()==ssector_number)) {
                            ivpl.insert(ivpl_counter,mon[j].first);
                        }
                    }
                    break;
                }  // if satisfies





            } // rule cycle
            if (!made_table) {
                make_master(p);
            }


        }


        clear_sector(ssector_number,NULL);



        finish_sector(set_needed_lower,set_needed_lower_sector,ssector_number);
        return;
    }


    // should not we change ivpl to point_fast ???

    map<pair<unsigned short,unsigned short>,pair<vector<t_index>,vector<pair<vector<pair<COEFF,point_fast > >,t_index> > > >::iterator ditr=point::dbases.find(pair<unsigned short,unsigned short>(common::global_pn,ssector_number));
    if (ditr!=point::dbases.end()) {
        pair<vector<t_index>,vector<pair<vector<pair<COEFF,point_fast > >,t_index> > > dbasis=ditr->second;
        cout<<"L-symmetry found."<<endl;
        for (ivpl_counter=ivpl.begin();ivpl_counter!=ivpl.end();++ivpl_counter) {
            point p=*ivpl_counter;
            if (!p_is_empty(p)) continue;
            point_fast y=point_fast(p);
            list<vector<pair<COEFF,point_fast > > > product;
            point_fast new_y;
            for (int j=0;j!=n;j++) {
                if (dbasis.first[j]==0) new_y.buf[j] = 0; else new_y.buf[j] = y.buf[dbasis.first[j]-1];
            }
            vector<pair<COEFF,point_fast > > new_term;
            COEFF c1;
            #ifdef PRIME
                c1.n = 1;
            #else
                c1.s = "1";
            #endif
            new_term.push_back(pair<COEFF,point_fast >(c1,new_y)); // we start building a product of sums. first term is without sum
            product.push_back(new_term);

            for(vector<pair<vector<pair<COEFF,point_fast > >,t_index> >::iterator pitr=dbasis.second.begin();pitr!=dbasis.second.end();pitr++) {
                int power=-y.buf[pitr->second-1];
                if (power<0) {cout<<"Wrong delayed rule: "<<p<<endl;throw 1;}
                //product.reserve(product.size()+power);
                for (int j=0;j!=power;j++) {
                    product.push_back(pitr->first);  // product is created from lbases. coefficients are strings
                }
            }

            map<point_fast,COEFF> local_coeffs = calculate_product(product,n); // this is a shared function in external and internal symmetry generation

            // let's add -y right here

            map<point_fast,COEFF>::iterator itr = local_coeffs.find(y);
            if (itr == local_coeffs.end()) {
                COEFF c;
                #ifdef PRIME
                    c.n = common::prime-1;
                #else
                    c.s = "-1";
                #endif
                local_coeffs.insert(make_pair(y,c));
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

            vector<pair<point,COEFF> > mon;
            mon.reserve(local_coeffs.size());

            for (map<point_fast,COEFF>::iterator local_coeffs_itr=local_coeffs.begin();local_coeffs_itr!=local_coeffs.end();++local_coeffs_itr) {
                #ifdef PRIME
                    if (local_coeffs_itr->second.n)
                #else
                    if (local_coeffs_itr->second.s!="0")
                #endif
                    {
                    point new_p=point_reference_fast(local_coeffs_itr->first,n);
                    if (new_p==point()) continue;
                    if (new_p.s_number()==1) {
                        cout<<"Incorrect l-rule for "<<p<<endl;
                        cout<<"Sending to "<<new_p<<endl;
                        throw 1;
                    }
                    if ((new_p.s_number()==p.s_number()) && (new_p!=p)) {
                        cout<<"Incorrect l-rule for "<<p<<endl;
                        cout<<"Sending to "<<new_p<<endl;
                        throw 1;
                    }
                    if (new_p.s_number()!=p.s_number()) {
                        if (new_p.level()>p.level()) {
                            cout<<"Incorrect l-rule for "<<p<<endl;
                            cout<<"Sending to "<<new_p<<endl;
                            throw 1;
                        }
                        if (new_p.level()==p.level()) {
                            if (common::lsectors.find(pair<unsigned short,vector<t_index> >(common::global_pn,sector(new_p.get_vector())))==common::lsectors.end()) {
                                cout<<"Incorrect l-rule for "<<p<<endl;
                                cout<<"Sending to "<<new_p<<endl;
                                throw 1;
                            }
                        }
                    }
                    mon.push_back(pair<point,COEFF>(new_p,local_coeffs_itr->second));
                }
            }

            // product ready, now sorting, joining, evaluating
            sort(mon.begin(),mon.end(),sort_pair_point_coeff_by_point);

            mon = group_equal_in_sorted(mon);;

            if ((mon.empty()) || mon[mon.size()-1].first!=p) {
                cout<<"LSymmetry ordering error: "<<p<<" -> "<<endl;
                for(vector<pair<point,COEFF> >::iterator it=mon.begin();it!=mon.end();++it)
                cout<<it->first<<", "<< endl;
                throw 1;
            }

            p_set(p,mon,2*sector_level+1);

            for (int j=0;j!=mon.size();++j) {
                point new_p=mon[j].first;
                if (p.s_number()!=mon[j].first.s_number()) {
                    set_needed_lower.insert(mon[j].first);
                    set_needed_lower_sector.insert(mon[j].first.s_number());
                }
                if ((mon[j].first!=p) && (mon[j].first.s_number()==ssector_number)) {
                    ivpl.insert(ivpl_counter,mon[j].first);
                }
            }

        } // writing symmetry done

        clear_sector(ssector_number,NULL);


        finish_sector(set_needed_lower,set_needed_lower_sector,ssector_number);
        return;
    }




    // ok, back to Laporta

    cout<<"Thread "<<thread_number<<" requested: ";
    for (set<vector<unsigned int> >::const_iterator litr=input_levels.begin();litr!=input_levels.end();++litr) {
        vector<unsigned int> current_level=*litr;
        cout<<"("<<current_level[0]<<","<<current_level[1]<<") ";
    }
    cout<<endl;


    set<vector<unsigned int>,level_smaller> levels;
    for (set<vector<unsigned int> >::iterator itr=input_levels.begin();itr!=input_levels.end();++itr) {


        vector<vector<unsigned int> > here_levels=under_levels((*itr)[0],(*itr)[1]);
        for (vector<vector<unsigned int> >::iterator litr=here_levels.begin();litr!=here_levels.end();++litr) {
            vector<unsigned int> current_level=*litr;

            char buf[128];
            sprintf(buf,"$USED_%d_%d",current_level[0],current_level[1]);
            size_t size;

            levels.insert(current_level);  // we will be using all levels, and it's ok

            if (common::keep_all) {
                char* res=(char *)kcdbget(common::points[ssector_number],buf,strlen(buf),&size);
                if (res==NULL)
                levels.insert(current_level);
                else
                kcfree(res);
            }
        }
    }


    if (levels.size()==0) {
        cout<<"No levels"<<endl;
        //throw 1;
        finish_sector(set_needed_lower,set_needed_lower_sector,ssector_number);
        return;
    }

    // ----------------------          ibp (without indices) preparation start


    point_fast p_fast(Corner);
    SECTOR sector_fast = p_fast.sector_fast(n);


    vector<pair<string,vector<vector<t_index> > > > ibps= common::ibps.find(common::global_pn)->second;

    //sort ibps in a high point
    ibpcompare.s = sector_fast;
    sort(ibps.begin(),ibps.end(),ibpcompare);

    vector<point_fast > IBPdegree;
    vector<point_fast > IBPdegreeFull;
    vector<vector<vector<COEFF> > > sscc;
    vector<vector<point_fast > > mm;

    for(vector<pair<string,vector<vector<t_index> > > > ::iterator vitr=ibps.begin();vitr!=ibps.end();++vitr) {
        // we fill IBPdegree, sscc and mm based of ibps

        point_fast p;
        vector<t_index> ah = apply_find_highest(vitr->second,sector_fast);
        SECTOR bit = 1<< (n-1);
        for (unsigned int i=0;i<n;++i,bit>>=1)
            if (sector_fast & bit)
                p.buf[i] = max(ah[i],(char)0);
            else
                p.buf[i] = max(-ah[i],0);

        IBPdegreeFull.push_back(point_fast(ah));
        IBPdegree.push_back(p);

        string& s=vitr->first;
        vector<point_fast > m;
        for(vector<vector<t_index> >::iterator itr = vitr->second.begin(); itr!=vitr->second.end(); ++itr) {
            point_fast p = *itr;
            m.push_back(p);
        }
        // now splitting the string coeff into a vector of strings
        //cout<<s<<endl;
        vector<vector<COEFF> > scc = split_coeffs(s); // with individual coeffs at a[i]

        sscc.push_back(scc);
        mm.push_back(m);
    }
    // ----------------------          ibp (without indices) preparation done


    // creating threads for level reduction
    // the catch is that goto start will take us above

    for (int i=0;i!=common::lthreads_number;++i) {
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
    sprintf(level_sem_name,"%s:FIRE_level_%d",common::username,pid);
    level_sem = sem_open(level_sem_name, O_CREAT|O_EXCL, 0666, 0);
    sprintf(level_done_sem_name,"%s:FIRE_level_done_%d",common::username,pid);
    level_done_sem = sem_open(level_done_sem_name, O_CREAT|O_EXCL, 0666, 0);



    for (int i=0;i!=common::lthreads_number;++i) {
        pthread_create(level_worker+i, NULL, reduce_in_level, (void*) (level_params+i));
    }


    int max_sum=(*levels.rbegin())[0]+(*levels.rbegin())[1];
    set<vector<unsigned int> >::const_iterator itr=levels.begin();
    for (int current_sum=2; (itr!=levels.end()); ++current_sum) {
        set<vector<unsigned int> > current_levels;
        while((itr!=levels.end()) && (((*itr)[0])+((*itr)[1])<=current_sum)) {
            vector<unsigned int> current_level=*itr;
            pair<pair<unsigned short,vector<t_index> >,pair<int,int> > triple = pair<pair<unsigned short,vector<t_index> >,pair<int,int> >
            (pair<unsigned short,vector<t_index> >(common::global_pn,ssector),
            pair<int,int>(current_level[0],current_level[1]));

            current_levels.insert(current_level);
            ++itr;


        }
        if (current_levels.size()==0) continue;


        // time to check if database reopen is needed
        int64_t entries = kcdbcount(common::points[ssector_number]);
        if (2*entries > common::buckets_full[ssector_number]) {
            common::buckets[ssector_number]++;
            reopen_database(common::points+ssector_number,common::msiz,ssector_number);
        }


        cout<<"Thread "<<thread_number<<": ";
        for (set<vector<unsigned int> >::const_iterator litr=current_levels.begin();litr!=current_levels.end();++litr) {
            vector<unsigned int> current_level=*litr;
            cout<<"("<<current_level[0]<<","<<current_level[1]<<") ";
        }
        cout<<endl;

        // current_levels is a list of different levels
        // (1,1) is minimal and unique at level 1
        timeval start_time;
        gettimeofday(&start_time,NULL);

        int symmetries = 0;
        for (set<vector<unsigned int> >::const_iterator litr=current_levels.begin();litr!=current_levels.end();++litr)  {
            vector<unsigned int> current_level=*litr;
            if ((current_level[0]<=common::pos_pref) && (current_level[1]==1)) {
                symmetries+=write_symmetries(Corner,current_level[0],current_level[1],sector_level);
            }
        }

        if (symmetries!=0) {
            cout<<"Thread "<<thread_number<<", sector "<<ssector_number<<": wrote "<<symmetries<<" symmetries."<<endl;
        }

        // finished writing symmetries --- directly to database

        eqs_number_global = 0;
        used_number_global = 0;

        //multimap<point,pair<point_fast,unsigned short> > ibps;

        pthread_mutex_lock(&level_mutex); // we will be putting tasks
        for (auto litr = current_levels.rbegin();litr!=current_levels.rend();++litr) {
            level_tasks.push_back(*litr);
            sem_post(level_sem);
        }
        pthread_mutex_unlock(&level_mutex); // mutex released, now we can start signalling

        for (auto litr = current_levels.rbegin();litr!=current_levels.rend();++litr) {
            sem_wait(level_done_sem); // waiting for all work to be done
        }

        timeval stop_time;
        gettimeofday(&stop_time,NULL);
        timeval diff_time;
        timeval_subtract(&diff_time,&stop_time,&start_time);
        cout<<"Thread "<<thread_number<<": ";
        cout<<"Equations: "<<eqs_number_global<<", ";
        cout<<"used: "<<used_number_global<<", ";
        cout<<"reduction time: "<<(double)diff_time.tv_sec+((double)diff_time.tv_usec/1000000.0)<<endl;
        //eqs.clear();



        for (set<vector<unsigned int> >::const_iterator litr=current_levels.begin();litr!=current_levels.end();++litr)  {
            vector<unsigned int> current_level=*litr;

            if (common::keep_all) {
                char buf[128];
                sprintf(buf,"$USED_%d_%d",current_level[0],current_level[1]);

                kcdbset(common::points[ssector_number],buf,strlen(buf),"True",4);
            }

            mark_master_integrals(Corner,current_level[0],current_level[1]);
        }

        ivpl.clear();
        for (set<point>::iterator read=needed->begin();read!=needed->end();++read) ivpl.insert(*read);
        bool done=true;
        for (ivpl_counter=ivpl.begin();ivpl_counter!=ivpl.end();++ivpl_counter) {
            point p =*ivpl_counter;
            vector<point> monoms=p_get_monoms(p);
            if (!monoms.empty()) {
                for (vector<point>::iterator mitr=monoms.begin();mitr!=monoms.end();++mitr) if((*mitr).s_number()==ssector_number) ivpl.insert(ivpl_counter,(*mitr));
            } else {
                //cout<<"NOT DONE: "<<p<<endl;
                done=false;
                break;
            }
        }

        if (done) {

            // we can stop the level queues here
            level_stop = true;

            for (int i=0;i!=common::lthreads_number;++i) {
                sem_post(level_sem); // signal level threads to get them out of waiting
            }

            for (int i=0;i!=common::lthreads_number;++i) {
                pthread_join(level_worker[i], NULL); // join all the level threads
                // we do not use the retval
            }

            sem_unlink(level_sem_name);
            sem_unlink(level_done_sem_name);

            ivpl.clear();
            for (set<point>::iterator read=needed->begin();read!=needed->end();++read) ivpl.insert(*read);
            bool done=true;
            for (ivpl_counter=ivpl.begin();ivpl_counter!=ivpl.end();++ivpl_counter) {
                point p =*ivpl_counter;
                vector<point> monoms=p_get_monoms(p);
                if (!monoms.empty()) {

                    for (vector<point>::iterator mitr=monoms.begin();mitr!=monoms.end();++mitr) {

                        if((*mitr).s_number()==ssector_number) ivpl.insert(ivpl_counter,(*mitr));
                        if (p.s_number()!=(*mitr).s_number()) {
                            set_needed_lower.insert((*mitr));
                            set_needed_lower_sector.insert((*mitr).s_number());
                        }

                    }
                } else {
                    make_master(p);
                }
            }


            clear_sector(ssector_number,&ivpl);

            finish_sector(set_needed_lower,set_needed_lower_sector,ssector_number);
            return;
        }



    }






    cout<<"Thread "<<thread_number<<": ";
    cout<<"FAILED TO RESOLVE ALL INTEGRALS, STARTING NEW PASS."<<endl;

    ivpl.clear();
    for (set<point>::iterator read=needed->begin();read!=needed->end();++read)
    {
        ivpl.insert(*read);

    }


    bool done=true;
    for (ivpl_counter=ivpl.begin();ivpl_counter!=ivpl.end();++ivpl_counter) {
        point p =*ivpl_counter;
        vector<point> monoms=p_get_monoms(p);
        if (!monoms.empty()) {

            for (vector<point>::iterator mitr=monoms.begin();mitr!=monoms.end();++mitr) if((*mitr).s_number()==ssector_number) ivpl.insert(ivpl_counter,(*mitr));
        } else {
            needed->insert(p);
        }
    }


    // we can stop the level queues here
    level_stop = true;

    for (int i=0;i!=common::lthreads_number;++i) {
        sem_post(level_sem); // signal level threads to get them out of waiting
    }

    for (int i=0;i!=common::lthreads_number;++i) {
        pthread_join(level_worker[i], NULL); // join all the level threads
        // we do not use the retval
    }

    level_stop = false;

    sem_unlink(level_sem_name);
    sem_unlink(level_done_sem_name);

    goto start;



}


bool Smaller2(const equation* lhs, const equation* rhs)
{
    //if (lhs == NULL) return false;
    //if (rhs == NULL) return true;
    int i = lhs->length;
    int j = rhs->length;
    while ((i!=0) && (j!=0)) {
        const point &p1=lhs->terms[i-1]->p;
        const point &p2=rhs->terms[j-1]->p;
        if ((p1)<(p2)) return true;
        if ((p2)<(p1)) return false;

        if (i==lhs->length) {
            if (lhs->length < rhs->length) return true;
            if (lhs->length > rhs->length) return false;
        }

        --i;
        --j;
    }
    if (i == 0) return true;
    return false;
}


// actually it only writes to database and can change virts_number
void* reduce_in_level(void* par) {


    reduce_in_level_params* params = (reduce_in_level_params*)par;
    point& Corner = params->Corner;
    vector<point_fast >& IBPdegree = params->IBPdegree;
    vector<point_fast >& IBPdegreeFull = params->IBPdegreeFull;
    vector<vector<vector<COEFF> > >& sscc = params->sscc;
    vector<vector<point_fast > >& mm = params->mm;
    unsigned int thread_number = params->thread_number;

    unsigned short ssector_number = Corner.s_number();
    unsigned short sector_level = 0;
    unsigned short n = common::dimension;
    vector<t_index> v = Corner.get_vector();
    point_fast p_fast(Corner);
    SECTOR sector_fast = p_fast.sector_fast(n);

    for (vector<t_index>::iterator itr = v.begin(); itr!=v.end(); ++itr) {
        if (*itr==1) ++sector_level;
    }


    while (true) {
        // waiting for tasks
        sem_wait(level_sem);
        if (level_stop) {
            // no more levels in this sector
            pthread_exit(0); // thread returns
        }

        pthread_mutex_lock(&level_mutex); // to be safe. we lock the mutex to access the std list
        set<vector<unsigned int> > current_levels;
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

            sprintf(buf,"%s-%d-{%d,%d}.m",common::hint_path.data(),(int)ssector_number,(int)(*current_levels.begin()->begin()),(int)(current_levels.begin()->back()));
            in.open(buf,fstream::in);
            if (in.good()) {
                hint_exists = true;
                //cout<<"reading from hint"<<endl;
                in.getline(readbuf,64);
                //cout<<(string)readbuf<<endl;
                if (strcmp(readbuf,"{")) {cout<<"incorrect hint"<<endl; throw 1;}//}
            } else {
                in.close();
                out.open(buf,fstream::out);
                out<<"{"<<endl;//}
            }
            //cout<<(string)buf<<endl;
        }


        vector<pair<point,pair<point_fast,unsigned short> > > ibps_vector; // the first point is just for sorting by sort_ibps; when loaded from file it can be filled with empty
        unsigned int eqs_number;

        if (common::hint && hint_exists) {
            // using the hint file to create lists of ibps
            eqs_number = 0;
            ibps_vector.reserve(std::count(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>(), '\n'));
            in.close();
            in.open(buf,fstream::in);
            in.getline(readbuf,64);
            while (true) {
                in.getline(readbuf,64);
                //cout<<(string)readbuf<<endl;
                point_fast p;
                const char* pos = readbuf;
                if (*pos!='{') {cout<<"Wrong line start in hint;"; throw 1;} //}
                ++pos;
                if (*pos!='{') {cout<<"Wrong line start in hint;"; throw 1;} //}
                ++pos;
                int n; int i=0;
                while (true) {
                    int move = s2i(pos,n);
                    p.buf[i] = n;
                    pos += move; //{
                    if (*pos=='}') {++pos;break;}
                    ++pos; // passing the comma
                    ++i;
                }
                if (*pos!=',') {cout<<"Wrong line middle in hint;"; throw 1;}
                ++pos;
                int move = s2i(pos,n);
                pos += move; //{
                if (*pos!='}') {cout<<"Wrong line end in hint;"; throw 1;}
                ++pos; //{
                ibps_vector.emplace_back(make_pair(point(),make_pair(p,n)));
                ++eqs_number;
                if (*pos=='}') break; // final closing bracket
            }

        } else {
            // preparing ibp lists
            eqs_number = sort_ibps(Corner,current_levels,ibps_vector,IBPdegree,IBPdegreeFull,sscc,mm);
        }


        unsigned int used_number = 0;

        int print_counter = 0;
        equation** eqs;

        //if (hint_exists) {
        //    eqs = (equation**)malloc(sizeof(equation*)); // no need to all this sorting if we already have a hint
        //}

        eqs = (equation**)malloc(sizeof(equation*)*ibps_vector.size());
        int write = 0;
        for(vector<pair<point,pair<point_fast,unsigned short> > >::const_iterator ibps_itr = ibps_vector.begin();ibps_itr != ibps_vector.end();++ibps_itr) {
            // generate all now in memory
            unsigned short i = (ibps_itr)->second.second;
            const point_fast& p = (ibps_itr)->second.first;
            eqs[write] = NULL;
            // apply will call new
            apply(sscc[i],mm[i],p,sector_fast,n,eqs+write,thread_number);
            // generating
            if (eqs[write]) {
                eqs[write]->source = (ibps_itr)->second;
                ++write;
            }
        }
        sort(eqs,eqs+write,Smaller2); // sorting them all


        while (true) {
            bool changed = false;
            // will be repeating untill no change
            for (int run=0;run!=write;++run) {
                int run2 = run+1; // going for internal cycle to kill same highest power
                while ((run2!=write) && (eqs[run]->terms[eqs[run]->length-1]->p == eqs[run2]->terms[eqs[run2]->length-1]->p)) {
                    COEFF c;
                    #ifdef PRIME

                    #else
                        c.s = "-(" + eqs[run2]->terms[eqs[run2]->length-1]->c.s + ")/(" + eqs[run]->terms[eqs[run]->length-1]->c.s + ")";
                    #endif
                    equation* result = add_eq(eqs[run2],eqs[run],c);

                    // what if it got cancelled?
                    #ifndef PRIME
                        normalize_eq(result,thread_number);
                        sort(result->terms,result->terms + result->length,MONOM_smaller);
                        /*if (result->length>100000) {
                            throw 1;
                        }*/
                    #endif

                    if ((result->length)==0) {
                        delete result;
                        result = NULL;
                    } else if ((result->terms[result->length-1]->p.s_number()!=ssector_number) || (result->terms[result->length-1]->p.virt())) {
                        // got reduced out of the sector
                        delete result;
                        result = NULL;
                    } else {

                        // here we need to try to split an equation !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                        int pos = 0;
                        while ((result->terms[pos]->p.s_number()!=ssector_number) || (result->terms[pos]->p.virt())) ++pos;

                        if ((pos!=0) &&  (pos!=result->length-1)) {
                            // starting the split
                            #ifdef PRIME

                            #else

                                // virts_temp gets the old value, then virts_number gets increased
                                uint64_t virts_temp = __sync_fetch_and_add_8(&virts_number,1);
                                point p(common::ssectors[ssector_number],virts_temp); // virtual

                                vector<pair<point,COEFF> > terms;
                                terms.reserve(pos+1);
                                for(unsigned int i = 0; i!= pos; ++i) {
                                    terms.push_back(make_pair(result->terms[i]->p,result->terms[i]->c));
                                }

                                COEFF c;
                                c.s = "-1";
                                terms.push_back(make_pair(p,c));
                                p_set<vector<pair<point,COEFF> >::const_iterator >(p,pos+1,terms.begin(),terms.end(),2*positive_index(common::ssectors[ssector_number]),0);
                                // wrote to database a virtual expression, now have to replace the start in eq

                                result->terms[0]->p = p;
                                c.s = "1";
                                result->terms[0]->c = c;

                                if (pos!=1) {
                                    for(unsigned int i = pos; i!= result->length; ++i) {
                                        result->terms[i-pos+1] = result->terms[i];
                                    }
                                    result->length -= (pos-1);
                                }

                            #endif
                        }

                    }


                    //if (result==NULL) cout<<"!"<<endl;
                    delete eqs[run2];
                    eqs[run2] = result;
                    changed = true;
                    ++run2;
                }
                // here run2 stands at first non-equal
                run = run2 - 1;
            }
            int bad = -1;
            /*
            for (int run=0;run!=write;++run) {
                if (eqs[run]!=NULL) {
                            cout<<run<<" | "<<eqs[run]->length<<" ! ";
                            if (eqs[run]->length > 10000) cout<<"!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!";
                } else {
                    cout<<"@"<<run<<endl;
                    bad = run;
                }

            }*/
            //cout<<endl;
            //cout<<write<<endl;
            if (changed) {
                int dif = 0;
                for (int run=0;run!=write;++run) {
                    if (eqs[run]!=NULL) {
                        if (dif) eqs[run-dif] = eqs[run];
                    } else {
                        ++dif;
                    }
                }

                write -= dif;

                //if (bad == 49) {
                //    cout<<"here"<<endl;
                //    sort(eqs,eqs+write,Smaller2);
                //} else
                    sort(eqs,eqs+write,Smaller2); // sorting them all again to use Kira strategy

                //cout<<"!!!!!!!"<<endl;

                //while ((write!=0) && (eqs[write-1] == NULL)) --write;
                // they got cancelled out and sorted to top, decreasing the number
            } else {
                break;
            }
        }

        // now we are supposed to have all different, are we? the catch is that we switched off masking
        // let's write all to database

        for (int run=0;run!=write;++run) {

            const point& p =  eqs[run]->terms[eqs[run]->length-1]->p;
            if ((p.s_number()!=ssector_number) || (p.virt())) {
                delete eqs[run];
                continue;
            }

            //vector<point> monoms=p_get_monoms(p,ssector_number);
            if (!p_is_empty(p,ssector_number)) {
                // it got reduced to something lower than current with a table
                delete eqs[run];
                continue;
            }

            #ifdef PRIME

            #else

                vector<pair<point,COEFF> > terms;
                terms.reserve(eqs[run]->length);
                for(unsigned int i = 0; i!= eqs[run]->length; ++i) {
                    terms.push_back(make_pair(eqs[run]->terms[i]->p,eqs[run]->terms[i]->c));
                    //cout<<eqs[run]->terms[i]->p<<endl;
                }
                split(terms,ssector_number);
                ++used_number;

            #endif


            delete eqs[run];
        }

        free(eqs);
/*
        for(vector<pair<point,pair<point_fast,unsigned short> > >::const_iterator ibps_itr = ibps_vector.begin();ibps_itr != ibps_vector.end();++ibps_itr) {

            if (common::print_step!=0) {
                ++print_counter;
                if (print_counter%common::print_step == 0) {
                    cout<<"Sector "<<ssector_number<<": "<<print_counter<<"/"<<eqs_number<<endl;
                }
            }
            auto itr2 = ibps_itr;
            int k;
            int write;




            if (hint_exists) {
                // just generating the first equation from hint
                unsigned short i = (ibps_itr)->second.second;
                const point_fast& p = (ibps_itr)->second.first;
                apply(sscc[i],mm[i],p,sector_fast,n,eqs,thread_number);
                write = 1; //there is just one equation
            }
            else { // moving untill the highest member is changed
                int dist = 0;
                write = 0;
                while ((itr2!=ibps_vector.end()) && (itr2->first == ibps_itr->first)) {
                    ++itr2;
                    ++dist;
                }

                eqs = (equation**)malloc(sizeof(equation*)*dist); // with same highest member
                for (k=0;k!=dist;++k) {

                    unsigned short i = (ibps_itr+k)->second.second;
                    const point_fast& p = (ibps_itr+k)->second.first;
                    eqs[write] = NULL;
                    // apply will call new
                    apply(sscc[i],mm[i],p,sector_fast,n,eqs+write,thread_number);
                    // generating
                    if (eqs[write]) {
                        eqs[write]->source = (ibps_itr+k)->second;
                        ++write;
                    }
                }
                sort(eqs,eqs+write,Smaller2); // sorting those with same highest member
            }

            for (k=0;k!=write;++k) {  //cycle of same starting point
                map<point,vector<pair<point,COEFF> >,indirect_more,ALLOCATOR1 > to_test;
                for(unsigned int i = 0; i!= eqs[k]->length; ++i) {
                    vector<pair<point,COEFF> > v;
                    to_test.emplace(eqs[k]->terms[i]->p,v);
                }

                bool has_high = express_and_pass_back(to_test,ssector_number,thread_number);

                if (!has_high) {
                    delete eqs[k];
                    continue;
                }


                if (common::hint && !hint_exists) {
                    unsigned short i = eqs[k]->source.second;
                    point_fast& p = eqs[k]->source.first;
                    if (used_number) out<<","<<endl;
                    out<<"{{";
                    for (unsigned j=0;j!=common::dimension-1;++j) {
                        out<<(int)p.buf[j]<<",";
                    }
                    out<<(int)p.buf[common::dimension-1]<<"}"<<","<<i<<"}";
                }

                ++used_number;

                vector<pair<point,COEFF> > terms;
                terms.reserve(eqs[k]->length);
                for(unsigned int i = 0; i!= eqs[k]->length; ++i) {
                    terms.push_back(make_pair(eqs[k]->terms[i]->p,eqs[k]->terms[i]->c));
                }


                apply_table(terms,true,false,ssector_number,sector_level,thread_number);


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
*/
        if (common::hint) {
            if (hint_exists) {
                in.close();
            } else { //{
                out<<"}"<<endl;
                out.close();
            }
        }

        __sync_fetch_and_add_8(&eqs_number_global,eqs_number);
        __sync_fetch_and_add_8(&used_number_global,used_number);

        sem_post(level_done_sem);
    }

    return NULL;

}


// remove unneeded integrals after the sector is over
void clear_sector(unsigned short sn,set<point,indirect_more>* ivpl) {
    //return;

    // if we do not clear, there are too many extra entries in the database for relations we started solving
    // and they hurt at the substitution stage... unless we rewrite it with finding a list of needed for higher and then building the tree

    // and since we clear, the rules points are marked as absolutely needed

    int64_t records2;
    records2=kcdbcount(common::points[sn]);
    double records2log;
    records2log=log2(records2);
    if (common::memory_db)
    cout<<"Database "<<sn<<" has size "<<GBsize(kcdbsize(common::points[sn]))<<" and "<<records2<<" entries (log = "<<records2log<<")"<<endl;
    else
    cout<<"Database "<<sn<<" has size "<<GBsize(realsize(common::points[sn]))<<" and "<<records2<<" entries (log = "<<records2log<<")"<<endl;
    if (common::keep_all) return;

    if (ivpl!=NULL) {

        kyotocabinet::PolyDB* pdb = (kyotocabinet::PolyDB*)common::points[sn];
        class VisitorImpl : public kyotocabinet::DB::Visitor {
            // call back function for an existing record
            const char* visit_full(const char* kbuf, size_t ksiz, const char* vbuf, size_t vsiz, size_t *sp) {
                if (ksiz<24) return NOP;

                point test= *((point *) kbuf);
                if (ivpl->find(test)==ivpl->end()) {
                    return REMOVE;
                } else return NOP;
            }
            // call back function for an empty record space
            const char* visit_empty(const char* kbuf, size_t ksiz, size_t *sp) {
                return NOP;
            }
        public:
            unsigned short sn;
            set<point,indirect_more>* ivpl;

        } visitor;

        visitor.sn=sn;
        visitor.ivpl=ivpl;

        if (!pdb->iterate(&visitor, false)) {
            cerr << "iterate error: " << sn << endl;
            throw 1;
        }
    };


}


// clear garbage at backward stage
void clear_on_substitutions(int clev,int last_level) {
    //cout<<"Clearing in "<<clev<<" started"<<endl;
    open_database(common::points+clev,common::msiz,clev);
    kyotocabinet::PolyDB* pdb = (kyotocabinet::PolyDB*)common::points[clev];
    kyotocabinet::HashDB* hdb = (kyotocabinet::HashDB*)pdb->db_;


    class VisitorImpl : public kyotocabinet::DB::Visitor {
        // call back function for an existing record
        const char* visit_full(const char* kbuf, size_t ksiz, const char* vbuf, size_t vsiz, size_t *sp) {
            //point test= *((point *) kbuf);
            if (ksiz<24) return NOP;
            if ((vsiz!=0) && (((unsigned short *)vbuf)[0]!=0)
            //&& (static_s.find(test)==static_s.end())
            && (((unsigned char *)vbuf)[2]<=2*visitor_last_level)) {
                // it's not really right, but we do not use it  (but I do not really remember how clearing on substitutions works)

                return REMOVE;
            }
            else return NOP;
        }
        // call back function for an empty record space
        const char* visit_empty(const char* kbuf, size_t ksiz, size_t *sp) {
            return NOP;
        }
    public:
        //set<point*,indirect_more> static_s;
        int visitor_last_level;
    } visitor;
    //visitor.static_s=s;
    visitor.visitor_last_level=last_level;



    if (!pdb->iterate(&visitor, false)) {
        cerr << "iterate error: " << clev << endl;
        throw 1;
    }

    if (!common::memory_db)                                        kcdbsync(common::points[clev],true,NULL,NULL);


    if (!common::memory_db)                                        hdb->defrag(0);




    //cout<<"Clearing in "<<clev<<" done"<<endl;

    close_database(common::points+clev,clev);

}

void perform_substitution(unsigned short thread_number,unsigned short ssector_number) {

    timeval start_timeP,stop_timeP;
    gettimeofday(&start_timeP,NULL);


    cout<<"THREAD "<<thread_number<<": ";
    cout<<"Substituting in {"<<common::global_pn<<",";
    print_vector(common::ssectors[ssector_number]);
    cout<<"} "<<ssector_number<<endl;





    open_database(common::points+ssector_number,common::msiz,ssector_number);

    kyotocabinet::PolyDB* pdb = (kyotocabinet::PolyDB*)common::points[ssector_number];
    class VisitorImpl : public kyotocabinet::DB::Visitor {
        // call back function for an existing record
        const char* visit_full(const char* kbuf, size_t ksiz, const char* vbuf, size_t vsiz, size_t *sp) {
            if (print_step!=0) {
                ++print_counter;
                if (print_counter%print_step == 0) {
                    cout<<"Thread "<<thread_number<<", sector "<<ssector_number<<": "<<print_counter<<"/"<<total<<endl;
                }
            }
            if (ksiz<24) return NOP;
            point test= *((point *) kbuf);
            //cout<<test<<": "<<(int)(((unsigned char *)vbuf)[2])<<endl;
            if (((unsigned char *)vbuf)[2]<=level) return NOP;
            if (test.s_number()==ssector_number) s.insert(test);
            return NOP;
        }
        const char* visit_empty(const char* kbuf, size_t ksiz, size_t *sp) {
            return NOP;
        }

    public:
        int print_counter;
        set<point,indirect_more> s;
        unsigned short ssector_number;
        unsigned short level;
        int print_step;
        int total;
        unsigned short thread_number;
    } visitor;


    if (common::keep_all) {
        visitor.level = (1-in_lsectors(ssector_number)) + 2*positive_index(common::ssectors[ssector_number]);
    } else {
        visitor.level = 0;
        // if we do not keep all entries, we just can pick all
    }
    visitor.ssector_number = ssector_number;
    visitor.print_counter = 0;
    visitor.print_step = common::print_step;
    visitor.total = pdb->count();
    visitor.thread_number = thread_number;
    //cout<<visitor.level<<endl;
    if (!pdb->iterate(&visitor, false)) {
        cerr << "iterate error: " << ssector_number << endl;
        throw 1;
    }
    set<point,indirect_more>&needed=visitor.s;


    set<point> no;
    set<point,indirect_more>::reverse_iterator ritr;
    if (common::keep_all) {
        ritr = expressed_by(needed,no,ssector_number,NULL);  // if all entries are kept we have to pick the remaining
    } else
        ritr = needed.rbegin();



    pass_back(0,needed,ritr,false,ssector_number);

    // clearing here
    gettimeofday(&stop_timeP,NULL);
    cout<<"THREAD "<<thread_number<<" ("<<needed.size()<<" integrals): substituted ("<<((stop_timeP.tv_sec-start_timeP.tv_sec)+(double)(stop_timeP.tv_usec-start_timeP.tv_usec)/1000000.0)<<" seconds)."<<endl;



    class ClearingVisitorImpl : public kyotocabinet::DB::Visitor {
        // call back function for an existing record
        const char* visit_full(const char* kbuf, size_t ksiz, const char* vbuf, size_t vsiz, size_t *sp) {
            if (print_step!=0) {
                ++print_counter;
                if (print_counter%print_step == 0) {
                    cout<<"Thread "<<thread_number<<", sector "<<ssector_number<<": "<<print_counter<<"/"<<total<<endl;
                }
            }
            if (ksiz<24) return NOP;
            point test= *((point *) kbuf);
            //cout<<test<<": "<<(int)(((unsigned char *)vbuf)[2])<<endl;
            if (((unsigned char *)vbuf)[2]<=level) {
                ++removed;
                return REMOVE;
            }
            //if (test.s_number()==ssector_number) s.insert(test);
            return NOP;
        }
        const char* visit_empty(const char* kbuf, size_t ksiz, size_t *sp) {
            return NOP;
        }

    public:
        int print_counter;
        set<point,indirect_more> s;
        unsigned short ssector_number;
        unsigned short level;
        int print_step;
        int total;
        int removed;
        unsigned short thread_number;
    } clearing_visitor;


    if (common::keep_all) {
        clearing_visitor.level = 0;

    } else {
        clearing_visitor.level = (1-in_lsectors(ssector_number)) + 2*positive_index(common::ssectors[ssector_number]);
        // if we do not keep all entries, we just can pick all
    }
    clearing_visitor.ssector_number = ssector_number;
    clearing_visitor.print_counter = 0;
    clearing_visitor.print_step = common::print_step;
    clearing_visitor.total = pdb->count();
    clearing_visitor.thread_number = thread_number;
    clearing_visitor.removed = 0;
    //cout<<visitor.level<<endl;
    if (!pdb->iterate(&clearing_visitor, false)) {
        cerr << "iterate error on clearing: " << ssector_number << endl;
        throw 1;
    }




    close_database(common::points+ssector_number,ssector_number);

    if (common::cpath!="") {
        if (common::cpath_on_substitutions) copy_database(ssector_number,false);
    }

    gettimeofday(&stop_timeP,NULL);


    cout<<"THREAD "<<thread_number<<" ("<<needed.size()<<" integrals): removed "<<clearing_visitor.removed<<", totally ("<<((stop_timeP.tv_sec-start_timeP.tv_sec)+(double)(stop_timeP.tv_usec-start_timeP.tv_usec)/1000000.0)<<" seconds)."<<endl;


}





// runs the flame child
void run_child(int* pipe_from_child,int* pipe_to_child,int test_sector,int thread_ready) {
    close(pipe_from_child[0]);
    close(pipe_to_child[1]);


    char *nargv[8];
    char par0[200];
    #ifdef PRIME
        strcpy(par0,(common::FIRE_folder + "FLAME5p").c_str());
    #else
        strcpy(par0,(common::FIRE_folder + "FLAME5").c_str());
    #endif
    char par1[16];
    if (common::change_tables_name) {
        if (common::change_tables_name_d)
            sprintf(par1,"%hu-%hu",common::d_value,common::prime_number);
        else
            sprintf(par1,"%hu",common::prime_number);
    } else {
        sprintf(par1,"-c");
    }
    //cout<<par1<<endl;
    char par2[200];
    strcpy(par2,common::config_file.c_str());
    char par3[10];
    sprintf(par3,"%d",test_sector);
    char par4[10];
    sprintf(par4,"%d",thread_ready);
    char par5[10];
    sprintf(par5,"%d",pipe_from_child[1]);
    char par6[10];
    sprintf(par6,"%d",pipe_to_child[0]);
    char *par7 = (char*) 0;

    nargv[0] = par0;
    nargv[1] = par1;
    nargv[2] = par2;
    nargv[3] = par3;
    nargv[4] = par4;
    nargv[5] = par5;
    nargv[6] = par6;
    nargv[7] = par7;
    int rc = execv(par0, nargv);
    printf ("CHILD LAUNCH ERROR: rc = %d, errno = %d\n", rc, errno);
    perror("execve");
    throw 1;
}




// that is the master thread watcing the child and using fermat for it
void watch_child(int* pipe_from_child,int* pipe_to_child,int test_sector,int thread_ready,pid_t pid) {
    int status;

    close(pipe_from_child[1]);
    close(pipe_to_child[0]);
    FILE* stream_from_child = fdopen(pipe_from_child[0],"r");
    if (stream_from_child==NULL) {
        cerr<<"Could not open stream from child"<<endl;
        throw 1;
    }
    FILE* stream_to_child = fdopen(pipe_to_child[1],"w");
    if (stream_to_child==NULL) {
        cerr<<"Could not open stream to child"<<endl;
        throw 1;
    }

    string in;
    int buf_size = 3;
    char* buf = (char*)malloc(buf_size);


    while  (true) {
        read_from_stream(&buf, &buf_size, stream_from_child);
        if (feof(stream_from_child)) break;
        int len;
        s2i(buf,len);

        list<pair<int,pair<point,string> > > to_submit;

        // creating list to sumbit
        for (int i=0;i!=len;++i) {
            read_from_stream(&buf, &buf_size, stream_from_child);
            buf[strlen(buf)-1] = '\0';
            string ss = (buf+48);
            to_submit.push_back(pair<int,pair<point,string> >(thread_ready,pair<point,string>(point(buf),ss)));
        }

        // submitting all
        pthread_mutex_lock(equation::f_submit_mutex+(thread_ready%common::f_queues));
        for (list<pair<int,pair<point,string> > >::iterator itr=to_submit.begin();itr!=to_submit.end();++itr) equation::f_jobs[(thread_ready%common::f_queues)].push_back(*itr);
        pthread_mutex_unlock(equation::f_submit_mutex+(thread_ready%common::f_queues));

        // indicate the f workers they can start
        for (int i=0;i!=len;++i) sem_post(equation::f_submit_sem[(thread_ready%common::f_queues)]);

        // waiting for results and sending them back
        while (len!=0) {
            sem_wait(equation::f_receive_sem[thread_ready]);
            pthread_mutex_lock(equation::f_receive_mutex+thread_ready);
            pair<point,string> res=*(equation::f_result[thread_ready].begin());
            equation::f_result[thread_ready].pop_front();
            pthread_mutex_unlock(equation::f_receive_mutex+thread_ready);

            char rbuf[49];
            rbuf[48] = '\0';
            res.first.safe_string(rbuf);

            fputs(rbuf,stream_to_child);
            fputs(res.second.c_str(),stream_to_child);
            fputs("\n",stream_to_child);
            fflush(stream_to_child);
            --len;
        }



    }


    free(buf);

    //fputs("Hello from parent!\n",stream_to_child);
    //fflush(stream_to_child);

    pid_t return_value = waitpid(pid, &status, 0);

    if (!WIFEXITED(status)) {
        cerr<<"Child "<<test_sector<<" exited abnormally"<<endl<<status<<endl;
        cout<<WIFSIGNALED(status)<<endl;
        cout<<WTERMSIG(status)<<endl;
        cout<<WIFEXITED(status)<<endl;
        cout<<WIFSTOPPED(status)<<endl;
        throw 1;
    }

    fclose(stream_from_child);
    fclose(stream_to_child);
}


list<int> remote_done_sectors; // in child only





// worker. either forward reduction or substitution  // it is inside the main routine, remote or local
void* worker_thread(void * par) {



    int test_sector;

    unsigned short thread_ready=((unsigned short*) par)[0];


    while (true) {
        sem_wait(worker_sem); // we wait untill there is some job
        if (worker_stop) break; // time to stop
        pthread_mutex_lock(&worker_mutex); // we lock the mutex to work with the list
        test_sector = *(worker_tasks.begin()); // take the sector to work with
        worker_tasks.pop_front(); // remove it from the queue
        pthread_mutex_unlock(&worker_mutex); // we unlock it. other threads can pick up jobs

        if ((common::cpath!="") && (common::remote_worker)) {   // we need the file here locally
            copy_database(abs(test_sector),true);
        }

        timeval start_timeA,stop_timeA;
        gettimeofday(&start_timeA,NULL);

        int pipe_from_child[2];
        int pipe_to_child[2];
        if (pipe(pipe_from_child)<0) {
            perror("pipe");
            throw 1;
        }
        if (pipe(pipe_to_child)<0) {
            perror("pipe");
            throw 1;
        }

        pid_t pid = fork();

        if (pid == -1) {
            cerr<<"Error on fork"<<endl;
            throw 1;
        } else if (pid > 0) {
            watch_child(pipe_from_child,pipe_to_child,test_sector,thread_ready,pid);
        } else {
            run_child(pipe_from_child,pipe_to_child,test_sector,thread_ready);
            // we do not get out here
        }

        if (common::remote_worker) {
            pthread_mutex_lock(&worker_mutex); // we lock the mutex to work with the list
            remote_done_sectors.push_back(test_sector); // fill the list of done sectors for the remote
            pthread_mutex_unlock(&worker_mutex); // we unlock it. other threads can pick up jobs
        }



        gettimeofday(&stop_timeA,NULL);

        __sync_fetch_and_add_8(&common::thread_time,1000000*(stop_timeA.tv_sec-start_timeA.tv_sec)+(stop_timeA.tv_usec-start_timeA.tv_usec));

        sem_post(worker_done_sem); // job is done

    }




}


// when we start it, socket_reader always waits for "Done" from the child, indicating that another work is done
// the socket_writer always waits fora job to appear, when it is ready, writes it to the child

// in the end we set worker_stop, connect to ourself and send "Done" to the socket listen_thread
// it writes posts sem_worker for each socket_writer
// the socket_writer sends 0 to the child and stops
// master_receiver_thread on child recieve 0, breaks from the cycle, sets worker_stop, posts worker_done_sem (adding 0 to the list of done)
// work_with_master still send "0" to the parent, breaks from the cycle, joins master_receiver
// the child ends
// socket_reader receives "done", but because of worker_done breaks from the cycle and stops
// socket_listen_thread joins both
// evaluate joins socket_listen


map<int,set<int> > remote_tasks; // first in map is socket number
map<int,pthread_cond_t*> remote_signals; // the remote thread has free workers

void* socket_reader_thread(void * par) {   // parent reading from child
    char buffer[256];
    bzero(buffer,256);

    int current_socket = *((int *) par);

    while (true) {
        char* pos = buffer;
        bzero(buffer,256);
        while (true) {
            int n = read(current_socket,pos,1);
            if (*pos == '\n') {
                *pos = '\0';
                break;
            }
            ++pos;
        }
        int current_sector;
        s2i(buffer,current_sector);

        if (current_sector==0) break;

        cout<<"!!!!!!!!! Child finished job "<<current_sector<<endl;
        if (worker_stop) break;


        if ((common::cpath!="")) {   // we need the file here back again after the child put it to the storage and finished
            copy_database(abs(current_sector),true);
        }

        sem_post(worker_done_sem);      // work finished by socket worker
        pthread_mutex_lock(&worker_mutex); // we will reduce the set of remote jobs
        map<int,set<int> >::iterator itr = remote_tasks.find(current_socket);
        set<int> temp = itr->second;
        if (temp.size()==common::threads_number) {  // the child was full and now has a slot
            map<int,pthread_cond_t* >::iterator itr = remote_signals.find(current_socket);
            pthread_cond_signal(itr->second); // signal the submitter that it can again wait for a job
        }
        temp.erase(current_sector);  // the done sector
        itr->second = temp;
        pthread_mutex_unlock(&worker_mutex);
    }

}




void* socket_writer_thread(void * par) {  // parent writing to child
    char buffer[256];
    bzero(buffer,256);

    int current_socket = *((int *) par);


    while (true) {
        sem_wait(worker_sem); // we wait untill there is some job
        if (worker_stop || child_stop) { // time to stop
            if (child_stop) sem_post(worker_sem); // if it is the child job it refuses the task and sends it further
            sprintf(buffer,"0\n"); // indication to stop for the worker
            int n = write(current_socket,buffer,strlen(buffer)); // write it
            break;
        }

        pthread_mutex_lock(&worker_mutex); // we lock the mutex to work with the list
        int test_sector = *(worker_tasks.begin()); // take the sector to work with
        worker_tasks.pop_front(); // remove it from the queue
        pthread_mutex_unlock(&worker_mutex); // unlock for now, we need to copy the file

        if (common::cpath!="") {
            copy_database(abs(test_sector),false);
        }

        pthread_mutex_lock(&worker_mutex); // lock again
        cout<<"!!!!!!!!! Going to send job to child"<<endl;
        set<int> temp;
        if (test_sector!=0) {
            //  we have to store the number
            map<int,set<int> >::iterator itr = remote_tasks.find(current_socket);
            temp = itr->second;
            temp.insert(test_sector);
            itr->second = temp;
        }
        sprintf(buffer,"%d\n",test_sector); // prepare sector number as a string
        int n = write(current_socket,buffer,strlen(buffer)); // write it to the socket
        cout<<"!!!!!!!!! Sent job "<<test_sector<<" to child"<<endl;

        if (temp.size()==common::threads_number) {
            map<int,pthread_cond_t* >::iterator itr = remote_signals.find(current_socket);
            cout<<"!!!!!!!!! Child cannot accept more jobs"<<endl;
            pthread_cond_wait(itr->second, &worker_mutex);  // we simultaneously unlock the mutex and start waiting on the signal, that will be produced by a reader on the first "done"
            cout<<"!!!!!!!!! Child ready to accept again"<<endl;
        }   // upon receiving the signal we will lock the mutex again

        pthread_mutex_unlock(&worker_mutex); // we unlock it. other threads can pick up jobs

    }


}

void* socket_listen_thread(void * par) {
    struct sockaddr_in serv_addr;
    int sockfd;

    sockfd = socket(AF_INET, SOCK_STREAM, 0);
    if (sockfd < 0) {
        cout<<"ERROR opening socket"<<endl;
        throw 1;
    }
    int enable = 1;
    if (setsockopt(sockfd, SOL_SOCKET, SO_REUSEADDR, &enable, sizeof(int)) < 0) {
        cout<<"ERROR setting reuse"<<endl;
        throw 1;
    }

    bzero((char *) &serv_addr, sizeof(serv_addr));

    serv_addr.sin_family = AF_INET;
    serv_addr.sin_addr.s_addr = INADDR_ANY;
    serv_addr.sin_port = htons(common::port);

    if (bind(sockfd, (struct sockaddr *) &serv_addr, sizeof(serv_addr)) < 0) {
        cout<<"ERROR on binding port "<<common::port<<", we won't be accepting child connections!"<<endl;
        return NULL;
    }

    listen(sockfd,5);


    struct sockaddr_in cli_addr[MAX_SOCKET_THREADS];
    socklen_t  clilen[MAX_SOCKET_THREADS];
    int newsockfd[MAX_SOCKET_THREADS];
    pthread_t socket_writer[MAX_SOCKET_THREADS];
    pthread_t socket_reader[MAX_SOCKET_THREADS];
    pthread_cond_t socket_signals[MAX_SOCKET_THREADS];

    int current_node = 0;
    while (true) {
        clilen[current_node] = sizeof(cli_addr[current_node]);
        newsockfd[current_node] = accept(sockfd, (struct sockaddr *) cli_addr+current_node, clilen+current_node);
        if (newsockfd[current_node] < 0) {
            cout<<"ERROR on accept"<<endl;
            throw 1;
        }

        char buffer[256];
        bzero(buffer,256);
        int n = read(newsockfd[current_node],buffer,255);



        if (!strcmp(buffer,"Stop")) {
            break;
        } else if (strcmp(buffer,"FIRE!!!")) {
            cout<<"!!!!Unexpected greeting from the worker, waiting for FIRE!!!"<<endl;
            cout<<"Greeting was "<<buffer<<endl;
            break;
        }
        set<int> temp_set;
        remote_tasks.emplace(newsockfd[current_node],temp_set);
        remote_signals.emplace(newsockfd[current_node],socket_signals+current_node);

        pthread_create(socket_writer+current_node, NULL, socket_writer_thread, (void*) (newsockfd+current_node));
        pthread_create(socket_reader+current_node, NULL, socket_reader_thread, (void*) (newsockfd+current_node));
        ++current_node;

    }

    cout<<"Closing socket "<<current_node<<endl;
    close(newsockfd[current_node]);


    for (int i=0;i!=current_node;++i) {
        sem_post(worker_sem);   // for socket_worker to stop
    }

    for (int i=0;i!=current_node;++i) {
        cout<<"Closing socket "<<i<<endl;
        close(newsockfd[i]);
        cerr<<"Closed socket "<<i<<endl;
        sleep(1);
        pthread_join(socket_writer[i], NULL);
        pthread_join(socket_reader[i], NULL);


    }



    close(sockfd);

    cout<<"Return in socket_listen_thread"<<endl;
    return 0;
}



void* master_receiver_thread(void * par) {   // child reads from parent
    int sockfd = *((int*) par);
    int n;
    while (true) {
        char buffer[256];
        bzero(buffer,256);
        char* pos = buffer;
        while (true) {
            n = read(sockfd,pos,1);
            if (*pos == '\n') {
                *pos = '\0';
                break;
            }
            ++pos;
        }
        int current_sector;
        s2i(buffer,current_sector);

        if (current_sector==0) {
            cout<<"Stopping remote worker"<<endl;
            cout<<"Received message: "<<buffer<<endl;
            break;
        }
        cout<<"Remote worker received sector "<<current_sector<<endl;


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
}

void work_with_master() {



    int pid = (int) getpid();
    char sname[128];
    char rname[128];
    sprintf(sname,"%s:FIRE_w%d",common::username,pid);
    worker_sem = sem_open(sname, O_CREAT|O_EXCL, 0666, 0);
    sprintf(rname,"%s:FIRE_d%d",common::username,pid);
    worker_done_sem = sem_open(rname, O_CREAT|O_EXCL, 0666, 0);



    int just_i[MAX_THREADS];

    // we open the child threads like in evaluate

    for (int i=0;i!=common::threads_number;++i) just_i[i] = i;
    for (int i=0;i!=common::threads_number;++i) pthread_create(worker+i, NULL, worker_thread, (void*) (just_i+i));


    // connect to master process at another node

    int sockfd, portno, n;
    struct sockaddr_in serv_addr;
    struct hostent *server;


    struct in_addr ipv4addr;



    sockfd = socket(AF_INET, SOCK_STREAM, 0);

    if (sockfd < 0) {
        cout<<"ERROR opening socket"<<endl;
        throw 1;
    }


    string filename;
    if (common::cpath!="")
    filename = common::cpath+"IP";
    else
    filename = common::path+"IP";

    string fbuffer;


    while(true) {
        FILE *file;
        if (file = fopen(filename.c_str(), "r"))
        {
            fclose(file);
            ifstream  src(filename.c_str(), ios::binary);
            getline(src,fbuffer);
            int result = inet_pton(AF_INET, fbuffer.c_str(), &ipv4addr);
            if (result!=0)
            break;
            else
            cout<<"Incorrect IP"<<endl;
        }
        else cout<<"Waiting for IP file"<<endl;
        sleep(1);
    }

    cout<<"Read from IP file: "<<fbuffer<<endl;
    // "129.13.38.172"


    server = gethostbyaddr(&ipv4addr, sizeof ipv4addr, AF_INET);


    //server = gethostbyname("localhost");
    if (server == NULL) {
        fprintf(stderr,"ERROR, no such host\n");
        throw 1;
    }
    bzero((char *) &serv_addr, sizeof(serv_addr));
    serv_addr.sin_family = AF_INET;
    bcopy((char *)server->h_addr,
    (char *)&serv_addr.sin_addr.s_addr,
    server->h_length);
    serv_addr.sin_port = htons(common::port);

    while (connect(sockfd,(struct sockaddr *) &serv_addr,sizeof(serv_addr)) < 0) {
        cout<<"Waiting for connection"<<endl;
        sleep(1);
    }


    // create a thread for receiving tasks from master
    pthread_t master_receiver;
    pthread_create(&master_receiver, NULL, master_receiver_thread, (void*) &sockfd);


    char buffer[256];
    bzero(buffer,256);

    sprintf(buffer,"FIRE!!!");
    n = write(sockfd,buffer,8);

    while (true) {

        sem_wait(worker_done_sem);  // we wait while the worker says it's done

        pthread_mutex_lock(&worker_mutex); // we lock the mutex to work with the list
        int test_sector = *(remote_done_sectors.begin()); // fill the list of done sectors for the remote
        remote_done_sectors.pop_front();
        pthread_mutex_unlock(&worker_mutex); // we unlock it. other threads can pick up jobs

        cout<<"Going to send done "<<test_sector<<" to parent"<<endl;
        sprintf(buffer,"%d\n",test_sector);    // and send it to the master node; even at the end to stop the master
        n = write(sockfd,buffer,strlen(buffer));
        cout<<"Sent done to parent"<<endl;


        if (worker_stop) break;
    }

    // close the receiver thread
    pthread_join(master_receiver,NULL);

    // we close the child worker threads

    for (int i=0;i!=common::threads_number;++i) sem_post(worker_sem);
    for (int i=0;i!=common::threads_number;++i) pthread_join( worker[i], NULL);
    sem_unlink(sname);
    sem_unlink(rname);



}






void Evaluate_reverse(map<unsigned short,set<vector<unsigned int> > > global_levels) {
    // the one-pass version
    // global_levels is a map from the set of sectors to the set of levels in this sector

    // dp we need them?
    common::eqs_max = 0;
    common::eqs_cur = 0;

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

    for (int i=0;i!=common::threads_number;++i) just_i[i] = i;
    // now we start the reverse worker thread
    for (int i=0;i!=common::threads_number;++i) pthread_create(worker+i, NULL, worker_thread, (void*) (just_i+i));


    int last_level=1;  // or should it be some other number ???

    // measure time anyway
    timeval start_time,subst_time,stop_time;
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


            for (sector_set_this_level_itr=sector_set_this_level.begin();sector_set_this_level_itr!=sector_set_this_level.end();++sector_set_this_level_itr) {

                unsigned short test_sector=*sector_set_this_level_itr;

                open_database(common::points+test_sector,common::msiz,test_sector);

                map<unsigned short,set<vector<unsigned int> > >::iterator gitr = global_levels.find(test_sector);
                set<vector<unsigned int> > levels = gitr->second;


                map<unsigned short,pair<set<vector<unsigned int> >,unsigned short> > needed_lower;
                // set of levels and coordinate

                vector<t_index> svector = common::ssectors[test_sector];
                for (int i =0;i!=svector.size();++i) {
                    vector<t_index> nvector = svector;
                    if (svector[i]==1) {
                        nvector[i]=-1;
                        unsigned short new_sector = sector_number(nvector);
                        if (new_sector!=0) {
                            // moving down there
                            set<vector<unsigned int> > levels_lower;
                            for (set<vector<unsigned int> >::iterator litr = levels.begin(); litr != levels.end(); ++litr) {
                                vector<unsigned int> llevel = *litr;
                                levels_lower.insert(llevel);
                                llevel[0]++;
                                levels_lower.insert(llevel);
                                //I think those are not needed here
                                //llevel[0]--;
                                //llevel[1]++;
                                //levels_lower.insert(llevel);
                            }

                            needed_lower.emplace(new_sector,pair<set<vector<unsigned int> >,unsigned short>(levels_lower,i));

                        }
                    }
                }


                // we are moving entries from lower database to higher
                for (map<unsigned short,pair<set<vector<unsigned int> >,unsigned short> >::iterator itr=needed_lower.begin();itr!=needed_lower.end();++itr) {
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
                                    vector<unsigned int> lev=level(v);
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
                        set<vector<unsigned int> > levels;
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
                for (set<vector<unsigned int> >::iterator litr = levels.begin(); litr!=levels.end(); ++litr) {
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

            cout<<"Copying results from lower sectors";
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

        }  //while (inlsectors!=2)


        cout<<"FINISHED LEVEL "<<last_level<<endl;
        process_mem_usage();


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

    if (!common::memory_db) {
        //  cout<<"Maximum total size of databases: "<<GBsize(total_size)<<endl;
    }



    worker_stop = true;
    for (int i=0;i!=common::threads_number;++i) sem_post(worker_sem);


    if (common::port!=0) {

        // we connect to ourself to make the socket_listen_thread stop

        int sockfd, portno, n;
        struct sockaddr_in serv_addr;
        struct hostent *server;


        sockfd = socket(AF_INET, SOCK_STREAM, 0);

        if (sockfd < 0) {
            cout<<"ERROR opening socket"<<endl;
            throw 1;
        }

        server = gethostbyname("localhost");
        if (server == NULL) {
            fprintf(stderr,"ERROR, no such host\n");
            throw 1;
        }
        bzero((char *) &serv_addr, sizeof(serv_addr));
        serv_addr.sin_family = AF_INET;
        bcopy((char *)server->h_addr,
        (char *)&serv_addr.sin_addr.s_addr,
        server->h_length);
        serv_addr.sin_port = htons(common::port);
        if (connect(sockfd,(struct sockaddr *) &serv_addr,sizeof(serv_addr)) < 0) {
            cout<<"Error connecting"<<endl;
            throw 1;
        }
        char buffer[] = "Stop";
        //bzero(buffer,256);
        n = write(sockfd,buffer,5);


        //close(sockfd);

    }

    for (int i=0;i!=common::threads_number;++i) pthread_join( worker[i], NULL);

    if (common::port!=0) {
        pthread_join(socket_listen, NULL);
    }

    sem_unlink(sname);
    sem_unlink(rname);




} // Evaluate_reverse





// main evaluation routine

void Evaluate() {


    common::eqs_max = 0;
    common::eqs_cur = 0;


    pthread_t socket_listen;

    if (common::port!=0) {
        pthread_create(&socket_listen, NULL, socket_listen_thread, (void*) NULL);
    }







    int pid = (int) getpid();
    char sname[128];
    char rname[128];
    sprintf(sname,"%s:FIRE_w%d",common::username,pid);
    worker_sem = sem_open(sname, O_CREAT|O_EXCL, 0666, 0);
    sprintf(rname,"%s:FIRE_d%d",common::username,pid);
    worker_done_sem = sem_open(rname, O_CREAT|O_EXCL, 0666, 0);



    int just_i[MAX_THREADS];

    for (int i=0;i!=common::threads_number;++i) just_i[i] = i;
    for (int i=0;i!=common::threads_number;++i) pthread_create(worker+i, NULL, worker_thread, (void*) (just_i+i));


    int last_level=common::max_level;


    //double u=0;
    timeval start_time,subst_time,stop_time;
    gettimeofday(&start_time,NULL);







    // forward reduction level by level

    while (last_level>=common::abs_min_level) {
        int inlsectors=1;
        while (inlsectors!=-1) {
            bool inlsectorsbool=(inlsectors==0);
            inlsectors--;


            // list of sectors of this level
            set<unsigned short> sector_set_this_level;
            set<unsigned short>::reverse_iterator sector_set_this_level_itr;







            for (unsigned short test_sector = 2; test_sector <= common::max_sector; ++ test_sector) {
                vector<t_index> ssector=common::ssectors[test_sector];
                unsigned short current_level = 0;
                for (vector<t_index>::iterator itr = ssector.begin(); itr!=ssector.end(); ++itr) {
                    if (*itr==1) ++current_level;
                }
                if ((inlsectorsbool==in_lsectors(test_sector)) && (current_level == last_level) && database_exists(test_sector)) {
                    sector_set_this_level.insert(test_sector);
                }
            }





            cout<<"STARTING LEVEL "<<last_level<<"."<<inlsectors+1<<endl;


            pthread_mutex_lock(&worker_mutex);
            for (sector_set_this_level_itr = sector_set_this_level.rbegin();sector_set_this_level_itr!=sector_set_this_level.rend();++sector_set_this_level_itr) {
                worker_tasks.push_back(*sector_set_this_level_itr);  // we created the list of jobs
            }
            pthread_mutex_unlock(&worker_mutex);

            for (sector_set_this_level_itr = sector_set_this_level.rbegin();sector_set_this_level_itr!=sector_set_this_level.rend();++sector_set_this_level_itr) {
                sem_post(worker_sem); // we told the workers they can start
            }

            for (sector_set_this_level_itr = sector_set_this_level.rbegin();sector_set_this_level_itr!=sector_set_this_level.rend();++sector_set_this_level_itr) {
                sem_wait(worker_done_sem); // we need to wait untill all are ready
            }





            // here we will be writing the integral requests into lower sector databases

            map<unsigned short,set<point> > needed_lower;

            for (sector_set_this_level_itr = sector_set_this_level.rbegin();sector_set_this_level_itr != sector_set_this_level.rend();++sector_set_this_level_itr) {
                unsigned short test_sector=(*sector_set_this_level_itr);

                // first we need the needed list from each higher level database and add it to the map

                open_database(common::points+test_sector,common::msiz,test_sector);

                // we want to read out the original entry;
                int64_t new_size = kcdbincrint(common::points[test_sector],"lower_size",10,0,INT64_MIN);

                if (new_size>0) {
                    point *points=(point *)malloc(sizeof(point)*new_size);
                    if (!kcdbgetbuf(common::points[test_sector],"lower",5,(char*)points,new_size*sizeof(point))) {
                        cerr<<"Can't read"<<endl;
                        throw 1;
                    }
                    for (int i = 0; i!= new_size; ++i) {
                        add_needed(needed_lower,points[i]);
                    }
                    free(points);
                }

                common::eqs_max += kcdbincrint(common::points[test_sector],"eqs_max",7,0,INT64_MIN);
                common::eqs_total += kcdbincrint(common::points[test_sector],"eqs_tot",7,0,INT64_MIN);



                close_database(common::points+test_sector,test_sector);


            }


            for (map<unsigned short,set<point> >::iterator itr=needed_lower.begin();itr!=needed_lower.end();++itr) {

                // now we go through all sectors and fill the lower-level databases with required input

                open_database(common::points+(itr->first),common::msiz,(itr->first));

                vector<pair<point,COEFF> > t;

                for (set<point>::iterator itr2 = itr->second.begin(); itr2 != itr->second.end(); ++itr2) {
                    p_set(*itr2,t,2*last_level+inlsectors+1);
                }
                close_database(common::points+(itr->first),(itr->first));

                if (common::cpath!="") copy_database(itr->first,false);
            }


        }//while (inlsectors!=-1)


        cout<<"FINISHED LEVEL "<<last_level<<endl;
        process_mem_usage();


        last_level--;

    }



    gettimeofday(&subst_time,NULL);








    // backward substitutions level by level


    if (not common::only_masters) {

        child_stop = true;





        while (last_level<=common::max_level) {
            int inlsectors=0;
            while (inlsectors!=2) {
                bool inlsectorsbool=(inlsectors==0);

                // list of sectors of this level
                set<unsigned short> sector_set_this_level;
                set<unsigned short>::iterator sector_set_this_level_itr;




                for (int i=common::abs_min_sector;i!=common::max_sector+1;i++) {
                    if (database_exists(i) && (positive_index(common::ssectors[i])==last_level) && (in_lsectors(i)==inlsectorsbool)) {
                        sector_set_this_level.insert(i);
                    }
                }

                inlsectors++;
                if (sector_set_this_level.empty()) continue;



                fflush(stdout);

                timeval start_timeP,stop_timeP;
                gettimeofday(&start_timeP,NULL);


                for (sector_set_this_level_itr=sector_set_this_level.begin();sector_set_this_level_itr!=sector_set_this_level.end();++sector_set_this_level_itr) {

                    unsigned short test_sector=*sector_set_this_level_itr;

                    open_database(common::points+test_sector,common::msiz,test_sector);

                    __sync_fetch_and_add(&total_substituted,kcdbcount(common::points[test_sector]));

                    map<unsigned short,set<point> > needed_lower;

                    // here we read and fill needed_for for the current sector
                    int64_t new_size = kcdbincrint(common::points[test_sector],"lower_size",10,0,INT64_MIN);

                    if (new_size>0) {
                        point *points=(point *)malloc(sizeof(point)*new_size);
                        if (!kcdbgetbuf(common::points[test_sector],"lower",5,(char*)points,new_size*sizeof(point))) {
                            cerr<<"Can't read"<<endl;
                            throw 1;
                        }
                        for (int i = 0; i!= new_size; ++i) {
                            needed_for[test_sector].insert(points[i].s_number());
                            add_needed(needed_lower,points[i]);
                        }
                        free(points);
                    }


                    // we are moving entries from lower database to higher
                    for (map<unsigned short,set<point> > ::iterator itr=needed_lower.begin();itr!=needed_lower.end();++itr) {
                        open_database(common::points+itr->first,common::msiz,itr->first);

                        total_size += realsize(common::points[test_sector]);
                        for (set<point>::iterator pitr = itr->second.begin(); pitr != itr->second.end();++pitr) {
                            size_t size;
                            point p = *pitr;
                            char* res=(char *)kcdbget(common::points[itr->first],(const char*)&p,sizeof(point),&size);
                            if (res==NULL) {
                                cerr<<"Error on point transfer: "<<p.s_number()<<p<<((string)kcdbemsg(common::points[itr->first]))<<endl;
                                throw 1;
                            }
                            if (!kcdbset(common::points[test_sector],(const char*)&p,sizeof(point),res,size)) {
                                cerr<<"Can't write on point transfer"<<endl;
                                throw 1;
                            }
                            kcfree(res);
                        }
                        close_database(common::points+itr->first,itr->first);

                    }

                    close_database(common::points+test_sector,test_sector);
                    if (common::cpath!="") {
                        if (common::cpath_on_substitutions) copy_database(test_sector,false);
                    }
                }// for (sector_set_this_level_itr=sector_set_this_level.begin();sector_set_this_level_itr!=sector_set_this_level.end();++sector_set_this_level)


                gettimeofday(&stop_timeP,NULL);

                cout<<"Copying results from lower sectors";
                cout<<": "<<((stop_timeP.tv_sec-start_timeP.tv_sec)+(double)(stop_timeP.tv_usec-start_timeP.tv_usec)/1000000.0)<<" seconds."<<endl;



                pthread_mutex_lock(&worker_mutex);
                for (sector_set_this_level_itr = sector_set_this_level.begin();sector_set_this_level_itr!=sector_set_this_level.end();++sector_set_this_level_itr) {
                    worker_tasks.push_back(-(*sector_set_this_level_itr));  // we created the list of jobs
                }
                pthread_mutex_unlock(&worker_mutex);

                for (sector_set_this_level_itr = sector_set_this_level.begin();sector_set_this_level_itr!=sector_set_this_level.end();++sector_set_this_level_itr) {
                    sem_post(worker_sem); // we told the workers they can start
                }

                for (sector_set_this_level_itr = sector_set_this_level.begin();sector_set_this_level_itr!=sector_set_this_level.end();++sector_set_this_level_itr) {
                    sem_wait(worker_done_sem); // we need to wait untill all are ready
                }


                if (inlsectorsbool) cout<<"STARTING HIGHER SECTORS OF SAME LEVEL"<<endl;

            }  //while (inlsectors!=2)


            cout<<"FINISHED LEVEL "<<last_level<<endl;
            process_mem_usage();


            last_level++;
        } //while (level<=common::max_level)

        cout<<"Totally substituted "<<total_substituted<<" points"<<endl;

    }  // if making substitutions




    gettimeofday(&stop_time,NULL);




    double thread_time_here=((double)round(common::thread_time/1000))/1000;



    cout<<"STATISTICS"<<endl;

    cout<<"Total time: "<<((stop_time.tv_sec-start_time.tv_sec)+(double)(stop_time.tv_usec-start_time.tv_usec)/1000000.0)<<endl;
    cout<<"Substitution time: "<<((stop_time.tv_sec-subst_time.tv_sec)+(double)(stop_time.tv_usec-subst_time.tv_usec)/1000000.0)<<endl;
    cout<<"Thread time: "<< thread_time_here<<endl;
    //cout<<"Points with eqs (max|total): "<<common::eqs_max<<" | "<<common::eqs_total<<endl;
    // they seem to be the same
    cout<<"Points with eqs: "<<common::eqs_max<<endl;


    //process_mem_usage();
    cout<<"Maximal memory by the main process (virtual|resident): ";
    print_memory(max_vsize,0);
    cout<<" | ";
    print_memory(max_rss,1);
    cout<<endl;

    if (!common::memory_db) {
        cout<<"Maximum total size of databases: "<<GBsize(total_size)<<endl;
    }


    worker_stop = true;
    for (int i=0;i!=common::threads_number;++i) sem_post(worker_sem);


    if (common::port!=0) {

        // we connect to ourself to make the socket_listen_thread stop

        int sockfd, portno, n;
        struct sockaddr_in serv_addr;
        struct hostent *server;


        sockfd = socket(AF_INET, SOCK_STREAM, 0);

        if (sockfd < 0) {
            cout<<"ERROR opening socket"<<endl;
            throw 1;
        }

        server = gethostbyname("localhost");
        if (server == NULL) {
            fprintf(stderr,"ERROR, no such host\n");
            throw 1;
        }
        bzero((char *) &serv_addr, sizeof(serv_addr));
        serv_addr.sin_family = AF_INET;
        bcopy((char *)server->h_addr,
        (char *)&serv_addr.sin_addr.s_addr,
        server->h_length);
        serv_addr.sin_port = htons(common::port);
        if (connect(sockfd,(struct sockaddr *) &serv_addr,sizeof(serv_addr)) < 0) {
            cout<<"Error connecting"<<endl;
            throw 1;
        }
        char buffer[] = "Stop";
        //bzero(buffer,256);
        n = write(sockfd,buffer,5);


        //close(sockfd);

    }

    for (int i=0;i!=common::threads_number;++i) pthread_join( worker[i], NULL);

    if (common::port!=0) {
        pthread_join(socket_listen, NULL);
    }

    sem_unlink(sname);
    sem_unlink(rname);


}

bool express_and_pass_back(map<point,vector<pair<point,COEFF> >,indirect_more,ALLOCATOR1 >& to_test, unsigned short sector, unsigned int thread_number) {

    bool forward_mode = true;
    bool has_high = false;

    map<point,vector<pair<point,COEFF> >,indirect_more,ALLOCATOR1 >::reverse_iterator ritr = to_test.rbegin();

    for(map<point,vector<pair<point,COEFF> >,indirect_more,ALLOCATOR1 >::iterator itr=to_test.begin();itr!=to_test.end();itr) {

        const point &p=itr->first;

        if ((p.s_number()!=sector) || (p.virt() && forward_mode)) {
            ritr = map<point,vector<pair<point,COEFF> >,indirect_more,ALLOCATOR1 >::reverse_iterator(itr);
            break;
        }

        p_get(p,itr->second,sector);

        if (!itr->second.empty()) {
            auto insert_itr = itr;
            vector<pair<point,COEFF> >::const_reverse_iterator mitr=itr->second.rbegin(); // the highest, that will be skipped
            for (++mitr;mitr!=itr->second.rend();++mitr) {
                // last is equal to p. not to check it all the time
                if ((mitr->first.s_number()==sector) && ((!mitr->first.virt()) || (!forward_mode))) {
                    vector<pair<point,COEFF> > v;
                    insert_itr = to_test.insert(insert_itr,make_pair(mitr->first,v)); // we keep moving to lower entries, they will come later
                } else break; // as soon as we see something out of the sector, there is no need to search more
            }
            ++itr;
        } else {
            has_high=true;
            // it's been an empty table, but we don't change anything, it will be skipped on the back pass
            //to_test.erase(itr++);
            ++itr;
        }
    }

    if (!has_high) return false;
    //pass_back

    for (map<point,vector<pair<point,COEFF> >,indirect_more,ALLOCATOR1 >::reverse_iterator itr=ritr;itr!=to_test.rend();++itr) {

        vector<pair<point,COEFF> >& terms = itr->second;

        if (!terms.empty()) {
            apply_table(terms,forward_mode,true,sector,0,thread_number);
        }
    }

    return true;
}


// the whole list of integrals "recursevly" obtained by table forward pass from a given integral
set<point,indirect_more>::reverse_iterator expressed_by(set<point,indirect_more>& to_test,const set<point>& no, unsigned short sector,bool* has_high) {
    //returns a return iterator from where to start substitutions


    if (has_high!=NULL) *has_high=false;

    for(set<point,indirect_more>::iterator itr=to_test.begin();itr!=to_test.end();itr) {

        point p=*itr;

        if ((p.s_number()!=sector) || (p.virt() && (has_high!=NULL))) {
            return set<point,indirect_more>::reverse_iterator(itr);
        }

        vector<point> monoms=p_get_monoms(p,sector);

        if (!monoms.empty()) {

            vector<point>::iterator last = monoms.end();
            last--;
            for (vector<point>::iterator mitr=monoms.begin();mitr!=last;++mitr) {
                // last is equal to p. not to check it all the time
                //if ((*mitr)!=p) {
                    if ((mitr->s_number()==sector) && ((!mitr->virt()) || (has_high==NULL))) {
                        to_test.insert(itr,(*mitr));
                    }
                //}
            }
            ++itr;
        } else {
            if (no.find(p)==no.end()) {
                if (has_high!=NULL) *has_high=true;
            }
            to_test.erase(itr++);
        }
    }

    return to_test.rbegin();

}

#ifdef PRIME
//adding a vector to list
void add_to(list<pair<point,COEFF>,ALLOCATOR2 >& terms1,const vector<pair<point,COEFF> >& terms2,const COEFF& coeff,bool skip_last) {
    vector<pair<point,COEFF> >::const_iterator eq2end=terms2.end();

    if (skip_last) {
        eq2end--;
        //terms1.pop_back();  we do not need it!
    }
    list<pair<point,COEFF>,ALLOCATOR2 >::iterator itr1;
    vector<pair<point,COEFF> >::const_iterator itr2;
    itr1=terms1.begin();
    itr2=terms2.begin();

    //cout<<"!"<<endl;
    //cout<<terms1.size()<<endl;
    //cout<<terms2.size()-1<<endl;


    while (itr2!=eq2end) {
        if ((itr1!=terms1.end()) && (itr1->first<itr2->first)) { // first equation only. just adding to result
            ++itr1;
            //cout<<"just moving itr1"<<endl;
            // just moving itr1, it is too small
        } else
        if ((itr1==terms1.end()) || (itr2->first<itr1->first)) { // second equation only. have to multiply
            uint128_t nB = itr2->second.n;
            nB *= (uint128_t) coeff.n;
            nB %= common::prime;
            if (nB) {
                COEFF c;
                c.n = nB;
                itr1 = terms1.emplace(itr1,make_pair(itr2->first,c));
                ++itr1;
                //cout<<"inserting element"<<endl;
            }
            //cout<<"moving itr2"<<endl;
            ++itr2;
        } else { // both equations. have to multiply and add
            uint128_t num1,num2;
            num1 = itr1->second.n;
            num2 = itr2->second.n;
            num2 *= (uint128_t) coeff.n;
            num1 += num2;
            num1%=common::prime;
            if (num1) {
                itr1->second.n = num1;
                ++itr1;
                //cout<<"replacing element"<<endl;
            } else {
                itr1 = terms1.erase(itr1);
                //cout<<"removing element"<<endl;
            }
            ++itr2;
        }
    }

    return;
}

#else
// adds an equation to another one
void add(const vector<pair<point,COEFF> >& terms1,const vector<pair<point,COEFF> >& terms2,vector<pair<point,COEFF> >& rterms,const COEFF& coeff,bool skip_last) {
    //cout<<coeff.s<<endl;

//    vector<pair<point,COEFF> > rterms;
    rterms.reserve(terms1.size()+terms2.size());
    rterms.clear();

    vector<pair<point,COEFF> >::const_iterator eq2end=terms2.end();
    if (skip_last) eq2end--;
    vector<pair<point,COEFF> >::const_iterator itr1;
    vector<pair<point,COEFF> >::const_iterator itr2;
    itr1=terms1.begin();
    itr2=terms2.begin();
    while (itr2!=eq2end) {
        if ((itr1!=terms1.end()) && (itr1->first<itr2->first)) { // first equation only. just adding to result
            rterms.emplace_back(*itr1);
            ++itr1;
            //cout<<"moving itr1"<<endl;
        } else
        if ((itr1==terms1.end()) || (itr2->first<itr1->first)) { // second equation only. have to multiply
            string s;
            s += coeff.s;
            s += "*(";
            s += itr2->second.s;
            s += ")";
            COEFF c;
            c.s = s;
            rterms.emplace_back(make_pair(itr2->first,c));
            ++itr2;
            //cout<<"moving itr2"<<endl;
        } else { // both equations. have to multiply and add
            string s;
            s += itr1->second.s;
            s += "+";
            s += coeff.s;
            s += "*(";
            s += itr2->second.s;
            s += ")";
            COEFF c;
            c.s = s;
            rterms.emplace_back(make_pair(itr2->first,c));
            ++itr1;
            ++itr2;
            //cout<<"moving both"<<endl;
        }
    }

    while(itr1!=terms1.end()) {rterms.emplace_back(*itr1);++itr1;}

    //terms1 = rterms;

    return;
}
#endif

// this is a substitution of lower table values into a given table expression
void apply_table(vector<pair<point,COEFF> >& terms,bool forward_mode,bool fixed_last,unsigned short fixed_database_sector,unsigned short sector_level,unsigned int thread_number) {


    bool changed=false;
    vector<pair<point,COEFF> >::iterator end = terms.end();
    if (fixed_last) --end;


    #ifdef PRIME
        list<pair<point,COEFF>, ALLOCATOR2 > result;
        for (vector<pair<point,COEFF> >::iterator itr=terms.begin();itr!=end;++itr) {
            point& p=itr->first;
            if (((forward_mode) && ((p.s_number()<fixed_database_sector) || p.virt())) || (p.s_number()==1)) {
                result.emplace_back(*itr);
            } else {
                vector<pair<point,COEFF> > terms2;
                p_get(p,terms2,fixed_database_sector);
                if (terms2.empty()) {
                    result.emplace_back(*itr);  // we just put the monomial at the end with no substitution
                } else {
                    changed = true;
                    uint128_t num,denum;
                    num = itr->second.n;
                    denum = terms2.back().second.n;
                    num = common::prime - num;
                    denum = mul_inv(denum,common::prime);
                    num = (num*denum)%common::prime;
                    COEFF c;
                    c.n = num;
                    add_to(result,terms2,c,true); // we add the second expression with the last term killed
                }
            }
        }
        if (fixed_last) {
            result.push_back(terms.back());
        }
        if (result.empty());

        if (!changed) {
            if (!fixed_last) {
                // means that it is a pure equation that should be checked for having at lease something over the corner and set
                point& after = result.back().first;
                if ((after.s_number()>=fixed_database_sector) && (!after.virt())) {
                    p_set(after,result,2*sector_level,fixed_database_sector);  // p_set_list
                }
            }
            return;
        }

        point& after = result.back().first;

        if (forward_mode) {
            if ((result.back().first.s_number()==fixed_database_sector) && (!(result.back().first.virt()))) {
                split(result,fixed_database_sector);      // split should work with a list
            }
        } else {
            p_set(after,result,2*sector_level,fixed_database_sector);
        }

        return;
    #else

        vector<pair<point,COEFF> > rterms1;
        rterms1.reserve(terms.size());
        bool first = true;
        vector<pair<point,COEFF> > rterms2;

        for (vector<pair<point,COEFF> >::iterator itr=terms.begin();itr!=end;++itr) {

            point& p=itr->first;

            if (((forward_mode) && ((p.s_number()<fixed_database_sector) || p.virt())) || (p.s_number()==1)) {
                if (first) {
                    rterms1.push_back(*itr);
                } else {
                    rterms2.push_back(*itr);
                }
            } else {
                vector<pair<point,COEFF> > terms2;
                p_get(p,terms2,fixed_database_sector);
                if (terms2.empty()) {
                    if (first) {
                        rterms1.push_back(*itr);
                    } else {
                        rterms2.push_back(*itr);
                    }
                } else {
                    changed = true;
                    COEFF c;
                    c.s = "-("+itr->second.s+")/("+terms2.back().second.s+")";
                    if (first) {
                        add(rterms1,terms2,rterms2,c,true);
                        first = false;
                    } else {
                        add(rterms2,terms2,rterms1,c,true);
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

        vector<pair<point,COEFF> >* rterms_p;
        if (first) {
            rterms_p = &rterms1;
        } else {
            rterms_p = &rterms2;
        }

        vector<pair<point,COEFF> >& rterms = *rterms_p;

        if (rterms.empty()) return;

        if (!changed) {
            if (!fixed_last) {
                // means that it is a pure equation that should be checked for having at lease something over the corner and set
                point& after = rterms.back().first;
                if ((after.s_number()>=fixed_database_sector) && (!after.virt())) {
                    p_set(after,rterms,2*sector_level,fixed_database_sector);
                }
            }
            return;
        }

        normalize(rterms,thread_number);

        if (rterms.empty()) return;

        point& after = rterms.back().first;

        if (forward_mode) {
            if ((rterms.back().first.s_number()==fixed_database_sector) && (!(rterms.back().first.virt()))) {
                split(rterms,fixed_database_sector); // classical split with vectors
            }
        } else {
            p_set(after,rterms,2*sector_level,fixed_database_sector);
        }

        return;

    #endif

}


/* this is a backward reduction stage, either for a single integral, or after the whole reduction
* only substitutions are made but they have to be done from lowest integrals upwards
*/
void pass_back(int thread_number,const set<point,indirect_more>& cur_set,set<point,indirect_more>::const_reverse_iterator ritr, bool forward_mode,unsigned short fixed_database_sector) {

    for (set<point,indirect_more>::reverse_iterator itr=ritr;itr!=cur_set.rend();++itr) {
        point p=*itr;
        //if ((sector_number!=0) && ((p.s_number()<sector_number) || p.virt())) continue;

        vector<pair<point,COEFF> > terms;
        p_get(p,terms,fixed_database_sector);

        if (!terms.empty()) {
            apply_table(terms,forward_mode,true,fixed_database_sector,0,0);  // backward reduction with 0 as sector and 0 as thread_number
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
    void split(list<pair<point,COEFF>,ALLOCATOR2 >& terms,unsigned short sector_number)
#else
    void split(vector<pair<point,COEFF> >& terms,unsigned short sector_number)
#endif
    {

    if (terms.empty()) return;

    auto itr=terms.begin();

    int size = 0;
    while ((itr->first.s_number()<sector_number) || ((itr->first.virt()))) {
        ++itr;
        ++size;
    }
    if ((itr!=terms.begin()) && (itr!=terms.end())) {
        // once I tries to remove the splittin in case of size==1
        // but it degrades performance in some cases
        // so do not touch this!

        // starting the split

        uint64_t virts_temp = __sync_fetch_and_add_8(&virts_number,1);
        // virts_temp gets the old value, then virts_number gets increased

        point p(common::ssectors[sector_number],virts_temp); // virtual

        pair<point,COEFF> save = *itr;
        // the pair at itr position is saved, then used to temporarily store the pair with the new virtual definition

        COEFF c;
        #ifdef PRIME
            c.n = common::prime-1;
        #else
            c.s = "-1";
        #endif
        *itr = make_pair(p,c);
        ++itr;
        #ifdef PRIME
            p_set<list<pair<point,COEFF>,ALLOCATOR2 >::const_iterator >(p,size+1,terms.begin(),itr,2*positive_index(common::ssectors[sector_number]),0);  // split won't happen in symmetries sector
/*
            vector<pair<point,COEFF> > back_terms;
            p_get(p,back_terms,p.s_number());
            auto itr1 = back_terms.begin();
            auto itr2 = terms.begin();
            while (itr1!=back_terms.end()) {
                if (itr1->first != itr2->first) {
                    cout<<"!!!!!!!!";
                    throw 1;
                }
                ++itr1;++itr2;
            }
            // we will keep it here just in case, not to rewrite when a new type of storing spoils everything
*/
        #else
            p_set<vector<pair<point,COEFF> >::const_iterator >(p,size+1,terms.begin(),itr,2*positive_index(common::ssectors[sector_number]),0);  // split won't happen in symmetries sector
        #endif

        --itr;
        *itr = save; // returning the original pair
        --itr;
        #ifdef PRIME
            c.n = 1;
        #else
            c.s = "1";
        #endif
        *itr = make_pair(p,c);

        #ifdef PRIME
            p_set<list<pair<point,COEFF>,ALLOCATOR2 >::const_iterator >(terms.back().first,terms.size()-size+1,itr,terms.end(),2*positive_index(common::ssectors[sector_number]),0);  // split won't happen in symmetries sector
        #else
            p_set<vector<pair<point,COEFF> >::const_iterator >(terms.back().first,terms.size()-size+1,itr,terms.end(),2*positive_index(common::ssectors[sector_number]),0);  // split won't happen in symmetries sector
        #endif
    }
    else p_set(terms.back().first,terms,2*positive_index(common::ssectors[sector_number]),0);  // split won't happen in symmetries sector
}

string mem_symbol(int power_level) {
    switch (power_level) {
        case 0: return "b"; break;
        case 1: return "Kb"; break;
        case 2: return "Mb"; break;
        default: return "Gb"; break;
    }
}

void print_memory(__uint64_t mem,int power_level=0) {
    if ((mem < 64) || (power_level==3)) {
        cout << mem << mem_symbol(power_level);
    } else if (mem < 64*1024) {
        cout << setprecision(4) << (mem / 1024.) << setprecision(6) << mem_symbol(power_level+1);
    }  else
    print_memory(mem/1024,power_level+1);
    return;
}


// unix way to read out memory usage
void process_mem_usage(bool silent)
{
    using std::ios_base;
    using std::ifstream;
    using std::string;

    //  vm_usage     = 0.0;
    //  resident_set = 0.0;

    // 'file' stat seems to give the most reliable results
    //
    ifstream stat_stream("/proc/self/stat",ios_base::in);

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
    rss*=page_size_kb;

    if (!silent) {
        cout<<"Memory (virtual|resident): ";
        print_memory(vsize,0);
        cout<<" | ";
        print_memory(rss,1);
        cout<<endl;
    }

    if (vsize>max_vsize) max_vsize = vsize;
    if (rss>max_rss) max_rss = rss;

    //   vm_usage     = vsize / 1024.0;
    //   resident_set = rss * page_size_kb;
}


bool sort_pair_point_coeff_by_point(const pair<point,COEFF>& lhs, const pair<point,COEFF>& rhs)
{
    return ((lhs.first))<((rhs.first));
}

vector<pair<point,COEFF> > group_equal_in_sorted(const vector<pair<point,COEFF> >& mon) {
    vector<pair<point,COEFF> > terms;
    terms.reserve(mon.size());

    for(vector<pair<point,COEFF> >::const_iterator read=mon.begin();read!=mon.end();++read) {
        // there is already a check here for equal points due to symmetries
        COEFF c = read->second;

        vector<pair<point,COEFF> >::const_iterator read2=read;
        read2++;
        while ((read2!=mon.end()) && (read2->first==read->first)) {
            #ifdef PRIME
                uint128_t nB = c.n;
                nB += read2->second.n;
                nB %= common::prime;
                c.n = nB;
            #else
                c.s+="+("+read2->second.s+")";
            #endif
            read2++;
        }
        read2--;
        read=read2;
        #ifdef PRIME
            if (c.n) terms.push_back(make_pair(read->first,c));
        #else
            terms.push_back(make_pair(read->first,c));
        #endif
    }
    return terms;

}
