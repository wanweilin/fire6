/* equation.h by Alexander Smirnov
* This file is a part of the FIRE package
*/

#include "equation.h"

//initialization of static class members
map<vector<t_index>,point> equation::initial;

pthread_mutex_t equation::f_submit_mutex[MAX_THREADS];
pthread_mutex_t equation::f_receive_mutex[MAX_THREADS];
sem_t* equation::f_submit_sem[MAX_THREADS];
sem_t* equation::f_receive_sem[MAX_THREADS];
list<pair<int,pair<point,string> > > equation::f_jobs[MAX_THREADS];
bool equation::f_stop=false;
list<pair<point,string> > equation::f_result[MAX_THREADS];
pthread_t equation::f_threads[MAX_THREADS];



// empty constructor
equation::equation() {
}

// get the vector and the coefficient string from the equation or set them pack
void eq_get(const equation* eq,string& s,vector<point>& m) {
    s="";
    m.reserve(eq->length);
    for (vector<pair<point,COEFF> >::const_iterator itr = eq->terms.begin();itr!=eq->terms.end();++itr) {
        if (common::prime) {
            char buf[20];
            sprintf(buf,"%llu",itr->second.n);
            s+=buf;
        } else {
            s+=itr->second.s;
        }
        s+="|";
        m.push_back(itr->first);
    }
}
void eq_set(equation* eq,vector<pair<point,COEFF> > &terms) {
    eq->terms = terms;
    eq->length = terms.size();
}

//cleanup
void eq_free(equation* eq) {
    delete eq;
}

// get monoms from a point (Feynman integral). database access used
vector<point> p_get_monoms(point p,unsigned short fixed_database_sector) {
    vector<point> result;

    unsigned short dsector = (fixed_database_sector == 0) ? p.s_number() : fixed_database_sector;

    size_t size;
    char* res=(char *)kcdbget(common::points[dsector],(const char*)&p,sizeof(point),&size);

    if (res==NULL) {
        if (kcdbecode(common::points[dsector])!=KCENOREC) {
            cerr<<p.s_number()<<p<<((string)kcdbemsg(common::points[dsector]))<<endl;
            throw 1;
        }
        return result;

    }

    unsigned short len=((unsigned short *)res)[0];
    result.reserve(len);


    for (unsigned int i=0;i!=len;++i) {result.push_back(((point *)(res+3))[i]);}
    kcfree(res);
    if ((len!=0) && (p!=result.back())) {
        cerr<<"get_monoms error"<<endl;
        cerr<<p<<endl;
        cerr<<result.size()<<endl;
        for(vector<point>::const_iterator itr=result.begin();itr!=result.end();++itr) {cerr<<*itr<<endl;}
        throw 1;
    }

    return result;

}


//checks whether a point is empty in the database (no entry or 0-length monom)
bool p_is_empty(point p,unsigned short fixed_database_sector) {

    unsigned short dsector = (fixed_database_sector == 0) ? p.s_number() : fixed_database_sector;

    size_t size;
    char* res=(char *)kcdbget(common::points[dsector],(const char*)&p,sizeof(point),&size);
    if (res==NULL) {
        if (kcdbecode(common::points[dsector])!=KCENOREC) {
            cerr<<p.s_number()<<p<<((string)kcdbemsg(common::points[dsector]))<<endl;
            throw 1;
        }
        return true;
    }
    unsigned short len=((unsigned short *)res)[0];

    kcfree(res);

    if (len==0) return true;

    return false;


}


// get monoms and coefficients from a point (Feynman integral). database access used
void p_get(point p,string& s,vector<point>& m,unsigned short fixed_database_sector) {

    unsigned short dsector = (fixed_database_sector == 0) ? p.s_number() : fixed_database_sector;

    size_t size;
    char* res=(char *)kcdbget(common::points[dsector],(const char*)&p,sizeof(point),&size);
    if (res==NULL) {
        if (kcdbecode(common::points[dsector])!=KCENOREC) {
            cerr<<p.s_number()<<p<<((string)kcdbemsg(common::points[dsector]))<<endl;
            throw 1;
        }
        m.clear();s="";return;
    }
    unsigned short len=((unsigned short *)res)[0];

    if (len==0) {m.clear();s="";kcfree(res);return;} // empty point

    m.reserve(len);
    for (unsigned int i=0;i!=len;++i) {m.push_back(((point *)(res+3))[i]);}
    char* buf=res+3+(len*sizeof(point));
    s=(string)buf;
    kcfree(res);
    if ((len!=0) && (p!=m.back())) {
        cerr<<"p_get error"<<endl;
        cerr<<p<<endl;
        cerr<<m.size()<<endl;
        for(vector<point>::const_iterator itr=m.begin();itr!=m.end();++itr) {cerr<<*itr<<endl;}
        throw 1;
    }

}

// the stored level
// 255 is master
// 254 is absolutely needed
// for other cases it is level*2
// but for lsymmetries level*2+1


// set monoms and coefficients for a point (Feynman integral). database access used
void p_set(point p,const string& s,const vector<point>& m,unsigned char level,unsigned short fixed_database_sector) {
    unsigned short dsector = (fixed_database_sector == 0) ? p.s_number() : fixed_database_sector;

    char* buf=(char *)malloc(3+(m.size()*sizeof(point))+s.size()+1);
    unsigned int i=0;
    ((unsigned short*)buf)[0]=m.size();
    ((unsigned char*)buf)[2]=level;
    for(vector<point>::const_iterator itr=m.begin();itr!=m.end();++itr) {((point *)(buf+3))[i]=*itr;++i;}
    if ((m.size()!=0) && (p!=m.back())) {
        cerr<<"p_set error"<<endl;
        cerr<<p<<endl;
        cerr<<m.size()<<endl;
        for(vector<point>::const_iterator itr=m.begin();itr!=m.end();++itr) {cerr<<*itr<<endl;}
        throw 1;
    }
    strncpy(buf+3+(m.size()*sizeof(point)),s.c_str(),s.size());
    buf[3+m.size()*sizeof(point)+s.size()]='\0';


    KCCUR* cur=kcdbcursor(common::points[dsector]);
    bool found = kccurjumpkey(cur,(const char*)&p,sizeof(point));


    if (found) {
        unsigned short len=0;
        unsigned char old_level=0;
        size_t sp;
        char* res = kccurgetvalue(cur,&sp,false);
        len = ((unsigned short *)res)[0];
        old_level = ((unsigned char *)res)[2];  // third byte

        if ((len==0) && (!m.empty())) {
            common::entries_tot[p.s_number()]++;
            common::entries_eqs[p.s_number()]++;
            common::entries_max[p.s_number()] = max(common::entries_eqs[p.s_number()], common::entries_max[p.s_number()]);
        }


        if ((len!=0) && (m.size()==0)) {
            //this means that we have a rule in a lower sector and now it is being marked as needed
            //we should not change the table in this case... but only check the level it is needed up to
            if (level>old_level) {
                ((unsigned char*)buf)[2]=level;
                if (!kccursetvalue(cur,res,sp,false)) {
                    cerr<<"Can't write (cursor value level update)"<<endl;
                    throw 1;
                }
            }
            kcfree(res);
            free(buf);
            kccurdel(cur);
            return;
        }

        kcfree(res);

        if ((old_level == 255) && (!m.empty())) {
            // the point was marked as a master, but now we have a table
            cout<<"SOMEHOW "<<p<<" IS NO LONGER A MASTER!!!"<<endl;
            old_level = 254;
        }

        unsigned char new_level = old_level;
        if (level>new_level) new_level = level;
        ((unsigned char*)buf)[2]=new_level;

        if (!kccursetvalue(cur,buf,3+m.size()*sizeof(point)+s.size(),false)) {
            cerr<<"Can't write (cursor value)"<<endl;
            throw 1;
        }




    } else {
        common::entries[p.s_number()]++;
        if (!kcdbset(common::points[dsector],(const char*)&p,sizeof(point),buf,3+m.size()*sizeof(point)+s.size())) {
            cerr<<"Can't write"<<endl;
            throw 1;
        }
        if (!m.empty()) {
            common::entries_tot[p.s_number()]++;
            common::entries_eqs[p.s_number()]++;
            common::entries_max[p.s_number()] = max(common::entries_eqs[p.s_number()], common::entries_max[p.s_number()]);
        }
    }


    if (2*common::entries[dsector]>common::buckets_full[dsector]) {
        common::buckets[dsector]++;
        reopen_database(common::points+dsector,common::msiz,dsector);
    }
    free(buf);
    kccurdel(cur);



}



// a special sort function choosing the lowest vector in its symmetry orbit
bool Sort7(const vector<t_index>& lhs, const vector<t_index>& rhs)
{   if (lhs==rhs) return false;
    vector<t_index> s1=sector(lhs);
    vector<t_index> s2=sector(rhs);
    if (s1!=s2) {
        unsigned short sn1=sector_number(s1);
        unsigned short sn2=sector_number(s2);
        if (sn1<sn2) return(true);
        if (sn1>sn2) return(false);
    }

    t_index* ordering_now = common::orderings_fast + (sector_fast(lhs)*MAX_IND*MAX_IND);
    vector<t_index> d1=degree(lhs);
    vector<t_index> d2=degree(rhs);
    unsigned int n=lhs.size();
    for (unsigned int i=0;i!=n;++i) {
        int pr=0;
        for (unsigned int j=0;j!=n;++j) {
            if (ordering_now[i*MAX_IND+j]==1) pr+=(d1[j]-d2[j]);
        }
        if (pr<0) return true;
        if (pr>0) return false;
    }


}


// sort pairs of points and coefficients using only points
bool Sort6(const pair<point,string>& lhs, const pair<point,string>& rhs)
{
    return ((lhs.first))<((rhs.first));
}


bool point_fast_smaller_in_sector(point_fast pf1,point_fast pf2,unsigned int n,SECTOR s) {
    if (pf1==pf2) return false;
    t_index* ordering_now = common::orderings_fast + (s*MAX_IND*MAX_IND);
    point_fast d1 = pf1.degree(n);
    point_fast d2 = pf2.degree(n);

    for (unsigned int i=0;i!=n;++i) {
        int pr=0;
        for (unsigned int j=0;j!=n;++j) {
            if (ordering_now[i*MAX_IND+j]==1) pr+=(d1.buf[j]-d2.buf[j]);
        }
        if (pr<0) return true;
        if (pr>0) return false;
    }
    cout<<"impossible point compare"<<endl;
    for (unsigned int i=0;i!=n;++i) cout<<(int)pf1.buf[i]<<";";
    cout<<endl;
    for (unsigned int i=0;i!=n;++i) cout<<(int)pf2.buf[i]<<";";
    cout<<endl;
    cout<<"impossible point compare"<<endl;
    throw 1;// this should not happen
}

// point reference version without std
point point_reference_fast(const point_fast& v,unsigned int n) {

    SECTOR ssector = v.sector_fast(n);
    //cout<<ssector<<endl;
    unsigned short sn=common::sector_numbers_fast[ssector];
    //unsigned short sn=sector_number(sector(v));
    // if v is longer, then sn=1
    if (sn==0) {
        return point();
    }
    if (sn==1) {
        return point(v,n,0,ssector);
    }

    map<unsigned short,vector<vector<vector<t_index> > > >::iterator f=common::symmetries.find(common::global_pn);

    if ((f!=common::symmetries.end()) && (f->second.size()>1)) {  //there are symmetries
        vector<vector<vector<t_index> > >& sym=f->second;
        point_fast best = v;
        SECTOR best_sector = ssector;
        unsigned short best_sn = sn;
        for(vector<vector<vector<t_index> > >::iterator itr=sym.begin();itr!=sym.end();++itr) {
            vector<t_index>& permutation=(*itr)[0];
            point_fast p_new;

            for (int i=0;i!=n;++i) {p_new.buf[i] = v.buf[permutation[i]-1];}

            // we only use the first part of symmetries, but I do not even know whether the other parts used to work properly
            // part 3 can be added only at parser time and means something related to part 2 = conditional symmetries
            // part 1 i odd symmetries, but they did not work properly even in earlier versions

            // now we need to compare the points and choose the lowest
            // best_sector is either common::virtual_sector or some good sector;

            SECTOR new_sector = p_new.sector_fast(n);
            unsigned short new_sn = common::sector_numbers_fast[new_sector];
            if (new_sn == common::virtual_sector) continue; // it is a higher virtual point

            if (best_sn == common::virtual_sector) { // the old one was virtual, but now a real point comes
                best_sn = new_sn;
                best_sector = new_sector;
                best = p_new;
                continue;
            }

            // here we are left with the case when both new and old are virtual; this means they are in the same sector
            if (point_fast_smaller_in_sector(p_new,best,n,best_sector)) {
        //        cout<<"mapping "<<point(best,n,0,best_sector) <<" to "<<point(p_new,n,0,best_sector) <<endl;
                best = p_new;
            }

        }
        return point(best,n,0,best_sector);
    } else

    return point(v,n,0,ssector);


}

// get the right symmetry point by the vector of coordinates
point point_reference(const vector<t_index>& v) {

    SECTOR ssector = sector_fast(v);
    unsigned short sn=common::sector_numbers_fast[ssector];
    //unsigned short sn=sector_number(sector(v));
    // if v is longer, then sn=1
    if (sn==0) {
        return point();
    }
    if (sn==1) {
        return point(v,0,ssector);
    }


    map<unsigned short,vector<vector<vector<t_index> > > >::iterator f=common::symmetries.find(common::global_pn);

    if ((f!=common::symmetries.end()) && (f->second.size()>1)) {  //there are symmetries
        vector<vector<vector<t_index> > >& sym=f->second;
        vector<vector<t_index> > orbit;
        Orbit(v,orbit,sym);
        vector<t_index>* lowest=&(*orbit.begin());
        vector<vector<t_index> >::iterator itr=orbit.begin();
        int lowest_number=0;
        int pos=1;
        itr++;
        while (itr!=orbit.end()) {
            if (Sort7(*itr,*lowest)) {lowest=&(*itr);lowest_number=pos;}
            {itr++;pos++;}
        }
        return point(*lowest);
    } else return point(v,0,ssector);

}

/* time to normalize an equation - to use the GCD everywhere and throw away zero members
* calls to fermat come from here
*/

void normalize(string& s,vector<point>& m,unsigned short thread_number) {
//cout<<s<<endl;
    vector<pair<point,string> > mon;
    mon.reserve(m.size());

    if (common::send_to_parent) {
        char lbuf[10];
        sprintf(lbuf,"%d\n",(int)m.size());
        fputs(lbuf,common::child_stream_from_child);
        fflush(common::child_stream_from_child);
        char buf[49];
        buf[48]='\0';
        int submitted=0;
        int pos=0;
        vector<point>::iterator itr = m.begin();
        while (itr != m.end()) {
            int next=s.find("|",pos);
            string ss=s.substr(pos,next-pos);

            // we put the point
            itr->safe_string(buf);
            fputs(buf,common::child_stream_from_child);
            // we put the coefficient
            fputs(ss.c_str(),common::child_stream_from_child);
            fputs("\n",common::child_stream_from_child);
            fflush(common::child_stream_from_child);
            submitted++;
            ++itr;
            pos=next+1;
        }

        while (submitted!=0) {

            int buf_size = 3;
            char* bbuf = (char*)malloc(buf_size);

            read_from_stream(&bbuf, &buf_size, common::child_stream_to_child);

            bbuf[strlen(bbuf)-1]='\0';
            string ss = (bbuf+48);

            if (ss!="0") {
                mon.push_back(pair<point,string>(point(bbuf),ss));
            }
            submitted--;
            free(bbuf);
        }


    } else {

        string result;
        vector<point> r_monoms;

        list<pair<int,pair<point,string> > > to_submit;

        int submitted=0;
        int pos=0;
        vector<point>::iterator itr = m.begin();
        while (itr != m.end()) {
            int next=s.find("|",pos);
            string ss=s.substr(pos,next-pos);
            to_submit.push_back(pair<int,pair<point,string> >(thread_number,pair<point,string>(*itr,ss)));
            ++itr;
            pos=next+1;
            submitted++;
        }

        pthread_mutex_lock(equation::f_submit_mutex+(thread_number%common::f_queues));
        for (list<pair<int,pair<point,string> > >::iterator itr=to_submit.begin();itr!=to_submit.end();++itr) equation::f_jobs[(thread_number%common::f_queues)].push_back(*itr);
        pthread_mutex_unlock(equation::f_submit_mutex+(thread_number%common::f_queues));

        for (int i=0;i!=submitted;++i) sem_post(equation::f_submit_sem[(thread_number%common::f_queues)]);

        to_submit.clear();



        while (submitted!=0) {
            timeval start_timeA,stop_timeA;
            gettimeofday(&start_timeA,NULL);
            sem_wait(equation::f_receive_sem[thread_number]);
            pthread_mutex_lock(equation::f_receive_mutex+thread_number);
            pair<point,string> res=*(equation::f_result[thread_number].begin());
            equation::f_result[thread_number].pop_front();
            pthread_mutex_unlock(equation::f_receive_mutex+thread_number);
            gettimeofday(&stop_timeA,NULL);
            __sync_fetch_and_add_8(&common::thread_time,-1000000*(stop_timeA.tv_sec-start_timeA.tv_sec)-(stop_timeA.tv_usec-start_timeA.tv_usec));

            if (res.second!="0") {
                mon.push_back(res);
            }
            submitted--;
        }

    }


    sort(mon.begin(),mon.end(),Sort6);
    string ss;
    vector<point> mr1;
//cout<<mon.size()<<endl;
    for(vector<pair<point,string> >::iterator read=mon.begin();read!=mon.end();++read) {
        if (common::prime) {
            read->second = mod(read->second,common::prime);
            if (read->second=="0") continue;
        }
        ss+=read->second;
        ss+="|";
        mr1.push_back(read->first);
    }
//cout<<endl<<"!"<<ss<<endl;

    s=ss;
    m=mr1;


}

// submit to fermat evaluation queue and wait for the result
void calc_wrapper(string& ss,unsigned short thread_number) {


    if (common::send_to_parent) {
        //cout<<ss<<endl;

        fputs("1\n",common::child_stream_from_child);
        fflush(common::child_stream_from_child);

        char buf[49];
        buf[48]='\0';
        point p = point();
        p.safe_string(buf);

        fputs(buf,common::child_stream_from_child);
        fputs(ss.c_str(),common::child_stream_from_child);
        fputs("\n",common::child_stream_from_child);

        fflush(common::child_stream_from_child);

        int buf_size = 3;
        char* bbuf = (char*)malloc(buf_size);

        read_from_stream(&bbuf, &buf_size, common::child_stream_to_child);

        bbuf[strlen(bbuf)-1]='\0';
        ss = (bbuf+48);

        //cout<<(bbuf+48);
        free(bbuf);

    } else {

        pthread_mutex_lock(equation::f_submit_mutex+(thread_number%common::f_queues));
        equation::f_jobs[(thread_number%common::f_queues)].push_back(pair<int,pair<point,string> >(thread_number,pair<point,string>(point(),ss)));
        pthread_mutex_unlock(equation::f_submit_mutex+(thread_number%common::f_queues));

        sem_post(equation::f_submit_sem[(thread_number%common::f_queues)]);

        sem_wait(equation::f_receive_sem[thread_number]);

        pthread_mutex_lock(equation::f_receive_mutex+thread_number);
        pair<point,string> res=*(equation::f_result[thread_number].begin());
        equation::f_result[thread_number].pop_front();
        pthread_mutex_unlock(equation::f_receive_mutex+thread_number);

        ss=res.second;

    }


}

// fermat worker thread

void* f_worker(void * par) {


    unsigned short fnum=((fermat_worker_params*) par)->fermat_number;
    unsigned short qnum=((fermat_worker_params*) par)->queue_number;

    while (true) {

        sem_wait(equation::f_submit_sem[qnum]);

        if(equation::f_stop) break;

        pthread_mutex_lock(equation::f_submit_mutex+qnum);
        int t_number=equation::f_jobs[qnum].begin()->first;
        pair<point,string> f_submit=equation::f_jobs[qnum].begin()->second;
        equation::f_jobs[qnum].pop_front();
        pthread_mutex_unlock(equation::f_submit_mutex+qnum);

        timeval start_time,stop_time;
        gettimeofday(&start_time,NULL);
        f_submit.second.erase(std::remove(f_submit.second.begin(), f_submit.second.end(), ' '), f_submit.second.end());
        f_submit.second=calc(f_submit.second.c_str(),fnum);
        if ((f_submit.second.c_str()[0]=='0') && (f_submit.second.c_str()[1]=='/')) f_submit.second="0";
        gettimeofday(&stop_time,NULL);


        __sync_fetch_and_add_8(&common::c_time,1000000*(stop_time.tv_sec-start_time.tv_sec)+(stop_time.tv_usec-start_time.tv_usec));

        pthread_mutex_lock(equation::f_receive_mutex+t_number);
        equation::f_result[t_number].push_back(f_submit);
        pthread_mutex_unlock(equation::f_receive_mutex+t_number);

        sem_post(equation::f_receive_sem[t_number]);


    }


}
