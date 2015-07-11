/* equation.h by Alexander Smirnov
 * This file is a part of the FIRE package
 */

#include "equation.h"

//initialization of static class members
map<vector<t_index>,point*> equation::initial;

pthread_mutex_t equation::f_submit_mutex[MAX_THREADS];
pthread_mutex_t equation::f_receive_mutex[MAX_THREADS];
sem_t* equation::f_submit_sem[MAX_THREADS];
sem_t* equation::f_receive_sem[MAX_THREADS];
list<pair<int,pair<point*,string> > > equation::f_jobs[MAX_THREADS];
bool equation::f_stop=false;
list<pair<point*,string> > equation::f_result[MAX_THREADS];
pthread_t equation::f_threads[MAX_THREADS];

// empty constructor
equation::equation() {
}

// get the vector and the coefficient string from the equation or set them pack
void eq_get(const equation* eq,string& s,vector<point*>& m) {
      s=eq->coeff;
      m=eq->vmonoms;
}
void eq_set(equation* eq,const string& s,const vector<point*>& m) {
    eq->coeff=s;
    eq->vmonoms=m;
    eq->length=m.size();
}

//cleanup
void eq_free(equation* eq) {
    delete eq;
}

// get monoms from a point (Feynman integral). database access used
vector<point*> p_get_monoms(point* p) {
    vector<point*> result;    

    bool was_closed=false;
    if (!(common::points_open[p->s_number()])) {
      //  cout<<"Database for sector "<<p->s_number()<<" is closed!"<<endl;
        open_database(common::points+p->s_number(),common::msiz,p->s_number());
        was_closed=true;
        if ((!common::autoopen) && (common::autoopen_counter>=0)) {
            cout<<"WARNING: HAD TO AUTOOPEN DATABASE "<<p->s_number()<<endl;
            common::autoopen_counter--;
        }
    }



    size_t size;
    char* res=(char *)kcdbget(common::points[p->s_number()],(const char*)&p,8,&size);
    
    if (res==NULL) {
        if (kcdbecode(common::points[p->s_number()])!=KCENOREC) {
                cerr<<p->s_number()<<*p<<((string)kcdbemsg(common::points[p->s_number()]))<<endl;
	      throw 1;
	}
	return result;
              
    }
    
    unsigned short len=((unsigned short *)res)[0];
    result.reserve(len);

    
    for (unsigned int i=0;i!=len;++i) {result.push_back(((point **)(res+3))[i]);}
    kcfree(res);
    if ((len!=0) && (p!=result.back())) {
        cerr<<"get_monoms error"<<endl;
        cerr<<*p<<endl;
        cerr<<result.size()<<endl;
        for(vector<point*>::const_iterator itr=result.begin();itr!=result.end();++itr) {cerr<<**itr<<endl;}
        throw 1;
    }
      if (was_closed) {
            close_database(common::points+p->s_number(),p->s_number());
        }

    return result;

}


//checks whether a point is empty in the database (no entry or 0-length monom)
bool p_is_empty(point* p) {
    bool was_closed=false;
    if (!(common::points_open[p->s_number()])) {
        open_database(common::points+p->s_number(),common::msiz,p->s_number());
        was_closed=true;
        if ((!common::autoopen) && (common::autoopen_counter>=0)) {
            cout<<"WARNING: HAD TO AUTOOPEN DATABASE "<<p->s_number()<<endl;
            common::autoopen_counter--;
	}
    }
    
        size_t size;
        char* res=(char *)kcdbget(common::points[p->s_number()],(const char*)&p,8,&size);
        if (res==NULL) {
	  if (kcdbecode(common::points[p->s_number()])!=KCENOREC) {
                cerr<<p->s_number()<<*p<<((string)kcdbemsg(common::points[p->s_number()]))<<endl;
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
void p_get(point* p,string& s,vector<point*>& m) {
    
    bool was_closed=false;
    if (!(common::points_open[p->s_number()])) {
        open_database(common::points+p->s_number(),common::msiz,p->s_number());
        was_closed=true;
        if ((!common::autoopen) && (common::autoopen_counter>=0)) {
            cout<<"WARNING: HAD TO AUTOOPEN DATABASE "<<p->s_number()<<endl;
            common::autoopen_counter--;
        }
    }


           size_t size;
        char* res=(char *)kcdbget(common::points[p->s_number()],(const char*)&p,8,&size);
        if (res==NULL) {
	  if (kcdbecode(common::points[p->s_number()])!=KCENOREC) {
                cerr<<p->s_number()<<*p<<((string)kcdbemsg(common::points[p->s_number()]))<<endl;
	      throw 1;
	  }
	  m.clear();s="";return;
        }
        unsigned short len=((unsigned short *)res)[0];
	
	if (len==0) {m.clear();s="";kcfree(res);return;} // empty point
	
        m.reserve(len);
        for (unsigned int i=0;i!=len;++i) {m.push_back(((point **)(res+3))[i]);}
        char* buf=res+3+(len*sizeof(point*));
        s=(string)buf;
        kcfree(res);
        if ((len!=0) && (p!=m.back())) {
            cerr<<"p_get error"<<endl;
            cerr<<*p<<endl;
            cerr<<m.size()<<endl;
            for(vector<point*>::const_iterator itr=m.begin();itr!=m.end();++itr) {cerr<<**itr<<endl;}
            throw 1;
        }
  if (was_closed) {
            close_database(common::points+p->s_number(),p->s_number());
        }
}

// set monoms and coefficients for a point (Feynman integral). database access used
void p_set(point* p,const string& s,const vector<point*>& m,unsigned char level) {
    bool was_closed=false;
    if (!(common::points_open[p->s_number()])) {
        open_database(common::points+p->s_number(),common::msiz,p->s_number());
        was_closed=true;
        if ((!common::autoopen) && (common::autoopen_counter>=0)) {
            cout<<"WARNING: HAD TO AUTOOPEN DATABASE "<<p->s_number()<<endl;
            common::autoopen_counter--;
        }
    }
    

        if (m.size()==0) {
            p->needed_and_level=  (p->needed_and_level&(unsigned char)127)|((unsigned char)128);
        } else {
            p->needed_and_level=  (p->needed_and_level&(unsigned char)127);
	}    
	    
            char* buf=(char *)malloc(3+(m.size()*sizeof(point*))+s.size()+1);
            unsigned int i=0;
            ((unsigned int*)buf)[0]=m.size();
            for(vector<point*>::const_iterator itr=m.begin();itr!=m.end();++itr) {((point **)(buf+3))[i]=*itr;++i;}
            if ((m.size()!=0) && (p!=m.back())) {
                cerr<<"p_set error"<<endl;
                cerr<<*p<<endl;
                cerr<<m.size()<<endl;
                for(vector<point*>::const_iterator itr=m.begin();itr!=m.end();++itr) {cerr<<**itr<<endl;}
                throw 1;
            }
            strncpy(buf+3+(m.size()*sizeof(point*)),s.c_str(),s.size());
            buf[3+m.size()*sizeof(point*)+s.size()]='\0';

            // bad solution. can't we really get and set???
            
            // need cursor here!!!!!!
            KCCUR* cur=kcdbcursor(common::points[p->s_number()]);
	    bool found = kccurjumpkey(cur,(const char*)&p,8);
            
	    unsigned short len=0;
	    unsigned char old_level=0;
	    if (found) {
		size_t sp;
		char* res = kccurgetvalue(cur,&sp,false);	
	        len = ((unsigned short *)res)[0];
		old_level = ((unsigned char *)res)[2];  // third byte
	        kcfree(res);
	    }
            
            unsigned char new_level = old_level;
	    if (level>new_level) new_level = level;
            buf[2]=new_level;
	    
            if ((len==0) && (m.size()!=0)) {
	      __sync_fetch_and_add(&common::eqs_cur,1);
	      __sync_fetch_and_add(&common::eqs_total,1);
	      common::eqs_max=max(common::eqs_max,common::eqs_cur);
	      __sync_fetch_and_add(common::entries+p->s_number(),1);    
	    }
            
            if (found) {
	      if (!kccursetvalue(cur,buf,3+m.size()*sizeof(point*)+s.size(),false)) {
                    cerr<<"Can't write (cursor value)"<<endl;
                    throw 1;
	      }
	    } else {
	      if (!kcdbset(common::points[p->s_number()],(const char*)&p,8,buf,3+m.size()*sizeof(point*)+s.size())) {
                    cerr<<"Can't write"<<endl;
                    throw 1;
	      }
	    }
            if (2*common::entries[p->s_number()]>common::buckets_full[p->s_number()]) {
                common::buckets[p->s_number()]++;
                reopen_database(common::points+p->s_number(),common::msiz,p->s_number());
            }
            free(buf);
	    kccurdel(cur);
        

        if (was_closed) {
            close_database(common::points+p->s_number(),p->s_number());
        }
}

// remove point data
void p_free(point* p) {
  if (p!=NULL) {
	if (!(common::points_open[p->s_number()])) {
                cout<<"Database for sector "<<p->s_number()<<" is closed!"<<endl;
                throw 1;
        }
            
        if (!kcdbremove(common::points[p->s_number()],(const char*)&p,8)) {
	
	      if (kcdbecode(common::points[p->s_number()])!=KCENOREC) {
		 cerr<<"Can't remove"<<endl;throw 1;
	      } 	    	      
	      
	} else {
	      __sync_fetch_and_add(&common::eqs_cur,-1);
	      __sync_fetch_and_add(common::entries+p->s_number(),-1);
	}
        
        delete p;
        p=NULL;
  }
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

    vector<vector<t_index> >& ordering_now=ordering(s1);
    vector<t_index> d1=degree(lhs);
    vector<t_index> d2=degree(rhs);
    unsigned int n=ordering_now.size();
    for (unsigned int i=0;i!=n;++i) {
        int pr=0;
        for (unsigned int j=0;j!=n;++j) {
            if (ordering_now[i][j]==1) pr+=(d1[j]-d2[j]);
        }
        if (pr<0) return true;
        if (pr>0) return false;
    }


}

//get the point by its coordinates from the database
bool p2iput(const vector<t_index>& v,char* kbuf,point* p) {
                        for (int i=0;i!=MAX_IND+1;++i) if(i<v.size()) kbuf[i]=v[i]; else kbuf[i]=127;

                    if (!kcdbadd(point::pdbhandle, (const char*)kbuf, MAX_IND+1,(const char*) &p, 8)) {
                        return false;
                     }
                    return true;

}

// set point coordinates 
point** p2iget(const vector<t_index>& v,char* kbuf) {
                size_t size;
                for (int i=0;i!=MAX_IND+1;++i) if(i<v.size()) kbuf[i]=v[i]; else kbuf[i]=127;
                return (point**)kcdbget(point::pdbhandle, (const char*)kbuf, MAX_IND+1, &size);
}


// get the reference pointer to a point by the vector of coordinates
point* point_reference(const vector<t_index>& v) {
char kbuf[MAX_IND+1];
point** value;

        value = p2iget(v,kbuf);

        if (value!=NULL) {   //ok, simply returning from the database
            point* p=*value;
            kcfree(value);
            return p;
        } else {               // time to look for symmetries
            unsigned short sn=sector_number(sector(v));
	    // if v is longer, then sn=1, so we do not search for symmetries; there should be no collisions since this can happen only on rule creation
            if (sn==0) return NULL;
            if (sn==1) {
                point* new_p=new point(v);
                //cout<<"!!!: "<<*new_p<<endl;
                if (!p2iput(v,kbuf,new_p)) {    // might happen in multithreaded
                    cout<<"collision with sector 1"<<endl;
                    throw 1;
                } else return new_p;
            }


            map<unsigned short,vector<vector<vector<t_index> > > >::iterator f=common::symmetries.find(common::global_pn);

            if ((f!=common::symmetries.end()) && (f->second.size()>1)
                //&& equation::use_symmetries_in_point_reference
                ) {  //there are symmetries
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

                if (*lowest!=v) {

                    value = p2iget(*lowest,kbuf);


                    if (value!=NULL) {
                        point* p=*value;
                        kcfree(value);
                        return p;

                    } else {

                        point* new_p=new point(*lowest);



                        if (!p2iput(*lowest,kbuf,new_p)) {    // might happen in multithreaded
                            cout<<"Collision!"<<endl;
                            p_free(new_p);
                            value = p2iget(*lowest,kbuf);
                            point* p=*value;
                            kcfree(value);
                            return p;
                        }


                        return new_p;
                    }
                } else { //symmetries do not help, the point is the lowest
                    point* new_p=new point(v);
                    if (!p2iput(v,kbuf,new_p)) {
                        cout<<"Collision!"<<endl;
                        p_free(new_p);
                        value = p2iget(v,kbuf);
                        point* p=*value;
                        kcfree(value);
                        return p;
                    } else return new_p; //wrote to the database and returning
                }
            } else {    //no symmetries
                point* new_p=new point(v);
                if (!p2iput(v,kbuf,new_p)) {
                    cout<<"Collision!"<<endl;
                    p_free(new_p);
                    value = p2iget(v,kbuf);
                    point* p=*value;
                    kcfree(value);
                    return p;
                } else return new_p; //wrote to the database and returning
            }
        }

}

// sort pairs of points and coefficients using only points
bool Sort6(const pair<point*,string>& lhs, const pair<point*,string>& rhs)
{
  return (*(lhs.first))<(*(rhs.first));
}




/* time to normalize an equation - to use the GCD everywhere and throw away zero members
 * calls to fermat come from here
 */

void normalize(string& s,vector<point*>& m,unsigned short thread_number) {

    string result;
    vector<point*> r_monoms;

    list<pair<int,pair<point*,string> > > to_submit;

    int submitted=0;
    int pos=0;
    vector<point*>::iterator itr = m.begin();
    while (itr != m.end()) {
        int next=s.find("|",pos);
        string ss=s.substr(pos,next-pos);
        to_submit.push_back(pair<int,pair<point*,string> >(thread_number,pair<point*,string>(*itr,ss)));
        ++itr;
        pos=next+1;
        submitted++;
    }

    pthread_mutex_lock(equation::f_submit_mutex+0);
        for (list<pair<int,pair<point*,string> > >::iterator itr=to_submit.begin();itr!=to_submit.end();++itr) equation::f_jobs[0].push_back(*itr);
    pthread_mutex_unlock(equation::f_submit_mutex+0);

    for (int i=0;i!=submitted;++i) sem_post(equation::f_submit_sem[0]);

    to_submit.clear();
    vector<pair<point*,string> > mon;
    mon.reserve(submitted);

    while (submitted!=0) {
        timeval start_timeA,stop_timeA;
        gettimeofday(&start_timeA,NULL);
        sem_wait(equation::f_receive_sem[thread_number]);
        pthread_mutex_lock(equation::f_receive_mutex+thread_number);
            pair<point*,string> res=*(equation::f_result[thread_number].begin());
            equation::f_result[thread_number].pop_front();
        pthread_mutex_unlock(equation::f_receive_mutex+thread_number);
        gettimeofday(&stop_timeA,NULL);
        __sync_fetch_and_add_8(&common::thread_time,-1000000*(stop_timeA.tv_sec-start_timeA.tv_sec)-(stop_timeA.tv_usec-start_timeA.tv_usec));

        if (res.second!="0") {
            mon.push_back(res);
        }
        submitted--;
    }


    sort(mon.begin(),mon.end(),Sort6);
    string ss;
    vector<point*> mr1;

    for(vector<pair<point*,string> >::iterator read=mon.begin();read!=mon.end();++read) {
        ss+=read->second;
        ss+="|";
        mr1.push_back(read->first);
    }


    s=ss;
    m=mr1;


}

// submit to fermat evaluation queue and wait for the result
void calc_wrapper(string& ss,unsigned short thread_number) {


      pthread_mutex_lock(equation::f_submit_mutex+0);
        equation::f_jobs[0].push_back(pair<int,pair<point*,string> >(thread_number,pair<point*,string>(NULL,ss)));
      pthread_mutex_unlock(equation::f_submit_mutex+0);

      sem_post(equation::f_submit_sem[0]);

      sem_wait(equation::f_receive_sem[thread_number]);

      pthread_mutex_lock(equation::f_receive_mutex+thread_number);
        pair<point*,string> res=*(equation::f_result[thread_number].begin());
        equation::f_result[thread_number].pop_front();
      pthread_mutex_unlock(equation::f_receive_mutex+thread_number);

      ss=res.second;


}

// fermat worker thread

void* f_worker(void * par) {


    unsigned short fnum=((pass_back_wrapper_params*) par)->fermat_number;

    while (true) {

        sem_wait(equation::f_submit_sem[0]);

        if(equation::f_stop) break;

        pthread_mutex_lock(equation::f_submit_mutex+0);
            int t_number=equation::f_jobs[0].begin()->first;
            pair<point*,string> f_submit=equation::f_jobs[0].begin()->second;
            equation::f_jobs[0].pop_front();
        pthread_mutex_unlock(equation::f_submit_mutex+0);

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

