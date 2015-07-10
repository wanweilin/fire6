/* functions.cpp by Alexander Smirnov
 * This file is a part of the FIRE package
 */

#include "functions.h"
#include "common.h"
#include "parser.h"
#include <sys/stat.h>





// mutex things, laporta worker threads and their options
pthread_mutex_t clearing_mutex = PTHREAD_MUTEX_INITIALIZER;
pthread_mutex_t main_mutex = PTHREAD_MUTEX_INITIALIZER;
pthread_mutex_t substitution_mutex = PTHREAD_MUTEX_INITIALIZER;
pthread_mutex_t pause_mutex = PTHREAD_MUTEX_INITIALIZER;
static bool needs_pause=false;
static int working_threads=0;
pthread_cond_t waiting_for_other_threads = PTHREAD_COND_INITIALIZER;
pthread_cond_t waiting_for_main_thread = PTHREAD_COND_INITIALIZER;
static Laporta_params params[MAX_THREADS];
pthread_t threads[MAX_THREADS];

// count working threads
static int threads_running;
static int threads_started;
int last_thread;
int threads_finished;
set<unsigned short> now_running;

// sectors that we need to work with
set<unsigned short> static_needed_sectors;
set<unsigned short>::iterator static_needed_sectors_itr;

// lowest level
int static_last_level;

// points needed in the current sector
set<point*,indirect_more> set_this_level;
set<point*,indirect_more>::iterator set_this_level_itr;


// !!!!!!!!!!!!!!!!!
// we will be using this set instead now
set<unsigned short> sector_set_this_level;
set<unsigned short>::reverse_iterator sector_set_this_level_itr;




// counts substitution points
int64_t total_substituted=0;


// list of sectors to be cleared
set<unsigned short> to_remove;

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


// output some database information
void db_info() {

                int64_t records2;
                records2=kcdbcount(point::pdbhandle);

                double records2log;
                records2log=log2(records2);
                    cout<<"Records: "<<records2<<endl;
                    cout<<"Log: "<<records2log<<endl;
                    cout<<"Buckets: "<<common::buckets[0]<<endl;



}

// find all points corresponding to the current complexity level
set<point*> level_points(point* s,const unsigned int pos,const unsigned int neg){

    if ((pos==0) && (neg==0)) {
        set<point*> r;
        r.insert(s);
        return(r);
    }
    if (neg>0) {
        set<point*> old=level_points(s,pos,neg-1);
        set<point*> r;
        for (set<point*>::const_iterator itr=old.begin();itr!=old.end();++itr) {
                point* p=*itr;
                const vector<t_index> v=p->get_vector();
                for (unsigned int i=0;i<v.size();++i) {
                    if(v[i]<=0) {
                        vector<t_index> new_v=v;
                        new_v[i]=new_v[i]-1;
                        point* p2=point_reference(new_v);
                        r.insert(p2);
                    }
                }
        }
        return r;
    }
        set<point*> old=level_points(s,pos-1,neg);
        set<point*> r;
        for (set<point*>::const_iterator itr=old.begin();itr!=old.end();++itr) {
                point* p=*itr;
                const vector<t_index> v=p->get_vector();
                for (unsigned int i=0;i<v.size();++i) {
                    if(v[i]>0) {
                        vector<t_index> new_v=v;
                        new_v[i]=new_v[i]+1;
                        point* p2=point_reference(new_v);

                        r.insert(p2);
                    }
                }
        }
        return r;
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

// substitute indices into a coefficient string (no fermat call, just string operations!) (sbases)
string subs(string& str,const vector<t_index>& v) {


string result;
unsigned int length=str.size();
    for (int i=0;i!=length;++i) {
        if ((i+2)>=length) {result=result+str[i];continue;}
        if (!((str[i]=='a') && (str[i+1]=='('))) {result=result+str[i];continue;}
        unsigned int ind=0;
        if ((str[i]=='a') &&
                (str[i+1]=='(') &&
                (str[i+3]==')')) {
                    ind=char2digit(str[i+2]);
                    i+=3;
                } else
        if ((str[i]=='a') &&
                (str[i+1]=='(') &&
                (str[i+4]==')')) {
                    ind=(10*char2digit(str[i+2]))+char2digit(str[i+3]);
                    i+=4;
                }
        if (ind==0) throw 1;
        ind--;
        if(v[ind]>=100) {
            result+=((string)"("+digit2char(v[ind]/100)+digit2char((v[ind]%100)/10)+digit2char(v[ind]%10)+")");
        } else
        if(v[ind]>=10) {
            result+=((string)"("+digit2char(v[ind]/10)+digit2char(v[ind]%10)+")");
        } else
        if(v[ind]>=0) {
            result+=((string)"("+digit2char(v[ind])+")");
        } else
        if(v[ind]<=-100) {
            result+=((string)"(-"+digit2char(-v[ind]/100)+digit2char((-v[ind]%100)/10)+digit2char(-v[ind]%10)+")");
        } else
        if(v[ind]<=-10) {
            result+=((string)"(-"+digit2char(-v[ind]/10)+digit2char(-v[ind]%10)+")");
        } else {
            result+=((string)"(-"+digit2char(-v[ind])+")");
        }
    }



    return result;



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


// applies an IBP (index substitution)
void apply (const string& s,const vector<vector<t_index> >& m,const vector<t_index>& v,const vector<t_index>& ssector,string& ss,vector<point*>& mm,bool no_symmetries,unsigned short thread_number){




int pos=0;
    vector<pair<point*,string> > mon;


    for(vector<vector<t_index> >::const_iterator read=m.begin();read!=m.end();++read) {
            const vector<t_index>& p=*read;
            vector<t_index> new_v;
            for(unsigned int i=0;i!=p.size();++i) new_v.push_back((v[i])+(p[i]));
            vector<t_index> s1=sector(new_v);
            int next=s.find("|",pos);
            string c=s.substr(pos,next-pos);

            pos=next+1;
            if ((s1!=ssector) && !over(ssector,s1)) continue;

            point* new_p=point_reference(new_v);
            if (new_p==NULL) continue;


                c=subs(c,v);

                if (c!="0") {
                    mon.push_back(pair<point*,string>(new_p,c));
                }

    }



    sort(mon.begin(),mon.end(),Sort6);





    for(vector<pair<point*,string> >::iterator read=mon.begin();read!=mon.end();++read) {

        ss+=read->second;
        vector<pair<point*,string> >::iterator read2=read;
        read2++;
        while ((read2!=mon.end()) && (read2->first==read->first)) {

            ss+="+("+read2->second+")";
            read2++;
        }
        read2--;
        read=read2;
        ss+="|";
        mm.push_back(read->first);
    }



    normalize(ss,mm,thread_number);




}




// sort to vectors of indices
bool Sort9(const vector<t_index>& lhs, const vector<t_index>& rhs) {
    if (lhs==rhs) return false;
    vector<t_index> s1=sector(lhs);
    vector<t_index> s2=sector(rhs);
    if (s1!=s2) {
        if (over(s1,s2)) return false;
        if (over(s2,s1)) return true;
        throw 1;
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

// sort monoms
bool Sort8(const pair<vector<t_index>,string>& lhs, const pair<vector<t_index>,string>& rhs)
{
 return Sort9(lhs.first,rhs.first);
}

// find highest term in applied IBP (index substitution)

vector<t_index>  apply_find_highest (const string& s,const vector<vector<t_index> >& mm,const vector<t_index>& v,unsigned short thread_number) {


    vector<t_index> current_sector=sector(v);

    bool first=true;
    vector<t_index> highest;

    for(vector<vector<t_index> >::const_iterator read=mm.begin();read!=mm.end();++read) {
            const vector<t_index>& p=*read;
            vector<t_index> new_v;
            for(unsigned int i=0;i!=p.size();++i) new_v.push_back((v[i])+(p[i]));



            if (sector(new_v)==current_sector) {
                if (first) {highest=new_v;first=false;} else if (Sort9(highest,new_v)) highest=new_v;
            }


    }


    return highest;


}

// sorts points inside an equation
bool Sort5(const pair<pair<vector<t_index>,unsigned short>,pair<string,vector<vector<t_index> > > >& lhs, const pair<pair<vector<t_index>,unsigned short>,pair<string,vector<vector<t_index> > > >& rhs)
{
    unsigned short thread_number=lhs.first.second;

    const string& s1=rhs.second.first;
    const vector<vector<t_index> >& m1=rhs.second.second;
    const string& s2=lhs.second.first;
    const vector<vector<t_index> >& m2=lhs.second.second;
    return(Sort9(apply_find_highest(s1,m1,rhs.first.first,thread_number),apply_find_highest(s2,m2,lhs.first.first,thread_number)));
}


// used to sort IBPs
bool Smaller2(const equation* lhs, const equation* rhs)
{
	int i1=lhs->length-1;
	int i2=rhs->length-1;
	while ((i1>0) && (i2>0)) {
		point* p1=lhs->vmonoms[i1];
		point* p2=rhs->vmonoms[i2];
		if ((*p1)<(*p2)) return true;
		if ((*p2)<(*p1)) return false;
		i2--;i1--;
	}
	if (i2>0) return true;
	return false;

}


// generates IBPs with the given complexity level

void generate_ibps(point* p,const unsigned int pos,const unsigned int neg,vector<equation* >& r,unsigned short thread_number) {


	map<unsigned short,vector<vector<t_index> > >::iterator local_sectors=common::sectors.find(common::global_pn);
        vector<t_index> Sector=local_sectors->second[p->s_number()];
        set<point*> s=level_points(p,pos,neg);
        if (neg==1) {
            set<point*> s2=level_points(p,pos,0);
            for(set<point*>::iterator itr=s2.begin();itr!=s2.end();++itr) s.insert(*itr);
        }
        if (pos==1) {
            set<point*> s2=level_points(p,0,neg);
            for(set<point*>::iterator itr=s2.begin();itr!=s2.end();++itr) s.insert(*itr);
        }
        if ((neg==1) && (pos==1)) {
            set<point*> s2=level_points(p,0,0);
            for(set<point*>::iterator itr=s2.begin();itr!=s2.end();++itr) s.insert(*itr);
        }


        vector<t_index> vector5;

        for (unsigned int itr=0;itr!=Sector.size();++itr) vector5.push_back(5*Sector[itr]);

        vector<pair<string,vector<vector<t_index> > > > ibps= common::ibps.find(common::global_pn)->second;
        vector<pair<pair<vector<t_index>,unsigned short>,pair<string,vector<vector<t_index> > > > > ibps5;
        for (vector<pair<string,vector<vector<t_index> > > >::iterator itr=ibps.begin();itr!=ibps.end();++itr)
            ibps5.push_back(pair<pair<vector<t_index>,unsigned short>,pair<string,vector<vector<t_index> > > >(pair<vector<t_index>,unsigned short>(vector5,thread_number),*itr));

// generate relations in a high point (shift 5) and sort them

        sort(ibps5.begin(),ibps5.end(),Sort5);
        ibps.clear();

        for (vector<pair<pair<vector<t_index>,unsigned short>,pair<string,vector<vector<t_index> > > > >::iterator itr=ibps5.begin();itr!=ibps5.end();++itr)
            ibps.push_back(itr->second);



        vector<vector<t_index> > IBPdegree;

        for(vector<pair<string,vector<vector<t_index> > > > ::iterator vitr=ibps.begin();vitr!=ibps.end();++vitr) {

            string& s=vitr->first;
            vector<vector<t_index> >& m=vitr->second;
            vector<t_index> v=sector_degree(apply_find_highest(s,m,vector5,thread_number),vector5,Sector);
           IBPdegree.push_back(v);
        }


        vector<string> ss;
        vector<vector<vector<t_index> > > mm;
        for(unsigned int i=0;i!=ibps.size();++i) {
                string& s=ibps[i].first;
                vector<vector<t_index> >& m=ibps[i].second;

            ss.push_back(s);
            mm.push_back(m);

        }




        for(set<point*>::iterator itr=s.begin();itr!=s.end();++itr){
            for(unsigned int i=0;i!=ibps.size();++i) {
                point* p2=*itr;

                string sr1;
                vector<point*> mr1;

                apply(ss[i],mm[i],p2->get_vector(),Sector,sr1,mr1,false,thread_number);

                if (!mr1.empty()) {
                    equation* pr(new equation());
                    eq_set(pr,sr1,mr1);


                    r.push_back(pr);
                }
		
		if (!common::all_ibps)
		  if (over(degree((*itr)->get_vector()),IBPdegree[i])) break;
            }
        }





sort(r.begin(),r.end(),Smaller2);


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

// adds encountered masters in a sector to the list
void mark_master_integrals(point* Corner,const unsigned int pos,const unsigned int neg,set<point*>& masters,unsigned short thread_number) {

            if ((pos>0) && (neg>0)) {
                set<point*> p_refs=level_points(Corner,pos-1,neg-1);

                for (set<point*>::iterator pitr=p_refs.begin();pitr!=p_refs.end();++pitr) {
                    if ((p_is_empty(*pitr)) && (masters.find(*pitr)==masters.end())) {

                        masters.insert(*pitr);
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


     
     
     
// adding the point to the list of needed in lower sectors     
void add_needed_lower(map<unsigned short,set<point*> >& needed_lower,point* p,unsigned short current_sector) {
    unsigned short new_sector = p->s_number();
    if (new_sector == current_sector) return;
    map<unsigned short,set<point*> >::iterator itr = needed_lower.find(new_sector);
    if (itr==needed_lower.end()) {
	set<point*> s;
	s.insert(p);
	needed_lower.insert(make_pair<unsigned short,set<point*> >(new_sector,s));
    } else {
        itr->second.insert(p);               
    }
  
}
     
     
     
/* main worker in a sector
 * tries different methods
 * such as searching for an sbasis or lbases
 * if nothing uses Laporta
 */

map<unsigned short,set<point*> > Laporta(void* par) {

	map<unsigned short,set<point*> > needed_lower;



        unsigned short thread_number=((Laporta_params*) par)->thread_number;


        sync_test(thread_number,false);


        unsigned short ssector_number=((Laporta_params*) par)->sector_number;

        //set<point*>* needed=&(((Laporta_params*) par)->needed);
	
		

	kyotocabinet::PolyDB* pdb = (kyotocabinet::PolyDB*)common::points[ssector_number];
        kyotocabinet::HashDB* hdb = (kyotocabinet::HashDB*)pdb->db_;


        class VisitorImpl : public kyotocabinet::DB::Visitor {
              // call back function for an existing record
              const char* visit_full(const char* kbuf, size_t ksiz, const char* vbuf, size_t vsiz, size_t *sp) {
                     point* test= *((point **) kbuf);
		     needed.insert(test);
		     return NOP;
               }
               // call back function for an empty record space
               const char* visit_empty(const char* kbuf, size_t ksiz, size_t *sp) {
                     return NOP;
               }
	       public:                                            
                  set<point*> needed;
         } visitor;

         if (!pdb->iterate(&visitor, false)) {
               cerr << "Iterate error on Laporta start: " << ssector_number << endl;
               throw 1;
         }
	
	 set<point*>* needed = &visitor.needed;
	
	
        set<point*> masters;

       map<unsigned short,vector<vector<t_index> > >::iterator local_sectors=common::sectors.find(common::global_pn);
        vector<t_index> ssector=local_sectors->second[ssector_number];
        vector<t_index> c=corner(ssector);

        point* Corner=point_reference(c);
        int n=ssector.size();

        unsigned int virts_number=1;

        start:

        size_t size;

        if (needed->size()==0) {
            if (common::threads_number!=1) cout<<"Thread "<<thread_number<<": ";
            cout<<"sector with no integrals."<<endl;
            throw 1;
        }

        needed->insert(Corner);
 


        set<point*,indirect_more> ivpl;

        set<vector<unsigned int> > input_levels;

        set<point*>::iterator ivpl_counter;
        //list<point*>::iterator ivpl_counter=ivpl.begin();

        vector<bool>& ehandle_has_local=common::ehandle_has.find(common::global_pn)->second;



        for (set<point*>::iterator read=needed->begin();read!=needed->end();++read) {
                    const vector<t_index> v=(**read).get_vector();
                    vector<unsigned int> l=level(v);
                    l=needed_level(l[0],l[1]);
                    input_levels.insert(l);
                    ivpl.insert(*read);
        }



if (common::threads_number==1) {
        cout<<"Working in {"<<common::global_pn<<",";
        print_vector(ssector);
        cout<<"} "<<sector_number(ssector)<<endl;
}




// now checking for a new LBASIS

    map<pair<unsigned short,unsigned short>,vector<pair<vector<pair<vector<t_index>,pair<short,bool> > >,vector<pair<string,vector<pair<vector<t_index>, short> > > > > > >::iterator litr=common::lbases.find(pair<unsigned short,unsigned short>(common::global_pn,ssector_number));

    if(litr!=common::lbases.end()) {
        cout<<"L-basis found."<<endl;
        vector<pair<vector<pair<vector<t_index>,pair<short,bool> > >,vector<pair<string,vector<pair<vector<t_index>, short> > > > > > lbasis=litr->second;
        for (ivpl_counter=ivpl.begin();ivpl_counter!=ivpl.end();++ivpl_counter) {
            point* p=*ivpl_counter;
            if ((!p_is_empty(p)) || (masters.find(p)!=masters.end())) continue;
            vector<t_index> y=p->get_vector();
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
                    vector<pair<point*,string> > mon;
                    vector<pair<string,vector<pair<vector<t_index>, short> > > > terms=ritr->second;
                    mon.reserve(terms.size());
                    int titrc=0;

                    map<vector<t_index>,string> local_coeffs;

                    for (vector<pair<string,vector<pair<vector<t_index>, short> > > >::iterator titr=terms.begin();titr!=terms.end();++titr) {
                        titrc++;
                        vector<t_index> new_v;
                        for(unsigned int i=0;i!=n;++i) {
                            t_index sum=titr->second[i].second;
                            for(unsigned int j=0;j!=n;++j) {
                                sum+=(y[j]*titr->second[i].first[j]);
                            }
                            new_v.push_back(sum);
                        }
                        vector<t_index> s1=sector(new_v);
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
                        calc_wrapper(ss,thread_number);
                        if (ss!="0") {
                            point* new_p=point_reference(local_coeffs_itr->first);
                            if (new_p==NULL) continue;
                            if (new_p->s_number()==1) {
                                cout<<"Incorrect l-rule for "<<*p<<endl;
                                cout<<"Sending to "<<*new_p<<endl;
                                throw 1;
                            }
                            if (new_p->s_number()!=p->s_number()) {
                                if (new_p->level()>=p->level()) {
                                    cout<<"Incorrect l-rule for "<<*p<<endl;
                                    cout<<"Sending to "<<*new_p<<endl;
                                    throw 1;
                                }
                            }
                            mon.push_back(pair<point*,string>(new_p,ss));
                        }
                    }

                    mon.push_back(pair<point*,string>(p,"-1"));
                    sort(mon.begin(),mon.end(),Sort6);
                    string ss;
                    vector<point*> mr1;

                    for(vector<pair<point*,string> >::iterator read=mon.begin();read!=mon.end();++read) {
                        ss+=read->second;
                        ss+="|";
                        mr1.push_back(read->first);
                    }

                    if ((mr1.empty()) || mr1[mr1.size()-1]!=p) {
                        cout<<"LBasis ordering error: "<<*p<<" -> "<<endl;
                        for(vector<point*>::iterator it=mr1.begin();it!=mr1.end();++it)
                            cout<<**it<<", "<< endl;
                        throw 1;
                    }
                    made_table=true;
                    p_set(p,ss,mr1);
                    for (int j=0;j!=mr1.size();++j) {
                        point* new_p=mr1[j];
                        (mr1[j])->set_needed(p->level(),p->s_number());
			add_needed_lower(needed_lower,mr1[j],p->s_number());
                        ehandle_has_local[mr1[j]->s_number()]=true;
                        if ((mr1[j]!=p) && (mr1[j]->s_number()==ssector_number)) {
                            ivpl.insert(ivpl_counter,mr1[j]);
                        }
                    }
                    break;
                }  // if satisfies





            } // rule cycle
            if (!made_table) {
                cout<<"New master integral: "<<*(p)<<endl;
                masters.insert(p);
            }
            //working.pop_front();                                          !!!!!!!!!!!! should be put here, but after iteration ++
           // throw 1;
        }

        common::db_size1[ssector_number]=realsize(common::points[ssector_number]);
        clear_sector(ssector_number);
        sync_test(thread_number,true);


        return needed_lower;
    }


map<pair<unsigned short,unsigned short>,pair<vector<t_index>,vector<pair<vector<pair<string,vector<t_index> > >,t_index> > > >::iterator ditr=common::dbases.find(pair<unsigned short,unsigned short>(common::global_pn,ssector_number));
    if (ditr!=common::dbases.end()) {
        pair<vector<t_index>,vector<pair<vector<pair<string,vector<t_index> > >,t_index> > > dbasis=ditr->second;
        cout<<"L-symmetry found."<<endl;
        for (ivpl_counter=ivpl.begin();ivpl_counter!=ivpl.end();++ivpl_counter) {
            point* p=*ivpl_counter;
       //     cout<<*p<<endl;
            if ((!p_is_empty(p)) || (masters.find(p)!=masters.end())) continue;
            //point* p=*it;
            //cout<<*p<<endl;
            //cout<<working.size()<<endl;
            vector<t_index> y=p->get_vector();
            //cout<<2<<endl;
            vector<vector<pair<string,vector<t_index> > > > product;
            vector<t_index> new_y;
            for (int j=0;j!=y.size();j++) {
                if (dbasis.first[j]==0) new_y.push_back(0); else new_y.push_back(y[dbasis.first[j]-1]);
            }
            vector<pair<string,vector<t_index> > > new_term;
            new_term.push_back(pair<string,vector<t_index> >("1",new_y));
            product.push_back(new_term);
            for(vector<pair<vector<pair<string,vector<t_index> > >,t_index> >::iterator pitr=dbasis.second.begin();pitr!=dbasis.second.end();pitr++) {
                int power=-y[pitr->second-1];
                if (power<0) {cout<<"Wrong delayed rule: ";print_vector(y);cout<<endl;throw 1;}
                for (int j=0;j!=power;j++) {
                    product.push_back(pitr->first);
                }
            }

            map<vector<t_index>,string> local_coeffs;


            for(vector<vector<pair<string,vector<t_index> > > >::iterator pitr=product.begin();pitr!=product.end();++pitr) {
                map<vector<t_index>,string> new_local_coeffs;
                vector<pair<string,vector<t_index> > > v1=*pitr;
                if (local_coeffs.empty()) {
                    for (vector<pair<string,vector<t_index> > >::iterator i1=v1.begin();i1!=v1.end();i1++) {
                        new_local_coeffs.insert(pair<vector<t_index>,string>(i1->second,i1->first));
                    }
                } else {
                    for (vector<pair<string,vector<t_index> > >::iterator i1=v1.begin();i1!=v1.end();i1++) {
                        for (map<vector<t_index>,string>::iterator i2=local_coeffs.begin();i2!=local_coeffs.end();i2++) {
                            vector<t_index> new_v;
                            for (unsigned short u=0;u!=i1->second.size();u++) new_v.push_back(i1->second[u]+i2->first[u]);
                            map<vector<t_index>,string>::iterator i3=new_local_coeffs.find(new_v);
                            string new_c="("+i1->first+")*("+i2->second+")";
                            if (i3==new_local_coeffs.end()) {
                                new_local_coeffs.insert(i3,pair<vector<t_index>,string>(new_v,"("+new_c+")"));
                            } else {
                                i3->second=i3->second+"+"+"("+new_c+")";
                            }
                        }
                    }
                }
                local_coeffs.clear();
                for (map<vector<t_index>,string>::iterator i3=new_local_coeffs.begin();i3!=new_local_coeffs.end();++i3) {
                    string &ss=i3->second;
                    calc_wrapper(ss,thread_number);
                    if (ss!="0") {
                        local_coeffs.insert(*i3);
                    }
                }
                //cout<<local_coeffs.size()<<endl;
            }



            vector<pair<point*,string> > mon;

            for (map<vector<t_index>,string>::iterator local_coeffs_itr=local_coeffs.begin();local_coeffs_itr!=local_coeffs.end();++local_coeffs_itr) {
                string &ss=local_coeffs_itr->second;
                //calc_wrapper(ss,thread_number);
                if (ss!="0") {
                    point* new_p=point_reference(local_coeffs_itr->first);
                    if (new_p==NULL) continue;
                    if (new_p->s_number()==1) {
                        cout<<"Incorrect l-rule for "<<*p<<endl;
                        cout<<"Sending to "<<*new_p<<endl;
                        throw 1;
                    }
                    if ((new_p->s_number()==p->s_number()) && (new_p!=p)) {
                        cout<<"Incorrect l-rule for "<<*p<<endl;
                        cout<<"Sending to "<<*new_p<<endl;
                        throw 1;
                    }
                    if (new_p->s_number()!=p->s_number()) {
                        if (new_p->level()>p->level()) {
                            cout<<"Incorrect l-rule for "<<*p<<endl;
                            cout<<"Sending to "<<*new_p<<endl;
                            throw 1;
                        }
                        if (new_p->level()==p->level()) {
                            if (common::lsectors.find(pair<unsigned short,vector<t_index> >(common::global_pn,sector(new_p->get_vector())))==common::lsectors.end()) {
                            cout<<"Incorrect l-rule for "<<*p<<endl;
                            cout<<"Sending to "<<*new_p<<endl;
                            throw 1;
                            }
                        }
                    }



                    mon.push_back(pair<point*,string>(new_p,ss));
                }
            }



            mon.push_back(pair<point*,string>(p,"-1"));
            // product ready, now sorting, joining, evaluating

            sort(mon.begin(),mon.end(),Sort6);
            string ss;
            vector<point*> mr1;
            for(vector<pair<point*,string> >::iterator read=mon.begin();read!=mon.end();++read) {
                ss+=read->second;
                vector<pair<point*,string> >::iterator read2=read;
                read2++;
                while ((read2!=mon.end()) && (read2->first==read->first)) {
                    ss+="+("+read2->second+")";
                    read2++;
                }
                read2--;
                read=read2;
                ss+="|";
                mr1.push_back(read->first);
            }


            if ((mr1.empty()) || mr1[mr1.size()-1]!=p) {
                cout<<"LSymmetry ordering error: "<<*p<<" -> "<<endl;
                for(vector<point*>::iterator it=mr1.begin();it!=mr1.end();++it)
                    cout<<**it<<", "<< endl;
                    throw 1;
            }

            p_set(p,ss,mr1);

            for (int j=0;j!=mr1.size();++j) {
                point* new_p=mr1[j];
                (mr1[j])->set_needed(p->level(),p->s_number());
		add_needed_lower(needed_lower,mr1[j],p->s_number());
                ehandle_has_local[mr1[j]->s_number()]=true;
                if ((mr1[j]!=p) && (mr1[j]->s_number()==ssector_number)) {
                    ivpl.insert(ivpl_counter,mr1[j]);
                }
            }

        }
        common::db_size1[ssector_number]=realsize(common::points[ssector_number]);
        clear_sector(ssector_number);
        sync_test(thread_number,true);

        return needed_lower;
    }
    //cout<<"Going on"<<endl;



// now checking if there is a basis!!!
    map<pair<unsigned short,vector<t_index> >,vector<pair<pair<pair<string,vector<vector<t_index> > > ,vector<vector<t_index> > >,pair<vector<t_index>,vector<vector<t_index> > > > > >::iterator bitr=common::sbases.find(pair<unsigned short,vector<t_index> >(common::global_pn,sector(c)));
    if ((bitr!=common::sbases.end()) && (!((bitr->second).empty()))) {
//    if (false) {
        if (common::threads_number!=1) cout<<"Thread "<<thread_number<<": ";
        cout<<"S-basis found."<<endl;
        vector<pair<pair<pair<string,vector<vector<t_index> > > ,vector<vector<t_index> > >,pair<vector<t_index>,vector<vector<t_index> > > > >& basis=bitr->second;
        vector<string> ss;
        vector<vector<vector<t_index> > > mm;
        vector<vector<t_index> > hh;
        vector<vector<vector<t_index> > > aa;
        vector<vector<vector<t_index> > > uu;
        int l=basis.size();
        for(int i=0;i!=l;++i) {
            ss.push_back(basis[i].first.first.first);
            mm.push_back(basis[i].first.first.second);
            hh.push_back(basis[i].second.first);
            aa.push_back(basis[i].second.second);
            uu.push_back(basis[i].first.second);
        }
         for (ivpl_counter=ivpl.begin();ivpl_counter!=ivpl.end();++ivpl_counter) {
            point* p=*ivpl_counter;
            if ((!p_is_empty(p)) || (masters.find(p)!=masters.end())) continue;
            bool made_table=false;
            vector<t_index> y=p->get_vector();

            for (int i=0;i!=l;++i) {
                string& s=ss[i];
                vector<vector<t_index> >& m=mm[i];
                vector<t_index>& h=hh[i];
                vector<vector<t_index> >& a=aa[i];
                vector<vector<t_index> >& u=uu[i];


                bool possible=false;
                for (int j=0;j!=a.size();++j) {
                    vector<t_index> vardeg;
                    for(int k=0;k!=h.size();++k) vardeg.push_back(h[k]+a[j][k]);

                    if (over(degree(y),degree(vardeg))) {possible=true;break;}
                }
                if ((!u.empty())) {
                    vector<t_index> vardeg;

                    for(int k=0;k!=h.size();++k) vardeg.push_back(y[k]-u[0][k]);



                    bool bad=false;
                    for(int k=0;k!=h.size();++k) if((u[1][k]!=0) && (vardeg[k]%u[1][k]!=0)) {bad=true;break;}
                    if (!bad) {
                        int coefff=0;
                        for(int k=1;k!=h.size();++k) {
                            if (u[1][k]!=0) {
                                coefff=vardeg[k]/u[1][k];
                                break;
                            }
                        }
                        if (coefff>=0) {
                            for(int k=0;k!=h.size();++k) if(vardeg[k]!=coefff*u[1][k]) {bad=true;break;}
                            if (!bad) {
                                    possible=true;
                            }
                        }
                    }

                }
                if (possible) {


                    vector<t_index> diff;
                    for (int j=0;j!=y.size();++j) diff.push_back(y[j]-h[j]);
                    string sr1;
                    vector<point*> mr1;
                    apply(s,m,diff,ssector,sr1,mr1,false,thread_number);

                    if ((mr1.empty()) || (mr1[mr1.size()-1]!=p)) {
                        continue;
                    }
                    made_table=true;
                    //equation::equations[p]=new equation();
                    p_set(p,sr1,mr1);
                    for (int j=0;j!=mr1.size();++j) {
                        (mr1[j])->set_needed(p->level(),p->s_number());
			add_needed_lower(needed_lower,mr1[j],p->s_number());
                        ehandle_has_local[mr1[j]->s_number()]=true;
                        if ((mr1[j]!=p) && (mr1[j]->s_number()==ssector_number)) {
                            //ivpl.push_back(mr1[j]);
                            ivpl.insert(ivpl_counter,mr1[j]);
                        }
                    }
                    break;
                }
            }
            if (!made_table) {
                cout<<"New master integral: "<<*(p)<<endl;
                masters.insert(p);
            }
        }


        common::db_size1[ssector_number]=realsize(common::points[ssector_number]);
        clear_sector(ssector_number);
        sync_test(thread_number,true);

        return needed_lower;
    }
// ok, back to Laporta



    set<vector<unsigned int>,level_smaller> levels;
    for (set<vector<unsigned int> >::iterator itr=input_levels.begin();itr!=input_levels.end();++itr) {

  //      cout<<"Thread "<<thread_number<<": "<<(*itr)[0]<<"-"<<(*itr)[1]<<endl;
        vector<vector<unsigned int> > here_levels=under_levels((*itr)[0],(*itr)[1]);
        for (vector<vector<unsigned int> >::iterator litr=here_levels.begin();litr!=here_levels.end();++litr) {
            vector<unsigned int> current_level=*litr;
            pair<pair<unsigned short,vector<t_index> >,pair<int,int> > triple = pair<pair<unsigned short,vector<t_index> >,pair<int,int> >
                    (pair<unsigned short,vector<t_index> >(common::global_pn,ssector),
                    pair<int,int>(current_level[0],current_level[1]));
            if (common::used_ibps.find(triple)==common::used_ibps.end())
                levels.insert(current_level);
        }
    }


    if (levels.size()==0) {cerr<<"No levels"<<endl;//throw 1;

        common::db_size1[ssector_number]=realsize(common::points[ssector_number]);
        sync_test(thread_number,true);

        return needed_lower;
    }

    int max_sum=(*levels.rbegin())[0]+(*levels.rbegin())[1];
    set<vector<unsigned int> >::const_iterator itr=levels.begin();
    for (int current_sum=2;
            //current_sum!=max_sum+1;
            (itr!=levels.end());
            ++current_sum) {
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


        sync_test(thread_number,false);

        if (common::threads_number!=1) cout<<"Thread "<<thread_number<<": ";
        for (set<vector<unsigned int> >::const_iterator litr=current_levels.begin();litr!=current_levels.end();++litr) {
            vector<unsigned int> current_level=*litr;
            cout<<"("<<current_level[0]<<","<<current_level[1]<<") ";
        }
            cout<<endl;


            //time_t start_time=time(NULL);
            timeval start_time;
            gettimeofday(&start_time,NULL);


           vector<equation* > eqs;

        for (set<vector<unsigned int> >::const_iterator litr=current_levels.begin();litr!=current_levels.end();++litr)  {
            vector<unsigned int> current_level=*litr;
            generate_ibps(Corner,current_level[0],current_level[1],eqs,thread_number);
        }


            for(vector<equation* >::iterator itr2=eqs.begin();itr2!=eqs.end();++itr2) {

                equation* current=*itr2;
                set<point*,indirect_more> needed;
                for(int l=0;l!=current->length;++l) {
                    needed.insert(current->vmonoms[l]);
                };
                bool has_high;
                set<point*,indirect_more> current_set=expressed_by(needed,masters,true,&Corner,&has_high);
                if (!(has_high)) {eq_free(current);continue;}
                pass_back(thread_number,current_set,&Corner,&virts_number,&ivpl,&ivpl_counter);
                    string s;
                    vector<point*> m;
                    eq_get(current,s,m);
                bool changed=false;
                point* after=apply_table(thread_number,s,m,&changed,&Corner,NULL,&virts_number,&ivpl,&ivpl_counter);
                if ((after!=NULL) && ((*Corner)<=(*after))) {
                    p_set(after,s,m);
                }
                eq_free(current);





            } //equation cycle

            timeval stop_time;
            gettimeofday(&stop_time,NULL);
            timeval diff_time;
            timeval_subtract(&diff_time,&stop_time,&start_time);
            if (common::threads_number!=1) cout<<"Thread "<<thread_number<<": ";
            cout<<"Equations: "<<eqs.size()<<", ";
            cout<<"reduction time: "<<(double)diff_time.tv_sec+((double)diff_time.tv_usec/1000000.0)<<endl;
            eqs.clear();



            for (set<vector<unsigned int> >::const_iterator litr=current_levels.begin();litr!=current_levels.end();++litr)  {
                vector<unsigned int> current_level=*litr;
                pair<pair<unsigned short,vector<t_index> >,pair<int,int> > triple = pair<pair<unsigned short,vector<t_index> >,pair<int,int> >
                    (pair<unsigned short,vector<t_index> >(common::global_pn,ssector),
                    pair<int,int>(current_level[0],current_level[1]));
                common::used_ibps.insert(triple);
                mark_master_integrals(Corner,current_level[0],current_level[1],masters,thread_number);
            }

                ivpl.clear();
                for (set<point*>::iterator read=needed->begin();read!=needed->end();++read) ivpl.insert(*read);
                bool done=true;
                for (ivpl_counter=ivpl.begin();ivpl_counter!=ivpl.end();++ivpl_counter) {
                    point* p =*ivpl_counter;
		    vector<point *> monoms=p_get_monoms(p);
		    if (!monoms.empty()) {                        
                        for (vector<point *>::iterator mitr=monoms.begin();mitr!=monoms.end();++mitr) if((*mitr)->s_number()==ssector_number) ivpl.insert(ivpl_counter,(*mitr));
                    } else
                    if (masters.find(p)==masters.end()) {
                            done=false;
                            break;
                    }
                }

                if (done) {
                    ivpl.clear();
                    for (set<point*>::iterator read=needed->begin();read!=needed->end();++read) ivpl.insert(*read);
                    bool done=true;
                    for (ivpl_counter=ivpl.begin();ivpl_counter!=ivpl.end();++ivpl_counter) {
                        point* p =*ivpl_counter;
			vector<point *> monoms=p_get_monoms(p);
                        if (!monoms.empty()) {
                            
                            for (vector<point *>::iterator mitr=monoms.begin();mitr!=monoms.end();++mitr) {

                                if((*mitr)->s_number()==ssector_number) ivpl.insert(ivpl_counter,(*mitr));
                                (*mitr)->set_needed(p->level(),p->s_number());
				add_needed_lower(needed_lower,*mitr,p->s_number());
                                ehandle_has_local[(*mitr)->s_number()]=true;
                            }
                        } else {

                                if (common::threads_number!=1) cout<<"Thread "<<thread_number<<": ";
                                cout<<"New master integral: "<<*((p))<<endl;
                        }
                    }

                    common::db_size1[ssector_number]=realsize(common::points[ssector_number]);
                    clear_sector(ssector_number);
                    sync_test(thread_number,true);

                    return needed_lower;
                }



    }


            if (common::threads_number!=1) cout<<"Thread "<<thread_number<<": ";
            cout<<"FAILED TO RESOLVE ALL INTEGRALS, STARTING NEW PASS."<<endl;

            ivpl.clear();
                for (set<point*>::iterator read=needed->begin();read!=needed->end();++read)
                {
                ivpl.insert(*read);

                }


                bool done=true;
                for (ivpl_counter=ivpl.begin();ivpl_counter!=ivpl.end();++ivpl_counter) {
                    point* p =*ivpl_counter;
		    vector<point *> monoms=p_get_monoms(p);
                    if (!monoms.empty()) {
                        
                        for (vector<point *>::iterator mitr=monoms.begin();mitr!=monoms.end();++mitr) if((*mitr)->s_number()==ssector_number) ivpl.insert(ivpl_counter,(*mitr));
                    } else
                    if (masters.find(p)==masters.end()) {
                            needed->insert(p);


                    }
                }


            goto start;



}


void Evaluate(point* p) {
    set<point*,indirect_more> s;
    s.insert(p);
    Evaluate(s);
}

// remove unneeded integrals after the sector is over
void clear_sector(unsigned short sn) {


                            int64_t records2;
                            records2=kcdbcount(common::points[sn]);
                            double records2log;
                            records2log=log2(records2);
                            cout<<"Database "<<sn<<" has size "<<GBsize(realsize(common::points[sn]))<<" and "<<records2<<" entries (log = "<<records2log<<")"<<endl;



                        kyotocabinet::PolyDB* pdb = (kyotocabinet::PolyDB*)common::points[sn];
                        class VisitorImpl : public kyotocabinet::DB::Visitor {
                            // call back function for an existing record
                            const char* visit_full(const char* kbuf, size_t ksiz, const char* vbuf, size_t vsiz, size_t *sp) {
                                point* test= *((point **) kbuf);
                                if (!(test->virt())) {
                                    size_t size;
                                    char kbuf2[MAX_IND+1];
                                    vector<t_index> v=test->get_vector();
                                    for (int i=0;i!=MAX_IND+1;++i) if(i<v.size()) kbuf2[i]=v[i]; else kbuf2[i]=127;

                                    if (!kcdbremove(point::pdbhandle,(const char*)kbuf2,MAX_IND+1)) {
                                        cout<<"CAN'T REMOVE IN CLEAR SECTOR !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!"<<endl
                                            <<kcdbecode(point::pdbhandle)<<endl<<kcdbemsg(point::pdbhandle)<<endl<<*test<<endl;
                                            throw 1;
                                    }
                                }
                                if (!(test->is_needed())) {
                                    //p_free(test);
                                    __sync_fetch_and_add(&common::eqs_cur,-1);
                                    __sync_fetch_and_add(common::entries+sn,-1);
                                    delete test;
                                    return REMOVE;
                                } else return NOP;
                            }
                            // call back function for an empty record space
                            const char* visit_empty(const char* kbuf, size_t ksiz, size_t *sp) {
                                return NOP;
                            }
                            public:
                            unsigned short sn;
                        } visitor;

                        visitor.sn=sn;
                        if (!pdb->iterate(&visitor, false)) {
                            cerr << "iterate error: " << sn << endl;
                            throw 1;
                        }

                        close_database(common::points+sn,sn);


}

// clear garbage at forward stage
void clear_garbage(set<unsigned short> this_sectors) {



    KCCUR* cur=kcdbcursor(point::pdbhandle);
    kccurjump(cur);

    point** value;
    size_t size;
    while (true) {
        point* test;
        value=(point **) kccurgetvalue(cur, &size, 0);
        if (value==NULL) break;
        test=*value;
        kcfree(value);

        if (test==NULL)  kccurremove(cur);
        else {
            unsigned short sn=test->s_number();
            if (this_sectors.find(sn)!=this_sectors.end()) {
                // if it's not needed for substitutions
                if (!(test->is_needed())) delete test;
                // but we do not need it's coordinates any way
                kccurremove(cur);
            }  else kccurstep(cur);
        }
    }
    kccurdel(cur);

    cout<<"Clearing done"<<endl;
}

/* if database 0 has to be optimized (low bucket),
 * all threads have to be stopped
 * this procedure waits for all of them to stop,
 * optimizes the database and releases threads
 */
void sync_test(int i,bool finished) {

    pthread_mutex_lock(&pause_mutex);

    working_threads--;

    if (finished) cout<<"THREAD "<<i<<" FINISHED"<<endl;


    if (needs_pause) {
        pthread_cond_signal(&waiting_for_other_threads);
        pthread_cond_wait(&waiting_for_main_thread,&pause_mutex);
    } else {

        bool needs_restart2=false;
        if (optimize_database(false,&needs_restart2)) {
            needs_pause=true;
            cout<<"Synchronizing threads"<<endl;
            while (working_threads>0) {
                cout<<"Remaining: "<<working_threads<<endl;
                pthread_cond_wait(&waiting_for_other_threads,&pause_mutex);
            }
            cout<<"Threads synchronised"<<endl;
            db_info();
            optimize_database(true,&needs_restart2);
            cout<<"Threads released"<<endl;
            needs_pause=false;
            pthread_cond_broadcast(&waiting_for_main_thread);
        }
    }

    working_threads++;
    pthread_mutex_unlock(&pause_mutex);
}



// clear garbage at backward stage
void clear_on_substitutions(int clev,int last_level) {

                                    open_database(common::points+clev,common::msiz,clev);
                                        kyotocabinet::PolyDB* pdb = (kyotocabinet::PolyDB*)common::points[clev];
                                        kyotocabinet::HashDB* hdb = (kyotocabinet::HashDB*)pdb->db_;


                                        class VisitorImpl : public kyotocabinet::DB::Visitor {
                                            // call back function for an existing record
                                            const char* visit_full(const char* kbuf, size_t ksiz, const char* vbuf, size_t vsiz, size_t *sp) {
                                                point* test= *((point **) kbuf);
						
						if ((vsiz!=0) && (((unsigned short *)vbuf)[0]!=0) 
                                                    //&& (static_s.find(test)==static_s.end())
                                                    && (test->needed_up_to_level()<=visitor_last_level)) {
                                                    delete test;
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

                                        common::db_size3[clev]=realsize(common::points[clev]);



	  close_database(common::points+clev,clev);

}

/* substitution in a sector at the backward stage
 */
void* substitution_thread(void* par)  {
    unsigned short thread_number=((pass_back_wrapper_params*) par)->thread_number;

    int test_sector;
    while (true) {
        pthread_mutex_lock(&substitution_mutex);
            if (static_needed_sectors_itr==static_needed_sectors.end()) break;
            test_sector=*static_needed_sectors_itr;
            static_needed_sectors_itr++;

            needed_for[test_sector].insert(test_sector);
            for (set<unsigned short>::iterator itr=needed_for[test_sector].begin();itr!=needed_for[test_sector].end();++itr) {
                if (!common::points_open[*itr]) {
		    //cout<<"DATABASE "<<*itr<<" opened."<<endl;
                    open_database(common::points+*itr,common::msiz,*itr);
                }
            }
            now_running.insert(test_sector);

        pthread_mutex_unlock(&substitution_mutex);






        unsigned short ssector_number=test_sector;

        kyotocabinet::PolyDB* pdb = (kyotocabinet::PolyDB*)common::points[ssector_number];
        class VisitorImpl : public kyotocabinet::DB::Visitor {
            // call back function for an existing record
            const char* visit_full(const char* kbuf, size_t ksiz, const char* vbuf, size_t vsiz, size_t *sp) {
                point* test= *((point **) kbuf);
                s.insert(test);
                return NOP;
            }
            const char* visit_empty(const char* kbuf, size_t ksiz, size_t *sp) {
                return NOP;
            }
            public:
            set<point*,indirect_more> s;
        } visitor;

        if (!pdb->iterate(&visitor, false)) {
            cerr << "iterate error: " << ssector_number << endl;
            throw 1;
        }
        set<point*,indirect_more>&needed=visitor.s;

        if (common::threads_number!=1) cout<<"THREAD "<<thread_number<<": ";
        cout<<"Substituting in {"<<common::global_pn<<",";
                        print_vector(common::sectors.find(common::global_pn)->second[ssector_number]);
                        cout<<"} "<<ssector_number<<" ("<<needed.size()<<" integrals)"<<endl;


        timeval start_timeA,stop_timeA;
        gettimeofday(&start_timeA,NULL);


        pass_back(thread_number,needed);

        gettimeofday(&stop_timeA,NULL);

        __sync_fetch_and_add_8(&common::thread_time,1000000*(stop_timeA.tv_sec-start_timeA.tv_sec)+(stop_timeA.tv_usec-start_timeA.tv_usec));



        pthread_mutex_lock(&substitution_mutex);
            __sync_fetch_and_add(&total_substituted,needed.size());

            now_running.erase(now_running.find(ssector_number));
            for (set<unsigned short>::iterator itr=needed_for[ssector_number].begin();itr!=needed_for[ssector_number].end();++itr) {
                bool needed=false;
                for (set<unsigned short>::iterator ritr=now_running.begin();ritr!=now_running.end();++ritr) {
                    for (set<unsigned short>::iterator litr=needed_for[*ritr].begin();litr!=needed_for[*ritr].end();++litr) {
                        if (*litr==*itr) needed=true;
                    }
                }
                if (!needed) {
		    //cout<<"DATABASE "<<*itr<<" closed."<<endl;
                    close_database(common::points+*itr,*itr);
                }
            }


        pthread_mutex_unlock(&substitution_mutex);

        if (common::threads_number!=1) cout<<"THREAD "<<thread_number<<": done"<<endl;

    }
    pthread_mutex_unlock(&substitution_mutex);



}


/*  the thread that cleans up garbage during substitutions */
void* clear_on_substitutions_thread(void* par) {
    int sn;
    while (true) {
        pthread_mutex_lock(&clearing_mutex);
            if (static_needed_sectors_itr==static_needed_sectors.end()) break;
            sn=*static_needed_sectors_itr;
            static_needed_sectors_itr++;
        pthread_mutex_unlock(&clearing_mutex);

        clear_on_substitutions(sn,static_last_level);
    }
    pthread_mutex_unlock(&clearing_mutex);
}

/* a wrapper procedure for a sector reduction
 * prepares sets of points for sectors,
 * submits them to ready fermat workers
 */
void* Laporta_wrapper(void * par) {

    pthread_mutex_lock(&pause_mutex);
    working_threads++;
    pthread_mutex_unlock(&pause_mutex);


    unsigned short test_sector;

    unsigned short thread_ready=((pass_back_wrapper_params*) par)->thread_number;


//    int thread_ready=0;

    while (true) {
        pthread_mutex_lock(&main_mutex);
            if (set_this_level_itr==set_this_level.end()) break;
            test_sector=(*set_this_level_itr)->s_number();

            cout<<"STARTING THREAD "<<thread_ready<<" for {"<<common::global_pn<<",";
            print_vector(common::sectors.find(common::global_pn)->second[test_sector]);
                    cout<<"} "<<test_sector<<endl;
	    
	    
            open_database(common::points+test_sector,common::msiz,test_sector);

            params[thread_ready].sector_number=test_sector;
            params[thread_ready].thread_number=thread_ready;
            params[thread_ready].needed.clear();

            set<point*,indirect_more>::iterator llitr2=set_this_level_itr;
            while (llitr2!=set_this_level.end()) {
                if ((*llitr2)->s_number()==test_sector) ++llitr2; else break;
            }

            params[thread_ready].needed.insert(set_this_level_itr,llitr2);

            set_this_level_itr=llitr2;

        pthread_mutex_unlock(&main_mutex);


        timeval start_timeA,stop_timeA;
        gettimeofday(&start_timeA,NULL);

        map<unsigned short,set<point*> > needed_lower = Laporta((void*) (&(params[thread_ready])));

        gettimeofday(&stop_timeA,NULL);

        __sync_fetch_and_add_8(&common::thread_time,1000000*(stop_timeA.tv_sec-start_timeA.tv_sec)+(stop_timeA.tv_usec-start_timeA.tv_usec));

        //increase_atomic_double(&common::thread_time,((double)(stop_timeA.tv_sec-start_timeA.tv_sec)+((double)(stop_timeA.tv_usec-start_timeA.tv_usec)/1000000.0)));


        pthread_mutex_lock(&main_mutex);
            to_remove.insert(params[thread_ready].sector_number);
            set<unsigned short> to_remove_now;
            to_remove_now.insert(to_remove.begin(),to_remove.end());
	    
	    
	    
	    
	    for (map<unsigned short,set<point*> >::iterator itr=needed_lower.begin();itr!=needed_lower.end();++itr) {      
	      //cout<<itr->first<<endl;
	      open_database(common::points+(itr->first),common::msiz,(itr->first));
	      string s="";
	      vector<point*> m;
	      for (set<point*>::iterator itr2 = itr->second.begin(); itr2 != itr->second.end(); ++itr2) {
		p_set(*itr2,s,m); 	    
	      }      
	      close_database(common::points+(itr->first),(itr->first));
	    }
	
	    
	    
	    
	    
	    
        pthread_mutex_unlock(&main_mutex);

        if (pthread_mutex_trylock(&clearing_mutex)==0) {  //nobody else is clearing
            //wait(1);
            clear_garbage(to_remove_now); //clear
            pthread_mutex_lock(&main_mutex);  //go for removing those sectors from the needed lists
                for (set<unsigned short>::iterator ditr=to_remove_now.begin();ditr!=to_remove_now.end();++ditr) {
                    to_remove.erase(to_remove.find(*ditr));
                }
            pthread_mutex_unlock(&main_mutex);
            pthread_mutex_unlock(&clearing_mutex);
        } else cout<<"Not clearing"<<endl;



    }





    pthread_mutex_unlock(&main_mutex);

    pthread_mutex_lock(&pause_mutex);
    working_threads--;
    pthread_mutex_unlock(&pause_mutex);



}




// mane evaluation routine

void Evaluate(set<point*,indirect_more>& s) {





    double vm,rss;
process_mem_usage(vm, rss);

cout<<"Memory: "<<vm<<" | "<<rss<<" kb"<<endl;


int last_level=common::max_level;

double start=clock();


//double u=0;
  timeval start_time,subst_time,stop_time;
  gettimeofday(&start_time,NULL);


threads_running=0;

map<unsigned short,set<point*> > needed_lower;

vector<bool>& ehandle_has_local=common::ehandle_has.find(common::global_pn)->second;
for (set<point*>::iterator itr=s.begin();itr!=s.end();++itr) {
        (*itr)->set_needed((*itr)->level()+6,(*itr)->s_number());
	add_needed_lower(needed_lower,*itr,0);
        ehandle_has_local[(*itr)->s_number()]=true;
}

for (map<unsigned short,set<point*> >::iterator itr=needed_lower.begin();itr!=needed_lower.end();++itr) {      
      open_database(common::points+(itr->first),common::msiz,(itr->first));
      string s="";
      vector<point*> m;
	  for (set<point*>::iterator itr2 = itr->second.begin(); itr2 != itr->second.end(); ++itr2) {
	    p_set(*itr2,s,m); 	    
	  }      
      close_database(common::points+(itr->first),(itr->first));
}



// forward reduction level by level

    while (last_level!=0) {
        int inlsectors=1;
        while (inlsectors!=-1) {
            bool inlsectorsbool=(inlsectors==0);
            inlsectors--;

	    
	    //  !!!!!!!!!!!!!!!!!!!
	    //  here we have to prepare the list of sectors in current level
	    
	    sector_set_this_level.clear();
	    
	    map<unsigned short,vector<vector<t_index> > >::iterator local_sectors=common::sectors.find(common::global_pn);
	    
	    for (unsigned short test_sector = 2; test_sector <= common::max_sector; ++ test_sector) {
		vector<t_index> ssector=local_sectors->second[test_sector];
		unsigned short current_level = 0;
		for (vector<t_index>::iterator itr = ssector.begin(); itr!=ssector.end(); ++itr) {
		  if (*itr==1) ++current_level;
		}
		if ((inlsectorsbool==in_lsectors(test_sector)) && (current_level == last_level)) {   // we need to check sector level here
		   sector_set_this_level.insert(test_sector);		  
		}	      
	    }
	    
	    
	    sector_set_this_level_itr = sector_set_this_level.rbegin();
	    

         //   cout<<"Preparing set for this level"<<endl;
            kyotocabinet::PolyDB* pdb = (kyotocabinet::PolyDB*)point::pdbhandle;

            class VisitorImpl : public kyotocabinet::DB::Visitor {
                const char* visit_full(const char* kbuf, size_t ksiz, const char* vbuf, size_t vsiz, size_t *sp) {
                    point** pppoint= ((point **) vbuf);
                    if ((level==(*pppoint)->level()) &&
                        (inlsectorsbool==in_lsectors((*pppoint)->s_number()) ) &&
                        ((*pppoint)->is_needed())
                    ) {
                        set_this_level.insert(*pppoint);
                    }
                    return NOP;
                }
                const char* visit_empty(const char* kbuf, size_t ksiz, size_t *sp) {
                    return NOP;
                }
                public:
                set<point*,indirect_more> set_this_level;
                unsigned short level;
                bool inlsectorsbool;
            } visitor;

            visitor.level=last_level;
            visitor.inlsectorsbool=inlsectorsbool;


            if (!pdb->iterate(&visitor, false)) {
                cerr << "iterate error: " << 0 << endl;
                throw 1;
            }
            set_this_level.clear();
            set_this_level.insert(visitor.set_this_level.begin(),visitor.set_this_level.end());
            visitor.set_this_level.clear();

            if (set_this_level.empty()) continue;

            set_this_level_itr=set_this_level.begin();
            cout<<"Prepared set for level "<<last_level<<"."<<inlsectors+1<<" ("<<set_this_level.size()<<")"<<endl;




            for (int i=0;i!=common::threads_number;++i) params2[i].thread_number=i;

            for (int i=0;i!=common::threads_number;++i) pthread_create( &(threads[i]), NULL, Laporta_wrapper, (void*) (&(params2[i])));

            for (int i=0;i!=common::threads_number;++i) pthread_join( threads[i], NULL);


        }//while (inlsectors!=2)


        cout<<"FINISHED LEVEL "<<last_level<<endl;
        process_mem_usage(vm, rss);
        cout<<"Total memory: "<<vm<<" | "<<rss<<" kb"<<endl;
        common::db_size1[0]=max(common::db_size1[0],realsize(point::pdbhandle));
        cout<<"Database "<<0<<" has size "<<GBsize(realsize(point::pdbhandle))<<endl;


        last_level--;

    }




     cout<<"Closing database 0"<<endl;

     for (int i=common::abs_min_sector;i!=common::max_sector;i++) {
               if (common::points_open[i]) close_database(common::points+i,i);
      }




      close_database(&point::pdbhandle,0);

      gettimeofday(&subst_time,NULL);
  

if ((common::only_masters) && (s.size()>0)) {
// we need to locate masters and add them to the final list
    cout<<"Identifying master-integrals"<<endl;
    set<point*,indirect_more> masters;
    set<point*> no;
    masters = expressed_by(s,no,false,NULL,NULL);
    for (set<point*,indirect_more>::iterator itr = masters.begin();itr!=masters.end();itr++) {
	if (s.find(*itr)==s.end()) {
	  s.insert(*itr);
	  //cout<<"We need to add "<<*itr<<endl; 
	}
    }    
}
      
      
      
      

// backward substitutions level by level


if ((not common::only_masters) && (s.size()>0)) {







    while (last_level<=common::max_level) {
        int inlsectors=0;
        while (inlsectors!=2) {
            bool inlsectorsbool=(inlsectors==0);


            static_needed_sectors.clear();


            for (int i=common::abs_min_sector;i!=common::max_sector+1;i++) {
                for (set<unsigned short>::iterator itr=needed_for[i].begin();itr!=needed_for[i].end();itr++) {
                    if ((*itr!=1) && (positive_index(common::sectors.find(common::global_pn)->second[*itr])==last_level) && (in_lsectors(*itr)==inlsectorsbool))
                        static_needed_sectors.insert(*itr);
                }
            }
            static_needed_sectors_itr=static_needed_sectors.begin();
            inlsectors++;

            if (static_needed_sectors.empty()) continue;


            if (!inlsectorsbool) cout<<"STARTING HIGHER SECTORS OF SAME LEVEL"<<endl;


            for (int i=0;i!=common::sthreads_number;++i) params2[i].thread_number=i;

            for (int i=0;i!=common::sthreads_number;++i) pthread_create( &(threads[i]), NULL, substitution_thread, (void*) (&(params2[i])));

            for (int i=0;i!=common::sthreads_number;++i) pthread_join( threads[i], NULL);

        }  //while (inlsectors!=2)


        cout<<"FINISHED LEVEL "<<last_level<<endl;




        if (last_level<common::max_level) {

            static_needed_sectors.clear();

            for (int i=common::abs_min_sector;i!=common::max_sector;i++) {
                for (set<unsigned short>::iterator itr=needed_for[i].begin();itr!=needed_for[i].end();itr++) {
                    if ((*itr!=1) && (positive_index(common::sectors.find(common::global_pn)->second[*itr])<=last_level))
                        static_needed_sectors.insert(*itr);
                    }
            }


            static_last_level=last_level;
            static_needed_sectors_itr=static_needed_sectors.begin();

	    // we can stay with threads not sthreads here since here we open exactly that number of databases
	    
            for (int i=0;i!=common::threads_number;++i) pthread_create( &(threads[i]), NULL, clear_on_substitutions_thread, NULL);

            for (int i=0;i!=common::threads_number;++i) pthread_join( threads[i], NULL);

            cout<<"Clearing done"<<endl;

        }


        last_level++;
    } //while (level<=common::max_level)

    cout<<"Totally substituted "<<total_substituted<<" points"<<endl;

}  // if making substitutions




gettimeofday(&stop_time,NULL);

process_mem_usage(vm, rss);

int dusage=0;



dusage++;


uint64_t total_size=0;
          for (int i=common::abs_min_sector;i!=common::abs_max_sector;i++) {
                   total_size+=common::db_size1[i];
            }



double thread_time_here=((double)round(common::thread_time/1000))/1000;
double c_time_here=((double)round(common::c_time/1000))/1000;



cout<<"STATISTICS"<<endl;

cout<<"Total time: "<<((stop_time.tv_sec-start_time.tv_sec)+(double)(stop_time.tv_usec-start_time.tv_usec)/1000000.0)<<endl;
cout<<"Substitution time: "<<((stop_time.tv_sec-subst_time.tv_sec)+(double)(stop_time.tv_usec-subst_time.tv_usec)/1000000.0)<<endl;
cout<<"Clock time: "<<(double)(clock()-start)/CLOCKS_PER_SEC<<endl;

cout<<"Fermat time: "<<c_time_here<<endl;
cout<<"Non-fermat time: "<< thread_time_here<<endl;
cout<<"Points   (max|total): "<<common::points_max<<" | "<<common::points_total<<endl;
cout<<"Virt     (max|total): "<<common::virt_max<<" | "<<common::virt_total<<endl;
cout<<"With eqs (max|total): "<<common::eqs_max<<" | "<<common::eqs_total<<endl;
cout<<"Total memory: "<<vm<<" | "<<rss<<" kb"<<endl;
if (!common::memory_db) {
cout<<"Database "<<0<<" had max size "<<GBsize(common::db_size1[0])<<endl;
cout<<"Maximum total size of other databases: "<<GBsize(total_size)<<endl;
}


equation::f_stop=true;

for (int i=0;i!=common::f_number;++i) sem_post(equation::f_submit_sem[0]);
for (int i=0;i!=common::f_number;++i) pthread_join( equation::f_threads[i], NULL);



}


// the whole list of integrals "recursevly" obtained by table forward pass from a given integral
set<point*,indirect_more> expressed_by(const set<point*,indirect_more>& in,const set<point*>& no,bool return_all, point** sector,bool* has_high) {

        if (has_high!=NULL) *has_high=false;
        set<point*,indirect_more> tested;
        set<point*,indirect_more> out;
    
	int last_s_number=-1;

        set<point*,indirect_more> to_test;
        for(set<point*,indirect_more>::const_iterator itr=in.begin();itr!=in.end();++itr) {
            to_test.insert(*itr);
        }
        for(set<point*,indirect_more>::iterator itr=to_test.begin();itr!=to_test.end();itr) {

            point* p=*itr;


            if ((sector!=NULL) && (*(p)<**sector)) {
                break;
            }

            if (!return_all) {
		   int s_number=p->s_number();
		   if (s_number!=last_s_number) {
		      if (last_s_number!=-1) close_database(common::points+last_s_number,last_s_number);
		      if (!(common::points_open[s_number])) open_database(common::points+s_number,common::msiz,s_number);
		      last_s_number=s_number;
		   }
	    }  
		
	    vector<point *> monoms=p_get_monoms(p);	
            
            if (!p_is_empty(p)) {

                if (return_all) tested.insert(p);		
                
                for (vector<point *>::iterator mitr=monoms.begin();mitr!=monoms.end();++mitr) {
                    if ((*mitr)!=p) {
                        if ((sector==NULL) || !(*((*mitr))<**sector)) {
                            to_test.insert(itr,(*mitr));
                        }
                    }
                }
            } else {
                if (no.find(p)==no.end()) {
                    if ((has_high!=NULL)) *has_high=true;
                    if (!return_all) out.insert(p);
                }
            }
            ++itr;
        }

        if (last_s_number!=-1) close_database(common::points+last_s_number,last_s_number);
        
        if (return_all) {return tested;} else return out;

}

// adds an equation to another one
void add_to(string& s1,vector<point*>& m1,const string& s2,const vector<point*> m2,const string& coeff,bool skip_last) {
    int pos1=0;
    int pos2=0;
    string result;
    vector<point*> r_monoms;

    vector<point*>::const_iterator eq2end=m2.end();
    if (skip_last) eq2end--;
    vector<point*>::const_iterator itr1;
    vector<point*>::const_iterator itr2;
    itr1=m1.begin();
    itr2=m2.begin();
    while (itr2!=eq2end) {
        if ((itr1!=m1.end()) && (**itr1<**itr2)) {
                int next1=s1.find("|",pos1);
                result+=s1.substr(pos1,next1-pos1+1);
                r_monoms.push_back(*itr1);
                pos1=next1+1;
            ++itr1;
        } else
        if ((itr1==m1.end()) || (**itr2<**itr1)) {
                int next2=s2.find("|",pos2);
                result+=coeff;
                result+="*(";
                result+=s2.substr(pos2,next2-pos2);
                result+=")|";
                pos2=next2+1;
                r_monoms.push_back(*itr2);
            ++itr2;
        } else {
                int next1=s1.find("|",pos1);
                result+=s1.substr(pos1,next1-pos1);
                pos1=next1+1;
                result+="+";
                result+=coeff;
                result+="*(";
                int next2=s2.find("|",pos2);
                result+=s2.substr(pos2,next2-pos2);
                result+=")|";
                pos2=next2+1;
                r_monoms.push_back(*itr2);
            ++itr1;
            ++itr2;

        }
    }

                result+=s1.substr(pos1);
                while(itr1!=m1.end()) {r_monoms.push_back(*itr1);++itr1;}
    s1=result;
    m1=r_monoms;


}


// this is a substitition of lower table values into a given table expression
point* apply_table(int thread_number,string& s,vector<point*>& m,bool* changed,point** pp,point** save,unsigned int* virts_number,set<point*,indirect_more>* ivpl,set<point*,indirect_more>::iterator* ivpl_counter) {


            *changed=false;
            int pos = 0;

            string s1;
            vector<point*> m1;


            KCSTR* keys=(KCSTR *)malloc(sizeof(KCSTR)*m.size());
            KCREC* recs=(KCREC *)malloc(sizeof(KCREC)*m.size());
            point **points=(point **)malloc(sizeof(point*)*m.size());

            size_t j=0;
            map<int64_t,string> coeffs;
            for (vector<point*>::const_iterator itr=m.begin();itr!=m.end();++itr) {
                int next=s.find("|",pos);



                point* p=*itr;


                if (((pp!=NULL) && *(p)<*(*pp)) || p_is_empty(p) || ((save!=NULL) && p==*save)) {
                    s1+=s.substr(pos,next-pos+1);
                    m1.push_back(p);
                }
                else {
                    *changed=true;
                    points[j]=p;
                    ++j;
                    coeffs.insert(pair<int64_t,string>(*((int64_t*) &p),s.substr(pos,next-pos)));
                }
                pos=next+1;
            }



            for (int64_t k=0;k!=j;++k) {
                string s2;
                vector<point*> m2;
                point* p=points[k];
                p_get(p,s2,m2);

                int pos2=s2.rfind("|",s2.length()-2);
                map<int64_t,string>::iterator coeffs_iterator=coeffs.find(*((int64_t*) &p));
                if (coeffs_iterator==coeffs.end()) {
                    cerr<<"Error in apply table"<<endl;
                }
                add_to(s1,m1,s2,m2,"-("+coeffs_iterator->second+")/("+s2.substr(pos2+1,s2.length()-pos2-2)+")",true);
            }

            free(keys);
            free(recs);
            free(points);


            if (!*changed) {return m1[m1.size()-1];}
            normalize(s1,m1,thread_number);


            if (!m1.empty() && (pp!=NULL) && !(*(*m1.rbegin())<*(*pp))) split(s1,m1,*pp,virts_number,ivpl,ivpl_counter);

	    if (m1.empty()) return NULL;


	    s=s1;
	    m=m1;
	    return m1[m1.size()-1];




}


/* this is a backward reduction stage, either for a single integral, or after the whole reduction
 * only substitutions are made but they have to be done from lowest integrals upwards
 */
void pass_back(int thread_number,const set<point*,indirect_more>& cur_set,point** pp,unsigned int* virts_number,set<point*,indirect_more>* ivpl,set<point*,indirect_more>::iterator* ivpl_counter) {


    for (set<point*,indirect_more>::reverse_iterator itr=cur_set.rbegin();itr!=cur_set.rend();++itr) {
        point* p=*itr;
        if ((pp!=NULL) && *(p)<*(*pp)) continue;
	
	string s;
        vector<point*> m;
        p_get(p,s,m);
            	
        if (!m.empty()) {
            bool changed=false;
            apply_table(thread_number,s,m,&changed,pp,&p,virts_number,ivpl,ivpl_counter);
            if (changed) p_set(p,s,m);


        }
    }

}


/* that's a very important function creating tail masking and virtual integrals
 * the table expression for an integral is split into two parts -
 * the terms corresponding to the same sector and lower terms, the tail;
 * a new virtual integral is introduces ans its table is set to be equal to the tail
 * the tail in the original expression is replaced by this new integral
 */
void split(string& s,vector<point*>& m,point* pp,unsigned int* virts_number,set<point*,indirect_more>* ivpl,set<point*,indirect_more>::iterator* ivpl_counter) {

    int pos=0;
    if (m.empty()) return;


    vector<point*>::iterator itr=m.begin();
    while(*((*itr))<*(pp)) {
        pos=s.find("|",pos)+1;
        ++itr;
    }
    if ((itr!=m.begin()) && (itr!=m.end())) {



        point* p=new point(common::sectors.find(common::global_pn)->second[pp->s_number()],(*virts_number)+1);

        int size;




        (*virts_number)++;


        vector<point*> ms;
        vector<point*> mb;
        vector<point*>::iterator itr2=m.begin();

        while(itr2!=itr) {ms.push_back(*itr2);++itr2;}
        ms.push_back(p);

        p_set(p,s.substr(0,pos)+"-1|",ms);


        mb.push_back(p);
        while(itr2!=m.end()) {
            mb.push_back(*itr2);
            ++itr2;
        }
        s="1|"+s.substr(pos);
        m=mb;


    }
}




// unix way to read out memory usage
void process_mem_usage(double& vm_usage, double& resident_set)
{
   using std::ios_base;
   using std::ifstream;
   using std::string;

   vm_usage     = 0.0;
   resident_set = 0.0;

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
   vm_usage     = vsize / 1024.0;
   resident_set = rss * page_size_kb;
}




/* database optimization (bucket increase)
 * if optimize_now passed as true, it will do it directly if needed
 * if false, only checks whether there is need for restart
 */
bool optimize_database(bool optimize_now,bool *needs_restart2) {

                int64_t records2;
                int64_t size2;
                double records2log;


                records2=kcdbcount(point::pdbhandle);
                size2=realsize(point::pdbhandle);
                records2log=log2(records2);


                if (optimize_now) {
                    *needs_restart2=(*needs_restart2) || (records2log+1-3>common::buckets[0]);
                } else {
                    *needs_restart2=(*needs_restart2) || (records2log+0.5-3>common::buckets[0]);
                }

                if (optimize_now) {
                    if (*needs_restart2) {
                        common::buckets[0]=max((int) ceil(records2log+1-3),common::buckets[0]);
                        reopen_database(&point::pdbhandle,common::msiz,0);
                        size2=realsize(point::pdbhandle);
                        cout<<"Size: "<<size2<<endl;
                    }
                    return false;
                } else return *needs_restart2;


}
