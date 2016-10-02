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


// mutex things, laporta worker threads and their options
pthread_mutex_t worker_mutex = PTHREAD_MUTEX_INITIALIZER;
sem_t* worker_sem; // when there is some job to do
sem_t* worker_done_sem; // job is done
pthread_t worker[MAX_THREADS];
bool worker_stop = false; // time to stop for all workers
list<int> worker_tasks; // protected by the worker_mutex



__uint64_t max_vsize=0;
__uint64_t max_rss=0;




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




// find all points corresponding to the current complexity level
set<point> level_points(point& s,const unsigned int pos,const unsigned int neg){

    if ((pos==0) && (neg==0)) {
        set<point> r;
        r.insert(s);
        return(r);
    }
    if (neg>0) {
        set<point> old=level_points(s,pos,neg-1);
        set<point> r;
        for (set<point>::const_iterator itr=old.begin();itr!=old.end();++itr) {
            point p=*itr;
            const vector<t_index> v=p.get_vector();
            for (unsigned int i=0;i<v.size();++i) {
                if(v[i]<=0) {
                    vector<t_index> new_v=v;
                    new_v[i]=new_v[i]-1;
                    point p2=point_reference(new_v);
                    r.insert(p2);
                }
            }
        }
        return r;
    }
    set<point> old=level_points(s,pos-1,neg);
    set<point> r;
    for (set<point>::const_iterator itr=old.begin();itr!=old.end();++itr) {
        point p=*itr;
        const vector<t_index> v=p.get_vector();
        for (unsigned int i=0;i<v.size();++i) {
            if(v[i]>0) {
                vector<t_index> new_v=v;
                new_v[i]=new_v[i]+1;
                point p2=point_reference(new_v);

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
void apply (const string& s,const vector<vector<t_index> >& m,const vector<t_index>& v,const vector<t_index>& ssector,string& ss,vector<point>& mm,bool no_symmetries,unsigned short thread_number){




    int pos=0;
    vector<pair<point,string> > mon;


    for(vector<vector<t_index> >::const_iterator read=m.begin();read!=m.end();++read) {
        const vector<t_index>& p=*read;
        vector<t_index> new_v;
        for(unsigned int i=0;i!=p.size();++i) new_v.push_back((v[i])+(p[i]));
        vector<t_index> s1=sector(new_v);
        int next=s.find("|",pos);
        string c=s.substr(pos,next-pos);

        pos=next+1;
        if ((s1!=ssector) && !over(ssector,s1)) continue;

        point new_p=point_reference(new_v);
        if (new_p==point()) continue;


        c=subs(c,v);

        if (c!="0") {
            mon.push_back(pair<point,string>(new_p,c));
        }

    }



    sort(mon.begin(),mon.end(),Sort6);





    for(vector<pair<point,string> >::iterator read=mon.begin();read!=mon.end();++read) {

        ss+=read->second;
        vector<pair<point,string> >::iterator read2=read;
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
        point p1=lhs->vmonoms[i1];
        point p2=rhs->vmonoms[i2];
        if ((p1)<(p2)) return true;
        if ((p2)<(p1)) return false;
        i2--;i1--;
    }
    if (i2>0) return true;
    return false;

}


// writes Lee symmetries with the given complexity level to the database

int write_symmetries(point& p,const unsigned int pos,const unsigned int neg,int sector_level,unsigned int* virts_number) {

    int result = 0;

    map<pair<unsigned short,unsigned short>,vector<pair<vector<t_index>,vector<pair<vector<pair<string,vector<t_index> > >,t_index> > > > >::iterator iitr = common::ibases.find(pair<unsigned short,unsigned short>(common::global_pn,p.s_number()));
    if (iitr!=common::ibases.end()) {
        // get the list of points
        map<unsigned short,vector<vector<t_index> > >::iterator local_sectors=common::sectors.find(common::global_pn);
        vector<t_index> Sector=local_sectors->second[p.s_number()];
        set<point> s=level_points(p,pos,neg);
        if (neg==1) {
            set<point> s2=level_points(p,pos,0);
            for(set<point>::iterator itr=s2.begin();itr!=s2.end();++itr) s.insert(*itr);
        }
        if (pos==1) {
            set<point> s2=level_points(p,0,neg);
            for(set<point>::iterator itr=s2.begin();itr!=s2.end();++itr) s.insert(*itr);
        }
        if ((neg==1) && (pos==1)) {
            set<point> s2=level_points(p,0,0);
            for(set<point>::iterator itr=s2.begin();itr!=s2.end();++itr) s.insert(*itr);
        }

        for(set<point>::iterator itr=s.begin();itr!=s.end();++itr){
            // go through points
            point p=*itr;
            if (!p_is_empty(p)) continue;
            // no need for symmetries here more

            for (vector<pair<vector<t_index>,vector<pair<vector<pair<string,vector<t_index> > >,t_index> > > >::iterator vitr=iitr->second.begin();vitr!=iitr->second.end();++vitr) {
                // go through symmetries



                vector<t_index> y=p.get_vector();
                vector<vector<pair<string,vector<t_index> > > > product;
                pair<vector<t_index>,vector<pair<vector<pair<string,vector<t_index> > >,t_index> > > ibasis=*vitr;
                vector<t_index> new_y;
                for (int j=0;j!=y.size();j++) {  // here we use the permutation
                    if (ibasis.first[j]==0) new_y.push_back(0); else new_y.push_back(y[ibasis.first[j]-1]);
                }
                vector<pair<string,vector<t_index> > > new_term;
                new_term.push_back(pair<string,vector<t_index> >("1",new_y));
                product.push_back(new_term);  // starting a product, next parts will be in a cycle
                for(vector<pair<vector<pair<string,vector<t_index> > >,t_index> >::iterator pitr=ibasis.second.begin();pitr!=ibasis.second.end();pitr++) {
                    int power=-y[pitr->second-1];
                    if (power<0) {cout<<"Wrong internal symmetry rule: ";print_vector(y);cout<<endl;throw 1;}
                    for (int j=0;j!=power;j++) {
                        product.push_back(pitr->first);
                    }
                }

                // let's calculate the product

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
                        calc_wrapper(ss,0); // thread_number was here, but currently we use one queue in Laporta
                        if (ss!="0") {
                            local_coeffs.insert(*i3);
                        }
                    }
                    //cout<<local_coeffs.size()<<endl;
                }
                // product calculated, now it is time to get the rule


                vector<pair<point,string> > mon;

                for (map<vector<t_index>,string>::iterator local_coeffs_itr=local_coeffs.begin();local_coeffs_itr!=local_coeffs.end();++local_coeffs_itr) {
                    string &ss=local_coeffs_itr->second;

                    if (ss!="0") {
                        point new_p=point_reference(local_coeffs_itr->first);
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

                        mon.push_back(pair<point,string>(new_p,ss));
                    }
                }



                mon.push_back(pair<point,string>(p,"-1"));
                // product ready, now sorting, joining, evaluating

                sort(mon.begin(),mon.end(),Sort6);

                string ss;
                vector<point> mr1;
                for(vector<pair<point,string> >::iterator read=mon.begin();read!=mon.end();++read) {
                    ss+=read->second;
                    vector<pair<point,string> >::iterator read2=read;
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

                normalize(ss,mr1,0);
                if ((mr1.empty()) || mr1[mr1.size()-1]!=p) {
                    continue;
                    // trivial or sending higher symmetries are simply ignored
                }


                split(ss,mr1,p.s_number(),virts_number);
                p_set(p,ss,mr1,2*sector_level);

                ++result;

            }    // go through symmetries end
        }  // go through points end


    }

    return result;

}



// generates IBPs with the given complexity level

void generate_ibps(point& p,const unsigned int pos,const unsigned int neg,vector<equation* >& r,unsigned short thread_number) {


    map<unsigned short,vector<vector<t_index> > >::iterator local_sectors=common::sectors.find(common::global_pn);
    vector<t_index> Sector=local_sectors->second[p.s_number()];
    set<point> s=level_points(p,pos,neg);
    if (neg==1) {
        set<point> s2=level_points(p,pos,0);
        for(set<point>::iterator itr=s2.begin();itr!=s2.end();++itr) s.insert(*itr);
    }
    if (pos==1) {
        set<point> s2=level_points(p,0,neg);
        for(set<point>::iterator itr=s2.begin();itr!=s2.end();++itr) s.insert(*itr);
    }
    if ((neg==1) && (pos==1)) {
        set<point> s2=level_points(p,0,0);
        for(set<point>::iterator itr=s2.begin();itr!=s2.end();++itr) s.insert(*itr);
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




    for(set<point>::iterator itr=s.begin();itr!=s.end();++itr){
        for(unsigned int i=0;i!=ibps.size();++i) {
            point p2=*itr;

            string sr1;
            vector<point> mr1;

            apply(ss[i],mm[i],p2.get_vector(),Sector,sr1,mr1,false,thread_number);

            if (!mr1.empty()) {
                equation* pr(new equation());
                eq_set(pr,sr1,mr1);


                r.push_back(pr);
            }

            if (!common::all_ibps)
            if (over(degree((*itr).get_vector()),IBPdegree[i])) break;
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
void mark_master_integrals(point& Corner,const unsigned int pos,const unsigned int neg,set<point>& masters) {

    if ((pos>0) && (neg>0)) {
        set<point> p_refs=level_points(Corner,pos-1,neg-1);

        for (set<point>::iterator pitr=p_refs.begin();pitr!=p_refs.end();++pitr) {
            if ((p_is_empty(*pitr)) && (masters.find(*pitr)==masters.end())) {
                cout<<"New master integral: "<<(*pitr)<<endl;
                masters.insert(*pitr);
                vector<point> m;
                string s;
                p_set(*pitr,s,m,255);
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
        needed_lower.insert(make_pair<unsigned short,set<point> >(new_sector,s));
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
    kcdbincrint(common::points[test_sector],"eqs_max",7,common::entries_max[test_sector],INT64_MAX);
    kcdbincrint(common::points[test_sector],"eqs_tot",7,common::entries_tot[test_sector],INT64_MAX);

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
    //set_needed_lower_sector is not currently used, but it could be another entry !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    if (common::cpath!="") {
        copy_database(test_sector,false);
    }

}




// one pass version
void Laporta_reverse(unsigned short thread_number,unsigned short ssector_number) {
    cout<<"STARTING THREAD "<<thread_number<<" for {"<<common::global_pn<<",";
    print_vector(common::sectors.find(common::global_pn)->second[ssector_number]);
    cout<<"} "<<ssector_number<<endl;


    //  thread number is now purely for printing information
    common::c_time = 0; // track fermat
    gettimeofday(&thread_start_time,NULL); // laporta in sector
    open_database(common::points+ssector_number,common::msiz,ssector_number);


    map<unsigned short,vector<vector<t_index> > >::iterator local_sectors=common::sectors.find(common::global_pn);
    vector<t_index> ssector=local_sectors->second[ssector_number];
    unsigned int virts_number=1;
    unsigned short sector_level = 0;
    for (vector<t_index>::iterator itr = ssector.begin(); itr!=ssector.end(); ++itr) {
        if (*itr==1) ++sector_level;
    }


    vector<t_index> c=corner(ssector);

    point Corner=point_reference(c);
    set<point> masters;

    set<vector<unsigned int>,level_smaller> levels;
    // that is the full set of levels that we need here

    size_t size;
    unsigned int* vbuf = (unsigned int *)kcdbget(common::points[ssector_number],"needed_levels",13,&size);

    if (vbuf == NULL) {
        cout<< "Cannot get levels list"<<endl;
        throw 1;
    }


    unsigned int* read = vbuf;
    //cout<<size<<endl;
    while (size!=0) {
        vector<unsigned int> level;
        level.push_back(*read);
        read++;
        level.push_back(*read);
        read++;
        levels.insert(level);
        size -= (2*sizeof(unsigned int));
        //cout<<size<<endl;
    }

    kcfree(vbuf);



    // now we try only the Laporta approach


    if (levels.size()==0) {
        cout<<"No levels"<<endl;
        set<point> empty1;
        set<unsigned short> empty2;
        finish_sector(empty1,empty2,ssector_number);
        return;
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




            cout<<"Thread "<<thread_number<<": ";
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
                generate_ibps(Corner,current_level[0],current_level[1],eqs,0); // thread_number was here, but currently we use one queue in Laporta
            }

            int print_counter = 0;

            for(vector<equation* >::iterator itr2=eqs.begin();itr2!=eqs.end();++itr2) {

                if (common::print_step!=0) {
                    ++print_counter;
                    if (print_counter%common::print_step == 0) {
                        cout<<"Thread "<<thread_number<<", sector "<<ssector_number<<": "<<print_counter<<"/"<<eqs.size()<<endl;
                    }
                }

                equation* current=*itr2;
                set<point,indirect_more> needed;
                for(int l=0;l!=current->length;++l) {
                    needed.insert(current->vmonoms[l]);
                };

                set<point,indirect_more> current_set=expressed_by(needed,masters,ssector_number,NULL,true); // fixed sector means going to the bottom

                pass_back(0,current_set,0,NULL,ssector_number);
                string s;
                vector<point> m;
                eq_get(current,s,m);
                bool changed=false;
                point after=apply_table(0,s,m,&changed,0,NULL,NULL,ssector_number);
                if ((after!=point()) && (after.s_number()>=ssector_number) && (!after.virt())) {
                    p_set(after,s,m,2*sector_level,ssector_number);  // we use only this database
                } else if (after!=point()) {
                    cout<<"External relation in sector "<<ssector_number<<" for point "<<after<<endl;
                }
                eq_free(current);





            } //equation cycle

            timeval stop_time;
            gettimeofday(&stop_time,NULL);
            timeval diff_time;
            timeval_subtract(&diff_time,&stop_time,&start_time);
            cout<<"Thread "<<thread_number<<": ";
            cout<<"Equations: "<<eqs.size()<<", ";
            cout<<"reduction time: "<<(double)diff_time.tv_sec+((double)diff_time.tv_usec/1000000.0)<<endl;
            eqs.clear();



            for (set<vector<unsigned int> >::const_iterator litr=current_levels.begin();litr!=current_levels.end();++litr)  {
                vector<unsigned int> current_level=*litr;

                if (common::keep_all) {
                    char buf[128];
                    sprintf(buf,"$USED_%d_%d",current_level[0],current_level[1]);

                    kcdbset(common::points[ssector_number],buf,strlen(buf),"True",4);
                }

                mark_master_integrals(Corner,current_level[0],current_level[1],masters);
            }

        }

        set<point> empty1;
        set<unsigned short> empty2;
        finish_sector(empty1,empty2,ssector_number);

        return;

    }


    /* main worker in a sector
    * tries different methods
    * such as searching for an sbasis or lbases
    * if nothing uses Laporta
    */

    void Laporta(unsigned short thread_number,unsigned short ssector_number) {

        cout<<"STARTING THREAD "<<thread_number<<" for {"<<common::global_pn<<",";
        print_vector(common::sectors.find(common::global_pn)->second[ssector_number]);
        cout<<"} "<<ssector_number<<endl;


        //  thread number is now purely for printing information
        common::c_time = 0; // track fermat
        gettimeofday(&thread_start_time,NULL); // laporta in sector
        open_database(common::points+ssector_number,common::msiz,ssector_number);
        set<point> set_needed_lower;
        set<unsigned short> set_needed_lower_sector;

        map<unsigned short,vector<vector<t_index> > >::iterator local_sectors=common::sectors.find(common::global_pn);
        vector<t_index> ssector=local_sectors->second[ssector_number];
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
                if (((unsigned char *)vbuf)[2]==255) masters.insert(test);
                //cout<<test<<"| "<<(int)(((unsigned char *)vbuf)[2])<<endl;
                return NOP;
            }
            // call back function for an empty record space
            const char* visit_empty(const char* kbuf, size_t ksiz, size_t *sp) {
                return NOP;
            }
        public:
            set<point> needed;
            set<point> masters;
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


        set<point> masters = visitor.masters;

        vector<t_index> c=corner(ssector);

        point Corner=point_reference(c);
        int n=ssector.size();

        unsigned int virts_number=1;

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
                } else
                if (masters.find(p)==masters.end()) {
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
                    } /*else {

                        cout<<"Thread "<<thread_number<<": ";
                        cout<<"New master integral: "<<((p))<<endl;
                        vector<point> m;
                        string s;
                        p_set(p,s,m,255);
                    }*/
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
                if ((!p_is_empty(p)) || (masters.find(p)!=masters.end())) continue;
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
                        vector<pair<point,string> > mon;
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
                            calc_wrapper(ss,0);   // we are not using thread number here
                            if (ss!="0") {
                                point new_p=point_reference(local_coeffs_itr->first);
                                if (new_p==point()) continue;
                                if (new_p.s_number()==1) {
                                    cout<<"Incorrect l-rule for "<<p<<endl;
                                    cout<<"Sending to "<<new_p<<endl;
                                    throw 1;
                                }
                                if (new_p.s_number()!=p.s_number()) {
                                    if (new_p.level()>=p.level()) {
                                        cout<<"Incorrect l-rule for "<<p<<endl;
                                        cout<<"Sending to "<<new_p<<endl;
                                        throw 1;
                                    }
                                }
                                mon.push_back(pair<point,string>(new_p,ss));
                            }
                        }

                        mon.push_back(pair<point,string>(p,"-1"));
                        sort(mon.begin(),mon.end(),Sort6);
                        string ss;
                        vector<point> mr1;

                        for(vector<pair<point,string> >::iterator read=mon.begin();read!=mon.end();++read) {
                            ss+=read->second;
                            ss+="|";
                            mr1.push_back(read->first);
                        }

                        if ((mr1.empty()) || mr1[mr1.size()-1]!=p) {
                            cout<<"LBasis ordering error: "<<p<<" -> "<<endl;
                            for(vector<point>::iterator it=mr1.begin();it!=mr1.end();++it)
                            cout<<*it<<", "<< endl;
                            throw 1;
                        }
                        made_table=true;
                        p_set(p,ss,mr1,2*sector_level);
                        for (int j=0;j!=mr1.size();++j) {
                            point new_p=mr1[j];
                            if (p.s_number()!=mr1[j].s_number()) {
                                set_needed_lower.insert(mr1[j]);
                                set_needed_lower_sector.insert(mr1[j].s_number());
                            }
                            if ((mr1[j]!=p) && (mr1[j].s_number()==ssector_number)) {
                                ivpl.insert(ivpl_counter,mr1[j]);
                            }
                        }
                        break;
                    }  // if satisfies





                } // rule cycle
                if (!made_table) {
                    cout<<"New master integral: "<<(p)<<endl;
                    masters.insert(p);
                    vector<point> m;
                    string s;
                    p_set(p,s,m,255);
                }


            }


            clear_sector(ssector_number,NULL);



            finish_sector(set_needed_lower,set_needed_lower_sector,ssector_number);
            return;
        }


        map<pair<unsigned short,unsigned short>,pair<vector<t_index>,vector<pair<vector<pair<string,vector<t_index> > >,t_index> > > >::iterator ditr=common::dbases.find(pair<unsigned short,unsigned short>(common::global_pn,ssector_number));
        if (ditr!=common::dbases.end()) {
            pair<vector<t_index>,vector<pair<vector<pair<string,vector<t_index> > >,t_index> > > dbasis=ditr->second;
            cout<<"L-symmetry found."<<endl;
            for (ivpl_counter=ivpl.begin();ivpl_counter!=ivpl.end();++ivpl_counter) {
                point p=*ivpl_counter;
                if ((!p_is_empty(p)) || (masters.find(p)!=masters.end())) continue;
                vector<t_index> y=p.get_vector();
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
                        calc_wrapper(ss,0); // thread_number was here, but currently we use one queue in Laporta
                        if (ss!="0") {
                            local_coeffs.insert(*i3);
                        }
                    }
                    //cout<<local_coeffs.size()<<endl;
                }



                vector<pair<point,string> > mon;

                for (map<vector<t_index>,string>::iterator local_coeffs_itr=local_coeffs.begin();local_coeffs_itr!=local_coeffs.end();++local_coeffs_itr) {
                    string &ss=local_coeffs_itr->second;

                    if (ss!="0") {
                        point new_p=point_reference(local_coeffs_itr->first);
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



                        mon.push_back(pair<point,string>(new_p,ss));
                    }
                }



                mon.push_back(pair<point,string>(p,"-1"));
                // product ready, now sorting, joining, evaluating

                sort(mon.begin(),mon.end(),Sort6);
                string ss;
                vector<point> mr1;
                for(vector<pair<point,string> >::iterator read=mon.begin();read!=mon.end();++read) {
                    ss+=read->second;
                    vector<pair<point,string> >::iterator read2=read;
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
                    cout<<"LSymmetry ordering error: "<<p<<" -> "<<endl;
                    for(vector<point>::iterator it=mr1.begin();it!=mr1.end();++it)
                    cout<<*it<<", "<< endl;
                    throw 1;
                }

                p_set(p,ss,mr1,2*sector_level+1);

                for (int j=0;j!=mr1.size();++j) {
                    point new_p=mr1[j];
                    if (p.s_number()!=mr1[j].s_number()) {
                        set_needed_lower.insert(mr1[j]);
                        set_needed_lower_sector.insert(mr1[j].s_number());
                    }
                    if ((mr1[j]!=p) && (mr1[j].s_number()==ssector_number)) {
                        ivpl.insert(ivpl_counter,mr1[j]);
                    }
                }

            }

            clear_sector(ssector_number,NULL);


            finish_sector(set_needed_lower,set_needed_lower_sector,ssector_number);
            return;
        }
        //cout<<"Going on"<<endl;



        // now checking if there is a basis!!!
        map<pair<unsigned short,vector<t_index> >,vector<pair<pair<pair<string,vector<vector<t_index> > > ,vector<vector<t_index> > >,pair<vector<t_index>,vector<vector<t_index> > > > > >::iterator bitr=common::sbases.find(pair<unsigned short,vector<t_index> >(common::global_pn,sector(c)));
        if ((bitr!=common::sbases.end()) && (!((bitr->second).empty()))) {
            //    if (false) {
            cout<<"Thread "<<thread_number<<": ";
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
                point p=*ivpl_counter;
                if ((!p_is_empty(p)) || (masters.find(p)!=masters.end())) continue;
                bool made_table=false;
                vector<t_index> y=p.get_vector();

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
                        vector<point> mr1;
                        apply(s,m,diff,ssector,sr1,mr1,false,0); // thread_number was here, but currently we use one queue in Laporta

                        if ((mr1.empty()) || (mr1[mr1.size()-1]!=p)) {
                            continue;
                        }
                        made_table=true;
                        //equation::equations[p]=new equation();
                        p_set(p,sr1,mr1,2*sector_level);
                        for (int j=0;j!=mr1.size();++j) {
                            if (p.s_number()!=mr1[j].s_number()) {
                                set_needed_lower.insert(mr1[j]);
                                set_needed_lower_sector.insert(mr1[j].s_number());
                            }
                            if ((mr1[j]!=p) && (mr1[j].s_number()==ssector_number)) {
                                //ivpl.push_back(mr1[j]);
                                ivpl.insert(ivpl_counter,mr1[j]);
                            }
                        }
                        break;
                    }
                }
                if (!made_table) {
                    cout<<"New master integral: "<<(p)<<endl;
                    masters.insert(p);
                    vector<point> m;
                    string s;
                    p_set(p,s,m,255);
                }
            }



            clear_sector(ssector_number,NULL);


            finish_sector(set_needed_lower,set_needed_lower_sector,ssector_number);
            return;
        }
        // ok, back to Laporta

        ofstream external;

        if (common::save_external) {
            external.open(((common::cpath=="" ? common::path : common::cpath) + "external" + int2string(ssector_number) + ".m").c_str());
        }


        external << "{\n";




        set<vector<unsigned int>,level_smaller> levels;
        for (set<vector<unsigned int> >::iterator itr=input_levels.begin();itr!=input_levels.end();++itr) {


            vector<vector<unsigned int> > here_levels=under_levels((*itr)[0],(*itr)[1]);
            for (vector<vector<unsigned int> >::iterator litr=here_levels.begin();litr!=here_levels.end();++litr) {
                vector<unsigned int> current_level=*litr;

                char buf[128];
                sprintf(buf,"$USED_%d_%d",current_level[0],current_level[1]);
                size_t size;

                levels.insert(current_level);  // for now we will be using all levels !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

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
            external << "{}}\n";
            external.close();
            finish_sector(set_needed_lower,set_needed_lower_sector,ssector_number);
            return;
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




                cout<<"Thread "<<thread_number<<": ";
                for (set<vector<unsigned int> >::const_iterator litr=current_levels.begin();litr!=current_levels.end();++litr) {
                    vector<unsigned int> current_level=*litr;
                    cout<<"("<<current_level[0]<<","<<current_level[1]<<") ";
                }
                cout<<endl;


                //time_t start_time=time(NULL);
                timeval start_time;
                gettimeofday(&start_time,NULL);

                int symmetries = 0;
                for (set<vector<unsigned int> >::const_iterator litr=current_levels.begin();litr!=current_levels.end();++litr)  {
                    vector<unsigned int> current_level=*litr;
                    if ((current_level[0]==1) && (current_level[1]==1)) {
                        symmetries+=write_symmetries(Corner,current_level[0],current_level[1],sector_level,&virts_number);
                    }
                    //symmetries+=write_symmetries(Corner,current_level[0],current_level[1],sector_level,&virts_number);
                    //symmetries+=write_symmetries(Corner,current_level[0]+1,current_level[1],sector_level,&virts_number);
                    //symmetries+=write_symmetries(Corner,current_level[0],current_level[1]+1,sector_level,&virts_number);
                    //symmetries+=write_symmetries(Corner,current_level[0]+1,current_level[1]+1,sector_level,&virts_number);
                }

                if (symmetries!=0) {
                    cout<<"Thread "<<thread_number<<", sector "<<ssector_number<<": wrote "<<symmetries<<" symmetries."<<endl;
                }

                vector<equation* > eqs;

                for (set<vector<unsigned int> >::const_iterator litr=current_levels.begin();litr!=current_levels.end();++litr)  {
                    vector<unsigned int> current_level=*litr;
                    generate_ibps(Corner,current_level[0],current_level[1],eqs,0); // thread_number was here, but currently we use one queue in Laporta
                }

                int print_counter = 0;

                for(vector<equation* >::iterator itr2=eqs.begin();itr2!=eqs.end();++itr2) {

                    if (common::print_step!=0) {
                        ++print_counter;
                        if (print_counter%common::print_step == 0) {
                            cout<<"Thread "<<thread_number<<", sector "<<ssector_number<<": "<<print_counter<<"/"<<eqs.size()<<endl;
                        }
                    }

                    equation* current=*itr2;
                    set<point,indirect_more> needed;
                    for(int l=0;l!=current->length;++l) {
                        needed.insert(current->vmonoms[l]);
                    };
                    bool has_high;
                    set<point,indirect_more> current_set=expressed_by(needed,masters,ssector_number,&has_high);
                    if (!(has_high)) {eq_free(current);continue;}
                    pass_back(0,current_set,ssector_number,&virts_number); // thread_number was here, but currently we use one queue in Laporta
                    string s;
                    vector<point> m;
                    eq_get(current,s,m);
                    bool changed=false;
                    point after=apply_table(0,s,m,&changed,ssector_number,NULL,&virts_number); // thread_number was here, but currently we use one queue in Laporta
                    if ((after!=point()) && (after.s_number()>=ssector_number) && (!after.virt())) {
                        /*
                        cout<<m.size()<<": ";
                        for (vector<point>::iterator mitr=m.begin();mitr!=m.end();++mitr) {
                            vector<t_index> v = mitr->get_vector();
                            int pos = 0; int neg = 0;
                            for (vector<t_index>::iterator vitr=v.begin();vitr!=v.end();++vitr) {
                                if (*vitr>0) pos+=(*vitr-1); else neg-=*vitr;
                            }
                            cout<<"("<<pos<<","<<neg<<")"<<"| ";
                        };
                        cout<<endl;
                        */
                        p_set(after,s,m,2*sector_level);

                    } else if ((common::save_external) && (after!=point())) {
                        cout<<"External relation in sector "<<ssector_number<<endl;
                        int pos = 0;
                        point::print_g = true;
                        external<<"{";
                        for (vector<point>::iterator vitr=m.begin();vitr!=m.end();++vitr) {
                            int next=s.find("|",pos);
                            external<<"{" << s.substr(pos,next-pos) << "," << *vitr <<"}, ";
                            pos=next+1;

                        }
                        external<<"0},"<<endl;
                        point::print_g = false;
                    }
                    eq_free(current);





                } //equation cycle

                timeval stop_time;
                gettimeofday(&stop_time,NULL);
                timeval diff_time;
                timeval_subtract(&diff_time,&stop_time,&start_time);
                cout<<"Thread "<<thread_number<<": ";
                cout<<"Equations: "<<eqs.size()<<", ";
                cout<<"reduction time: "<<(double)diff_time.tv_sec+((double)diff_time.tv_usec/1000000.0)<<endl;
                eqs.clear();



                for (set<vector<unsigned int> >::const_iterator litr=current_levels.begin();litr!=current_levels.end();++litr)  {
                    vector<unsigned int> current_level=*litr;

                    if (common::keep_all) {
                        char buf[128];
                        sprintf(buf,"$USED_%d_%d",current_level[0],current_level[1]);

                        kcdbset(common::points[ssector_number],buf,strlen(buf),"True",4);
                    }

                    mark_master_integrals(Corner,current_level[0],current_level[1],masters);
                }

                ivpl.clear();
                for (set<point>::iterator read=needed->begin();read!=needed->end();++read) ivpl.insert(*read);
                bool done=true;
                for (ivpl_counter=ivpl.begin();ivpl_counter!=ivpl.end();++ivpl_counter) {
                    point p =*ivpl_counter;
                    vector<point> monoms=p_get_monoms(p);
                    if (!monoms.empty()) {
                        for (vector<point>::iterator mitr=monoms.begin();mitr!=monoms.end();++mitr) if((*mitr).s_number()==ssector_number) ivpl.insert(ivpl_counter,(*mitr));
                    } else
                    if (masters.find(p)==masters.end()) {
                        done=false;
                        break;
                    }
                }

                if (done) {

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

                            cout<<"Thread "<<thread_number<<": ";
                            cout<<"New master integral: "<<((p))<<endl;
                            vector<point> m;
                            string s;
                            p_set(p,s,m,255);
                        }
                    }


                    clear_sector(ssector_number,&ivpl);

                    external << "{}}\n";
                    external.close();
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
                } else
                if (masters.find(p)==masters.end()) {
                    needed->insert(p);


                }
            }


            goto start;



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
            cout<<"Database "<<sn<<" has "<<records2<<" entries (log = "<<records2log<<")"<<endl;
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
                            common::entries[sn]--;
                            common::entries_eqs[sn]--;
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
                        // !!!!!!!!!!!!! it's not really right, but we do not use it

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
            print_vector(common::sectors.find(common::global_pn)->second[ssector_number]);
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
                visitor.level = (1-in_lsectors(ssector_number)) + 2*positive_index(common::sectors.find(common::global_pn)->second[ssector_number]);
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
            if (common::keep_all) needed=expressed_by(needed,no,ssector_number,NULL);  // if all entries are kept we have to pick the remaining



            pass_back(0,needed,0,NULL,ssector_number);

            close_database(common::points+ssector_number,ssector_number);

            if (common::cpath!="") {
                copy_database(ssector_number,false);
            }

            gettimeofday(&stop_timeP,NULL);


            cout<<"THREAD "<<thread_number<<" ("<<needed.size()<<" integrals): done ("<<((stop_timeP.tv_sec-start_timeP.tv_sec)+(double)(stop_timeP.tv_usec-start_timeP.tv_usec)/1000000.0)<<" seconds)."<<endl;


        }





        // runs the flame child
        void run_child(int* pipe_from_child,int* pipe_to_child,int test_sector,int thread_ready) {
            close(pipe_from_child[0]);
            close(pipe_to_child[1]);


            char *nargv[8];
            char par0[200];
            strcpy(par0,(common::FIRE_folder + "FLAME5").c_str());
            char par1[] = "-c\0";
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
                if (worker_stop) { // time to stop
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
                remote_tasks.insert(make_pair<int,set<int> >(newsockfd[current_node],temp_set));
                remote_signals.insert(make_pair<int,pthread_cond_t*>(newsockfd[current_node],socket_signals+current_node));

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
                        if ((global_levels.find(i)!=global_levels.end()) && (positive_index(common::sectors.find(common::global_pn)->second[i])==last_level) && (in_lsectors(i)==inlsectorsbool)) {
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

                        vector<t_index> svector = common::sectors.find(common::global_pn)->second[test_sector];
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

                                    needed_lower.insert(make_pair<unsigned short,pair<set<vector<unsigned int> >,unsigned short> >
                                        (new_sector,make_pair<set<vector<unsigned int> >,unsigned short>(levels_lower,i))
                                    );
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

                            } visitor;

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

                        }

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
                    }// for (sector_set_this_level_itr=sector_set_this_level.begin();sector_set_this_level_itr!=sector_set_this_level.end();++sector_set_this_level) {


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




            }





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




                        map<unsigned short,vector<vector<t_index> > >::iterator local_sectors=common::sectors.find(common::global_pn);




                        for (unsigned short test_sector = 2; test_sector <= common::max_sector; ++ test_sector) {
                            vector<t_index> ssector=local_sectors->second[test_sector];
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
                            string s="";
                            vector<point> m;
                            for (set<point>::iterator itr2 = itr->second.begin(); itr2 != itr->second.end(); ++itr2) {
                                p_set(*itr2,s,m,2*last_level+inlsectors+1);
                            }
                            close_database(common::points+(itr->first),(itr->first));

                            if (common::cpath!="") copy_database(itr->first,false);
                        }


                    }//while (inlsectors!=-1)


                    cout<<"FINISHED LEVEL "<<last_level<<endl;



                    last_level--;

                }



                gettimeofday(&subst_time,NULL);








                // backward substitutions level by level


                if (not common::only_masters) {







                    while (last_level<=common::max_level) {
                        int inlsectors=0;
                        while (inlsectors!=2) {
                            bool inlsectorsbool=(inlsectors==0);

                            // list of sectors of this level
                            set<unsigned short> sector_set_this_level;
                            set<unsigned short>::iterator sector_set_this_level_itr;




                            for (int i=common::abs_min_sector;i!=common::max_sector+1;i++) {
                                if (database_exists(i) && (positive_index(common::sectors.find(common::global_pn)->second[i])==last_level) && (in_lsectors(i)==inlsectorsbool)) {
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
                                if (common::cpath!="") copy_database(test_sector,false);
                            }// for (sector_set_this_level_itr=sector_set_this_level.begin();sector_set_this_level_itr!=sector_set_this_level.end();++sector_set_this_level) {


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


                // the whole list of integrals "recursevly" obtained by table forward pass from a given integral
                set<point,indirect_more> expressed_by(const set<point,indirect_more>& in,const set<point>& no, unsigned short sector,bool* has_high,bool fixed_sector) {



                    if (has_high!=NULL) *has_high=false;
                    set<point,indirect_more> tested;

                    set<point,indirect_more> to_test;
                    for(set<point,indirect_more>::const_iterator itr=in.begin();itr!=in.end();++itr) {
                        to_test.insert(*itr);
                    }
                    for(set<point,indirect_more>::iterator itr=to_test.begin();itr!=to_test.end();itr) {

                        point p=*itr;

                        if ((!fixed_sector) && ((p.s_number()!=sector) || (p.virt() && (has_high!=NULL)))) break;


                        vector<point> monoms=p_get_monoms(p,sector); //in case of non-fixed-sector it does not change anything

                        if (!monoms.empty()) {

                            tested.insert(p);

                            for (vector<point>::iterator mitr=monoms.begin();mitr!=monoms.end();++mitr) {
                                if ((*mitr)!=p) {
                                    if ((!fixed_sector) || ((p.s_number()==sector) && ((!p.virt()) || (has_high==NULL)))) {
                                        to_test.insert(itr,(*mitr));
                                    }
                                }
                            }
                        } else {
                            if (no.find(p)==no.end()) {
                                if (has_high!=NULL) *has_high=true;
                            }
                        }
                        ++itr;
                    }

                    return tested;

                }

                // adds an equation to another one
                void add_to(string& s1,vector<point>& m1,const string& s2,const vector<point> m2,const string& coeff,bool skip_last) {
                    int pos1=0;
                    int pos2=0;
                    string result;
                    vector<point> r_monoms;

                    vector<point>::const_iterator eq2end=m2.end();
                    if (skip_last) eq2end--;
                    vector<point>::const_iterator itr1;
                    vector<point>::const_iterator itr2;
                    itr1=m1.begin();
                    itr2=m2.begin();
                    while (itr2!=eq2end) {
                        if ((itr1!=m1.end()) && (*itr1<*itr2)) {
                            int next1=s1.find("|",pos1);
                            result+=s1.substr(pos1,next1-pos1+1);
                            r_monoms.push_back(*itr1);
                            pos1=next1+1;
                            ++itr1;
                        } else
                        if ((itr1==m1.end()) || (*itr2<*itr1)) {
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


                // this is a substitution of lower table values into a given table expression
                point apply_table(int thread_number,string& s,vector<point>& m,bool* changed,unsigned short sector_number,point* save,unsigned int* virts_number,unsigned short fixed_database_sector) {


                    *changed=false;
                    int pos = 0;

                    string s1;
                    vector<point> m1;

                    point *points=(point *)malloc(sizeof(point)*m.size());

                    size_t j=0;
                    map<point,string> coeffs;
                    for (vector<point>::const_iterator itr=m.begin();itr!=m.end();++itr) {
                        int next=s.find("|",pos);



                        point p=*itr;


                        if (((sector_number!=0) && ((p.s_number()<sector_number) || p.virt())) || (p.s_number()==1) || p_is_empty(p,fixed_database_sector) || ((save!=NULL) && p==*save)) {
                            s1+=s.substr(pos,next-pos+1);
                            m1.push_back(p);
                        }
                        else {
                            *changed=true;
                            points[j]=p;
                            ++j;
                            coeffs.insert(pair<point,string>(p,s.substr(pos,next-pos)));
                        }
                        pos=next+1;
                    }



                    for (int64_t k=0;k!=j;++k) {
                        string s2;
                        vector<point> m2;
                        point p=points[k];
                        p_get(p,s2,m2,fixed_database_sector);

                        int pos2=s2.rfind("|",s2.length()-2);
                        map<point,string>::iterator coeffs_iterator=coeffs.find(p);
                        if (coeffs_iterator==coeffs.end()) {
                            cerr<<"Error in apply table"<<endl;
                        }
                        add_to(s1,m1,s2,m2,"-("+coeffs_iterator->second+")/("+s2.substr(pos2+1,s2.length()-pos2-2)+")",true);
                    }

                    free(points);

                    if (!*changed) {return m1[m1.size()-1];}
                    normalize(s1,m1,thread_number);


                    if ((!common::save_external) && !m1.empty() && (sector_number!=0) && ((*m1.rbegin()).s_number()==sector_number) && (!(*m1.rbegin()).virt())) split(s1,m1,sector_number,virts_number);

                    if (m1.empty()) return point();


                    s=s1;
                    m=m1;
                    return m1[m1.size()-1];




                }


                /* this is a backward reduction stage, either for a single integral, or after the whole reduction
                * only substitutions are made but they have to be done from lowest integrals upwards
                */
                void pass_back(int thread_number,const set<point,indirect_more>& cur_set,unsigned short sector_number,unsigned int* virts_number,unsigned short fixed_database_sector) {


                    for (set<point,indirect_more>::reverse_iterator itr=cur_set.rbegin();itr!=cur_set.rend();++itr) {
                        point p=*itr;
                        if ((sector_number!=0) && ((p.s_number()<sector_number) || p.virt())) continue;

                        string s;
                        vector<point> m;
                        p_get(p,s,m,fixed_database_sector);

                        if (!m.empty()) {
                            bool changed=false;
                            apply_table(thread_number,s,m,&changed,sector_number,&p,virts_number,fixed_database_sector);
                            if (changed) p_set(p,s,m,0,fixed_database_sector); // 0 means keep old value since we take max


                        }
                    }

                }


                /* that's a very important function creating tail masking and virtual integrals
                * the table expression for an integral is split into two parts -
                * the terms corresponding to the same sector and lower terms, the tail;
                * a new virtual integral is introduces ans its table is set to be equal to the tail
                * the tail in the original expression is replaced by this new integral
                */
                void split(string& s,vector<point>& m,unsigned short sector_number,unsigned int* virts_number) {

                    int pos=0;
                    if (m.empty()) return;


                    vector<point>::iterator itr=m.begin();
                    while (((*itr).s_number()<sector_number) || (((*itr).virt()))) {
                        pos=s.find("|",pos)+1;
                        ++itr;
                    }
                    if ((itr!=m.begin()) && (itr!=m.end())) {



                        point p(common::sectors.find(common::global_pn)->second[sector_number],(*virts_number)+1);

                        int size;




                        (*virts_number)++;


                        vector<point> ms;
                        vector<point> mb;
                        vector<point>::iterator itr2=m.begin();

                        while(itr2!=itr) {ms.push_back(*itr2);++itr2;}
                        ms.push_back(p);

                        p_set(p,s.substr(0,pos)+"-1|",ms,2*positive_index(common::sectors.find(common::global_pn)->second[sector_number]));  // split won't happen in symmetries sector


                        mb.push_back(p);
                        while(itr2!=m.end()) {
                            mb.push_back(*itr2);
                            ++itr2;
                        }
                        s="1|"+s.substr(pos);
                        m=mb;


                    }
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
