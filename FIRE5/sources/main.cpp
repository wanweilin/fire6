#include "functions.h"


map<point*,pair<vector<point*>,string> > temp;
map<vector<t_index>,point*> temp_back;

void p_set_temp(point* p,string &s,vector<point*> &v) {
    //map<point*,pair<vector<point*>,string> >::iterator itr=temp.lower_bound(p);
    //if (itr!=p)
    temp.insert(pair<point*,pair<vector<point*>,string> >(p,pair<vector<point*>,string> (v,s)));
}


void p_get_temp(point* p,string &s,vector<point*> &v) {
    map<point*,pair<vector<point*>,string> >::iterator itr=temp.find(p);
    if (itr==temp.end()) {
        v.clear();
        //v.push_back(p);
        s="";
    } else {
        v=itr->second.first;
        s=itr->second.second;
    }
}

string common::FIRE_folder;

int main(int argc, char *argv[])


{
cout<<"FIRE 5.1.dev"<<endl;

  if ((argc==2) && !strcmp(argv[1],"-test")) {
      printf("Ok\n");
      return 0;
  }

//char* current = get_current_dir_name();
char current[PATH_MAX];
if (!getcwd(current,PATH_MAX)) {
    cout<<"Can't get current dir name"<<endl;
    return 1;
}
string scurrent = (string)current;
//free(current);
string srun=(string)argv[0];
srun = srun.substr(0,srun.length()-5);

if (srun[0]=='/') {  // running with full path
    common::FIRE_folder=srun;
}  else  { //relative path, using current dir
    common::FIRE_folder=scurrent+"/"+srun;
}

//cout<<common::FIRE_folder<<endl;
//cout<<srun<<endl<<scurrent<<endl;;

//common::FIRE_folder

//common::c_time.store(0);
//common::thread_time.store(0);

/*
point ** v;
if (v==NULL) cout<<1<<endl;
point ** u = (point* *)malloc(0);
if (u==NULL) cout<<2<<endl;
throw 1;
*/
/*
cout<<sizeof(short)<<endl;
cout<<sizeof(int)<<endl;
cout<<sizeof(long int)<<endl;
cout<<sizeof(long long int)<<endl;
cout<<sizeof(unsigned int)<<endl;
cout<<sizeof(unsigned long int)<<endl;
cout<<sizeof(unsigned long long int)<<endl;
throw 1;
*/
/*
{
        set<point*,indirect_more> points;
    cerr<<points.max_size()<<endl;
    throw 1;
}*/



//for (int i=0;i!=MAX_IND+1;++i) needed_up_to[i]=i+1;
for (int i=0;i!=MAX_IND+1;++i) common::points_open[i]=false;

if (sizeof(point)!=24) {
    cout<<"Strange size of point: "<<sizeof(point)<<endl;
    throw 1;
}

   int err;
    string in=(string)argv[0];
    if ((argc>1) && (((string)argv[1])=="-c")) {
        in=(string)argv[2];
    }


    set<point*,indirect_more> points;
    string output;
    if (parse_config((in+".config").c_str(),points,output)!=0) return -1;
//parsing input



{
common::db_size1[0]=0;

/*
for (set<point*,indirect_more>::iterator itr=points.begin();itr!=points.end();++itr) {
    cout<<**itr<<endl;
    cout<<(*itr)->s_number()<<endl;
}*/

common::autoopen=false;
if (!points.empty()) Evaluate(points);
//common::autoopen=true;



set<point*> more_points;

char kbuf[MAX_IND+2];

set<point*,indirect_more> masters;

int last_s_number=-1;


//reading expressions from all databases, filling temporary tables, creating list of masters;
vector<point*> empty_vector;
string empty_string="";
for (set<point*,indirect_more>::iterator itr=points.begin();itr!=points.end();++itr) {
   // cout<<**itr<<endl;
    //cout<<(*itr)->s_number()<<endl;
    if ((*itr)->is_empty()) {
        masters.insert(*itr);
    } else {
        int s_number=(*itr)->s_number();
        if (s_number!=last_s_number) {
            if (last_s_number!=-1)
                close_database(common::points+last_s_number,last_s_number);
            if (!(common::points_open[s_number])) {
                open_database(common::points+s_number,common::msiz,s_number);
            }
            last_s_number=s_number;
        }
      //  cout<<"opened"<<endl;
        string s;
        vector<point*> m;
        p_get(*itr,s,m);
        p_set_temp(*itr,s,m);
        for (vector<point*>::iterator itr2=m.begin();itr2!=m.end();++itr2) {
            if ((*itr2)->is_empty()) {
                masters.insert(*itr2);
                p_set_temp(*itr2,empty_string,empty_vector);
            }
        }
    }
    //cout<<"next cycle"<<endl;
}




cout<<"Master integrals: "<<masters.size()<<endl;

points.clear();



//inserting masters into the list to be saved
for(set<point*,indirect_more>::iterator itr=masters.begin();itr!=masters.end();++itr) {
        set<point*>::iterator itr2=points.lower_bound(*itr);
        if (*itr2!=*itr) points.insert(itr2,*itr);
}


//replacing vectors in points with their original vectors in orbits
if (!common::only_masters) {
    for (map<vector<t_index>,point*>::iterator itr=equation::initial.begin();itr!=equation::initial.end();++itr) {
        point*p=itr->second;
        if (p!=NULL) {  // the original vector was not mapped into zero
            if (itr->first!=p->get_vector()) { // the vectors differ. we do not have such a point
                point* new_p=new point(itr->first);
                string s;
                vector<point*> v;
                p_get_temp(p,s,v);
                if (v.size()!=0) {   // there is some table entry for our point, we are making a copy
                    v.pop_back();
                    v.push_back(new_p);
                } else {    // there is no entry for our point, it is a master, sending the new one to the old one
                    s="-1|1|";
                    v.push_back(p);
                    v.push_back(new_p);
                }
                p_set_temp(new_p,s,v);
                points.insert(new_p);
            } else { //such a point already exists
                points.insert(p);
            }
        } else {  // it is a zero point, mapping it to zero
            //vector<t_index> ss=sector(itr->first);
            //map<pair<unsigned short,vector<t_index> >,unsigned short>::iterator iter=common::sector_numbers.find(pair<unsigned short,vector<t_index> >(common::global_pn,ss));
            //if (iter->second==0) iter->second=1;
            //common::sector_numbers.insert(pair<pair<unsigned short,vector<t_index> >,unsigned short>(pair<unsigned short,vector<t_index> >(common::global_pn,ss),1));
            vector<t_index> vv=itr->first;
            vv.push_back(1);
            point* new_p=new point(vv);
            string s="1|";
            vector<point*> v;
            v.push_back(new_p);
            p_set_temp(new_p,s,v);
            points.insert(new_p);
        }
    }
}





cout<<"Saving tables"<<endl;

fstream out;
out.open(output.c_str(),fstream::out);


out<<"{"<<endl<<"    {"<<endl;

for(set<point*>::iterator itr=points.begin();itr!=points.end();++itr) {

/*
    cout<<*((__uint64_t*)&*itr)<<endl;
    cout<<**itr<<endl;
    cout<<(*itr)->length<<endl;
    string s;
    vector<point*> m;
    p_get(*itr,s,m);
    if (m.size()>0) {
        cout<<*((__uint64_t*)&*(m.begin()))<<endl;
        cout<<*((__uint64_t*)&*(m.rbegin()))<<endl;
    }
*/

        out<<"        {"<<*((__uint64_t*)&*itr)<<","<<endl;
        out<<"            {"<<endl;
        //if ((*itr)->is_empty()) {
        //    out<<"{"<<*((__uint64_t*)&*itr)<<",\"1\"}}}";
        //} else {

            string s;
            vector<point*> m;
            p_get_temp(*itr,s,m);
            if (m.size()==0) {
                out<<"{"<<*((__uint64_t*)&*itr)<<",\"1\"}}}";
            }
            else
            {
                //cout<<"!!!!!!!"<<endl;
                int pos=0;
                int pos2=s.rfind("|",s.length()-2);
                string highest=s.substr(pos2+1,s.length()-pos2-2);

                for(int i=0;i!=m.size()-1;++i) {
                    int next=s.find("|",pos);
                    string coeff=s.substr(pos,next-pos);
//                cout<<m.size()<<endl;
                    out<<"                {"<<*((__uint64_t*)&m[i])<<","<<"\"-";//&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&7

                    out<<"("<<coeff<<")/("<<highest<<")\""<<"}";
                    if (i!=m.size()-2) out<<",";
                    out<<endl;
                    pos=next+1;
                }
                out<<"            }"<<endl;
                out<<"        }";
            }

        //}
            itr++;
            if (itr!=points.end()) out<<","<<endl;
            itr--;

            //vector<point*> vv;
            //vv.push_back(*itr);
            //equation eq("1|",vv);
            //apply_table(eq);
            //cout<<eq;

}
out<<endl<<"    },"<<endl;
out<<"    {"<<endl;


for(set<point*>::iterator itr=points.begin();itr!=points.end();++itr) {
        out<<"        {"<<*((__uint64_t*)&*itr)<<","<<**itr<<"}";
        itr++;
        if (itr!=points.end()) out<<",";
        itr--;
        out<<endl;
}
out<<"    }"<<endl<<"}"<<endl;
out.close();
//vector<point*> vv;
//vv.push_back(p2);
//equation eq("1|",vv);
//apply_table(eq);
//cout<<eq;
}


//int uuu;
//cin>>uuu;
//close_calc();


for (int i=common::abs_min_sector;i!=common::abs_max_sector+1;i++) {
    if (common::points_open[i]) {
        close_database(common::points+i,i);
    }
}





return 0;

}





//нужно в read_config увеличить длину строк
