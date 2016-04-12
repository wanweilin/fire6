/* main.cpp by Alexander Smirnov
 * This file is a part of the FIRE package
 */


#include "functions.h"

// routines to save and load temporary tables
map<point,pair<vector<point>,string> > temp;
map<vector<t_index>,point> temp_back;

void p_set_temp(point p,string &s,vector<point> &v) {
    temp.insert(pair<point,pair<vector<point>,string> >(p,pair<vector<point>,string> (v,s)));
}


void p_get_temp(point p,string &s,vector<point> &v) {
    map<point,pair<vector<point>,string> >::iterator itr=temp.find(p);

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


//main
int main(int argc, char *argv[])


{
cout<<"FIRE 5.4.dev"<<endl;

  if ((argc==2) && !strcmp(argv[1],"-test")) {
      printf("Ok\n");
      return 0;
  }


char current[PATH_MAX];
if (!getcwd(current,PATH_MAX)) {
    cout<<"Can't get current dir name"<<endl;
    return 1;
}
string scurrent = (string)current;

string srun=(string)argv[0];
srun = srun.substr(0,srun.length()-5);

if (srun[0]=='/') {  // running with full path
    common::FIRE_folder=srun;
}  else  { //relative path, using current dir
    common::FIRE_folder=scurrent+"/"+srun;
}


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


    set<point,indirect_more> points;

    string output;

    //parsing input
    if (parse_config((in+".config").c_str(),points,output,0)!=0) return -1;


map<unsigned short,set<point> > needed;


for (set<point>::iterator itr=points.begin();itr!=points.end();++itr) {        
	add_needed(needed,*itr);
}

for (map<unsigned short,set<point> >::iterator itr=needed.begin();itr!=needed.end();++itr) {      
      open_database(common::points+(itr->first),common::msiz,(itr->first));
      string s="";
      vector<point> m;
	  for (set<point>::iterator itr2 = itr->second.begin(); itr2 != itr->second.end(); ++itr2) {
	    p_set(*itr2,s,m,255); 	    
	  }      
      close_database(common::points+(itr->first),(itr->first));
}


//return 0;


// the main call t reduction in functions.cpp
if (!points.empty()) Evaluate(points);


free(common::open_mutex);


set<point> more_points;

char kbuf[MAX_IND+2];

set<point,indirect_more> masters;


int last_s_number=-1;


if (!common::only_masters) {

//reading expressions from all databases, filling temporary tables, creating list of masters;
vector<point> empty_vector;
string empty_string="";
for (set<point,indirect_more>::iterator itr=points.begin();itr!=points.end();++itr) {

  
    int s_number=(*itr).s_number();
    if (s_number!=last_s_number) {

            if (last_s_number!=-1)
                close_database(common::points+last_s_number,last_s_number);
            if (!(common::points_open[s_number])) {
                open_database(common::points+s_number,common::msiz,s_number);
            }
            last_s_number=s_number;
    }

    string s;
    vector<point> m;
    p_get(*itr,s,m);
       
    if (m.empty()) {
        masters.insert(*itr);
    } else if (!common::only_masters) {        
        p_set_temp(*itr,s,m);
        for (vector<point>::iterator itr2=m.begin();itr2!=m.end();++itr2) {
            if (!((*itr2)==(*itr))) {

                masters.insert(*itr2);
                p_set_temp(*itr2,empty_string,empty_vector);
            }
        }
    }

}

} else { // now the only masters way

    // we need to locate masters and add them to the final list
    cout<<"Identifying master-integrals"<<endl;
    //set<point,indirect_more> masters;
    set<point> no;
    masters = expressed_by(points,no,false,NULL,NULL);
/*    
    for (set<point,indirect_more>::iterator itr = masters.begin();itr!=masters.end();itr++) {
	if (s.find(*itr)==s.end()) {
	  s.insert(*itr);
	}
    }    
*/

}


cout<<"Master integrals: "<<masters.size()<<endl;

points.clear();



//inserting masters into the list to be saved
for(set<point,indirect_more>::iterator itr=masters.begin();itr!=masters.end();++itr) {
        set<point>::iterator itr2=points.lower_bound(*itr);
        if (*itr2!=*itr) points.insert(itr2,*itr);
}



//replacing vectors in points with their original vectors in orbits
if (!common::only_masters) {
    for (map<vector<t_index>,point>::iterator itr=equation::initial.begin();itr!=equation::initial.end();++itr) {
        point p=itr->second;
        if (p!=point()) {  // the original vector was not mapped into zero
            if (itr->first!=p.get_vector()) { // the vectors differ. we do not have such a point
                point new_p(itr->first);
                string s;
                vector<point> v;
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
            vector<t_index> vv=itr->first;
            vv.push_back(1);

            point new_p(vv);
            string s="1|";
            vector<point> v;
            v.push_back(new_p);
            p_set_temp(new_p,s,v);
            points.insert(new_p);
        }
    }
}


// clean up semaphores

	    char sname[20];
	    char rname[20];
                
	    int pid = (int) getpid();
	    
            for (int i=0;i!=common::f_queues;++i) {
                sprintf(sname,"FIRE_fs%d:%d",i,pid);
		sem_unlink(sname);
	    }
	    
	    for (int i=0;i!=common::threads_number;++i) {				
		sprintf(rname,"FIRE_fr%d:%d",i,pid);		  				
		sem_unlink(rname);	
	    }



// everything done, saving tables

cout<<"Saving tables"<<endl;

fstream out;
out.open(output.c_str(),fstream::out);


out<<"{"<<endl<<"    {"<<endl;

for(set<point>::iterator itr=points.begin();itr!=points.end();++itr) {



        out<<"        {"<<itr->number()<<","<<endl;
        out<<"            {"<<endl;


            string s;
            vector<point> m;
            p_get_temp(*itr,s,m);
            if (m.size()==0) {
                out<<"{"<<itr->number()<<",\"1\"}}}";
            }
            else
            {

                int pos=0;
                int pos2=s.rfind("|",s.length()-2);
                string highest=s.substr(pos2+1,s.length()-pos2-2);

                for(int i=0;i!=m.size()-1;++i) {
                    int next=s.find("|",pos);
                    string coeff=s.substr(pos,next-pos);

                    out<<"                {"<<m[i].number()<<","<<"\"-";

                    out<<"("<<coeff<<")/("<<highest<<")\""<<"}";
                    if (i!=m.size()-2) out<<",";
                    out<<endl;
                    pos=next+1;
                }
                out<<"            }"<<endl;
                out<<"        }";
            }


            itr++;
            if (itr!=points.end()) out<<","<<endl;
            itr--;


}
out<<endl<<"    },"<<endl;
out<<"    {"<<endl;


for(set<point>::iterator itr=points.begin();itr!=points.end();++itr) {
        out<<"        {"<<itr->number()<<","<<*itr<<"}";
        itr++;
        if (itr!=points.end()) out<<",";
        itr--;
        out<<endl;
}
out<<"    }"<<endl<<"}"<<endl;
out.close();

//close databases
for (int i=common::abs_min_sector;i!=common::abs_max_sector+1;i++) {
    if (common::points_open[i]) {
        close_database(common::points+i,i);
    }
}





return 0;

}

