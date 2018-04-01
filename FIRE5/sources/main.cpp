/* main.cpp by Alexander Smirnov
 * This file is a part of the FIRE package
 */


#include "common.h"
#include "functions.h"
#include <stdio.h>
#include <sys/types.h>
#include <ifaddrs.h>
#include <netinet/in.h>
#include <string.h>
#include <arpa/inet.h>


// routines to save and load temporary tables
map<point,vector<pair<point,COEFF> > > temp;
map<vector<t_index>,point> temp_back;

void p_set_temp(point p,vector<pair<point,COEFF> > &terms) {
    temp.insert(make_pair(p,terms));
}


void p_get_temp(point p,vector<pair<point,COEFF> > &terms) {
    map<point,vector<pair<point,COEFF> > >::iterator itr=temp.find(p);

    if (itr==temp.end()) {
        terms.clear();
    } else {
        terms=itr->second;
    }
}

string common::FIRE_folder;
string common::config_file;

extern unsigned long long primes[128];

//main
int main(int argc, char *argv[]) {
    cout<<"FIRE 5.7"<<endl;
    common::instance_name = "FIRE";  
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
    #ifdef PRIME
        srun = srun.substr(0,srun.length()-6);
    #else
        srun = srun.substr(0,srun.length()-5);
    #endif

    getlogin_r(common::username, 128);


    if (srun[0]=='/') {  // running with full path
        common::FIRE_folder=srun;
    }  else  { //relative path, using current dir
        common::FIRE_folder=scurrent+"/"+srun;
    }


    if (sizeof(point)!=24) {
        cout<<"Strange size of point: "<<sizeof(point)<<endl;
        throw 1;
    }

    int err;
    string in=(string)argv[0];
    if ((argc>1)) {
        #ifdef PRIME
            if (((string)argv[1])!="-c") {
                const char* pos = argv[1];
                while ((*pos!='\0') && (*pos!=' ')) {  // searching for a separator
                    //cout<<*pos<<endl;
                    if (*pos=='-') break;
                    ++pos;
                }
                if (*pos=='-') {
                    //cout<<"!!!!!!!!!"<<endl;
                    sscanf(argv[1],"%hu",&common::d_value);
                    common::change_tables_name_d = true;
                    ++pos; // position to start reading prime number
                }
                else pos = argv[1]; // moving to start to read prime number
                sscanf(pos,"%hu",&common::prime_number);
                common::prime = primes[common::prime_number];
                common::change_tables_name = true;
            }
        #endif
        in=(string)argv[2];
        common::config_file=in;
    }
    if (argc >= 4) {
        common::mpi_series = !(strcmp(argv[3], "-mpi"));
    }
    if (common::mpi_series) {
        cout << "Running MPI, can't use ports!" << endl;
        common::port = 0;
    }

    set<point,indirect_more> points;

    string output;

    //parsing input
    if (parse_config((in+".config").c_str(),points,output,0)!=0) return -1;


    struct ifaddrs * ifAddrStruct=NULL;
    struct ifaddrs * ifa=NULL;
    void * tmpAddrPtr=NULL;

    getifaddrs(&ifAddrStruct);

    string address = "";

    for (ifa = ifAddrStruct; ifa != NULL; ifa = ifa->ifa_next) {
        if (!ifa->ifa_addr) {
            continue;
        }
        if (ifa->ifa_addr->sa_family == AF_INET) { // check it is IP4
            // is a valid IP4 Address
            tmpAddrPtr=&((struct sockaddr_in *)ifa->ifa_addr)->sin_addr;
            char addressBuffer[INET_ADDRSTRLEN];
            inet_ntop(AF_INET, tmpAddrPtr, addressBuffer, INET_ADDRSTRLEN);
            if (strcmp(addressBuffer,"127.0.0.1")) {
                address = addressBuffer;
                //printf("%s IP Address %s\n", ifa->ifa_name, addressBuffer);
            }
        } else if (ifa->ifa_addr->sa_family == AF_INET6) { // check it is IP6
            // is a valid IP6 Address
            // not working with IP6 now
            /*
            tmpAddrPtr=&((struct sockaddr_in6 *)ifa->ifa_addr)->sin6_addr;
            char addressBuffer[INET6_ADDRSTRLEN];
            inet_ntop(AF_INET6, tmpAddrPtr, addressBuffer, INET6_ADDRSTRLEN);
            printf("%s IP Address %s\n", ifa->ifa_name, addressBuffer);
            */
        }
    }
    if (ifAddrStruct!=NULL) freeifaddrs(ifAddrStruct);


    if (address!="") {
        cout<<"Current IP: "<<address<<endl;
    }

    ofstream write;
    if (common::cpath!="")
    write.open((common::cpath+"IP").c_str(), ios::out | ios::binary);
    else
    write.open((common::path+"IP").c_str(), ios::out | ios::binary);
    write << address<<endl;
    write.close();




    map<unsigned short,set<point> > needed;


    for (set<point>::iterator itr=points.begin();itr!=points.end();++itr) {
        add_needed(needed,*itr);
    }

    for (map<unsigned short,set<point> >::iterator itr=needed.begin();itr!=needed.end();++itr) {
        open_database(common::points+(itr->first),common::msiz,(itr->first));

        vector<pair<point,COEFF> > t;
        for (set<point>::iterator itr2 = itr->second.begin(); itr2 != itr->second.end(); ++itr2) {
            p_set(*itr2,t,254);
        }
        close_database(common::points+(itr->first),(itr->first));
    }


    map<unsigned short,set<vector<unsigned int> > > global_levels;
    if (common::reverse) {

        for (map<unsigned short,set<point> >::reverse_iterator itr=needed.rbegin();itr!=needed.rend();++itr) {
            set<vector<unsigned int> > levels;
            for (set<point>::iterator pitr = itr->second.begin(); pitr != itr->second.end(); ++pitr) {
                vector<t_index> v = pitr->get_vector();
                vector<unsigned int> llevel = level(v);
                llevel=needed_level(llevel[0],llevel[1]);
                levels.insert(llevel);
            }
            set<vector<unsigned int> > sector_levels;
            for (set<vector<unsigned int> >::iterator litr = levels.begin(); litr != levels.end(); ++litr) {
                vector<vector<unsigned int> > here_levels=under_levels((*litr)[0],(*litr)[1]);
                for (vector<vector<unsigned int> >::iterator hitr = here_levels.begin(); hitr != here_levels.end(); ++hitr) {
                    sector_levels.insert(*hitr);
                }
            }
            global_levels.emplace(itr->first,sector_levels);
        }
        for (map<unsigned short,set<vector<unsigned int> > >::reverse_iterator itr=global_levels.rbegin();itr!=global_levels.rend();++itr) {
            vector<t_index> svector = common::ssectors[itr->first];
            for (int i =0;i!=svector.size();++i) {
                //we are estimated needed levels in lower sectors, but currently do not care for any type of symmetries !!!!
                vector<t_index> nvector = svector;
                if (svector[i]==1) {
                    nvector[i]=-1;
                    unsigned short new_sector = sector_number(nvector);
                    if (new_sector!=0) {
                        // moving down there
                        set<vector<unsigned int> > levels_lower;
                        for (set<vector<unsigned int> >::iterator litr = itr->second.begin(); litr != itr->second.end(); ++litr) {
                            vector<unsigned int> llevel = *litr;
                            levels_lower.insert(llevel);
                            llevel[0]++;
                            levels_lower.insert(llevel);
                            llevel[0]--;
                            llevel[1]++;
                            levels_lower.insert(llevel);
                        }
                        map<unsigned short,set<vector<unsigned int> > >::iterator nitr = global_levels.find(new_sector);
                        if (nitr==global_levels.end()) {
                            // not met that sector yet
                            global_levels.emplace(new_sector,levels_lower);
                        } else
                        for (set<vector<unsigned int> >::iterator litr = levels_lower.begin(); litr != levels_lower.end(); ++litr) {
                            nitr->second.insert(*litr);
                        }
                    }
                }
            }

            for (set<vector<unsigned int> >::iterator litr = itr->second.begin(); litr != itr->second.end(); ++litr) {


                const vector<unsigned int> llevel = *litr;
                //cout<<"Needed level "<<llevel[0]<<", "<<llevel[1]<<" in sector "<<itr->first<<endl;
            }
        }
    }



    //return 0;


    // the main call t reduction in functions.cpp
    // the data to be evaluated is already in tables
    if (!points.empty()) {
        if (common::reverse) Evaluate_reverse(global_levels); else Evaluate();
    }

    if (common::receive_from_child) {
        closeCalc();
        equation::f_stop=true;

        for (int i=0;i!=common::f_number;++i) sem_post(equation::f_submit_sem[i%common::f_queues]);
        for (int i=0;i!=common::f_number;++i) pthread_join( equation::f_threads[i], NULL);

        // clean up semaphores
        char sname[32];
        char rname[32];


        int pid = (int) getpid();


        for (int i=0;i!=common::f_queues;++i) {
            sprintf(sname,"%s:FIRE_fs%d:%d",common::username,i,pid);
            sem_unlink(sname);
        }
        for (int i=0;i!=common::threads_number;++i) {
            sprintf(rname,"%s:FIRE_fr%d:%d",common::username,i,pid);
            sem_unlink(rname);
        }
    }

    set<point,indirect_more> masters;


    if (!common::only_masters) {

        //reading expressions from all databases, filling temporary tables, creating list of masters;

        vector<pair<point,COEFF> > empty_terms;

        for (map<unsigned short,set<point> >::iterator nitr=needed.begin();nitr!=needed.end();++nitr) {

            open_database(common::points+(nitr->first),common::msiz,(nitr->first));

            for (set<point>::iterator itr=nitr->second.begin();itr!=nitr->second.end();++itr) {

                vector<pair<point,COEFF> > terms;
                p_get(*itr,terms);

                if (terms.empty()) {
                    masters.insert(*itr);
                } else {
                    p_set_temp(*itr,terms);
                    for (vector<pair<point,COEFF> >::iterator itr2=terms.begin();itr2!=terms.end();++itr2) {
                        if (!((itr2->first)==(*itr))) {
                            masters.insert(itr2->first);
                            p_set_temp(itr2->first,empty_terms);
                        }
                    }
                }

            }
            close_database(common::points+(nitr->first),(nitr->first));
        }

    } else { // now the only masters way
        // we need to locate masters and add them to the final list
        cout<<"Identifying master-integrals"<<endl;

        for (unsigned short test_sector = 2; test_sector <= common::max_sector; ++ test_sector) {
            if (!database_exists(test_sector)) continue;
            open_database(common::points+test_sector,common::msiz,test_sector);


            kyotocabinet::PolyDB* pdb = (kyotocabinet::PolyDB*)common::points[test_sector];

            class VisitorImpl : public kyotocabinet::DB::Visitor {
                // call back function for an existing record
                const char* visit_full(const char* kbuf, size_t ksiz, const char* vbuf, size_t vsiz, size_t *sp) {
                    if (ksiz<24) return NOP;
                    point test= *((point *) kbuf);
                    if (((unsigned char *)vbuf)[2]==255) masters->insert(test);
                    return NOP;
                }
                // call back function for an empty record space
                const char* visit_empty(const char* kbuf, size_t ksiz, size_t *sp) {
                    return NOP;
                }
            public:
                set<point,indirect_more> *masters;
            } visitor;

            visitor.masters = &masters;

            if (!pdb->iterate(&visitor, false)) {
                cerr << "Iterate error on master collection: " << test_sector << endl;
                throw 1;
            }

            close_database(common::points+test_sector,test_sector);
        }
    }


    cout<<"Master integrals: "<<masters.size()<<endl;

    points.clear();

    points = masters;


    //replacing vectors in points with their original vectors in orbits
    if (!common::only_masters) {
        for (map<vector<t_index>,point>::iterator itr=equation::initial.begin();itr!=equation::initial.end();++itr) {
            point p=itr->second;
            if (p!=point()) {  // the original vector was not mapped into zero
                if (itr->first!=p.get_vector()) { // the vectors differ. we do not have such a point
                    point new_p(itr->first);

                    vector<pair<point,COEFF> > terms;
                    p_get_temp(p,terms);
                    if (terms.size()!=0) {   // there is some table entry for our point, we are making a copy
                        COEFF c = terms.back().second;
                        terms.pop_back();
                        terms.push_back(make_pair(new_p,c));
                    } else {    // there is no entry for our point, it is a master, sending the new one to the old one
                        COEFF one;
                        COEFF minus_one;
                        #ifdef PRIME
                            one.n = 1;
                            minus_one.n = common::prime -1;
                        #else
                            one.s = "1";
                            minus_one.s = "-1";
                        #endif
                        terms.push_back(make_pair(p,minus_one));
                        terms.push_back(make_pair(new_p,one));
                    }
                    p_set_temp(new_p,terms);
                    points.insert(new_p);
                } else { //such a point already exists
                    points.insert(p);
                }
            } else {  // it is a zero point, mapping it to zero
                vector<t_index> vv=itr->first;

                vv.insert(vv.begin(),1); // the point becomes longer and so the sector function returns 1 for it; the vector is saved without changes

                point new_p(vv);

                COEFF c;
                #ifdef PRIME
                    c.n = 1;
                #else
                    c.s = "1";
                #endif
                vector<pair<point,COEFF> > terms;
                terms.push_back(make_pair(new_p,c));

                p_set_temp(new_p,terms);
                points.insert(new_p);
            }
        }
    }





    // everything done, saving tables

    cout<<"Saving tables"<<endl;

    fstream out;
    out.open(output.c_str(),fstream::out);


    out<<"{"<<endl<<"    {"<<endl;

    for(set<point>::iterator itr=points.begin();itr!=points.end();++itr) {



        out<<"        {"<<itr->number()<<","<<endl;
        out<<"            {"<<endl;


        vector<pair<point,COEFF> > terms;
        p_get_temp(*itr,terms);
        if (terms.size()==0) {
            out<<"{"<<itr->number()<<",\"1\"}}}";
        }
        else
        {

            for(int i=0;i!=terms.size()-1;++i) {

                out<<"                {"<<terms[i].first.number()<<","<<"\"";
                #ifdef PRIME
                    uint128_t num,denum;
                    num = terms[i].second.n;
                    denum = terms.back().second.n;
                    num = common::prime - num;
                    denum = mul_inv(denum,common::prime);
                    num *= denum;
                    num %= common::prime;
                    out << (uint64_t) num;
                #else
                    out<<"-("<<terms[i].second.s<<")/("<<terms.back().second.s<<")";
                #endif
                out<<"\""<<"}";
                if (i!=terms.size()-2) out<<",";
                out<<endl;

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



    free(common::sector_numbers_fast);
    for (unsigned int i=0;i!=(1<<(common::dimension));++i) {
        if (common::orderings_fast!=NULL) free(common::orderings_fast[i]);
    }
    free(common::orderings_fast);

    return 0;

}
