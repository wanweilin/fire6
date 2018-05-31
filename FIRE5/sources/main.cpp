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


#ifdef WITH_DEBUG
#include <execinfo.h>
#include <signal.h>

void handler(int sig) {
    void *array[32];
    char **messages = (char **)NULL;
    size_t size;

    // get void*'s for all entries on the stack
    size = backtrace(array, 32);

    // print out all the frames to stderr
    fprintf(stderr, "Error: signal %d:\n", sig);

    cerr<<"Quick backtrace summary"<<endl;
    backtrace_symbols_fd(array, size, STDERR_FILENO);

    cout<<"Detailed backtrace summary"<<endl;
    messages = backtrace_symbols(array, size);
    /* skip first stack frame (points here) */
    printf("[bt] Execution path:\n");
    for (int i=1; i<size; ++i)
    {
        printf("[bt] #%d %s\n", i, messages[i]);
        //cout<<*((int*)array[i])<<endl;

        char syscom[256];
        char c = ' ';
        #ifdef PRIME
            c = 'p';
        #endif
        sprintf(syscom,"addr2line %p -f -p -i -e %sFIRE5%c", array[i],common::FIRE_folder.c_str(),c);
        if (system(syscom)) printf("Install addr2line for more details next time");
    }
    exit(2);
}


#endif

//main
int main(int argc, char *argv[]) {


#ifdef WITH_DEBUG
    signal(SIGSEGV, handler);  //install handler to print errors
    signal(SIGBUS, handler);  //bus error, significant memory problems
#endif

    cout<<"FIRE 5.8.dev"<<endl;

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

    getUserName(common::username);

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
                const char* argvpos = argv[1];
                if ((*argvpos == 's') || (*argvpos == 'l')) ++argvpos;

                const char* pos = argvpos;
                while ((*pos!='\0') && (*pos!=' ')) {  // searching for a separator
                    //cout<<*pos<<endl;
                    if (*pos=='-') break;
                    ++pos;
                }
                if (*pos=='-') {
                    sscanf(argvpos,"%hu",&common::d_value);
                    common::change_tables_name_d = true;
                    ++pos; // position to start reading prime number or second variable value
                    const char* pos2 = pos;
                    while ((*pos2!='\0') && (*pos2!=' ')) {  // searching for a separator
                        //cout<<*pos<<endl;
                        if (*pos2=='-') break;
                        ++pos2;
                    }
                    if (*pos2=='-') {
                        sscanf(pos,"%hu",&common::x_value); // read out value for second variable
                        common::change_tables_name_x = true;
                        pos = pos2;
                        ++pos; // let's start reading prime number after the last -
                    }
                }
                else pos = argvpos; // moving to start to read prime number
                sscanf(pos,"%hu",&common::prime_number);
                printf("Using prime number %d\n",common::prime_number);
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

    if (common::mpi_series && (argv[1][0]!='l')) common::silent = true;

    if (common::mpi_series) {
        //cout << "Running MPI, can't use ports!" << endl;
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
        if (!common::silent) cout<<"Current IP: "<<address<<endl;
    }

    if (!common::mpi_series) {
        ofstream write;
        if (common::cpath!="")
        write.open((common::cpath+"IP").c_str(), ios::out | ios::binary);
        else
        write.open((common::path+"IP").c_str(), ios::out | ios::binary);
        write << address<<endl;
        write.close();
    }



    map<unsigned short,set<point> > needed;


    for (set<point>::iterator itr=points.begin();itr!=points.end();++itr) {
        add_needed(needed,*itr);
    }

    for (map<unsigned short,set<point> >::iterator itr=needed.begin();itr!=needed.end();++itr) {

        if (common::wrap_databases) database_to_file_or_back(itr->first,false);
        open_database(common::points+(itr->first),common::msiz,(itr->first));

        vector<pair<point,COEFF> > t;
        for (set<point>::iterator itr2 = itr->second.begin(); itr2 != itr->second.end(); ++itr2) {
            p_set(*itr2,t,254);
        }
        close_database(common::points+(itr->first),(itr->first));
        if (common::wrap_databases) database_to_file_or_back(itr->first,true);
    }




    // the main call t reduction in functions.cpp
    // the data to be evaluated is already in tables
    if (!points.empty()) {
        Evaluate();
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

            if (common::wrap_databases) database_to_file_or_back(nitr->first,false);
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
            if (common::wrap_databases) database_to_file_or_back(nitr->first,true);
        }

    } else { // now the only masters way
        // we need to locate masters and add them to the final list
        cout<<"Identifying master-integrals"<<endl;

        for (unsigned short test_sector = 2; test_sector <= common::max_sector; ++ test_sector) {
            if (!database_exists(test_sector)) continue;
            if (common::wrap_databases) database_to_file_or_back(test_sector,false);
            open_database(common::points+test_sector,common::msiz,test_sector);


            kyotocabinet::PolyDB* pdb = (kyotocabinet::PolyDB*)common::points[test_sector];

            class VisitorImpl : public kyotocabinet::DB::Visitor {
                // call back function for an existing record
                const char* visit_full(const char* kbuf, size_t ksiz, const char* vbuf, size_t vsiz, size_t *sp) {
                    if (ksiz<24) return NOP;
                    point test= *((point *) kbuf);

                    if (((unsigned char *)vbuf)[2]==255) { // marked as master
                        masters->insert(test);
                    }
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
            if (common::wrap_databases) database_to_file_or_back(test_sector,true);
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


    if (common::wrap_databases) {
        database_to_file_or_back(0,true); // finish the wrapper thread
    }


    free(common::sector_numbers_fast);
    for (unsigned int i=0;i!=(1<<(common::dimension));++i) {
        if (common::orderings_fast!=NULL) free(common::orderings_fast[i]);
    }
    free(common::orderings_fast);
    if (common::mpi_series) {
        char sys_command[100];
        sprintf(sys_command, "rm -r %s", common::path.c_str());
        if (system(sys_command)) printf("Could not clean up database after MPI");
    }

    return 0;

}
