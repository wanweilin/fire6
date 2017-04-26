/* thread.cpp by Alexander Smirnov
* This file is a part of the FIRE package
*/

#include <sys/socket.h>
#include <netinet/in.h>
#include <netdb.h>

#include "functions.h"

string common::FIRE_folder;
string common::config_file;

extern unsigned long long primes[128];

//main
int main(int argc, char *argv[])


{
    common::remote_worker = true;
    int sector;
    int thread_number;
    string output;

    set<point,indirect_more> points;
    //try {
    if ((argc==2) && !strcmp(argv[1],"-test")) {
        printf("Ok\n");
        return 0;
    }


    char current[PATH_MAX];
    if (!getcwd(current,PATH_MAX)) {
        cerr<<"Can't get current dir name"<<endl;
        return 1;
    }
    string scurrent = (string)current;

    string srun=(string)argv[0];

    #ifdef PRIME
        srun = srun.substr(0,srun.length()-7);
    #else
        srun = srun.substr(0,srun.length()-6);
    #endif


    if (srun[0]=='/') {  // running with full path
        common::FIRE_folder=srun;
    }  else  { //relative path, using current dir
        common::FIRE_folder=scurrent+"/"+srun;
    }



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

    if ((argc!=3) && (argc!=4) && (argc!=7)) {
        cerr<<"Incorrect arguments ("<<argc<<")"<<endl;
        cerr<<"Syntax is "<<endl<<"-c CONFIGNAME sector"<<endl<<"or"<<endl<<"-c CONFIGNAME sector thread_number pipe_out pipe_in"<<endl;
        throw 1;
    }

    if (argc==3)
    sector = 0;
    else
    s2i(argv[3],sector);



    thread_number = 0;



    if (sector<=0) {
        cout<<"Wrong sector"<<endl;
        return -1;
    }


common::ftool = true;
    if (parse_config((in+".config").c_str(),points,output,sector,true)) return -1;


    if (common::cpath!="")  {   // we need the file here locally
        copy_database(abs(sector),true);
    }


    open_database(common::points+sector,common::msiz,sector);

    point::print_g = true;

    cout<<"{"<<endl;

    kyotocabinet::PolyDB* pdb = (kyotocabinet::PolyDB*)common::points[sector];

    class VisitorImpl : public kyotocabinet::DB::Visitor {
        // call back function for an existing record
        const char* visit_full(const char* kbuf, size_t ksiz, const char* vbuf, size_t vsiz, size_t *sp) {
            if (ksiz<24) return NOP;
            point test= *((point *) kbuf);
            cout<<test << " -> ";

            list<point> monoms;

            unsigned short len=((unsigned short *)vbuf)[0];


            for (unsigned int i=0;i!=len;++i) {monoms.push_back(((point *)(vbuf+3))[i]);}

            const char* buf=vbuf+3+(len*sizeof(point));

            list<string> coeffs;

            string s = buf;

            int pos = 0;

            for (unsigned int i=0;i!=len;++i) {
                #ifdef PRIME
                    char buff[16];
                    sprintf(buff,"%llu",*(unsigned long long*)(buf+pos));
                    coeffs.push_back((string)buff);
                    pos+=8;
                #else
                    int next=s.find("|",pos);
                    coeffs.push_back(s.substr(pos,next-pos));
                    pos=next+1;
                #endif
            }



            if (len>0) {
                if (test!=monoms.back()) {
                    cout<<"error in database rules "<<endl;
                    throw 1;
                }
                monoms.pop_back();

                string c = coeffs.back();

                coeffs.pop_back();

                for (unsigned int i=0;i!=len-1;++i) {
                    cout << "("<<coeffs.front()<<")/(-("<<c<<")) " << monoms.front();


                    monoms.pop_front();
                    coeffs.pop_front();

                    if (i!=len-2) {
                        cout <<" + ";
                    }

                }
            } else {
                cout<<test;
            }

            cout<<","<<endl;
            //  if ((test.virt()) || (test.s_number()!=sector)) return NOP;
            // cout<<test<<"|"<<(int)(((unsigned char *)vbuf)[2])<<endl;
            //  if (((unsigned char *)vbuf)[2]>2*sector_level) needed.insert(test);
            // if ii is a lower sector that is needed for a symmetry sector, it surely happens
            // if it is a higher symetry sector it is also ok, because they are never needed for their level, only for higher
            // if (((unsigned char *)vbuf)[2]==255) masters.insert(test);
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

    visitor.sector_level = 0;
    visitor.sector = sector;

    if (!pdb->iterate(&visitor, false)) {
        cerr << "Iterate error" << sector<< endl;
        throw 1;
    }

    cout<<"{}}"<<endl;

    close_database(common::points+sector,sector);

    if (common::cpath!="") clear_database(sector);




    return 0;

}
