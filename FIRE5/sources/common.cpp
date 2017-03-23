#include "common.h"

/* common.h by Alexander Smirnov
* This file is a part of the FIRE package
* It contains the initializations of static variables in the common class
* and a number of general functions used in other parts of the program
*/


/* initializations of static variables
* refer to common.h for details
*/


unsigned short* common::sector_numbers_fast;
t_index* common::orderings_fast;

bool common::reverse = false;

t_compressor common::compressor=C_LZ4;

uint64_t common::prime = 0; // the prime number for fast evaluations
string common::minus_one = "-1"; // in case of prime numbers it is prime-1
map<string,string> common::variable_replacements; // while parsing

bool common::nolock=false;
bool common::all_ibps=false;

bool common::save_external = false;
int common::print_step = 0;

char common::username[128];

int common::virtual_sector=0;
string common::path;
string common::cpath;
int common::buckets[MAX_SECTORS+1];
int64_t common::buckets_full[MAX_SECTORS+1];
int64_t common::entries[MAX_SECTORS+1] ={0};
int64_t common::entries_max[MAX_SECTORS+1]={0};
int64_t common::entries_tot[MAX_SECTORS+1]={0};
int64_t common::entries_eqs[MAX_SECTORS+1]={0};

bool common::only_masters=false;
bool common::keep_all=false;

// pipes for expression communication
FILE* common::child_stream_from_child;
FILE* common::child_stream_to_child;
bool common::receive_from_child=false;
bool common::send_to_parent=false;

unsigned short common::port = 8080;

bool common::remote_worker = false;

int common::abs_min_sector=2;
int common::abs_max_sector=3;
int common::max_sector=3;
bool common::memory_db=false;

int common::max_level=0;
int common::abs_max_level=0;
int common::abs_min_level=100;
KCDB *common::points[MAX_SECTORS+1];

uint64_t common::c_time;
uint64_t common::thread_time;
int common::current_level=0;

unsigned long common::eqs_total=0;
unsigned long common::eqs_cur=0;
unsigned long common::eqs_max=0;
int common::msiz=26;

unsigned short common::global_pn=0;
int common::threads_number=0;
int common::sthreads_number=0;
int common::f_number=0;
int common::f_queues=1;

map<unsigned short,vector<pair<string,vector<vector<t_index> > > >  > common::ibps;
map<pair<unsigned short,vector<t_index> >,vector<pair<pair<pair<string,vector<vector<t_index> > > ,vector<vector<t_index> > >,pair<vector<t_index>,vector<vector<t_index> > > > > > common::sbases;
map<pair<unsigned short,vector<t_index> >,vector<vector<t_index> > > common::orderings;
map<pair<unsigned short,unsigned short>,vector<vector<t_index> > > common::iorderings;
map<pair<unsigned short,vector<t_index> >,unsigned short> common::sector_numbers;
map<unsigned short,vector<vector<vector<t_index> > > > common::symmetries;

map<unsigned short,vector<vector<t_index> > > common::sectors;
set<pair<unsigned short,vector<t_index> > > common::lsectors;

map<pair<unsigned short,unsigned short>,vector<pair<vector<pair<vector<t_index>,pair<short,bool> > >,vector<pair<string,vector<pair<vector<t_index>, short> > > > > > > common::lbases;
//           pn             sector    condition+result        coefficients  free term   eq                 coeff     indices:   coefficients and free term
map<pair<unsigned short,unsigned short>,pair<vector<t_index>,vector<pair<vector<pair<string,vector<t_index> > >,t_index> > > > common::dbases;
//           pn             sector           permutation    product     sum         coefficient   indices       powers
map<pair<unsigned short,unsigned short>,vector<pair<vector<t_index>,vector<pair<vector<pair<string,vector<t_index> > >,t_index> > > > > common::ibases;
//           pn             sector       variants    permutation    product     sum         coefficient   indices       powers



// the sector corresponding the current integral
vector<t_index> sector(const vector<t_index>& v){
    vector<t_index> result;
    for (vector<t_index>::const_iterator i=v.begin();i!=v.end();i++) if (*i > 0) result.push_back(1); else result.push_back(-1);
    return(result);
}


SECTOR sector_fast(const vector<t_index>& v) {
    SECTOR result=0;
    for (vector<t_index>::const_iterator i=v.begin();i!=v.end();i++) if (*i > 0) result = ((result<<1) ^ 1) ; else result=result<<1;
//    result<<(MAX_IND-v.size());
    return(result);
}

// the corner integral corresponding the current integral
vector<t_index> corner(const vector<t_index>& v){
    vector<t_index> result;
    for (vector<t_index>::const_iterator i=v.begin();i!=v.end();i++) if (*i > 0) result.push_back(1); else result.push_back(0);
    return(result);
}

// the shift from the corner integral
vector<t_index> degree(const vector<t_index>& v){
    vector<t_index> result;
    for (vector<t_index>::const_iterator i=v.begin();i!=v.end();i++) if ((*i) > 0) result.push_back((*i)-1); else result.push_back(-(*i));
    return(result);
}

// the shift from a specified corner integral
vector<t_index> sector_degree(const vector<t_index>& v,const vector<t_index>& v0,const vector<t_index>& s){
    vector<t_index> result;
    for (unsigned int i=0;i<v.size();++i) result.push_back((max((t_index)((v[i]-v0[i])*s[i]),(t_index)0)*s[i])+min((t_index)(s[i]+1),(t_index)1));
    return(degree(result));
}

// whether one vector is over the other
bool over(const vector<t_index>& l,const vector<t_index>& r) {
    for(unsigned int i=0;i!=l.size();++i) if (l[i]<r[i]) return false;
    return true;
}



// a complexity of a point - the number of dots and the number of irreducible denominators
vector<unsigned int> level(const vector<t_index>& v){
    vector<unsigned int> result;
    unsigned int p=0;
    unsigned int m=0;
    for (vector<t_index>::const_iterator i=v.begin();i!=v.end();i++) if ((*i) > 0) p+=((*i)-1); else m+=(-*i);
    result.push_back(p);
    result.push_back(m);
    return(result);
}

// output routines for vectors and double vectors
void print_vector(const vector<unsigned int>& v) {
    vector<unsigned int>::const_iterator it = v.begin();
    cout<<"{" <<(int)(*it);
    for (it++;it != v.end();it++) cout << "," << (int)(*it);
    cout << "}";

}

void print_vector(const vector<t_index>& v) {
    vector<t_index>::const_iterator it = v.begin();
    cout<<"{" <<(int)(*it);
    for (it++;it != v.end();it++) cout << "," << (int)(*it);
    cout << "}";

}

void print_2vector(const vector<vector<t_index> >& v) {
    vector<vector<t_index> >::const_iterator it = v.begin();
    cout<<"{";print_vector(*it);
    for (it++;it != v.end();it++) {cout << ","<<endl; print_vector(*it);};
    cout << "}";

}

// symmetry orbit of a point
void Orbit(const vector<t_index>& v,vector<vector<t_index> >& orbit,vector<vector<vector<t_index> > >& sym) {

    for(vector<vector<vector<t_index> > >::iterator itr=sym.begin();itr!=sym.end();++itr) {

        if ((*itr).size()==4) {
            vector<t_index>& restrictions=(*itr)[2];
            for (int i=0;i!=v.size();++i) {
                if ((restrictions[i]==1) && (v[i]<=0)) continue;
                if ((restrictions[i]==-1) && (v[i]>0)) continue;
            }
        }
        vector<t_index>& permutation=(*itr)[0];
        vector<t_index> result;
        for (int i=0;i!=v.size();++i) {result.push_back(v[permutation[i]-1]);}
        bool to_add=true;
        for (int i=(*((*itr).rbegin()))[0];i!=result.size();++i) if(result[i]>0)  to_add=false;

        if (to_add) orbit.push_back(result);
    }
}


// retrievs the ordering in the given sector
vector<vector<t_index> >& ordering(vector<t_index>& vv) {
    map<pair<unsigned short,vector<t_index> >,vector<vector<t_index> > >::iterator iter=common::orderings.find(pair<unsigned short,vector<t_index> >(common::global_pn,vv));
    return(iter->second);
}

// sector number (all sectors are enumerated)
unsigned short sector_number(const vector<t_index>& v) {
    map<pair<unsigned short,vector<t_index> >,unsigned short>::iterator iter=common::sector_numbers.find(pair<unsigned short,vector<t_index> >(common::global_pn,v));
    if (iter==common::sector_numbers.end()) return 1;
    return(iter->second);
}

// creates an ordering for the sector (called in the initialization stage)
void make_ordering(t_index* mat, vector<t_index>& sector) {
    vector<vector<t_index> > result;
    result.reserve(sector.size());
    vector<t_index> neg;
    vector<t_index> one_vector;
    vector<t_index> zero_vector;
    zero_vector.reserve(sector.size());

    bool all_plus=true;
    bool all_minus=true;
    for(vector<t_index>::iterator it=sector.begin();it!=sector.end();++it) {
        if (*it!=1) all_plus=false;
        if (*it!=-1) all_minus=false;
    }


    unsigned int l_pos;
    unsigned int l_neg;

    for (unsigned int i=0;i<sector.size();++i) {
        one_vector.push_back(1);
        zero_vector.push_back(0);
        if (sector[i]==1) {
            l_pos=i;
            neg.push_back(0);
        }
        else {
            l_neg=i;
            neg.push_back(1);
        }
    }


    if ((all_plus) || all_minus) {
        result.push_back(one_vector);
        for (unsigned int i=0;i+1<sector.size();++i) {
            vector<t_index> v;
            for (unsigned int j=0;j<sector.size();++j) {
                if (i==j) v.push_back(1); else v.push_back(0);
            }
            result.push_back(v);
        }
        goto end;
    }


    result.push_back(one_vector);
    result.push_back(neg);

    for (int i=0;i<sector.size()-1;++i) {
        if(sector[i]==1) {
            if (i!=l_pos) {
                vector<t_index> v=zero_vector;
                v[i]=1;
                result.push_back(v);
            }
        } else {
            if (i!=l_neg) {
                neg[i]=0;
                result.push_back(neg);
            }

        }
    }
    end:
//    return(result);
    int row = 0;
    for (vector<vector<t_index> >::iterator itr_row = result.begin();itr_row != result.end(); ++itr_row,++row) {
        // now we stopped using vectors, moving to arrays, it's much faster
        // and array of vectors leads to crashes
        int column = 0;
        for (vector<t_index>::iterator itr_column = itr_row->begin();itr_column != itr_row->end(); ++itr_column,++column) {
            mat[row*MAX_IND+column] = *itr_column;
        }
    }
}

// lists all sectors that have to be considered
vector<vector<t_index> >  all_sectors(unsigned int d,int positive,int positive_start)  {


    vector<t_index> vv3;
    for (unsigned int i=0;i!=d;++i) vv3.push_back(-1);
    vector<vector<t_index> > vv;
    vv.push_back(vv3);
    unsigned int s=vv[0].size();
    for (unsigned int i=positive_start-1;i<positive;++i) {
        vector<vector<t_index> > ww=vv;
        vv.reserve(2*vv.size());
        for (vector<vector<t_index> >::iterator j=ww.begin();j!=ww.end();j++) {
            vector<t_index> current=*j;
            current[i]=1;
            vv.push_back(current);
        };
    };
    //cout<<vv.size()<<endl;
    return(vv);
};

// a vector out of an array
vector<t_index> make_vector(t_index const* c) {
    vector<t_index> res;
    for(int i=0;((i!=MAX_IND) && (c[i]!=127));++i) res.push_back(c[i]);
    return res;
}

// an array from a vector
void make_array(vector<t_index>& v,t_index* c) {
    for(int i=0;i!=v.size();++i) c[i]=v[i];
    c[v.size()]=127;
}


// remove the database by its number
void clear_database(int number) {
    if (number!=0) {
        remove((common::path+int2string(number)+".kch").c_str());
    } else {
        remove((common::path+int2string(number)+".kct").c_str());
    }
}

bool database_exists(int number) {
    string name = common::path+int2string(number);
    if (common::memory_db) {
        name+=".tmp";
    } else {
        name+=".kch";
    }

    return ( access( name.c_str(), F_OK ) != -1 );

}

// open a database (either on disk, or in RAM)
void open_database(KCDB** db,int msiz,int number,bool reorganize) {

    common::buckets_full[number]=pow(2.0,common::buckets[number]);
    if (common::memory_db) common::buckets_full[number]*=2;  //we need less buckets for memory_db


    *db=kcdbnew();
    kyotocabinet::PolyDB* pdb = (kyotocabinet::PolyDB*)*db;

    int flags = KCOWRITER | KCOCREATE;

    if (reorganize) flags|= KCOREORGANIZE;

    if (common::nolock) flags |= KCONOLOCK;

    if (number==0) {
        cout<<"We should not be opening database 0 here!"<<endl;
        throw 1;
    }


    // no preprocessor instructions for zlib and lzo since it will be compiled properly anyway
    // we do not allow the options at parser level

    if (common::memory_db) {
        kyotocabinet::CacheDB* ldb=new kyotocabinet::CacheDB();
        ldb->tune_buckets((long long int)pow(2.0,common::buckets[number]));
        if (common::compressor!=C_NONE) ldb->tune_options(kyotocabinet::HashDB::TLINEAR | kyotocabinet::HashDB::TCOMPRESS);
        switch (common::compressor) {
            case C_SNAPPY:
            #ifdef WITH_SNAPPY
            ldb->tune_compressor(new SnappyCompressor());
            #endif
            break;
            case C_ZLIB:
            ldb->tune_compressor(new kyotocabinet::ZLIBCompressor<kyotocabinet::ZLIB::RAW>);
            break;
            case C_LZO:
            ldb->tune_compressor(new kyotocabinet::LZOCompressor<kyotocabinet::LZO::RAW>);
            break;
            case C_LZ4:
            ldb->tune_compressor(new LZ4Compressor);
            break;
            case C_LZ4HC:
            ldb->tune_compressor(new LZ4HCCompressor);
            break;
            case C_NONE:
            ;
        }

        if (!ldb->open("*",KCOWRITER | KCOCREATE)) {
            cerr<<"Error opening database, exiting"<<endl;
            throw 1;
        }
        pdb->type_=kyotocabinet::BasicDB::TYPECACHE;
        pdb->db_=(kyotocabinet::BasicDB*)ldb;
        kcdbloadsnap(*db,(common::path+int2string(number)+".tmp").c_str());
    } else  {
        kyotocabinet::HashDB* ldb=new kyotocabinet::HashDB();
        ldb->tune_buckets((long long int)pow(2.0,common::buckets[number]));
        ldb->tune_defrag(1);
        ldb->tune_fbp(10);
        ldb->tune_alignment(8);
        ldb->tune_map((long long int)pow(2.0,msiz));
        if (common::compressor!=C_NONE) ldb->tune_options(kyotocabinet::HashDB::TLINEAR | kyotocabinet::HashDB::TCOMPRESS);
        switch (common::compressor) {
            case C_SNAPPY:
            #ifdef WITH_SNAPPY
            ldb->tune_compressor(new SnappyCompressor());
            #endif
            break;
            case C_ZLIB:
            ldb->tune_compressor(new kyotocabinet::ZLIBCompressor<kyotocabinet::ZLIB::RAW>);
            break;
            case C_LZO:
            ldb->tune_compressor(new kyotocabinet::LZOCompressor<kyotocabinet::LZO::RAW>);
            break;
            case C_LZ4:
            ldb->tune_compressor(new LZ4Compressor);
            break;
            case C_LZ4HC:
            ldb->tune_compressor(new LZ4HCCompressor);
            break;
            case C_NONE:
            ;
        }
        if (!ldb->open((common::path+int2string(number)+".kch").c_str(),flags)) {
            cerr<<"Error opening database ("<<ldb->error().message()<<"), exiting"<<endl;
            throw 1;
        }
        pdb->type_=kyotocabinet::BasicDB::TYPEHASH;
        pdb->db_=(kyotocabinet::BasicDB*)ldb;
    }

    common::entries[number]=kcdbcount(*db);

    if (2*common::entries[number]>common::buckets_full[number]) {
        //cout<<"IMMIDIATE REOPEN!!!!!!!!"<<endl;
        while (2*common::entries[number]>common::buckets_full[number]) {
            common::buckets[number]++;
            common::buckets_full[number]*=2;
        }

        reopen_database(db,msiz,number);
    }


}

// an instruction to the operating system to stop caching the file
void file_not_needed(string path) {
    int fd;
    fd = open(path.c_str(), O_RDONLY);
    if (fd==-1) {
        cout<<"File open error";
        throw 1;
    }
    #ifdef F_FULLFSYNC
    // OS X
    fcntl(fd, F_FULLFSYNC);
    #else
    fdatasync(fd);
    #endif

    #ifndef POSIX_FADV_DONTNEED
    fcntl(fd, F_NOCACHE, 1);
    #else
    // the preferred old way
    posix_fadvise64(fd, 0,0,POSIX_FADV_DONTNEED);
    #endif
    close(fd);
}

// reopen database by number
void reopen_database(KCDB** db,int msiz,int number) {
    cout<<"Reopening database "<<number<<" with bucket="<<common::buckets[number]<<endl;
    string path=common::path+int2string(number)+".tmp";
    if (!common::memory_db) kcdbdumpsnap(*db,path.c_str());
    close_database(db,number);
    if (!common::memory_db) clear_database(number);
    open_database(db,msiz,number);
    if (!common::memory_db) kcdbloadsnap(*db,path.c_str());
    common::entries[number]=kcdbcount(*db);
    file_not_needed(path);
}

// close database by number
void close_database(KCDB** db,int number) {
    if (common::memory_db) {
        kcdbdumpsnap(*db,(common::path+int2string(number)+".tmp").c_str());
        file_not_needed((common::path+int2string(number)+".tmp").c_str());
    }
    kcdbclose(*db);
    kcdbdel(*db);

    string path=common::path+int2string(number);
    if (number==0) path=path+".kct"; else path=path+".kch";
    if (!common::memory_db) file_not_needed(path);
}


// whether a sector is in the list of sectors with Lee rules
bool in_lsectors(unsigned short test_sector) {
    return (common::lsectors.find(pair<unsigned short,vector<t_index> >(common::global_pn,common::sectors.find(common::global_pn)->second[test_sector]))!=common::lsectors.end());
}

// the number of positive indices in a sector
int positive_index(vector<t_index> v) {int res=0;for (int i=0;i!=v.size();++i) if(v[i]==1) res++;return res;}
// my version of printing an int with leading zeros
string int2string(int i) {
    stringstream ss (stringstream::out);
    if (i<1000) ss<<0;
    if (i<100) ss<<0;
    if (i<10) ss<<0;
    ss<<i;
    return ss.str();
}


void read_from_stream(char** buf, int* buf_size, FILE* stream_from_child) {
    char* pos = *buf;
    int read = 0;
    int rem_size = *buf_size;
    while (true) {
        pos[rem_size-2] = '\r'; // just to check whether it will be overwritten
        char* temp = fgets(pos, rem_size, stream_from_child);
        if (ferror(stream_from_child)) {
            cerr<<"Error reading from stream"<<endl;
            throw 1;
        }
        if (feof(stream_from_child)) return;
        if (pos[rem_size-2] == '\r') return; // we did not overwrite the prelast symbol, so we are done with reading the new line
        // if we are here, this means that the prelast symbol was overwritten
        if (pos[rem_size-2] == '\n') return; // '\n' is the last symbol of what we've been sending
        if (pos[rem_size-2] == '\0') return; // prelast overwritten with end
        *buf_size = (*buf_size)*2;
        *buf = (char*) realloc((void*)*buf,*buf_size);
        read += (rem_size-1);
        rem_size = (*buf_size)-read;
        pos = (*buf)+read;
    }


}


void copy_database(unsigned short number,bool from_storage) {
    string name = int2string(number)+"." + (common::memory_db ? "tmp" : "kch");
    cout<<"Copying file "<<name<<" "<<(from_storage ? "from" : "to") <<" storage"<<endl;
    ifstream  src(((from_storage ? common::cpath : common::path)+name).c_str(), ios::binary);
    ofstream  dst(((from_storage ? common::path : common::cpath)+name).c_str(),   ios::binary);
    dst << src.rdbuf();
    src.close();
    dst.close();
    file_not_needed(common::path+name);
    file_not_needed(common::cpath+name);
}


uint64_t mul_inv(uint64_t a, uint64_t b)
{
	__int128 b0 = b, t, q;
	__int128 x0 = 0, x1 = 1;
	if (b == 1) return 1;
	while (a > 1) {
		q = a / b;
		t = b, b = a % b, a = t;
		t = x0, x0 = x1 - q * x0, x1 = t;
	}
	if (x1 < 0) x1 += b0;
	return x1;
}

string mod(string s, uint64_t b) {
    long long num; // should be signed, but think of overflow?!
    sscanf(s.c_str(),"%lld",&num);
    num = num % (long long)common::prime;
    if (num<0) num += common::prime;
    int pos = s.find('/');
    if (pos!=string::npos) {
        long long denum;
        sscanf(s.c_str()+pos+1,"%lld",&denum);
        denum %= common::prime; // might crash here!!!
        denum = mul_inv(denum,common::prime);
        num *= denum;
        num %= common::prime;
    }
    char res[32];
    sprintf(res,"%lld",num);
    return (string) res;
}

string ReplaceAll(string str, const string& from, const string& to) {
    size_t start_pos = 0;
    while((start_pos = str.find(from, start_pos)) != std::string::npos) {
        str.replace(start_pos, from.length(), to);
        start_pos += to.length(); // Handles case where 'to' is a substring of 'from'
    }
    return str;
}

string ReplaceAllVariables(string str) {
    for (map<string,string>::iterator sitr = common::variable_replacements.begin(); sitr != common::variable_replacements.end();++sitr) {
        str = ReplaceAll(str,sitr->first,sitr->second);
    }
    return str;
}
