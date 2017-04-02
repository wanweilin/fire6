/* parser.cpp by Alexander Smirnov
* This file is a part of the FIRE package
*/


#include "parser.h"


#define _NaN() (double&)*"Implementation dependent";

// folder other paths can use as relative
string folder="";


// the followin is used to invert the ordering matrix. called only during parsing
int gaus_ostatok;
long gaus_deter;
double gaus_minved;
template<int M>
inline static  void  invers(double m[M][M],int N)
{
    int det=1;

    int rn[N],cn[N];
    int j,k;

    for(j=N;j--;)
    rn[j]=cn[j]=j;
    gaus_minved=1e99;
    gaus_deter=1;
    for(gaus_ostatok=N;gaus_ostatok;gaus_ostatok--)
    {  int jved,kved;
        double vved=-1,t;

        // поиск ведущего
        for(j=N;j--;)
        {  if(~rn[j])
            for(k=N;k--;)
            if(~cn[k])
            if(vved<fabs(m[j][k]))
            vved=fabs(m[j][k]),jved=j,kved=k;
        }

        if(gaus_minved>vved)
        gaus_minved=vved;
        gaus_deter*=(long int)m[jved][kved];
        if (abs(gaus_deter)!=1) {cout<<abs(gaus_deter)<<endl;throw 1;}
        if(vved<1e-99)
        {  for(j=N;j--;)
            {  if(~rn[j]) for(k=N;k--;)
                m[j][k]=_NaN();
                if(~cn[j]) for(k=N;k--;)
                m[k][j]=_NaN();
            }
            return;
        }

        int jt=rn[jved],kt=cn[kved];

        // перестановки
        for(j=N;j--;)
        t=m[kt][j],m[kt][j]=m[jved][j],m[jved][j]=t;
        for(j=N;j--;)
        t=m[j][jt],m[j][jt]=m[j][kved],m[j][kved]=t;

        rn[jved]=rn[kt];
        cn[kved]=cn[jt];
        rn[kt]=cn[jt]=-1;

        vved=m[kt][jt];  m[kt][jt]=1;
        for(j=N;j--;)
        {  if(j==kt)
            continue;
            double mul=m[j][jt]/vved;

            m[j][jt]=0;
            for(k=N;k--;)
            m[j][k]-=m[kt][k]*mul;
        }
        for(k=N;k--;)
        m[kt][k]/=vved;
    }
}


/* compares sector priority
* 1) total number of positive entries
* 2) existance of an sbasis
* 3) lsectors - make sectors without Lee symmetries lower
* 4) just some way to compare
*/
bool sector_sort_function(const vector<t_index>& v1,const vector<t_index>& v2)
{


    unsigned int l=v1.size();
    int c=0;

    for (unsigned int i=0;i!=l;++i) {
        c=c+v1[i]-v2[i];
    }
    if(c<0) return(true);
    if(c>0) return(false);


    int l1=0;
    int l2=0;
    if (common::sbases.find(pair<unsigned short,vector<t_index> >(common::global_pn,v1))!=common::sbases.end())
    l1=common::sbases.find(pair<unsigned short,vector<t_index> >(common::global_pn,v1))->second.size();
    if (common::sbases.find(pair<unsigned short,vector<t_index> >(common::global_pn,v2))!=common::sbases.end())
    l2=common::sbases.find(pair<unsigned short,vector<t_index> >(common::global_pn,v2))->second.size();
    if(l1<l2) return false;
    if(l2<l1) return true;



    set<pair<unsigned short,vector<t_index> > >::iterator it1 = common::lsectors.find(pair<unsigned short,vector<t_index> >(common::global_pn,v1));
    set<pair<unsigned short,vector<t_index> > >::iterator it2 = common::lsectors.find(pair<unsigned short,vector<t_index> >(common::global_pn,v2));

    if ((it1==common::lsectors.end()) && (it2!=common::lsectors.end())) return false;
    if ((it2==common::lsectors.end()) && (it1!=common::lsectors.end())) return true;



    for (int i=l-1;i!=-1;--i) {
        c=v1[i]-v2[i];
        if(c<0) return(true);
        if(c>0) return(false);
    }
    return false;
}



// the following functions read an integer, a vector, a double vector or a tripple vector from a string


int s2i(const char* digit, int& result) {
    int sign=1;
    result = 0;
    int move=0;
    //--- Convert each digit char and add into result.
    while ((*(digit+move) >= '0' && *(digit+move) <='9') || *(digit+move) == '-') {
        //cout<<*digit<<endl;
        if (*(digit+move) == '-') sign=-1; else {
            result = (result * 10) + (*(digit+move) - '0');
        }
        move++;

    }
    result=result*sign;
    return move;
}

int s2v(const char* digit, vector<t_index>& result) {
    result.clear();
    int move=0;
    while(*(digit+move)==' ') {move++;}
    if (*(digit+move)!='{') throw 1;
    move++;
    while(*(digit+move)==' ') {move++;}
    while(*digit!='}') {
        int number;
        int move_now=s2i(digit+move,number);
        result.push_back(number);
        {move+=move_now;}

        while(*(digit+move)==' ') {move++;}
        if (*(digit+move)=='}') {move++;break;}
        if (*(digit+move)!=',') {cerr<<"!"<<(string)(digit)<<"!"<<endl;cerr<<endl;throw 1;}
        {move++;}
        while(*(digit+move)==' ') {move++;}
    }
    return move;
}


int s2vv(const char* digit, vector<vector<t_index> >& result) {
    result.clear();

    int move=0;
    while(*(digit+move)==' ') {move++;}
    if (*(digit+move)!='{') throw 1;
    move++;
    if (*(digit+move)=='}') return 2;
    while(*digit!='}') {


        vector<t_index> small;
        int move_now=s2v(digit+move,small);

        result.push_back(small);
        {move+=move_now;}

        while(*(digit+move)==' ') {move++;}
        if (*(digit+move)=='}') {move++;break;}
        if (*(digit+move)!=',') {cerr<<*(digit+move)<<endl;throw 1;}
        {move++;}
        while(*(digit+move)==' ') {move++;}
    }

    return move;
}


int s2vvv(const char* digit, vector<vector<vector<t_index> > >& result) {
    result.clear();
    int move=0;
    while(*(digit+move)==' ') {move++;}
    if (*digit!='{') throw 1;
    move++;
    while(*digit!='}') {
        vector<vector<t_index> > small;
        int move_now=s2vv(digit+move,small);
        result.push_back(small);
        {move+=move_now;}

        while(*(digit+move)==' ') {move++;}
        if (*(digit+move)=='}') {move++;break;}
        if (*(digit+move)!=',') {cerr<<*(digit+move)<<endl;throw 1;}
        {move++;}
        while(*(digit+move)==' ') {move++;}
    }
    return move;
}

COEFF generate_free_coeff_from_string(string cc,unsigned short ssector) {

    for (string::iterator sit=cc.begin();sit!=cc.end();++sit) {
        if (*sit=='[') {cout<<"strange symbol in internal symmetries coefficient"; throw 1;}
        if (*sit==']') {cout<<"strange symbol in internal symmetries coefficient"; throw 1;}
        if (*sit=='x') {cout<<"strange symbol in internal symmetries coefficient"; throw 1;}
    }
    cc.erase(remove(cc.begin(), cc.end(), ' '), cc.end());
    cc = ReplaceAllVariables(cc);

    COEFF c;
    if (common::prime) { // the coefficient is a number but it can be a fraction
        if ((ssector==0) && (!common::receive_from_child)) {
            cc = calc(cc.c_str(),0);
        }
        else calc_wrapper(cc,0);
        long long num,denum;
        sscanf(cc.c_str(),"%lld",&num);
        const char* pos = cc.c_str();
        while ((*pos!='\0') && (*pos!='/')) ++pos;
        if (num<0) num+=common::prime;
        if (*pos == '/') {
            ++pos;
            sscanf(pos,"%lld",&denum);
            denum = mul_inv(denum,common::prime);
            num *= denum;
            num %= common::prime;
        }

        c.n = num;

    }
    else
        c.s = cc;

    return c;
}


// parser of an lbases (Lee rules and symmetries) file
bool add_lbases(const char* c,unsigned short ssector) {
    FILE *file;
    char load_string[1000] = "none";
    string str;
    vector<t_index> v;
    int move;
    int n;
    bool debug=false;

    file = fopen(c,"r");
    if( file == 0 ) {cerr<<(string)c<<endl<<"Invalid lbases filename, exiting"<<endl;return false;}

    while (fgets( load_string, 1000 , file )) {
        for(int j=0;j!=1000;++j) if(load_string[j]=='\r') load_string[j]=' ';
        for(int j=0;j!=1000;++j) if(load_string[j]=='\n') load_string[j]=' ';
        for(int j=0;j!=1000;++j) if(load_string[j]=='\\') load_string[j]=' ';

        str+=load_string;
    }

    const char* it=str.data();
    if(*it!='{') {cout<<"wrong start (should be a pair)"<<endl;throw 1;}
    it++;
    if(*it!='{') {cout<<"wrong start of normal rules (should be a list)"<<endl;throw 1;}
    it++;
    while (*it!='}') {

        if(*it!='{') {cout<<"wrong start of rule (should be a tripple)"<<endl;throw 1;}
        it++;
        if(*it!='{') {cout<<"wrong start of point (should be a pair)"<<endl;throw 1;}
        it++;
        move=s2i(it,n);
        if (debug) {cout<<n<<endl;}
        if (n!=common::global_pn) {cout<<"wrong problem number"<<endl; throw 1;}
        it+=move;
        if(*it!=',') {cout<<"no comma after problem number"<<endl;it--;it--;it--;for (int i=1;i<=20;i++) {cout<<*it;it++;} cout<<endl;throw 1;}
        it++;
        while (*it==' ') it++;
        if(*it!='{') {cout<<"wrong start of sector"<<endl;throw 1;}
        move=s2v(it,v);
        if (debug) {print_vector(v);cout<<endl;}
        it+=move;
        unsigned short sn=sector_number(v);
        if ((sn==0) && (ssector==0)) {
            cout<<"Undefined sector: {"<<n<<", ";
            print_vector(v);
            cout<<"}"<<endl;
            //throw 1;
        }
        if(*it!='}') {cout<<"closing bracket after sector missing"<<endl;throw 1;}
        it++;
        if(*it!=',') {cout<<"no comma after sector"<<endl;throw 1;}
        it++;
        while (*it==' ') it++;
        if(*it!='{') {cout<<"wrong start of conditions"<<endl;throw 1;}
        it++;
        vector<pair<vector<t_index>,pair<short,bool> > > conditions;
        while (*it!='}') {
            pair<short,bool> p2; //free term and condition
            pair<vector<t_index>,pair<short,bool> > p1; //complete condition
            if(*it!='{') {cout<<"wrong start of condition (should be a tripple)"<<endl;throw 1;}
            it++;
            if(*it!='{') {cout<<"wrong start of indicies coefficients list"<<endl;throw 1;}
            move=s2v(it,v);
            if (debug) {print_vector(v);cout<<endl;}
            p1.first=v;
            it+=move;
            if(*it!=',') {cout<<"no comma after indices coefficients"<<endl;throw 1;}
            it++;
            while (*it==' ') it++;
            move=s2i(it,n);
            if (debug) {cout<<n<<endl;}
            p2.first=n;
            it+=move;
            if(*it!=',') {cout<<"no comma after free term"<<endl;throw 1;}
            it++;
            while (*it==' ') it++;
            move=s2i(it,n);
            if (debug) {cout<<n<<endl;}
            if (n==1) p2.second=true;
            else if (n==0) p2.second=false; else {
                cout<<"incorrect condition"<<endl;
                throw 1;
            }
            p1.second=p2;
            conditions.push_back(p1);
            it+=move;
            if(*it!='}') {cout<<"no closing bracket after bool check"<<endl;throw 1;}
            it++;
            if(*it==',') it++;
            while (*it==' ') it++;
        }
        it++;
        if(*it!=',') {cout<<"comma missing after conditions"<<*it<<endl;throw 1;}
        it++;
        while (*it==' ') it++;
        if(*it!='{') {cout<<"wrong start of right side"<<endl;throw 1;}
        it++;
        vector<pair<string,vector<pair<vector<t_index>, short> > > > right;
        while (*it!='}') {
            pair<string,vector<pair<vector<t_index>, short> > > term;
            while (*it==' ') it++;
            if(*it!='{') {cout<<"wrong start of a term (should be a pair)"<<endl;throw 1;}
            it++;
            while (*it==' ') it++;
            if(*it!='"') {cout<<"starting qoute missing for a coefficient"<<endl;throw 1;}
            it++;
            move=0;
            while(*(it+move)!='"') move++;
            char * itw=(char *) it+move;
            *itw='\0';
            if (debug) cout<<'"'<<(string)it<<'"'<<endl;
            term.first=(string)it;
            for (string::iterator sit=term.first.begin();sit!=term.first.end();++sit) {
                if (*sit=='[') *sit='(';
                if (*sit==']') *sit=')';
                if (*sit=='x') *sit='a';
            }
            term.first.erase(remove(term.first.begin(), term.first.end(), ' '), term.first.end());
            term.first = ReplaceAllVariables(term.first);
            //cout<<term.first<<endl;
            // if you ever decide to rewrite lbases with common::prime, uncomment it and have a look at the v2l example
            // the coefficients here are rational functions of multiple a[i]
            it+=move;
            it++;
            while (*it==' ') it++;
            if(*it!=',') {cout<<"no comma after coefficient"<<endl;throw 1;}
            it++;
            while (*it==' ') it++;
            if(*it!='{') {cout<<"wrong start of target indices (should be a list)"<<endl;throw 1;}
            it++;
            vector<pair<vector<t_index>, short> > indices;

            while (*it!='}') {
                pair<vector<t_index>, short> index;
                if(*it!='{') {cout<<"wrong start of index definition (should be a pair)"<<endl;throw 1;}
                it++;
                if(*it!='{') {cout<<"wrong start of index row"<<endl;throw 1;}
                move=s2v(it,v);
                if (debug) {print_vector(v);cout<<endl;}
                index.first=v;
                it+=move;
                if(*it!=',') {cout<<"no comma after index row"<<endl;throw 1;}
                it++;
                while (*it==' ') it++;
                move=s2i(it,n);
                if (debug) {cout<<n<<endl;}
                index.second=n;
                it+=move;
                while (*it==' ') it++;
                if(*it!='}') {cout<<"missing closing bracket after index definition"<<endl;throw 1;}
                it++;
                if(*it==',') it++;
                while (*it==' ') it++;
                indices.push_back(index);
            }
            term.second=indices;
            it++;
            if(*it!='}') {cout<<"missing closing bracket after a term"<<endl;throw 1;}
            it++;
            if(*it==',') it++;
            while (*it==' ') it++;
            right.push_back(term);
        }
        it++;
        if(*it!='}') {cout<<"missing closing bracket after a rule"<<endl;throw 1;}
        it++;
        if(*it==',') it++;
        while (*it==' ') it++;
        if ((sn!=0) && (ssector==sn)) {   // loading it only for our sector
            map<pair<unsigned short,unsigned short>,vector<pair<vector<pair<vector<t_index>,pair<short,bool> > >,vector<pair<string,vector<pair<vector<t_index>, short> > > > > > >::iterator it0=common::lbases.find(pair<unsigned short,unsigned short>(common::global_pn,sn));
            vector<pair<vector<pair<vector<t_index>,pair<short,bool> > >,vector<pair<string,vector<pair<vector<t_index>, short> > > > > > lbasis;
            if (it0!=common::lbases.end()) lbasis=it0->second;
            lbasis.push_back(pair<vector<pair<vector<t_index>,pair<short,bool> > >,vector<pair<string,vector<pair<vector<t_index>, short> > > > >(conditions,right));
            if (it0!=common::lbases.end())
            it0->second=lbasis;
            else
            common::lbases.insert(pair<pair<unsigned short,unsigned short>,vector<pair<vector<pair<vector<t_index>,pair<short,bool> > >,vector<pair<string,vector<pair<vector<t_index>, short> > > > > > >(pair<unsigned short,unsigned short>(common::global_pn,sn),lbasis));
        }
    }


    it++;
    while (*it==' ') it++;
    if(*it!=',') {cout<<"missing comma after normal rules"<<endl;throw 1;}
    it++;


    // here we started the second part


    while (*it==' ') it++;
    if(*it!='{') {cout<<"wrong start of delayed rules (should be a list)"<<endl;throw 1;}
    it++;
    bool debug2=false;
    while (*it!='}') {
        while (*it==' ') it++;
        if(*it!='{') {cout<<"wrong start of a delayed term (should be a tripple)"<<endl;throw 1;}
        it++;
        while (*it==' ') it++;
        vector<t_index> sector;
        int here_pn;
        if(*it!='{') {cout<<"wrong start of a point in delayed rule"<<*it<<endl;throw 1;}
        it++;
        move=s2i(it,here_pn);
        if (debug2) {cout<<here_pn<<endl;}
        if (here_pn!=common::global_pn) {cout<<"wrong problem number"<<endl;throw 1;}
        it+=move;
        while (*it==' ') it++;
        if(*it!=',') {cout<<"missing comma after a problem number in delayed rule"<<endl;throw 1;}
        it++;
        while (*it==' ') it++;
        if(*it!='{') {cout<<"wrong start of a sector"<<*it<<endl;throw 1;}
        move=s2v(it,sector);
        if (debug2) {print_vector(sector);cout<<endl;}
        it+=move;
        while (*it==' ') it++;
        if(*it!='}') {cout<<"missing closing bracket after a sector"<<endl;throw 1;}
        it++;
        while (*it==' ') it++;
        if(*it!=',') {cout<<"missing comma after a point"<<endl;throw 1;}
        it++;
        unsigned short sn=sector_number(sector);
        // print_vector(sector);
        //cout<<endl<<sn<<endl;
        if (((sn==0) || (sn==1) || (sn==common::virtual_sector)) && (ssector==0)) {  // printing only in main thread
            cout<<"Ignoring rule for sector: {"<<common::global_pn<<", ";
            print_vector(sector);
            cout<<"}, reason: ";
            if (sn==0) cout<<"zero sector";
            if (sn==1) cout<<"sector does not exist";
            if (sn==common::virtual_sector) cout<<"global symmetry used";
            cout<<endl;
            //throw 1;
        }
        while (*it==' ') it++;
        vector<t_index> permutation;
        if(*it!='{') {cout<<"wrong start of a permutation"<<*it<<endl;throw 1;}
        move=s2v(it,permutation);
        //  print_vector(permutation);
        if (debug2) {print_vector(permutation);cout<<endl;}
        it+=move;
        while (*it==' ') it++;
        if(*it!=',') {cout<<"missing comma after a permutation"<<endl;throw 1;}
        it++;
        while (*it==' ') it++;
        if(*it!='{') {cout<<"wrong start of product (should be a list)"<<*it<<endl;throw 1;}
        it++;
        pair<vector<t_index>,vector<pair<vector<pair<COEFF,point_fast > >,t_index> > > right;
        right.first=permutation;
        while (*it!='}') { //product
            pair<vector<pair<COEFF,point_fast > >,t_index> pterm;
            while (*it==' ') it++;
            if(*it!='{') {cout<<"wrong start of a product term (should be a pair)"<<endl;throw 1;}
            it++;
            while (*it==' ') it++;
            if(*it!='{') {cout<<"wrong start of a sum (should be a list)"<<endl;throw 1;}
            it++;
            while (*it!='}') {  //sum
                pair<COEFF,point_fast > term;
                while (*it==' ') it++;
                if(*it!='{') {cout<<"wrong start of a sum term (should be a pair)"<<endl;throw 1;}
                it++;
                while (*it==' ') it++;
                if(*it!='"') {cout<<"starting qoute missing for a coefficient"<<*it<<endl;throw 1;}
                it++;
                move=0;
                while(*(it+move)!='"') move++;
                char * itw=(char *) it+move;
                *itw='\0';
                if (debug2) cout<<'"'<<(string)it<<'"'<<endl;

                string cc = (string) it;

                term.first = generate_free_coeff_from_string(cc,ssector);


                it+=move;
                it++;
                while (*it==' ') it++;
                if(*it!=',') {cout<<"no comma after coefficient"<<endl;throw 1;}
                it++;
                while (*it==' ') it++;
                if(*it!='{') {cout<<"wrong start of a sum term indices (should be a list)"<<endl;throw 1;}
                vector<t_index> tempv;
                move=s2v(it,tempv);
                term.second = point_fast(tempv);

                if (debug2) {print_vector(tempv);cout<<endl;}
                it+=move;
                while (*it==' ') it++;
                if(*it!='}') {cout<<"wrong end of a sum term (should be a pair)"<<endl;throw 1;}
                it++;
                while (*it==' ') it++;
                if (*it==',') it++;
                while (*it==' ') it++;
                pterm.first.push_back(term);
            }
            it++;
            while (*it==' ') it++;
            if(*it!=',') {cout<<"comma missing after sum"<<endl;throw 1;}
            it++;
            int n;
            while (*it==' ') it++;
            move=s2i(it,n);
            if (debug2) {cout<<n<<endl;}
            pterm.second=n;
            it+=move;
            while (*it==' ') it++;
            if(*it!='}') {cout<<"missing closing bracket after product term"<<endl;throw 1;}
            it++;
            while (*it==' ') it++;
            if (*it==',') it++;
            while (*it==' ') it++;
            right.second.push_back(pterm);
        }
        if ((sn!=0) && (sn!=1) && (sn!=common::virtual_sector) && (ssector==sn)){  // loading only our sector
            map<pair<unsigned short,unsigned short>,pair<vector<t_index>,vector<pair<vector<pair<COEFF,point_fast > >,t_index> > > >::iterator it0=point::dbases.find(pair<unsigned short,unsigned short>(common::global_pn,sn));
            if (it0!=point::dbases.end()) {
                cout<<"Repeated delayed rule!!!";
                throw 1;
            }
            point::dbases.insert(pair<pair<unsigned short,unsigned short>,pair<vector<t_index>,vector<pair<vector<pair<COEFF,point_fast > >,t_index> > > >(pair<unsigned short,unsigned short>(common::global_pn,sn),right));
        }
        it++;
        while (*it==' ') it++;
        if(*it!='}') {cout<<"missing closing bracket after delayed rule"<<endl;throw 1;}
        it++;
        while (*it==' ') it++;
        if (*it==',') it++;
        while (*it==' ') it++;
        // cout<<*it<<*(it+1)<<*(it+2)<<endl;
    }
    it++;

    if(*it!='}') { // old files had only 2 members
        int internal_count = 0;
        if (*it!=',') {cout<<"wrong end"<<endl;throw 1;}
        it++;
        while (*it==' ') it++;
        if(*it!='{') {cout<<"wrong start of symmetry rules (should be a list)"<<endl;throw 1;}
        it++;
        bool debug2=false;
        while (*it!='}') {
            while (*it==' ') it++;
            if(*it!='{') {cout<<"wrong start of a symmetry term (should be a tripple)"<<endl;throw 1;}
            it++;
            while (*it==' ') it++;
            vector<t_index> sector;
            int here_pn;
            if(*it!='{') {cout<<"wrong start of a point in symmetry rule"<<*it<<endl;throw 1;}
            it++;
            move=s2i(it,here_pn);
            if (debug2) {cout<<here_pn<<endl;}
            if (here_pn!=common::global_pn) {cout<<"wrong problem number"<<endl;throw 1;}
            it+=move;
            while (*it==' ') it++;
            if(*it!=',') {cout<<"missing comma after a problem number in symmetry rule"<<endl;throw 1;}
            it++;
            while (*it==' ') it++;
            if(*it!='{') {cout<<"wrong start of a sector"<<*it<<endl;throw 1;}
            move=s2v(it,sector);
            if (debug2) {print_vector(sector);cout<<endl;}
            it+=move;
            while (*it==' ') it++;
            if(*it!='}') {cout<<"missing closing bracket after a sector"<<endl;throw 1;}
            it++;
            while (*it==' ') it++;
            if(*it!=',') {cout<<"missing comma after a point"<<endl;throw 1;}
            it++;
            unsigned short sn=sector_number(sector);
            // print_vector(sector);
            //cout<<endl<<sn<<endl;
            if (((sn==0) || (sn==1) || (sn==common::virtual_sector)) && (ssector==0)) {  // printing only in main thread
                cout<<"Ignoring rule for sector: {"<<common::global_pn<<", ";
                print_vector(sector);
                cout<<"}, reason: ";
                if (sn==0) cout<<"zero sector";
                if (sn==1) cout<<"sector does not exist";
                if (sn==common::virtual_sector) cout<<"global symmetry used";
                cout<<endl;
                //throw 1;
            }
            while (*it==' ') it++;
            vector<t_index> permutation;
            if(*it!='{') {cout<<"wrong start of a permutation"<<*it<<endl;throw 1;}
            move=s2v(it,permutation);
            //  print_vector(permutation);
            if (debug2) {print_vector(permutation);cout<<endl;}
            it+=move;
            while (*it==' ') it++;
            if(*it!=',') {cout<<"missing comma after a permutation"<<endl;throw 1;}
            it++;
            while (*it==' ') it++;
            if(*it!='{') {cout<<"wrong start of product (should be a list)"<<*it<<endl;throw 1;}
            it++;
            pair<vector<t_index>,vector<pair<vector<pair<COEFF,point_fast > >,t_index> > > right;
            right.first=permutation;
            while (*it!='}') { //product
                pair<vector<pair<COEFF,point_fast > >,t_index> pterm;
                while (*it==' ') it++;
                if(*it!='{') {cout<<"wrong start of a product term (should be a pair)"<<endl;throw 1;}
                it++;
                while (*it==' ') it++;
                if(*it!='{') {cout<<"wrong start of a sum (should be a list)"<<endl;throw 1;}
                it++;
                while (*it!='}') {  //sum
                    pair<COEFF,point_fast > term;
                    while (*it==' ') it++;
                    if(*it!='{') {cout<<"wrong start of a sum term (should be a pair)"<<endl;throw 1;}
                    it++;
                    while (*it==' ') it++;
                    if(*it!='"') {cout<<"starting qoute missing for a coefficient"<<*it<<endl;throw 1;}
                    it++;
                    move=0;
                    while(*(it+move)!='"') move++;
                    char * itw=(char *) it+move;
                    *itw='\0';
                    if (debug2) cout<<'"'<<(string)it<<'"'<<endl;
                    string cc = (string) it;

                    term.first = generate_free_coeff_from_string(cc,ssector);

                    it+=move;
                    it++;
                    while (*it==' ') it++;
                    if(*it!=',') {cout<<"no comma after coefficient"<<endl;throw 1;}
                    it++;
                    while (*it==' ') it++;
                    if(*it!='{') {cout<<"wrong start of a sum term indices (should be a list)"<<endl;throw 1;}
                    vector<t_index> tempv;
                    move=s2v(it,tempv);
                    term.second = point_fast(tempv);
                    if (debug2) {print_vector(tempv);cout<<endl;}
                    it+=move;
                    while (*it==' ') it++;
                    if(*it!='}') {cout<<"wrong end of a sum term (should be a pair)"<<endl;throw 1;}
                    it++;
                    while (*it==' ') it++;
                    if (*it==',') it++;
                    while (*it==' ') it++;
                    pterm.first.push_back(term);
                }
                it++;
                while (*it==' ') it++;
                if(*it!=',') {cout<<"comma missing after sum"<<endl;throw 1;}
                it++;
                int n;
                while (*it==' ') it++;
                move=s2i(it,n);
                if (debug2) {cout<<n<<endl;}
                pterm.second=n;
                it+=move;
                while (*it==' ') it++;
                if(*it!='}') {cout<<"missing closing bracket after product term"<<endl;throw 1;}
                it++;
                while (*it==' ') it++;
                if (*it==',') it++;
                while (*it==' ') it++;
                right.second.push_back(pterm);
            }

            // loading only our sector

            if ((sn!=0) && (sn!=1) && (sn!=common::virtual_sector) && (ssector==sn)){
                map<pair<unsigned short,unsigned short>,vector<pair<vector<t_index>,vector<pair<vector<pair<COEFF,point_fast > >,t_index> > > > >::iterator it0=point::ibases.find(pair<unsigned short,unsigned short>(common::global_pn,sn));

                vector<pair<vector<t_index>,vector<pair<vector<pair<COEFF,point_fast > >,t_index> > > > irules;
                if (it0!=point::ibases.end()) {
                    irules = it0->second;
                }
                irules.push_back(right);
                ++internal_count;

                if (it0!=point::ibases.end()) {
                    it0->second = irules;
                } else {
                    point::ibases.insert(pair<pair<unsigned short,unsigned short>,vector<pair<vector<t_index>,vector<pair<vector<pair<COEFF,point_fast > >,t_index> > > > >
                        (pair<unsigned short,unsigned short>(common::global_pn,sn),irules)
                    );
                }
            }

            it++;
            while (*it==' ') it++;
            if(*it!='}') {cout<<"missing closing bracket after delayed rule"<<endl;throw 1;}
            it++;
            while (*it==' ') it++;
            if (*it==',') it++;
            while (*it==' ') it++;
            // cout<<*it<<*(it+1)<<*(it+2)<<endl;
        }
        it++;
        if (internal_count) cout<<"Found "<<internal_count<<" internal symmetries for sector "<<ssector<<endl;

    }

    if (*it!='}') {cout<<"missing final closing bracket"<<endl;throw 1;}



    fclose(file);
    return true;
}





// parser of rules (master integral mappings)
bool add_rules(const char* c, unsigned short sector) {
    FILE *file;
    char load_string[1000] = "none";
    string str;
    string str_p;
    size_t found;

    int n,m;
    file = fopen(c,"r");
    if( file == 0 ) {cerr<<(string)c<<endl<<"Invalid rules filename, exiting"<<endl;return false;}

    str="";



    set<point> masters;	 // used only here for output

    int rule_counter=0;

    while (fgets( load_string, 1000 , file )) {
        for(int j=0;j!=1000;++j) if(load_string[j]=='\r') load_string[j]='\n';


        if (load_string[1]=='\n' || load_string[0]=='\n') {
            string::iterator it;

            for (it=str.begin();it<str.end();it++)
            if (*it=='\n') *it=' ';


            int n,n2;
            rule_counter++;
            int found=str.find("G");
            str=str.substr(found+2);
            int move=s2i(str.data(),n);

            str=str.substr(move+2);
            vector<t_index> v;
            s2v(str.data(),v);
            found=str.find("->");
            str=str.substr(found+2);

            char kbuf[MAX_IND+2];



            // left-hand side of the rule
            point::preferred.insert(v);
            point::preferred_fast.insert(point_fast(v));

            point p=point_reference(v);
            if ((p==point()) && (sector == 0)) {
                cout<<"Attempt to create a rule for {"<<n<<", ";
                print_vector(v);
                cout<<"} ignored"<<endl;
                rule_counter--;
                continue;
            }

            if ((p.s_number()==1) && (sector == 0)) {
                cout<<"Attempt to create a rule for {"<<n<<", ";
                print_vector(v);
                cout<<"} ignored"<<endl;
                rule_counter--;
                continue;
            }



            vector<pair<point,string> > mon;

            if (str.find("{")<str.find("G")) { //"}"
            str=str.substr(str.find("{")+1); //"}"
        }

        while (str.find("G")!=string::npos) {
            while ((str[0]==' ') || (str[0]=='{') || (str[0]=='}') || (str[0]==',')) str=str.substr(1);
            found=str.find("G");
            string current_coeff;
            if (found==0) current_coeff="1"; else current_coeff=str.substr(0,found);
            if (current_coeff.find(',')!=string::npos) current_coeff=current_coeff.substr(0,current_coeff.find(','));
            current_coeff = ReplaceAllVariables(current_coeff);


            str=str.substr(found+2);
            move=s2i(str.data(),n2);
            str=str.substr(move+2);
            vector<t_index> v2;
            move=s2v(str.data(),v2);
            str=str.substr(move+2);

            // right-hand side
            point::preferred.insert(v2);
            point::preferred_fast.insert(point_fast(v2));

            // reading is done, preferred is set, that's all we need for other sectors

            if (sector == 0) {
                point p2=point_reference(v2);
                if (masters.find(p2)==masters.end()) {
                    masters.insert(p2);
                    cout<<"New master integral: "<<(p2)<<endl;
                }
                v2.insert(v2.begin(),1); // moving to front for sector_fast to work properly. sector1 will always one bit higher
                //v2.push_back(1);

                // special point in sector 1
                point::preferred.insert(v2);
                point::preferred_fast.insert(point_fast(v2));
                point p3=point_reference(v2);
                vector<point>mr1;
                mr1.push_back(p3);
                mr1.push_back(p2);
                string coeff="1|"+common::minus_one+"|";
                open_database(common::points+p2.s_number(),common::msiz,p2.s_number(),false);
                p_set(p2,coeff,mr1,254);  // the rule right-hand sides are absolutely needed
                close_database(common::points+p2.s_number(),p2.s_number());

                mon.push_back(pair<point,string> (p3,current_coeff));
            }




        }

        if (sector==0) {

            // no need to write entry for the rule for other sectors

            sort(mon.begin(),mon.end(),Sort6);


            vector<point>mr1;
            string coeff="";



            for(vector<pair<point,string> >::iterator read=mon.begin();read!=mon.end();++read) {
                string coeff2 = "";
                coeff2+=read->second;
                vector<pair<point,string> >::iterator read2=read;
                read2++;
                while ((read2!=mon.end()) && (read2->first==read->first)) {
                    coeff2+="+("+read2->second+")";
                    read2++;
                }
                read2--;
                read=read2;
                if ((sector==0) && (!common::receive_from_child)) {
                    coeff2.erase(std::remove(coeff2.begin(), coeff2.end(), ' '), coeff2.end());
                    coeff2 = calc(coeff2.c_str(),0);
                }
                else calc_wrapper(coeff2,0);
                if (common::prime) {
                    coeff2 = mod(coeff2,common::prime);
                }
                if (!(coeff2=="0")) {
                    coeff+=coeff2;
                    coeff+="|";
                    mr1.push_back(read->first);
                }
            }
            mr1.push_back(p);
            coeff=coeff+common::minus_one+"|";


            open_database(common::points+p.s_number(),common::msiz,p.s_number(),false);
            p_set(p,coeff,mr1,254);  // the left rule side is not really needed... but should not hurt
            close_database(common::points+p.s_number(),p.s_number());
        }


        str="";
    } else {str+=load_string;
        if (str==string("Null\n")) str=string("");}



    }
    if (sector == 0) cout<<"Loaded "<<rule_counter<<" rules."<<endl;
    fclose(file);

    return true;
}









// parser of start or sbases file
bool add_problem(const unsigned short i,const char* cc,unsigned short sector) {

    //cout<<"Parsing sector "<<sector<<endl;

    common::global_pn=i;

    int positive=0;
    int positive_start=1;
    int move=0;
    if (*cc=='|') {
        move=s2i(cc+1,positive)+1;
        if (*(cc+move)==',') {
            positive_start=positive;
            positive=0;
            move+=(s2i(cc+move+1,positive)+2);
        } else if (*(cc+move)=='|') {
            move++;
        } else {
            cerr<<"Incorect problem syntax"<<endl;
            throw 1;
        }
    }
    const char* c;
    string tmp;
    if (*cc=='/') c = cc; else {
        tmp = folder+(string)(cc+move);
        c = tmp.c_str();
    }
    //

    FILE *file;
    char load_string[1000] = "none";
    string str;
    string str_p;
    size_t found;

    int n,m;
    file = fopen(c,"r");
    if( file == 0 ) {cerr<<(string)c<<endl<<"Invalid problem filename, exiting"<<endl;return false;}

    str="";

    vector<string> is;
    vector<vector<vector<t_index> > > im;
    vector<vector<vector<t_index> > > local_symmetries;
    map<vector<t_index>,vector<string> > iis;
    map<vector<t_index>,vector<vector<vector<t_index> > > > iim;
    map<vector<t_index>,vector<vector<t_index> > > iih;
    map<vector<t_index>,vector<vector<vector<t_index> > > > iia;
    map<vector<t_index>,vector<vector<vector<t_index> > > > iiu;



    int dimension;
    while (fgets( load_string, 1000 , file )) {
        for(int j=0;j!=1000;++j) if(load_string[j]=='\r') load_string[j]='\n';
        if (load_string[1]=='\n' || load_string[0]=='\n') {
            string::iterator it;
            for (it=str.begin();it<str.end();it++)
            if (*it=='\n') *it=' ';


            found=str.find("ExampleDimension");
            if (found!=string::npos) {

                found=str.find("=");
                str=str.substr(found+2);
                s2i(str.data(),n);
                dimension=n;
                if (positive==0) positive=dimension;

                vector<vector<t_index> > all=all_sectors(n,positive,positive_start);

                common::orderings_fast = (t_index *) malloc(sizeof(t_index) * MAX_IND * MAX_IND * (1<<(n)));

                for(vector<vector<t_index> >::iterator ii=all.begin();ii!=all.end();ii++) {
                    make_ordering(common::orderings_fast + sector_fast(*ii)*MAX_IND*MAX_IND,*ii);
                };

                common::sector_numbers_fast = (unsigned short*) malloc(sizeof(unsigned short) * (1<<(n+1)));

                // for fast getting sector numbers
                // we fill it with zeros now, and the high part with 1 (sector 1 everywhere for longer points)
                for (uint32_t i=0;i!=(1<<(n+1));++i) {
                    common::sector_numbers_fast[i] = (i>>n);
                }
            }
            found=str.find("SBasis0L");
            if (found!=string::npos) {
                if (sector>0) {
                    found=str.find("=");
                    str=str.substr(found+2);
                    s2i(str.data(),n);
                    for (unsigned int ii=0;ii<n;++ii) {
                        is.push_back("");
                        im.push_back(vector<vector<t_index> >());
                    }
                }
            }
            found=str.find("SBasisR");
            if (found!=string::npos) {
                found=str.find("True");
                if (found!=string::npos) {
                    found=str.find(",");
                    str_p=str.substr(found+2);
                    vector<t_index> v;
                    s2v(str_p.data(),v);

                    common::sector_numbers.insert(pair<pair<unsigned short,vector<t_index> >,unsigned short>(pair<unsigned short,vector<t_index> >(i,v),0));
                    common::sector_numbers_fast[sector_fast(v)] = 0; // probably non needed, it should be already 0

                }
            }
            found=str.find("SBasis0C");
            if (found!=string::npos) {
                if (sector>0) {
                    found=str.find(",");
                    str=str.substr(found+2);
                    s2i(str.data(),m);

                    found=str.find(",");
                    str=str.substr(found+3);
                    found=str.find("]");
                    str_p=str.substr(0,found-1);
                    str=str.substr(found+4);
                    vector<t_index> v;
                    while(found!=string::npos) {
                        s2i(str_p.data(),n);
                        v.push_back(n);
                        found=str_p.find(",");
                        str_p=str_p.substr(found+2);
                        while(str_p[0]==' ') str_p=str_p.substr(1,str_p.size()-1);
                    }

                    for (it=str.begin();it<str.end();it++) {
                        if (*it=='/') {
                            cout<<"division in coefficient !!!";
                            throw 0;
                        }
                        if (*it=='[') *it='(';
                        if (*it==']') *it=')';
                    }
                    str = ReplaceAllVariables(str);
                    is[m-1]+=(str+"|");
                    im[m-1].push_back(v);
                }
            }
            found=str.find("SBasisS");
            if (found!=string::npos) {
                found=str.find("{"); //"}"
                str=str.substr(found);
                s2vvv(str.data(),local_symmetries);
            }

            found=str.find("SBasisN");
            if (found!=string::npos) {
                found=str.find(",");
                str=str.substr(found+2);
                vector<t_index> sec;
                int move=s2v(str.data(),sec);
                common::lsectors.insert(pair<unsigned short,vector<t_index> >(i,sec));
            }


            found=str.find("SBasisO");
            if (found!=string::npos) {
                if (sector>0) {
                    found=str.find(",");
                    str=str.substr(found+2);
                    vector<t_index> sec;

                    int move=s2v(str.data(),sec);

                    found=str.find("{",move); //"}"
                    str=str.substr(found);

                    vector<vector<t_index> > ord;
                    s2vv(str.data(),ord);

                    map<vector<t_index>,vector<vector<t_index> > >::iterator itr2=iih.find(sec);
                    if (itr2!=iih.end()) {
                        t_index* mat = common::orderings_fast + sector_fast(sec)*MAX_IND*MAX_IND;
                        int row = 0;
                        for (vector<vector<t_index> >::iterator itr_row = ord.begin();itr_row != ord.end(); ++itr_row,++row) {
                            // now we stopped using vectors, moving to arrays, it's much faster
                            // and array of vectors leads to crashes
                            int column = 0;
                            for (vector<t_index>::iterator itr_column = itr_row->begin();itr_column != itr_row->end(); ++itr_column,++column) {
                                mat[row*MAX_IND+column] = *itr_column;
                            }
                        }
                    }
                }
            }


            found=str.find("SBasisL");
            if (found!=string::npos) {
                if (sector>0) {
                    found=str.find(",");
                    str=str.substr(found+2);
                    vector<t_index> sec;
                    s2v(str.data(),sec);

                    found=str.find("=");
                    str=str.substr(found+2);
                    move=0;
                    while(str[move]==' ') move++;
                    str=str.substr(move);
                    s2i(str.data(),n);

                    vector<string> is1;
                    vector<vector<vector<t_index> > > im1;
                    vector<vector<t_index> > ih1;
                    vector<vector<vector<t_index> > > ia1;
                    vector<vector<vector<t_index> > > iu1;
                    for (unsigned int ii=0;ii<n;++ii) {
                        is1.push_back("");
                        im1.push_back(vector<vector<t_index> >());
                        ih1.push_back(vector<t_index>());
                        ia1.push_back(vector<vector<t_index> >());
                        iu1.push_back(vector<vector<t_index> >());
                    }

                    iis.insert(pair<vector<t_index>,vector<string> >(sec,is1));
                    iim.insert(pair<vector<t_index>,vector<vector<vector<t_index > > > >(sec,im1));
                    iih.insert(pair<vector<t_index>,vector<vector<t_index> > >(sec,ih1));
                    iia.insert(pair<vector<t_index>,vector<vector<vector<t_index> > > >(sec,ia1));
                    iiu.insert(pair<vector<t_index>,vector<vector<vector<t_index> > > >(sec,iu1));
                }
            }
            found=str.find("SBasisD");
            if (found!=string::npos) {
                if (sector>0) {
                    found=str.find(",");
                    str=str.substr(found+2);
                    vector<t_index> sec;
                    int move=s2v(str.data(),sec);
                    str=str.substr(move);
                    found=str.find(",");
                    str=str.substr(found+2);
                    move=0;
                    while(str[move]==' ') move++;
                    str=str.substr(move);
                    s2i(str.data(),m);
                    found=str.find("]");
                    str_p=str.substr(0,found-1);
                    str=str.substr(str.find("{",found)+1); //"}"
                    if (str[0]!='}') {
                        vector<t_index> v;
                        s2v(str.data(),v);

                        {
                            map<vector<t_index>,vector<vector<t_index> > >::iterator itr=iih.find(sec);
                            if (itr!=iih.end())

                            (itr->second)[m-1]=v;
                        }
                    }
                }
            }
            found=str.find("SBasisA");
            if (found!=string::npos) {
                if (sector>0) { // also groebner approach
                    found=str.find(",");
                    str=str.substr(found+2);
                    vector<t_index> sec;
                    int move=s2v(str.data(),sec);
                    str=str.substr(move);
                    found=str.find(",");
                    str=str.substr(found+2);
                    move=0;
                    while(str[move]==' ') move++;
                    str=str.substr(move);
                    s2i(str.data(),m);
                    found=str.find("]");
                    str_p=str.substr(0,found-1);
                    str=str.substr(found+4);
                    vector<vector<t_index> > v;
                    s2vv(str.data(),v);

                    {
                        map<vector<t_index>,vector<vector<vector<t_index> > > >::iterator itr=iia.find(sec);
                        if (itr!=iia.end())
                        (itr->second)[m-1]=v;
                    }
                }
            }
            found=str.find("SBasisH");
            if (found!=string::npos) {
                if (sector>0) { // also groebner approach
                    found=str.find(",");
                    str=str.substr(found+2);
                    vector<t_index> sec;
                    int move=s2v(str.data(),sec);
                    str=str.substr(move);
                    found=str.find(",");
                    str=str.substr(found+2);
                    move=0;
                    while(str[move]==' ') move++;
                    str=str.substr(move);
                    s2i(str.data(),m);
                    found=str.find("]");
                    str_p=str.substr(0,found-1);
                    str=str.substr(found+5);
                    if (str[0]!='r') {

                        vector<vector<t_index> > vv;
                        vector<t_index> v;
                        int move=s2v(str.data(),v);
                        vv.push_back(v);
                        str=str.substr(str.find("{",move+1)); //"}"
                        move=s2v(str.data(),v);
                        vv.push_back(v);
                        str=str.substr(move+1);
                        move=0;
                        while(str[move]==' ') move++;
                        str=str.substr(move);
                        int shift;
                        s2i(str.data(),shift);

                        for(int k=0;k!=vv[0].size();++k) vv[0][k]=vv[0][k]+(shift*vv[1][k]);



                        {
                            map<vector<t_index>,vector<vector<vector<t_index> > > >::iterator itr=iiu.find(sec);
                            if (itr!=iiu.end())
                            (itr->second)[m-1]=vv;
                        }
                    }
                }
            }
            found=str.find("SBasisC");
            if (found!=string::npos) {
                if (sector>0) {
                    found=str.find(",");
                    str=str.substr(found+2);
                    vector<t_index> sec;
                    int move=s2v(str.data(),sec);
                    str=str.substr(move);
                    found=str.find(",");
                    str=str.substr(found+2);
                    move=0;
                    while(str[move]==' ') move++;
                    str=str.substr(move);
                    s2i(str.data(),m);

                    found=str.find(",");
                    str=str.substr(found+2);
                    vector<t_index> v;
                    move=s2v(str.data(),v);

                    found=str.find("]");

                    str=str.substr(found+4);


                    for (it=str.begin();it<str.end();it++) {
                        if (*it=='[') *it='(';
                        if (*it==']') *it=')';
                    }

                    str = ReplaceAllVariables(str);

                    {
                        map<vector<t_index>,vector<string> >::iterator itr=iis.find(sec);
                        if (itr!=iis.end())
                        (itr->second)[m-1]+=(str+"|");
                    }
                    {
                        map<vector<t_index>,vector<vector<vector<t_index > > > >::iterator itr=iim.find(sec);
                        if (itr!=iim.end())
                        (itr->second)[m-1].push_back(v);
                    }
                }
            }


            str="";
        } else {str+=load_string;
            if (str==string("Null\n")) str=string("");
        }
    }




    vector<pair<string,vector<vector<t_index> > > >  ibps;
    for (unsigned int ii=0;ii<is.size();++ii) ibps.push_back(pair<string,vector<vector<t_index> > >(is[ii],im[ii]));
    for (map<vector<t_index>,vector<string> >::iterator itr=iis.begin();itr!=iis.end();++itr) {
        map<vector<t_index>,vector<vector<vector<t_index> > > >::iterator itr2=iim.find(itr->first);
        map<vector<t_index>,vector<vector<t_index> > >::iterator itr3=iih.find(itr->first);
        map<vector<t_index>,vector<vector<vector<t_index> > > >::iterator itr4=iia.find(itr->first);
        map<vector<t_index>,vector<vector<vector<t_index> > > >::iterator itr5=iiu.find(itr->first);

        vector<pair<pair<pair<string,vector<vector<t_index> > > ,vector<vector<t_index> > >,pair<vector<t_index>,vector<vector<t_index> > > > > sector_sbases;
        for (unsigned int ii=0;ii<itr->second.size();++ii) {



            pair<string,vector<vector<t_index> > > pr((itr->second)[ii],(itr2->second)[ii]);

            sector_sbases.push_back(pair<pair<pair<string,vector<vector<t_index> > > ,vector<vector<t_index> > >,pair<vector<t_index>,vector<vector<t_index> > > >
                (pair<pair<string,vector<vector<t_index> > > ,vector<vector<t_index> > >(pr,(itr5->second)[ii]),
                pair<vector<t_index>,vector<vector<t_index> > >((itr3->second)[ii],(itr4->second)[ii]))
            );
        }
        common::sbases.insert(pair<pair<unsigned short,vector<t_index> >,
            vector<pair<
            pair<pair<string,vector<vector<t_index> > > ,vector<vector<t_index> > >,
            pair<vector<t_index>,vector<vector<t_index> > >
            > >
            >
            (pair<unsigned short,vector<t_index> >(i,itr->first),sector_sbases)
        );

    }

    common::ibps.insert(pair<unsigned short,vector<pair<string,vector<vector<t_index> > > > >(i,ibps));

    vector<t_index> uuuu;
    uuuu.push_back(positive);
    for (vector<vector<vector<t_index> > >::iterator itr=local_symmetries.begin();itr!=local_symmetries.end();++itr) itr->push_back(uuuu);

    common::symmetries.insert(pair<unsigned short,vector<vector<vector<t_index> > > >(i,local_symmetries));

    vector<vector<t_index> > all0=all_sectors(dimension,positive,positive_start);
    vector<vector<t_index> > all;
    all.reserve(all0.size());

    for(vector<vector<t_index> >::iterator ii=all0.begin();ii!=all0.end();ii++) {
        if (common::sector_numbers.find(pair<unsigned short,vector<t_index> >(common::global_pn,*ii))==common::sector_numbers.end()) all.push_back(*ii);
        //non-zero sectors
        // we will enumerate lates, so not changing sector_numbers_fast
    }

    std::sort(all.begin(),all.end(),sector_sort_function);
    unsigned int j=2;


    vector<vector<t_index> > local_sectors;
    local_sectors.push_back(vector<t_index>());
    local_sectors.push_back(vector<t_index>());

    for(vector<vector<t_index> >::iterator ii=all.begin();ii!=all.end();ii++) {
        // we do net enumerate sectors with level 16+
        if (positive_index(*ii)<=15) {
            vector<vector<t_index> > orbit;
            Orbit(*ii,orbit,local_symmetries);
            vector<t_index>* lowest=&(*orbit.begin());
            vector<vector<t_index> >::iterator itr=orbit.begin();
            itr++;
            while (itr!=orbit.end()) {
                if (sector_sort_function(*itr,*lowest)) lowest=&(*itr);
                itr++;
            }

            if (common::sector_numbers.find(pair<unsigned short,vector<t_index> >(i,*lowest))==common::sector_numbers.end()) {
                common::sector_numbers.insert(pair<pair<unsigned short,vector<t_index> >,unsigned short>(pair<unsigned short,vector<t_index> >(i,*lowest),j));
                common::sector_numbers_fast[sector_fast(*lowest)] = j;
                local_sectors.push_back(*lowest);
                if (positive_index(*lowest)>common::abs_max_level) common::abs_max_level=positive_index(*lowest);
                if (positive_index(*lowest)<common::abs_min_level) common::abs_min_level=positive_index(*lowest);

                ++j;
                if (j==MAX_SECTORS-1) {cerr<<"Too many non-zero sectors!";return false;}
            }

        }
    };

    common::virtual_sector=j;

    vector<t_index> *v;
    for(vector<vector<t_index> >::iterator ii=all.begin();ii!=all.end();ii++) {
        // we do net enumerate sectors with level 16+
        if (positive_index(*ii)<=15) {
            if (common::sector_numbers.find(pair<unsigned short,vector<t_index> >(i,*ii))==common::sector_numbers.end()) {
                common::sector_numbers.insert(pair<pair<unsigned short,vector<t_index> >,unsigned short>(pair<unsigned short,vector<t_index> >(i,*ii),common::virtual_sector));
                v=&(*ii);
                common::sector_numbers_fast[sector_fast(*ii)] = common::virtual_sector;

                // all sectors in higher symmetry orbits are marked as common::virtual_sector for faster comparing
            }
        }
    }

    //virtual
    if (all.size()>0) v=&(*all.rbegin()); else v=&(*all0.rbegin());

    local_sectors.push_back(*v);



    common::abs_max_sector=j-1;
    if (common::abs_min_level==0) {
        cout<<"Non-zero zero sector";
        throw 1;
    }


    common::sectors.insert(pair<unsigned short,vector<vector<t_index> > >(i,local_sectors) );


    // invert orderings
    //for (map<pair<unsigned short,vector<t_index> >,vector<vector<t_index> > >::iterator itr=common::orderings.begin();itr!=common::orderings.end();++itr)

    for (map<pair<unsigned short,vector<t_index> >,unsigned short>::iterator itr = common::sector_numbers.begin(); itr != common::sector_numbers.end(); ++itr) {
        if (itr->first.first==i) {
            int sn=itr->second;
            if (sn!=0) {
                double matrix[MAX_IND][MAX_IND];
                for (int ii=0;ii!=dimension;++ii) for (int jj=0;jj!=dimension;++jj) matrix[ii][jj]= (common::orderings_fast[sector_fast(itr->first.second)*MAX_IND*MAX_IND + ii*MAX_IND + jj  ]    );

                invers(matrix,dimension);

                vector<vector<t_index> > iord;
                for (int ii=0;ii!=dimension;++ii) {
                    vector<t_index> temp;
                    for (int jj=0;jj!=dimension;++jj) {
                        if ((double)(t_index)matrix[ii][jj]!=matrix[ii][jj]) {cout<<"bad inverse"<<endl;throw 1;}
                        temp.push_back((t_index)matrix[ii][jj]);

                    }
                    iord.push_back(temp);

                }
                common::iorderings.insert(pair<pair<unsigned short,unsigned short>,vector<vector<t_index> > >(pair<unsigned short,unsigned short>(itr->first.first,sn),iord));

            }
        }
    }




    fclose(file);



    return true;

}

// advanced recursive mkdir
int mkpath(std::string s,mode_t mode)
{
    size_t pre=0,pos;
    std::string dir;
    int mdret;

    if(s[s.size()-1]!='/'){
        // force trailing / so we can handle everything in loop
        s+='/';
    }

    while((pos=s.find_first_of('/',pre))!=std::string::npos){
        dir=s.substr(0,pos++);
        pre=pos;
        if(dir.size()==0) continue; // if leading / first time is 0 length
        if((mdret=mkdir(dir.c_str(),mode)) && errno!=EEXIST){
            return mdret;
        }
    }
    return mdret;
}




int sem_list(int sector)
{

    FILE *fp;
    char path[1035];
    sprintf(path,"/bin/ls /dev/shm/sem.%s:FIRE_*",common::username);

    /* Open the command for reading. */
    fp = popen(path, "r");
    if (fp == NULL) {
        printf("Failed to run command\n" );
        exit(1);
    }

    /* Read the output a line at a time - output it. */
    while (fgets(path, sizeof(path)-1, fp) != NULL) {
        printf("Sector %d listing opened semaphores: %s", sector, path);
    }

    /* close */
    pclose(fp);

    return 0;
}



// parses the config file and calls other parsers
int parse_config(const char* filename,set<point,indirect_more>&points,string& output,int sector,bool force_no_send_to_parent) {

    //cout<<"Starting config in sector "<<sector<<endl;

    if (sector==0) {
        common::receive_from_child = true;
        common::send_to_parent = false;
    } else {
        common::receive_from_child = false;
        common::send_to_parent = true;
    }

    if (force_no_send_to_parent) common::send_to_parent = false;

    FILE* file;

    file = fopen(filename,"r");
    string fermat;
    string variables;
    string database="temp/db";

    string cdatabase = "";
    common::threads_number=0;
    common::f_queues = 1;   // always one queue now, either in thread, or general pool
    common::f_number = 0;
    bool started=false;
    if( file == 0 ) {cerr<<"No "<<filename<<", exiting!"<<endl; return 1;}
    char load_string[1000] = "none";
    int bucket_value=20;

    #ifdef __APPLE__
    fermat=common::FIRE_folder+"../extra/ferm64/fer64";
    #else
    fermat=common::FIRE_folder+"../extra/ferl64/fer64";
    #endif

    //cout<<"Parsing config in sector "<<sector<<endl;

    while (fgets( load_string, 1000 , file )) {
        string str=load_string;
        if (str.substr(0,7)=="#fermat") {
            int pos=7;
            while(str[pos]==' ') pos++;
            fermat=str.substr(pos);
            fermat[fermat.find('\n')]='\0';
        } else
        if (str.substr(0,11)=="#compressor") {
            int pos=11;
            while(str[pos]==' ') pos++;
            string compressor = str.substr(pos);
            compressor[compressor.find('\n')]='\0';

            if (!strcmp(compressor.c_str(),"lz4")) common::compressor = C_LZ4;
            #ifdef WITH_ZLIB
            else if (!strcmp(compressor.c_str(),"zlib")) common::compressor = C_ZLIB;
            #endif
            else if (!strcmp(compressor.c_str(),"none")) common::compressor = C_NONE;
            #ifdef WITH_ZLIB
            else if (!strcmp(compressor.c_str(),"lzo")) common::compressor = C_LZO;
            #endif
            #ifdef WITH_SNAPPY
            else if (!strcmp(compressor.c_str(),"snappy")) common::compressor = C_SNAPPY;
            #endif
            else if (!strcmp(compressor.c_str(),"lz4hc")) common::compressor = C_LZ4HC;
            else {
                cerr<<"Incorrect compressor! \n Options that are are always valid are lz4 (default), lz4hc, none. \n Depending on the ./configure options one can also have lzo, zlib, snappy."<<endl;
                throw 1;
            }
        } else
        if (str.substr(0,8)== "#threads") {
            int pos=8;
            while(str[pos]==' ') pos++;
            str=str.substr(pos);
            s2i(str.data(),common::threads_number);
            if (common::sthreads_number==0) common::sthreads_number=common::threads_number;
            if (common::f_number==0) common::f_number=common::threads_number;
            if (sector == 0) cout<<"Threads: "<<common::threads_number<<endl;
        } else
        if (str.substr(0,9)=="#sthreads") {
            int pos=9;
            while(str[pos]==' ') pos++;
            str=str.substr(pos);
            s2i(str.data(),common::sthreads_number);
        } else
        if (str.substr(0,5)=="#port") {
            int pos=9;
            while(str[pos]==' ') pos++;
            str=str.substr(pos);
            int port;
            s2i(str.data(),port);
            common::port = port;
        } else
        if (str.substr(0,9)=="#fthreads") {
            int pos=9;
            while(str[pos]==' ') pos++;
            bool fermat_separate = false;
            if (str[pos] == 's') {
                fermat_separate = true;
                pos++;
            }
            str=str.substr(pos);
            s2i(str.data(),common::f_number);
            if (sector == 0) cout<<"Fermat: "<<common::f_number;
            if (fermat_separate) {
                common::receive_from_child = false;
                common::send_to_parent = false;
                if (sector==0) cout<<" separate";
            }
            if (sector==0) cout<<endl;
        } else
        if (str.substr(0,10)=="#variables") {
            int pos=10;
            while(str[pos]==' ') pos++;
            char variables_temp[1024];
            strcpy(variables_temp,(str.substr(pos)).c_str());
            char *begin = variables_temp;
            char *now = variables_temp;
            bool mode_right = false;
            string left = "";
            while (*now != '\0') {
                if (*now == '\n') *now = ',';
                if (*now == ',') {
                    *now = '\0';
                    if (mode_right) { // now making a variable replacement rule
                        string right = begin;
                        mode_right = false;
                        common::variable_replacements.insert(make_pair<string,string>(left,right));
                        left = "";
                    } else { // just adding a variable
                        variables += begin;
                        variables += '\n';
                    }
                    now++;
                    begin = now;
                } else if (*now == ' ') {
                    now++;
                    begin++;
                } else if ((*now == '-') && (now[1] == '>')) { // left side of a rule
                    *now = '\0';
                    left = begin;
                    now++;now++;
                    begin = now;
                    mode_right = true;
                }
                else now++;
            }
        } else
        if (str.substr(0,9)=="#database") {
            int pos=9;
            while(str[pos]==' ') pos++;
            database=str.substr(pos);
            database.erase(database.find('\n'));
        } else
        if (str.substr(0,8)=="#storage") {
            int pos=8;
            while(str[pos]==' ') pos++;
            cdatabase=str.substr(pos);
            cdatabase.erase(cdatabase.find('\n'));
        } else
        if (str.substr(0,7)=="#bucket") {
            int pos=7;
            while(str[pos]==' ') pos++;
            str=str.substr(pos);
            s2i(str.data(),bucket_value);
            if (sector==0) cout<<"Bucket: "<<bucket_value-4<<" for sector databases"<<endl;
        } else
        if (str.substr(0,6)=="#print") {
            int pos=7;
            while(str[pos]==' ') pos++;
            str=str.substr(pos);
            s2i(str.data(),common::print_step);
        } else
        if (str.substr(0,6)=="#prime") {
            int pos=7;
            while(str[pos]==' ') pos++;
            str=str.substr(pos);
            sscanf(str.data(),"%llu",(long long unsigned*)&common::prime);
            char res[32];
            if (common::prime) {
                sprintf(res,"%llu",(unsigned long long)(common::prime-1));
                common::minus_one = res;
            }
        } else
        if (str.substr(0,7)=="#memory") {
            common::memory_db=true;
            if (sector==0) cout<<"Active databases will be stored in RAM"<<endl;
        } else
        if (str.substr(0,6)=="#clean") {
            if (sector==0) {
                cout<<"Trying to clean all FIRE semaphores"<<endl;
                char path[1035];
                sprintf(path,"/bin/rm -rf /dev/shm/sem.%s:FIRE_*",common::username);
                if (system(path)==-1) {
                    cout<<"FAILED!"<<endl;
                    throw 1;
                }
            }
        } else
        if (str.substr(0,9)=="#external") {
            common::save_external=true;
            if (sector==0) cout<<"Saving external relations"<<endl;
        } else
        if (str.substr(0,8)=="#reverse") {
            common::reverse=true;
            if (sector==0) cout<<"Using reverse reduction mode"<<endl;
        } else
        if (str.substr(0,8)=="#keepall") {
            common::keep_all=true;
            if (sector==0) cout<<"Keeping all entries"<<endl;
        } else
        if (str.substr(0,7)=="#allIBP") {
            common::all_ibps=true;
            if (sector==0) cout<<"Using all IBPs"<<endl;
        } else
        if (str.substr(0,7)=="#nolock") {
            common::nolock=true;
            if (sector==0) cout<<"The database will not be locked"<<endl;
        } else
        if (str.substr(0,6)=="#start") {
            //cout<<"Reading #start in sector "<<sector<<endl;
            if (started) {cerr<<"extra #start directive, exiting"<<endl;return 1;}
            if(fermat=="") {cerr<<"No proper #fermat setting, exiting"<<endl;return 1;}
            //if(variables=="") {cerr<<"No proper #variables setting, exiting"<<endl;return 1;}
            if (database=="") {cerr<<"No proper #database setting, exiting"<<endl;return 1;}

            if(bucket_value<=0) {cerr<<"No proper #bucket setting, exiting"<<endl;return 1;}
            if(common::threads_number<=0) {cerr<<"No proper #threads setting, exiting"<<endl;return 1;}

            if (sector!=0) {
                common::threads_number = 1; // only one thread inside
                common::f_number/=common::threads_number; // child has less workers
                // however if sending parent, we are not even launching those workers
            }

            //cout<<"Starting fqueues in sector "<<sector<<endl;

            if (((sector!=0) && (!common::send_to_parent)) || ((sector==0) && (common::receive_from_child))) {

                if (iniCalc(fermat.c_str(),variables.c_str(),common::f_number)!=0) {cerr<<"Error starting fermat, exiting"<<endl;return 1;}

                char sname[32];
                char rname[32];
                int pid = (int) getpid();


                //sem_list(sector);

                for (int i=0;i!=common::f_queues;++i) {
                    pthread_mutex_init (equation::f_submit_mutex+i, NULL);
                    sprintf(sname,"%s:FIRE_fs%d:%d",common::username,i,pid);

                    //    cout<<sname<<endl;

                    equation::f_submit_sem[i] = sem_open(sname, O_CREAT|O_EXCL, 0666, 0);
                    if (equation::f_submit_sem[i]==SEM_FAILED) {
                        cerr<<"Cannot open semaphore with error "<<errno<<" for pid "<<pid<<endl;
                        if (errno == EACCES) cerr<<"EACCES"<<endl;
                        if (errno == EEXIST) cerr<<"EEXIST"<<endl;
                        if (errno == EINVAL) cerr<<"EINVAL"<<endl;
                        if (errno == EMFILE) cerr<<"EMFILE"<<endl;
                        if (errno == ENAMETOOLONG) cerr<<"ENAMETOOLONG"<<endl;
                        if (errno == ENFILE) cerr<<"ENFILE"<<endl;
                        if (errno == ENOENT) cerr<<"ENOENT"<<endl;
                        if (errno == ENOMEM) cerr<<"ENOMEM"<<endl;
                    }
                }

                for (int i=0;i!=common::threads_number;++i) {
                    pthread_mutex_init (equation::f_receive_mutex+i, NULL);
                    sprintf(rname,"%s:FIRE_fr%d:%d",common::username,i,pid);
                    equation::f_receive_sem[i] = sem_open(rname, O_CREAT|O_EXCL,0666,0);
                    if (equation::f_receive_sem[i]==SEM_FAILED) {
                        cerr<<"Cannot open semaphore with error "<<errno<<" for pid "<<pid<<endl;
                        if (errno == EACCES) cerr<<"EACCES"<<endl;
                        if (errno == EEXIST) cerr<<"EEXIST"<<endl;
                        if (errno == EINVAL) cerr<<"EINVAL"<<endl;
                        if (errno == EMFILE) cerr<<"EMFILE"<<endl;
                        if (errno == ENAMETOOLONG) cerr<<"ENAMETOOLONG"<<endl;
                        if (errno == ENFILE) cerr<<"ENFILE"<<endl;
                        if (errno == ENOENT) cerr<<"ENOENT"<<endl;
                        if (errno == ENOMEM) cerr<<"ENOMEM"<<endl;
                    }
                }

                //cout<<"Starting fthreads in sector "<<sector<<endl;

                for (int i=0;i!=common::f_number;++i) {
                    paramsF[i].fermat_number=i;
                    paramsF[i].queue_number=i%common::f_queues;
                    pthread_create( &(equation::f_threads[i]), NULL, f_worker, (void*) (&(paramsF[i])));
                }

            }

            // cout<<"Started fqueues in sector "<<sector<<endl;

            switch (common::compressor) {
                case C_SNAPPY: if (sector==0) cout<<"Compressor: snappy"<<endl;
                break;
                case C_ZLIB: if (sector==0) cout<<"Compressor: zlib"<<endl;
                break;
                case C_LZO: if (sector==0) cout<<"Compressor: lzo"<<endl;
                break;
                case C_NONE: if (sector==0) cout<<"Compressor: none"<<endl;
                break;
                case C_LZ4: if (sector==0) cout<<"Compressor: lz4"<<endl;
                break;
                case C_LZ4HC: if (sector==0) cout<<"Compressor: lz4hc"<<endl;
                break;
                default:
                cerr<<"Incorrect compressor"<<endl;
                throw 1;
            }



            if (database[database.size()-1]=='/') database=database.substr(0,database.size()-1);
            if (cdatabase[cdatabase.size()-1]=='/') cdatabase=cdatabase.substr(0,cdatabase.size()-1);
            common::path=database+"/";
            common::cpath=cdatabase+"/";
            if (common::cpath=="/") common::cpath = "";
            if (sector==0) {
                umask(0);
                cout<<"Database path: "<<database<<endl;
                if ( access(database.c_str(), 0 ) == 0 ) {
                    struct stat status;

                    stat( database.c_str(), &status );
                    if ( status.st_mode & S_IFDIR ) {
                        cout << "Temporary directory exists"<< endl;
                    } else {
                        cout << "The specified path is a file, trying to remove." << endl;
                        if (remove(database.c_str())!=0) {
                            cerr<<"Error removing"<<endl;
                            throw 1;
                        }
                        cout<<"Removed, creating a directory"<<endl;
                        if (mkpath(database,0777)!=0) {
                            cerr<<"Error creating directory"<<endl;
                            throw 1;
                        }
                        cout<<"Created"<<endl;
                    }
                } else {
                    cout<<"Creating temporary directory"<<endl;
                    if (mkpath(database,0777)!=0) {
                        cerr<<"Error creating directory"<<endl;
                        throw 1;
                    }
                    cout<<"Created"<<endl;
                }
                if (!common::remote_worker) {
                    FILE* f=fopen((database+"/test").c_str(),"w");
                    if (f==NULL) {
                        cerr<<"Error creating temporary file"<<endl;
                        throw 1;
                    }
                    fclose(f);
                    if (remove((database+"/test").c_str())!=0) {
                        cerr<<"Error removing temporary file"<<endl;
                        throw 1;
                    }
                }

                DIR *dp;
                struct dirent *ep;
                struct stat st;

                if ((!common::remote_worker) || (cdatabase!="")) {
                    dp = opendir (common::path.c_str());
                    if (dp != NULL) {
                        while (ep = readdir (dp)) {
                            stat((common::path+ep->d_name).c_str(), &st);
                            if (S_ISDIR(st.st_mode) == 0) {
                                cout << "Deleting file \"" << ep->d_name << "\"" << endl;
                                remove((common::path+ep->d_name).c_str());
                            }
                        }
                        (void) closedir (dp);
                    }
                    else {
                        cerr << "Couldn't open the directory." << endl;
                        throw 1;
                    }
                }

                if (cdatabase!="") {
                    cout<<"Storage path: "<<cdatabase<<endl;
                    if ( access(cdatabase.c_str(), 0 ) == 0 ) {
                        struct stat status;

                        stat( cdatabase.c_str(), &status );
                        if ( status.st_mode & S_IFDIR ) {
                            cout << "Storage directory located"<< endl;
                        } else {
                            cout << "The specified storage path is a file, exiting." << endl;
                            throw 1;
                        }
                    } else {
                        cout<<"Creating storage directory"<<endl;
                        if (mkpath(cdatabase,0777)!=0) {
                            cerr<<"Error creating directory"<<endl;
                            throw 1;
                        }
                        cout<<"Created"<<endl;
                    }

                    dp = opendir (common::cpath.c_str());
                    if (dp != NULL) {
                        while (ep = readdir (dp)) {
                            stat((common::cpath+ep->d_name).c_str(), &st);
                            if (S_ISDIR(st.st_mode) == 0) {
                                cout << "Copying file \"" << ep->d_name << "\"" << endl;
                                //remove((common::cpath+ep->d_name).c_str());
                                ifstream  src((common::cpath+ep->d_name).c_str(), ios::binary);
                                ofstream  dst((common::path+ep->d_name).c_str(),   ios::binary);
                                dst << src.rdbuf();
                            }
                        }
                        (void) closedir (dp);
                    }
                    else {
                        cerr << "Couldn't open storage folder." << endl;
                        throw 1;
                    }
                }



            } // if (sector == 0)


            started=true;
        } else {
            bool loaded_rules = false; // we should not load rules before preferred
            if (!started) {cerr<<"#start directive missing, exiting"<<endl;return 1;}
            if (str.substr(0,7)=="#folder") {
                int pos=7;
                while(str[pos]==' ') pos++;
                str=str.substr(pos);

                str.erase(str.find('\n'));
                folder = str;
            }
            if (str.substr(0,8)=="#problem") {
                //cout<<"Reading #problem in sector "<<sector<<endl;
                if ((sector!=0) || (!common::remote_worker)) {
                    // problem should be parsed even for substitutions, however coefficients should not be loaded
                    int pos=8;
                    int pn;
                    while(str[pos]==' ') pos++;
                    str=str.substr(pos);

                    str.erase(str.find('\n'));
                    const char* r=str.data();

                    int move=s2i(r,pn);
                    if (((int) (unsigned short) pn)!=pn) {cerr<<"Incorrect problem number, exiting"<<endl;return 1;}
                    while (*(r+move)==' ') move++;

                    if (!add_problem(pn,(const char*)(((string)(r+move))).c_str(),sector)) return 1;


                    for (int i=1;i!=common::abs_max_sector+1;i++) {
                        if ((i==1) || (i>=common::abs_min_sector)) {
                            common::buckets[i]=bucket_value-4;
                        }

                    }
                }
            }
            if (str.substr(0,6)=="#rules") {
                if ((sector!=0) || (!common::remote_worker)) {
                    // we need to load prefered from rules anyway
                    int pos=6;
                    while(str[pos]==' ') pos++;
                    str=str.substr(pos);
                    str.erase(str.find('\n'));
                    const char* r;
                    string tmp;
                    if (str.data()[0]=='/') r=str.data(); else {
                        tmp = folder+str;
                        r = tmp.data();
                    }
                    if ((sector == 0) && (!common::receive_from_child)) { // only if the fermat is distributed among children but parent has to use it once
                        if (iniCalc(fermat.c_str(),variables.c_str(),1)!=0) {cerr<<"Error starting fermat, exiting"<<endl;return 1;}
                    }
                    if (!add_rules(r,sector)) return 1;
                    if ((sector == 0) && (!common::receive_from_child)) {
                        closeCalc();
                    }
                    loaded_rules = true;
                }
            }
            if (str.substr(0,7)=="#lbases") {
                if ((sector > 0) || ((sector==0) && (!common::remote_worker))) {  // only for particular sector work, but still for the main thread to produce warnings
                    int pos=7;
                    while(str[pos]==' ') pos++;
                    str=str.substr(pos);
                    str.erase(str.find('\n'));
                    const char* r;
                    string tmp;
                    if (str.data()[0]=='/') r=str.data(); else {
                        tmp = folder+str;
                        r = tmp.data();
                    }
                    if (!add_lbases(r,sector)) return 1;
                }
            }
            if (str.substr(0,7)=="#output") {
                if ((sector==0) && (!common::remote_worker)) {
                    int pos=7;
                    while(str[pos]==' ') pos++;
                    str=str.substr(pos);
                    if (str.find('\n')!=string::npos) str.erase(str.find('\n'));
                    if (str.data()[0]=='/') output=str; else output=folder+str;
                    common::only_masters=false;
                }
            }
            if (str.substr(0,8)=="#masters") {
                if ((sector==0) && (!common::remote_worker)) {
                    int pos=8;
                    while(str[pos]==' ') pos++;
                    str=str.substr(pos);
                    if (str.find('\n')!=string::npos) str.erase(str.find('\n'));
                    if (str.data()[0]=='/') output=str; else output=folder+str;
                    common::only_masters=true;
                }
            }
            // parse preferred right here
            if ((str.substr(0,9)=="#prefered") || (str.substr(0,10)=="#preferred")) {
                if ((sector > 0) || ((sector==0) && (!common::remote_worker))) { // on main for rules and in Laporta. it is needed for points creation
                    if (loaded_rules) {
                        cout<<"List of preferred master-integrals should be loaded before rules!";
                        return 1;
                    }
                    int pos=10;
                    while(str[pos]==' ') pos++;
                    str=str.substr(pos);
                    if (str.find('\n')!=string::npos) str.erase(str.find('\n'));
                    FILE *file;
                    if (str.data()[0]=='/') file = fopen((str).c_str(),"r"); else file = fopen((folder+str).c_str(),"r");
                    char load_string[1000] = "none";
                    string contents="";
                    if( file == 0 ) {cerr<<"File with prefered integrals could not be opened, exiting"<<endl;return -1;}
                    while (fgets( load_string, 1000 , file )) {
                        contents=contents+load_string;
                    }
                    contents=contents.substr(contents.find("{")+1); //"}"
                    for (int i=0;i!=contents.size();++i) if(contents[i]=='\n') contents[i]=' ';
                    for (int i=0;i!=contents.size();++i) if(contents[i]=='\r') contents[i]=' ';
                    const char* all=contents.c_str();
                    int move=0;
                    while(all[move]!='}') {
                        while(all[move]==' ') move++;
                        if(all[move]!='{') {cout<<all[move]<<endl;throw 1;}
                        move++;
                        while(all[move]==' ') move++;
                        int i;
                        move+=s2i(all+move,i);
                        if (common::symmetries.find(i)==common::symmetries.end()) {cerr<<"Unknown problem number "<<i<<endl;return -1;}
                        //cout<<i<<endl;
                        while(all[move]==' ') move++;
                        if(all[move]!=',') throw 1;
                        move++;
                        while(all[move]==' ') move++;
                        vector<t_index> v;
                        move+=s2v(all+move,v);

                        // the set of manually set preferred
                        point::preferred.insert(v);
                        point::preferred_fast.insert(point_fast(v));
                        point p=point_reference(v);


                        while(all[move]==' ') move++;
                        if(all[move]!='}') throw 1;
                        move++;
                        while(all[move]==' ') move++;
                        if(all[move]=='}') break;
                        if(all[move]!=',') throw 1;
                        move++;
                    }
                }
            }
            // parse integrals right here
            if (str.substr(0,10)=="#integrals") {
                if ((sector==0) && (!common::remote_worker))  {
                    common::max_level=common::abs_min_level;
                    common::max_sector=common::abs_max_sector;
                    int pos=10;
                    while(str[pos]==' ') pos++;
                    str=str.substr(pos);
                    if (str.find('\n')!=string::npos) str.erase(str.find('\n'));
                    FILE *file;
                    if (str.data()[0]=='/') file = fopen((str).c_str(),"r"); else file = fopen((folder+str).c_str(),"r");
                    char load_string[1000] = "none";
                    string contents="";
                    if( file == 0 ) {cerr<<"File with integral list could not be opened, exiting"<<endl;return -1;}
                    while (fgets( load_string, 1000 , file )) {
                        contents=contents+load_string;
                    }
                    contents=contents.substr(contents.find("{")+1); //"}"
                    for (int i=0;i!=contents.size();++i) if(contents[i]=='\n') contents[i]=' ';
                    for (int i=0;i!=contents.size();++i) if(contents[i]=='\r') contents[i]=' ';
                    const char* all=contents.c_str();
                    int move=0;
                    while(all[move]!='}') {
                        while(all[move]==' ') move++;
                        if(all[move]!='{') {cout<<all[move]<<endl;throw 1;}
                        move++;
                        while(all[move]==' ') move++;
                        int i;
                        move+=s2i(all+move,i);
                        if (common::symmetries.find(i)==common::symmetries.end()) {cerr<<"Unknown problem number "<<i<<endl;return -1;}

                        while(all[move]==' ') move++;
                        if(all[move]!=',') throw 1;
                        move++;
                        while(all[move]==' ') move++;
                        vector<t_index> v;
                        move+=s2v(all+move,v);

                        point p=point_reference(v);
                        if (p!=point()) {
                            points.insert(p);
                            int level=positive_index(common::sectors.find(common::global_pn)->second[p.s_number()]);
                            int sector=p.s_number();
                            if (level>common::max_level) common::max_level=level;
                            if (sector>common::max_sector) common::max_sector=sector;
                        }
                        equation::initial.insert(pair<vector<t_index>,point>(v,p)); //mapping from requested vectors to our points

                        while(all[move]==' ') move++;
                        if(all[move]!='}') throw 1;
                        move++;
                        while(all[move]==' ') move++;
                        if(all[move]=='}') break;
                        if(all[move]!=',') throw 1;
                        move++;
                    }
                }
            }
        }
    }




    return 0;

}


vector<COEFF> split_coeff(const string& s) {
    // and now here we get to splitting a string into coeffs at individual a[i]
    vector<COEFF> cc;
    cc.reserve(MAX_IND+1);
    COEFF c0;
    c0.s="";
    cc.push_back(c0);
    for (unsigned int i=0;i!=MAX_IND;++i) cc.push_back(c0);
    //string cc[MAX_IND+1];
    const char* apos = s.data();
    const char* apos0 = apos;
    //cout<<temp_coeff<<endl;
    while (*apos!='\0') {
        string atemp_coeff = "";
        string atemp_coeff0 = "";
        while (*apos!='a') ++apos;
        // let's find the coefficient before a
        short brcounter = 0;
        const char* apos1 = apos;
        while (((brcounter>0) || ((*apos!='+') && (*apos!='-'))) && (apos!=apos0)) {
            if (*apos=='(') --brcounter;
            if (*apos==')') ++brcounter;
            //cout<<*apos<<"@";
            --apos;
        } // we search back untill it is bracket-correct, and there is a plus or minus, either we reach the previous position

        while (apos0!=apos) {
           if (*apos0!=' ') atemp_coeff0 += *apos0;
           ++apos0;
        }
        cc[0].s = cc[0].s + atemp_coeff0;

        //cout<<"THIS SHOULD HOLD D: "<<atemp_coeff0<<endl;

        if (apos==apos1) atemp_coeff+='1'; //empty coefficient is 1

        while (apos!=apos1) { // that's the coefficient at a
           if (*apos!=' ') atemp_coeff += *apos;
           ++apos;
        }

        ++apos; // passing a
        ++apos; // passing opening bracket
        int anum;
        sscanf(apos,"%d",&anum);
    //    cout<<anum<<endl;

        while (*apos!=')') {
            ++apos;
        }

        ++apos;
        if (brcounter<0) {
            atemp_coeff+='1';
            while (brcounter<0) {
                // need to find closing bracket after a()
                if (*apos!=')') {
                    cout<<"incorrect coefficient "<<endl;
                    throw 1;
                }
                ++apos;
                ++brcounter;
                atemp_coeff+=')';
            }
            atemp_coeff+='*';
        }

        cc[anum].s = atemp_coeff;
        while (*apos==' ') ++apos;
        //cout<<atemp_coeff<<" | "<<anum<<endl;
        apos0 = apos;
    }
    //cout<<"free_part: "<<cc[0].s<<endl;

    if (common::prime) {
        // preparing numbers
        for (vector<COEFF>::iterator i3 = cc.begin();i3!=cc.end();++i3) {
            if (i3->s.empty())
                i3->n = 0;
            else {
                i3->s += "(1)";
                i3->s = ReplaceAll(i3->s," ","");
                if (*i3->s.begin() == '+') i3->s = "0"+i3->s;
                calc_wrapper(i3->s,0);
                long long num;
                sscanf(i3->s.data(),"%lld",&num);
                if (num<0) num+=common::prime;
                i3->n = num;
            }
        }
    }

    return cc;

}

vector<vector<COEFF> > split_coeffs(const string& s) {
    const char* pos = s.data();
    vector<vector<COEFF> > scc;
    while (*pos!='\0') {
        string temp_coeff = "";
        while ((*pos!='\0') && (*pos!='|')) {
            temp_coeff += *pos;
            ++pos;
        }

        vector<COEFF> cc = split_coeff(temp_coeff);

        scc.push_back(cc);

        if (*pos == '|') ++pos;
    }

    return scc;
}
