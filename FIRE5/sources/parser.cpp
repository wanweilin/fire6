#include "parser.h"
#include "common.h"
#include "point.h"
#include "equation.h"
#include <sys/stat.h>

string folder="";

int gaus_ostatok;
// дефект линейного преобразования
// 0 == ОК

long gaus_deter;
//  в случае успешного обращения детерминант

double gaus_minved;
//  минимальный ведущий элемент
//  можно использовать для оценки точности


#define _NaN() (double&)*"Implementation dependent";
//  заполнитель для неразрешенных измерений
//  при невозможности обращения

     template<int M>
     inline static  void  invers(double m[M][M],int N)
     {
         int det=1;
//cout<<N;throw 1;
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
             //double mul=m[j][jt]; //my
             m[j][jt]=0;
             for(k=N;k--;)
               m[j][k]-=m[kt][k]*mul;
//               m[j][k]*=vved;
               //m[j][k]*=vved;//my
               //m[j][k]-=m[kt][k]*mul;//my
               // самый внутренний цикл ровно N^3 операций
          }
          for(k=N;k--;)
              m[kt][k]/=vved;
          //  det*=vved;
       }
      // cerr<<det<<endl;
     }



bool sector_sort_function(const vector<t_index>& v1,const vector<t_index>& v2)
{

//    vector<vector<t_index> > orbit;

   unsigned int l=v1.size();
   int c=0;

   for (unsigned int i=0;i!=l;++i) {
        c=c+v1[i]-v2[i];
   }
   if(c<0) return(true);
    if(c>0) return(false);

//if (common::sector_numbers.find(pair<unsigned short,vector<t_index> >(common::global_pn,v1))!=common::sector_numbers.end()) return true;
//if (common::sector_numbers.find(pair<unsigned short,vector<t_index> >(common::global_pn,v2))!=common::sector_numbers.end()) return false;


        int l1=0;
        int l2=0;
        if (common::sbases.find(pair<unsigned short,vector<t_index> >(common::global_pn,v1))!=common::sbases.end())
            l1=common::sbases.find(pair<unsigned short,vector<t_index> >(common::global_pn,v1))->second.size();
        if (common::sbases.find(pair<unsigned short,vector<t_index> >(common::global_pn,v2))!=common::sbases.end())
            l2=common::sbases.find(pair<unsigned short,vector<t_index> >(common::global_pn,v2))->second.size();
        if(l1<l2) return false;
        if(l2<l1) return true;

//inserting comparing by SBasisN - some sectors should be lower than others in their level - those in lsectors set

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
            //digit++;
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
        //cerr<<(string)(digit)<<endl;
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
    //cout<<(string)digit<<endl;
    int move=0;
    while(*(digit+move)==' ') {move++;}
    //cout<<(string)(digit+move)<<endl;
    //exit;
    if (*(digit+move)!='{') throw 1;
    move++;
    if (*(digit+move)=='}') return 2;
    while(*digit!='}') {

        //cout<<(string)(digit+move)<<endl;;
        vector<t_index> small;
        int move_now=s2v(digit+move,small);

        result.push_back(small);
        {move+=move_now;}
        //cerr<<*(digit+move)<<endl;
        while(*(digit+move)==' ') {move++;}
        if (*(digit+move)=='}') {move++;break;}
        if (*(digit+move)!=',') {cerr<<*(digit+move)<<endl;throw 1;}
        {move++;}
        while(*(digit+move)==' ') {move++;}
    }

  //  equation::print_2vector(result);
    //    cout<<endl;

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
        //cerr<<*(digit+move)<<endl;
        while(*(digit+move)==' ') {move++;}
        if (*(digit+move)=='}') {move++;break;}
        if (*(digit+move)!=',') {cerr<<*(digit+move)<<endl;throw 1;}
        {move++;}
        while(*(digit+move)==' ') {move++;}
    }
    return move;
}




bool add_lbases(const char* c) {
    FILE *file;
    char load_string[1000] = "none";
    string str;
    vector<t_index> v;
    int move;
    int n;
    bool debug=false;

    file = fopen(c,"r");
    if( file == 0 ) {cerr<<(string)c<<endl<<"Invalid rules filename, exiting"<<endl;return false;}

    while (fgets( load_string, 1000 , file )) {
        for(int j=0;j!=1000;++j) if(load_string[j]=='\r') load_string[j]=' ';
        for(int j=0;j!=1000;++j) if(load_string[j]=='\n') load_string[j]=' ';
        for(int j=0;j!=1000;++j) if(load_string[j]=='\\') load_string[j]=' ';
//        if (load_string[1]=='\n' || load_string[0]=='\n') {
 //           cout<<"Strange new lines in lbases file"<<endl;
   //         throw 1;
     //   } else {str+=load_string;
       // if (str==string("Null\n")) str=string("");}
       str+=load_string;
    }
 //  cout<<str.length()<<endl;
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
        if (sn==0) {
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
        if (sn!=0) {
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
        if ((sn==0) || (sn==1) || (sn==common::virtual_sector)) {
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
        pair<vector<t_index>,vector<pair<vector<pair<string,vector<t_index> > >,t_index> > > right;
        right.first=permutation;
        while (*it!='}') { //product
            pair<vector<pair<string,vector<t_index> > >,t_index> pterm;
            while (*it==' ') it++;
            if(*it!='{') {cout<<"wrong start of a product term (should be a pair)"<<endl;throw 1;}
            it++;
            while (*it==' ') it++;
            if(*it!='{') {cout<<"wrong start of a sum (should be a list)"<<endl;throw 1;}
            it++;
            while (*it!='}') {  //sum
                pair<string,vector<t_index> > term;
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
                term.first=(string)it;
                for (string::iterator sit=term.first.begin();sit!=term.first.end();++sit) {
                    if (*sit=='[') *sit='(';
                    if (*sit==']') *sit=')';
                    if (*sit=='x') *sit='a';
                }
                it+=move;
                it++;
                while (*it==' ') it++;
                if(*it!=',') {cout<<"no comma after coefficient"<<endl;throw 1;}
                it++;
                while (*it==' ') it++;
                if(*it!='{') {cout<<"wrong start of a sum term indices (should be a list)"<<endl;throw 1;}
                move=s2v(it,term.second);
                if (debug2) {print_vector(term.second);cout<<endl;}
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
        if ((sn!=0) && (sn!=1) && (sn!=common::virtual_sector)){
            map<pair<unsigned short,unsigned short>,pair<vector<t_index>,vector<pair<vector<pair<string,vector<t_index> > >,t_index> > > >::iterator it0=common::dbases.find(pair<unsigned short,unsigned short>(common::global_pn,sn));
            if (it0!=common::dbases.end()) {
                cout<<"Repeated delayed rule!!!";
                throw 1;
            }
            common::dbases.insert(pair<pair<unsigned short,unsigned short>,pair<vector<t_index>,vector<pair<vector<pair<string,vector<t_index> > >,t_index> > > >(pair<unsigned short,unsigned short>(common::global_pn,sn),right));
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
    if(*it!='}') {cout<<"wrong end"<<endl;throw 1;}

    //checks
    /*
    for (map<pair<unsigned short,unsigned short>,vector<pair<vector<pair<vector<t_index>,pair<short,bool> > >,vector<pair<string,vector<pair<vector<t_index>, short> > > > > > >::iterator it0=common::lbases.begin();it0!=common::lbases.end();it0++) {
        print_vector(common::sectors.find(it0->first.first)->second[it0->first.second]);
        cout<<": "<<it0->second.size()<<endl;
        for (vector<pair<vector<pair<vector<t_index>,pair<short,bool> > >,vector<pair<string,vector<pair<vector<t_index>, short> > > > > >::iterator it00=it0->second.begin();it00!=it0->second.end();it00++) {
            for (vector<pair<vector<t_index>,pair<short,bool> > >::iterator it1=it00->first.begin();it1!=it00->first.end();it1++) {
                print_vector(it1->first);
                cout<<endl<<it1->second.first<<endl<<it1->second.second<<endl;
            }
            for (vector<pair<string,vector<pair<vector<t_index>, short> > > >::iterator it1=it00->second.begin();it1!=it00->second.end();it1++) {
                cout<<it1->first<<endl;
                for (vector<pair<vector<t_index>, short> >::iterator it2=it1->second.begin();it2!=it1->second.end();it2++) {
                    print_vector(it2->first);
                    cout<<endl<<it2->second<<endl;
                }
            }
        }
    }
    */
/*
    for (map<pair<unsigned short,unsigned short>,pair<vector<t_index>,vector<pair<vector<pair<string,vector<t_index> > >,t_index> > > >::iterator it0=common::dbases.begin();it0!=common::dbases.end();it0++) {
        print_vector(common::sectors.find(it0->first.first)->second[it0->first.second]);
        cout<<": ";
        print_vector(it0->second.first);
        cout<<endl;
        for(vector<pair<vector<pair<string,vector<t_index> > >,t_index> >::iterator it1=it0->second.second.begin();it1!=it0->second.second.end();it1++) {
            cout<<"("<<endl;
            for(vector<pair<string,vector<t_index> > >::iterator it2=it1->first.begin();it2!=it1->first.end();it2++) {
                cout<<it2->first;
                print_vector(it2->second);
                cout<<endl;
            }
            cout<<")^"<<(int)it1->second<<endl;
        }
    }

    throw 1;
    */
fclose(file);
    return true;
}





//bool add_rules(const char* c,set<point*,indirect_more>&points) {
bool add_rules(const char* c) {
       FILE *file;
        char load_string[1000] = "none";
        string str;
        string str_p;
        size_t found;

        int n,m;
        file = fopen(c,"r");
        if( file == 0 ) {cerr<<(string)c<<endl<<"Invalid rules filename, exiting"<<endl;return false;}

        str="";

int rule_counter=0;

    while (fgets( load_string, 1000 , file )) {
            for(int j=0;j!=1000;++j) if(load_string[j]=='\r') load_string[j]='\n';


        if (load_string[1]=='\n' || load_string[0]=='\n') {
            string::iterator it;
           // cout<<str<<'\n';
            for (it=str.begin();it<str.end();it++)
                if (*it=='\n') *it=' ';


                int n,n2;
                rule_counter++;
                int found=str.find("G");
                str=str.substr(found+2);
                int move=s2i(str.data(),n);
             //   cout<<n<<endl;
                str=str.substr(move+2);
                vector<t_index> v;
                s2v(str.data(),v);
                found=str.find("->");
                str=str.substr(found+2);
            //    print_vector(v);
             //   cout<<endl;
                char kbuf[MAX_IND+2];

                point::shift=0;
//cout<<"?"<<endl;

                point* p=point_reference(v);
                if (!p) {
                    cout<<"Attempt to create a rule for {"<<n<<", ";
                    print_vector(v);
                    cout<<"} ignored"<<endl;
		    rule_counter--;
                    continue;
                }

                if (p->s_number()==1) {
                    cout<<"Attempt to create a rule for {"<<n<<", ";
                    print_vector(v);
                    cout<<"} ignored"<<endl;
		    rule_counter--;
                    continue;
                }
          //      cout<<"out"<<*p<<endl;


                vector<pair<point*,string> > mon;

                if (str.find("{")<str.find("G")) {
                    str=str.substr(str.find("{")+1);
                }

                while (str.find("G")!=string::npos) {
                    while ((str[0]==' ') || (str[0]=='{') || (str[0]=='}') || (str[0]==',')) str=str.substr(1);
                    found=str.find("G");
                    string current_coeff;
                    if (found==0) current_coeff="1"; else current_coeff=str.substr(0,found);
                    if (current_coeff.find(',')!=string::npos) current_coeff=current_coeff.substr(0,current_coeff.find(','));
                    //cout<<current_coeff<<endl;
                    str=str.substr(found+2);
                    move=s2i(str.data(),n2);
                    str=str.substr(move+2);
                    vector<t_index> v2;
                    move=s2v(str.data(),v2);
                    str=str.substr(move+2);
                    point* p2=point_reference(v2);
                    v2.push_back(1);
                    point* p3=point_reference(v2);

                    vector<point*>mr1;
                    mr1.push_back(p3);
                    mr1.push_back(p2);
                    string coeff="1|-1|";
                    p_set(p2,coeff,mr1);

                    //mr1.push_back(p2);

                    mon.push_back(pair<point*,string> (p3,current_coeff));
/*
                    if (*p<*p2) {
                        cout<<"Incorrect rule"<<endl;
                        cout<<*p<<endl;
                        cout<<*p2<<endl;
                        throw 1;
                    }
*/
                }

                sort(mon.begin(),mon.end(),Sort6);


                vector<point*>mr1;
                string coeff="";



                for(vector<pair<point*,string> >::iterator read=mon.begin();read!=mon.end();++read) {
                    coeff+=read->second;
                    vector<pair<point*,string> >::iterator read2=read;
                    read2++;
                    while ((read2!=mon.end()) && (read2->first==read->first)) {
                        coeff+="+("+read2->second+")";
                        read2++;
                    }
                    read2--;
                    read=read2;
                    coeff+="|";
                    mr1.push_back(read->first);
                }
                mr1.push_back(p);
                coeff=coeff+"-1|";

                normalize(coeff,mr1,0);

/*
cout<<coeff<<endl;
for (vector<point*>::iterator itr=mr1.begin();itr!=mr1.end();++itr) {
    cout<<**itr<<endl;
}
*/

                p_set(p,coeff,mr1);


                point::shift=1;


        str="";
        } else {str+=load_string;
        if (str==string("Null\n")) str=string("");}



    }
    cout<<"Loaded "<<rule_counter<<" rules."<<endl;
fclose(file);
//    throw 1;
        return true;
}




bool add_problem(const unsigned short i,const char* cc) {
//    if (problem::problems.find(i)==problem::problems.end()) {
//        problem p;
       // p.number=i;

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
       if (*cc=='/') c=cc; else c=(folder+(string)(cc+move)).c_str();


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
            //cout<< "load_string = " <<str<<endl;
            //e=co(str,all);
                //;;cout<< "load_string = " <<str<<endl;
                //n=numeric(str.data());
                //cout<< "load_string = " <<e<<endl;

            found=str.find("ExampleDimension");
            if (found!=string::npos) {
                //throw 1;
                found=str.find("=");
                //cout<<found<<endl;
                //cout<<str.c_str()[0]<<str.c_str()[1]<<str.c_str()[2]<<str.c_str()[3]<<endl;
                //cout<<str<<endl;
                str=str.substr(found+2);
                s2i(str.data(),n);
               // p.d=n;
                dimension=n;
                if (positive==0) positive=dimension;
                //cout<<positive<<endl;
               //cout<<n<<endl;
                vector<vector<t_index> > all=all_sectors(n,positive,positive_start);
                for(vector<vector<t_index> >::iterator ii=all.begin();ii!=all.end();ii++) {
                    common::orderings.insert(pair<pair<unsigned short,vector<t_index> >,vector<vector<t_index> > >(pair<unsigned short,vector<t_index> >(i,*ii),make_ordering(*ii)));
                };

            }
            found=str.find("SBasis0L");
            if (found!=string::npos) {
                found=str.find("=");
                str=str.substr(found+2);
                s2i(str.data(),n);
                for (unsigned int ii=0;ii<n;++ii) {
                        is.push_back("");
                        im.push_back(vector<vector<t_index> >());
                }
            }
            found=str.find("SBasisR");
            if (found!=string::npos) {
                found=str.find("True");
                if (found!=string::npos) {
                    found=str.find(",");
                    str_p=str.substr(found+2);
                    //found=str.find("]");
                    //str_p=str.substr(0,found-1);
                    vector<t_index> v;
                    s2v(str_p.data(),v);
                    //print_vector(v);cout<<endl;throw 1;
                    /*
                    while(found!=string::npos) {
                        int move=0;
                        //while (str_p[move]=' ') move++;
                        s2i(str_p.data()+move,n);
                        v.push_back(n);
                        found=str_p.find(",");
                        str_p=str_p.substr(found+2);
                    }*/
                    /*
                    if ((v[0]==1) && (v[1]==1) && (v[2]==-1) && (v[3]==-1) && (v[4]==1) && (v[5]==1) && (v[6]==1) && (v[7]==1)
                    && (v[8]==1)
                    && (v[9]==-1)
                        && (v[10]==1) && (v[11]==-1)
                        && (v[12]==-1) && (v[13]==-1)
                        && (v[14]==-1) && (v[15]==-1)
                        //&& (v[16]==-1)
                        // && (v[17]==-1)
                        )
                    //cout<<"!!!!!!!!!!!!!!!";
                    //{1,1,-1,-1,1,1,1,1,1,1,-1,-1,-1,-1,-1,-1,-1,-1}
                 {   print_vector(v);
                    cout<<endl;}
                    */
                    common::sector_numbers.insert(pair<pair<unsigned short,vector<t_index> >,unsigned short>(pair<unsigned short,vector<t_index> >(i,v),0));
                  //  map<pair<unsigned short,vector<t_index> >,unsigned int>::iterator itr=common::sector_numbers.find(pair<unsigned short,vector<t_index> >(i,v));
                    //itr->second=0;
                }
            }
            found=str.find("SBasis0C");
            if (found!=string::npos) {
                found=str.find(",");
                str=str.substr(found+2);
                s2i(str.data(),m);
                //cout<< "ibp number = " <<m<<endl;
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
                    if (*it=='[') *it='(';
                    if (*it==']') *it=')';
                }
                is[m-1]+=(str+"|");
                im[m-1].push_back(v);
                //ibps[m-1]->push_back_monom(p,str);
            }
            found=str.find("SBasisS");
            if (found!=string::npos) {
                found=str.find("{");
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
                //cout<<str.data()<<endl;

            found=str.find("SBasisO");
            if (found!=string::npos) {
                found=str.find(",");
                str=str.substr(found+2);
                vector<t_index> sec;
                //cout<<str.data()<<endl;
                int move=s2v(str.data(),sec);
                //cout<<iis.find(sec)->second.size();
                //if (iis.find(sec)->second.size()==0) throw 1;

                //equation::print_vector(sec);cout<<endl;
                found=str.find("{",move);
                str=str.substr(found);
      //          cout<<str<<endl;
                vector<vector<t_index> > ord;
                s2vv(str.data(),ord);

                //print_vector(sec);cout<<endl;
                map<vector<t_index>,vector<vector<t_index> > >::iterator itr2=iih.find(sec);
                if (itr2!=iih.end()) {
                     map<pair<unsigned short,vector<t_index> >,vector<vector<t_index> > >::iterator itr=common::orderings.find(pair<unsigned short,vector<t_index> >(i,sec));
                     if (itr!=common::orderings.end())
                     itr->second=ord;
                }
            }


            found=str.find("SBasisL");
            if (found!=string::npos) {
                found=str.find(",");
                str=str.substr(found+2);
                vector<t_index> sec;
                s2v(str.data(),sec);
                //equation::print_vector(sec);
                found=str.find("=");
                str=str.substr(found+2);
                move=0;
                while(str[move]==' ') move++;
                str=str.substr(move);
                s2i(str.data(),n);
                //.cout<<n<<endl;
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
                //equation::print_vector(sec);
                //cout<<n<<endl;
                //equation::print_vector(sec);
                iis.insert(pair<vector<t_index>,vector<string> >(sec,is1));
                iim.insert(pair<vector<t_index>,vector<vector<vector<t_index > > > >(sec,im1));
                iih.insert(pair<vector<t_index>,vector<vector<t_index> > >(sec,ih1));
                iia.insert(pair<vector<t_index>,vector<vector<vector<t_index> > > >(sec,ia1));
                iiu.insert(pair<vector<t_index>,vector<vector<vector<t_index> > > >(sec,iu1));
            }
            found=str.find("SBasisD");
            if (found!=string::npos) {
                //cerr<<str<<endl;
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
                str=str.substr(str.find("{",found)+1);
                if (str[0]!='}') {
                    vector<t_index> v;
                    s2v(str.data(),v);
//                print_vector(sec);
  //              cout<<endl;

                //cout<<endl<<m-1<<endl;

                    {
                    map<vector<t_index>,vector<vector<t_index> > >::iterator itr=iih.find(sec);
                    if (itr!=iih.end())
                //cout<<(itr==iih.end())<<endl;
                    (itr->second)[m-1]=v;
                    }
                }
            }
            found=str.find("SBasisA");
            if (found!=string::npos) {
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
            found=str.find("SBasisH");
            if (found!=string::npos) {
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
                str=str.substr(str.find("{",move+1));
                move=s2v(str.data(),v);
                vv.push_back(v);
                str=str.substr(move+1);
                move=0;
                while(str[move]==' ') move++;
                str=str.substr(move);
                int shift;
                s2i(str.data(),shift);
                //cout<<shift;throw 1;
                for(int k=0;k!=vv[0].size();++k) vv[0][k]=vv[0][k]+(shift*vv[1][k]);
                //equation::print_2vector(vv);
                //equation::print_2vector(v);
                //equation::print_vector(v);


                {
                map<vector<t_index>,vector<vector<vector<t_index> > > >::iterator itr=iiu.find(sec);
                if (itr!=iiu.end())
                (itr->second)[m-1]=vv;
                }
                }

            }
            found=str.find("SBasisC");
            if (found!=string::npos) {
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
                //cout<< "ibp number = " <<m<<endl;
                found=str.find(",");
                str=str.substr(found+2);
                vector<t_index> v;
                move=s2v(str.data(),v);

                found=str.find("]");
                //str_p=str.substr(0,found-1);
                str=str.substr(found+4);
                //vector<t_index> v;
                /*while(found!=string::npos) {
                    s2i(str_p.data(),n);
                    v.push_back(n);
                    found=str_p.find(",");
                    str_p=str_p.substr(found+2);
                }*/

                for (it=str.begin();it<str.end();it++) {
                    if (*it=='[') *it='(';
                    if (*it==']') *it=')';
                }
/*

                cout<<m<<endl;
                equation::print_vector(sec);
                equation::print_vector(v);
                cout<<str<<endl;
                throw 1;
*/
                //equation::print_vector(sec);
                //cout<<m<<endl;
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


            str="";
        } else {str+=load_string;
        if (str==string("Null\n")) str=string("");}
    }

    //throw 1;


    vector<pair<string,vector<vector<t_index> > > >  ibps;
    for (unsigned int ii=0;ii<is.size();++ii) ibps.push_back(pair<string,vector<vector<t_index> > >(is[ii],im[ii]));
    for (map<vector<t_index>,vector<string> >::iterator itr=iis.begin();itr!=iis.end();++itr) {
        map<vector<t_index>,vector<vector<vector<t_index> > > >::iterator itr2=iim.find(itr->first);
        map<vector<t_index>,vector<vector<t_index> > >::iterator itr3=iih.find(itr->first);
        map<vector<t_index>,vector<vector<vector<t_index> > > >::iterator itr4=iia.find(itr->first);
        map<vector<t_index>,vector<vector<vector<t_index> > > >::iterator itr5=iiu.find(itr->first);
        //if ((itr3->second).size()!=(itr->second).size()) throw 1;
        vector<pair<pair<pair<string,vector<vector<t_index> > > ,vector<vector<t_index> > >,pair<vector<t_index>,vector<vector<t_index> > > > > sector_sbases;
        for (unsigned int ii=0;ii<itr->second.size();++ii) {


            //equation* pr=new equation((itr->second)[ii],temp);
            pair<string,vector<vector<t_index> > > pr((itr->second)[ii],(itr2->second)[ii]);
            //vector<t_index> aaa=(itr3->second)[i];
            sector_sbases.push_back(pair<pair<pair<string,vector<vector<t_index> > > ,vector<vector<t_index> > >,pair<vector<t_index>,vector<vector<t_index> > > >
               (pair<pair<string,vector<vector<t_index> > > ,vector<vector<t_index> > >(pr,(itr5->second)[ii]),
                pair<vector<t_index>,vector<vector<t_index> > >((itr3->second)[ii],(itr4->second)[ii])));
        }
        common::sbases.insert(pair<pair<unsigned short,vector<t_index> >,
                  vector<pair<
                         pair<pair<string,vector<vector<t_index> > > ,vector<vector<t_index> > >,
                         pair<vector<t_index>,vector<vector<t_index> > >
                         > >
                    >
                (pair<unsigned short,vector<t_index> >(i,itr->first),sector_sbases));
                  /*vector<pair<
                         pair<equation*,vector<vector<t_index> > >,
                         pair<vector<t_index>,vector<vector<t_index> > >
                   > >(sector_sbases)));*/
    }

    common::ibps.insert(pair<unsigned short,vector<pair<string,vector<vector<t_index> > > > >(i,ibps));
    //cerr<<"!"<<endl;
    vector<t_index> uuuu;
    uuuu.push_back(positive);
    for (vector<vector<vector<t_index> > >::iterator itr=local_symmetries.begin();itr!=local_symmetries.end();++itr) itr->push_back(uuuu);

    common::symmetries.insert(pair<unsigned short,vector<vector<vector<t_index> > > >(i,local_symmetries));

                vector<bool> ehandle_has_local;
                ehandle_has_local.push_back(false);
                ehandle_has_local.push_back(false);
                vector<vector<t_index> > all0=all_sectors(dimension,positive,positive_start);
                vector<vector<t_index> > all;
                all.reserve(all0.size());

                for(vector<vector<t_index> >::iterator ii=all0.begin();ii!=all0.end();ii++) {
                    if (common::sector_numbers.find(pair<unsigned short,vector<t_index> >(common::global_pn,*ii))==common::sector_numbers.end()) all.push_back(*ii);
                    //non-zero sectors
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
                     //   lowest=&(*ii);
                        if (common::sector_numbers.find(pair<unsigned short,vector<t_index> >(i,*lowest))==common::sector_numbers.end()) {
                            common::sector_numbers.insert(pair<pair<unsigned short,vector<t_index> >,unsigned short>(pair<unsigned short,vector<t_index> >(i,*lowest),j));
                            local_sectors.push_back(*lowest);
                            if (positive_index(*lowest)>common::abs_max_level) common::abs_max_level=positive_index(*lowest);
                            if (positive_index(*lowest)<common::abs_min_level) common::abs_min_level=positive_index(*lowest);
                            ehandle_has_local.push_back(false);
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
                        }
                    }
                }

                //virtual
                v=&(*all.rbegin());
                local_sectors.push_back(*v);


                ehandle_has_local.push_back(false);

                common::abs_max_sector=j-1;
                if (common::abs_min_level==0) {
                    cout<<"Non-zero zero sector";
                    throw 1;
                }
                //cout<<j<<"|"<<common::sector_numbers.size()<<endl;
                //throw 1;
                common::ehandle_has.insert(pair<unsigned short,vector<bool> >(i,ehandle_has_local));
                common::sectors.insert(pair<unsigned short,vector<vector<t_index> > >(i,local_sectors) );
            //TCHDB** evp=(TCHDB**)malloc(sizeof(TCHDB)*(local_sectors.size()));
//            for (int iii=0;iii!=local_sectors.size();++iii) evp[iii]=tchdbnew();


    for (map<pair<unsigned short,vector<t_index> >,vector<vector<t_index> > >::iterator itr=common::orderings.begin();itr!=common::orderings.end();++itr) {
        if (itr->first.first==i) {
            int sn=sector_number(itr->first.second);
           if (sn!=0) {
                double matrix[MAX_IND][MAX_IND];
                for (int ii=0;ii!=dimension;++ii) for (int jj=0;jj!=dimension;++jj) matrix[ii][jj]=itr->second[ii][jj];
                //for (int ii=0;ii!=dimension;++ii) {for (int jj=0;jj!=dimension;++jj) cout<<matrix[ii][jj]<<' ';cout<<"\n";}
             //   print_2vector(itr->second);
             //   cout<<endl;
                invers(matrix,dimension);
            //    cout<<"!"<<endl;
                vector<vector<t_index> > iord;
                for (int ii=0;ii!=dimension;++ii) {
                    vector<t_index> temp;
                    for (int jj=0;jj!=dimension;++jj) {
                                if ((double)(t_index)matrix[ii][jj]!=matrix[ii][jj]) {cout<<"bad inverse"<<endl;throw 1;}
                                temp.push_back((t_index)matrix[ii][jj]);
                        //cout<<matrix[ii][jj]<<' ';
                    }
                        iord.push_back(temp);
                        //cout<<"\n";
                }
                common::iorderings.insert(pair<pair<unsigned short,unsigned short>,vector<vector<t_index> > >
                        (pair<unsigned short,unsigned short>(itr->first.first,sn),iord));
                //cout<<sn;
            }
        }
    }




    fclose(file);



return true;
    //    problems.insert(pair<int,problem>(i,p));

  //  }
}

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

int parse_config(const char* filename,set<point*,indirect_more>&points,string& output) {

FILE* file;

file = fopen(filename,"r");
    string fermat;
    string variables;
    string database="temp/db";
    
    common::threads_number=0;
    bool started=false;
    if( file == 0 ) {cerr<<"No "<<filename<<", exiting!"<<endl; return 1;}
    char load_string[1000] = "none";
    int bucket_value=20;
    
    //default value
   /*  char* current = get_current_dir_name();
     fermat = (string)current+"/extra/ferl64/feris64";
     free(current);
    cout<<fermat<<endl;*/
   fermat=common::FIRE_folder+"../extra/ferl64/fer64";
   
    while (fgets( load_string, 1000 , file )) {
        string str=load_string;
        if (str.substr(0,7)=="#fermat") {
            int pos=7;
            while(str[pos]==' ') pos++;
            fermat=str.substr(pos);	    
            fermat[fermat.find('\n')]='\0';
        } else
        if (str.substr(0,8)=="#threads") {
            int pos=8;
            while(str[pos]==' ') pos++;
            str=str.substr(pos);
            s2i(str.data(),common::threads_number);
            if (common::f_number==0) common::f_number=common::threads_number;
            //cout<<threads;
        } else
        if (str.substr(0,9)=="#fthreads") {
            int pos=9;
            while(str[pos]==' ') pos++;
            str=str.substr(pos);
            s2i(str.data(),common::f_number);
            //cout<<threads;
        } else
        if (str.substr(0,10)=="#variables") {
            int pos=10;
            while(str[pos]==' ') pos++;
            variables=str.substr(pos);
            pos=0;
            while(pos!=variables.size()) {if(variables[pos]==',') variables[pos]='\n';pos++;}
            //variables[variables.find('\n')]='\0';
        } else
        if (str.substr(0,9)=="#database") {
            int pos=9;
            while(str[pos]==' ') pos++;
            database=str.substr(pos);
            database.erase(database.find('\n'));
        } else
        if (str.substr(0,7)=="#bucket") {
            int pos=7;
            while(str[pos]==' ') pos++;
            str=str.substr(pos);
            s2i(str.data(),bucket_value);
            cout<<"Bucket: "<<bucket_value<<" for coordinates database and "<<bucket_value-4<<" for sector databases"<<endl;            
        } else
        if (str.substr(0,7)=="#memory") {
          //  bucket_value = 104;
	    //common::buckets[0]=bucket_value;
	    common::memory_db=true;
	    cout<<"Active databases will be stored in RAM"<<endl;
        } else
        if (str.substr(0,6)=="#start") {
            if (started) {cerr<<"extra #start directive, exiting"<<endl;return 1;}
                if(fermat=="") {cerr<<"No proper #fermat setting, exiting"<<endl;return 1;}
                if(variables=="") {cerr<<"No proper #variables setting, exiting"<<endl;return 1;}
                if (database=="") {cerr<<"No proper #database setting, exiting"<<endl;return 1;}

                if(bucket_value<=0) {cerr<<"No proper #bucket setting, exiting"<<endl;return 1;}
                if(common::threads_number<=0) {cerr<<"No proper #threads setting, exiting"<<endl;return 1;}
                //if (ini_calc(threads,fermat.c_str(),variables.c_str(),'|')!=0) {cerr<<"Error starting fermat, exiting"<<endl;return 1;}
                //cout<<fermat.c_str()<<endl;
                if (iniCalc(fermat.c_str(),variables.c_str(),common::f_number)!=0) {cerr<<"Error starting fermat, exiting"<<endl;return 1;}



                for (int i=0;i!=common::f_number;++i) {
                    sem_init(equation::f_submit_sem+i, 0, 0);
                    sem_init(equation::f_receive_sem+i, 0, 0);
                    //params2[i].thread_number=i;
                    params2[i].fermat_number=i;
                    pthread_create( &(equation::f_threads[i]), NULL, f_worker, (void*) (&(params2[i])));
                }


                umask(0);
                if (database[database.size()-1]=='/') database=database.substr(0,database.size()-1);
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
                common::path=database+"/";
                clear_database(0);
		if (common::memory_db) remove((common::path+int2string(0)+".tmp").c_str());
               common::buckets[0]=bucket_value;		
		open_database(&point::pdbhandle,common::msiz,0);



                started=true;
        } else {
            if (!started) {cerr<<"#start directive missing, exiting"<<endl;return 1;}
            if (str.substr(0,7)=="#folder") {
	      int pos=7;
	      while(str[pos]==' ') pos++;
              str=str.substr(pos);
                //cout<<str<<endl;
              str.erase(str.find('\n'));
	      folder = str;
	    }
            if (str.substr(0,8)=="#problem") {
                int pos=8;
                int pn;
                while(str[pos]==' ') pos++;
                str=str.substr(pos);
                //cout<<str<<endl;
                str.erase(str.find('\n'));
                const char* r=str.data();
                //cout<<r<<endl;
                int move=s2i(r,pn);
                if (((int) (unsigned short) pn)!=pn) {cerr<<"Incorrect problem number, exiting"<<endl;return 1;}
                while (*(r+move)==' ') move++;
                //cout<<r+move<<1<<endl;
                //cout<<move<<endl;
                if (!add_problem(pn,(const char*)(((string)(r+move))).c_str())) return 1;
		
                for (int i=common::abs_min_sector;i!=common::abs_max_sector+1;i++) {
                    clear_database(i);
                    common::points_open[i]=false;
                    common::buckets[i]=bucket_value-4;
		    if (common::memory_db) remove((common::path+int2string(i)+".tmp").c_str());
                    //open_database(common::points+i,common::msiz,i);
                }

            }
            if (str.substr(0,6)=="#rules") {
                int pos=6;
                while(str[pos]==' ') pos++;
                str=str.substr(pos);
                str.erase(str.find('\n'));
                const char* r;
		 if (str.data()[0]=='/') r=str.data(); else r=(folder+str).data();
                if (!add_rules(r)) return 1;
            }
            if (str.substr(0,7)=="#lbases") {
                int pos=7;
                while(str[pos]==' ') pos++;
                str=str.substr(pos);
                str.erase(str.find('\n'));
		const char* r;
                if (str.data()[0]=='/') r=str.data(); else r=(folder+str).data();
                if (!add_lbases(r)) return 1;
            }
            if (str.substr(0,7)=="#output") {
                int pos=7;
                while(str[pos]==' ') pos++;
                str=str.substr(pos);
                if (str.find('\n')!=string::npos) str.erase(str.find('\n'));
                if (str.data()[0]=='/') output=str; else output=folder+str;		
                common::only_masters=false;
            }
            if (str.substr(0,8)=="#masters") {
                int pos=8;
                while(str[pos]==' ') pos++;
                str=str.substr(pos);
                if (str.find('\n')!=string::npos) str.erase(str.find('\n'));
                if (str.data()[0]=='/') output=str; else output=folder+str;		
                common::only_masters=true;
            }
            if ((str.substr(0,9)=="#prefered ") || (str.substr(0,10)=="#preferred")) {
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
                contents=contents.substr(contents.find("{")+1);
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
                    //equation::print_vector(v);
                    //if (sector_number(i,sector(v))==0) cout<<"!!!!!!!!!!!!"; else {
                        point::shift=0;
                        point* p=point_reference(v);
                        point::shift=1;
//                        p->set_needed();
                        //if (p!=NULL) points.insert(p);
                    //}
                    while(all[move]==' ') move++;
                    if(all[move]!='}') throw 1;
                    move++;
                    while(all[move]==' ') move++;
                    if(all[move]=='}') break;
                    if(all[move]!=',') throw 1;
                    move++;
                }
            }
            if (str.substr(0,10)=="#integrals") {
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
                contents=contents.substr(contents.find("{")+1);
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
                    //equation::print_vector(v);
                    //if (sector_number(i,sector(v))==0) cout<<"!!!!!!!!!!!!"; else {
                        point* p=point_reference(v);
                    if (p!=NULL) {
                        points.insert(p);
                        int level=positive_index(common::sectors.find(common::global_pn)->second[p->s_number()]);
                        int sector=p->s_number();
                        if (level>common::max_level) common::max_level=level;
                        if (sector>common::max_sector) common::max_sector=sector;
                    }
                    equation::initial.insert(pair<vector<t_index>,point*>(v,p)); //mapping from requested vectors to our points
                    //}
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



                for (int i=common::abs_min_sector;i!=common::abs_max_sector+1;i++) {
                    common::db_size1[i]=0;
                    common::db_size2[i]=0;
                    common::db_size3[i]=0;
                    //close_database(common::points+i,i);
                }

return 0;

}
