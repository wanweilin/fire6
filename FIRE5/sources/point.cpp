#include "point.h"
#include "common.h"

/* point.cpp by Alexander Smirnov
 * This file is a part of the FIRE package
 * It contains the basic point class corresponding to a Feynman integral
 */

// separate handler for database 0
KCDB* point::pdbhandle;

/* a global static variable used at point generation and changed only by the parser
 * a shift equal to zero make the point have a smaller weight and hence it is more prefferable
 * as a master
 */
unsigned char point::shift=1;

// no, we do not need copy constructors or similar
point::point(const point& p) {
    throw 1;
}
point& point::operator=(const point& p) {
    throw 1;
}
point::point() {
    cout<<"Empty point constructor"<<endl;
    throw 1;
}


int point::level() {
    return positive_index(common::sectors.find(common::global_pn)->second[s_number()]);
}

/* main point constructor by a vector v 
 * if v is longer, ther sector_number can't find it and returns 1, hence it is a special point
 */
point::point(const vector<t_index>& v,virt_t virt) {

    unsigned int size=v.size();

    unsigned int i;

    vector<t_index> s=sector(v);
    unsigned short sn=sector_number(s);
    h1=(((uint64_t) sn) << 1);

    if (sn==0) {
        print_vector(s);
        cout<<endl<<"Sector 0"<<endl<<"Possible error in symmetries"<<endl;
        throw 1;
    }

    __sync_fetch_and_add(&common::points_cur,1);
    __sync_fetch_and_add(&common::points_total,1);
    common::points_max=max(common::points_max,common::points_cur);

    if (virt!=0) {

        __sync_fetch_and_add(&common::virt_cur,1);
        __sync_fetch_and_add(&common::virt_total,1);
        common::virt_max=max(common::virt_max,common::virt_cur);
        ww[0]=-126;
        *((virt_t *)(ww+1))=virt;
        ww[5]=127;
        needed_and_level=positive_index(common::sectors.find(common::global_pn)->second[s_number()]);
        if (needed_and_level>=16) {
            cout<<"Level too big!"<<endl;
            throw 1;
        }
        needed_and_level+=128;
        return;
    }



    if ((sn==1) || (sn==common::virtual_sector)) {
        //we save length-1 -> we don't need MAX_IND+1
        unsigned int n=v.size();
        if (sn==1) n--;
        for (unsigned int i=0;i!=n;++i) {
            ww[i]=v[i];
        }
        if (n!=MAX_IND) ww[n]=127;
        needed_and_level=0;
        needed_and_level+=128;
    } else {
        vector<vector<t_index> >& ordering_now=ordering(s);
        vector<t_index> d=degree(v);
        unsigned int n=ordering_now.size();
        bool all_zero=true;
        for (unsigned int i=0;i!=n;++i) {
            unsigned char pr=0;
            for (unsigned int j=0;j!=n;++j) {
                pr+=ordering_now[i][j]*(d[j]);
            }
            ww[i]=pr;
            if (pr!=0) all_zero=false;
        }
        if (!all_zero) h1=h1 | ((unsigned short)  point::shift);

        if (n!=MAX_IND) ww[n]=127;
        needed_and_level=positive_index(common::sectors.find(common::global_pn)->second[s_number()]);
        if (needed_and_level>=15) {  //15 is ok, but we do not enumerate those
            cout<<"Level too big!"<<endl;
            throw 1;
        }
        needed_and_level+=128;
    }

 }




// equal points
bool operator==(const point &p1,const point &p2) {

    if (p1.h1!=p2.h1) return false;
    for (int i=0;((i!=MAX_IND) && (p1.ww[i]!=127) && (p2.ww[i]!=127)) ;++i) {
        if (p1.ww[i]!=p2.ww[i]) return false;
    }
    return true;
}


// we compare points first by h1, then by virtuality, then by the ww vector
bool operator<(const point &p1,const point &p2) {
    if (p1.h1<p2.h1) {return(true);}
    if (p1.h1>p2.h1) {return(false);}

    if ((p1.virt()) && (!p2.virt())) return true;
    if ((p2.virt()) && (!p1.virt())) return false;

    if (p1.virt() && p2.virt()) {
       virt_t v1=(*((virt_t*)(p1.ww+1)));
       virt_t v2=(*((virt_t*)(p2.ww+1)));
       return (v1<v2);
    }

    for (unsigned int i=0;((i!=MAX_IND) && (p1.ww[i]!=127) && (p2.ww[i]!=127));++i) {
        if (p1.ww[i]<p2.ww[i]) {return(true);}
        if (p1.ww[i]>p2.ww[i]) {return(false);}
    };
    
    return false;
}

bool operator<=(const point &p1,const point &p2) {
    return(p1==p2 || p1<p2);
}



// output
ostream& operator << (ostream& out,const point& p) {

              out << "{" << common::global_pn << ",{";
              unsigned int it=0;
              if (p.virt()) {
                    out<<"sector "<<p.s_number();
                  out<<" - virtual "<<(((virt_t*)(p.ww+1))[0]);
              } else {
                vector<t_index> v=p.get_vector();
                out<<(int)v[it];
                for (it++;(it!=v.size());it++) out << "," << (int)(v[it]);
              }
                out << "}}";



              return out;
}

// destructor for statistics
point::~point() {
    __sync_fetch_and_add(&common::points_cur,-1);
    if (virt()) __sync_fetch_and_add(&common::virt_cur,-1);
}


// get the real coordinates (here we use the inverse ordering)
vector<t_index> point::get_vector() const {
    unsigned short sn=s_number();
    vector<t_index> result;
    if ((sn==1) || (sn==common::virtual_sector)) {
        for (int i=0;((i!=MAX_IND) && (ww[i]!=127));i++) {
            result.push_back(ww[i]);
        }
    } else {
        vector<vector<t_index> >& iordering=common::iorderings.find(pair<unsigned short,unsigned short>(common::global_pn,sn))->second;
        map<unsigned short,vector<vector<t_index> > >::iterator pr=common::sectors.find(common::global_pn);
        if (pr==common::sectors.end()) {
         cerr<<"Impossible error"<<endl;
         throw 1;
        }
        vector<t_index> ssector=common::sectors.find(common::global_pn)->second[sn];
        int l=iordering.size();
        for (int i=0;i!=l;++i) {
            t_index z=0;
            if (!virt()) {
                for (int j=0;j!=l;++j) {
                    if (iordering[i][j]==1) z+=ww[j];else if (iordering[i][j]==-1) z-=ww[j];
                }
            }
            if (ssector[i]==1) z++; else z=-z;
            result.push_back(z);
        }
    }
    return result;    
}


