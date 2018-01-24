#include "point.h"
#include "common.h"

/* point.cpp by Alexander Smirnov
 * This file is a part of the FIRE package
 * It contains the basic point class corresponding to a Feynman integral
 */


vector<set<vector<t_index> > > point::preferred;
vector<set<point_fast > > point::preferred_fast;
// numbered with sector numbers

bool point::print_g = false;


// we had to move them here to avoid circular dependencies
map<pair<unsigned short,unsigned short>,vector<pair<vector<t_index>,vector<pair<vector<pair<COEFF,        point_fast > >,t_index> > > > > point::ibases;
//           pn             sector       variants    permutation    product     sum         coefficient   indices       powers

map<pair<unsigned short,unsigned short>,pair<vector<t_index>,vector<pair<vector<pair<COEFF,       point_fast > >,t_index> > > > point::dbases;
//           pn             sector           permutation    product     sum         coefficient   indices       powers


point_fast::point_fast() {
    memset(buf,0,MAX_IND);
}
point_fast::~point_fast() {
}
point_fast& point_fast::operator=(const point_fast& p) {
    memcpy(buf,p.buf,MAX_IND);
}
point_fast::point_fast(const point& p) {
    memset(buf,0,MAX_IND);
    vector<t_index> v = p.get_vector();
    t_index* pos=buf;
    for (vector<t_index>::iterator itr = v.begin(); itr!=v.end(); ++itr,++pos) *pos=*itr;
}
point_fast::point_fast(const vector<t_index>& v) {
    memset(buf,0,MAX_IND);
    t_index* pos=buf;
    for (vector<t_index>::const_iterator itr = v.begin(); itr!=v.end(); ++itr,++pos) *pos=*itr;
}
point_fast::point_fast(const point_fast& p) {
    memcpy(buf,p.buf,MAX_IND);
}
bool operator==(const point_fast &p1,const point_fast &p2) {
    return !memcmp(p1.buf,p2.buf,MAX_IND);
}
bool operator!=(const point_fast &p1,const point_fast &p2) {
    return memcmp(p1.buf,p2.buf,MAX_IND);
}
bool operator<(const point_fast &p1,const point_fast &p2) {
    return (memcmp(p1.buf,p2.buf,MAX_IND)<0);
}
bool operator<=(const point_fast &p1,const point_fast &p2) {
    return (memcmp(p1.buf,p2.buf,MAX_IND)<=0);
}
point_fast operator+(const point_fast &p1,const point_fast &p2) {
    point_fast result;
    const t_index* pos1 = p1.buf;
    const t_index* pos2 = p2.buf;
    for (unsigned short i=0;i!=MAX_IND;++i,++pos1,++pos2) result.buf[i] = *pos1+*pos2;
    return result;
}

SECTOR point_fast::sector_fast(size_t max) const{
    SECTOR result = 0;
    const t_index* pos_begin = this->buf;
    const t_index* pos_end = this->buf + max;
    while (pos_begin!=pos_end) {
        if ((*pos_begin)>0) result = ((result<<1) ^ 1) ; else result=result<<1;
        ++pos_begin;
    }
    return result;
}

point_fast point_fast::degree(size_t max) const {
    point_fast result;
    const t_index* pos_old = this->buf;
    t_index* pos_new = result.buf;
    for (size_t i=0;i!=max;++i,++pos_new,++pos_old) if ((*pos_old)>0) *pos_new = (*pos_old)-1; else *pos_new = -(*pos_old);
    return result;
}

bool over_fast(const point_fast l,const point_fast r) {
    for(unsigned int i=0;i!=MAX_IND;++i) if (l.buf[i]<r.buf[i]) return false;
    return true;
}









point::point(const point& p) {
    ((uint64_t *)this)[2] = ((uint64_t *)p.ww)[2];
    ((uint64_t *)this)[1] = ((uint64_t *)p.ww)[1];
    ((uint64_t *)this)[0] = ((uint64_t *)p.ww)[0];
}
point& point::operator=(const point& p) {
    h1 = p.h1;
    memcpy(ww,p.ww,MAX_IND);
}
point::point() {
    h1 = 0;
    memset(ww,0,MAX_IND);
}


int point::level() {
    return positive_index(common::ssectors[s_number()]);
}

/* main point constructor by a vector v
 * if v is longer, ther sector_number can't find it and returns 1, hence it is a special point
 */
point::point(const vector<t_index>& v,virt_t virt,SECTOR ssector) {


    memset(ww,0,MAX_IND);

    unsigned int size=v.size();

    unsigned int i;

    SECTOR s = ssector;
    if (s==-1) s = sector_fast(v);
    unsigned short sn= common::sector_numbers_fast[s];

    h1=(((uint64_t) sn) << 1);

    if (sn==0) {
        //print_vector(s);
        cout<<s<<endl;
        cout<<endl<<"Sector 0"<<endl<<"Possible error in symmetries"<<endl;
        throw 1;
    }



    if (virt!=0) {
        ww[MAX_IND-1]=0;
        *((virt_t *)(ww+MAX_IND-5))=(virt);
        return;
    }



    if ((sn==1) || (sn==common::virtual_sector)) {
        //we save length-1 -> we don't need MAX_IND+1
        unsigned int n=v.size();
        unsigned int step = 0;
        if (sn==1) ++step;
        // sector 1 is a dirty trick. it appears only when a longer vector is sent.
        // this happens in case of rules and also zero integrals
        // sector 1 means no symmetries, no orderings, and we save the vector itself
        // but first we remove the first member that resulted in leading to sector 1
        for (unsigned int i=0;i!=n;++i) {
            ww[MAX_IND-i-1]=(common::small ? 8 : 128)+v[i+step];
        }
        //if (n!=MAX_IND) ww[MAX_IND-n-1]=255;
    } else {

        t_index* ordering_now = common::orderings_fast[s];
        t_index degrees[MAX_IND];
        t_index* pos = (t_index *)degrees;
        for (vector<t_index>::const_iterator i=v.begin();i!=v.end();++pos,++i) if ((*i) > 0) *pos = (*i)-1; else *pos = -(*i);
//        vector<t_index> d=degree(v);
        //unsigned int n=ordering_now.size();
        for (unsigned int i=0;i!=size;++i) {
            unsigned char pr=1;  // it should be at least 1 to be higher than virtual
            for (unsigned int j=0;j!=size;++j) {
                pr+=ordering_now[i*common::dimension + j]*(degrees[j]);
            }
            ww[MAX_IND-i-1]=pr;
        }
        if (preferred[sn].find(v) == preferred[sn].end()) h1=h1 | ((unsigned short) 1);

        //if (size!=MAX_IND) ww[MAX_IND-size-1]=255;
    }

}


/* constructor from point_fast
*/
point::point(const point_fast& pf,unsigned short n,virt_t virt,SECTOR ssector) {


    memset(ww,0,MAX_IND);

    unsigned int size=n;

    unsigned int i;

    SECTOR s = ssector;
    if (s==-1) s = pf.sector_fast(n);
    unsigned short sn= common::sector_numbers_fast[s];

    h1=(((uint64_t) sn) << 1);

    if (sn==0) {
        //print_vector(s);
        cout<<s<<endl;
        cout<<endl<<"Sector 0"<<endl<<"Possible error in symmetries"<<endl;
        throw 1;
    }



    if (virt!=0) {
        ww[MAX_IND-1]=0;    // it should be 0 since virt should be smaller than other. for other we will add at least 1
        *((virt_t *)(ww+MAX_IND-5))=(virt);
        return;
    }



    if ((sn==1) || (sn==common::virtual_sector)) {
        //we save length-1 -> we don't need MAX_IND+1
        //unsigned int n=v.size();
        if (sn==1) n--;
        for (unsigned int i=0;i!=n;++i) {
            ww[MAX_IND-i-1]=(common::small ? 8 : 128)+pf.buf[i];
        }
        //if (n!=MAX_IND) ww[MAX_IND-n-1]=255;
    } else {

        t_index* ordering_now = common::orderings_fast[s];
        //t_index degrees[MAX_IND];
        //t_index* pos = (t_index *)degrees;
        //for (vector<t_index>::const_iterator i=v.begin();i!=v.end();++pos,++i) if ((*i) > 0) *pos = (*i)-1; else *pos = -(*i);
        point_fast degrees = pf.degree(n);

        // size should be equal to common::dimension in this case
        t_index* pos = ordering_now;
        for (unsigned int i=0;i!=size;++i) {
            unsigned char pr=0;
            ww[MAX_IND-i-1] = 1; // to be higher than virtual anyway even for preffered
            for (unsigned int j=0;j!=size;++j) {
                if (*pos++) ww[MAX_IND-i-1]+=(degrees.buf[j]);
            }
        }

        if (preferred_fast[sn].find(pf) == preferred_fast[sn].end()) h1=h1 | ((unsigned short) 1);
        //h1=h1 | ((unsigned short) 1);

        // if (size!=MAX_IND) ww[MAX_IND-size-1]=255;
    }

}



point::point(char* buf) {
    char* str = (char*) this;
    for (unsigned int i=0;i!=24;++i) {
      str[i] = (buf[i]<<4) ^ (buf[i+24] & 15);
    }
}

void point::safe_string(char* buf) const {
    char* str = (char*) this;
    for (unsigned int i=0;i!=24;++i) {
      buf[i] = (str[i]>>4)|64;
      buf[i+24] = (str[i]&15)|64;
    }
}


string point::number() const {
    stringstream ss (stringstream::out);

    ss  << h1;

    for (int i=0;i!=common::dimension;++i) {
	ss << std::setfill('0') << std::setw(3) << ((int)((unsigned char *)ww)[MAX_IND-i-1]-1); //128
    }

    return ss.str();
}



// equal points
bool operator==(const point &p1,const point &p2) {
    if (((uint64_t*)p1.ww)[2]^((uint64_t*)p2.ww)[2])  return false;
    if (((uint64_t*)p1.ww)[1]^((uint64_t*)p2.ww)[1])  return false;
    if (((uint64_t*)p1.ww)[0]^((uint64_t*)p2.ww)[0])  return false;
    return true;
}

// unequal points
bool operator!=(const point &p1,const point &p2) {
    return (!(p1==p2));
}


// we compare points first by h1, then by virtuality, then by the ww vector
bool operator<(const point &p1,const point &p2) {
    // it's a tricky compare
    // vectors are interpreted by ints, so direction is backwards to agree with memory orderings
    // h1 that used to be in compare stands in memory after buf[22], so plays the role of top 2 bytes.
    // MAX_IND = 22 it principally important now

    if (((uint64_t*)p1.ww)[2]^((uint64_t*)p2.ww)[2]) {
        if (((uint64_t*)p1.ww)[2]<((uint64_t*)p2.ww)[2]) {return(true);}
        //cout<<"no"<<endl;
        return false;
    }
    if (((uint64_t*)p1.ww)[1]^((uint64_t*)p2.ww)[1]) {
        if (((uint64_t*)p1.ww)[1]<((uint64_t*)p2.ww)[1]) {return(true);}
        //cout<<"no"<<endl;
        return false;
    }
    if (((uint64_t*)p1.ww)[0]<((uint64_t*)p2.ww)[0]) {return(true);}
    return false;
}

bool operator<=(const point &p1,const point &p2) {
    return(p1==p2 || p1<p2);
}



// output
ostream& operator << (ostream& out,const point& p) {

              out << (point::print_g ? "G[" : "{" ) << common::global_pn << ",{";
              unsigned int it=0;
              if (p.virt()) {
                    out<<p.s_number()<<",";
                  out<<((((virt_t*)(p.ww+MAX_IND-5))[0]));
              } else {
                vector<t_index> v=p.get_vector();
                out<<(int)v[it];
                for (it++;(it!=v.size());it++) out << "," << (int)(v[it]);
              }
                out << "}" << (point::print_g ? "]" : "}" ) ;



              return out;
}



// get the real coordinates (here we use the inverse ordering)
vector<t_index> point::get_vector() const {
    unsigned short sn=s_number();
    vector<t_index> result;
    if ((sn==1) || (sn==common::virtual_sector)) {
        for (int i=0;i!=common::dimension;i++) {
            result.push_back(((char)ww[MAX_IND-i-1])+(common::small ? 8 : 128));
        }
    } else {
        vector<vector<t_index> >& iordering=common::iorderings.find(pair<unsigned short,unsigned short>(common::global_pn,sn))->second;
        vector<t_index> ssector=common::ssectors[sn];
        int l=iordering.size();
        for (int i=0;i!=l;++i) {
            t_index z=0;
            if (!virt()) {
                for (int j=0;j!=l;++j) {
                    if (iordering[i][j]==1) z+=(ww[MAX_IND-j-1]-1);else if (iordering[i][j]==-1) z-=(ww[MAX_IND-j-1]-1); //128
                }
            }
            if (ssector[i]==1) z++; else z=-z;
            result.push_back(z);
        }
    }
    return result;
}



set<point_fast> level_points_fast(unsigned short dimension,point_fast s,const unsigned int pos,const unsigned int neg) {
    if ((pos==0) && (neg==0)) {
        set<point_fast> r;
        r.insert(s);
        return(r);
    }
    if (neg>0) {
        set<point_fast> old=level_points_fast(dimension,s,pos,neg-1);
        set<point_fast> r;
        for (set<point_fast>::const_iterator itr=old.begin();itr!=old.end();++itr) {
            point_fast p=*itr;

            for (unsigned int i=0;i<dimension;++i) {
                if(p.buf[i]<=0) {
                    point_fast p2 = p;
                    p2.buf[i]--;
                    r.insert(p2);
                }
            }
        }
        return r;
    }
    set<point_fast> old=level_points_fast(dimension,s,pos-1,neg);
    set<point_fast> r;
    for (set<point_fast>::const_iterator itr=old.begin();itr!=old.end();++itr) {
        point_fast p=*itr;
        for (unsigned int i=0;i<dimension;++i) {
            if(p.buf[i]>0) {
                point_fast p2 = p;
                p2.buf[i]++;
                r.insert(p2);
            }
        }
    }
    return r;

}
