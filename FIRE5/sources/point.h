#ifndef _points_h_
#define _points_h_

#include "common.h"

#define virt_t uint32_t
#include <semaphore.h>



class point{
 public:

//    static TCHDB* phandle;
    static KCDB* pdbhandle;
//    static map<pair<int,vector<t_index> >,point*> p2i;
//    static set<point*> masters;
//    static vector<point* > points;
//    static virt_t virt_counter;

static unsigned char shift;


    ~point();
    point();
    point(const point&);
    point& operator=(const point&);
    point(const vector<t_index>&,virt_t virt=0);

    //unsigned short s_number() const {return ((unsigned short*)(&h1))[2];}
    unsigned short s_number() const {return (h1>>1);}
    bool virt() const {return (ww[0]==-126);}

// needed_and_level
//low 4 bits = level
// next 3: used for needed
// if 0, then not needed
// if 7, then absolutely needed
// from 1 to 6 - needed up to level+shift-1

// top bit - should be for empty

//240-128=112 - mask for needed shift
//15+128=143 - mask for opposite

    bool is_needed() const {return ((needed_and_level&(unsigned char)112)!=0);}
    int needed_up_to_level() {
        int temp=(int)((needed_and_level&(unsigned char)112)>>4);
        if (temp==0)
            return 0;
        if (temp==7)
            return MAX_IND;
        else
            return level()+temp-1;
    }
    void set_needed(int level_from,unsigned short sec) {
        int temp=level_from-level();
        if (temp>6) {
    //       cout<<"Level from too big"<<endl;
    //        cout<<*this<<endl;
    //        throw 1;
            temp=6;
        }
        if (temp<0) {
            cout<<"Level from too small"<<endl;
            cout<<*this<<endl;
            throw 1;
        }

        if (level_from>needed_up_to_level()) needed_and_level=  (needed_and_level&(unsigned char)143)|(((unsigned char)temp+1)<<4);

        //if (needed_up_to[level()]<level_from) needed_up_to[level()]=level_from;

        if (sec!=0) needed_for[sec].insert(s_number());
    }
    int level() {return (needed_and_level&(unsigned char)15);}




    vector<t_index> get_vector() const;



    friend bool operator==(const point&,const point&);
    friend bool operator<=(const point&,const point&);
    friend bool operator<(const point&,const point&);
    friend ostream & operator << (ostream &,const point &);

    bool is_empty() const {return (needed_and_level&(unsigned char)128);}


    unsigned short h1;           //2
    unsigned char needed_and_level;            //1
    t_index ww[MAX_IND];   //21

  //  unsigned short length; //2
//    bool empty;


};                    //sum: 32  - which makes it 32 for class member
                // the order is significant! - 64ints are 8-byte-aligned.



//virtual should be less than all others, then shift matters, then normal comparing
#endif
