/* point.h by Alexander Smirnov
 * This file is a part of the FIRE package
 * It contains the basic point class corresponding to a Feynman integral
 */


#ifndef _points_h_
#define _points_h_

#include "common.h"

#define virt_t uint32_t
#include <semaphore.h>



class point{
 public:

    static KCDB* pdbhandle;
    static unsigned char shift;


    ~point();
    point();
    point(const point&);
    point& operator=(const point&);
    point(const vector<t_index>&,virt_t virt=0);

/* h1 
 * 15 top bits for the sector number
 * 1 bit for the "shift" value at the moment of point initializations
 * hence some points are lower (virt among them)
 * virtual points are not real integrals, but some masking expressions of tails in lower sectors
 */      
   unsigned short h1;           //2
    
/* needed_and_level
 * low 4 bits = level
 * next 3: used for needed
 * if 0, then not needed
 * if 7, then absolutely needed
 * from 1 to 6 - needed up to level+shift-1
 * top bit - should be for empty
 *
 *240-128=112 - mask for needed shift
 *15+128=143 - mask for opposite
*/   
    unsigned char needed_and_level;            //1
    
/* ww
 * for normal points it stores the point degrees already multiplied by the ordering matrix;
 * the terminator is 127
 * for virtual points it starts with -126, then has 4 bits for the virtual number, then has 127 as a separator
 */    
    t_index ww[MAX_IND];   //21

    // only 24 bytes now!!!
    
    // retriev the sector number from h1
    unsigned short s_number() const {return (h1>>1);}
    
    // whether the point is virtual
    bool virt() const {return (ww[0]==-126);}

    // retrieve whether the point is needed
    bool is_needed() const {return ((needed_and_level&(unsigned char)112)!=0);}
    
    // the level up to the point is needed
    int needed_up_to_level() {
        int temp=(int)((needed_and_level&(unsigned char)112)>>4);
        if (temp==0)
            return 0;
        if (temp==7)
            return MAX_IND;
        else
            return level()+temp-1;
    }
    
    // set the needed up to value
    void set_needed(int level_from,unsigned short sec) {
        int temp=level_from-level();
        if (temp>6) {
            temp=6;
        }
        if (temp<0) {
            cout<<"Level from too small"<<endl;
            cout<<*this<<endl;
            throw 1;
        }

        if (level_from>needed_up_to_level()) needed_and_level=  (needed_and_level&(unsigned char)143)|(((unsigned char)temp+1)<<4);

        if (sec!=0) needed_for[sec].insert(s_number());
    }
    
    // the level of the point
    int level(); //{return (needed_and_level&(unsigned char)15);}

    // get the real point indices
    vector<t_index> get_vector() const;

    // whether the point is empty (has no equation stored - either not yet, or it is a master)
    bool is_empty() const {return (needed_and_level&(unsigned char)128);}

    friend bool operator==(const point&,const point&);
    friend bool operator<=(const point&,const point&);
    friend bool operator<(const point&,const point&);
    friend ostream & operator << (ostream &,const point &);
};                    

//virtual should be less than all others, then shift matters, then normal comparing
#endif
