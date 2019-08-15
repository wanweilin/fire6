/** @file equation.inl
 *  @author Alexander Smirnov
 *
 *  This file is a part of the FIRE package.
 */


template<class I>
void p_set(const point &p, unsigned int n, I termsB, I termsE, unsigned char level, unsigned short fixed_database_sector) {
    unsigned short dsector = (fixed_database_sector == 0) ? p.s_number() : fixed_database_sector;
    unsigned int string_size = 0;
#ifdef PRIME
    string_size = n * sizeof(unsigned long long); // we will just put our number into the buffer
#else
    for (auto itr = termsB; itr != termsE; ++itr) {
        string_size += (itr->second.s.size() + 1);
    }
#endif
    char *buf = (char *) malloc(7 + n * sizeof(point) + string_size + 1); // starting with 2 bytes for the size of buf itself
    // that's the maximal buffer size; the real size will be actually smaller, but it will be allocated by kc itself

    // the structure of the buffer
    // 1) the size of the buffer after item 1, 4 bytes
    // 2) n, 2 bytes
    // 3) level, 1 byte
    // 4) types of lower points, n/4 bytes in case of small, nothing otherwise
    // 5) points, differs in case of small, 24*n otherwise
    // 6) coeffs, 8*n in case of prime, string_size otherwise
    // 7) the 0 symbol, just in case

    if (!buf) {
        cout<<"Cannot malloc in p_set"<<endl;
        throw 1;
    }

    ((unsigned short *) buf)[2] = n; // bytes 5 and 6
    ((unsigned char *) buf)[6] = level; // byte 7

    unsigned int points_size;
    if (common::small) {
        unsigned char *poss = (unsigned char *) buf + 7 - 1;
        unsigned char *posp = (unsigned char *) buf + 7 + (n >> 2) + ((n & 3) ? 1 : 0); // the number of bytes needed to have 2 bit per point
        unsigned short i = 8; // cycles through the internal 4-loop
        for (auto itr = termsB; itr != termsE; ++itr) {
            if (i == 8) {
                ++poss;
                *poss = 0;
                i = 0;
            }
            if (itr->first.s_number() != p.s_number()) {
                *poss ^= (3) << i; // lower sector point
#ifdef SMALL_POINT
                unsigned short size = (2 + ((common::dimension + 1) >> 1) + ((common::dimension + 1) & 1));
                memcpy(posp,((unsigned char *) &itr->first) + sizeof(point) - size, size);
                posp += size;
#else
                for (unsigned short k = 0; k != (common::dimension >> 1) + (common::dimension & 1); ++k) {
                    posp[k] = ((unsigned char *) &itr->first)[MAX_IND - (k << 1) - 1] ^
                              (((unsigned char *) &itr->first)[MAX_IND - (k << 1) - 2] << 4); // making it compact
                }
                *(unsigned short *) (posp + (common::dimension >> 1) + (common::dimension & 1)) = itr->first.h1();
                posp += (2 + (common::dimension >> 1) + (common::dimension & 1)); // half dimension + space for h1
#endif
            } else if (itr->first.virt()) {
                *poss ^= (2) << i; // virtual point
                *(uint32_t *) posp = *(uint32_t *) (itr->first.ww + sizeof(point) - 7); // that's where the virtual number is stored
                posp += 4; // only storing the virtual number
            } else {
                // standard points in the same sector
                *poss ^= (itr->first.h1() & 1) << i; // the bit indicating its priority, the high bit is 0
#ifdef SMALL_POINT
                unsigned short size = ((common::dimension + 1) >> 1) + ((common::dimension + 1) & 1);
                memcpy(posp,((unsigned char *) &itr->first) + sizeof(point) - size - 2, size);
                posp += size;
#else
                for (unsigned short k = 0; k != (common::dimension >> 1) + (common::dimension & 1); ++k) {
                    posp[k] = ((unsigned char *) &itr->first)[MAX_IND - (k << 1) - 1] ^
                              (((unsigned char *) &itr->first)[MAX_IND - (k << 1) - 2]
                                      << 4);  // similar to lower points but we do not store h1
                }
                posp += ((common::dimension >> 1) + (common::dimension & 1)); // half dimension
#endif
            }
            i += 2;
        }
        points_size = posp - ((unsigned char *) buf + 7);
    } else {
        unsigned short j = 0;
        for (auto itr = termsB; itr != termsE; ++itr) {
            reinterpret_cast<point *>(buf + 7)[j] = itr->first;
            ++j;
        }
        points_size = n * sizeof(point);
    }

    ((uint32_t *) buf)[0] = 3 + points_size + string_size + 1; // bytes 1-4
    if (n) { // just some checks
        auto terms_itr = termsE;
        --terms_itr;
        if (p != terms_itr->first) {
            cout << "p_set error" << endl;
            cout << p << endl;
            cout << n << endl;
            for (auto itr = termsB; itr != termsE; ++itr) { cout << itr->first << endl; }
            throw 1;
        }
    }
    char *pos = buf + 7 + points_size; // preparing a string of coeffs
    for (auto itr = termsB; itr != termsE; ++itr) {
#ifdef PRIME
        *(unsigned long long *) pos = itr->second.n;
        pos += sizeof(unsigned long long);
#else
        strncpy(pos, itr->second.s.c_str(), itr->second.s.size());
        pos += itr->second.s.size();
        *pos = '|';
        ++pos;
#endif
    }
    *pos = '\0'; // do we really need it? we won't be interpreting the contents as a string any longer


    class VisitorImpl : public kyotocabinet::DB::Visitor {
        /** @brief call back function for an existing record, that is to be modified
         * @param kbuf the buffer of the record key
         * @param ksiz key size
         * @param vbuf the buffer of the visited record value
         * @param vsiz value size
         * @param sp size of new entry written
         * @param opq buffer passed with the new entry and extra data
         * @return the start of the buffer to write into the database
         */
        const char *visit_full(const char *kbuf, size_t ksiz, const char *vbuf, size_t vsiz, size_t *sp) {
            const point p = *reinterpret_cast<const point *>(kbuf);

            *sp = ((uint32_t *) buf)[0];
            unsigned short n = ((unsigned short *) buf)[2];
            unsigned char level = ((unsigned char *) buf)[6];
            unsigned short len = 0;
            unsigned char old_level = 0;
            const char *res = vbuf;

            len = ((unsigned short *) res)[0];
            old_level = ((unsigned char *) res)[2];  // third byte

            if ((len != 0) && (n == 0)) {
                //this means that we have a rule in a lower sector and now it is being marked as needed
                //we should not change the table in this case... but only check the level it is needed up to
                return kyotocabinet::DB::Visitor::NOP;
            }

            if ((old_level == 255) && (n) && (level != 255)) {
                // the point was marked as a master, but now we have a table
                cout << "SOMEHOW " << p << " IS NO LONGER A MASTER!!!" << endl;
                old_level = 254;
            }
            unsigned char new_level = old_level;
            if (level > new_level) new_level = level;
            ((unsigned char *) buf)[6] = new_level;
            return buf + 4;
        }


        /** @brief call back function for an empty record space, writing anew
         * @param kbuf the buffer of the record key
         * @param ksiz key size
         * @param sp size of new entry written
         * @param opq buffer passed with the new entry and extra data
         * @return the start of the buffer to write into the database
         */
        const char *visit_empty(const char *kbuf, size_t ksiz, size_t *sp) {
            *sp = ((uint32_t *) buf)[0];
            return (char *) buf + 4;
        }
    public:
        char * buf;
    } visitor;

    visitor.buf = buf;
    common::points[dsector]->accept((const char *) &p, sizeof(point), &visitor, true);
    free(buf);
}
