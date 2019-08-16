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

    char *buf = static_cast<char*>(malloc(3 + n * sizeof(point) + string_size + 1));
    // the structure of the buffer
    // 1) n, 2 bytes
    // 2) level, 1 byte
    // 3) types of lower points, n/4 bytes in case of small, nothing otherwise
    // 4) points, differs in case of small, 24*n otherwise
    // 5) coeffs, 8*n in case of prime, string_size otherwise
    // 6) the 0 symbol, just in case

    if (!buf) {
        cout<<"Cannot malloc in p_set"<<endl;
        throw 1;
    }

    reinterpret_cast<unsigned short*>(buf)[0] = n; // bytes 1 and 2... can n be longer?
    reinterpret_cast<unsigned char*>(buf)[2] = level; // byte 3

    unsigned int points_size;
    if (common::small) {
        char *poss = buf + 3 - 1;
        char *posp = buf + 3 + (n >> 2) + ((n & 3) ? 1 : 0); // the number of bytes needed to have 2 bit per point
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
                memcpy(posp,reinterpret_cast<const char *>(&itr -> first) + sizeof(point) - size, size);
                posp += size;
#else
                for (unsigned short k = 0; k != (common::dimension >> 1) + (common::dimension & 1); ++k) {
                    posp[k] = reinterpret_cast<const char *>(&itr -> first)[MAX_IND - (k << 1) - 1] ^
                              (reinterpret_cast<const char *>(&itr -> first)[MAX_IND - (k << 1) - 2] << 4); // making it compact
                }
                *reinterpret_cast<unsigned short *>(posp + (common::dimension >> 1) + (common::dimension & 1)) = itr->first.h1();
                posp += (2 + (common::dimension >> 1) + (common::dimension & 1)); // half dimension + space for h1
#endif
            } else if (itr->first.virt()) {
                *poss ^= (2) << i; // virtual point
                *reinterpret_cast<uint32_t *>(posp) = *reinterpret_cast<const uint32_t *>(itr->first.ww + sizeof(point) - 7); // that's where the virtual number is stored
                posp += 4; // only storing the virtual number
            } else {
                // standard points in the same sector
                *poss ^= (itr->first.h1() & 1) << i; // the bit indicating its priority, the high bit is 0
#ifdef SMALL_POINT
                unsigned short size = ((common::dimension + 1) >> 1) + ((common::dimension + 1) & 1);
                memcpy(posp,reinterpret_cast<const char *>(&itr -> first) + sizeof(point) - size - 2, size);
                posp += size;
#else
                for (unsigned short k = 0; k != (common::dimension >> 1) + (common::dimension & 1); ++k) {
                    posp[k] = reinterpret_cast<const char *>(&itr -> first)[MAX_IND - (k << 1) - 1] ^
                              (reinterpret_cast<const char *>(&itr -> first)[MAX_IND - (k << 1) - 2]
                                      << 4);  // similar to lower points but we do not store h1
                }
                posp += ((common::dimension >> 1) + (common::dimension & 1)); // half dimension
#endif
            }
            i += 2;
        }
        points_size = posp - (buf + 3);
    } else {
        unsigned short j = 0;
        for (auto itr = termsB; itr != termsE; ++itr) {
            reinterpret_cast<point *>(buf + 3)[j] = itr->first;
            ++j;
        }
        points_size = n * sizeof(point);
    }

    uint32_t buf_size = 3 + points_size + string_size + 1;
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
    char *pos = buf + 3 + points_size; // preparing a string of coeffs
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

            *sp = buf_size;

            unsigned short n = reinterpret_cast<unsigned short *>(buf)[0];
            unsigned char level = buf[2];

            unsigned short old_n = reinterpret_cast<const unsigned short *>(vbuf)[0];
            unsigned char old_level = vbuf[2];

            if ((old_n != 0) && (n == 0)) {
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
            reinterpret_cast<unsigned char *>(buf)[2] = new_level;
            return buf;
        }


        /** @brief call back function for an empty record space, writing anew
         * @param kbuf the buffer of the record key
         * @param ksiz key size
         * @param sp size of new entry written
         * @return the start of the buffer to write into the database
         */
        const char *visit_empty(const char *kbuf, size_t ksiz, size_t *sp) {
            *sp = buf_size;
            return buf;
        }
    public:
        char * buf;
        uint32_t buf_size;
    } visitor;

    visitor.buf = buf;
    visitor.buf_size = buf_size;
    common::points[dsector]->accept(reinterpret_cast<const char *>(&p), sizeof(point), &visitor, true);
    free(buf);
}
