/* parser.h by Alexander Smirnov
 * This file is a part of the FIRE package
 */

#ifndef PARSER_H_INCLUDED
#define PARSER_H_INCLUDED

#include "common.h"
#include "point.h"
#include "equation.h"
#include <sys/stat.h>
#include <dirent.h>

// splitting a coefficient string into a vector, starting with free part and followed with coefficients at a[i]
vector<COEFF> split_coeff(const string& s);
vector<vector<COEFF> > split_coeffs(const string& s);




#endif // PARSER_H_INCLUDED
