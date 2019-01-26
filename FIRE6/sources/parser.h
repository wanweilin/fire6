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

int parse_config(const char *filename, set<point, indirect_more> &, string &, int sector,
                 bool force_no_send_to_parent = false);

// splitting a coefficient string into a vector, starting with free part and followed with coefficients at a[i]
vector<COEFF> split_coeff(const string &s);

vector<vector<COEFF> > split_coeffs(const string &s);

int s2i(const char *digit, int &result);
int s2u(const char *digit, unsigned int &result);

int s2v(const char *digit, vector<t_index> &result);
int s2sf(const char *digit, SECTOR &result);  // to sector fast directly

int s2vv(const char *digit, vector<vector<t_index> > &result);

int s2vvv(const char *digit, vector<vector<vector<t_index> > > &result);

bool add_problem(const unsigned short problem_number, const char *cc, const unsigned short sector);

pair<int,int> parseArgcArgv(int argc, char *argv[], bool main);

#endif // PARSER_H_INCLUDED
