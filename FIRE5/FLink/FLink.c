/*
    This file is a part of the program FLink.
    Copyright (C) Alexander Smirnov <asmirnov@rdm.ru>

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License version 2 as
    published by the Free Software Foundation.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.
	
*/


#include <stdio.h>
#include <string.h>
#include "gateToFermat.h"
#include "mathlink.h"


extern char* feval(char* s);
extern void finit(char* path,char* s);
extern void fermatclose();

char* feval(char* s)
{
  return calc(s);
}

void finit(char* path, char* s)
{
	iniCalc(path,s);
}

void addvars(char* s)
{
	addVars(s);
}

void fermatclose()
{
   closeCalc(1);
}

int main(argc, argv)
	int argc; char* argv[];
{
  if ((argc==2) && !strcmp(argv[1],"-test")) {
      printf("Ok\n");
      return 0;
  }
	return MLMain(argc, argv);
}
