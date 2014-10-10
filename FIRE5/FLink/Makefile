#################
# Name of Mathematica executable

UNAME_S := $(shell uname -s)
ifeq ($(UNAME_S),Darwin)
MATHEXE=/Applications/Mathematica.app/Contents/MacOS/MathKernel
else
MATHEXE=math
endif
#################
SHELL=/bin/bash
VERSION := $(shell echo -e $$ Version | tr -d " " | $(MATHEXE) -noprompt | tr -d "\"\n" )
MLINKBASE := $(shell echo -e $$ InstallationDirectory | tr -d " " | $(MATHEXE) -noprompt | tr -d "\"\n")
MLINKDEVKIT := $(MLINKBASE)/SystemFiles/Links/MathLink/DeveloperKit
SYSID :=  $(shell echo -e $$ SystemID | tr -d " " | $(MATHEXE) -noprompt | tr -d "\"\n" )
CADDSDIR := $(MLINKDEVKIT)/$(SYSID)/CompilerAdditions
EXTRA_CFLAGS= -O3 -Wno-unused-result
INCDIR = ${CADDSDIR}
LIBDIR = ${CADDSDIR}
MPREP = ${CADDSDIR}/mprep

ifeq ($(SYSID), Linux)
	BIT := 32
endif
ifeq ($(SYSID), Linux-x86-64) 
	BIT := 64
endif
MLIB = ${CADDSDIR}/libML${BIT}i3.a

ifeq ($(UNAME_S),Darwin)
LIBS=-L${CADDSDIR} -lMLi4 -lstdc++ -framework Foundation -lz -lm 
else
LIBS=${CADDSDIR}/libML${BIT}i3.a -pthread -lstdc++ -lrt -lz -lm 
endif

CC=gcc

FLink : FLink.o gateToMath.o  gateToFermat.o
	${CC} FLink.o gateToMath.o gateToFermat.o ${LIBS} -o $@


.c.o :
	${CC} -c ${EXTRA_CFLAGS} -I${INCDIR} $<

gateToMath.c : gateToMath.tm
	${MPREP} $? -o $@

FLink.o : FLink.c
gateToMath.o : gateToMath.c
gateToFermat.o :  gateToFermat.c

clean:
	rm -f gateToFermat.o gateToMath.o gateToMath.c FLink.o

cleanall: clean
	rm FLink${BIT}
