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
VERSION := $(shell echo -e $$ VersionNumber | tr -d " " | $(MATHEXE) -noprompt | tr -d ".\"\n" )
MLINKBASE := $(shell echo -e $$ InstallationDirectory | tr -d " " | $(MATHEXE) -noprompt | tr -d "\"\n")
MLINKDEVKIT := $(MLINKBASE)/SystemFiles/Links/MathLink/DeveloperKit
SYSID :=  $(shell echo -e $$ SystemID | tr -d " " | $(MATHEXE) -noprompt | tr -d "\"\n" )
CADDSDIR := $(MLINKDEVKIT)/$(SYSID)/CompilerAdditions
EXTRA_CFLAGS= -O3 -Wno-unused-result
INCDIR = ${CADDSDIR}
LIBDIR = ${CADDSDIR}
MPREP = ${CADDSDIR}/mprep

ifeq ($(shell echo "$(VERSION)>=10" | bc), 1)
EXTRALIBS= -luuid -ldl
MLIBVERSION=4
else
MLIBVERSION=3
endif

ifeq ($(SYSID), Linux)
	BIT := 32
endif
ifeq ($(SYSID), Linux-x86-64) 
	BIT := 64
endif

MLIB = ${CADDSDIR}/libML${BIT}i${MLIBVERSION}.a

ifeq ($(UNAME_S),Darwin)
LIBS=-L${CADDSDIR} -lMLi${MLIBVERSION} -lstdc++ -framework Foundation -lz -lm -mmacosx-version-min=10.5
else
LIBS=${MLIB} ${EXTRALIBS} -pthread -lstdc++ -lrt -lz -lm 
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
