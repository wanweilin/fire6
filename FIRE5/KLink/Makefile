MATHEXE=math
SHELL=/bin/bash
MBASE := $(shell echo -e $$ InstallationDirectory | tr -d " " | $(MATHEXE) -noprompt | tr -d "\"\n")
SYSID :=  $(shell echo -e $$ SystemID | tr -d " " | $(MATHEXE) -noprompt | tr -d "\"\n" )
MLINKDIR = ${MBASE}/SystemFiles/Links/MathLink/DeveloperKit
ifeq ($(SYSID), Linux)
	BIT := 32
endif
ifeq ($(SYSID), Linux-x86-64) 
	BIT := 64
endif
CADDSDIR = ${MLINKDIR}/${SYSID}/CompilerAdditions
MLIB = ${CADDSDIR}/libML${BIT}i3.a
MPREP = ${CADDSDIR}/mprep

OBJ = KLink.o MathSide.o

KLink: $(OBJ)
	$(CC) $(OBJ) ${MLIB} -L../usr/lib/ -L../usr/lib64/ -Wl,-Bstatic -lkyotocabinet -Wl,-Bdynamic -pthread -lstdc++ -lrt -lz -lm -o $@

.c.o:
	$(CC) -c -I${CADDSDIR} -I../usr/include/ -O2 -c $<

MathSide.c : MathSide.tm
	${MPREP} -o MathSide.c MathSide.tm

dep: depend

depend:
	makedepend -w20 -Y -s '\# ******** DEPENDENCIES: *********' -f Makefile MathSide.tm MathSide.c KLink.c


# ******** DEPENDENCIES: *********
