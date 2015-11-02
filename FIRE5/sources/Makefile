
CC= g++
cc= gcc
CFLAGS = -O3 -I../usr/include

UNAME_S := $(shell uname -s)
ifeq ($(UNAME_S),Darwin)
LFLAGS = -L../usr/lib/ -L../usr/lib64/ -lkyotocabinet -lsnappy -lz4 -lstdc++ -lpthread -lm -lz -lc
else
LFLAGS = -L../usr/lib/ -L../usr/lib64/ -Wl,-Bstatic  -lkyotocabinet -lsnappy -l:liblz4.a -Wl,-Bdynamic -lstdc++ -lrt -lpthread -lm -lz -lc 
endif





OBJ = main.o point.o equation.o functions.o gateToFermat.o common.o parser.o


FIRE5: $(OBJ)
	${CC} $(OBJ)  ${LFLAGS}  -o FIRE5

.cpp.o:
	${CC} ${CFLAGS} ${INCDIR} -c $<

clean:
	rm -f ./*.o test

point.o: point.cpp
gateToFermat.o: gateToFermat.cpp
equation.o: equation.cpp
functions.o: functions.cpp
main.o: main.cpp
point.o: point.h
gateToFermat.o: gateToFermat.h
equation.o: equation.h
equation.o: point.h
equation.o: gateToFermat.h
functions.o: functions.h
functions.o: equation.h
functions.o: point.h
functions.o: gateToFermat.h
main.o: functions.h
main.o: equation.h
main.o: point.h
main.o: gateToFermat.h
point.o: common.h
common.o: common.h
equation.o: common.h
main.o: common.h
functions.o: parser.h
parser.o: common.h
parser.o: point.h
parser.o: equation.h



