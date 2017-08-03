vpath %.c ../sources

mcc= mpicc
CFLAGS = -O3 -I../usr/include -DPRIME 

mpi_run_box_prime: mpi_run_box_prime.o
	${mcc} mpi_run_box_prime.o -o mpi_run_box_prime 

.c.o:
	${mcc} ${CFLAGS} ${INCDIR} -c $<

clean:
	rm -f ./*.o test
