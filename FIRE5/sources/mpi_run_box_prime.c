#include "mpi.h"
#include <stdio.h>
#include <time.h>
#include <stdlib.h>

#define COMMAND 0
#define DATA 1
#define RESULT 2
#define STR_SIZE 80
enum command_type {FINISH, EVAL};

char * EXEC_PATH = "bin/FIRE5p";
char * ARG_PATH = "examples/box";

int update_args(int * args){
	if (args[0] > 125){
		return 1;
	}
	args[1]++;
	if (args[1] > 4){
		args[0]++;
		args[1] = 1;
	}
	return 0;
}
/* These constants and functions should be changed to something
 * more versatile such as an input config
 */

int main(int argc, char * argv[]){
	int NET_SIZE, RANK, tmp;
	char proc_name[STR_SIZE];
	MPI_Init(&argc, &argv);
	MPI_Comm_rank(MPI_COMM_WORLD, &RANK);
	MPI_Comm_size(MPI_COMM_WORLD, &NET_SIZE);
	MPI_Get_processor_name(proc_name, &tmp);
	if (RANK == 0){
		if (NET_SIZE < 2){
			printf("At least 2 processes are needed!\n");
			MPI_Finalize();
			return 0;
		}
        struct timespec start, end;
        clock_gettime(CLOCK_MONOTONIC, &start);
		printf("Total %d processes!\n\n", NET_SIZE);
		int i, arg_status;
		int * answers = malloc(NET_SIZE * sizeof(int));
		int args[2] = {100, 1};
		enum command_type command = EVAL;
		MPI_Request * reqs = malloc(NET_SIZE * sizeof(MPI_Request));
		MPI_Status * status = malloc(NET_SIZE * sizeof(MPI_Status));
		for (i = 1; i < NET_SIZE; i++){
			MPI_Send(&command, 1, MPI_INT, i, COMMAND, MPI_COMM_WORLD);
			MPI_Send(&args, 2, MPI_INT, i, DATA, MPI_COMM_WORLD);
			MPI_Irecv(&answers[i], 1, MPI_INT, i, RESULT, MPI_COMM_WORLD, &reqs[i]);
			arg_status = update_args(args);
		}
		reqs[0] = MPI_REQUEST_NULL;
		int res_i;
		MPI_Waitany(NET_SIZE, reqs, &res_i, status);
		while (res_i != MPI_UNDEFINED){
			if (!arg_status){
				command = EVAL;
				MPI_Send(&command, 1, MPI_INT, res_i, COMMAND, MPI_COMM_WORLD);
				MPI_Send(&args, 2, MPI_INT, res_i, DATA, MPI_COMM_WORLD);
				MPI_Irecv(&answers[res_i], 1, MPI_INT, res_i, RESULT, MPI_COMM_WORLD, &reqs[res_i]);
			} else {
				command = FINISH;
				MPI_Send(&command, 1, MPI_INT, res_i, COMMAND, MPI_COMM_WORLD);
			}
			arg_status = update_args(args);
			MPI_Waitany(NET_SIZE, reqs, &res_i, MPI_STATUS_IGNORE);
		}
		printf("Finished all jobs\n");
        clock_gettime(CLOCK_MONOTONIC, &end);
        printf("Your calculations took %ld.%09ld seconds to run.\n", end.tv_sec - start.tv_sec, end.tv_nsec - start.tv_nsec);
	} else {
		enum command_type command;
		int status;
		int args[2];
		char sys_command[STR_SIZE];
		MPI_Recv(&command, 1, MPI_INT, 0, COMMAND, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
		while (command != FINISH){
			MPI_Recv(&args, 2, MPI_INT, 0, DATA, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
			sprintf(sys_command, "%s %d-%d %s %s", EXEC_PATH, args[0], args[1], ARG_PATH, "-mpi");
			printf("\nStarted a task! %d-th process\n\n", RANK);
			status = system(sys_command);
			MPI_Send(&status, 1, MPI_INT, 0, RESULT, MPI_COMM_WORLD);
			MPI_Recv(&command, 1, MPI_INT, 0, COMMAND, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
		}
	}
	MPI_Finalize();
    return 0;
}
