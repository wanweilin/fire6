#include "mpi.h"
#include <stdio.h>
#include <string.h>
#include <time.h>
#include <stdlib.h>

#define COMMAND 0
#define DATA 1
#define RESULT 2
#define STR_SIZE 80
#define MAX_P_INDEX 127

enum command_type {FINISH, EVAL};

enum table_state {
    NO_TABLE = -1,
    NONEXISTENT = 0,
    PROCESSING = 1,
    CREATED = 2
};



char EXEC_PATH[32] = "bin/FIRE5p";
char ARG_PATH[STR_SIZE] = "examples/box";

void get_arg(int * tables_state, int* tables_off, int* tables_off_min, int tables_am) {
    while (*tables_off_min != tables_am) {
        if (tables_state[*tables_off_min] == CREATED) {
            // going through created tables
            ++ *tables_off_min;
        } else break; // it might be non-existent or processing, need to recheck later in case of processing
    }

    for (int i = *tables_off_min; i != tables_am; i++) {
        if (tables_state[i] == NONEXISTENT) {
            *tables_off = i;
            return;
        }
    }
    *tables_off = NO_TABLE;
}

int main(int argc, char * argv[]){
	int NET_SIZE, RANK, tmp;
	char proc_name[STR_SIZE];
	MPI_Init(&argc, &argv);
	MPI_Comm_rank(MPI_COMM_WORLD, &RANK);
	MPI_Comm_size(MPI_COMM_WORLD, &NET_SIZE);
	MPI_Get_processor_name(proc_name, &tmp);
    if (argc<5) {
        printf("Incorrect syntax!\n");
        MPI_Finalize();
        return 0;
    }
    strncpy(ARG_PATH, argv[1], STR_SIZE);
	if (RANK == 0){
		if (NET_SIZE < 2){
			printf("At least 2 processes are needed!\n");
			MPI_Finalize();
			return 0;
		}
        struct timespec start, end;
        clock_gettime(CLOCK_MONOTONIC, &start);
		printf("Total %d worker-processes!\n\n", NET_SIZE - 1);

        int p_index = strtol(argv[2], NULL, 10);
        if (p_index < 0 || p_index > MAX_P_INDEX) {
            printf("Invalid prime number index - resetting it to 1...\n");
            p_index = 1;
        }
        int P_INDEX = p_index;
        int d_start, d_end;
        d_start = strtol(argv[3], NULL, 10);
        d_end = strtol(argv[4], NULL, 10);
        if (d_end < d_start) {
            printf("Upper bound d value is lower than lower bound - swapping them...\n");
            tmp = d_end;
            d_end = d_start;
            d_start = tmp;
        }
        printf("Current vals:\n\targument = %s\n\tp_index = %d\n\td_start = %d\n\td_end = %d\n",
                ARG_PATH, p_index, d_start, d_end);
		int i, tables_off = 0;
        int tables_off_min = 0; // all the lower tables are done
        const int D_RANGE = d_end - d_start + 1;
		int *answers[NET_SIZE];
        for (i = 0; i < NET_SIZE; i++) {
            answers[i] = (int*) malloc(3 * sizeof(int)); // [0] - d_value; [1] - p_index, [2] - status
        }
		int *tables_state = (int*) calloc(D_RANGE * P_INDEX, sizeof(int));

        FILE* file;
        char filename[128];
        sprintf(filename,"%s.config",ARG_PATH);
        file = fopen(filename,"r");
        if (file == 0) {
            printf("No %s, exiting!\n",filename);
            return 1;
        }
        char load_string[1000] = "none";

        char output_buf[128];
        output_buf[0] = '\0';
        while (fgets( load_string, 1000 , file )) {

            if (!strncmp(load_string,"#folder",7)) {
                int pos=7;
                while(load_string[pos]==' ') pos++;
                strcpy(output_buf,load_string+pos);
                char* temp = output_buf;
                while (*temp) {
                    if (*temp == '\n') {
                        *temp = '\0';
                        break;
                    }
                    ++temp;
                }

            }
            if (!strncmp(load_string,"#output",7)) {
                int pos=7;
                while(load_string[pos]==' ') pos++;
                if (load_string[pos] == '/') output_buf[0] = '\0'; // ignoring folder settings for absolute paths
                strcpy(output_buf + strlen(output_buf),load_string +pos);

                char* temp = output_buf;
                while (*temp) {
                    if (*temp == '\n') {
                        *temp = '\0';
                        break;
                    }
                    ++temp;
                }

            }
        }
        fclose(file);

        printf("Requested tables output: %s\n",output_buf);

        if (!strncmp(output_buf + strlen(output_buf) - 7,".tables",7)) {
            output_buf[strlen(output_buf)-7] = '\0';
        }

        // let's check for existing tables from the previous run
        for (i = 1; i!= P_INDEX+1; ++i) {
            for (int j = d_start; j != d_start + D_RANGE; ++j) {
                char buf[128];
                sprintf(buf,"%s-%d-%d.tables",output_buf,j,i);
                file = fopen(buf,"r");
                if (file) {
                    printf("Tables already exist: %s\n",buf);
                    tables_state[(j - d_start) * P_INDEX + (i -1)] = CREATED;
                    fclose(file);
                }
            }
        }
		int args[2];
        //'' = {d_start};
		enum command_type command = EVAL;
		MPI_Request * reqs = (MPI_Request*) malloc(NET_SIZE * sizeof(MPI_Request));
		MPI_Status * status = (MPI_Status *) malloc(NET_SIZE * sizeof(MPI_Status));
        for (i = 1; i < NET_SIZE; ++i) {
            get_arg(tables_state, &tables_off, &tables_off_min, D_RANGE * P_INDEX);
            if (tables_off == -1) break; // nothing more to submit

            args[0] = d_start + (tables_off/P_INDEX);
            args[1] = 1 + tables_off % P_INDEX;
			MPI_Send(&command, 1, MPI_INT, i, COMMAND, MPI_COMM_WORLD);
			MPI_Send(args, 2, MPI_INT, i, DATA, MPI_COMM_WORLD);
			MPI_Irecv(answers[i], 3, MPI_INT, i, RESULT, MPI_COMM_WORLD, &reqs[i]);
            tables_state[tables_off] = PROCESSING;
		}
        int new_NET_SIZE = i;
        if (i < NET_SIZE) {
            printf("Too many workers - shutting them down...\n");
            command = FINISH;
            for (;i < NET_SIZE; i++) {
			    MPI_Send(&command, 1, MPI_INT, i, COMMAND, MPI_COMM_WORLD);
            }
        }
        NET_SIZE = new_NET_SIZE;
		reqs[0] = MPI_REQUEST_NULL;
		int res_i;
		MPI_Waitany(NET_SIZE, reqs, &res_i, status);
		while (res_i != MPI_UNDEFINED){
            if (!answers[res_i][2]) {
                tables_state[(answers[res_i][0] - d_start) * P_INDEX + (answers[res_i][1] -1)] = CREATED;
            } else {
                tables_state[(answers[res_i][0] - d_start) * P_INDEX + (answers[res_i][1] -1)] = NONEXISTENT;
            }

            get_arg(tables_state, &tables_off, &tables_off_min, D_RANGE * P_INDEX);

		    if (tables_off != NO_TABLE) { // our limit of tasks
				command = EVAL;
                args[0] = d_start + (tables_off/P_INDEX);
                args[1] = 1 + (tables_off % P_INDEX);
				MPI_Send(&command, 1, MPI_INT, res_i, COMMAND, MPI_COMM_WORLD);
				MPI_Send(args, 2, MPI_INT, res_i, DATA, MPI_COMM_WORLD);
				MPI_Irecv(answers[res_i], 3, MPI_INT, res_i, RESULT, MPI_COMM_WORLD, &reqs[res_i]);
                tables_state[tables_off] = PROCESSING;
			} else {
				command = FINISH;
				MPI_Send(&command, 1, MPI_INT, res_i, COMMAND, MPI_COMM_WORLD);
			}
			MPI_Waitany(NET_SIZE, reqs, &res_i, MPI_STATUS_IGNORE);
		}
		printf("Finished all jobs\n");
        clock_gettime(CLOCK_MONOTONIC, &end);
        printf("Your calculations took %.6lf seconds to run.\n",
                (end.tv_sec - start.tv_sec) + (end.tv_nsec - start.tv_nsec) / 1E9);

        get_arg(tables_state, &tables_off, &tables_off_min, D_RANGE * P_INDEX);

        if (tables_off != NO_TABLE) {
            printf("Some tables where not created:\n");
            while (tables_off != NO_TABLE) {
                printf("\t%s: d_value = %d, p_index = %d\n", ARG_PATH, d_start + (tables_off/P_INDEX),  1 + (tables_off % P_INDEX));
                tables_state[tables_off] = CREATED; // just to list all, they are not created actually
                get_arg(tables_state, &tables_off, &tables_off_min, D_RANGE * P_INDEX);
            }
        }


    /*Worker part below*/
	} else {
		enum command_type command;
        const int MASTER = 0;
		int result[3];
		int args[2];
        char sys_command[STR_SIZE];

		//MPI_Recv(&p_index, 1, MPI_INT, MASTER, DATA, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
        MPI_Recv(&command, 1, MPI_INT, MASTER, COMMAND, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
		while (command != FINISH){
			MPI_Recv(args, 2, MPI_INT, MASTER, DATA, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
			result[0] = args[0]; // d value
            result[1] = args[1]; // p_index
            sprintf(sys_command, "%s %d-%d %s %s", EXEC_PATH, args[0], args[1], ARG_PATH, "-mpi");
			printf("\nStarted a task! %d-th process\n\n", RANK);
			result[2] = system(sys_command);
			MPI_Send(result, 3, MPI_INT, MASTER, RESULT, MPI_COMM_WORLD);
			MPI_Recv(&command, 1, MPI_INT, MASTER, COMMAND, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
		}
	}
	MPI_Finalize();
    return 0;
}
