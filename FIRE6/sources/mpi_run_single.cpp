/** @file mpi_run_single.cpp
 * @author Fedor Chukharev
 *
 * This file is a part of the FIRE package.
 *
 * Used to launch and control result of work of many instances of FIRE6p and have them run in parallel.
*/
#include "mpi.h"
#include "handler.h"
#include <cstdio>
#include <cstring>
#include <ctime>
#include <cstdlib>
#include <unistd.h>
#include <sys/wait.h>
#include <vector>
#include <dirent.h>

/**
 * MPI tag for command message.
 */
#define COMMAND 0
/**
 * MPI tag for message with data.
 */
#define DATA 1
/**
 * MPI tag for message with results of work.
 */
#define RESULT 2
/**
 * Default string buffer size,
 */
#define STR_SIZE 256
/**
 * Maximum index of a prime from primes.cpp
 */
#define MAX_P_INDEX 127

/**
 * Type of command send from master process.
 */
enum class command_type : int {
    FINISH, EVAL
};

/**
 * State of FIRE6p result table.
 */
enum class table_state : char {
    NONEXISTENT = 0,
    PROCESSING = 1,
    CREATED = 2
};

/**
 * Return Values for functions
 */
enum return_values {
    FAIL = -1,
    FAILED_TO_RESERVE = -1,
    SUCCESS = 0,
    ALREADY_RESERVED = 1
};

/**
 * Path to FIRE6p executable.
 */
char EXEC_PATH[128];

/**
 * Default path to problem.
 */
char ARG_PATH[STR_SIZE] = "examples/box";

/**
 * Update offsets in matrix for next FIRE6p invocation's arguments.
 * @param table_states matrix of table states
 * @param tables_off resulting offset from the matrix start
 * @param tables_off_min minimal offset to start checking from
 */
void update_table_offsets(const std::vector<table_state> &table_states, int *tables_off, int *tables_off_min) {
    int tables_am = table_states.size();
    while (*tables_off_min != tables_am) {
        if (table_states[*tables_off_min] == table_state::CREATED) {
            // going through created tables
            ++*tables_off_min;
        } else break; // it might be non-existent or processing, need to recheck later in case of processing
    }

    for (int i = *tables_off_min; i != tables_am; i++) {
        if (table_states[i] == table_state::NONEXISTENT) {
            *tables_off = i;
            return;
        }
    }
    *tables_off = -1;
}

/**
 * Self-made recursive directory removal function.
 * @param dirname full path
 * @return successfullness
 */
int remove_directory_recursively(const char *dirname) {
    DIR *dir;
    struct dirent *entry;
    char path[PATH_MAX];
    if (path == nullptr) {
        fprintf(stderr, "Out of memory error\n");
        return 0;
    }
    dir = opendir(dirname);
    if (dir == nullptr) {
        return 0;
    }

    while ((entry = readdir(dir)) != nullptr) {
        if (strcmp(entry->d_name, ".") != 0 && strcmp(entry->d_name, "..") != 0) {
            snprintf(path, (size_t) PATH_MAX, "%s/%s", dirname, entry->d_name);
            if (entry->d_type == DT_DIR) {
                remove_directory_recursively(path);
            }
            printf("Deleting: %s\n", path);
            remove(path);
        }

    }
    closedir(dir);
    printf("Deleting: %s\n", dirname);
    remove(dirname);
    return 1;
}

/**
 * Try to reserve output table for FIRE executable
 * @param filename path to the table
 * @return result of attempt
 */
int reserve_table(const char *filename) {
    FILE *file;
    char buf[256];
    file = fopen(filename, "r");
    if (file != nullptr) {
        fgetc(file);
        if (feof(file)) {
            printf("Tables are reserved! %s\n", filename);
        } else {
            printf("Tables are already created! %s\n", filename);
        }
        fclose(file);
        return ALREADY_RESERVED;
    } else {
        sprintf(buf, "touch '%s'", filename);
    }
    if (system(buf)) {
        printf("Could not reserve tables file");
        printf("%s\n", buf);
        return FAILED_TO_RESERVE;
    }
    return SUCCESS;
}

/**
 * Recursively remove temporary files created during computation and table, if it wasn't filled.
 * @param table_filename path to table to be checked
 * @param database_path path to temporary files
 * @param pid pid of FIRE executable, to identify temporary files belonged to that process
 * @return result of cleanup
 */
int cleanup_temp_files(const char *table_filename, const char *database_path, pid_t pid) {
    FILE *file;
    file = fopen(table_filename, "r");
    if (file != nullptr) {
        fgetc(file);
        if (feof(file)) {
            printf("Reserved tables not created, deleting: %s\n", table_filename);
            char buf2[512];
            sprintf(buf2, "rm %s", table_filename);
            if (system(buf2)) {
                printf("Could not delete temporary table data");
                return FAIL;
            }
        }
        fclose(file);
    }
    // now we need to remove temporary database after the child
    char hostname[64];
    char db_directory[256];
    gethostname(hostname, 64);
    sprintf(db_directory, "%s%s-%d", database_path, hostname, pid);
    printf("Removing %s\n", db_directory);
    remove_directory_recursively(db_directory);
    printf("Removed %s\n", db_directory);
    return SUCCESS;
}

/**
 * Entry point for mpi_run_single.cpp.
 * @param argc number of arguments
 * @param argv array of arguments
 * @return successfullness
 */
int main(int argc, char *argv[]) {
    int NET_SIZE, RANK, tmp;
    char proc_name[STR_SIZE];
    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &RANK);
    MPI_Comm_size(MPI_COMM_WORLD, &NET_SIZE);
    MPI_Get_processor_name(proc_name, &tmp);
    if (argc < 5) {
        printf("Incorrect syntax!\n");
        MPI_Finalize();
        return 0;
    }

    // config, p, dmin, dmax, ?lim
    // or
    // config, p, dmin, dmax, xmin, xmax, ?lim

    strncpy(EXEC_PATH, argv[0], 127);
    EXEC_PATH[strlen(EXEC_PATH) - 4] = 'p';
    EXEC_PATH[strlen(EXEC_PATH) - 3] = '\0';

    if (strcmp("-c", argv[1]) != 0) {
        printf("Syntax is -c config options!\n");
        MPI_Finalize();
        return 0;
    }

    strncpy(ARG_PATH, argv[2], STR_SIZE - 1);
    if (RANK == 0) {
        if (NET_SIZE < 2) {
            printf("At least 2 processes are needed!\n");
            MPI_Finalize();
            return 0;
        }
        struct timespec start{}, end{};
        clock_gettime(CLOCK_MONOTONIC, &start);
        printf("Total %d worker-processes!\n\n", NET_SIZE - 1);

        int p_index = strtol(argv[3], nullptr, 10);
        if (p_index < 0 || p_index > MAX_P_INDEX) {
            printf("Invalid prime number index - resetting it to 1...\n");
            p_index = 1;
        }
        int P_INDEX = p_index;
        int d_start, d_end;
        int x_start, x_end;
        d_start = strtol(argv[4], nullptr, 10);
        d_end = strtol(argv[5], nullptr, 10);
        int lim = 0; // maximal number of runs, 0 will lead to infinity

        if (argc <= 7) {
            x_start = 1;
            x_end = 1;
            if (argc == 7) {
                lim = strtol(argv[6], nullptr, 10);
            }
        } else {
            x_start = strtol(argv[6], nullptr, 10);
            x_end = strtol(argv[7], nullptr, 10);
            if (argc == 9) {
                lim = strtol(argv[8], nullptr, 10);
            }
        }
        if (lim != 0) {
            printf("Limit of child runs: %d\n", lim);
        }

        if (d_end < d_start) {
            printf("Upper bound d value is lower than lower bound - swapping them...\n");
            tmp = d_end;
            d_end = d_start;
            d_start = tmp;
        }
        if (x_end < x_start) {
            printf("Upper bound x value is lower than lower bound - swapping them...\n");
            tmp = x_end;
            x_end = x_start;
            x_start = tmp;
        }
        printf("Current vals:\n\targument = %s\n\tp_index = %d\n\td_start = %d\n\td_end = %d\n\tx_start = %d\n\tx_end = %d\n",
               ARG_PATH, p_index, d_start, d_end, x_start, x_end);
        int i, tables_off = 0;
        int tables_off_min = 0; // all the lower tables are done
        const int D_RANGE = d_end - d_start + 1;
        const int X_RANGE = x_end - x_start + 1;
        auto answers = std::vector<int *>(NET_SIZE);
        for (i = 0; i < NET_SIZE; i++) {
            answers[i] = (int *) malloc(4 * sizeof(int)); // [0] - d_value, [1] - p_index, [2] - p_index, [3] - status
        }

        //
        auto tables_state = std::vector<table_state>(X_RANGE * D_RANGE * P_INDEX, table_state::NONEXISTENT);
        FILE *file;
        char filename[512];
        sprintf(filename, "%s.config", ARG_PATH);
        file = fopen(filename, "r");
        if (file == nullptr) {
            printf("No %s, exiting!\n", filename);
            return 1;
        }
        char load_string[1000] = "none";
        char masters_split_string[64] = "";
        char output_buf[128];
        output_buf[0] = '\0';
        while (fgets(load_string, 1000, file)) {
            if (!strncmp(load_string, "#folder", 7)) {
                int pos = 7;
                while (load_string[pos] == ' ') pos++;
                strcpy(output_buf, load_string + pos);
                char *temp = output_buf;
                while (*temp) {
                    if (*temp == '\n') {
                        *temp = '\0';
                        break;
                    }
                    ++temp;
                }
            }
            if (!strncmp(load_string, "#output", 7)) {
                int pos = 7;
                while (load_string[pos] == ' ') pos++;
                if (load_string[pos] == '/') {
                    output_buf[0] = '\0'; // ignoring folder settings for absolute paths
                }
                strcpy(output_buf + strlen(output_buf), load_string + pos);

                char *temp = output_buf;
                while (*temp) {
                    if (*temp == '\n') {
                        *temp = '\0';
                        break;
                    }
                    ++temp;
                }
            }
            if (!strncmp(load_string, "#masters", 8)) {
                unsigned int master_number_min = 0;
                unsigned int master_number_max = 0;

                size_t pos = 8;
                while (load_string[pos] == ' ') pos++;

                if (load_string[pos] == '|') {
                    // that's the split masters mode
                    const char *poss = load_string + pos;
                    ++poss;
                    while ((*poss) && (*poss != '|') && (*poss != '-')) ++poss;
                    if (!(*poss)) {
                        printf("Incorrect syntax for master file (no second |)\n");
                        abort();
                    }
                    if (*poss == '-') {
                        sscanf(load_string + pos, "|%u-%u|", &master_number_min, &master_number_max);
                    } else {
                        sscanf(load_string + pos, "|%u|", &master_number_min);
                        master_number_max = master_number_min;
                    }
                    if (!master_number_min) {
                        printf("Incorrect syntax for master file\n");
                        abort();
                    }
                    if (master_number_max < master_number_min) {
                        printf("Incorrect range of master integrals\n");
                        abort();
                    }
                    sprintf(masters_split_string, "-(%u-%u)", master_number_min, master_number_max);
                }
            }
        }
        fclose(file);

        printf("Requested tables output: %s\n", output_buf);

        if (!strncmp(output_buf + strlen(output_buf) - 7, ".tables", 7)) {
            output_buf[strlen(output_buf) - 7] = '\0';
        }

        int args[3];
        command_type command = command_type::EVAL;
        auto requests = std::vector<MPI_Request>(NET_SIZE);
        auto task_limits = std::vector<int>(NET_SIZE, lim);
        for (i = 1; i < NET_SIZE; ++i) {
            update_table_offsets(tables_state, &tables_off, &tables_off_min);
            if (tables_off == -1) break; // nothing more to submit

            args[0] = x_start + (tables_off / (P_INDEX * D_RANGE));
            args[1] = d_start + ((tables_off / P_INDEX) % D_RANGE);
            args[2] = 1 + tables_off % P_INDEX;

            MPI_Send(&command, 1, MPI_INT, i, COMMAND, MPI_COMM_WORLD);
            MPI_Send(args, 3, MPI_INT, i, DATA, MPI_COMM_WORLD);
            MPI_Irecv(answers[i], 4, MPI_INT, i, RESULT, MPI_COMM_WORLD, &requests[i]);
            tables_state[tables_off] = table_state::PROCESSING;
        }

        int new_NET_SIZE = i;
        if (i < NET_SIZE) {
            printf("Too many workers - shutting them down...\n");
            command = command_type::FINISH;
            for (; i < NET_SIZE; i++) {
                MPI_Send(&command, 1, MPI_INT, i, COMMAND, MPI_COMM_WORLD);
            }
        }
        NET_SIZE = new_NET_SIZE;
        requests[0] = MPI_REQUEST_NULL;
        int res_i;

        MPI_Waitany(NET_SIZE, requests.data(), &res_i, MPI_STATUS_IGNORE);
        while (res_i != MPI_UNDEFINED) {
            int received_table_index =
                    ((answers[res_i][0] - x_start) * D_RANGE + (answers[res_i][1] - d_start)) * P_INDEX +
                    (answers[res_i][2] - 1);
            if (answers[res_i][3] == SUCCESS) {
                tables_state[received_table_index] = table_state::CREATED;
            } else {
                tables_off_min = received_table_index;
                tables_state[received_table_index] = table_state::NONEXISTENT;
            }

            --task_limits[res_i];
            if (task_limits[res_i] == 0) {
                // this worker did all it could;
                // let's stop it and continue
                printf("Stopping worker %d\n", res_i);
                command = command_type::FINISH;
                MPI_Send(&command, 1, MPI_INT, res_i, COMMAND, MPI_COMM_WORLD);
                MPI_Waitany(NET_SIZE, requests.data(), &res_i, MPI_STATUS_IGNORE);
                continue;
            }

            update_table_offsets(tables_state, &tables_off, &tables_off_min);
            if (tables_off != -1) { // our limit of tasks
                command = command_type::EVAL;
                args[0] = x_start + (tables_off / (P_INDEX * D_RANGE));
                args[1] = d_start + ((tables_off / P_INDEX) % D_RANGE);
                args[2] = 1 + tables_off % P_INDEX;

                MPI_Send(&command, 1, MPI_INT, res_i, COMMAND, MPI_COMM_WORLD);
                MPI_Send(args, 3, MPI_INT, res_i, DATA, MPI_COMM_WORLD);
                MPI_Irecv(answers[res_i], 4, MPI_INT, res_i, RESULT, MPI_COMM_WORLD, &requests[res_i]);
                tables_state[tables_off] = table_state::PROCESSING;
            } else {
                command = command_type::FINISH;
                printf("Stopping worker %d (no tasks left)\n", res_i);
                MPI_Send(&command, 1, MPI_INT, res_i, COMMAND, MPI_COMM_WORLD);
            }
            MPI_Waitany(NET_SIZE, requests.data(), &res_i, MPI_STATUS_IGNORE);
        }
        printf("Finished all jobs\n");
        clock_gettime(CLOCK_MONOTONIC, &end);
        printf("Your calculations took %.6lf seconds to run.\n",
               (end.tv_sec - start.tv_sec) + (end.tv_nsec - start.tv_nsec) / 1E9);

        update_table_offsets(tables_state, &tables_off, &tables_off_min);
        if (tables_off != -1) {
            printf("Some tables where not created\n");
        }
    } else {
        /* Worker part below */
#ifdef WITH_DEBUG
        attach_handler();
#endif
        FILE *file;
        char config_filename[512];
        sprintf(config_filename, "%s.config", ARG_PATH);
        file = fopen(config_filename, "r");
        if (file == nullptr) {
            printf("No %s, exiting!\n", config_filename);
            return 1;
        }
        char load_string[1000] = "none";
        char masters_split_string[64] = "";
        char output_buf[128];
        output_buf[0] = '\0';
        char database[128] = "temp/db/";
        while (fgets(load_string, 1000, file)) {
            if (!strncmp(load_string, "#folder", 7)) {
                int pos = 7;
                while (load_string[pos] == ' ') pos++;
                strcpy(output_buf, load_string + pos);
                char *temp = output_buf;
                while (*temp) {
                    if (*temp == '\n') {
                        *temp = '\0';
                        break;
                    }
                    ++temp;
                }
            }
            if (!strncmp(load_string, "#database", 9)) {
                int pos = 9;
                while (load_string[pos] == ' ') pos++;
                strcpy(database, load_string + pos);
                char *temp = database;
                while (*temp) {
                    if (*temp == '\n') {
                        *temp = '\0';
                        break;
                    }
                    ++temp;
                }
                if (database[strlen(database) - 1] != '/') {
                    database[strlen(database) + 1] = '\0';
                    database[strlen(database)] = '/';
                }
            }
            if (!strncmp(load_string, "#output", 7)) {
                int pos = 7;
                while (load_string[pos] == ' ') pos++;
                if (load_string[pos] == '/') output_buf[0] = '\0'; // ignoring folder settings for absolute paths
                strcpy(output_buf + strlen(output_buf), load_string + pos);

                char *temp = output_buf;
                while (*temp) {
                    if (*temp == '\n') {
                        *temp = '\0';
                        break;
                    }
                    ++temp;
                }
            }
            if (!strncmp(load_string, "#masters", 8)) {
                unsigned int master_number_min = 0;
                unsigned int master_number_max = 0;

                size_t pos = 8;
                while (load_string[pos] == ' ') pos++;

                if (load_string[pos] == '|') {
                    // that's the split masters mode
                    const char *poss = load_string + pos;
                    ++poss;
                    while ((*poss) && (*poss != '|') && (*poss != '-')) ++poss;
                    if (!(*poss)) {
                        printf("Incorrect syntax for master file (no second |)\n");
                        abort();
                    }
                    if (*poss == '-') {
                        sscanf(load_string + pos, "|%u-%u|", &master_number_min, &master_number_max);
                    } else {
                        sscanf(load_string + pos, "|%u|", &master_number_min);
                        master_number_max = master_number_min;
                    }
                    if (!master_number_min) {
                        printf("Incorrect syntax for master file\n");
                        abort();
                    }
                    if (master_number_max < master_number_min) {
                        printf("Incorrect range of master integrals\n");
                        abort();
                    }
                    sprintf(masters_split_string, "-(%u-%u)", master_number_min, master_number_max);
                }
            }
        }
        fclose(file);

        if (!strncmp(output_buf + strlen(output_buf) - 7, ".tables", 7)) {
            output_buf[strlen(output_buf) - 7] = '\0';
        }
        command_type command;
        const int MASTER = 0;
        int result[4];
        int args[3];

        MPI_Recv(&command, 1, MPI_INT, MASTER, COMMAND, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
        while (command != command_type::FINISH) {
            MPI_Recv(args, 3, MPI_INT, MASTER, DATA, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            result[0] = args[0]; // x value
            result[1] = args[1]; // d value
            result[2] = args[2]; // p_index

            char table_filename[256];
            if (argc <= 7) {// no x-variable
                sprintf(table_filename, "%s-%d-%d%s.tables", output_buf, args[1], args[2], masters_split_string);
            } else {
                sprintf(table_filename, "%s-%d-%d-%d%s.tables", output_buf, args[1], args[0], args[2],
                        masters_split_string);
            }
            int res = reserve_table(table_filename);
            if (res == ALREADY_RESERVED) {
                result[3] = SUCCESS;
                MPI_Send(result, 4, MPI_INT, MASTER, RESULT, MPI_COMM_WORLD);
                MPI_Recv(&command, 1, MPI_INT, MASTER, COMMAND, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                continue;
            } else if (res == FAILED_TO_RESERVE) {
                abort();
            }

// Prepare to execute child process
            char *run_args[16];
            char par1[16] = "-variables";
            char par2[32];
            if (argc <= 7) {
                sprintf(par2, "%d-%d", args[1], args[2]);
            } else {
                sprintf(par2, "%d-%d-%d", args[1], args[0], args[2]); // d variable goes first!!
            }
            char par3[8] = "-c";
            char par4[16] = "-parallel";
            char par5[8] = "-silent";
            if (NET_SIZE == 2) par5[0] = '\0';
            run_args[0] = EXEC_PATH;
            run_args[1] = par1;
            run_args[2] = par2;
            run_args[3] = par3;
            run_args[4] = ARG_PATH;
            run_args[5] = par4;
            run_args[6] = par5;
            run_args[7] = nullptr;

            for (int i = 0; run_args[i] != nullptr; ++i) printf("%s ", run_args[i]);
            printf("\nSTARTING A TASK - %d-TH PROCESS\n", RANK);

            pid_t pid = fork();
            if (pid == -1) {
                printf("Error on fork\n");
                abort();
            }

            if (pid > 0) {
                // that's the parent process
                int status;
                waitpid(pid, &status, 0);
                if (WIFSIGNALED(status)) {
                    printf("TASK %d EXITED AFTER SIGNAL %d: %s\n", RANK, WTERMSIG(status), strsignal(WTERMSIG(status)));
                    result[3] = FAIL;
                } else if (!WIFEXITED(status)) {
                    printf("TASK %d EXITED WITH ERROR STATUS %d\n", RANK, status);
                    result[3] = FAIL;
                } else {
                    result[3] = WEXITSTATUS(status);
                    if (result[3]) {
                        printf("TASK %d ENDED WITH RETURN VALUE %d\n", RANK, WEXITSTATUS(status));
                    } else
                        printf("TASK %d ENDED SUCCESSFULLY\n", RANK);
                }
                if (cleanup_temp_files(table_filename, database, pid) == FAIL) {
                    abort();
                }
            } else {
                // that's the child process
                execv(EXEC_PATH, run_args);
                perror("execve");
                abort();
            }
            MPI_Send(result, 4, MPI_INT, MASTER, RESULT, MPI_COMM_WORLD);
            MPI_Recv(&command, 1, MPI_INT, MASTER, COMMAND, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
        }
    }
    MPI_Finalize();
    return 0;
}
