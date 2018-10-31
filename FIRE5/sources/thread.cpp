/* thread.cpp by Alexander Smirnov
* This file is a part of the FIRE package
*/

#include <sys/socket.h>
#include <netinet/in.h>
#include <netdb.h>

#include "functions.h"

string common::FIRE_folder;
string common::config_file;

extern unsigned long long primes[128];

#ifdef WITH_DEBUG

#include <execinfo.h>
#include <signal.h>

void handler(int sig) {
    void *array[32];
    char **messages = (char **) NULL;
    size_t size;

    // get void*'s for all entries on the stack
    size = backtrace(array, 32);

    // print out all the frames to stderr
    fprintf(stderr, "Error: signal %d:\n", sig);

    cerr << "Quick backtrace summary" << endl;
    backtrace_symbols_fd(array, size, STDERR_FILENO);

    cout << "Detailed backtrace summary" << endl;
    messages = backtrace_symbols(array, size);
    /* skip first stack frame (points here) */
    printf("[bt] Execution path:\n");
    for (int i = 1; i < size; ++i) {
        printf("[bt] #%d %s\n", i, messages[i]);
        char syscom[256];
        char c = ' ';
#ifdef PRIME
        c = 'p';
#endif
        sprintf(syscom, "addr2line %p -f -p -i -e %sFLAME5%c", array[i], common::FIRE_folder.c_str(), c);
        if (system(syscom)) {
            printf("Install addr2line for more details next time\n");
        }
    }
    exit(2);
}
#endif

//main
int main(int argc, char *argv[]) {
#ifdef WITH_DEBUG
    signal(SIGSEGV, handler);  //install handler to print errors
    signal(SIGBUS, handler);   //bus error, significant memory problems
    signal(SIGABRT, handler);  // comes from abort()
#endif
    common::remote_worker = true;
    int sector;
    int thread_number;
    string output;
    set<point, indirect_more> points;

    if ((argc == 2) && !strcmp(argv[1], "-test")) {
        printf("Ok\n");
        return 0;
    }

    char current[PATH_MAX];
    if (!getcwd(current, PATH_MAX)) {
        cerr << "Can't get current dir name" << endl;
        return 1;
    }
    string scurrent = (string) current;

    string srun = (string) argv[0];

    // this is important, there's the length of program name here!
#ifdef PRIME
    srun = srun.substr(0, srun.length() - 7);
#else
    srun = srun.substr(0, srun.length() - 6);
#endif

    getUserName(common::username);
    if (srun[0] == '/') {  // running with full path
        common::FIRE_folder = srun;
    } else { //relative path, using current dir
        common::FIRE_folder = scurrent + "/" + srun;
    }

    string in = (string) argv[0];
    if ((argc > 1)) {
#ifdef PRIME
        if (((string) argv[1]) != "-c") {
            const char *pos = argv[1];
            while ((*pos != '\0') && (*pos != ' ')) {  // searching for a separator
                if (*pos == '-') break;
                ++pos;
            }
            if (*pos == '-') {
                sscanf(argv[1], "%hu", &common::d_value);
                common::change_tables_name_d = true;
                ++pos; // position to start reading prime number or second variable value
                const char *pos2 = pos;
                while ((*pos2 != '\0') && (*pos2 != ' ')) {  // searching for a separator
                    if (*pos2 == '-') break;
                    ++pos2;
                }
                if (*pos2 == '-') {
                    sscanf(pos, "%hu", &common::x_value); // read out value for second variable
                    common::change_tables_name_x = true;
                    pos = pos2;
                    ++pos; // let's start reading prime number after the last -
                }
            } else {
                pos = argv[1]; // moving to start to read prime number
            }
            sscanf(pos, "%hu", &common::prime_number);
            common::prime = primes[common::prime_number];
            common::change_tables_name = true;
        }
#endif
        in = (string) argv[2];
        common::config_file = in;
    }

    if ((argc != 3) && (argc != 4) && (argc != 7) && (argc != 8)) {
        cerr << "Incorrect arguments (" << argc << ")" << endl;
        cerr << "Syntax is " << endl << "-c CONFIGNAME sector" << endl << "or" << endl
             << "-c CONFIGNAME sector thread_number pipe_out pipe_in -mpi(optional)" << endl;
        throw 1;
    }

    if (argc == 3) {
        sector = 0;
    } else {
        s2i(argv[3], sector);
    }

    if (argc > 5) {
        s2i(argv[4], thread_number);
        int fd;
        s2i(argv[5], fd);
        common::child_stream_from_child = fdopen(fd, "w");
        s2i(argv[6], fd);
        common::child_stream_to_child = fdopen(fd, "r");
        if (argc >= 8) {
            common::mpi_series = (!(strcmp(argv[7], "-mpi"))) || (!(strcmp(argv[7], "-mpi_silent")));
            common::silent = (!(strcmp(argv[7], "-mpi_silent")));
        }

        // thread uses port only called with sector 0, but it does not happen with mpi
        if (parse_config((in + ".config").c_str(), points, output, sector, false)) {
            return -1;
        }
    } else {
        thread_number = 0;
        cout << "Forcing no send to parent" << endl;
        if (parse_config((in + ".config").c_str(), points, output, sector, true)) {
            return -1;
        }
    }

    if (sector > 0) { // forward or just the one pass in case of reverse mode!
        Laporta(thread_number, sector);
    } else if (sector < 0) {// backward
        perform_substitution(thread_number, -sector);
    } else { // receive tasks from master
        work_with_master();
    }

    if (argc > 5) {
        fclose(common::child_stream_from_child);
        fclose(common::child_stream_to_child);
    }

    if ((!common::send_to_parent) || (common::receive_from_child)) {
        closeCalc();
        equation::f_stop = true;

        for (int i = 0; i != common::f_number; ++i) {
            sem_post(equation::f_submit_sem[i % common::f_queues]);
        }
        for (int i = 0; i != common::f_number; ++i) {
            pthread_join(equation::f_threads[i], NULL);
        }

        // clean up semaphores
        char sname[32];
        char rname[32];
        int pid = (int) getpid();
        for (int i = 0; i != common::f_queues; ++i) {
            sprintf(sname, "%s:FIRE_fs%d:%d", common::username, i, pid);
            sem_unlink(sname);
        }
        for (int i = 0; i != common::lthreads_number; ++i) {
            sprintf(rname, "%s:FIRE_fr%d:%d", common::username, i, pid);
            sem_unlink(rname);
        }
    }
    free(common::sector_numbers_fast);
    for (unsigned int i = 0; i != (1 << (common::dimension)); ++i) {
        if (common::orderings_fast != NULL) {
            free(common::orderings_fast[i]);
        }
    }
    free(common::orderings_fast);
    return 0;
}
