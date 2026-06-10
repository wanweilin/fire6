/**
 * @file thread.cpp
 * @author Alexander Smirnov
 *
 * This file is a part of the FIRE package.
 * This file is used to compile FLAME binaries.
 *
*/

#include "handler.h"
#include "functions.h"
#include "parser.h"

string common::FIRE_folder;
string common::config_file;

/**
* FLAME binaries can be started either the same way like FIRE for the port connection (see first test)
* or called by FIRE.
* FLAME binaries can be started manually to work in a particular sector with -sector sector_number,
* but only with already existing database.
* Positive numbers mean forward pass, negative - backward.
*
* fire6-scaling: the whole entry logic lives in flame_main() (functions.cpp)
* so that FIRE's zygote workers can run it in-process without execv'ing this
* binary (saving ~10 ms of static init + ld.so per sector task). This wrapper
* keeps the standalone FLAME binary behaving exactly as before.
* @param argc number of arguments
* @param argv array of arguments
* @return successfullness
*/
int main(int argc, char *argv[]) {

#ifdef WITH_DEBUG
    attach_handler();
#endif

    if ((argc == 2) && !strcmp(argv[1], "-test")) {
        printf("Ok\n");
        return 0;
    }

    return flame_main(argc, argv);
}
