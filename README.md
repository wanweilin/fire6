# README #

FIRE stands for Feynman Integral REduction

### Articles ###

* [FIRE3](http://arxiv.org/abs/0807.3243)
* [FIRE4](http://arxiv.org/abs/1302.5885)
* [FIRE5](http://arxiv.org/abs/1408.2372)
* [FIRE6] coming soon

### Installation ###

Either download a binary package, or

* git clone https://bitbucket.org/feynmanIntegrals/fire.git
* cd fire/FIRE6
* ./configure
* Now read the options provided by ./configure and reconfigure with desired options, for example
* ./configure --enable-zlib --enable-snappy --enable-lthreads --enable-tcmalloc
* make dep
* make

In case of changes in ./configure options it is recommended to have a clean rebuild
* make cleandep
* make clean
* make dep
* make

### Usage ###

* make test
* Follow the instuctions in the articles
* There are some examples in the examples folder

### More information ###

* For the package structure see FIRE6/README
* For examples listing see FIRE6/examples/README

### External packages ###

* Most of the packages that FIRE uses are open-source, so they are included in the FIRE distribution
* FIRE relies on the [Fermat](https://home.bway.net/lewis/) program by Robert Lewis. Fermat is free-ware, but has some restrictions for organizations. Fermat is shipped in the FIRE package, however it is the user responsibility to check, whether his use of Fermat is legal. If one does not accept the Fermat license, he should not use the C++ FIRE as well.
* Suggested usage is together with [LiteRed] (http://www.inp.nsk.su/~lee/programs/LiteRed/). Do not forget to include a reference to (https://arxiv.org/abs/1310.1145) in this case.
