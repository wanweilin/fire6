# README #

FIRE stands for Feynman Integral REduction

### Articles ###

* [FIRE3](http://arxiv.org/abs/0807.3243)
* [FIRE4](http://arxiv.org/abs/1302.5885)
* [FIRE5](http://arxiv.org/abs/1408.2372)

### Installation ###

Either download a binary package, or

* git clone https://bitbucket.org/feynmanIntegrals/fire.git
* cd fire/FIRE5
* make dep (if you do not have kyotocabinet and snappy installed)
* make

### Usage ###

* make test (just to get sure that the binaries work)
* Follow the instuctions in the articles
* There are some examples in the examples folder

### More information ###

* For the package structure see FIRE5/README
* For examples listing see FIRE5/examples/README

### External packages ###

* Most of the packages that FIRE uses are open-source, so they are included in the FIRE distribution
* FIRE relies on the [Fermat](https://home.bway.net/lewis/) program by Robert Lewis. Fermat is free-ware, but has some restrictions for organizations. Fermat is shipped in the FIRE package, however it is the user responsibility to check, whether his use of Fermat is legal. If one does not accept the Fermat license, he should not use the C++ FIRE as well.