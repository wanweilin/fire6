default:
	@echo "Not building KLink and FLink by default, use \"make math\" or \"make all\" to build them"
	$(MAKE) -C ./sources

all:
	$(MAKE) -C ./sources
	$(MAKE) -C ./KLink
	$(MAKE) -C ./FLink

math:
	$(MAKE) -C ./KLink
	$(MAKE) -C ./FLink

test:
	bin/FIRE5 -test
	bin/FLink -test
	bin/KLink -test

.PHONY: cleanall
cleanall: clean cleanbin cleanbak cleandep cleantemp
	

.PHONY: clean
clean:
	rm -f sources/*.o
	rm -f ./KLink/*.o
	rm -f ./KLink/MathSide.c
	rm -f ./FLink/*.o
	rm -f ./FLink/gateToMath.c

.PHONY: cleanbin
cleanbin:
	rm -f sources/FIRE5
	rm -f ./KLink/KLink
	rm -f ./FLink/FLink


.PHONY: cleanbak
cleanbak:
	rm -f sources/*~
	rm -f sources/*backup
	rm -f sources/*bak
	rm -f sources/*kate-swp
	rm -f KLink/*~
	rm -f KLink/*backup
	rm -f KLink/*bak
	rm -f FLink/*~
	rm -f FLink/*backup
	rm -f FLink/*bak
	rm -f *~
	rm -f *backup
	rm -f *bak

.PHONY: cleantemp
cleantemp:
	rm -rf temp/*

dep: depend

depend:
	cd extra/snappy-1.1.1/ && ./configure --prefix=`pwd`/../../usr/ 
	$(MAKE) -C ./extra/snappy-1.1.1
	$(MAKE) -C ./extra/snappy-1.1.1 install
	cd extra/kyotocabinet-1.2.76/ && ./configure --prefix=`pwd`/../../usr/ 
	$(MAKE) -C ./extra/kyotocabinet-1.2.76
	$(MAKE) -C ./extra/kyotocabinet-1.2.76 install

lz4:
	$(MAKE) -C ./extra/lz4-r131
	$(MAKE) -C ./extra/lz4-r131 PREFIX=`pwd`/usr/ install

lz4u:
	if [ -f extra/lz4-r131/programs/lz4c ]; then $(MAKE) -C ./extra/lz4-r131 PREFIX=`pwd`/usr/ uninstall; fi;
	$(MAKE) -C ./extra/lz4-r131 PREFIX=`pwd`/usr/ clean



cleandep:
	rm -rf usr/include/*
	rm -rf usr/lib/*
	rm -rf usr/share/*
	rm -rf usr/lib64/*
	rm -rf usr/bin/*
	if [ -f extra/kyotocabinet-1.2.76/Makefile ]; then $(MAKE) -C ./extra/kyotocabinet-1.2.76 distclean; fi;
	if [ -f extra/snappy-1.1.1/Makefile ]; then $(MAKE) -C ./extra/snappy-1.1.1 distclean; fi;

