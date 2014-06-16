

default:
	$(MAKE) -C ./sources

.PHONY: cleanall
cleanall: clean cleanbin cleanbak
	

.PHONY: clean
clean:
	rm -f sources/*.o

.PHONY: cleanbin
cleanbin:
	rm -f sources/FIRE5

.PHONY: cleanbak
cleanbak:
	rm -f sources/*~
	rm -f sources/*backup
	rm -f *~
	rm -rf temp/*
