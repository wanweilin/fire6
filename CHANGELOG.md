# Changelog
All notable changes to this project will be documented in this file.  
This changelog uses following notations for sections:
- Added – for new features
- Improved – for general improvements
- Changed – for changes in existing functionality
- Deprecated – for soon-to-be removed features
- Removed – for removed features
- Maintenance – for tidying code and internal minor changes
- Fixed – for any bug fixes
- Security – in case of vulnerabilities
## [FIRE6.4] - 2019-11-1x
This release includes:
- Reworking and optimising MPI wrapper and **changes command line interface for it**
- Rational reconstruction optimisations
- Changes to configuration files
- Various bug fixes
### Added
- This CHANGELOG.md file
- MPI wrapper can accept arbitrary number of variables now. See [Changed]() for details on interface.
- FIRE6p executable now have option to skip table if it is already calculated.
- Rational reconstruction now have parallel mode, that significantly speeds it up
- Rational reconstruction can work on ranges of primes when some tables in-between are missing.
  For example, if tables for primes 1-7 and 10-14 are calculated, now RR still tries to reconstruct instead of exiting immediately.
### Improved
- Optimise MPI wrapper, now it doesn't spend time on checking tables' existence beforehand
  and delegates this to workers. Memory consumption is also optimised.
### Changed
- Completely rework MPI wrapper's command line interface. Now it takes special _variable string_ as argument, instead of
  old fixed positional args.  
  The string must be of following template: `d1-d2,x1-x2,f1-f2,p`, where `d1-d2` is range for variable and `p` is prime numbers limit.
  For example - '`00-110,4-5,1-1,6` is a valid string.  
  It should be noted, that any number of variables can now be used, yet their positioning in this variable string should match that of config file.  
  For further information refer to `--help` option of FIRE6_MPI.
- Rename MPI wrapper source file
### Deprecated
- \#small option in config is now obsolete as it was unsafe for calculations. Use `configure`'s option `--small_point` 
  to make point size 16 bytes instead of 24.
- \#memory option in config is now obsolete as it is default behaviour now. To change this, use `configure`'s option `--disk_database`
  to switch to disk database mode.
- \#clean option in config is now obsolete as we don't use semaphores anymore.
### Fixed
- Fix kyotocabinet bug that resulted in failure at entries over 2^31
### Maintenance
- Remove wrapper thread in favor of tar archive
- Update lz4 and zstd compressors
- Switch over to C++ timers for more exact time
- Switch over to C++ threads
- Various internal memory optimisations
- Various code cleanups and C++ transitions