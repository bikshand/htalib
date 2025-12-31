
1. Installation instructions.

1.1. tar -xzf htalib.0.1.tgz
1.2. cd htalib
1.3. ./configure

2. If you want to run the NAS benchmarks:

2.1. cd htalib/benchmarks/NAS_PRIVATE/config
2.2. cp make.def.template make.def
2.3. adjust make.def to your system,
     mainly to enable it to compile MPI programs
2.4. To compile each benchmark go to it subdirectory and run
    make CLASS=<class> HTA_TRAIT=<num>
    where num = 1 for sequential version
                             3 for UPC parallel version
                             4 for MPI parallel version
2.4.1 When compiling FT include in make line: HTA_NAS_FT=1 FT_Z=0

3. Usage of htalib:
  include in your source htalib.h and add to the compiler command line:
  -I <dir where you unpacked htalib>/htalib/src
  -DHTA_TRAIT=<num>      with the values specified in 2.4 depending
                         on the kind of code you want to generate.

  Many examples of HTA syntax can be found in
 <dir where you unpacked htalib>/htalib/tescases

4. More documentation
   Check <dir where you unpacked htalib>/htalib/doc
   particularly the summary, the PPoPP06 and LCPC06 papers
   and api.txt Notice there is also a script to run doxygen
   on htalib.
