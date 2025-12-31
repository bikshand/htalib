
#
# to compile for the serial version: make CLASS=S
# to compile for upc: make CLASS=S HTA_TRAIT=2
#

SHELL=/bin/sh

# nas
BENCHMARK=is
BENCHMARKU=IS
OBJS = is.o ${COMMON}/c_print_results.o ${COMMON}/c_${RAND}.o ${COMMON}/c_timers.o ${COMMON}/c_wtime.o
include ../config/make.def
include ../sys/make.common

# hta
HTA_DLEVEL=-1
HTA_WLEVEL=-1
HTA_DEBUG_TIME=0
HTA_DEBUG_MEM=0
HTA_DEBUG_COUNT=0

ifeq (${HTA_TRAIT}, 4)
# mpi
   include ../../../config/mpi.def
HTA_DLEVEL=-1
HTA_WLEVEL=-1
   CCFLAGS += ${CXXFLAGS} 
   CC_LIB += ${MPI_LIB}
#  CCC = mpiCC
#  CC = mpicc
#  CCLINK = mpiCC
# for debugging
#   CFLAGS += -g 
#   CCFLAGS = -g 
#
# with profiling
#   CFLAGS += -pg 
#   CCFLAGS += -g -pg 
#   CCLINKFLAGS += -pg

   CCFLAGS += ${CXXFLAGS} 
   CC_LIB += ${MPI_LIB}
else
ifeq (${HTA_TRAIT}, 2)
# upc 
# notice that upc_lib must be the last lib in the ld cmd line.
   include ../../../config/upc.def
   CCFLAGS += ${CXXFLAGS} 
   CC_LIB += ${UPC_LIB}
   OBJS += main.o
else
# serial is default
   HTA_TRAIT = 1

# for debugging
#   CFLAGS += -g
#   CCFLAGS = -g

# w/o profiling
   CFLAGS += -DNDEBUG=1 
   CCFLAGS += -DNDEBUG=1 -O3   

# with profiling
#   CFLAGS += -g -pg -DNDEBUG=1
#   CCFLAGS = -g -pg -DNDEBUG=1 -O3
#   CCLINKFLAGS += -pg
endif
endif         

${PROGRAM}: config ${OBJS}
	${CCLINK} -o ${PROGRAM} ${OBJS} ${CC_LIB} ${CCLINKFLAGS}

is.o:   ../../../src/*.h is.cpp is.h npbparams.h
	echo HTA_TRAIT = $(HTA_TRAIT)
	echo CXXFLAGS = $(CXXFLAGS)
	${CCCOMPILE} ${CXXFLAGS} -DHTA_DLEVEL=${HTA_DLEVEL} -DHTA_WLEVEL=${HTA_WLEVEL} -DHTA_TRAIT=${HTA_TRAIT} -DMPICH_IGNORE_CXX_SEEK is.cpp

clean::
	- rm -f *.o *~ 
	- rm -f npbparams.h core
	- rm -f ../../bin/is.*


