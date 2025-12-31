
#
# to compile for the serial version: make CLASS=S
#
# to compiler for upc: make CLASS=S HTA_TRAIT=2
#


SHELL=/bin/sh

# nas 
BENCHMARK=cg
BENCHMARKU=CG
OBJS = cg.o ${COMMON}/c_print_results.o ${COMMON}/c_${RAND}.o ${COMMON}/c_timers.o ${COMMON}/c_wtime.o
include ../config/make.def
include ../sys/make.common

# hta 
#all the default flags are specfied in make.def (03, dndebug etc)
#add only -g and -pg flags in this Makefile

include ../../../config/make.def
HTA_DLEVEL=-1
HTA_WLEVEL=-1
HTA_DEBUG_TIME=0
HTA_DEBUG_MEM=0
HTA_DEBUG_COUNT=0

ifeq (${HTA_TRAIT}, 4)
# mpi 
   include ../../../config/mpi.def
# for debugging
#   CFLAGS += -g 
#  CCFLAGS = -g 
   
#   CFLAGS += -DNDEBUG=1 -O3
    
# with profiling
#   CFLAGS += -pg 
#   CCFLAGS +=  -pg 
#   CCLINKFLAGS += -pg

   CC_LIB += ${MPI_LIB}
   CC_LIB += ${LDFLAGS}

#  CC = mpicc
#  CCLINK = mpiCC
#  CCC = mpiCC 

else 
ifeq (${HTA_TRAIT}, 3)
# sparse serial
# with profiling
   CFLAGS += 
   CCFLAGS = -g  
   CCLINKFLAGS += 

# w/o profiling
   CFLAGS += -DNDEBUG=1 -O3
   CCFLAGS += -DNDEBUG=1 -O3

#   CCFLAGS += ${CXXFLAGS} 
#   CC_LIB += ${LDFLAGS}
   
   CC = mpicc
   CCLINK = mpiCC
   CCC = mpiCC 

else 
ifeq (${HTA_TRAIT}, 2)
# upc 
	include ../../../config/upc.def
	CCFLAGS += ${CXXFLAGS} 
	CC_LIB += ${UPC_LIB}  # notice that upc_lib must be the last lib in the ld cmd line.
	CC = g++
        CCLINK = g++
        OBJS += main.o
else
# serial is default
   HTA_TRAIT = 1

# for debugging
   CFLAGS += -g
   CCFLAGS = -g

# w/o profiling
#   CFLAGS += -DNDEBUG=1 
#   CCFLAGS += -DNDEBUG=1 -O3   

# with profiling
   CFLAGS += -g -pg -DNDEBUG=1
   CCFLAGS = -g -pg -DNDEBUG=1 -O3
   CCLINKFLAGS += -pg

endif
endif
endif

${PROGRAM}: config ${OBJS}
	${CCLINK}  -o ${PROGRAM} ${OBJS} ${CC_LIB} ${CCLINKFLAGS}

cg.o:   ../../../src/*.h cg.cpp cg.h npbparams.h
	${CCCOMPILE} -DHTA_DLEVEL=${HTA_DLEVEL}  ${CXXFLAGS}  -DHTA_WLEVEL=${HTA_WLEVEL} -DHTA_TRAIT=${HTA_TRAIT} -DHTA_DEBUG_COUNT=${HTA_DEBUG_COUNT} -DHTA_DEBUG_TIME=${HTA_DEBUG_TIME} -DHTA_DEBUG_MEM=${HTA_DEBUG_MEM} cg.cpp

clean::
	- rm -f *.o *~ 
	- rm -f npbparams.h core
	- rm -r ../common/*.o
	- rm -f ../bin/cg.*


