#
# to compile for the serial version: make CLASS=S
#
# to compiler for upc: make CLASS=S HTA_TRAIT=2
#


include ../config/make.def

#nas
SHELL=/bin/sh
BENCHMARK=mg
BENCHMARKU=MG
OBJS = mg.o ${COMMON}/c_print_results.o ${COMMON}/c_timers.o ${COMMON}/c_wtime.o
include ../sys/make.common

#hta
HTA_DLEVEL=-1
HTA_WLEVEL=-1
HTA_DEBUG_TIME=0
HTA_DEBUG_MEM=0
HTA_DEBUG_COUNT=0
HTA_TRAIT=4
ifeq (${HTA_TRAIT}, 4)
# mpi
# notice that upc_lib must be the last lib in the ld cmd line.
   include ../../../config/mpi.def

# for debugging
#   CFLAGS += -g 
#   CCFLAGS = -g 
   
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
   CFLAGS += -g 
   CCFLAGS = -g
   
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
	${CCLINK} ${CCLINKFLAGS} -o ${PROGRAM} ${OBJS} ${CC_LIB}

mg.o:   ../../../src/*.h mg.cpp mg.h npbparams.h
	${CCCOMPILE} -DHTA_DLEVEL=${HTA_DLEVEL} -DHTA_WLEVEL=${HTA_WLEVEL} -DHTA_TRAIT=${HTA_TRAIT} -DHTA_DEBUG_COUNT=${HTA_DEBUG_COUNT} -DHTA_DEBUG_TIME=${HTA_DEBUG_TIME} -DHTA_DEBUG_MEM=${HTA_DEBUG_MEM} mg.cpp

clean::
	- rm -f *.o *~ 
	- rm -f npbparams.h core
	- rm -r ../common/*.o

