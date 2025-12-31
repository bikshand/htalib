
#
# to compile for the serial version: make CLASS=S
# to compile for upc: make CLASS=S HTA_TRAIT=2
#

SHELL=/bin/sh

# nas 
BENCHMARK=ft
BENCHMARKU=FT
OBJS = ft.o ${COMMON}/c_print_results.o ${COMMON}/c_timers.o ${COMMON}/c_wtime.o
include ../config/make.def
include ../sys/make.common

# hta 
include ../../../config/make.def
HTA_DLEVEL=-1
HTA_WLEVEL=-1
HTA_DEBUG_TIME=0
HTA_DEBUG_MEM=0
HTA_DEBUG_COUNT=0

ifeq (${FT_Z}, )
FT_Z = 0
endif

ifeq (${HTA_TRAIT}, 4)
# mpi
# notice that upc_lib must be the last lib in the ld cmd line.
   include ../../../config/mpi.def
   CCFLAGS += ${CXXFLAGS} 
   CC_LIB += ${MPI_LIB}
#  CCC = mpiCC
#  CC = mpicc
#  CCLINK = mpiCC
#   CFLAGS += -g
#   CCFLAGS = -g -w   
# with profiling
#   CFLAGS += -g -pg 
#   CCFLAGS += -g -pg 
#   CCLINKFLAGS += -pg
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
   CFLAGS += -g
   CCFLAGS += -g   
   CCFLAGS += -g
# w/o profiling
#   CFLAGS += -DNDEBUG=1 -g
#   CCFLAGS += -DNDEBUG=1 -g   
#   CCFLAGS += -DNDEBUG=1 -O3 -g

# with profiling
#   CFLAGS += -g -pg -DNDEBUG=1
#   CCFLAGS = -g -pg -DNDEBUG=1 -O3
#   CCLINKFLAGS += -pg
endif
endif

${PROGRAM}: config ${OBJS}
	${CCLINK} -o ${PROGRAM} ${OBJS} ${CC_LIB} ${LDFLAGS} ${CCLINKFLAGS}

ft.o:   ../../../src/*.h ft.cpp ft.h npbparams.h
	${CCCOMPILE} ${CXXFLAGS} -DHTA_DLEVEL=${HTA_DLEVEL} -DHTA_WLEVEL=${HTA_WLEVEL} -DHTA_TRAIT=${HTA_TRAIT} -DHTA_NAS_FT=${HTA_NAS_FT} -DFT_Z=${FT_Z} -DMPICH_IGNORE_CXX_SEEK  -DHTA_DEBUG_TIME=${HTA_DEBUG_TIME} ft.cpp

clean::
	- rm -f *.o *~ 
	- rm -f npbparams.h core
	- rm -r ../bin/ft.*



