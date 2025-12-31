HOME = /home/jiaguo/research
HTALIB=$(HOME)/htalib.new
ATLAS_HOME=$(HOME)/temp/ATLAS
ATLAS_LAPACK = $(ATLAS_HOME)/src/lapack
LAPACK_HOME=$(HOME)/temp/CLAPACK

CCC =g++
CC=gcc
CFLAGS = -g -O3 -DNDEBUG=1 -Wno-non-template-friend  -fpermissive -finline-limit=1000  -fomit-frame-pointer -funroll-all-loops  
INCLUDE = -I $(HTALIB)/src  -I$(HTALIB)/lib/pete-2.1.0/src -I/opt/intel/mkl/8.0/include -I $(ATLAS_HOME)/include -I $(ATLAS_HOME)/include/Linux_P4SSE2
INCLUDE_L = -I $(LAPACK_HOME)/SRC -I $(LAPACK_HOME)
LINK_A = -L$(ATLAS_HOME)/lib/Linux_P4SSE2 -lm -llapack -lcblas  -latlas
LINK_M= -L/opt/intel/mkl/8.0/lib/32 -lmkl -lmkl_lapack -lguide -lpthread -lm
LINK_L= $(LAPACK_HOME)/tmglib_LINUX.a $(LAPACK_HOME)/lapack_LINUX.a -L $(ATLAS_HOME)/lib/Linux_P4SSE2 $(LAPACK_HOME)/libcblaswr.a -lcblas -latlas $(LAPACK_HOME)/F2CLIBS/libF77.a $(LAPACK_HOME)/F2CLIBS/libI77.a -lm -lc 
all: dgefb.exe #atlas.exe mkl.exe row.exe dgefb.exe tran.exe lapack.exe #m_atlas.exe m_mkl.exe
dgefb.exe : helper.h hta_helper.h  dgefb.cpp
	$(CCC) $(CFLAGS) $(INCLUDE) dgefb.cpp -o dgefb.exe $(LINK_A) 

atlas.exe: utility.h atlas.cpp
	$(CCC) $(CFLAGS) $(INCLUDE) atlas.cpp $(ATLAS_LAPACK)/ATL_dgetrfR.o -o atlas.exe  $(LINK_A)

mkl.exe: utility.h mkl.cpp
	$(CCC) $(CFLAGS) $(INCLUDE) mkl.cpp -o mkl.exe $(LINK_M)
row.exe: helper_row.h hta_helper_row.h dgefb_row.cpp
	$(CCC) $(CFLAGS) $(INCLUDE) dgefb_row.cpp -o row.exe $(LINK_A) $(LINK_B) 
tran.exe: helper_row.h hta_helper_tran.h dgefb_tran.cpp
	$(CCC) $(CFLAGS) $(INCLUDE) dgefb_tran.cpp -o tran.exe $(LINK_A) 
m_atlas.exe: mat_atlas.cpp
	 $(CCC) $(CFLAGS) $(INCLUDE) mat_atlas.cpp -o m_atlas.exe  $(LINK_A)
m_mkl.exe: mat_mkl.cpp
	$(CCC) $(CFLAGS) $(INCLUDE) mat_mkl.cpp -o m_mkl.exe $(LINK_M)
lapack.exe: lapack.cpp
	$(CCC) $(CFLAGS) $(INCLUDE_L) lapack.cpp $(LAPACK_HOME)/SRC/dgetrf.o -o lapack.exe $(LINK_L) 
clean:
	rm -f *.o *.exe *~


