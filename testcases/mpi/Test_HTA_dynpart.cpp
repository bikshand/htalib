/* Copyright (c) 2007 James C. Brodman,    University of Illinois at Urbana-Champaign
                      Basilio B. Fraguela, Universidade da Coruna */

#include <iostream>
#include "htalib_mpi.h"

#define TESTNAME "HTA_dynpart"
#ifdef NDEBUG
#warning Testing without assertions!
#endif

typedef HTA<int, 2> HTA_type2;
typedef HTA<int, 1> HTA_type1;

namespace {
  const char * const Separator = "--------------------------\n";
  const char * const BigSeparator = "*******************************\n";

  struct PPart {
    void operator() (HTA_type1 h) {
      int len = h.shape().size()[0];
      int pos = h.memMap().leafPos()[0];
      
      printf("Part (Pos: %d len: %d)\n", pos, len);
      h.addPartition(Tuple<1>(0), Tuple<1>(len / 2));
      printf("My level: %d Child level: %d\n", h.level(), h(Tuple<1>(0)).level());
    }
 };

 struct Process {
   void operator() (HTA_type1 h) {
     int len = h.shape().size()[0];
     int pos = h.memMap().leafPos()[0];
     printf("Process THR %d: Part (Pos: %d len: %d level= %d)\n", Traits::Default::myPlace(), pos, len, h.level());
     cout << h.shape() << " : " << h << Separator;
   }
 };
  
 int sync_all(HTA_type1 &a)
 { int r = 0;
   
   int sz = a.leafSize()[0];
   MPI_Barrier(MPI_COMM_WORLD);
    /*
     for(int i = 0; i < sz; ++i)
     r += a[Tuple<1>(i)];
     */
   return r;
 }
 
}


void test1()
{ int N = 5;
  int tiles = 4;
  int itmp;

  HTA_type1 a = HTA_type1::alloc(1, (Tuple<1>(N), Tuple<1>(tiles)), NULL,  TILE);
  
  for (int i = 0; i < N*tiles; i++) {
    a[Tuple<1>(i)] = i;
  }

  //cout << a << endl;
  HTA_type1 b = a(Tuple<1>(0));
  if(b.isLocal()) {
    cout << "a level: " << a.level() <<  " b level: " << b.level() << endl;
    cout << "Local test on input tile: " << endl;
    cout << b << Separator;
  }
  
  b.addPartition(Tuple<1>(0), Tuple<1>(3));
  b.addPartition(Tuple<1>(0), Tuple<1>(2));
  
  HTA_type1 c = b((Triplet(0,1)));
  
  if(b.isLocal()) {
    cout << "Two partitions added at positions 2 and 3\n";
    cout << "a level w part: " << a.level() <<  " b level: " << b.level() << endl;
    cout << b << Separator;
  }
  
  b.rmPartition(Tuple<1>(2));
  
  if(b.isLocal()) {
    cout << "Second partition removed\n";
    cout << "a level: " << a.level() <<  " b level: " << b.level() << endl;
    cout << b << Separator;
  }
  
  b.rmPartition(Tuple<1>(1));
  
  if(b.isLocal()) {
    cout << "Local test done. Subpartitions removed\n";
    cout << "a level: " << a.level() <<  " b level: " << b.level() << endl;
    cout << "Global test:\n" << Separator;
  }
  
  itmp = sync_all(a); //This synchronizes the mpi threads
  
  a.hmap(PPart(), 0);
  
  cout << a << Separator;
  
  itmp = sync_all(a); //This synchronizes the mpi threads
  
  if(b.isLocal()) {
    cout << "a level w part: " << a.level() <<  " b level: " << b.level() << endl;
    cout << "Processing:\n" << Separator;
  }
  
  itmp = sync_all(a); //This synchronizes the mpi threads
  
  a.hmap(Process(), 0);
  
  itmp = sync_all(a); //This synchronizes the mpi threads
}

void test2() 
{ int N = 4;
  int tiles = 2;
  int itmp;
  
  HTA_type2 a = 
    HTA_type2::alloc(1, 
		    (Tuple<2>(N, N), 
		     Tuple<2>(tiles,tiles)), 
		    NULL, /*ROW*/ TILE);
  int x = 0;
  for (int i = 0; i < N*tiles; i++) {
    for (int j = 0; j < N*tiles; j++) {
      a[Tuple<2>(i,j)] = x++;
    }
  }
  
  //cout << a << endl;
  HTA_type2 b = a(Tuple<2>(0,0));
  if(b.isLocal())
    cout << b << Separator;
  
  b.addPartition(Tuple<2>(0,0), Tuple<2>(2,2));
  b.addPartition(Tuple<2>(0,0), Tuple<2>(1,1));
  if(b.isLocal())
    cout << b << Separator;
  
  b.rmPartition(Tuple<2>(1,1));
  
  if(b.isLocal())
    cout << b << Separator;
  
  itmp = a[Tuple<2>(0,0)]; //This synchronizes the mpi threads
  
  //cout << a << endl;
  HTA_type2 c = a(Tuple<2>(1,1));
  if(c.isLocal())
    cout << c << Separator;
  c.addPartition(Tuple<2>(0,0), Tuple<2>(1,1));
  c.addPartition(Tuple<2>(1,1), Tuple<2>(1,1));
  if(c.isLocal())
    cout << c << Separator;
}

int main(int argc, char* argv[])
{
  Traits::Default::init(argc, argv);

  test1();

  if( !Traits::Default::myPlace() ) {
    cout << endl<< BigSeparator << "  Test 2\n" << BigSeparator << endl;
  }
  
  test2();

  Traits::Default::finalize();

  cout << TESTNAME << " PASSED" << endl;
  return 0;
}
