/**
 * IBM SOFTWARE DISCLAIMER 
 *
 * This file is part of htalib, a library for hierarchically tiled arrays.
 * Copyright (c) 2005 IBM Corporation.
 *
 * Permission to use, copy, modify and distribute this software for
 * any noncommercial purpose and without fee is hereby granted,
 * provided that this copyright and permission notice appear on all
 * copies of the software. The name of the IBM Corporation may not be
 * used in any advertising or publicity pertaining to the use of the
 * software. IBM makes no warranty or representations about the
 * suitability of the software for any purpose.  It is provided "AS
 * IS" without any express or implied warranty, including the implied
 * warranties of merchantability, fitness for a particular purpose and
 * non-infringement.  IBM shall not be liable for any direct,
 * indirect, special or consequential damages resulting from the loss
 * of use, data or projects, whether in an action of contract or tort,
 * arising out of or in connection with the use or performance of this
 * software.  
 */

/*
 * Version: $Id: Test_HTA_mapReduce.cpp,v 1.6 2006/06/07 21:29:01 gabrielt Exp $
 * Authors: Ganesh Bikshandi
 */



#include <iostream>
#include <cmath>

#include "htalib_mpi.h"

#define TESTNAME "HTA_mapReduce"
#ifdef NDEBUG
#warning Testing without assertions!
#endif

#define TYPE int
typedef HTA<TYPE, 2> HTA_0H;
typedef HTA<TYPE, 2> HTA_1H;
using namespace std;

void init(int elems_per_tile, HTA_1H h) { 
  int i = 0;
  for (Shape<2>::iterator it = h.shape().begin(); it != h.shape().end(); ++it, ++i) {
    Tuple<2> t = *it;
    HTA_0H tile = h(t);
    if (tile.isLocal()) {
      TYPE* tmp = tile.raw();
      assert (tmp != NULL);
      for(int j=0; j < elems_per_tile; j++) 
	tmp[j] = i * elems_per_tile + j;
    }
  }
}

template<typename T, int N, int DIM>
struct XchgData 
{
  Tuple<DIM> key[N];
  T val[N];
};

template<typename T, int N, int DIM>
struct MaxN : public Operator::MapReduce<T, XchgData<T, N, DIM>, DIM>  
{

  MaxN() : minIdx_(0) { }
  
  void reduce (const XchgData<T, N, DIM>& d) 
  { 
    for (int i = 0; i < N; i++) 
      map_tuple (d.key[i], d.val[i]);
  }
  
  void map_tuple (const Tuple<DIM>& key, T val) 
  { 
    if (val > data_.val[minIdx_]) {
      data_.val[minIdx_] = val;
      data_.key[minIdx_] = key;
      T min = val;
      for (int i = 0; i < N; i++) {
	if (data_.val[i] < min) {
	  min = data_.val[i];
	  minIdx_ = i;
	}
      }
    }
  } // map

  Operator::MapReduceKey keyType () const { return Operator::MR_TUPLE; }

  virtual const XchgData<T, N, DIM>& result () const 
  {
    return data_;
  }

  void print() 
  {
    cout << "Maxima are: ";
    for (int i = 0; i < N; ++i) 
      cout << data_.key[i] << "=" << data_.val[i] << " ";
    cout << endl;
  }
  
private:
  XchgData<T, N, DIM> data_;
  int minIdx_;
}; // struct MaxN

void level_1() 
{
  cout << "level 1 start -----------------------------------" << endl;
  // allocate HTA

  HTA_1H a =  HTA_1H::alloc (1, (Tuple<2>(2,2), Tuple<2>(2,2)), NULL, ROW); 

  // init (4, a);
  HTA_1H::map(Operator::rand<TYPE>(100), a);

  cout << "a=" << endl << a << endl;

  cout << "-----------------------------------" << endl;

  /* test of library version ... */
  MaxN<TYPE, 5, 2> op;
  a.mapReduce (op);
  op.print();

  cout << "level 1 end -----------------------------------" << endl;
}

int main( int argc, char** argv) {
   MPI::init(&argc, &argv);

   level_1();

   MPI::barrier();
   Alloc::undeleted();
   MPI::finalize();
   cout << TESTNAME << " PASSED" << endl;
   return 0;
}


/* expected output for two threads is 

level 1 start -----------------------------------
level 1 start -----------------------------------
a=
a=

-----------------------------------

        83      77
        86      15
        
        83      77
        86      15
        
        93      86
        35      92
        
        93      86
        35      92
        

-----------------------------------
Maxima are: (2, 2)=93 (2, 0)=93 (3, 1)=92 (3, 3)=92 (2, 1)=86 
level 1 end -----------------------------------
HTA_mapReduce PASSED
Maxima are: (2, 0)=93 (2, 2)=93 (3, 3)=92 (3, 1)=92 (2, 3)=86 
level 1 end -----------------------------------
HTA_mapReduce PASSED
0 says: Have a nice day!
1 says: Have a nice day!

*/

