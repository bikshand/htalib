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
 * Version: $Id: Test_HTA_flatten2.cpp,v 1.2 2006/04/26 18:53:00 vonpraun Exp $
 * Authors: Ganesh Bikshandi
 */

#include <iostream>
#include <cmath>
#include "htalib_mpi.h"

#define TESTNAME "HTA_flatten2"
#ifdef NDEBUG
#warning Testing without assertions!
#endif

#define TYPE int
typedef HTA<TYPE, 2, 0> HTA_0H;
typedef HTA<TYPE, 2, 1> HTA_1H;
using namespace std;

void init(int elems_per_tile, HTA_1H h) { 
  int i = 0;
  for (Shape<2>::iterator it = h.shape().begin(); it != h.shape().end(); ++it, ++i) {
    Tuple<2> t = *it;
    HTA_0H tile = h[t];
    if (tile.isLocal()) {
      TYPE* tmp = tile.raw();
      assert (tmp != NULL);
      for(int j=0; j < elems_per_tile; j++) 
	tmp[j] = i * elems_per_tile + j;
    }
  }
}

void run(Order ord) {

  HTA_1H h = 
    HTA_1H::alloc((Tuple<2>(4,4), Tuple<2>(2,2)), ord);

  // initialize
  init(16, h);
  
  cout << "h=" << h << endl;

  // then initialize according to row-major walk-through
  for(int i=0; i < 8; i++) {
    for(int j=0; j < 8; j++) {
      h (Tuple<2>(i, j)) = i * 8 + j ; 
    }
  }
  cout << "h=" << h << endl;
}


int main( int argc, char** argv) {
   MPI::init(&argc, &argv);

   cout << "tiled ----------------------------------------" << endl;
   run(TILE);
   cout << "row ----------------------------------------" << endl;
   run(ROW);

   MPI::barrier();
   Alloc::undeleted();
   MPI::finalize();
   cout << TESTNAME << " PASSED" << endl;
   return 0;
}

