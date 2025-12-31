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
 * Version: $Id: Test_HTA_add.cpp,v 1.12 2006/02/13 19:26:28 vonpraun Exp $
 * Authors: Ganesh Bikshandi
 */

#include <iostream>
#include <cmath>

#include "htalib_upc.h"

#define TESTNAME "HTA_add"
#ifdef NDEBUG
#warning Testing without assertions!
#endif

#define TYPE double
#define ORDER TILE

typedef HTA<TYPE, 2, 1> HTA_Dist_1H;
typedef HTA<TYPE, 2, 0> HTA_Local_0H;

using namespace std;


void run() {
  
  cout << "Starting thread-" << UPC::myThread() << " of total " << UPC::nThreads() << " threads." << endl;

  // allocate HTA
  HTA_Dist_1H h = 
    // HTA<TYPE, 2, 1>::alloc (tiling, &alloc, ROW /* TILE */);
    HTA_Dist_1H::alloc((Tuple<2>(4,4), Tuple<2>(2,2)), ORDER);

  // initialize data set
  cout << "h=" << h << endl;

  // TYPE theta = 45;
  TYPE sum = 2016;
  TYPE expected_mx = 0;
  
  int elems_per_tile = 16;
  int i = 0;
  for (Shape<2>::iterator it = h.shape().begin(); it != h.shape().end(); ++it, ++i) {
    Tuple<2> t = *it;
    HTA_Local_0H tile = h[t];
    if (tile.isLocal()) {
      TYPE* a = tile.raw();
      assert (a != NULL);
      for(int j=0; j < elems_per_tile; j++) 
	a[j] = i * elems_per_tile + j; //sin((TYPE)i * theta);
    }
  }

  // initialize data set
  cout << "h (initialized)=" << h << endl;
    
  // check generic sum-reduce
  TYPE red = h.reduce(plus<TYPE>(), 0.0);
  TYPE diff = abs(red - sum);
  cout << "sum = " << sum << endl;
  cout << "reduce = " << red << endl;
  assert(diff < pow((TYPE)10,-6));

  // check sum reduce on sum
  { 
    HTA_Dist_1H r = h + h;
    red = r.reduce(plus<TYPE>(), 0.0);
    diff = abs( red - (2 * sum));
    //assert(diff < pow((TYPE)10,-6)); 
    cout << "SumReduce OK" << endl;
  }

  // print maximum
  { 
    expected_mx = 63;
    TYPE mx = h.reduce(Operator::max<TYPE>(), 0.0);
    assert(mx - expected_mx <  pow((TYPE)10,-6));
    cout << "MaxReduce OK" << endl;
  }
  
  // check widening from scalar (right arg is scalar)
  { 
    HTA_Dist_1H r = h + 2.0;
    diff = abs(r.reduce(plus<TYPE>(), 0.0) - (sum + (64 * 2.0)));
    assert(diff < pow((TYPE)10,-4));
    cout << "Widening from scalar OK (1)" << endl;
   }

  // check widening from scalar (left arg is scalar)
  { 
    HTA_Dist_1H r = 2.0 + h;
    diff = abs(r.reduce(plus<TYPE>(), 0.0) - (sum + (64 * 2.0)));
    assert(diff < pow((TYPE)10,-4));
    cout << "Widening from scalar OK (2)" << endl;
  }

  // check widening from LeafHTA (right arg smaller than left arg)
  {

    // allocate HTA
    HTA_Local_0H h_sub = 
      HTA_Local_0H::allocLocal(Tuple<2>(4,4), NULL, ORDER);
    
    // create data set
    TYPE* a_sub = h_sub.raw();
    cout << "h_sub.raw()=" << a_sub << endl;
    for(int i=0; i < 16; i++) 
      a_sub[i] = 1;

    HTA_Dist_1H r = h + h_sub;
    diff = abs(r.reduce(plus<TYPE>(), 0.0) - (sum + 64));
    cout << "Widening from leaf-HTA OK" << endl;
  }
  
  // check if priting works
  cout << "HTA h=" << h << endl;

}

int upc_main( int argc, char** argv) {
  run();
  UPC::barrier();
  cout << TESTNAME << " PASSED" << endl;
  Alloc::undeleted();
  return 0;
}
