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
 * Version: $Id: Test_HTA_reduce.cpp,v 1.3 2006/02/12 18:41:50 vonpraun Exp $
 * Authors: Ganesh Bikshandi
 */

#include <iostream>

#include "htalib_upc.h"

#define TESTNAME "HTA_reduce"
#ifdef NDEBUG
#warning Testing without assertions!
#endif

typedef HTA<double, 2, 1> HTA_1H;
typedef HTA<double, 2, 0> HTA_0H;

using namespace std;

void reduce_1() {

  HTA_1H h = 
    HTA_1H::alloc((Tuple<2>(3,5), Tuple<2>(2,1)), TILE);

  int elems_per_tile = 15;
  int i = 0;
  for (Shape<2>::iterator it = h.shape().begin(); it != h.shape().end(); ++it, ++i) {
    Tuple<2> t = *it;
    HTA_0H tile = h[t];
    if (tile.isLocal()) {
      double* a = tile.raw();
      assert (a != NULL);
      for(int j=0; j < elems_per_tile; j++) 
	a[j] = i * elems_per_tile + j; // sin((TYPE)i * theta);
    }
  }

  cout << "h (initialized) =" << endl << h << endl;
  
  // check generic sum-reduce
  HTA_1H h_red_col = h.reduce(plus<double>(), 0, 1, false);
  cout << "h_red_col=" << endl << h_red_col << endl;
  
  HTA_1H h_red_row = h.reduce(plus<double>(), 0, 0, false);
  cout << "h_red_row=" << endl << h_red_row << endl;
  
  // check generic sum-reduce
  HTA_1H h_red_col_all = h.reduce(plus<double>(), 0, 1, true);
  cout << "h_red_col_all=" << endl << h_red_col_all << endl;
  
  HTA_1H h_red_row_all = h.reduce(plus<double>(), 0, 0, true);
  cout << "h_red_row_all=" << endl << h_red_row_all << endl;

  cout << TESTNAME << " PASSED" << endl;
}


int upc_main( int argc, char** argv) {
  reduce_1();
  UPC::barrier();
  Alloc::undeleted();
  return 0;
}


