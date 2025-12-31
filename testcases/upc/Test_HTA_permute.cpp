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
 * Version: $Id: Test_HTA_permute.cpp,v 1.4 2006/02/12 18:41:50 vonpraun Exp $
 * Authors: Ganesh Bikshandi
 */

#include <iostream>
#include <cmath>

#include "htalib_upc.h"

#define TESTNAME "HTA_permute"
#ifdef NDEBUG
#warning Testing without assertions!
#endif


typedef HTA<double, 2, 1> HTA_1H;
typedef HTA<double, 2, 0> HTA_0H;

using namespace std;

void run() {

  HTA_1H h = 
    HTA_1H::alloc((Tuple<2>(3,5), Tuple<2>(2,1)), TILE);

  // create data set
  int elems_per_tile = 15;
  int i = 0;
  for (Shape<2>::iterator it = h.shape().begin(); it != h.shape().end(); ++it, ++i) {
    Tuple<2> t = *it;
    HTA_0H tile = h[t];
    if (tile.isLocal()) {
      double* a = tile.raw();
      assert (a != NULL);
      for(int j=0; j < elems_per_tile; j++) 
	a[j] = i * elems_per_tile + j; //sin((TYPE)i * theta);
    }
  }
 
  cout << "h=" << h << endl;
  
  // check generic sum-reduce
  Tuple<2> perm(1, 0);
  HTA_1H h_perm = h.permute(perm);
  
  cout << "h_perm=" << h_perm << endl;
  
  // check if this is really a permutation
  

  cout << TESTNAME << " PASSED" << endl;

}

int upc_main( int argc, char** argv) {
  run();
  UPC::barrier();
  Alloc::undeleted();
  return 0;
}


/* For a tiled array, the outoput should be 
h=
        0       1       2
        3       4       5
        6       7       8
        9       10      11
        12      13      14
        
        15      16      17
        18      19      20
        21      22      23
        24      25      26
        27      28      29

h_perm=
        0       3       6       9       12
        1       4       7       10      13
        2       5       8       11      14
        
        15      18      21      24      27
        16      19      22      25      28
        17      20      23      26      29


for row-major arrays, the output should be

h=
        0       1       2
        6       7       8
        12      13      14
        18      19      20
        24      25      26
        
        3       4       5
        9       10      11
        15      16      17
        21      22      23
        27      28      29
        

h_perm=
        0       6       12      18      24
        1       7       13      19      25
        2       8       14      20      26
        
        3       9       15      21      27
        4       10      16      22      28
        5       11      17      23      29
*/
