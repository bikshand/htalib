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
 * wlloc
 arranties of merchantability, fitness for a particular purpose and
 * non-infringement.  IBM shall not be liable for any direct,
 * indirect, special or consequential damages resulting from the loss
 * of use, data or projects, whether in an action of contract or tort,
 * arising out of or in connection with the use or performance of this
 * software.  
 */

/*
 * Version: $Id: Test_HTA_matmul.cpp,v 1.6 2006/06/07 21:29:01 gabrielt Exp $
 * Authors: Ganesh Bikshandi
 */


#include <iostream>
#include <cmath>

#include "htalib_mpi.h"

#define TESTNAME "HTA_matmul"
#ifdef NDEBUG
#warning Testing without assertions!
#endif

typedef HTA<double, 2> HTA_0H;
typedef HTA<double, 2> HTA_1H;
using namespace std;

void init(int elems_per_tile, HTA_1H h) { 
  int i = 0;
  for (Shape<2>::iterator it = h.shape().begin(); it != h.shape().end(); ++it, ++i) {
    Tuple<2> t = *it;
    HTA_0H tile = h(t);
    if (tile.isLocal()) {
      double* tmp = tile.raw();
      assert (tmp != NULL);
      for(int j=0; j < elems_per_tile; j++) 
	tmp[j] = i * elems_per_tile + j;
    }
  }
}

void level_1() 
{
  cout << "level 1 start -----------------------------------" << endl;
  // allocate HTA

  HTA_1H a =  HTA_1H::alloc (1, (Tuple<2>(2,2), Tuple<2>(2,2)), NULL, TILE); 
  HTA_1H b =  HTA_1H::alloc (1, (Tuple<2>(2,2), Tuple<2>(2,2)), NULL, TILE); 

  init (4, a);
  init (4, b);

  // c is initiaized with 0
  
  cout << "a=" << endl << a << endl;
  cout << "b=" << endl << b << endl;

  cout << "-----------------------------------" << endl;

  /* test of library version ... */
  HTA_1H c = HTA_1H::matmul (a, b, NULL);

  cout << "c (library matmul) =" << endl << c << endl;
  
  cout << "level 1 end -----------------------------------" << endl;
}

void level_1b() 
{
  cout << "level 1b start -----------------------------------" << endl;
  // allocate HTA

  HTA_1H a =  HTA_1H::alloc (1, (Tuple<2>(3,2), Tuple<2>(1,2)), NULL, TILE); 
  HTA_1H b =  HTA_1H::alloc (1, (Tuple<2>(2,3), Tuple<2>(2,1)), NULL, TILE); 

  init (6, a);
  init (6, b);

  // c is initialized with 0
  
  cout << "a=" << endl << a << endl;
  cout << "b=" << endl << b << endl;

  cout << "-----------------------------------" << endl;

  /* test of library version ... */
  HTA_1H c = HTA_1H::matmul (a, b, NULL);

  cout << "c (library matmul) =" << endl << c << endl;
  
  cout << "level 1b end -----------------------------------" << endl;
}

int main( int argc, char** argv) {
   MPI::init(&argc, &argv);

   level_1();
   level_1b();

   MPI::barrier();
   Alloc::undeleted();
   MPI::finalize();
   cout << TESTNAME << " PASSED" << endl;
   return 0;
}


