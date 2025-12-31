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
 * Version: $Id: Test_HTA_subref_multi2.cpp,v 1.3 2006/05/15 14:02:12 vonpraun Exp $
 * Authors: Ganesh Bikshandi, Christoph von Praun
 */

#include <iostream>
#include <math.h>
#include "htalib_mpi.h"

#define TESTNAME "HTA_subref_multi2"
#ifdef NDEBUG
#warning Testing without assertions!
#endif

#define ORDER ROW
#define TYPE double
typedef HTA<TYPE, 2, 1> HTA_1;
typedef HTA<TYPE, 2, 0> HTA_0;

using namespace std;

void Test_HTA_subref_multi()
{

  TYPE epsilon = pow((double)10, -6);
  TYPE diff, sum = 0.0;

  typedef Triplet R; // range

  Tuple<2> tiling [] = { Tuple<2>(2,2), Tuple<2>(2,2) };
  HTA_1 h = HTA_1::alloc (tiling, ORDER); 

  // initialize 
  int k = 100;
  for (int i = 0; i < 4; ++ i) {
    for (int j = 0; j < 4; ++ j) {
      sum += k;
      h (Tuple<2>(i,j)) = k++;
    }
  }

  // these flatten operations would result in non-local accesses - that is not allowed ...
  //assert (h[Tuple<2>(0,0)](Tuple<2>(0,0)) == 100);
  //assert (h[Tuple<2>(0,1)](Tuple<2>(0,0)) == 102);
  //assert (h[Tuple<2>(1,0)](Tuple<2>(0,0)) == 108);
  //assert (h[Tuple<2>(1,1)](Tuple<2>(0,0)) == 110);
  
  diff = abs(h.reduce(plus<TYPE>()) - sum) ;
  assert (diff < epsilon);

  cout << "h=" << h << endl;

  cout << "h.subref (2,  ({ Triplet(0,1), Triplet(1,1) }, { Triplet(0,1), Triplet(0,0) }))=" << h [R(0,1), R(1,1)] [R(0,1), R(0,0)] << endl;


  
  h [R(0,1), R(0,0)] [R(0,1), R(0,1)] = h [R(0,1), R(1,1)] [R(0,1), R(0,1)];
  
  HTA_1 h_tmp = h [R(0,1), R(1,1)] [R(0,1), R(0,1)];

  diff = abs (h.reduce(plus<TYPE>()) - 2 * h_tmp.reduce(plus<TYPE>())) ;
  assert(diff < epsilon);
}


int main (int argc, char** argv)
{  
  MPI::init(&argc, &argv);

#ifdef HTA_DEBUG_MEM
  cout << Alloc::memcount << endl;
  assert (Alloc::memcount == 0);
#endif  

  Test_HTA_subref_multi ();

#ifdef HTA_DEBUG_MEM
  cout << Alloc::memcount << endl;
  Alloc::undeleted ();
  assert (Alloc::memcount == 0);
#endif
  
  MPI::finalize();
  cout << TESTNAME << " PASSED" << endl;
  return 0;
}

