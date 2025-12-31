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
 * Version: $Id: Test_HTA_subref_multi.cpp,v 1.5 2007/02/14 16:09:58 bikshand Exp $
 * Authors: Ganesh Bikshandi, Christoph von Praun
 */

#include <iostream>
#include <math.h>
#include "htalib_mpi.h"

typedef Tuple<2> T;
typedef Triplet R;
#define TESTNAME "HTA_subref_multi"
#ifdef NDEBUG
#warning Testing without assertions!
#endif

#define ORDER ROW
#define TYPE double
typedef HTA<TYPE, 2> HTA_1;
typedef HTA<TYPE, 2> HTA_0;

using namespace std;

void Test_HTA_subref_multi()
{
  Tuple<2> tiling [] = { Tuple<2>(2,2), Tuple<2>(2,2) };
  HTA_1 h = HTA_1::alloc (1, (T(2,2), T(2,2)), NULL, TILE); 

  cout << "After " << endl;
  h((R(0,1), R(0,0)))((R(0,1), R(0,1))) = h((R(0,1), R(1,1)))((R(0,1), R(0,1)));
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
