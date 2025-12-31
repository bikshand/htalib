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
 * Version: $Id: Test_HTA_cg_bug_small.cpp,v 1.1 2006/06/13 18:19:01 gabrielt Exp $
 * Authors: Ganesh Bikshandi
 */

#include <iostream>


#include "htalib_mpi.h"

#define TESTNAME "HTA_reduce"
#ifdef NDEBUG
#warning Testing without assertions!
#endif

typedef HTA<double, 2> HTA_1H;
typedef HTA<double, 2> HTA_0H;

using namespace std;

typedef Tuple<2> T;

void reduce_1 ()
{
  
  int nx   = 4;
  int np1  = 2;
  int np2  = 3;

  HTA_1H h = HTA_1H::alloc(1,(Tuple<2>(nx/np1, 1), Tuple<2>(np1, np2)), NULL, TILE);
  HTA_1H s = HTA_1H::alloc(1,(Tuple<2>(nx/np1, 1), Tuple<2>(np1, np2)));
  HTA_1H r = HTA_1H::alloc(1,(Tuple<2>(1, nx/np1), Tuple<2>(np2, np1)));

  for (int i = 0; i < np1; i++)
    for (int j = 0; j < np2; j++)
      h(T(i, j)) = i*np2 + j;

     
  cout << h << endl;
  //HTA_1H t = h.transpose();
  r = h.transpose();
  cout << r << endl;

  //HTA_1H k = t.transpose();
  s = r.transpose();
  cout << s << endl;

  //check a random value
  double a = h[T(1,1)];
  double b = r[T(1,1)];

  

  if (a != -1) 
    cout << a << endl;
  if (b != -1)
    cout << b << endl;
}



int main( int argc, char** argv) {
   MPI::init(&argc, &argv);
   reduce_1();
   MPI::barrier();
   Alloc::undeleted();
   MPI::finalize();
   cout << TESTNAME << " PASSED" << endl;
   return 0;
}

