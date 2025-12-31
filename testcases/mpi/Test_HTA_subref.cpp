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
 * Version: $Id: Test_HTA_subref.cpp,v 1.2 2006/04/26 18:53:01 vonpraun Exp $
 * Authors: Ganesh Bikshandi, Christoph von Praun
 */

#include <iostream>

#include "htalib_mpi.h"

#define TESTNAME "HTA_subref_multi"
#ifdef NDEBUG
#warning Testing without assertions!
#endif

#define ORDER ROW
#define TYPE double
typedef HTA<TYPE, 2, 1> HTA_1;
typedef HTA<TYPE, 2, 0> HTA_0;

using namespace std;

void Test_HTA_subref0()
{
  Tuple<2> tiling [] = { Tuple<2>(2,2), Tuple<2>(2,2) };
  HTA_1 h = HTA_1::alloc (tiling, TILE);
  
  // initialize 
  int k = 100;
  for (int i = 0; i < 4; ++ i) {
    for (int j = 0; j < 4; ++ j) {
      h (Tuple<2>(i,j)) = k++;
    }
  }
  
  IO::cout << "h.0=" << endl << h << endl;
  Triplet args [] = { Triplet(0,1), Triplet(1,1) };
  Shape<2> s = Shape<2>(args);
  IO::cout << "h[s]=" << endl << h[s] << endl;
}


void Test_HTA_subref1()
{
  TYPE sum = 0.0;
  TYPE* a = new TYPE[16];
  for(int i=0; i<16; i++) {
    a[i] = i; 
    sum += a[i]; 
  }
  
  Tuple<2> tiling [] = { Tuple<2>(2,2), Tuple<2>(2,2) };
  HTA_1 h = HTA_1::allocLocal (tiling, a, ORDER); 
  cout << "h.1=" << endl << h << endl;
  Triplet args [] = { Triplet(0,1), Triplet(0,0) };
  Shape<2> s = Shape<2>(args);
  cout << "h[s] =" << endl << h[s] << endl;
  delete[] a;
}

void Test_HTA_subref2()
{
  TYPE sum = 0.0;
  TYPE* a = new TYPE[16];
  for(int i=0; i<16; i++) {
    a[i] = i; 
    sum += a[i]; 
  }
  
  Tuple<2> tiling [] = { Tuple<2>(2,2), Tuple<2>(2,2) };
  HTA_1 h = HTA_1::allocLocal (tiling, a, ORDER); 
  
  cout << "h.2=" << endl << h << endl;

  Triplet args_1 [] = { Triplet(0,1), Triplet(0,0) };
  Shape<2> s = Shape<2>(args_1);
  HTA_1 tmp = h[s];
  TYPE b = tmp(Tuple<2>(2,0)); 

  cout << "b=" << b << endl;

  delete[] a;
};


int main( int argc, char** argv) {
   MPI::init(&argc, &argv);

   Test_HTA_subref0();
   Test_HTA_subref1();
   Test_HTA_subref2();

   Alloc::undeleted();
   MPI::finalize();
   cout << TESTNAME << " PASSED" << endl;
   return 0;
}

