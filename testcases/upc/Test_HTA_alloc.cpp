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
 * Version: $Id: Test_HTA_alloc.cpp,v 1.2 2006/02/24 14:10:12 vonpraun Exp $
 * Authors: Ganesh Bikshandi
 */

#include <iostream>
#include <cmath>

#include "htalib_upc.h"

#define TESTNAME "HTA_alloc"
#ifdef NDEBUG
#warning Testing without assertions!
#endif

#define TYPE double
#define ORDER TILE

typedef HTA<TYPE, 2, 1> HTA_Dist_1H;
typedef HTA<TYPE, 2, 0> HTA_Local_0H;

using namespace std;

typedef HTA<double, 2, 1> Matrix;
typedef HTA<double, 2, 0> Leaf;


// do not allocate these data structures here - they will be shared among the pthreads!
// Matrix p;
// Matrix q;

void run() {
  
  cout << "Starting thread-" << UPC::myThread() << " of total " << UPC::nThreads() << " threads." << endl;

  int NA = 2;
  int NPROWS = 1;
  int NPCOLS = 2;
  
  Matrix p;
  Matrix q;

  // allocate and initialize row vectors
  Tuple<2> tiling_x [] = {Tuple<2>(1, NA / NPCOLS), Tuple<2>(NPROWS, NPCOLS)}; 
  p = Matrix::alloc(tiling_x, TILE);  
  
  if (UPC::myThread() == 0)
    cout << "p - allocated" << endl;
  
  q = Matrix::alloc(tiling_x, TILE);   
  
  if (UPC::myThread() == 0)
    cout << "q - allocated" << endl;
  
  p = 0.0;
  if (UPC::myThread() == 0)
    cout << "p - initialized" << endl;
}

int upc_main( int argc, char** argv) {
  run();
  UPC::barrier();
  if (UPC::myThread() == 0)
    cout << TESTNAME << " PASSED" << endl;
  Alloc::undeleted();
  return 0;
}
