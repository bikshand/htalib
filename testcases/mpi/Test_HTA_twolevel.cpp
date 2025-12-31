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
 * Version: $Id: Test_HTA_twolevel.cpp,v 1.6 2006/06/08 17:24:57 vonpraun Exp $
 * Authors: Ganesh Bikshandi
 */

/**
 * Description:
 * Solve a PDE using 3D FFT
 */

#include "htalib_mpi.h"
#include <complex>
#include <iostream>
#include <unistd.h>

typedef Tuple<3> T;
typedef HTA<complex<double>, 3> HTA_2H;
typedef HTA<complex<double>, 3> HTA_1H;
typedef HTA<complex<double>, 3> LEAF;

typedef HTA<double, 3> HTA_2H_DOUBLE;
typedef HTA<double, 3> HTA_1H_DOUBLE;
typedef HTA<double, 3> LEAF_DOUBLE;

void flatten_test(HTA_1H u0) ;
#define TESTNAME "TEST_HTA_TWOLEVEL"
int run (int argc, char** argv) {
  int NX = 64;
  int NY = 64;
  int NZ = 64;
  int np1 = 1;
  int np2 = 4;
 
  cout << "point 1 " << endl; 
  Tuple<3>::Seq tiling = (T(NX/np2, NY/np2, NZ/np2), T(np2, np2, 1), T(1, 1, np2));

  cout << "point 2 " << endl; 
  HTA_2H xnt = HTA_2H::alloc(2,tiling, NULL, ROW);   
  cout << "point 2.5 " << endl;
  HTA_2H y = HTA_2H::alloc(2,tiling, NULL, ROW);  /* a temporary */  

  cout << "point 3 " << endl; 
  HTA_2H_DOUBLE twiddle = HTA_2H_DOUBLE::alloc(2,tiling, NULL, ROW); 

  cout << "point 4 " << endl; 
  Sequence<Tuple<3> >tiling2 (Tuple<3> (1, 1, 1), Tuple<3> (1, 1, np2));  
  HTA_1H sum = HTA_1H::alloc(1,tiling2, NULL, ROW);

  Shape<3>::iterator i = xnt.shape().begin();
  Shape<3>::iterator end = xnt.shape().end();
  for (; i != end; ++i) 
    if(xnt(*i).isLocal())
       flatten_test (xnt(*i));

  cout <<  TESTNAME << " PASSED" << endl;
}  

void flatten_test(HTA_1H u0) {
  int s1 = u0.memMap().leafSize()[0];
  int s2 = u0.memMap().leafSize()[1];
  int s3 = u0.memMap().leafSize()[2];

  for (int k = 0; k < s3; k++) {
    for (int j = 0; j < s2; j++) {
      for (int i = 0; i < s1; i++) {
        u0 [T(i, j, k)] = complex<double>(1.2, 2.4);
      }
    }
  }
}

int main(int argc, char** argv) {
  Traits::Default::init(argc, argv);
  int ret = run(argc, argv);
  Traits::Default::finalize();
  return ret;
}
