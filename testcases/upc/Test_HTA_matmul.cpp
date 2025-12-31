/*********************************************************************/
/*                     I.B.M. CONFIDENTIAL                           */
/*      (c) COPYRIGHT IBM CORP. 2005 ALL RIGHTS RESERVED.            */
/*                                                                   */
/*                LICENSED MATERIALS-PROPERTY OF IBM.                */
/*                                                                   */
/*********************************************************************/

/*
 * Version: $Id: Test_HTA_matmul.cpp,v 1.1 2006/02/12 18:41:50 vonpraun Exp $
 * Authors: Ganesh Bikshandi
 */

/* Description:
 *   This file serves to test HTA::flatten(Shape&);
 */

#include <iostream>
#include <cmath>

#include "htalib_upc.h"

#define TESTNAME "HTA_matmul"
#ifdef NDEBUG
#warning Testing without assertions!
#endif

typedef HTA<double, 2, 0> HTA_0H;
typedef HTA<double, 2, 1> HTA_1H;
using namespace std;

void init(int elems_per_tile, HTA_1H h) { 
  int i = 0;
  for (Shape<2>::iterator it = h.shape().begin(); it != h.shape().end(); ++it, ++i) {
    Tuple<2> t = *it;
    HTA_0H tile = h[t];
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

  HTA_1H a =  HTA_1H::alloc ( (Tuple<2>(2,2), Tuple<2>(2,2)), TILE); 
  HTA_1H b =  HTA_1H::alloc ( (Tuple<2>(2,2), Tuple<2>(2,2)), TILE); 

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

  HTA_1H a =  HTA_1H::alloc ( (Tuple<2>(3,2), Tuple<2>(1,2)), TILE); 
  HTA_1H b =  HTA_1H::alloc ( (Tuple<2>(2,3), Tuple<2>(2,1)), TILE); 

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

int upc_main( int argc, char** argv) {
  level_1();
  level_1b();
  UPC::barrier();
  cout << TESTNAME << " PASSED" << endl;
  Alloc::undeleted();
  return 0;
}
