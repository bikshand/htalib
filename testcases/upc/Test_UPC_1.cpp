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
 * Version: $Id: Test_UPC_1.cpp,v 1.3 2006/02/13 19:26:28 vonpraun Exp $
 * Authors: Ganesh Bikshandi
 */

#include <iostream>

#include "htalib_upc.h"

#define TESTNAME "UPC_1"
#ifdef NDEBUG
#warning Testing without assertions!
#endif

using namespace std;


int upc_main( int argc, char** argv) {
  const int nblocks = 4;
  const int nelems = 700; // elements per block
  const int elem_size = 8;
  __xlc_upc_shared_addr_t data;
  
  cout << "thread-" << MYTHREAD << " start" << endl;
  // ------------------------------------------------------------------

  data = upc_all_alloc(nblocks, nelems * elem_size);
  __xlc_upc_shared_var_handle_t handle = data._svd_handle;
  int offset;
  
  if (MYTHREAD == 0) {
    // print home locations of different offsets
    for (int i = 0; i < 4; ++ i) {
      offset = i * nelems;
      int home_location = __xlc_upc_threadof_array(handle, (offset * elem_size));
      cout << "home of offset=" << offset << " is thread=" << home_location << endl;
    }
  }
  
  // extract local pointer in each thread!
  for (int i = 0; i < nblocks; ++ i) {
    offset = i *  nelems;
    int home_location = __xlc_upc_threadof_array(handle, (offset * elem_size));
    if (home_location == MYTHREAD) {
      __xlc_upc_local_address_t addr = __xlc_upc_deref_array_elt_with_size (handle, 
									    NULL,
									    offset * elem_size, 
									    1);
      // initialize the data
      double* dptr = (double*) addr;
      for (int j = 0; j < nelems; ++j) {
	dptr[j] = (i * nelems) + j;
	cout << "thread-" << MYTHREAD << ": write base + " << (nelems * i) << " + buf[" << j << "]=" << dptr[j] << endl;
      }
      
      cout << "thread-" << MYTHREAD << " offset=" << offset << " local addr=" << (void*) addr << endl;
    }
  }
  
  __xlc_upc_barrier();
  
  // then read data remotely doing ptr arithmethic
  // extract local pointer in each thread!
  for (int i = 0; i < nblocks; ++ i) {
    offset = i *  nelems;
    int home_location = __xlc_upc_threadof_array(handle, (offset * elem_size));
    if (home_location != MYTHREAD) {
       __xlc_upc_shared_addr_t addr_clone = data;
       int rc = __xlc_upc_incr_shared_addr(&addr_clone,
					   nelems * i * sizeof(double));
       assert (rc == UPCRTS_OK);

       // fetch remote data into local buffer 
       double buf[16];
       memset(buf, 0, 16 * sizeof(double));

       upc_memget(&buf, 
		  addr_clone, //._svd_handle,
		  16 * sizeof(double)); 
       
       // then print ...
       for (int j = 0; j < 16; ++ j) 
	 cout << "thread-" << MYTHREAD << ": read base + " << (nelems * i) << " + buf[" << j << "]=" << buf[j] << endl;
    
    }
  }
    
  
  // -------------------------------------------------------------------
  cout << "thread-" << MYTHREAD << " done" << endl; 
  cout << TESTNAME << " PASSED" << endl;
  return 0;
}
  
