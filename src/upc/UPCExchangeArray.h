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
 * Version: $Id: UPCExchangeArray.h,v 1.1 2006/02/15 20:14:25 vonpraun Exp $
 * Authors: Ganesh Bikshandi, Christoph von Praun
 */

#ifndef __UPC_EXCHANGE_ARRAY_H__ 
#define __UPC_EXCHANGE_ARRAY_H__ 

#include <cassert>
#include "upc/UPC.h"

using namespace std;

/**
 * All threads participate in this reduction
 */
template<typename T>
class UPCExchangeArray {
  
public:
  
  UPCExchangeArray() :
    valid_(false)
  {
    int nprocs = UPC::nThreads();
    data_ = upc_all_alloc(nprocs, nprocs * sizeof(T));
  }
  
  ~UPCExchangeArray() 
  {
    // TODO __xlc_upc_all_free(&data_);
  }
  
  void set(const T& t) 
  {
    int myproc = UPC::myThread();
    set_(t, myproc, myproc); 
    UPC::barrier();
    valid_ = false;
  }
  
  T operator[](int i) const 
  {
    assert (valid_);
    return get_(UPC::myThread(), i);
  }

  void exchange()
  {
    assert (!valid_);
    UPC::barrier(); 
    int nprocs = UPC::nThreads();
    int myproc = UPC::myThread();

    for (int i = 0; i < nprocs ; ++ i) {
      if (i != myproc) {
	T tmp = get_(i, i);
	set_(tmp, myproc, i);
      }
    }
    UPC::barrier();
    valid_ = true;
  }
  
private:

  T get_ (int proc, int idx = 0) const
  {
    // TODO - try to make this method return a T& - for that, we have to 
    // determine the local address at the index ...
    assert (proc >= 0 && proc < UPC::nThreads());
    assert (idx >= 0 && idx < UPC::nThreads());
    T ret;
    __xlc_upc_deref_array_elt_with_size (data_._svd_handle, 
					 (__xlc_upc_local_address_t) &ret,
					 (proc * UPC::nThreads() + idx) * sizeof(T), 
					 sizeof(T));
    HTA_DEBUG(2, "UPCExchangeArray::get - thread=" << MYTHREAD << " proc=" << proc << " idx =" << idx);
    return ret;
  }
  
  void set_ (T val, int proc, int idx = 0) 
  {
    assert (proc >= 0 && proc < UPC::nThreads());
    assert (idx >= 0 && idx < UPC::nThreads());
    // assign
    __xlc_upc_assign_array_elt_with_size(data_._svd_handle, 
					 (__xlc_upc_local_address_t) &val, 
					 (proc * UPC::nThreads() + idx) * sizeof(T), 
					 sizeof(T));
    HTA_DEBUG(2, "UPCExchangeArray::set - thread=" << MYTHREAD << " proc=" << proc << " idx=" << idx);
  }
    
  __xlc_upc_shared_addr_t data_;

  /** flag that checks proper usage of this data structure */
  bool valid_;
};

#endif  /* __UPC_EXCHANGE_ARRAY_H__ */
