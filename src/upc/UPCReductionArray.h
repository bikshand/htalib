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
 * Version: $Id: UPCReductionArray.h,v 1.3 2006/03/13 17:31:18 vonpraun Exp $
 * Authors: Ganesh Bikshandi, Christoph von Praun
 */

#ifndef __UPC_REDUCTION_ARRAY_H__ 
#define __UPC_REDUCTION_ARRAY_H__ 

#include <cassert>
#include "upc/UPC.h"

using namespace std;

/**
 * All threads participate in this reduction
 */
template<typename T, typename OP>
class UPCReductionArray {
  
public:
  
  UPCReductionArray(T bottom, int sz = 1) : 
    bottom_(bottom), 
    sz_(sz)
  {
    assert (bottom == 0); // current limitation
    int nprocs = UPC::nThreads();
    data_ = upc_all_alloc(nprocs, sz * sizeof(T));
    
    // initialize 
    __xlc_upc_memset(data_._svd_handle, 0, sz * nprocs * sizeof(T));
    UPC::barrier();
  }
  
  ~UPCReductionArray() 
  {
    // TODO __xlc_upc_all_free(&data_);
  }
  
  T reduce()
  {
    T ret = bottom_;
    UPC::barrier();
    for (int j = 0; j < sz_; ++j) {
      for (int i = 0; i < UPC::nThreads() ; ++ i) {
	ret = OP()(ret, get_(i, j));
	HTA_DEBUG(2, "UPCReductionArray::reduce - proc=" << UPC::myThread() << " i=" << i << " ret=" << ret);
      }
    }
    return ret;
  }
  
  // local access
  void sample (T val, int idx = 0) 
  {
    int proc = UPC::myThread();
    T tmp = get_(proc, idx);

    HTA_DEBUG(2, "UPCReductionArray::sample - proc=" << proc << " idx =" << idx << " old=" << tmp);
    tmp = OP()(tmp, val);
    
    set_(tmp, proc, idx);
    HTA_DEBUG(2, "UPCReductionArray::sample - proc=" << proc << " idx =" << idx << " new=" << get_(proc));
  }

  // local access
  void reset () 
  {
    int proc = UPC::myThread();
    set_(bottom_, proc);
  }
  
private:

  T get_ (int proc, int idx = 0) const
  {
    assert (proc >= 0 && proc < UPC::nThreads());
    assert (idx >= 0 && idx < sz_);
    T ret;
    __xlc_upc_deref_array_elt_with_size (data_._svd_handle, 
					 (__xlc_upc_local_address_t) &ret,
					 (proc * sz_ + idx) * sizeof(T), 
					 sizeof(T));
    HTA_DEBUG(2, "UPCReductionArray::get - thread=" << UPC::myThread() << " proc=" << proc << " idx =" << idx << " ret=" << ret);
    return ret;
  }
  
  void set_ (T val, int proc, int idx = 0) 
  {
    assert (proc >= 0 && proc < UPC::nThreads());
    assert (idx >= 0 && idx < sz_);
    // assign
    __xlc_upc_assign_array_elt_with_size(data_._svd_handle, 
					 (__xlc_upc_local_address_t) &val, 
					 (proc * sz_ + idx) * sizeof(T), 
					 sizeof(T));
    HTA_DEBUG(2, "UPCReductionArray::set - thread=" << UPC::myThread() << " proc=" << proc << " idx=" << idx << " val=" << val);
  }
    
  __xlc_upc_shared_addr_t data_;
  const T bottom_;
  const int sz_;
};

#endif  /* __UPC_REDUCTION_ARRAY_H__ */
