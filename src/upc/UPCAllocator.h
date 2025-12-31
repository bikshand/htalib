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
 * Version: $Id: UPCAllocator.h,v 1.19 2006/02/24 14:10:10 vonpraun Exp $
 * Authors: Christoph von Praun
 */

#ifndef  __UPC_ALLOCATOR_H__
#define  __UPC_ALLOCATOR_H__

#include <cassert>
#include <iostream>

#include "debug/Tracing.h"
#include "upc/UPC.h"
#include "util/AbstractAllocator.h"


using namespace std;

enum UPCAllocType { 
  ALL,  // global allocation
  LOCAL // local allocation
}; 

template <typename T>
class UPCAllocator : public AbstractAllocator<T> 
{
  
private:

  // kernel to manage result of a a local allocation
  class LocalKernel : public AbstractAllocator<T>::Kernel {
  public:
    LocalKernel (T* data, int nblocks, int nelems, bool managed) : 
      AbstractAllocator<T>::Kernel(nblocks, nelems, managed),
      data_(data) 
    {
      assert (data);
      assert (nblocks > 0);
      assert (nelems > 0);
    }
    
    virtual ~LocalKernel() {
      if (this->managed_) 
	delete[] data_;
    }

    /** pointer to the raw array valid pointer, never NULL or equivalent */
    T* const data_;
  };

  // kernel to manage result of a upc_all_alloc
  class AllKernel : public AbstractAllocator<T>::Kernel {
  public:
    AllKernel(__xlc_upc_shared_addr_t data, int nblocks, int nelems, bool managed) : 
      AbstractAllocator<T>::Kernel(nblocks, nelems, managed),
      data_(data)
    {}

    virtual ~AllKernel() {
      if (this->managed_) {
	; // __xlc_upc_all_free(&data_); --> does not work yet
      }
    }
      
    /** pointer to the raw array -s a valid pointer, never NULL or equivalent */
    __xlc_upc_shared_addr_t data_; 
  };

  LocalKernel* getLocalKernel_() const 
  {
    assert (this->kernel_ != NULL);
    return dynamic_cast<LocalKernel*>(this->kernel_);
  }

  AllKernel* getAllKernel_() const 
  {
    assert (this->kernel_ != NULL);
    return dynamic_cast<AllKernel*>(this->kernel_);
  }

public:

  /** 
   * Default constructor
   * (this is only necessary because in some contexts, Allocators may not be 
   *  intialized immediately and initialization may happen later through assignment 
   */
  UPCAllocator () {  }

  UPCAllocator (UPCAllocType t, int nblocks, int nelems, T* local_init = NULL)
  {
    assert (nblocks > 0 && nelems > 0);

    switch (t) {
    case LOCAL: 
      {
	T* data;
	int size = nblocks * nelems;

	if (local_init != NULL) 
	  data = local_init;
	else {
	  data = new T[size];
	  memset (data, 0, size * sizeof(T));
	}
	this->kernel_ = new LocalKernel(data, nblocks, nelems, true);
	break;
      }
    case ALL: 
      {
	assert (local_init == NULL);
	__xlc_upc_shared_addr_t data;
	size_t nbytes = nelems * sizeof(T);
	
	data = upc_all_alloc((__xlupc_array_index_t) nblocks, nbytes);

	HTA_DEBUG (1, "UPCAllocator::<init>(nblocks=" << nblocks << 
		   " nelems=" << nelems << " elem_sz=" << data._elt_sz << ")");
	
	// initialize - memset must specify the *whole* size of the array in 
	// bytes, not only the local share! 
	// init with char=42 results in double=1.42603e-105
	__xlc_upc_memset(data._svd_handle, 0, nblocks * nbytes);
	__xlc_upc_barrier();

	this->kernel_ = new AllKernel(data, nblocks, nelems, true);
	break;
      }
    }
  }
  
  /**
   * Copy constructor
   */
  UPCAllocator(const UPCAllocator<T>& o) : 
    AbstractAllocator<T>(o) 
  { }

  /**
   * Destructor
   */
  virtual ~UPCAllocator() 
  {}

  /**
   * Assignment operator. The current kernel (memory block) is dropped and 
   * de-allocated (if necessary). Then, the kernel of the rhs allocator is 
   * assigned to this allocator.
   */
  UPCAllocator<T>& operator=(const UPCAllocator<T>& rhs) 
  {
    this->AbstractAllocator<T>::operator=(rhs);
    return *this;
  }

  /**
   * Creates a copy of the memory block managed by an allocator and returns 
   * a new allocator object that manages this copy.
   *
   * @return  allocator for the copied memory block
   */
  UPCAllocator<T> clone(bool copy_values = false) const
  {
    assert (!copy_values); // limitation of current impl
    UPCAllocator<T> ret;
    
    if (this->kernel_) {
      UPCAllocType t = (getLocalKernel_()) ? LOCAL : ALL;
      ret = UPCAllocator(t, this->kernel_->nblocks_, this->kernel_->nelems_, NULL);
    }
    return ret;
  }
  
  /**
   * Obtain pointer to the memory block managed by the allocator 
   * at a certain offset
   *
   * @param  offset  offset in the allocated block
   * @return         pointer to the memory block if the offset is in the local 
   *                 partition of the array, otherwise NULL.
   */
  virtual T* get(int offset = 0) const 
  { 
    assert (offset >= 0);
    LocalKernel* lk;
    AllKernel* dk;
    T* ret = NULL;

    if (this->kernel_ != NULL) {
      if ((lk = getLocalKernel_())) {
	assert (offset < lk->nelems_);
	lk->refCtr_++;
	ret = lk->data_ + offset;
      } else if ((dk = getAllKernel_())) {
	
	// check if offset is local
	__xlc_upc_shared_var_handle_t handle =  dk->data_._svd_handle;
	int home_location = __xlc_upc_threadof_array(handle, offset * sizeof(T)); // upc kernel is a character array, hence adjust offset
	
	HTA_DEBUG (1, "UPCAllocator::get(" << offset << ") threadof=" << home_location << " dk->data=" << (void*) &dk->data_ << " elem_sz=" << __xlc_upc_elemsizeof(handle));
	
	if (MYTHREAD == home_location) {
	  __xlc_upc_local_address_t addr =  __xlc_upc_deref_array_elt_with_size (handle, 
										 NULL,
										 offset * sizeof(T), // upc kernel is a character array, hence adjust offset
										 1);
	  ret = (T*) addr; 
	  assert (addr != NULL);
	  // we hand out a reference to the data, hence increment ref-ctr
	  dk->refCtr_++;
	} 
      }
    }

    HTA_DEBUG (1, "UPCAllocator::get(" << offset << ") ret=" << ret);
    return ret;
  }

  const __xlc_upc_shared_addr_t* getHandle() const {
    __xlc_upc_shared_addr_t* ret;
    AllKernel* dk = getAllKernel_();

    if (dk != NULL) {
      // we hand out a reference to the data, hence increment ref-ctr
      dk->refCtr_++;
      ret = &dk->data_;
    } else 
      // this is an allocator for local memory
      ret = NULL;
    return ret;
  }

  /** 
   * @return true if addr is a valid address in the buffer managed by this allocation 
   */
  bool checkAddress_(int idx) const
  {
    assert (this->kernel_ != NULL);

    LocalKernel* lk;
    AllKernel* dk;
    bool ret;

    if ((dk = getAllKernel_())) {
      __xlc_upc_shared_var_handle_t handle =  dk->data_._svd_handle;
      // check if offset is local
      // the upc kernel is a character array, hence adjust offset
      int home_location = __xlc_upc_threadof_array(handle, idx * sizeof(T));
      ret = home_location == UPC::myThread();
      HTA_DEBUG (3, "UPCAllocator::checkAddress_ remote idx=" << idx << " home_location=" << home_location << " ret=" << ret);
    } else {
      lk = getLocalKernel_();
      assert (lk != NULL);
      ret = (idx >= 0) && (idx < lk->nelems_);
      HTA_DEBUG (3, "UPCAllocator::checkAddress_ local idx=" << idx << " ret=" << ret);
    }
    return ret;
  }

private:

  /**
   * New operator: forbidden, because allocators are passed by value and allocated inline.
   */
  void* operator new(size_t size) throw()
  {
    assert (false);
    return NULL;
  }

  /**
   * Delete operator: forbidden, because allocators are passed by value and allocated inline.
   */
  void operator delete(void* to_delete) 
  {
    assert (false);
  }

  virtual void print_(ostream& ost) const
  {
    ost << "UPCAllocator()";
  }

};
  
#endif  /* __UPC_ALLOCATOR_H__ */
