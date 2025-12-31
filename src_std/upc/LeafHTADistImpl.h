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
 * Version: $Id: LeafHTADistImpl.h,v 1.31 2006/05/23 21:57:28 vonpraun Exp $
 * Authors: Ganesh Bikshandi, Christoph von Praun
 */

#ifndef __LEAF_HTA_DIST_IMPL_H__
#define __LEAF_HTA_DIST_IMPL_H__

#include <cassert>
#include <functional>
#include <iostream>

#include "MemMapping.h"
#include "Shape.h"
#include "serial/LeafHTAImpl.h"
#include "upc/UPC.h"

/**
 * Leaf class for upc distributed HTAs
 */

template<class T, int DIM, typename TRAIT>
class HTADistImpl<T, DIM, 0, TRAIT> : public HTAImpl<T, DIM, 0, TRAIT> 
{

public:
  
  /** 
   * Constructor - this constructor is only called from HTA::alloc
   * 
   * @param data must be NULL - it is not used and only here to have the 
   *        same signature as the the template for LEVEL > 0
   */
  HTADistImpl (typename TRAIT::TypeTileImpl** data, 
	       const Shape<DIM>& shape, 
	       const typename TRAIT::TypeAllocator& alloc, 
	       const MemMapping<DIM>* dist) :
    HTAImpl<T, DIM, 0, TRAIT> (NULL, shape, alloc, dist), 
    owner_(dist->place())
  { 
    assert (data == NULL); 
    if (this->isLocal()) 
      assert (this->isAvailable_());
  }

  /**
   * free the cache if allocated.
   */  
  virtual ~HTADistImpl () 
  {
    if (this->data_ && !this->isLocal()) {
      delete[] this->data_;
      this->setData_(NULL);
    }
  }
  
  /**
   * return a clone of myself
   */
  typename TRAIT::TypeImpl* clone_(const Tuple<DIM>* perm,
				   const typename TRAIT::TypeAllocator& alloc,
				   const MemMapping<DIM>& dist, 
				   bool copy_values,
				   unsigned permute_mask = 0xFF) const
  {
    assert (permute_mask == 0xFF); // limitation of current implementation

    Shape<DIM> s = (perm == NULL) ? this->shape_ :  Shape<DIM>(this->shape_.size().permute(*perm));
    typename TRAIT::TypeImpl* ret = new typename TRAIT::TypeImpl(NULL, s, alloc, dist);

    if (copy_values && ret->isLocal()) {

      // make sure that the this tile is available...
      bool get = !this->isAvailable_();
      if (get) 
	this->get_();

      if (perm == NULL || Shape<DIM>::conformable(this->shape_, s)) {
	// pointwise copy through assignment
	*ret = this->actual_();
      } else {
	typename Shape<DIM>::iterator it = this->shape_.begin();
	typename Shape<DIM>::iterator end = this->shape_.end();
	for (; it != end; it++) {
	  Tuple<DIM> t = *it;
	  Tuple<DIM> tp =  t.permute(*perm);
	  ret->scalarAt(tp) = scalarAt(t);
	}	
      }
      
      // and invalidate...
      if (get) 
	this->invalidate_();
    }
    return ret;
  }

  /**
   * assignment operator: elementwise assignment 
   * this is a specialization of the default implementation of 
   * this operator in the Array superclass. The comiler asks for it because 
   * this class defines const members, just call implementation in the 
   * superclass.
   */
  typename TRAIT::TypeImpl& operator= (const typename TRAIT::TypeImpl& rhs) 
  {
    if (this->isLocal()) {
      bool get = !rhs.isAvailable_();
      // communicate arg if necessary ...
      if (get) 
	rhs.get_();
      
      HTAImpl<T, DIM, 0, TRAIT>::operator=(rhs);
      
      if (get) 
	rhs.invalidate_();
    }
    return *this;
  }
  
  typename TRAIT::TypeImpl& operator= (const T& rhs) 
  {
    if (this->isLocal()) 
      HTAImpl<T, DIM, 0, TRAIT>::operator=(rhs);
    return *this;
  }

  // leaf-matmul ----------------------------------------------------------------------

  static void lmatmul (const Array<T, DIM, 0, TRAIT>& larg, 
		       const Array<T, DIM, 0, TRAIT>& rarg, 
		       Array<T, DIM, 0, TRAIT>& dst)
  {
    // not yet implemented
    assert (false);
  }

  // matmul ----------------------------------------------------------------------

  static void matmul (const Array<T, DIM, 0, TRAIT>& larg, 
		      const Array<T, DIM, 0, TRAIT>& rarg, 
		      Array<T, DIM, 0, TRAIT>& dst) 
  {
    assert (DIM == 2);
    assert (larg.shape().size()[1] == rarg.shape().size()[0]);
    assert (dst.shape().size()[0] == larg.shape().size()[0]);
    assert (dst.shape().size()[1] == rarg.shape().size()[1]);

    
    if (dst.isLocal()) {
      int M = larg.shape().size()[0];
      int Q = larg.shape().size()[1];
      int N = rarg.shape().size()[1];
      bool get_larg = !larg.isAvailable_();
      bool get_rarg = !rarg.isAvailable_();
      
      if (get_larg)
	larg.actual_().get_();
      if (get_rarg)
	rarg.actual_().get_();

      for (int i = 0; i< M; i++) {
	for (int k = 0; k < Q; k++) {
	  for (int j = 0; j< N; j++) 
	    dst.scalarAt(Tuple<2>(i,j)) += larg.scalarAt(Tuple<2>(i,k)) * rarg.scalarAt(Tuple<2>(k,j));
	}
      }
      
      // TODO: improve communication strategy ...
      if (get_larg)
	larg.actual_().invalidate_();
      if (get_rarg)
	rarg.actual_().invalidate_();
    }
  }

  T& scalarAt (const Tuple<DIM>& t) const 
  {
    // this method is only defined because this class overrides one 
    // of the scalarAt methods... (hence other overloaded scalarAt methods need 
    // to be redefined.
    // call implementation in the superclass
    return HTAImpl<T, DIM, 0, TRAIT>::scalarAt (t);
  }
  
  typename TRAIT::TypeImpl* scalarAt (const Shape<DIM>& s) const 
  {
    // bring in the data with locally if necessary
    if (!this->isLocal()) {
      invalidate_();
      get_();
    }
    // call implementation in the superclass
    return HTAImpl<T, DIM, 0, TRAIT>::scalarAt (s);
  }

  /** nullary map */
  template <typename OP>
  static void map (const OP& nullary_op, 
		       Array<T, DIM, 0, TRAIT>& dst)
  {
    assert (dst.isLocal());
    // call implementation in superclass
    HTAImpl<T, DIM, 0, TRAIT>::map(nullary_op, dst);
  }

    /** unary map */
  template <typename OP>
  static void map (const OP& unary_op, 
		       const Array<T, DIM, 0, TRAIT>& arg, 
		       Array<T, DIM, 0, TRAIT>& dst)
  {
    assert (dst.isLocal());
    bool arg_get = !arg.isAvailable_();
    if (arg_get) 
       arg.actual_().get_();
    // call implementation in superclass
    HTAImpl<T, DIM, 0, TRAIT>::map(unary_op, arg, dst);
    if (arg_get)
      arg.actual_().invalidate_();
  }


  /** binary map */
  template <typename OP>
  static void map (const OP& binary_op, 
		       const Array<T, DIM, 0, TRAIT>& larg, 
		       const Array<T, DIM, 0, TRAIT>& rarg, 
		       Array<T, DIM, 0, TRAIT>& dst) 
  {
    assert (dst.isLocal());
    bool get_lhs = !larg.isAvailable_();
    bool get_rhs = !rarg.isAvailable_();

    if (get_lhs) 
      larg.actual_().get_();

    if (get_rhs)
      rarg.actual_().get_(); 

    // call superclass implementation
    HTAImpl<T, DIM, 0, TRAIT>::map(binary_op, larg, rarg, dst);
    
    if (get_lhs)
      larg.actual_().invalidate_();
    if (get_rhs)
      rarg.actual_().invalidate_();
  }


  /** reduction over all dimensions */
  template <typename OP> T reduce (const OP& binary_op, 
				   const T& bottom) const
  {
    // call implementation in the superclass - compiler asks 
    // for this method because another method with the same name 
    // overrides the superclass implementation
    return this->HTAImpl<T, DIM, 0, TRAIT>::reduce(binary_op, bottom);
  }
  

  template <typename OP> 
  void reduce (const OP& binary_op, 
	       int dim,
	       typename TRAIT::TypeImpl& dst) const
    
  {
    assert (dst.isLocal());
    bool get = !this->isAvailable_();
    if (get) 
      get_();
    
    // call superclass implementation
    this->HTAImpl<T, DIM, 0, TRAIT>::reduce_(binary_op, dim, dst);

    if (get)
      invalidate_();
  }


protected:

  // all other template instance of this class should be friends (required when accessing print_)
  template<class T2, int DIM2, int LEVEL2, typename TRAIT2>
  friend class HTADistImpl;

  // all other template instance of this class should be friends (required when accessing print_)
  template<class T2, int DIM2, int LEVEL2, typename TRAIT2>
  friend class HTAImpl;

  // to allow forwarding class to private methods form Array to this class.
  template<class T2, int DIM2, int LEVEL2, typename TRAIT2>
  friend class Array;

  virtual void print_ (ostream& ost, int indent = 0) const 
  {
    // bring in the data with locally if necessary
    if (UPC::myThread() == 0) {
      bool get = !this->isAvailable_();

      if (get) 
	get_();

      // call implementation in the superclass
      this->HTAImpl<T, DIM, 0, TRAIT>::print_(ost, indent);

      if (get)
	invalidate_();
    }
  }

  virtual int owner() const 
  { 
    return owner_; 
  }

private:
  
  /** 
   * id of the processor or node that owns this array, 
   * a value of TRAIT::no_place means that the array is 
   * local to the current processor.
   */
  const int owner_;

  // broad cast value fof this tile to all other processors.
  void broadcast_() const
  { 
    assert (false); // not implemented;
  }

  void put_() const
  { 
    assert (!this->isAvailable_());
    assert (this->isLocal_());
    assert (false); // not implemented;
  }
  
  void get_ () const
  { 
    assert (!this->isAvailable_());
    // current limitation, because tiles are copied in block transfers
    int size;
    
    // determine size of the cache
    size = this->memMap().linearCard();
    
    // TODO: if the shape is non-contiguous, then the 
    // linear-size can much larger that the number of variables 
    // that can be accessed through this shape - hence, while the 
    // chunk of data that is transferred is contiguous, a lot more
    // data that necessary may be transferred
    
    if (!this->memMap().isContiguous()) {
      HTA_DEBUG(2, "LeafHTADistImpl::get_ non-contiguous transfer of size=" << size << " for shape=" << this->shape());
    }

    // allocate cache
    T* cache = new T[size];
    // prepare the remote pointer, address arithmetic
    const __xlc_upc_shared_addr_t* addr = this->alloc_.getHandle();
    __xlc_upc_shared_addr_t addr_clone = *addr;
    assert (addr);
    int offset = this->dist_.offset();
    int rc = __xlc_upc_incr_shared_addr(&addr_clone,
					offset * sizeof(T));
    assert (rc == UPCRTS_OK);

    // read in the data from the remote node starting at offset_
    upc_memget(cache, 
	       addr_clone, 
	       size * sizeof(T)); 

    setData_ (cache);
    assert (this->isAvailable_());
  }

  /**
   * invalidate local data and free the temporary 
   * local copy 
   */
  void invalidate_() const
  {
    assert (!this->isLocal());
    if (this->data_) {
      delete[] this->data_;
      this->setData_ (NULL);
    } 
    assert (!this->isAvailable_());
  }
  
  /**
   * copy data from this node to home location 
   */
  void commit_() const
  {
    assert (false);
  }

};

#endif /* __LEAF_HTA_DIST_IMPL_H__ */
