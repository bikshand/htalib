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
 * Version: $Id: LeafHTADistImpl.h,v 1.43 2006/06/07 21:23:52 gabrielt Exp $
 * Authors: Ganesh Bikshandi, Christoph von Praun
 */

#ifndef __LEAF_HTA_DIST_IMPL_H__
#define __LEAF_HTA_DIST_IMPL_H__

#include <cassert>
#include <functional>
#include <iostream>

#include "MemMapping.h"
#include "Shape.h"
#include "mpi/MPIExecutor.h"
#include "serial/LeafHTAImpl.h"

/**
 * Leaf class for mpi distributed HTAs
 */

template<class T, int DIM, typename TRAIT>
class HTADistImpl<T, DIM, TRAIT> : public HTAImpl<T, DIM, TRAIT> 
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
	       const MemMapping<DIM>* dist, 
	       int home) :
    HTAImpl<T, DIM, TRAIT> (NULL, shape, alloc, dist, home)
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
    
  }
  
  void mpiIssueRequests (const Distribution<TRAIT::dim>& dst, Array<T, DIM, 0, TRAIT>* target_arr = NULL) const
  {
    // not implemented
    assert (false);
  }

  void mpiIssueRequests_ (int peer, Array<T, DIM, 0, TRAIT>* target_arr = NULL) const 
  {
    bool peer_is_local =  MPI::myThread() == peer;
    bool this_is_local = this->isLocal();
    bool cont = this->memMap().isContiguous();
    T* addr;
    
    if (this_is_local && !peer_is_local) {
      // this processor is the sender
      const Tuple<DIM>& step = this->memMap().linearStep();
      const Tuple<DIM>& size = this->shape().size();
      cont = this->memMap().isContiguous();
      addr = this->raw();
      MPIExecutor<T, DIM>::post(SEND, peer, addr, size, step, cont);
    } else if (! this_is_local && peer_is_local) {
      // this processor is the receiver
      if (target_arr == NULL) {
	// receive in the shadow of this at the target processor ...
	// cast-away const to initialize the receive buffer
	typename TRAIT::TypeImpl* this_non_const = const_cast<typename TRAIT::TypeImpl*>(this);
	int linear_size = this->memMap().linearCard();
	const Tuple<DIM>& step = this->memMap().linearStep();
	const Tuple<DIM>& size = this->shape().size();
	cont = this->memMap().isContiguous();
	addr = new typename TRAIT::TypeScalar[linear_size]; 
	this_non_const->data_ = addr;
	MPIExecutor<T, DIM>::post(RECEIVE, this->home(), addr, size, step, cont); 
	assert (this->isAvailable_()); 
      } else {
	//directly deposit into the target 
	assert (target_arr->isLocal());
	const Tuple<DIM>& step = target_arr->memMap().linearStep();
	const Tuple<DIM>& size = target_arr->shape().size();
	cont = target_arr->memMap().isContiguous();
	addr = target_arr->raw();
	assert (addr != NULL);
	MPIExecutor<T, DIM>::post(RECEIVE, this->home(), addr, size, step, cont);
      }
    } else if (this_is_local && peer_is_local) {
       // do a local copy if necessary
      if (target_arr)
	*target_arr = *this;
    } // else, some other processor takes care of it ...
  }

  void communicate_ (const Distribution<DIM>& target_dist, Array<T, DIM, 0, TRAIT>* target_arr = NULL) const
  {
    // this could be a broadcast, but we currently only implement point-to-point
    int sender = this->home();
    const ConstDistribution <DIM>* tmp = dynamic_cast<const ConstDistribution <DIM>*>(&target_dist);
    assert (tmp);
    int receiver = tmp->place();
    assert (sender >= 0 && sender < MPI::nThreads());
    assert (receiver >= 0 && receiver < MPI::nThreads());

    // data is on the same node, no communication, but possibly copy
    if (sender == receiver) {
      if (target_arr != NULL)
	*target_arr = *this;
    } else {
      // yes, data needs to be communicated
      this->mpiIssueRequests_(receiver, target_arr);
      //MPI::sync();
    } 
  }

  template <typename T2, int LEVEL2, typename TRAIT2>
  void communicate_ (Array<T2, DIM, LEVEL2, TRAIT2>& target) const
  {
    int sender = this->home();
    int receiver = target.home();
    assert (sender == receiver); 
    // the case where real communication should occur is not implemented
  } 

  inline void invalidate_ () const
  {
    if (!this->isLocal() && this->data_ && MPI::mode() == MPI::SYNC) {
      typename TRAIT::TypeImpl* this_non_const = const_cast<typename TRAIT::TypeImpl*>(this);
      delete [] this->data_;
      this_non_const ->data_ = NULL;
    } 
  }


  /**
   * COPY this to dst
   * re-factored from clone_ -- useful when copying without cloning.
   * works only for tile major storage layout
   */
  void copy_ (const Tuple<DIM>* perm,
	      typename TRAIT::TypeImpl* dst,
	      unsigned permute_mask = 0xFF) const
  {
    if (!this->isLocal()) return;
    assert (dst->isLocal());

    bool no_permute = (perm == NULL) || ((permute_mask & 1) == 0);
    
    if (no_permute)
      map (Operator::idem<T>(), *this, *dst);
    else {
      typename Shape<DIM>::iterator it = this->shape_.begin();
      typename Shape<DIM>::iterator end = this->shape_.end();
      for (; it != end; it++) {
	const Tuple<DIM> t = *it;
	const Tuple<DIM> tp = t.permute(*perm);
	dst->scalarAt(tp) = scalarAt(t);
      }   
    }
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
    // owner computes
    if (this->isLocal()) { 
      assert(rhs.isAvailable_());
      HTAImpl<T, DIM, 0, TRAIT>::operator=(rhs);
    } 
    return *this;
  }
  
  typename TRAIT::TypeImpl& operator= (const T& rhs) 
  {
    if (this->isLocal()) 
      // owner computes
      HTAImpl<T, DIM, 0, TRAIT>::operator=(rhs);
    return *this;
  }

  typename TRAIT::TypeImpl& operator= (const typename TRAIT::TypeDenseInternal& rhs) 
  {
    assert (false); // not implemented
    return *this;
  }

  typename TRAIT::TypeImpl& operator= (const typename TRAIT::TypeSparseInternal& rhs) 
  {
    assert (false); // not implemented
    return *this;
  }
  
  /*
   * localize a tile on a given processor
   * In general, it has to be a distribution
   * I found that it is *not* the same a communicate_
   */
  typename TRAIT::TypeImpl* localize(int processor)
  {

    this->communicate_ ( ConstDistribution<DIM>::get(processor));
    typename Tuple<DIM>::Seq tiling(this->shape().size());
    MemMapping<DIM>* mmap = TRAIT::TypeImpl::getMemMapping_(TILE, tiling, 0);
    typename TRAIT::TypeAllocator alloc = TRAIT::TypeHelper::getAllocator_(this->memMap().linearCard(), this->memMap().linearCard(), NULL);
    typename TRAIT::TypeImpl* tile = new typename TRAIT::TypeImpl(NULL, this->shape(), alloc, mmap, processor);
    
     //communicate this to tile
     *tile = *this;
     
     return tile;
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

  /*
  static void matmul (const Array<T, DIM, 0, TRAIT>& larg, 
		      const Array<T, DIM, 0, TRAIT>& rarg, 
		      Array<T, DIM, 0, TRAIT>& dst) 
  {
    assert (DIM == 2);
    assert (larg.shape().size()[1] == rarg.shape().size()[0]);
    assert (dst.shape().size()[0] == larg.shape().size()[0]);
    assert (dst.shape().size()[1] == rarg.shape().size()[1]);

    // communicate if necessary
    larg.actual_().communicate_(dst.dist());
    rarg.actual_().communicate_(dst.dist());
    
    // owner computes
    if (dst.isLocal()) {
      assert (larg.isAvailable_());
      assert (rarg.isAvailable_());
      
      int M = larg.shape().size()[0];
      int Q = larg.shape().size()[1];
      int N = rarg.shape().size()[1];
      
      for (int i = 0; i< M; i++) {
	for (int k = 0; k < Q; k++) {
	  for (int j = 0; j< N; j++) 
	    dst.scalarAt(Tuple<2>(i,j)) += larg.scalarAt(Tuple<2>(i,k)) * rarg.scalarAt(Tuple<2>(k,j));
	}
      }
    }

    // and invalidate ...
    larg.actual_().invalidate_();
    rarg.actual_().invalidate_();
    }*/

  T& scalarAt (const Tuple<DIM>& t) const 
  {

    if (!this->isLocal()) {
      HTA_WARN(2, "LeafHTADistImpl::scalarAt - tile not local avail=" << this->isAvailable_());
      assert (this->isAvailable_());
    }  

    return HTAImpl<T, DIM, 0, TRAIT>::scalarAt (t);
  }
  
  typename TRAIT::TypeImpl* scalarAt (const Shape<DIM>& s) const 
  {
    //    assert (false);
    // TODO: this is a one-to all communication - more tricky!!
    // bring in the data with locally if necessary
    assert(this->isAvailable_());
    // call implementation in the superclass
    return HTAImpl<T, DIM, 0, TRAIT>::scalarAt (s);
  }

  /** nullary map */
  template <typename OP>
  static void map (const OP& nullary_op, 
		       Array<T, DIM, 0, TRAIT>& dst)
  {
    if (dst.isLocal()) {
      // call implementation in superclass
      HTAImpl<T, DIM, 0, TRAIT>::map(nullary_op, dst);
    }
  }

  /** unary map */
  template <typename OP>
  static void map (const OP& unary_op, 
		   const Array<T, DIM, 0, TRAIT>& arg, 
		   Array<T, DIM, 0, TRAIT>& dst)
  {
    // owner computes -- call implementation in superclass
    if (dst.isLocal()) { 
      assert (arg.isAvailable_());
      HTAImpl<T, DIM, 0, TRAIT>::map(unary_op, arg, dst);
    }
  }


  /** unary map -- with different type of result */
  template <typename OP, typename TRAIT2>
  static void map (const OP& unary_op, 
		   const Array<T, DIM, 0, TRAIT>& arg, 
		   Array<int, DIM, 0, TRAIT2>& dst)
  {
    // owner computes -- call implementation in superclass
    if (dst.isLocal()) { 
      assert (arg.isAvailable_());
      HTAImpl<T, DIM, 0, TRAIT>::map(unary_op, arg, dst);
    }
  }

  /** binary map */
  template <typename OP, typename T2, typename TRAIT2>
  static void map (const OP& binary_op, 
		   const Array<T, DIM, 0, TRAIT>& larg, 
		   const Array<T2, DIM, 0, TRAIT2>& rarg, 
		   Array<T, DIM, 0, TRAIT>& dst) 
  {
    // owner computes -- call implementation in superclass
    if (dst.isLocal()) { 
      assert (larg.isAvailable_());
      assert (rarg.isAvailable_());
      HTAImpl<T, DIM, 0, TRAIT>::map(binary_op, larg, rarg, dst);
    }
  }
  
  /**
   * prefix sum computation on an HTA
   * TODO: works only for 1D or 1 X N 2D HTAs
   */
  void scan (int oplevel,
	     Array<T, DIM, 0, TRAIT>& output) const
  {
    assert (oplevel == 0);

    typename Shape<DIM>::iterator i = this->shape().begin();
    typename Shape<DIM>::iterator end = this->shape().end();
    
    Tuple<DIM> prev = *i;
    
    output.scalarAt(prev) += this->scalarAt(prev);
    for (++i ; i != end; i++) 
      {
	Tuple<DIM> t = *i;
	output.scalarAt(t) = this->scalarAt(t) + output.scalarAt(prev);
	prev = t;
      }
  }

  /** reduction over one dimension */
  template <typename OP> 
  void reduce_ (int oplevel,
		const OP& binary_op, 
		int dim, 
		typename TRAIT::TypeImpl& dst) const
  {

    if (oplevel > 0)
      
      dst = *this;
    
    else
      
      reduce_ (binary_op, dim, dst);
    
  }
  

  /** reduction over all dimensions */
  template <typename OP> 
  T reduce (const OP& binary_op) const 
  {
    // call implementation in the superclass - compiler asks 
    // for this method because another method with the same name 
    // overrides the superclass implementation
    return this->HTAImpl<T, DIM, 0, TRAIT>::reduce(binary_op);
  }
  

  template <typename OP> 
  void reduce_ (const OP& binary_op, 
	       int dim,
	       typename TRAIT::TypeImpl& dst) const
    
  {
    // owner computes call superclass implementation
    if (dst.isLocal()) {   
      assert (this->isAvailable_());
      this->HTAImpl<T, DIM, 0, TRAIT>::reduce_(binary_op, dim, dst);
    }
  }

  /** GB: Just to fake the compiler */
  void mpiCollectExchangeLeafShape_ (int* sdispls, int* stiles, int& count, int& globalOrd) 
  { 
    assert(false); 
  }

  /** GB: Just to fake the compiler */
  void setLeafTiles_ (Shape<DIM>* shapes, int& globalOrd) 
  {     
    assert(false);   
  }

  static MemMapping<TRAIT::dim>* getMemMapping_(Order order, 
						const typename Tuple<TRAIT::dim>::Seq& tiling, 
						int dist_level) 
  {
    return TRAIT::TypeHelper::getMemMapping_(order, tiling, dist_level);
  }
  
protected:

  // all other template instance of this class should be friends (required when accessing print_)
  template<class T2, int DIM2, int LEVEL2, typename TRAIT2>
  friend class HTADistImpl;

  // all other template instance of this class should be friends (required when accessing print_)
  template<class T2, int DIM2, int LEVEL2, typename TRAIT2>
  friend class HTAImpl;

  // to allow forwarding class to private methods from Array to this class.
  template<class T2, int DIM2, int LEVEL2, typename TRAIT2>
  friend class Array;

};

#endif /* __LEAF_HTA_DIST_IMPL_H__ */
