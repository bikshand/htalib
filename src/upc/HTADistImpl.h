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
 * Version: $Id: HTADistImpl.h,v 1.29 2006/05/23 21:57:28 vonpraun Exp $
 * Authors: Ganesh Bikshandi, Christoph von Praun
 */

#ifndef __HTA_DIST_IMPL_H__
#define __HTA_DIST_IMPL_H__

#include <cassert>
#include <iostream>
#include <functional>

#include "Array.h"
#include "MemMapping.h"
#include "Shape.h"
#include "serial/HTAImpl.h"
#include "util/Iterator.h"
#include "upc/UPC.h"
#include "upc/UPCAllocator.h"
#include "upc/UPCReductionArray.h"
#include "upc/UPCExchangeArray.h"

using namespace std;

/**
 * Distributed HTA implementation based on UPC.
 */
template<class T, int DIM, int LEVEL, typename TRAIT>
class HTADistImpl : public HTAImpl<T, DIM, LEVEL, TRAIT>
{

private:

  /** 
   * id of the processor or node that owns this array, 
   * a value of TRAIT::nullPlace means that the array is 
   * local to the current processor.
   */
  int owner_;

public:
  
  /** 
   * Constructor.
   *
   * @param data   must be unaliased and heap allocated - the HTA object will take care of 
   *               de-allocating the memory
   */
  HTADistImpl (typename TRAIT::TypeTileImpl** data, 
	       const Shape<DIM>& s, 
	       const typename TRAIT::TypeAllocator& alloc, 
	       const MemMapping<DIM>* dist):
    HTAImpl<T, DIM, LEVEL, TRAIT>(data, s, alloc, dist),
    owner_(dist->place())
  {}

  virtual ~HTADistImpl() 
  {}

  /**
   * Assignment operator pointwise copy of values of all tiles.
   */
  typename TRAIT::TypeImpl& operator= (const typename TRAIT::TypeImpl& rhs) 
  {
    // resort to implementation in the superclass
    this->HTAImpl<T, DIM, LEVEL, TRAIT>::operator= (rhs);
    TRAIT::barrier();
    return this->actual_();
  }
  
  typename TRAIT::TypeImpl& operator= (const T& rhs) 
  {
    // resort to implementation in the superclass
    Array<T, DIM, LEVEL, TRAIT>::foreach (Operator::cnst<T>(rhs), *this);
    TRAIT::barrier();
    return this->actual_();
  }
  
  virtual int owner() const 
  { 
    return owner_; 
  }

  inline T& scalarAt (const Tuple<DIM>& t) const
  {
    assert (LEVEL > 0);
    assert (this->dist_.order() == TILE);
    assert (this->shape().low() == Tuple<DIM>::zero);
    assert (this->shape().step() == Tuple<DIM>::one);

    // determine the tile where t falls in
    Tuple<DIM> linear_size_scalarAt = this->dist_.leafSize();
    Tuple<DIM> tile_idx;
    for (int i = 0; i < DIM; ++ i) {
      double rel_pos_dim = (double) t[i] / (double) linear_size_scalarAt [i];
      tile_idx[i] = (int) (rel_pos_dim * this->shape().size()[i]);
    }
    // then call scalarAt recursively on that tile
    typename TRAIT::TypeTileImpl* tile = tileAt(tile_idx);
    if (tile->isLocal()) {
      HTA_DEBUG (2, "HTADistImpl::scalarAt t=" << t << "falls into tile " << tile_idx);
      return tile->scalarAt(t - tile->dist_.leafPos());
    } else 
      return dummyLocation_;
  }
  
  // map-reduce ----------------------------------------------------------------------

  template <typename OP>
  void mapReduce (OP& mr_op)
  { 
    assert (LEVEL > 0);
    // first map locally
    typename Shape<DIM>::iterator i = this->shape().begin();
    typename Shape<DIM>::iterator end = this->shape().end();
    for ( ; i != end; i++) {
      Tuple<DIM> t = *i;
      typename TRAIT::TypeTileImpl* tile = this->tileAt(t);
      if (tile->isLocal())
      tile->mapReduce (mr_op);
    }

    // then communicate and reduce globally
    UPCExchangeArray<typename OP::XData> ea;
    ea.set(mr_op.result());
    ea.exchange();
    for (int i = 0; i < UPC::nThreads(); ++i) {
      if (i != UPC::myThread()) 
	mr_op.reduce(ea[i]); 
    }
  }


  // dotproduct ----------------------------------------------------------------------

  static T dotproduct (const Array<T, DIM, LEVEL, TRAIT>& larg, 
		       const Array<T, DIM, LEVEL, TRAIT>& rarg)
  {
    assert (larg.shape() == rarg.shape());
    UPCReductionArray<T, plus<T> > ra(0);
      
    // call dotproduct on all local tiles ...
    typename Shape<DIM>::iterator i = larg.shape().begin();
    typename Shape<DIM>::iterator end = rarg.shape().end();
    for ( ; i != end; i++) {
      Tuple <DIM> t = *i;
      typename TRAIT::TypeTileImpl* tile = larg.tileAt(t);
      if (tile->isLocal()) {
	T tile_val = TRAIT::TypeTileImpl::dotproduct (*tile, *rarg.tileAt(t));
	ra.sample(tile_val);
      }
    }
    // then return reduction value
    return ra.reduce();
  }

  /** all-to-all reduction over all dimensions */
  template <typename OP> T reduce (const OP& binary_op, 
				   const T& bottom) const
  {
    T ret;
    if (! this->isDistributed()) {
      // call default implementation in the base class
      ret = Array<T, DIM, LEVEL, TRAIT>::reduce(binary_op, bottom);
    } else {
      UPCReductionArray<T, OP> ra(bottom);
      
      // TODO: this could be done in parallel for each tile
      typename Shape<DIM>::iterator i = this->shape().begin();
      typename Shape<DIM>::iterator end = this->shape().end();
      for ( ; i != end; i++) {
	Tuple <DIM> t = *i;
	typename TRAIT::TypeTileImpl* tile = tileAt(t);
	if (tile->isLocal()) {
	  T tile_val = tile->reduce(binary_op, bottom);
	  ra.sample(tile_val);
	}
      }
      ret = ra.reduce();
    }
    return ret;
  }
  
  template <typename OP> 
  void reduce (const OP& binary_op, 
	       int dim,
	       typename TRAIT::TypeImpl& dst) const
  {
    // compiler asks for this method because another method with the same name 
    // is defined in this class and shadown the inherited variant of this method.
    // call base-class version of method
    Array<T, DIM, LEVEL, TRAIT>::reduce(binary_op, dim, dst);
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

  static T dummyLocation_;

  /** reduction over one dimension */
  template <typename OP> 
  void reduce_ (const OP& binary_op, 
		int dim, 
		typename TRAIT::TypeImpl& dst) const
  {
    if (dst.isLocal()) {

      // call serial implementation in the superclass 
      this->HTAImpl<T, DIM, LEVEL, TRAIT>::reduce_(binary_op, dim, dst);

    } else if (dst.isDistributed()) {
      // limitations of the current implementation
      assert (this->shape_.low() == Tuple<DIM>::zero);
      assert (this->shape_.step() == Tuple<DIM>::one);

      bool all_to_all = dst.shape().size()[dim] == this->shape_.size()[dim];

      // (1) do reductions in all tiles ... (could be done in parallel along dst)
      typename Shape<DIM>::iterator h = this->shape_.begin();
      typename Shape<DIM>::iterator h_end = this->shape_.end();
      for ( ; h != h_end; h++) {
	Tuple<DIM> t = *h;
	Tuple<DIM> t_dst = all_to_all ? t : t.mask(dim);
	typename TRAIT::TypeTileImpl* dst_tile = dst.tileAt(t_dst);
	if (dst_tile->isLocal()) {
	  // might communicate tile ...
	  typename TRAIT::TypeTileImpl* tile = tileAt(t);
	  tile->reduce (binary_op, dim, *dst_tile);
	}
      }
      
      TRAIT::barrier();
      
      if (all_to_all) {
	// (2) gather the results in the tiles where value of dimension dim = 0
	// this involves communication (all->one)
	Tuple<DIM> size_tuple = this->shape_.size();
	Shape<DIM> red_shape (size_tuple.mask(dim, 1));
	int dim_size = size_tuple[dim];
	typename Shape<DIM>::iterator i = red_shape.begin();
	typename Shape<DIM>::iterator end = red_shape.end();
	for ( ; i != end; i++) {
	  Tuple <DIM> t = *i;
	  typename TRAIT::TypeTileImpl* dst_tile = dst.tileAt(t);
	  if (dst_tile->isLocal()) {
	    for (int j = 1; j < dim_size; ++j) {
	      t[dim] = j;
	      typename TRAIT::TypeTileImpl* src_tile = dst.tileAt(t);
	      TRAIT::TypeTileImpl::foreach(binary_op, *src_tile, *dst_tile, *dst_tile);
	    }
	  }
	}

	TRAIT::barrier();

	// (3) if all-to-all, scatter results to other tiles ....
	// this involves communication (one->all)     
	assert (dst.shape_.step() == Tuple<DIM>::one);
	assert (dst.shape_.low() == Tuple<DIM>::zero);
	
	typename Shape<DIM>::iterator k = red_shape.begin();
	for ( ; k != end; k++) {
	  Tuple <DIM> t = *k;
	  typename TRAIT::TypeTileImpl* src_tile = dst.tileAt(t);
	  for (int j = 1; j < dim_size; ++j) {
	    t[dim] = j;
	    typename TRAIT::TypeTileImpl* dst_tile = dst.tileAt(t);
	    if (dst_tile->isLocal()) 
	      *dst_tile = *src_tile;
	  }
	}
      }
    }
  }

  virtual void print_ (ostream& ost, int indent = 0) const 
  {
    // let all threads advance to this point, otherwise we might print data that is not yet initialized 
    // (by other threads)
    
    if (this->isDistributed())
      TRAIT::barrier();

    // then print in thread 0

    if (TRAIT::myPlace() == 0) 
      this->HTAImpl<T, DIM, LEVEL, TRAIT>::print_(ost, indent);
  }
};  // class HTADistImpl

template<class T, int DIM, int LEVEL, typename TRAIT>
T HTADistImpl<T, DIM, LEVEL, TRAIT>::dummyLocation_;

#endif /* __HTA_DIST_IMPL_H__ */
