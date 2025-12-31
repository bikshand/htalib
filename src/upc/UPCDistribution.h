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
 * Version: $Id: UPCDistribution.h,v 1.12 2006/04/26 12:59:04 vonpraun Exp $
 * Authors: Ganesh Bikshandi, Christoph von Praun
 */


#ifndef __UPC_DISTRIBUTION_H__
#define __UPC_DISTRIBUTION_H__

#include <cassert>

#include "MemMapping.h"
#include "LeafMemMapping.h"
#include "LocalMemMapping.h"
#include "Tuple.h"
#include "upc/UPC.h"

/**
 * Mimics UPC's block cyclic distribution
 */
template <int DIM>
class UPCMemMapping : public MemMapping<DIM>
{

public:
  
  /**
   * @param order   layout of the children. 
   * @param level   number of the current level which is the 
   *                total number of hierarchies in the tiling.
   */
  UPCMemMapping(const typename Tuple<DIM>::Seq& tiling, 
		  int level, 
		  Order order) :
    MemMapping<DIM>(DIST, level, UPC::nullThread, 0, level, tiling), 
    tiling_(tiling)
  {
    Tuple<DIM> position = Tuple<DIM>::zero;
    Shape<DIM> s (tiling[level]);
    int n_tiles = s.card();
    nprocs_ = (n_tiles > UPC::nThreads()) ? UPC::nThreads() : n_tiles;
    children_ = new const MemMapping<DIM>* [n_tiles];
    
    // calculate size of one tile at leaf level
    int tile_size = n_tiles;
    for (int i = 0; i < level; ++i)
      tile_size *= VectorOps<Tuple<DIM>, DIM>::selfProduct(tiling[i]);
    
    // limitation of the current implementation - children should be a 
    // partitioning of the data space with partitions of equal size.
    assert (tile_size % n_tiles == 0);

    tile_size /= n_tiles;

    HTA_DEBUG(1, "UPCMemMapping::<init> n_tiles=" << n_tiles << " tile_size=" << tile_size);

    // initialize the children recursively - order is TILED, because memory in each tile below the root is 
    // contiguous
    int offset = 0;
    int j = 0;
    
    for (typename Shape<DIM>::iterator i = s.begin(); i != s.end(); i++, j++) {
      int place = j % nprocs_;
      MemMapping<DIM>* tmp = (this->level() > 1) ? 
	(MemMapping<DIM>*) new LocalMemMapping<DIM> (level - 1, place, offset, level-1, tiling, order, (*i)) :
	(MemMapping<DIM>*) new LeafMemMapping<DIM> (place, offset, level-1, tiling, (*i) * tiling[0]);
      tmp->refCount_(1);
      children_[j] = tmp;
      offset += tile_size;
    }
  }
  
  virtual ~UPCMemMapping () 
  {
    int n_children = VectorOps<Tuple<DIM>, DIM>::selfProduct(this->tiling_[this->level()]);
    for (int i = 0; i < n_children; ++ i) {
      const MemMapping<DIM>* tmp = children_[i];
      if (tmp->refCount_(-1) == 0)
	delete tmp;
    }
    delete[] children_;
  }

  virtual const MemMapping<DIM>* select (const MemMapping<DIM>** children, const Tuple<DIM>& new_tiling) const
  {
    // adjust the tiling at the current level
    typename Tuple<DIM>::Seq tmp_tiling = this->tiling_;
    tmp_tiling[this->level()] = new_tiling;
    return new UPCMemMapping(*this, children, tmp_tiling);
  }

  virtual const MemMapping<DIM>& operator[] (int idx) const
  {
    assert (idx >= 0);
    int n_tiles = VectorOps<Tuple<DIM>, DIM>::selfProduct(tiling_[this->level()]);
    assert (idx < n_tiles);
    return *children_[idx];
  }

  /**
   * Virtual constructor, creates a new distribution according to a specified tiling
   */
  virtual const MemMapping<DIM>* create (typename Tuple<DIM>::Seq& tiling) const 
  {
    return new UPCMemMapping<DIM>(tiling, this->level(), this->order());
  }

  virtual Order order() const 
  {
    return TILE;
  }

  const typename Tuple<DIM>::Seq& tiling() const 
  {
    return tiling_;
  }

  virtual bool isDistributed () const 
  {
    return true; // assume this even if nprocs_ == 1
  }

  virtual Tuple<DIM> linearStep() const 
  {
    // not defined for the this distribution
    assert (false);
  }
  
  virtual int offset() const
  {
    // not defined for this type of distribution
    assert (false);
    return 0;
  }

private:
  
  /**
   * private constructor which is only used by the virtual 
   * factory method select().
   */
  UPCMemMapping (const UPCMemMapping& ld, 
		   const MemMapping<DIM>** children, 
		   const typename Tuple<DIM>::Seq tiling) :
    MemMapping<DIM>(TILE, ld.level(), ld.place(), 0, ld.nlevels_, tiling), 
    tiling_(tiling), 
    children_(children)
  {
    assert (children != NULL);
    // increment reference count for children
    int n_children = VectorOps<Tuple<DIM>, DIM>::selfProduct(tiling[this->level()]);
    for (int i = 0; i < n_children; ++i) 
      children[i]->refCount_(1);
  }

  virtual void print_(ostream& ost, int indent = 0) const 
  {
    ost << "UPCMemMapping<" << DIM << ">(level=" << this->level() << ")";
  }

  const typename Tuple<DIM>::Seq tiling_;

  const MemMapping<DIM>** children_;
  
  /* number of processors across which the data is distributed */
  int nprocs_;
};

#endif /* __UPC_DISTRIBUTION_H__ */
