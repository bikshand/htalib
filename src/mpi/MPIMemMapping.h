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
 * Version: $Id: MPIMemMapping.h,v 1.20 2007/09/11 20:29:59 fraguela Exp $
 * Authors: Ganesh Bikshandi, Christoph von Praun
 */


#ifndef __MPI_MEM_MAPPING_H__
#define __MPI_MEM_MAPPING_H__

#include <cassert>

#include "Distribution.h"
#include "CyclicDistribution.h"
#include "MemMapping.h"
#include "LeafMemMapping.h"
#include "LocalMemMapping.h"
#include "Tuple.h"
#include "mpi/MPI.h"

/**
 * Mimics MPI's block cyclic distribution
 */
template <int DIM>
class MPIMemMapping : public MemMapping<DIM>
{

  const Distribution<DIM>* dist_;

public:
  
  /**
   * @param order   layout of the children. 
   * @param level   number of the current level which is the 
   *                total number of hierarchies in the tiling.
   */
  MPIMemMapping (const typename Tuple<DIM>::Seq& tiling, int level, Order order, const Distribution<DIM>* dist) :
    MemMapping<DIM>(DIST, level, 0, level, tiling),dist_(dist)
  {
    dist_->refCount_(1);

    Shape<DIM> s (tiling[level]);
    int n_tiles = s.card();
    children_ = new const MemMapping<DIM>* [n_tiles];
    
    // calculate size of one tile at leaf level
    Tuple<DIM> tsize = tiling[0];
    for (int i = 1; i < level; ++i)
      tsize = tsize * tiling[i];

    int tile_size = VectorOps<Tuple<DIM>, DIM>::selfProduct(tsize);

    HTA_DEBUG(1, "MPIMemMapping::<init> n_tiles=" << n_tiles << " tile_size=" << tile_size);

    // initialize the children recursively - order is TILED, because memory in each tile 
    // below the root is contiguous
    int j = 0;
    
    //if (this->level_ > 1)
    //assert (order == TILE); // current limitation
    //int nprocs = MPI::nThreads();

    typename Shape<DIM>::iterator itend = s.end();
    for (typename Shape<DIM>::iterator i = s.begin(); i != itend; ++i, ++j) {
      int offsetx =  tile_size * dist->course(j);
      
//       int place = j % nprocs; 
      
      // if (j > 0 && place == 0) { 
// 	// the local allocator provides a contiguous chunk of memory that is partitioned 
// 	// among all tiles that are allocated in that processor.
// 	offset += tile_size;
//       }
//       assert (offset == offsetx);
      
      MemMapping<DIM>* tmp = (this->level_ > 1) ? 
	(MemMapping<DIM>*) new LocalMemMapping<DIM> (level - 1, offsetx, level - 1, tiling, order, (*i)) :
	//(MemMapping<DIM>*) new LocalMemMapping<DIM> (level - 1, 0, level-1, tiling, order, Tuple<DIM>::zero) :
	(MemMapping<DIM>*) new LeafMemMapping<DIM> (offsetx, level-1, tiling, (*i) * tsize);
      tmp->refCount_(1);
      children_[j] = tmp;

      //HTA_DEBUG(3, "MPIMemMapping::<init> tile=" << j <<  " offset=" << offset << " addr=" << tmp);
    }
  }

  const Distribution<DIM>* get_distribution() const {
    return dist_;
  }

  virtual ~MPIMemMapping () 
  {
   
    int n_children = VectorOps<Tuple<DIM>, DIM>::selfProduct(this->tiling_[this->level_]);
    for (int i = 0; i < n_children; ++ i) {
      const MemMapping<DIM>* tmp = children_[i];
      if (tmp->refCount_(-1) == 0)
	delete tmp;
    }

    delete[] children_;

    if (dist_ && dist_->refCount_(-1) == 0)
      delete dist_;
  }


  const MemMapping<DIM>* clone () const
  { 
    //GBDEBUG: for some reason this->dist_ is NULL
    //assert (this->dist_);
    
    Distribution<DIM>* dist = new CyclicDistribution<DIM>(MPI::nThreads());      
    return new MPIMemMapping<DIM> (this->tiling_, this->level_, TILE, dist) ;
  }

  virtual const MemMapping<DIM>* select (const MemMapping<DIM>** children, const Tuple<DIM>& new_tiling) const
  {
    typename Tuple<DIM>::Seq tmp_tiling;
    
    // adjust the tiling at the level of the children
    for (int i = 0; i < this->level(); ++i)
      tmp_tiling[i] = children[0]->tiling()[i];
    // adjust the tiling at the current level
    tmp_tiling[this->level()] = new_tiling;

    return new MPIMemMapping(*this, children, tmp_tiling);
  }

  virtual const MemMapping<DIM>& operator[] (int idx) const
  {
    assert (idx >= 0);
    assert (idx < (VectorOps<Tuple<DIM>, DIM>::selfProduct(this->tiling_[this->level_])));
    return *children_[idx];
  }

  /**
   * Virtual constructor, creates a new distribution according to a specified tiling
   */
  virtual const MemMapping<DIM>* create (typename Tuple<DIM>::Seq& tiling, 
					 const Distribution<DIM>& dist) const 
  {
    return new MPIMemMapping<DIM>(tiling, this->level_, this->order(), &dist);
  }

  /**
   * Virtual constructor, creates a new distribution according to a specified tiling
   */
  virtual const MemMapping<DIM>* create (typename Tuple<DIM>::Seq& tiling, 
					 const Distribution<DIM>& dist,
					 Order order) const 
  {
    return new MPIMemMapping<DIM>(tiling, this->level_, order, &dist);
  }
  
  virtual const MemMapping<DIM>* create (typename Tuple<DIM>::Seq& tiling) const 
  {
    Distribution <DIM>* tmp = new CyclicDistribution<DIM>;
    return create(tiling, *tmp);
  }

  virtual Order order() const 
  {
    return this->order_;
  }

  virtual Tuple<DIM> linearStep() const 
  {
    // not defined for the this distribution
    assert (false);
    return Tuple<DIM>::zero;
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
  MPIMemMapping (const MPIMemMapping& ld, 
		   const MemMapping<DIM>** children, 
		   const typename Tuple<DIM>::Seq tiling) :
    MemMapping<DIM>(ld.order(), ld.level(), 0, ld.nlevels_, tiling), 
    dist_(NULL),
    children_(children)
  {
    assert (children != NULL);
    // increment reference count for children
    int n_children = VectorOps<Tuple<DIM>, DIM>::selfProduct(tiling[this->level_]);
    //cout << "Here " << n_children << " " << tiling[this->level_] << endl;
    for (int i = 0; i < n_children; ++i) 
      children[i]->refCount_(1);
  }

  virtual void print_(ostream& ost, int indent = 0) const 
  {
    ost << "MPIMemMapping<" << DIM << ">(level=" << this->level_ << ")";
  }

  const MemMapping<DIM>** children_;
  
};

#endif /* __MPI_DISTRIBUTION_H__ */
