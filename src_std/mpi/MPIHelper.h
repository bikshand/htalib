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
 * Version: $Id: MPIHelper.h,v 1.22 2007/11/02 14:51:33 brodman2 Exp $
 * Authors: Ganesh Bikshandi, Christoph von Praun
 */

#ifndef __MPI_HELPER_H__
#define __MPI_HELPER_H__

#include <cassert>
#include <typeinfo>
#include <functional>

#include "ConstDistribution.h"
#include "CyclicDistribution.h"
#include "LeafMemMapping.h"
#include "LocalMemMapping.h"
#include "Tuple.h"
#include "debug/Tracing.h"
#include "mpi/MPI.h"
#include "mpi/MPIMemMapping.h"
#include "serial/LocalAllocator.h"
#include "util/VectorOps.h"
#include "VecSeq.h"
#include "IrregularLocalMemMapping.h"

/**
 * template class that implements functionality common to the 
 * serial leaf and non-leaf HTAs.
 */
template<typename TRAIT>
struct MPIHelper 
{

  /**
   * Allocates distributed or local 
   * (distribution occurs at the top level) 
   *
   * @param  linear_size  the total size of the memory that shall be allocated 
   * @return              allocator for distributed memory
   */
  static typename TRAIT::TypeAllocator getAllocator_ (int total_size, 
						      int block_size,
						      typename TRAIT::TypeScalar* data = NULL) 
  {
    if (total_size == block_size) {
      // allocation in one thread
      return typename TRAIT::TypeAllocator (total_size, (data != NULL) ? false : true, data);
    } else { //GBDEBUG:: why is this required?
      // distributed allocation
      assert (data == NULL); // current limitation
      
     
      //cout << "GBDEBUG " << total_size << " " << block_size << endl; 
      assert (total_size % block_size == 0);
      int nblocks = total_size / block_size;
      
      if (nblocks > MPI::nThreads()) {
	// n block need to be distributed across N threads (n < N)
	// might need to pad the total_size, because every processor should 
	// have the same size of allocation
	nblocks += nblocks % MPI::nThreads();
	total_size = (nblocks * block_size) / MPI::nThreads();
      } else 
	total_size = block_size;
      
      return typename TRAIT::TypeAllocator(total_size, true, NULL);
    }
  }

  static MemMapping<TRAIT::dim>* getMemMapping_(Order order, 
						const typename Tuple<TRAIT::dim>::Seq& tiling, 
						int nlevels,
						int dist_level,
						const Distribution<TRAIT::dim>* dist = NULL) 
  {
    
    MemMapping<TRAIT::dim>* ret;
    
    //if (dist != NULL) {
    //ret = new MPIMemMapping<TRAIT::dim>(tiling, nlevels, order, *dist);
    //}

    if (dist_level > 0) {
      Distribution<TRAIT::dim>* dist = new CyclicDistribution<TRAIT::dim> (MPI::nThreads());
      assert (TRAIT::dim > 0);
      ret = new MPIMemMapping<TRAIT::dim>(tiling, nlevels, order, dist);
    } else {
      // data not actually distributed
      if (nlevels == 0) 
	ret = new LeafMemMapping<TRAIT::dim>(0,                        // offset
					     nlevels,                  // total levels
					     tiling,                   // tiling
					     Tuple<TRAIT::dim>::zero); // current pos
      else 
	ret = new LocalMemMapping<TRAIT::dim>(nlevels, 0, nlevels, 
					      tiling, order, Tuple<TRAIT::dim>::zero);
    }
    return ret;
  }
  
   static MemMapping<TRAIT::dim>* igetMemMapping_ (Order order, 
						   const VecSeq<TRAIT::dim>& partition,
						   int offset,  // JG: this is because we should remember the offset of the current tile
						   size_t levels,
						   size_t dist_levels,
						   size_t n_children,
						   Tuple<TRAIT::dim>& leafSize,
						   Tuple<TRAIT::dim>* linearstep)
  {
    int nlevels = (order == TILE) ? 0 : levels;
 
    MemMapping<TRAIT::dim>* ret;

    if (levels == 0) {
      // got rid of order argument
      ret = new LeafMemMapping<TRAIT::dim>(offset, nlevels, leafSize, Tuple<TRAIT::dim>::zero, linearstep);
    }
    else {
      typename Tuple<TRAIT::dim>::Seq tiling;
      tiling[0]=leafSize;
      tiling[1]=Tuple<TRAIT::dim>::one;
      ret = new IrregularLocalMemMapping<TRAIT::dim>(levels, offset, nlevels, n_children, partition, tiling, order, linearstep);
    }
    return ret;
  }

  static const Distribution<TRAIT::dim>* getDistribution_() 
  {
    if (MPI::nThreads() == 1)
      return &ConstDistribution<TRAIT::dim>::get(0);
    else
      return new CyclicDistribution<TRAIT::dim>(MPI::nThreads());
  }

};

#endif /* __MPI_HELPER_H__ */
