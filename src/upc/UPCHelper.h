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
 * Version: $Id: UPCHelper.h,v 1.16 2006/05/23 21:57:28 vonpraun Exp $
 * Authors: Ganesh Bikshandi, Christoph von Praun
 */

#ifndef __UPC_HELPER_H__
#define __UPC_HELPER_H__

#include <cassert>

#include "MemMapping.h"
#include "LeafMemMapping.h"
#include "LocalMemMapping.h"
#include "Tuple.h"
#include "debug/Tracing.h"
#include "upc/UPC.h"
#include "upc/UPCMemMapping.h"
#include "util/VectorOps.h"

/**
 * template class that implements functionality common to the 
 * serial leaf and non-leaf HTAs.
 */
template<typename TRAIT>
struct UPCHelper 
{

  /**
   * Allocates distributed or local 
   * (distribution occurs at the top level) 
   *
   * @param  tiling      the tiling of the HTA
   * @return             allocator for distributed memory
   */
  static typename TRAIT::TypeAllocator getAllocator_ (const typename Tuple<TRAIT::dim>::Seq& tiling, 
						      bool local,
						      typename TRAIT::TypeScalar* data = NULL) 
  {
    Tuple<TRAIT::dim> leaf_size = tiling[0];

    if (local) {
      for (int i = 1; i <= TRAIT::level; i++) 
	leaf_size = leaf_size * tiling[i];
      int linear_size = VectorOps<Tuple<TRAIT::dim>, TRAIT::dim>::selfProduct(leaf_size);
      return UPCAllocator<typename TRAIT::TypeScalar>(LOCAL, 1, linear_size, data);
    } else {
      int dist_level = TRAIT::level;
      int tiles = VectorOps<Tuple<TRAIT::dim>, TRAIT::dim>::selfProduct(tiling[dist_level]);

      for (int i = 1; i < TRAIT::level; i++) 
	leaf_size = leaf_size * tiling[i];
      int tile_size = VectorOps<Tuple<TRAIT::dim>, TRAIT::dim>::selfProduct(leaf_size);
      return UPCAllocator<typename TRAIT::TypeScalar>(ALL, tiles, tile_size, NULL);
    }
  }

  static MemMapping<TRAIT::dim>* getMemMapping_(Order order, 
						    const typename Tuple<TRAIT::dim>::Seq& tiling, 
						    int dist_level) 
  {
    MemMapping<TRAIT::dim>* ret;
    
    if (dist_level > 0) {
      assert (TRAIT::dim > 0);
      ret = new UPCMemMapping<TRAIT::dim>(tiling, TRAIT::level, order);
    } else {
      if (TRAIT::level == 0) 
	ret = new LeafMemMapping<TRAIT::dim>(UPC::myThread(), 0, TRAIT::level, tiling, Tuple<TRAIT::dim>::zero);
      else 
	ret = new LocalMemMapping<TRAIT::dim>(TRAIT::level, UPC::myThread(), 0, TRAIT::level, tiling, order, Tuple<TRAIT::dim>::zero);
    }
    return ret;
  }
  
};

#endif /* __UPC_HELPER_H__ */
