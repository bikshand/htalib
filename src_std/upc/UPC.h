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
 * Version: $Id: UPC.h,v 1.7 2006/03/13 17:31:18 vonpraun Exp $
 * Authors: Ganesh Bikshandi, Christoph von Praun
 */

#ifndef __UPC_H__
#define __UPC_H__

#include "debug/Tracing.h"

extern "C" {
#include <upc_rts.h>
#include <rts_internal.h>

  // these are defines that are required by UPC and that come with the above headers - 
  // undef them here because we are not programming in UPC and they confuse our naming 
  // e.g.m Default::barrier ...
#undef barrier        
#undef barrier_notify 
#undef barrier_wait   
#undef fence          
#undef forall  

  // forward declaration of internal function that is accessed by the xlc/UPC compiler
  // but is not declared in the header files.
  __xlc_upc_shared_addr_t upc_all_alloc(__xlupc_array_index_t nblocks, size_t nbytes);
  void upc_memget(void* dst, __xlc_upc_shared_addr_t src, size_t n);
}

/**
 * UPC functionality directly available to the programmer - 
 * this is useful, at least for debugging 
 */
namespace UPC {
  
  inline int myThread() 
  {
    return MYTHREAD;
  }

  inline int nThreads() 
  {
    return THREADS;
  }
  
  inline void barrier() 
  {
    HTA_DEBUG(1, "thread-" << myThread() << " of " << nThreads() << " before the barrier");
    __xlc_upc_barrier();
    HTA_DEBUG(1, "thread-" << myThread() << " of " << nThreads() << " after the barrier");
  }
  
  const int nullThread = -1;
  const __xlc_upc_shared_addr_t nullAddr = __XLC_UPC_NULL_SHARED_POINTER;
};

#endif /* __UPC_H__ */
