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
 * Version: $Id: MPIExecutor.h,v 1.3.2.2 2007/04/12 15:01:38 jiaguo Exp $
 * Authors: Ganesh Bikshandi, Christoph von Praun
 */

#ifndef __MPI_EXECUTOR_H__
#define __MPI_EXECUTOR_H__

#include <vector>

#include "Tuple.h"
#include "mpi/AbstractMPIExecutor.h"
#include "mpi/MPIRequest.h"
#include "mpi/MPIRequestPool.h"


/**
 * MPI functionality directly available to the programmer - 
 * this is useful, at least for debugging 
 */

#define MPI_EXECUTOR_MAX_REQ_ 4000

template<typename T, int DIM>
class MPIExecutor : protected AbstractMPIExecutor {

  
public:
    
  /**
   * post a request - depending on the current mode, the
   * request is executed and synchronized right away
   */
  static void post (MPIOperation op, 
		    int peer, 
		    T* addr, 
		    const Tuple<DIM>& size, 
		    const Tuple<DIM>& stride,
		    bool contiguous = false,
		    int tag = 0)
  {

    assert (uniqueInstance_.cur_ < MPI_EXECUTOR_MAX_REQ_);

    // (1) take a free request struct from the pool and initialize it
    MPIRequest<T, DIM>* r = MPIRequestPool<T, DIM>::take();
    r->init(op,
	    peer, 
	    addr, 
	    size, 
	    stride,
	    contiguous,
	    tag);

    // (2) then, depending on which mode we are working in, decide what to do ..
    if (MPI::mode() == MPI::ASYNC) {
      uniqueInstance_.reqs_[uniqueInstance_.cur_] = r;
      uniqueInstance_.cur_++;
    } else {
      // immediately issue the request and put it back in the pool
      r->issue(true);
      MPIRequestPool<T, DIM>::put(r);
    }
  }

protected:

  /**
   * wait for all pending requests and enable sync mode
   */
  virtual void sync () 
  {
    if (MPI::mode() == MPI::ASYNC) {
    
      // (1a) collectively issue requests, first receives non-blocking 
      for (int i = 0; i < cur_; ++i) {
	if (reqs_[i]->kind() == RECEIVE)
	  reqs_[i]->issue(false);
      }
      
      // (1b) then sends blocking
      for (int i = 0; i < cur_; ++i) {
	if (reqs_[i]->kind() == SEND)
	  reqs_[i]->issue(true);
      }
      
      // (2) settle all outstanding requests
      for (int i = 0; i < cur_; ++i) {
	if (reqs_[i]->kind() == RECEIVE)
	  reqs_[i]->wait();
      }
      
      // then free the requests
      for (int i = 0; i < cur_; ++i) 
	MPIRequestPool<T, DIM>::put(reqs_[i]);
      
      // arr requests records in the pool are avalable at this point ...
      cur_ = 0;
    }
  }

private:

  int cur_;
  MPIRequest<T, DIM>* reqs_ [MPI_EXECUTOR_MAX_REQ_];

  static MPIExecutor<T, DIM> uniqueInstance_; 

};

template<typename T, int DIM>
MPIExecutor<T, DIM> MPIExecutor<T, DIM>::uniqueInstance_;


#endif /* __MPI_EXECUTOR_H__ */
