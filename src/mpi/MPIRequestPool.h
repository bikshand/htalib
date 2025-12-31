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
 * Version: $Id: MPIRequestPool.h,v 1.1 2006/05/19 14:36:37 vonpraun Exp $
 * Authors: Ganesh Bikshandi, Christoph von Praun
 */

#ifndef  __MPI_REQUEST_POOL_H__
#define  __MPI_REQUEST_POOL_H__

#include "mpi/MPIRequest.h"
#include "util/DynamicPool.h"
#include "util/Finalizable.h"

using namespace std;

template<typename T, int DIM>
class MPIRequestPool : public DynamicPool <MPIRequest<T, DIM> >, public Finalizable
{

public:

  /* take n records from the pool */
  static MPIRequest<T, DIM>* take ()
  {
    MPIRequest<T, DIM>* ret = uniqueInstance_.take_();

    // otherwise we ran out of request records!
    if (ret == NULL) 
      // allocate one
      ret = new MPIRequest<T, DIM>();
    return ret;
  }

  static void put (MPIRequest<T, DIM>* value)
  {
    if (!uniqueInstance_.put_(value))
      delete value;
  }  
  
  static const int MAX_POOL_SIZE_ = 32;
  
//private:
public:	 
 MPIRequestPool (int size) : 
    DynamicPool<MPIRequest<T, DIM> > (size),
    Finalizable()
  {}

  virtual ~MPIRequestPool () {}

  virtual void finalize () 
  {
    HTA_DEBUG(1, "MPIRequestPool<T, DIM>::finalize");
    uniqueInstance_.finalize_();
  }
  
  static MPIRequestPool<T, DIM> uniqueInstance_;
};

template<typename T, int DIM>
MPIRequestPool<T, DIM> MPIRequestPool<T, DIM>::uniqueInstance_(MPIRequestPool<T, DIM>::MAX_POOL_SIZE_);

#endif  /* __MPI_REQUEST_POOL_H__ */
