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
 * Version: $Id: MPI.h,v 1.28 2007/08/02 23:27:33 fraguela Exp $
 * Authors: Ganesh Bikshandi, Christoph von Praun
 */

#ifndef __MPI_H__
#define __MPI_H__

#include <mpi.h>

#include "Operators.h"
#include "Tuple.h"
#include "debug/Tracing.h"
#include "mpi/AbstractMPIExecutor.h"
#include "util/complex"
#include "Order.h"

/**
 * MPI functionality directly available to the programmer - 
 * this is useful, at least for debugging 
 */
namespace MPI {
  
  // constants defined in theis namespace 
  const int nullThread = -1;
  const int SYNC = 0;
  const int ASYNC = 1;

  // variables
  static int rank_     = -1;
  static int nthreads_ = -1;
  static int commRoot_ = -1; ///< Only used in HTABACKEND
  static MPI_Comm comm_;
  
  /** strategy how MPI requests should be handled */
  static int mode_ = SYNC;

  static bool initDone_ = false; 

  static MPI_Op mpiOpCmplxAdd_;

  static void cmplxAdd_ (void* a, void* b, int* len, MPI_Datatype * d) 
  {
    double* tmpB = (double*) b;
    double* tmpA = (double*) a;
    for (int i = 0; i < 2; i++) {	
      tmpB[i] = tmpA[i] + tmpB[i];
    }
  }

  inline void init (int* argc, char*** argv) 
  { MPI_Group MPI_SERVER_WORLD;
    
    assert (!initDone_);
    MPI_Init(argc, argv);
    
    MPI_Comm_group(MPI_COMM_WORLD, &MPI_SERVER_WORLD);
    
#ifdef HTABACKEND
    MPI_Group group;
    int clientrank = 0;
    
    MPI_Group_excl(MPI_SERVER_WORLD, 1, &clientrank, &group);
    
    MPI_Comm_create(MPI_COMM_WORLD, group, &comm_);
    
    MPI_Group_rank(group, &rank_);
    if(rank_ == MPI_UNDEFINED) {
      std::cerr << "HTA client is running server code! Aborting...\n" <<  std::flush;
      MPI_Abort(MPI_COMM_WORLD, 1);
    }
    
    MPI_Group_size(group, &nthreads_);
    
    MPI_Group_translate_ranks(MPI_SERVER_WORLD, 1, const_cast<int *>(&CommDevice::ServerTalker), group, &commRoot_);
    
    MPI_Group_free(&group);
#else
    MPI_Comm_dup(MPI_COMM_WORLD, &comm_);
    
    MPI_Group_rank(MPI_SERVER_WORLD, &rank_);
    MPI_Group_size(MPI_SERVER_WORLD, &nthreads_);
#endif
    
    MPI_Group_free(&MPI_SERVER_WORLD);
    
    MPI_Op_create(cmplxAdd_, 1, &mpiOpCmplxAdd_);
    
    initDone_ = true;
  }
  

  inline void sync () 
  {
    assert (initDone_);
    assert (mode_ == ASYNC);
    AbstractMPIExecutor::syncAll();
    mode_ = SYNC;
  }

  inline void async () 
  {
    assert (initDone_);
    assert (mode_ == SYNC);
    mode_ = ASYNC;
  }

  inline int mode ()
  {
    return mode_;
  }

  inline MPI_Comm comm()
  {
    return comm_;
  }

  inline void finalize () 
  {
    assert (initDone_);
    
    MPI_Comm_free(&comm_);
    
    initDone_= false;
    
    MPI_Finalize();
  }
  
  inline int myThread () 
  { 
    return rank_;
  }

  inline int nThreads () 
  {
    return nthreads_;
  }
  
  inline int root()
  {
    return commRoot_;
  }

  inline void barrier () 
  {
    assert (initDone_);
    HTA_DEBUG(1, "thread-" << myThread() << " of " << nThreads() << " before the barrier");
    //MPI_Barrier(MPI::comm()); 
    HTA_DEBUG(1, "thread-" << myThread() << " of " << nThreads() << " after the barrier");
  }

  template<typename T>
  MPI_Datatype type () 
  {
    assert (initDone_);   
    if (typeid(T) == typeid(double)) 
      return MPI_DOUBLE;
    
    if (typeid(T) == typeid(int)) 
      return MPI_INT;

    if (typeid(T) == typeid(char)) 
      return MPI_CHAR;

    if (typeid(T) == typeid(complex<double>)) {
      // TODO: we need a type-cache to handle this without a memory leak ...
      MPI_Datatype newType;
      MPI_Type_hvector(2, 1, sizeof(double), MPI_DOUBLE, &newType);
      
      MPI_Type_commit(&newType);
      return newType;
    }

    //BBF: Support everything
    MPI_Datatype newType;
    MPI_Type_vector(1, sizeof(T), sizeof(T), MPI_BYTE, &newType);
      
    MPI_Type_commit(&newType);
    return newType;

    assert (false); // current limitation
  }

  template <class T, int DIM>
  MPI_Datatype arrayType (const Tuple<DIM>& size, 
			  const Tuple<DIM>& linear_step,
			  const Order order = TILE)
  {
    assert (initDone_);
    
    Timers::start(2);
    MPI_Datatype old_type;
    MPI_Datatype new_type = type<T>();

    // DIM - 1 is the least significant dimension 
    for (int i = DIM - 1; i >= 0; i--) {
      // TODO: we need a type-cache to handle this without a memory leak ...
      old_type = new_type;
      MPI_Type_hvector (size[i], 1, linear_step[i] * sizeof(T), old_type, &new_type);	
      MPI_Type_commit (&new_type);
    }
    
    if (order == ROW) {
      old_type = new_type;
      MPI_Type_create_resized (old_type, 0, size[DIM-1] * sizeof(T), &new_type);
      MPI_Type_commit (&new_type);      
    }
    
    Timers::stop(2);
    return new_type;
  }

  template<typename T, typename OP>
  MPI_Op op()
  {
    assert (initDone_);
   
    if (typeid(plus<complex<double> >) == typeid(OP)) 
      return mpiOpCmplxAdd_;

    if (typeid(plus<T>) == typeid(OP)) 
      return MPI_SUM;
    
    if (typeid(multiplies<T>) == typeid(OP)) 
      return MPI_PROD;

    if (typeid(Operator::max<T>) == typeid(OP)) 
      return MPI_MAX;
    
    if (typeid(Operator::min<T>) == typeid(OP)) 
      return MPI_MIN;

    assert(false); // current limitation
  }

};

#endif /* __MPI_H__ */
