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
 * Version: $Id: MPIReductionArray.h,v 1.4 2006/05/24 13:55:35 vonpraun Exp $
 * Authors: Ganesh Bikshandi, Christoph von Praun
 */

#ifndef __MPI_REDUCTION_ARRAY_H__ 
#define __MPI_REDUCTION_ARRAY_H__ 

#include <cassert>
#include <mpi.h>

#include "mpi/MPI.h"

using namespace std;

/**
 * All threads participate in this reduction
 */
template<typename T, typename OP>
class MPIReductionArray {
  
public:
  
  MPIReductionArray(int sz = 1) : 
    sz_(sz)
  {
    data_ = new T[sz];
    reset ();
  }
  
  ~MPIReductionArray() 
  {
    delete[] data_;
  }
  
  T reduce()
  {
    T ret = TypeHelper<T>::identityVal(OP());
    T* red_result = new T[sz_];
    MPI_Datatype mpi_type = MPI::type<T>();
    MPI_Op mpi_op = MPI::op<T, OP>();

    // all-reduce
    MPI::barrier();
    int status = MPI_Allreduce(data_, red_result, sz_, mpi_type, mpi_op, MPI_COMM_WORLD);
    assert (status == MPI_SUCCESS);
    
    // sum up locally
    OP op;
    for (int j = 0; j < sz_; ++j)
      ret = op(ret, red_result[j]);
    delete[] red_result;
    HTA_DEBUG(2, "MPIReductionArray::reduce - thread=" << MPI::myThread() << " ret=" << ret);
    return ret;
  }
  
  // local access
  void sample (T val, int idx = 0) 
  {
    assert (idx >= 0 && idx < sz_);
    T tmp = data_[idx];
    tmp = OP()(tmp, val);
    data_[idx] = tmp;
  }

  // local access
  void reset () 
  {
    T bottom = TypeHelper<T>::identityVal(OP());
    for (int i = 0; i < sz_; ++ i)
      data_[i] = bottom;
  }
  
private:
    
  T* data_;
  const int sz_;
};

#endif  /* __MPI_REDUCTION_ARRAY_H__ */
