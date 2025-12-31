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
 * Version: $Id: MPIExchangeArray.h,v 1.4 2006/06/05 22:34:43 bikshand Exp $
 * Authors: Ganesh Bikshandi, Christoph von Praun
 */

#ifndef __MPI_EXCHANGE_ARRAY_H__ 
#define __MPI_EXCHANGE_ARRAY_H__ 

#include <cassert>
#include "mpi/MPI.h"

using namespace std;

/**
 * All threads participate in this reduction
 */
template<typename T>
class MPIExchangeArray {
  
public:
  
  MPIExchangeArray() :
    valid_(false)
  {
    int nprocs = MPI::nThreads();
    data_ = new T[nprocs];
  }
  
  ~MPIExchangeArray() 
  {
    delete[] data_;
  }
  
  void set (const T& t) 
  {
    int proc = MPI::myThread();
    data_[proc] = t;
    valid_ = false;
    HTA_DEBUG(2, "MPIExchangeArray::set - thread=" << MPI::myThread() << " proc=" << proc);
  }
  
  T operator[](int i) const 
  {
    assert (valid_);
    assert (i >= 0 && i < MPI::nThreads());
    HTA_DEBUG(2, "MPIExchangeArray::get - thread=" << MPI::myThread() << " proc=" << i);
    return data_[i];
  }

  void exchange()
  {
    assert (!valid_);
    MPI::barrier(); 
    int nprocs = MPI::nThreads();
    MPI_Datatype mpi_type = MPI_BYTE;

    // each processor broadcasts its value
    for (int i = 0; i < nprocs; ++i) 
      MPI_Bcast(&data_[i], sizeof(T), mpi_type, i, MPI_COMM_WORLD);
    MPI::barrier();
    valid_ = true;
  }
  
 

private:  
  
  /* array of data from each processor */
  T* data_;

  /** flag that checks proper usage of this data structure */
  bool valid_;
};

#endif  /* __MPI_EXCHANGE_ARRAY_H__ */
