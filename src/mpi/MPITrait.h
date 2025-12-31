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
 * Version: $Id: MPITrait.h,v 1.29.2.1 2007/03/16 19:14:04 jiaguo Exp $
 * Authors: Ganesh Bikshandi, Christoph von Praun
 */

#ifndef __MPI_TRAIT_H__
#define __MPI_TRAIT_H__

#include <fstream>
#include <iostream>
#include <streambuf>

#include "Traits.h"

#ifdef HTA_INTEL_MKL
#include "IntelMKL.h"
#else
#ifdef HTA_NAS_FT
#include "NasFT.h"
#else
#ifdef HTA_IBM_ESSL
#include "IbmESSL.h"
#else
#include "MathKernel.h"
#endif
#endif
#endif

#include "debug/Alloc.h"
#include "debug/Counters.h"
#include "debug/Timers.h"

#include "mpi/MPI.h"
#include "mpi/MPIMemMapping.h"
#include "mpi/MPIHelper.h"
#include "mpi/HTADistImpl.h"

//#include "mpi/LeafHTADistImpl.h"
#include "serial/LocalAllocator.h"

#include "sparse/HTASparseImpl.h"
//#include "sparse/LeafHTASparseImpl.h"
#include "sparse/SparseAllocator.h"
#include "sparse/SparseHelper.h"

#include "util/Finalizable.h"
#include "util/IO.h"

// Modified by JG
#include "serial/OLocalAllocator.h"
#include "mpi/HTAODistImpl.h"
// forward declarations

template <typename T, int DIM, typename TRAIT> class HTA;

namespace Traits {

#if (HTA_TRAIT == HTA_TRAIT_MPI)
  void Default::barrier ()                     { MPI::barrier(); }

  int  Default::nPlaces ()                     { return MPI::nThreads(); }

  inline int  Default::myPlace ()                     { return MPI::myThread(); }

  int  Default::nullPlace ()                   { return MPI::nullThread; } 
  
  int  Default::rootPlace ()                   { return (MPI::nThreads() > 1) ? MPI::nullThread : MPI::myThread(); } 
  
  void Default::sync()  { MPI::sync(); }
  
  void Default::async() { MPI::async(); }

  void Default::init (int argc, char** argv)   
  { 
    MPI::init(&argc, &argv);
    Counters::enable();
    MPI::barrier(); 
  }

  void Default::finalize ()                    
  { 
    Finalizable::finalizeAll();

    MPI::barrier();  

#ifdef HTA_DEBUG_TIME
    if (MPI::myThread() == 0)
      Timers::printAll();
#endif // HTA_DEBUG_TIME

#ifdef HTA_DEBUG_COUNT
    if (MPI::myThread() == 0)
      Counters::printAll();
#endif // HTA_DEBUG_COUNT

    int mythread = MPI::myThread();
    MPI::finalize(); 

#ifdef HTA_DEBUG_MEM
    if (mythread == 0)
	Alloc::undeleted();
#endif // HTA_DEBUG_MEM

  }
#endif

  // forward declaration
  template <typename T, int DIM> struct MPISerialSparse;

  // top level tiling with MPI communication, serial processing at lower tiles
  template <typename T, int DIM>
  struct MPISerialDense : public Default
  {
    static const int                                                     dim = DIM;
    //static const int                                                     level = LEVEL;
    static const int                                                     sparse = false;

    typedef MPISerialDense<T, DIM>                                       Trait;
    typedef MPISerialDense<T, DIM>                                       TraitSubref;
    typedef T*                                                           TypeInternal;


    typedef MPISerialSparse<T, DIM>                                      TraitSparse;
    typedef MPISerialSparse<T, DIM>                                      TraitSparseSubref;
    typedef CompSparseCol<T, DIM>                                        TypeSparseInternal;

    typedef Trait                                                        TraitDense;
    typedef TraitSubref                                                  TraitDenseSubref;
    typedef TypeInternal                                                 TypeDenseInternal;

    typedef HTA<T, DIM, Trait>                                           Type;
    typedef HTA<T, DIM, TraitSubref>                                     TypeTile;
    typedef T                                                            TypeScalar;
    typedef HTAODistImpl<T, DIM, Trait>                                   TypeImpl; // JG: modified
    typedef HTAODistImpl<T, DIM, TraitSubref>                             TypeTileImpl; //JG: modified
    typedef OLocalAllocator<T>                                           TypeAllocator;// JG: modified
    typedef MPIHelper<Trait>                                             TypeHelper;

#ifdef HTA_INTEL_MKL
    typedef IntelMKL<T>                                                  TypeMathKernel;
#else
#ifdef HTA_NAS_FT
    typedef NasFT<T>                                                     TypeMathKernel;
#else
#ifdef HTA_IBM_ESSL
    typedef IbmESSL<T>                                                   TypeMathKernel;
#else
    typedef MathKernel<T>                                                TypeMathKernel;
#endif
#endif
#endif
  };

  
  template <typename T, int DIM>
  struct MPISerialSparse : public Default
  {      
    static const int                                                       dim = DIM;
    //static const int                                                       level = LEVEL;
    static const bool                                                      sparse = true;

    typedef MPISerialSparse<T, DIM>                                        Trait;
    typedef MPISerialSparse<T, DIM>                                        TraitSubref;
    typedef CompSparseRow<T, DIM>                                          TypeInternal;

    typedef Trait                                                          TraitSparse;
    typedef TraitSubref                                                    TraitSparseSubref;   
    typedef TypeInternal                                                   TypeSparseInternal;

    typedef MPISerialDense<double, DIM>                                    TraitDense;
    typedef MPISerialDense<double, DIM>                                    TraitDenseSubref;
    typedef T*                                                             TypeDenseInternal;

    typedef HTA<T, DIM, Trait>                                             Type;
    typedef HTA<T, DIM, TraitSubref>                                       TypeTile;
    typedef T                                                              TypeScalar;
    typedef HTASparseImpl<T, DIM, Trait>                                   TypeImpl;
    typedef HTASparseImpl<T, DIM, TraitSubref>  TypeTileImpl;
    typedef SparseAllocator<T>                                             TypeAllocator;
    typedef SparseHelper<Trait>                                            TypeHelper;

#ifdef HTA_INTEL_MKL
    typedef IntelMKL<T>                                                    TypeMathKernel;
#else
#ifdef  HTA_NAS_FT
    typedef NasFT<T>                                                       TypeMathKernel;
#else
#ifdef HTA_IBM_ESSL
    typedef IbmESSL<T>                                                     TypeMathKernel;
#else
    typedef MathKernel<T>                                                  TypeMathKernel;
#endif
#endif
#endif

  };
}


#endif /* __MPI_TRAIT_H__ */

