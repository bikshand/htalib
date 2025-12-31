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
 * Version: $Id: UPCTrait.h,v 1.21 2006/10/23 11:41:37 fraguela Exp $
 * Authors: Ganesh Bikshandi, Christoph von Praun
 */

#ifndef __UPC_TRAIT_H__
#define __UPC_TRAIT_H__

#include <fstream>
#include <iostream>
#include <streambuf>

#include "Traits.h"

#ifdef HTALIB_INTEL_MKL
#include "IntelMKL.h"
#else
#include "MathKernel.h"
#endif

#include "util/IO.h"
#include "upc/UPC.h"
#include "upc/UPCAllocator.h"
#include "upc/UPCMemMapping.h"
#include "upc/UPCHelper.h"
#include "upc/HTADistImpl.h"
#include "upc/LeafHTADistImpl.h"
#include "util/Dummy.h"

// forward declarations
template<typename T, int DIM, int LEVEL, typename TRAIT> class HTA;
template<typename T, int DIM, int LEVEL, typename TRAIT> class HTA;

namespace Traits {

#if (HTA_TRAIT == HTA_TRAIT_UPC)
  void Default::barrier ()                     { UPC::barrier(); }

  int  Default::nPlaces ()                     { return UPC::nThreads(); }

  int  Default::myPlace ()                     { return UPC::myThread(); }

  int  Default::nullPlace ()                   { return UPC::nullThread; } 

  int  Default::rootPlace ()                   { return UPC::nullThread; }

  void Default::init (int argc, char** argv)   { UPC::barrier(); }

  std::ostream& Default::getStdout()  
  { 
    return std::cout; 
  }

  void Default::finalize ()                    { UPC::barrier(); }
#endif

  /* top level tiling with UPC communication, serial processing at lower tiles */
  template <typename T, int DIM, int LEVEL>
  struct UpcSerialDense : public Default
  {
    static const int                                                     dim = DIM;
    static const int                                                     level = LEVEL;
    static const int                                                     sparse = false;

    typedef UpcSerialDense<T, DIM, LEVEL>                                Trait;
    typedef UpcSerialDense<T, DIM, (LEVEL > 0) ? LEVEL-1 : 0>            TraitSubref;

    typedef Trait                                                        TraitSparse;       // not implemented but faked with dense
    typedef TraitSubref                                                  TraitSparseSubref; // not implemented but faked with dense
    typedef Dummy                                                        TypeSparseInternal;

    typedef Trait                                                        TraitDense;
    typedef TraitSubref                                                  TraitDenseSubref;
    typedef T*                                                           TypeDenseInternal;

    typedef HTA<T, DIM, LEVEL, Trait>                                    Type;
    typedef HTA<T, DIM, (LEVEL > 0) ? LEVEL-1 : 0, TraitSubref>          TypeTile;
    typedef T                                                            TypeScalar;
    typedef HTADistImpl<T, DIM, LEVEL, Trait>                            TypeImpl;
    typedef HTADistImpl<T, DIM, (LEVEL > 0) ? LEVEL-1 : 0, TraitSubref>  TypeTileImpl;
    typedef UPCAllocator<T>                                              TypeAllocator;
    typedef UPCHelper<Trait>                                             TypeHelper;

#ifdef HTA_INTEL_MKL
    typedef IntelMKL<T>                                              TypeMathKernel;
#else
    typedef MathKernel<T>                                            TypeMathKernel;
#endif
  };
}


#endif /* __UPC_TRAIT_H__ */

