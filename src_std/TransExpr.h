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
 * Version: $Id: TransExpr.h,v 1.4 2007/09/24 07:36:45 fraguela Exp $
 * Authors: Ganesh Bikshandi, Christoph von Praun
 */

#ifndef  __TRANS_EXPR_H__
#define  __TRANS_EXPR_H__

#include <cassert>
#include <functional>
#include <iostream>

using namespace std;

/**  
 * Deferred Expression Evaluation Mechanism for 
 * Reduction Operation (reduce)
 */

#define TRANSPOSE 0
#define DTRANSPOSE  1

template<typename TRAIT, int TYPE>
class TransExpr {
  
public:
  
  /// Constructor for DTRANSPOSE operations
  TransExpr (const typename TRAIT::Type& arg1,
             const Tuple<TRAIT::dim>& trans_dims,
	     const bool in_place) : 
  arg1_ (arg1),
  trans_dims_ (trans_dims),
  permute_flag_(0), // not used
  in_place_(in_place) {}
  
  /// Constructor for TRANSPOSE operations, which are always are applied to 2D HTAs
  /// with permute_flag = Tuple<2>(1,0) so that was inlined
  TransExpr (const typename TRAIT::Type& arg1,
	     const unsigned& permute_flag,
             const bool in_place = false) : 
    arg1_ (arg1),
    trans_dims_(1, 0), //This is the value in all the transposes/ltranposes
    permute_flag_ (permute_flag),
    in_place_(in_place) {}
  
  ~TransExpr () {}
  
  void eval (typename TRAIT::Type& dst) const
  {
    eval_ (*dst.wrapped_);
  }
  

  void eval (typename TRAIT::TypeImpl& dst) const
  {
    eval_ (dst);
  }
  
  operator typename TRAIT::Type () const 
  {  
     typename TRAIT::Type dst = arg1_.clone();
     eval_ (*dst.wrapped_);
     return  dst;
  } 
private:

  /** @TODO transpose could also benefit from in_place_ flag */
  void eval_ (typename TRAIT::TypeImpl& dst) const
  { 
    if (TYPE == TRANSPOSE) 
      {   
	/*
        Tuple<TRAIT::dim> permVector;
        for (int i = 0; i < TRAIT::dim; ++i)
	  permVector[i] = i;   
	
        permVector = permVector.swap(1, 0);
	 */
        arg1_.wrapped_->actual_().copy(&trans_dims_, &dst, permute_flag_);
      } else if (TYPE == DTRANSPOSE) {
	arg1_.wrapped_->actual_().dpermute(trans_dims_, &dst, in_place_);
      }
  }
  
  const typename TRAIT::Type arg1_;
  const Tuple<TRAIT::dim> trans_dims_;
  const unsigned permute_flag_;
  const bool in_place_;
};

#endif
