/* Copyright (c) 2007 Basilio B. Fraguela. Universidade da Coruna */

#ifndef __UNARY_EXPR_H__
#define __UNARY_EXPR_H__

#include <cassert>

#include "BinExpr.h"

/* Mostly adapted from BinExpr.h */
template<typename OP, typename TRAIT>
class UnaryExpr {
public:

  UnaryExpr(const typename TRAIT::Type& arg, typename TRAIT::TypeImpl* dst = NULL)
  : arg_(arg), dst_(dst)
  {
    if (dst != NULL)
      dst->refCount_(1);
  }
  
  virtual ~UnaryExpr() 
  {
    if (dst_ && dst_->refCount_(-1) == 0) 
      delete dst_;
  }
  
  void eval (typename TRAIT::Type& dst) const
  {
    eval_(*dst.wrapped_);
  }

  template<typename OP2>
  void evalAndAccum (typename TRAIT::Type& dst,
		     OP2 acc) const
  {
    TRAIT::TypeImpl::mapAccum (OP2(), acc, *arg_.wrapped_, *dst.wrapped_);
  }

  template<typename OP2>
  void evalAndAccum (typename TRAIT::TypeImpl& dst,
		     OP2 acc) const
  {
    TRAIT::TypeImpl::mapAccum (OP2(), acc, *arg_.wrapped_, dst);
  }

  typename TRAIT::Type eval () const
  {
    if (dst_) {
      eval_(*dst_);
      return typename TRAIT::Type(*dst_);
    } else {
      return static_cast<typename TRAIT::Type> (*this);
    }
  }

  /**
  * Implicit conversion of a binary-op to an HTA
   */
  operator typename TRAIT::Type () const 
  {
    typename TRAIT::Type dst = arg_.clone();
    eval (dst);
    return dst;
  }

  // From here, copied shamelessly from BinExpr.h
  // operator+ --------------------------------------------------------------------
  
  typename TRAIT::Type operator+ (const typename TRAIT::TypeScalar& rhs) const
  {
    typename TRAIT::Type result = static_cast<typename TRAIT::Type>(*this);
    result += rhs;
    return result;
  }
  
  BinExpr<plus<typename TRAIT::TypeScalar>, TRAIT> operator+ (const typename TRAIT::Type& rhs) const
 {
  typename TRAIT::Type result = static_cast<typename TRAIT::Type>(*this);
   return BinExpr<plus<typename TRAIT::TypeScalar>, TRAIT> (result, rhs);
 }

// operator- --------------------------------------------------------------------

 typename TRAIT::Type operator- (const typename TRAIT::TypeScalar& rhs) const
 {
   typename TRAIT::Type result = static_cast<typename TRAIT::Type>(*this);
   result -= rhs;
   return result;
 }

 BinExpr<minus<typename TRAIT::TypeScalar>, TRAIT> operator- (const typename TRAIT::Type& rhs) const
 {
   typename TRAIT::Type result = static_cast<typename TRAIT::Type>(*this);
   return BinExpr<minus<typename TRAIT::TypeScalar>, TRAIT> (result, rhs);
 }


// operator* --------------------------------------------------------------------

 typename TRAIT::Type operator* (const typename TRAIT::TypeScalar& rhs) const
 {
   // materialize the expression, then multiply in place ...
   typename TRAIT::Type result = static_cast<typename TRAIT::Type>(*this);
   result *= rhs;
   return result;
 }

 BinExpr<multiplies<typename TRAIT::TypeScalar>, TRAIT> operator* (const typename TRAIT::Type& rhs) const
 {
   typename TRAIT::Type result = static_cast<typename TRAIT::Type>(*this);
   return BinExpr<multiplies<typename TRAIT::TypeScalar>, TRAIT> (result, rhs);
 }

// operator/ --------------------------------------------------------------------

 typename TRAIT::Type operator/ (const typename TRAIT::TypeScalar& rhs) const
 {
   typename TRAIT::Type result = static_cast<typename TRAIT::Type>(*this);
   result /= rhs;
   return result;
 }

 BinExpr<divides<typename TRAIT::TypeScalar>, TRAIT> operator/ (const typename TRAIT::Type& rhs) const
 {
   typename TRAIT::Type result = static_cast<typename TRAIT::Type>(*this);
   return BinExpr<divides<typename TRAIT::TypeScalar>, TRAIT> (result, rhs);
 }

private:

  void eval_ (typename TRAIT::TypeImpl& dst) const
  {
    TRAIT::TypeImpl::map(OP(), *arg_.wrapped_, dst);
  }

  const typename TRAIT::Type arg_;
  typename TRAIT::TypeImpl* dst_;
};

// From here, copied shamelessly from BinExpr.h

template<class OP, typename TRAIT> 
BinExpr<plus<typename TRAIT::TypeScalar>, TRAIT> operator+ (const typename TRAIT::TypeScalar& val, 
							    const UnaryExpr<OP, TRAIT>& unexpr)
{
  typename TRAIT::Type result = static_cast<typename TRAIT::Type>(unexpr);
  return BinExpr<plus<typename TRAIT::TypeScalar>, TRAIT> (val, result);
}

template<class OP, typename TRAIT> 
BinExpr<minus<typename TRAIT::TypeScalar>, TRAIT> operator- (const typename TRAIT::TypeScalar& val, 
							     const UnaryExpr<OP, TRAIT>& unexpr)
{
  typename TRAIT::Type result = static_cast<typename TRAIT::Type>(unexpr);
  return BinExpr<minus<typename TRAIT::TypeScalar>, TRAIT> (val, result);
}

template<class OP, typename TRAIT> 
BinExpr<multiplies<typename TRAIT::TypeScalar>, TRAIT> operator* (const typename TRAIT::TypeScalar& val, 
								  const UnaryExpr<OP, TRAIT>& unexpr)
{
  typename TRAIT::Type result = static_cast<typename TRAIT::Type>(unexpr);
  return BinExpr<multiplies<typename TRAIT::TypeScalar>, TRAIT> (val, result);
}

template<class OP, typename TRAIT> 
BinExpr<divides<typename TRAIT::TypeScalar>, TRAIT> operator/ (const typename TRAIT::TypeScalar& val, 
							       const UnaryExpr<OP, TRAIT>& unexpr)
{
  typename TRAIT::Type result = static_cast<typename TRAIT::Type>(unexpr);
  return BinExpr<divides<typename TRAIT::TypeScalar>, TRAIT> (val, result);
}

#endif
