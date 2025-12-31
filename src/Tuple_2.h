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
 * Version: $Id: Tuple_2.h,v 1.16 2006/07/11 04:24:06 bikshand Exp $
 * Authors: Ganesh Bikshandi, Christoph von Praun
 */

#ifndef __TUPLE_2_H__
#define __TUPLE_2_H__

#include <cassert>
#include <iostream>

#include "Tuple.h"
#include "util/Sequence.h"

using namespace std;

/**
 * This is a template specialization of Tuple for DIM=2 
 */
template <>
class Tuple<2> {

  static const int  DIM = 2;
  
  template<int D>
  friend ostream& operator<< (ostream& ost, const Tuple<D>& t);

public:

  // support for ,-syntax and sequences 
  typedef Sequence<Tuple<DIM> > Seq;
  Seq operator,(const Tuple<DIM>& t) 
  {
    return Seq(*this, t);
  }

  inline explicit Tuple() : x(0), y(0) { }

   /**
   * @param values  array with index 0 being the most sgnificant dimension (row) 
   */
  inline explicit Tuple(const int* values) : x(values[0]), y(values[1]) { }
  /**
   * @param i row (most signifcant in row-major)
   * @param j column
   */
  inline explicit Tuple (const int i, const int j) : x(i), y(j) { } 
  
  /** 
   * Copy constructor 
   */
  inline Tuple(const Tuple<DIM>& t) : x(t.x), y(t.y) {}

  inline Tuple<DIM> operator+ (const Tuple<DIM>& other) const 
  {    
    return Tuple<DIM>(x + other.x, y + other.y);
  }

  inline void operator+= (const Tuple<DIM>& other)  
  {   
    x += other.x;
    y += other.y;
  }

  inline void operator-= (const Tuple<DIM>& other)  
  {   
    x -= other.x;
    y -= other.y;
  }

  inline Tuple<DIM> operator- (const Tuple<DIM>& other) const 
  {    
    return Tuple<DIM>(x - other.x, y - other.y);
  }

  inline Tuple<DIM> operator- () const
  {
    return Tuple<DIM> (-x, -y);
  } 

  inline Tuple<DIM> operator- (int d) const 
  {    
    return Tuple<DIM> (x - d, y - d);
  }

  inline Tuple<DIM> operator* (const Tuple<DIM>& other) const 
  {    
    return Tuple<DIM> (x * other.x, y * other.y);
  }

  inline Tuple<DIM> operator/ (const Tuple<DIM>& other) const 
  {    
    return Tuple<DIM> (x / other.x, y / other.y);
  }

  inline bool operator< (const Tuple<DIM>& other) const 
  {    
    if (x >= other.x)
      return false;
    return (y < other.y);
  }
  
  inline bool operator<= (const Tuple<DIM>& other) const 
  {    
    if (x > other.x)
      return false;
    return (y <= other.y);
  }

  inline bool operator> (const Tuple<DIM>& other) const 
  {    
    if (x <= other.x)
      return false;
    return (y > other.y);
  }

  inline bool operator>= (const Tuple<DIM>& other) const 
  {    
    if (x < other.x)
      return false;
    return (y >= other.y);
  }


  inline  bool operator== (const Tuple<DIM>& other) const 
  {
    return (&other == this) || (x == other.x && y == other.y);
  }

  inline  bool operator!= (const Tuple<DIM>& other) const 
  {
    return (x != other.x || y != other.y);
  }

  inline Tuple<DIM>& operator= (const Tuple<DIM> & other) 
  { 
    x = other.x;
    y = other.y;
    return *this;
  }

  inline const int operator[] (int i) const 
  { 
    assert (i >= 0 && i < DIM);
    return (i == 0) ? x : y;
  }
  
  inline int& operator[] (int i) 
  { 
    assert (i >= 0 && i < DIM);
    return (i == 0) ? x : y;
  }

  inline Tuple<DIM> operator% (const Tuple<DIM>& other) const 
  {
     return Tuple<DIM>(x % other.x, y % other.y);
  }

  Tuple<DIM> mask(int dim, int value = 0) const 
  {
    bool first = dim == 0;
    return Tuple<DIM>(first ? value : x, first ? y : value);
  }
  
  static Seq mask (const Seq& seq, int dim, int value = 0) 
  {
    Seq ret;
    for (int i = 0; i < seq.length(); ++i) 
      ret[i] = seq[i].mask(dim, value);
    return ret;
  }
  
  Tuple<DIM> permute (const Tuple<DIM>& perm) const
  {
    return Tuple<DIM>(operator[](perm[0]), 
		      operator[](perm[1]));
  }

  Tuple<DIM> swap (int i = 1, int j = 0) const
  {
    return Tuple<DIM>(y, x); 
  }

  static Seq permute (const Seq& seq, const Tuple<DIM>& perm, unsigned permute_mask = 0xFF) 
  {
    Seq ret;
    for (int i = 0; i < seq.length(); ++i) { 
      ret[i] = permute_mask & (1 << i) ?  seq[i].permute(perm) : seq[i];
    }
    return ret;
  }
  
 static Seq permute (const Seq& seq, const Seq& perm) 
  {
    Seq ret;
    for (int i = 0; i < perm.length(); ++i) 
      ret[i] = seq[i].permute(perm[i]);
    return ret;
  }
  
private:
  
  int x;
  
  /** least significant dimension */
  int y; 

  /** forbid heap allocation */
  void* operator new(size_t size) throw () 
  { 
    assert(false); return NULL; 
  }

  /**  forbid heap allocation */
  void operator delete(void* to_delete) 
  { 
    assert (false); 
  }

public:
  
  static const Tuple<DIM> zero;
  static const Tuple<DIM> one;
};

template <>
ostream& operator<< (ostream& ost, const Tuple<2>& t) 
{
  ost << "(" << t.x << ", " << t.y << ")";
  return ost;
};

const Tuple<2> Tuple<2>::one(1,1);

const Tuple<2> Tuple<2>::zero;

#endif /* end __TUPLE_2_H__*/
