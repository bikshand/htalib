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
 * Version: $Id: ShapeH.h,v 1.4.2.3 2007/05/30 16:06:22 jiaguo Exp $
 * Authors: Ganesh Bikshandi, Christoph von Praun
 */

#ifndef  __SHAPE_ARRAY_H__
#define  __SHAPE_ARRAY_H__

#include <cassert>
#include <iostream>

#include "Triplet.h"
#include "Tuple.h"
#include "debug/Tracing.h"
#include "util/Iterator.h"
#include "util/Sequence.h"
#include "util/VectorOps.h"
#include "Shape.h"

using namespace std;

template <int DIM> 
class ShapeH : public Shape<DIM>
{
  template <int D> 
  friend ostream& operator << (ostream& ost, const ShapeH<D>& s);

  
public:

  ShapeH ()
  {
    
  }
  
  ShapeH (const Tuple<DIM>& size) : shape_(size)
  {
    children_ = new Shape<DIM> [shape_.card()];
  }
  
  ShapeH (Shape<DIM>* children, const Shape<DIM>& shape) : children_(children), shape_(shape)  {}
  
  ShapeH (const ShapeH<DIM>& s) :
    children_ (s.children_),
    shape_ (s.shape_) 
  {}

  virtual ~ShapeH()
  {
    //cout << "This ... " << endl;
    delete [] children_;
  }

  virtual const Shape<DIM>& operator [] (const Tuple<DIM>& i) const
  {
    return children_[shape_.ord(i)];
  }

  virtual const Shape<DIM>& shapeAt (int i) const
  {
    return children_[i];
  }
  
  virtual ShapeH<DIM> operator [] (const Shape<DIM>& s) const
  {
    return ShapeH<DIM> (children_, Shape<DIM>(s.size()));
  }

  virtual const ShapeH<DIM>& operator= (const ShapeH<DIM>& s) 
  {
    children_ = new Shape<DIM> [s.shape_.card()];
    for (int i = 0; i < s.shape_.card(); i++)
      children_[i] = s.children_[i];    
    shape_ = s.shape_;

    return *this;
  }

  virtual const ShapeH<DIM>& operator= (const Shape<DIM>& s)
  {
    
    typename Shape<DIM>::iterator i = shape_.begin();
    typename Shape<DIM>::iterator end = shape_.end();
    
    //cout << shape_.card() << endl;
    
    int j = 0;
    
    for (; i != end; ++i)
      {
	children_[j] = s;
	j++;
      }
    
    return *this;
  }

  void  assign (const Shape<DIM>& s, Tuple<DIM> pos)
  {
    int idx = shape_.ord(pos);
    children_[idx] = s;
  }

   typename Triplet::Seq myshape() const 
  {
    typename Triplet::Seq range;
    for(int i=0; i<DIM; i++){
      range[i]=shape_[i];
    }
    return range;
  }
  
  virtual const ShapeH<DIM>* clone () const
  {
    //    Shape<DIM>* children = new Shape<DIM> [shape_.card()];
    //for (int i = 0; i < shape_.card(); i++)
      //children[i] = children_[i];

    //    return new ShapeH<DIM> (children, shape_);
    return this;
  }


  /** 
   *GBDEBUG: Does not work for all cases
   */
  inline ShapeH<DIM> intersect (const Shape<DIM>& s) const
  {
   //TO create the children field. It may be larger than actual 
    // because some of the tiles may not be indexed.
    Shape<DIM>* children = new Shape<DIM> [shape_.card()];
    typename Shape<DIM>::iterator i = shape_.begin();
    typename Shape<DIM>::iterator i_end = shape_.end();
    Tuple<DIM> ii;
    int k = 0;
    int real_k = 0;
    Tuple<DIM> start=Tuple<DIM>::zero;
    Tuple<DIM> end;
    Tuple<DIM> size;// = children_[0].size();
    // Change the calculation of start and end so that
    // it accumulates different shapes in different tiles 
    // instead of homogenous ones 
    Tuple<DIM> lows = s.lows();
    Tuple<DIM> highs = s.highs();
    typename Tuple<DIM>::Seq new_shape;
    for (; i != i_end; ++i, k++)
      {
	Tuple<DIM> filter = Tuple<DIM>::one;
	if(k!=0){
	  size = children_[k-1].size();
	  Tuple<DIM> delta = *i - ii;
	  for(int d = 0; d<DIM; d++){
	    if( delta[d]<0){
	      filter[d]=0;
	    }
	  }
	  start = start*filter + filter * delta *size;
	}
	end = start+ children_[k].size() -1;
	typename Triplet::Seq range;
	if(start<=highs && end >=lows){
	  if(real_k==0){
	    new_shape[0]=*i;
	  }
	  new_shape[1]=*i; //  to catch the last valid tile
	  for (int j = 0; j < DIM; j++)
	    {
	      int begin = children_[k].lows()[j];
	      begin += start[j] >= lows[j] ? 0 : lows[j] - start[j];
	      
	      int last =  children_[k].highs()[j];
	      last -= end[j] <= highs[j] ? 0 : end[j] - highs[j];
	      
	      range[j] = Triplet(begin, last);
	      
	    }  
	  children[real_k] = Shape<DIM> (range);
	  real_k++; //only the valid tiles will be put into children
	}
	ii = *i;
      }
    typename Triplet::Seq range0;
    for(int j=0; j<DIM; j++){
      range0[j]=Triplet(new_shape[0][j], new_shape[1][j]);
    }
    Shape<DIM> ns = Shape<DIM>(range0); 
    return ShapeH<DIM>(children, ns);
  }

  inline ShapeH<DIM> operator+ (const Tuple<DIM>& dir) const
  {
    Shape<DIM>* children = new Shape<DIM> [shape_.card()];
    for (int i = 0; i < shape_.card(); i++)
      children[i] = children_[i] + dir;

    return ShapeH<DIM> (children, shape_);
  }
  
  inline ShapeH<DIM> operator- (const Tuple<DIM>& dir) const
  {
    Shape<DIM>* children = new Shape<DIM> [shape_.card()];
    for (int i = 0; i < shape_.card(); i++)
      children[i] = children_[i] - dir;

    return  ShapeH<DIM> (children, shape_);
  }
  
  
private:
  
  Shape<DIM>* children_;
  
  Shape<DIM> shape_;
  
};


template <int D> 
ostream& operator << (ostream& ost, const ShapeH<D>& s)
{
  ost<< s.shape_<<endl;
  for (int i = 0; i < s.shape_.card(); ++i)
    ost << s.children_[i] << endl;
  return ost;
}

#endif
