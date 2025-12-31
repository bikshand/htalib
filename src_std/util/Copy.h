/** Copyright (c) 2007 Basilio B. Fraguela Universidade da Coruna 
  * Version: $Id: Copy.h,v 1.6 2007/10/15 08:58:18 fraguela Exp $
  */

#ifndef __COPY_H__
#define __COPY_H__

#include <cassert>
#include <cstring>
#include "Tuple.h"

template<typename T, int DIM>
struct CopyOps
{
  static void copyTileBuf(T * __restrict__ tile, T * __restrict__ buf, const Tuple<DIM>& size, const Tuple<DIM>& stride, bool toBuffer)
  {
    assert(false);
  }
  
  static void genericCopy(T *dst, const T *src, const Tuple<DIM>& size, 
			  const Tuple<DIM>& stride_dst, const Tuple<DIM>& stride_src, const Tuple<DIM>& perm)
  {
    genericCopy(dst, src, size, stride_dst.permute(perm), stride_src);
  }
  
  static void genericCopy(T *dst, const T *src, const Tuple<DIM>& size, 
			  const Tuple<DIM>& stride_dst, const Tuple<DIM>& stride_src)
  {
    assert(false);
  }

};

template<typename T>
struct CopyOps<T, 1>
{
  static void copyTileBuf(T * __restrict__ tile, T * __restrict__ buf, const Tuple<1>& size, const Tuple<1>& stride, bool toBuffer)
  {
    int length = size[0];
    int str = stride[0];
    
    if( (str == 1) && (length >= 32) ) { //Optimize sequential copy
      length *= sizeof(T);
      if(toBuffer)
        memcpy(static_cast<void *>(buf),  static_cast<const void *>(tile), length);
      else
        memcpy(static_cast<void *>(tile),  static_cast<const void *>(buf), length);
    } else {
      if(toBuffer)
        while(length--) {
          *buf++ = *tile;
          tile += str;
        }
      else
	while(length--) {
	  *tile = *buf++;
	  tile += str;
	}
    }
      
  }
  
  static void genericCopy(T *dst, const T *src, int size0, int stride_dst0, int stride_src0)
  {
    if( (size0 >= 32) && (stride_dst0 == 1) && (stride_src0 == 1) )
      memcpy(static_cast<void *>(dst),  static_cast<const void *>(src), size0 * sizeof(T));
    else
      for (int i = 0; i < size0; ++i)
	dst[i * stride_dst0] = src[i * stride_src0];
  }

  static void genericCopy(T *dst, const T *src, const Tuple<1>& size, 
			  const Tuple<1>& stride_dst, const Tuple<1>& stride_src)
  {
    genericCopy(dst, src, size[0], stride_dst[0], stride_src[0]);
  }
    
};

template<typename T>
struct CopyOps<T, 2>
{
  static void copyTileBuf(T * __restrict__ tile, T * __restrict__ buf, const Tuple<2>& size, const Tuple<2>& stride, bool toBuffer)
  {
    int size0 = size[0];
    int size1 = size[1];
    
    int str0 = stride[0];
    int str1 = stride[1];
    
    if(toBuffer)
      for (int i = 0; i < size0; ++i)
        for (int j = 0; j < size1; ++j)
          *buf++ = tile[i * str0 + j * str1];
    else
      for (int i = 0; i < size0; ++i)
        for (int j = 0; j < size1; ++j)
          tile[i * str0 + j * str1] = *buf++;
  }
  
  static void genericCopy(T *dst, const T *src, const Tuple<2>& size, 
			  const Tuple<2>& stride_dst, const Tuple<2>& stride_src)
  {
    int size0 = size[0];
    int size1 = size[1];
    
    int stride_dst0 = stride_dst[0];
    int stride_dst1 = stride_dst[1];
    
    int stride_src0 = stride_src[0];
    int stride_src1 = stride_src[1];
    
    for (int i = 0; i < size0; ++i)
      for (int j = 0; j < size1; ++j)
	dst[i * stride_dst0 + j * stride_dst1] = src[i * stride_src0 + j * stride_src1];
  }
  
};

template<typename T>
struct CopyOps<T, 3>
{
  static void copyTileBuf(T * __restrict__ tile, T * __restrict__ buf, const Tuple<3>& size, const Tuple<3>& stride, bool toBuffer)
  {
    int size0 = size[0];
    int size1 = size[1];
    int size2 = size[2];
    
    int str0 = stride[0];
    int str1 = stride[1];
    int str2 = stride[2];
    
    int nelems = size0 * size1 * size2;

    if( ((str2 < str1) && (str2 < str0)) || (nelems <=64) ) { /* str2 is the smallest stride */
      if(toBuffer)
	for (int i = 0; i < size0; ++i)
	  for (int j = 0; j < size1; ++j)
	    for (int k = 0; k < size2; ++k) 
	      *buf++ = tile[i * str0 + j * str1 + k * str2];
      else
	for (int i = 0; i < size0; ++i)
	  for (int j = 0; j < size1; ++j)
	    for (int k = 0; k < size2; ++k)
	      tile[i * str0 + j * str1 + k * str2] = *buf++;
    } 
    else if( (str0 < str1) && (str0 < str2) ) {               /* str0 is the smallest stride */
      if(toBuffer) {
	for (int j = 0; j < size1; ++j) {
	  for (int ii = 0; ii < size0; ii += 8) {
	    int limii = ((ii + 8) > size0) ? size0 : (ii + 8);
	    for (int kk = 0; kk < size2; kk += 8) {
	      int limkk = ((kk + 8) > size2) ? size2 : (kk + 8);
	      for(int i = ii; i < limii; ++i)
		for(int k = kk; k < limkk; ++k)
		  buf[i * size1 * size2 + j * size2 + k] = tile[i * str0 + j * str1 + k * str2];
	    }
	  }
	}
      } else {
	for (int j = 0; j < size1; ++j) {
	  for (int ii = 0; ii < size0; ii += 8) {
	    int limii = ((ii + 8) > size0) ? size0 : (ii + 8);
	    for (int kk = 0; kk < size2; kk += 8) {
	      int limkk = ((kk + 8) > size2) ? size2 : (kk + 8);
	      for(int i = ii; i < limii; ++i)
		for(int k = kk; k < limkk; ++k)
		  tile[i * str0 + j * str1 + k * str2] = buf[ i * size1 * size2 + j * size2 + k];
	    }
	  }
	}
      }
    } else {                                                 /* str1 is the smallest stride */
      if(toBuffer) {
	for (int i = 0; i < size0; ++i)
	  for (int jj = 0; jj < size1; jj += 8) {
	    int limjj = ((jj + 8) > size1) ? size1 : (jj + 8);
	    for (int kk = 0; kk < size2; kk += 8) {
	      int limkk = ((kk + 8) > size2) ? size2 : (kk + 8);
	      for (int j = jj; j < limjj; ++j)
		for(int k = kk; k < limkk; ++k)
		  buf[ i * size1 * size2 + j * size2 + k] = tile[i * str0 + j * str1 + k * str2];
	    }
	  }
      } else {
	for (int i = 0; i < size0; ++i)
	  for (int jj = 0; jj < size1; jj += 8) {
	    int limjj = ((jj + 8) > size1) ? size1 : (jj + 8);
	    for (int kk = 0; kk < size2; kk += 8) {
	      int limkk = ((kk + 8) > size2) ? size2 : (kk + 8);
	      for (int j = jj; j < limjj; ++j)
		for(int k = kk; k < limkk; ++k)
		  tile[i * str0 + j * str1 + k * str2] = buf[ i * size1 * size2 + j * size2 + k];
	    }
	  }
      }
    }

  }
  
  static void genericCopy(T *dst, const T *src, const Tuple<3>& size, 
			  const Tuple<3>& stride_dst, const Tuple<3>& stride_src)
  {
    int size0 = size[0];
    int size1 = size[1];
    int size2 = size[2];
    
    int stride_dst0 = stride_dst[0];
    int stride_dst1 = stride_dst[1];
    int stride_dst2 = stride_dst[2];
    
    int stride_src0 = stride_src[0];
    int stride_src1 = stride_src[1];
    int stride_src2 = stride_src[2];

    for (int i = 0; i < size0; ++i)
      for (int j = 0; j < size1; ++j)
	for (int k = 0; k < size2; ++k)
	  dst[i * stride_dst0 + j * stride_dst1 + k * stride_dst2] = src[i * stride_src0 + j * stride_src1 + k * stride_src2];
  }
  
};

template<typename T>
struct CopyOps<T, 4>
{
  static void copyTileBuf(T * __restrict__ tile, T * __restrict__ buf, const Tuple<4>& size, const Tuple<4>& stride, bool toBuffer)
  {
    int size0 = size[0];
    int size1 = size[1];
    int size2 = size[2];
    int size3 = size[3];
    
    int str0 = stride[0];
    int str1 = stride[1];
    int str2 = stride[2];
    int str3 = stride[3];
    
    if(toBuffer)
      for (int i = 0; i < size0; ++i)
        for (int j = 0; j < size1; ++j)
          for (int k = 0; k < size2; ++k)
            for (int m = 0; m < size3; ++m)
              *buf++ = tile[i * str0 + j * str1 + k * str2 + m * str3];
    else
      for (int i = 0; i < size0; ++i)
        for (int j = 0; j < size1; ++j)
          for (int k = 0; k < size2; ++k)
            for (int m = 0; m < size3; ++m)
              tile[i * str0 + j * str1 + k * str2 + m * str3] = *buf++;
  }
  
  static void genericCopy(T *dst, const T *src, const Tuple<4>& size, 
			  const Tuple<4>& stride_dst, const Tuple<4>& stride_src)
  {
    int size0 = size[0];
    int size1 = size[1];
    int size2 = size[2];
    int size3 = size[3];
    
    int stride_dst0 = stride_dst[0];
    int stride_dst1 = stride_dst[1];
    int stride_dst2 = stride_dst[2];
    int stride_dst3 = stride_dst[3];
    
    int stride_src0 = stride_src[0];
    int stride_src1 = stride_src[1];
    int stride_src2 = stride_src[2];
    int stride_src3 = stride_src[3];
    
    for (int i = 0; i < size0; ++i)
      for (int j = 0; j < size1; ++j)
	for (int k = 0; k < size2; ++k)
	  for (int m = 0; m < size3; ++m)
	    dst[i * stride_dst0 + j * stride_dst1 + k * stride_dst2 + m * stride_dst3] = src[i * stride_src0 + j * stride_src1 + k * stride_src2 + m * stride_src3];
  }
  
};

#endif
