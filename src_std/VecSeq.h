#ifndef __VecSeq_H__
#define __VecSeq_H__

#include <cassert>
#include <iostream>
#include <Tuple.h>

#define PAR_SIZE 129

template<int DIM>
class VecSeq{
  template <int D> friend ostream& operator<<(ostream& ost, const VecSeq<D>& v);
public:
  inline explicit VecSeq ()
  {
    for(int i=0; i<DIM; i++){
      for(int j=0; j<PAR_SIZE; j++){
	vecArray_[i][j]=0;
      }
    }
    size_ = Tuple<DIM>::zero;
  }
  
  inline explicit VecSeq (const int * vecForAll, int size)
  {
    assert(size <= PAR_SIZE);
    for(int i=0; i<DIM; i++){
      for(int j=0; j< size; j++){
	vecArray_[i][j]=vecForAll[j];
      }
      size_[i]= size;
    }
  }

  /**
   * Copy constructor
   */
  inline VecSeq (const VecSeq<DIM>& v)
  {
    for(int i=0;i<DIM;i++){
      memcpy(vecArray_[i], v.vecArray_[i], v.size_[i]*sizeof(int));
      size_[i]=v.size_[i];
    }
  }

  inline const Tuple<DIM> size () const
  {
    return size_;
  }
  inline int pop( int dim )
  {
    size_[dim]--;
    int curr = size_[dim];
    int val=vecArray_[dim][curr];
    vecArray_[dim][curr]= 0;
    return val;
  }

  inline void pushback (int dim, int val)
  {
    int curr = size_[dim];
    vecArray_[dim][curr]=val;
    size_[dim]++;
  }
  
  inline const Tuple<DIM> leaf_size (const Tuple<DIM>& idx) const
  {
    Tuple<DIM> ret;
    for(int i=0; i<DIM; i++){
      assert(idx[i]<=size_[i]);
      int ipos = idx[i];
      if(ipos==0){
	ret[i]= vecArray_[i][ipos];
      }else{
	ret[i]= vecArray_[i][ipos]-vecArray_[i][ipos-1];
      }
    }
    return ret;
  }

  /** 
   *  Given a tuple of tile index, return the absolute 
   *  coordinate position in the array.
   */
  inline const Tuple<DIM> pos (Tuple<DIM> idx)
  {
    Tuple<DIM> ret;
    for(int i=0; i<DIM; i++){
      int j = idx[i];
      assert(j<=size_[i]);
      if(j==0){
	ret[i]=0;
      }else{
	ret[i]= vecArray_[i][j-1];
      }
    }
    return ret;
  }

  inline const int*  operator [] (int i) const 
  {
    return vecArray_[i];
  }

  /*  inline int*& operator[] (int i)
  {
    size_[i]++;
    int * ret = vecArray_[i];
    return ret;
    }*/
  
private:
  /**
   * The vecArray_ records the partition position for each dimension. 
   * The partition position of one tile is the position at end of that tile
   * For example, a 1x2 HTA with 3 elements in each tile have the partition
   * {3,6}. 
   * So n tiles in one dimension would have n partition positions.
   * Please also notice that the value of partition is a concept of size, not index.
   */
  int vecArray_[DIM][PAR_SIZE]; // can be extended to vector<vector<int>> later;
  Tuple<DIM> size_;

  /** forbid heap allocation */
  void* operator new(size_t size) throw () 
  { 
    assert (false); 
    return NULL; 
  }

  /**  forbid heap allocation */
  void operator delete(void* to_delete) 
  { 
    assert (false); 
  }


};

template <int DIM> 
ostream& operator<< (ostream& ost, const VecSeq<DIM>& v) 
{
  int i, j;
  for( i=0;i<DIM ;i++){
    ost << "(";
    for (j=0; j < v.size_[i]-1; j++){
      ost << v.vecArray_[i][j] << ", ";
    }
    ost << v.vecArray_[i][j] << "), ";
  }
  ost<<"size: "<<v.size_;
  return ost;
};

#endif//__VecSeq_H__
