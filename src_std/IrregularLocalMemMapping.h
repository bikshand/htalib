
#ifndef __IRREGULAR_LOCAL_MEM_MAPPING_H__
#define __IRREGULAR_LOCAL_MEM_MAPPING_H__

#include <cassert>
#include <vector>
#include "MemMapping.h"
#include "LeafMemMapping.h"
#include "Shape.h"
#include "Traits.h"
#include "Tuple.h"
#include "VecSeq.h"

using namespace std;
template <int DIM>
class IrregularLocalMemMapping : public MemMapping<DIM>
{
public:
  IrregularLocalMemMapping(MemMapping<DIM>** children,
			   const VecSeq<DIM>& partition,
			   int n_children,
			   const Order order,
			   int level, 
			   int offset,
			   int nlevels,
			   const typename Tuple<DIM>::Seq& dummy_tiling,
			   const Tuple<DIM>* linear_step = NULL) :
    
    MemMapping<DIM>(order, level, offset, nlevels, dummy_tiling, linear_step),
    leafPos_(Tuple<DIM>::zero),
    n_children_(n_children),
    partition_(partition)
  {
    children_ = children;
    /*    for(int i=0; i<n_children; i++){
      children_[i]->refCount_(1);
      }*/
  }



  /*
   * Simiar as the one in LocalMemMapping
   */
  IrregularLocalMemMapping(int level, 
			   int offset,
			   int nlevels,
			   int n_children,
			   const VecSeq<DIM> & partition, 
			   const typename Tuple<DIM>::Seq& dummy_tiling, //const Tuple<DIM>& leaf_size,
			   const Order order, 
			   const Tuple<DIM>* linear_step = NULL) :
    MemMapping<DIM> (order, level, offset, nlevels, dummy_tiling, linear_step), 
    leafPos_(Tuple<DIM>::zero),
    partition_(partition),
    n_children_(n_children)
  { 

    assert (level ==1);
    assert (n_children > 0);
    children_ = new MemMapping<DIM>* [n_children];
    HTA_DEBUG (2, "LocalMemMapping::<init> = " << *this);
    
    switch (order) {
    case TILE:
      initTiled_(offset);
      break;
    case ROW:
    case COL:
      initRowMajor_();
      break;
    default:
      assert(0);
    }
  }

  virtual ~IrregularLocalMemMapping(){

    /*    for( int i=0; i< n_children_; i++){
      MemMapping<DIM>* tmp = children_[i];
      if(tmp && tmp->refCount_(-1)==0){
	delete tmp;
	children_[i] = NULL;
      }
      }*/

    delete[] children_;
    children_ = NULL;
    
  }
  
  virtual MemMapping<DIM>* select (MemMapping<DIM>** children, const Tuple<DIM>& tiling) const
  {
    // this should not be called
    // JCB - BBF WANTS to call this.
    //assert(false);
    Shape<DIM> s = Shape<DIM>(tiling);
    return select(children, s);
    
    //return NULL;
  }


  virtual MemMapping<DIM>* select (MemMapping<DIM>** children, const Shape<DIM>& shape) const
  {
    VecSeq<DIM> tmp_partition;
    Tuple<DIM> leafsize=Tuple<DIM>::zero;

    for(int i=0; i<DIM; i++){
      int low = shape.low()[i];
      int high = shape.high()[i];
      int step = shape.step()[i];
      int low_idx =( low==0 )?0:partition_[i][low-1];

      leafsize[i]=partition_[i][high]- low_idx;
      for(int j= low; j<=high; j+= step){
	tmp_partition.pushback(i, partition_[i][j]- low_idx);
      }
    }
    //create dummy tiling
    typename Tuple<DIM>::Seq tiling;
    tiling[0]=leafsize;
    tiling[1]=Tuple<DIM>::one;

    int offset = children[0]->offset();
    int n_children = shape.card();
    return new IrregularLocalMemMapping(children, tmp_partition, n_children, this->order_, this->level_, offset, this->nlevels_, tiling, &this->linearStep_);
  }


  MemMapping<DIM>* clone () const
  {
    int offset = 0;
    return clone_helper(offset);
  }

  virtual MemMapping<DIM>* clone_helper (int offset) const
  {         
    MemMapping<DIM>** children = new MemMapping<DIM>* [n_children_];	
    int my_offset = offset;
    //initialize children - they follow the same order as the parent
    for (int i = 0; i < n_children_; i++) { 
      if (i > 0) 
	offset += children_[i-1]->linearCard();
      children[i] = children_[i]->clone_helper(offset);
      children[i] ->refCount_(1);                 
    }
    
    // create dummy tiling
    typename Tuple<DIM>::Seq tiling;
    tiling[0]=this->leafSize();
    tiling[1]=Tuple<DIM>::one;

    MemMapping<DIM>* ret = new IrregularLocalMemMapping<DIM> (children, partition_, n_children_, this->order_, this->level(), my_offset, this->level(), tiling);

    return ret;
  }
    
  virtual MemMapping<DIM>& operator[] (int idx) const
  {
    assert (this->level() > 0);
    assert (idx >= 0);
    assert (idx < n_children_);
    return *children_[idx];
  } 
  
  virtual MemMapping<DIM>* create (typename Tuple<DIM>::Seq& tiling, 
					 const Distribution<DIM>& dist) const 
  {
    //responsibility of Array 
    assert (false);
    return NULL;
  }
  
  /**
   * virtual constructor, creates a new distribution according to a specified tiling
   */
  virtual MemMapping<DIM>* create (typename Tuple<DIM>::Seq& tiling) const 
  {
    //responsibility of Array 
    assert (false);
    return NULL;
  }
  
  /**
   * @return the position that this array has within the 
   *         flattened overall array.
   */
  virtual const Tuple<DIM>& leafPos() const 
  {
    return leafPos_;
  }
 
  inline VecSeq<DIM>&  parVec()
  {
    return partition_;
  }


private:

 void initTiled_(int offset) 
  {
    Shape<DIM> s (this->partition_.size()); 
    int j = 0;
    typename Shape<DIM>::iterator end = s.end();
    
    // then initialize children - they follow the same order as the parent
    for (typename Shape<DIM>::iterator i = s.begin(); i != end; i++, j++) {
      Tuple<DIM> pos_cur_level = this->partition_.pos(*i);
      Tuple<DIM> leaf_size = this->partition_.leaf_size(*i);
      int ileaf = VectorOps<Tuple<DIM>,DIM>::selfProduct(leaf_size);
      int child_offset = offset + j * ileaf;
      MemMapping<DIM>* tmp = new LeafMemMapping<DIM> (child_offset, this->nlevels_, leaf_size, pos_cur_level); 
      //      tmp->refCount_(1); 
      children_[j] = tmp;
    }
  }


  void initRowMajor_() {

    Shape<DIM> s (this->partition_.size()); 
    int j = 0; 
    int child_offset;
    int level = this->level();
    Tuple<DIM> linear_step;
    typename Shape<DIM>::iterator end = s.end();

    assert(this->level()==1);
    for (typename Shape<DIM>::iterator i = s.begin(); i != end; i++, j++) {
      
      MemMapping<DIM>* tmp;
      Tuple<DIM> pos_cur_level;
   
      Tuple<DIM> leaf_size = partition_.leaf_size((*i));
      // deal with empty tile case
      int nelem = VectorOps<Tuple<DIM>,DIM>::selfProduct(leaf_size);
      if(nelem ==0){
	child_offset = 0;
	pos_cur_level = Tuple<DIM>::zero;
	linear_step = Tuple<DIM>::zero;
      }else{
	linear_step = this->linearStep_;
	pos_cur_level = partition_.pos(*i) ;
	child_offset = this->offset_ + VectorOps<Tuple<DIM>, DIM>::dotProduct(pos_cur_level - leafPos_, linear_step); 
      }
      tmp = new LeafMemMapping<DIM> (child_offset, this->nlevels_, leaf_size, pos_cur_level, &linear_step);
      //      tmp->refCount_(1); 
      children_[j] = tmp;
    }
  }


  virtual void print_(ostream& ost, int indent = 0) const 
  {
    ost << "IrregularLocalMemMapping<" << DIM << ">(" 
	<< "this=" << this
	<< " level=" << this->level() 
	<< " order=" << this->order() 
	<< " offset=" << this->offset() 
	<< " refCount="<<this->refCount_()
        << " partition= "<< partition_<< ")";
    ost<< endl;
    /*    for(int i=0; i< n_children_; i++){
      MemMapping<DIM>* tmp = children_[i];
      if(tmp){
	ost<<*tmp<<endl;
      }
    
      }*/
  }
private:
  /**
   * pointers to children_ in row-major order.
   */
  MemMapping<DIM>** children_;

  /* no. of children */
  int n_children_;

  Tuple<DIM> leafPos_;
  VecSeq<DIM> partition_;

};

#endif // __IRREGULAR_LOCAL_MEM_MAPPING_H__
