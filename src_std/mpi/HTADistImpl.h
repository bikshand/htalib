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

/* Copyright (c) 2007 Basilio B. Fraguela. Universidade da Coruna */

/*
 * Version: $Id: HTADistImpl.h,v 1.126 2008/04/26 10:17:12 fraguela Exp $
 * Authors: Christoph von Praun
 */

#ifndef __HTA_DIST_IMPL_H__
#define __HTA_DIST_IMPL_H__

#include <cassert>
#include <iostream>
#include <functional>

//#include "Array.h"
#include "Maps.h"
#include "ConstDistribution.h"
#include "MemMapping.h"
#include "Shape.h"
#include "serial/HTAImpl.h"
#include "util/Iterator.h"
#include "util/TypeHelper.h"
#include "util/Copy.h"
#include "mpi/MPI.h"
#include "mpi/MPIReductionArray.h"
#include "mpi/MPIExchangeArray.h"
#include "mpi/MPIExecutor.h"
#include "HTACache.h"
#include "VecSeq.h"
#include "IrregularLocalMemMapping.h"

#define NONE -1

using namespace std;

/**
 * Distributed HTA implementation based on MPI.
 */
template<class T, int DIM, typename TRAIT>
class HTADistImpl : public HTAImpl<T, DIM, TRAIT>
{
  
private:
  typedef HTAImpl<T, DIM, TRAIT> base;
  static T dummyLocation_;
  bool deallocLeafData_;
 
public:
  
  /** 
   * Constructor.
   *
   * @param data   must be unaliased and heap allocated - the HTA object will take care of 
   *               de-allocating the memory
   */
  HTADistImpl (size_t level,
	       typename TRAIT::TypeTileImpl** data, 
	       const Shape<DIM>& s, 
	       const typename TRAIT::TypeAllocator& alloc, 
	       MemMapping<DIM>* mmap, 
	       int home) :
    HTAImpl<T, DIM, TRAIT>(level, data, s, alloc, mmap, home), 
    deallocLeafData_(false)
  {
  }
  virtual ~HTADistImpl() 
  {
    if (deallocLeafData_) {
      delete [] this->data_leaf_;
      this->data_leaf_ = NULL;
      this->deallocLeafData_ = false;
    }
  } 

  /**
   * Assignment operator pointwise copy of values of all tiles.
   */
  typename TRAIT::TypeImpl& operator= (const typename TRAIT::TypeImpl& rhs) 
  {
    if(this->isLeaf() || (this->memMapping__ && this->memMap().order() == ROW)){
    //if(this->isLeaf()){
      if (this->isLocal()) { 
	//assert(rhs.isAvailable_());
	HTAImpl<T, DIM, TRAIT>::operator=(rhs);
      } 
      return *this;   
    }
    else{      
      // resort to implementation in the superclass
      Array<T, DIM, TRAIT>::operator=(rhs);
      TRAIT::barrier();
      return this->actual_();
    }
  }
  
  typename TRAIT::TypeImpl& operator= (const T& rhs) 
  {
    //    if(this->isLeaf()){
    if (this->isLocal()) {
	// owner computes
	HTAImpl<T, DIM, TRAIT>::operator=(rhs);
      return *this;
    }
    else {
      // resort to implementation in the superclass
      Array<T, DIM, TRAIT>::map (Operator::cnst<T>(rhs), *this);
      TRAIT::barrier();
      return this->actual_();
    }
  }
  
  
  inline T* raw () const //__attribute__((always_inline))
  {
    if(this->isLeaf()){
      return this->data_leaf_;
    }
    else {
      return this->alloc_.get(this->memMap().offset());
    }
  }
  

  void mpiCollectExchangeMetaData_ (int dst_proc,
				    MPI_Datatype** stypes, 
				    MPI_Datatype** rtypes, 
				    T*** sdispls, T*** rdispls, 
				    int* s_num_messgs, int* r_num_messgs) const
  {
    // recurse into the tiles ...
    int num_tiles = this->shape().card();
    for (int i = 0; i < num_tiles; i++) 
      this->data_[i]->mpiCollectExchangeMetaData_(dst_proc, stypes, rtypes, sdispls, rdispls, s_num_messgs, r_num_messgs); 
  }

  /**
   * @param dst    distribution
   */
  void mpiIssueRequests (const Distribution<TRAIT::dim>& dst, Array<T, DIM, TRAIT>* target_arr = NULL) const
  {
    assert(this->level()>0);
    // recurse into the tiles ...
    int num_tiles = this->shape().card();
    for (int i = 0; i < num_tiles; i++){
      this->data_[i]->mpiIssueRequests_(dst[i], target_arr ? target_arr->tileAt(i) : NULL);
      //this->data_[i]->mpiIssueRequests_(target_arr->tileAt(i)->home(), target_arr ? target_arr->tileAt(i) : NULL);
    }
  }

 protected:
  void mpiIssueRequests_leaf_ (int peer, Array<T, DIM, TRAIT>* target_arr = NULL) const 
  {
    bool peer_is_local =  MPI::myThread() == peer;
    bool this_is_local = this->isLocal();
    bool cont = this->memMap().isContiguous();
    T* addr;
    
    if (this_is_local && !peer_is_local) {
      // this processor is the sender
      const Tuple<DIM>& step = this->memMap().linearStep();
      const Tuple<DIM>& size = this->shape().size();
      cont = this->memMap().isContiguous();
      addr = this->raw();
      MPIExecutor<T, DIM>::post(SEND, peer, addr, size, step, cont);
    } else if (! this_is_local && peer_is_local) {
      // this processor is the receiver
      if (target_arr == NULL) {
	// receive in the shadow of this at the target processor ...
	// cast-away const to initialize the receive buffer
	typename TRAIT::TypeImpl* this_non_const = const_cast<typename TRAIT::TypeImpl*>(this);
	int linear_size = this->memMap().linearCard();
	const Tuple<DIM>& step = this->memMap().linearStep();
	const Tuple<DIM>& size = this->shape().size();
	cont = this->memMap().isContiguous();
	
	// get recv buffer
	if (this->data_leaf_ == NULL) {
	  // allocate new buffer
	  addr = new typename TRAIT::TypeScalar[linear_size]; 
	  this_non_const->deallocLeafData_ = true;
	  this_non_const->data_leaf_ = addr;
	} else 
	  addr = this->data_leaf_;
	
	MPIExecutor<T, DIM>::post(RECEIVE, this->home(), addr, size, step, cont); 
	assert (this->isAvailable_()); 
      } else if (target_arr->isLocal()) {
	//directly deposit into the target 
	//cout << "Here 2 "  << MPI::myThread() << " " << peer << " " << peer_is_local << " " << this_is_local << endl;
	assert (target_arr->isLocal());
	const Tuple<DIM>& step = target_arr->memMap().linearStep();
	const Tuple<DIM>& size = target_arr->shape().size();
	cont = target_arr->memMap().isContiguous();
	addr = target_arr->raw();
	assert (addr != NULL);
	MPIExecutor<T, DIM>::post(RECEIVE, this->home(), addr, size, step, cont);
      }
    } else if (this_is_local && peer_is_local) {
       // do a local copy if necessary
      if (target_arr)
	*target_arr = *this;
    } // else, some other processor takes care of it ...
  }

  /**
   * @param dst    id of the communication peer
   */
 public:
 
 template <typename OP>
  void mapReduceHTA (OP& mr_op)
  { 
    if(this->isLeaf()) {
      mapReduce_leaf_(mr_op);
    }
    else {
      assert (this->level() > 0);
      //assert (this->isLocal());
      
      typename Shape<DIM>::iterator i = this->shape().begin();
      typename Shape<DIM>::iterator end = this->shape().end();
      for ( ; i != end; i++) {
	Tuple<DIM> t = *i;
	typename TRAIT::TypeTileImpl* tile = this->tileAt(t);
	//I hope the compiler will peform dead code elimination 
	//if mr_op.init() is empty. 
	
	if (!tile->isLocal()) continue;
	
	if (mr_op.level() == this->level())
	  { 
	    //cout << this->memMap().leafPos() << " " << this->shape().size() << " " << pos << endl;
	    Tuple<DIM> pos;
	    switch (mr_op.keyType()) {	      
	    case Operator::MR_TUPLE:
	      pos = this->shape().size() * mr_op.context_.position_;
	      mr_op.map_hta_tuple_intl (t + pos, *tile);	
	      break;
	    case Operator::MR_NONE:
	      mr_op.map_hta_none_intl (*tile);	
	      break;      
	    default:
	      assert (false);
	    }
	  } else {
	    MapContext<T, DIM> context (t, this, tile);
	    mr_op.init(context); 
	    tile->mapReduceHTA(mr_op); // recurse
	  }
      }
    }
    
    if (this->isDistributed() && mr_op.doReduce()) {
      // then communicate and reduce globally
      MPIExchangeArray<typename OP::XData> ea;
      ea.set(mr_op.result());
      ea.exchange();
      for (int i = 0; i < TRAIT::nPlaces(); ++i) {
	if (i != TRAIT::myPlace()) 
	  mr_op.reduce(ea[i]); 
      }
    }    
  }

  void mpiIssueRequests_ (int peer, Array<T, DIM, TRAIT>* target_arr = NULL) const
  {
    if(this->isLeaf()){
      mpiIssueRequests_leaf_(peer,target_arr);
    }
    else{
      assert (!this->isDistributed());    
      // recurse into the tiles ...
      int num_tiles = this->shape().card();
      for (int i = 0; i < num_tiles; i++) {
	this->data_[i]->mpiIssueRequests_(peer, target_arr ? target_arr->tileAt(i) : NULL);
      }
    }
  }

  void communicate_leaf_ (const Distribution<DIM>& target_dist, Array<T, DIM, TRAIT>* target_arr)  const
  {
    // this could be a broadcast, but we currently only implement point-to-point
    int sender = this->home();
    const ConstDistribution <DIM>* tmp = dynamic_cast<const ConstDistribution <DIM>*>(&target_dist);
    assert (tmp);
    int receiver = tmp->place();
    assert (sender >= 0 && sender < MPI::nThreads());
    assert (receiver >= 0 && receiver < MPI::nThreads());

    // data is on the same node, no communication, but possibly copy
    if (sender == receiver) {
      if (target_arr != NULL)
	*target_arr = *this;
    } else {
      // yes, data needs to be communicated
      this->mpiIssueRequests_(receiver, target_arr);
      //MPI::sync();
    } 
  }

  inline void communicate_ (const Distribution<DIM>& target_dist, 
			    Array<T, DIM, TRAIT>* target_arr = NULL) const
  {
    if(this->isLeaf()){
      communicate_leaf_(target_dist, target_arr);
    }
    else {
      if (this->dist() != target_dist) {
	Timers::start(1);
	// MPIExecutor<typename TRAIT::TypeScalar, TRAIT::dim>::async();
	this->mpiIssueRequests (target_dist, target_arr);
	// MPIExecutor<typename TRAIT::TypeScalar, TRAIT::dim>::sync();
	Timers::stop(1);
      } else {
	// we might have to do a copy ...
	if (target_arr)
	  target_arr->actual_() = *this;
      }
    }
  }

  template <typename T2, typename TRAIT2>
  void communicate_leaf_ (Array<T2, DIM, TRAIT2>& target) const
  {
    int sender = this->home();
    int receiver = target.home();
    assert (sender == receiver); 
    // the case where real communication should occur is not implemented
  } 

  template <typename T2, typename TRAIT2>
  inline void communicate_ (Array<T2, DIM, TRAIT2>& target) const
  {
    if(this->isLeaf()){
      communicate_leaf_(target);
    }
    else {
      assert (false); // not yet implemented
    }
  } 

  inline void invalidate_leaf_ () const
  {
    if (!this->isLocal() && this->data_leaf_ && MPI::mode() == MPI::SYNC) {
      typename TRAIT::TypeImpl* this_non_const = const_cast<typename TRAIT::TypeImpl*>(this);
      delete [] this->data_leaf_;
      this_non_const->data_leaf_ = NULL;
      this_non_const->deallocLeafData_ = false;
    } 
  }

  inline void invalidate_ () const
  {
    if(this->isLeaf()){
      invalidate_leaf_();
    }
    else{
      //if (!MPIExecutor<T, DIM>::isAsync()) {
	// recurse into the tiles ...
	int num_tiles = this->shape().card();
	for (int i = 0; i < num_tiles; i++) 
	  this->data_[i]->invalidate_();
	//}
    }
  }


/*
 * BBF: scalarAt_leaf_ was commented out this way.
 *
 * //  inline T& scalarAt_leaf_ (const Tuple<DIM>& t) const 
 * //   {
 *
 * //     //GBDEBUG: Don't know the significance of this test
 * //     //but isLocal() occupies a major chunk of exec time for
 * //     //large programs like LU
 *
 * //     //    if (!this->isLocal()) {
 * //     // HTA_WARN(2, "LeafHTADistImpl::scalarAt - tile not local avail=" << this->isAvailable_());
 * //     // assert (this->isAvailable_());
 * //     //}  
 * 
 * //     assert (this->isAvailable_());
 * //     return HTAImpl<T, DIM, TRAIT>::scalarAt_leaf_ (t);
 * //   }
 *
 * Specialized version, mostly moved from scalarAt, ONLY for cases in which broadcast is needed
 * (see scalarAt(const Tuple<DIM>& t)). Default scalarAt_leaf_ must be HTAImpl::scalarAt_leaf_
 */
  inline T& Bcast_scalarAt_leaf_ (const Tuple<DIM>& t) const
  { assert (this->level() == 0);
    //HTA_DEBUG(2, "Bcast_scalarAt_leaf_: " << this->shape() << " AND " << t);
    assert (this->shape().contains(t)); // bounds check;
  
    T& ret = this->isLocal() ? base::scalarAt_leaf_(t) : dummyLocation_;

    if( TRAIT::Default::nPlaces() > 1 )
      MPI_Bcast (&ret, 1, MPI::type<T>(), this->home(), MPI::comm());

    return ret;
  }

  inline typename TRAIT::TypeImpl* scalarAt (const Shape<DIM>& s) const 
  {
    return base::scalarAt(s);
  }


  inline T& scalarAt (const Tuple<DIM>& t) const
  {
    if(this->isLeaf()){
      return scalarAt_leaf_(t);
    }
    else {
      assert (this->level() > 0);
      assert (this->shape().low() == Tuple<DIM>::zero);
      assert (this->shape().step() == Tuple<DIM>::one);
      Order ord = this->memMap().order();
      
      switch (ord) {
      case DIST:
      case TILE: {
	//GB: this is a method-invariant computation move this to ctor
	Tuple<DIM> linear_size_scalarAt = this->memMap().leafSize();
	
	Tuple<DIM> tile_idx, rest_idx;
	for (int i = 0; i < DIM; ++i) {
	  //GB: this is a method-invariant computation move this to ctor (unless the compiler can do it itself!)
	  int size = linear_size_scalarAt [i]/this->shape().size()[i];

	  tile_idx[i]= t[i] / size;
	  rest_idx[i]= t[i] % size;
	}

	// then call scalarAt recursively on that tile
	HTA_DEBUG (2, "HTAImpl::scalarAt t=" << t << "falls into tile " << tile_idx);
	//typename TRAIT::TypeTileImpl* tile = tileAt(tile_idx);
	//return tile->scalarAt(rest_idx);

	/*
	// determine the tile where t falls in
	Tuple<DIM> linear_size_scalarAt = this->memMap().leafSize();
	Tuple<DIM> tile_idx;
	for (int i = 0; i < DIM; ++ i) {
	  double rel_pos_dim = (double) t[i] / (double) linear_size_scalarAt [i];
	  tile_idx[i] = (int) (rel_pos_dim * this->shape().size()[i]);
	}
	*/

	// then call scalarAt recursively on that tile
	typename TRAIT::TypeTileImpl* tile = tileAt(tile_idx);

	/* BBF HTA_DEBUG (2, "HTAImpl::scalarAt local=" << (tile->isLocal()) << " lpos=" <<  tile->memMap().leafPos() );
	 * I found that if I had h{2,2}(3,3) then h2=h{:,2} and s = h2(0,0) it finds correctly that
	 * s is to be read from tile 0 of h2, but then this tile->memMap().leafPos() = [0 3],
	 * that is, it is in the global space of the original h, thus for the code above to run
	 * correctly I modify
	 * T& ret = tile->isLocal() ?  tile->scalarAt(t - tile->memMap().leafPos()) : dummyLocation_;
	 * to:
	 * T& ret = tile->isLocal() ?  tile->scalarAt((t + this->tileAt(0)->memMap().leafPos()) - tile->memMap().leafPos()) : dummyLocation_;
	 */

	/* BBF2: The code above and the broadcast below are not longer needed once scalarAt_leaf_ exists
	 * if (this->home() == -1)	 
	 * {
	 *  MPI_Bcast (&ret, 1, MPI::type<T>(), tile->home(), MPI::comm());
	 *  }
	 * return ret;
	 */

	//BBF3 This does not work if >1 level tiling; so back to previous version
        //      till I remember whether it had any problem
        //return tile->Bcast_scalarAt_leaf_((t + this->tileAt(0)->memMap().leafPos()) - tile->memMap().leafPos());

	T& ret = tile->isLocal() ?  tile->scalarAt((t + this->tileAt(0)->memMap().leafPos()) - tile->memMap().leafPos()) : dummyLocation_;

	if (this->home() == -1)
	  MPI_Bcast (&ret, 1, MPI::type<T>(), tile->home(), MPI::comm());

	return ret;
      }
      case ROW: 
      case COL: 
      default: {
	assert (!this->isDistributed());
	assert (ord == ROW); 
	
	Tuple<DIM> linear_size_scalarAt = this->memMap().leafSize();
	assert (t >= Tuple<DIM>::zero && t < linear_size_scalarAt); // bounds check
	T* data = this->raw();
	Tuple<DIM> linear_step_scalarAt = this->memMap().linearStep();
	int off =	VectorOps<Tuple<DIM>, DIM>::dotProduct (t, linear_step_scalarAt);
	return data[off];
      }
      }
    }
  }

  inline T& scalarAt (const int& i) const
  {
    return HTAImpl<T, DIM, TRAIT>::scalarAt_ (i);
  }


  /*
   * JCB dpart
   */
  inline void addPartition(const Tuple<DIM>& target, const Tuple<DIM>& partition) 
    {
      // only allow HTAs of lvl 1 or 0
      assert(this->level() <= 1);
      // only allow ROW or COL major layout
      assert(this->memMapping__->order()== ROW || this->memMapping__->order()==COL);
      
      
      /* 
       * First change the shape
       * - deal with the partition which omit certain dimensions
       *   by specifying NONE in those dimensions.
       */
      Tuple<DIM> tmp=Tuple<DIM>::one;
      for(int i=0;i<DIM;i++){
	if(partition[i]== NONE){ 
	  tmp[i]=0;
	}
      }
      Shape<DIM> s = (this->level_== 1) ? 
	this->shape() : 
	Shape<DIM>(Tuple<DIM>::one);

      Shape<DIM> newS(s.size()+tmp);

      //Second change the memMapping
      VecSeq<DIM> par_vec;
      Tuple<DIM> sz = newS.size();
      Tuple<DIM> leafSize = this->memMapping__->leafSize();
      Order ord = this->memMapping__->order();

      if(this->isHomogeneous_()){ // generate the partition vector
	Tuple<DIM> tsz = leafSize/s.size();
	for(int i =0; i<DIM; i++ ){
	  int acc = 0;
	  int targetPos = target[i];
	  int offset = partition[i];
	  for(int j=0; j<sz[i]; j++){ // n tiles need n partition
	    if(j != targetPos|| offset ==NONE){
	      acc+=tsz[i];
	      par_vec.pushback(i, acc);

	    }else{
	      if(offset>=0){
		par_vec.pushback(i, offset+acc);
		assert(offset<=tsz[i]);
	      }else{
		int val = par_vec.pop(i);
		assert(tsz[i] > -offset);
		par_vec.pushback(i, offset+val);
		par_vec.pushback(i, val);
	      }
	    }
	  }
	}
      } else {
	IrregularLocalMemMapping<DIM> * tmpMem = static_cast<IrregularLocalMemMapping<DIM>*>(this->memMapping__);
	VecSeq<DIM> old_par = tmpMem->parVec();
	for(int i=0; i<DIM; i++){
	  int old_j=0;
	  int acc = 0;
	  int targetPos = target[i];
	  int offset = partition[i];
	  for(int j=0;j<sz[i];j++){
	    if(j!=targetPos || offset ==NONE ){
	      acc = old_par[i][old_j];
	      par_vec.pushback(i,acc);
	      old_j++;
	    }else{
	      if(offset>=0){
		par_vec.pushback(i, offset+ acc);
	      }else{
		int val = par_vec.pop(i);
		assert(val > -offset);
		par_vec.pushback(i, offset+val);
		par_vec.pushback(i, val);
	      }		
	    }
	  }
	}
      }
      updatePartition(newS, par_vec, ord, leafSize);
    }

  /**
   *  remove partition from current level.
   *  input: current partition number in each dimension. partition starts from 1 
   *          and the boudary is not counted as partition.
   */

  inline void rmPartition(const Tuple<DIM>& target) 
  {
    
    // only work on lvl 1 HTAs
    assert(this->level()==1);
    assert(this->memMapping__->order() == ROW);

    /* 
     * First change the shape
     * - deal with the partition which omit certain dimensions
     *   by specifying -1 in those dimensions.
     */
    Tuple<DIM> tmp=Tuple<DIM>::one;
    for(int i=0;i<DIM;i++){
      if(target[i]== -1){ 
	tmp[i]=0;
      }
    }
    Shape<DIM> s (this->shape());

    Shape<DIM> newS(s.size()- tmp);

    //Second change the memMapping
    VecSeq<DIM> par_vec;
    Tuple<DIM> sz = newS.size();
    Tuple<DIM> leafSize = this->memMapping__->leafSize();
    Order ord = this->memMapping__->order();

    if(this->isHomogeneous_()){ // generate the partition vector
      Tuple<DIM> tsz = leafSize/s.size();
      for(int i =0; i<DIM; i++ ){
	assert(target[i]>0 && target[i]<=sz[i]);
	int acc = 0;
	for(int j=0; j<sz[i]; j++){ // n tiles need n partition
	  if(j != target[i]-1){
	    acc+=tsz[i];
	  }else{
	    acc+=2*tsz[i];
	  }
	  par_vec.pushback(i, acc);
	}
      }
    } else {
      IrregularLocalMemMapping<DIM> * tmpMem = static_cast<IrregularLocalMemMapping<DIM>*>(this->memMapping__);
      VecSeq<DIM> old_par = tmpMem->parVec();
      for(int i=0; i<DIM; i++){
	assert(target[i]>0 && target[i]<=sz[i]);
	int old_j=0;
	int acc = 0;
	for(int j=0;j<sz[i];j++){
	  if(j==target[i]-1){
	    old_j++;
	  }
	  acc = old_par[i][old_j];
	  old_j++;
	  par_vec.pushback(i,acc);
	}
      }
    }
    
    updatePartition(newS, par_vec, ord, leafSize);
    
  }


private:

  inline void updatePartition (const Shape<DIM>& newS, const VecSeq<DIM>& par_vec, const Order ord, Tuple<DIM>& leafSize) {
    int newLen = newS.card();   
    //delete memMapping and data_ first 
    
    if(!this->isLeaf()){ // old is_leaf_

      for(int i=0; i< this->shape_.card(); i++){ // old shape
	typename TRAIT::TypeTileImpl* tile = this->data_[i];
	if(tile && tile->refCount_(-1)==0){
	  delete tile;
	}
      }
      delete [] this->data_;
    }
    int refcount = this->memMapping__->refCount_();
    int offset = this->memMapping__->offset();
    Tuple<DIM> linearstep = this->memMapping__->linearStep();
    // update shape and level
    if(this->level_ ==0){ // addPartition for  leafHTA
      this->level_=this->level_+1;
      this->is_leaf_=false;
      this->shape_=newS;
      this->numTiles_ = newLen;
    }else{ 
      if( newLen == 1){ // rmPartition for one tile one-level HTA
	this->shape_=Shape<DIM>(leafSize);
	this->level_= 0;
	this->is_leaf_=true;
	this->numTiles_ = 0;
      }else{ // always one level HTA
	this->shape_=newS;
	this->numTiles_ = newLen; // JCB added
      }
    }

    if (this->memMapping__->refCount_(-1)==0) {
      delete this->memMapping__;
    }

    // create new memMapping
    this->memMapping__= TRAIT::TypeHelper::igetMemMapping_(ord, par_vec, offset, this->level_, 0, newLen, leafSize, &linearstep);
    this->memMapping__->refCount_(refcount);

    // create new data_
    if(!this->is_leaf_){ // one level HTA
      this->data_ = new typename TRAIT::TypeTileImpl*[(int)newLen];
      if (this->localTiles_) delete this->localTiles_;
      this->localTiles_ = new int [newLen];
      for(int i=0; i<newLen; i++){
	Tuple<DIM> leafSz = par_vec.leaf_size(newS.coord(i));
	Shape<DIM> leafShape(leafSz);
	this->data_[i]=new typename TRAIT::TypeImpl(0, NULL, leafShape, this->alloc_, &(*this->memMapping__)[i], this->home());
	this->data_[i]->refCount_(1);
	//	this->data_[i]->home_ = this->home();
	this->localTiles_[i] = i;
      }
      
      this->data_leaf_=NULL;

    }else if(this->is_leaf_){ // leaf HTA
      this->data_leaf_ = this->alloc_.get(this->memMapping__->offset());
      this->data_= NULL;
    }else{
      assert(false);
    }
  }

 public:

 
  /** Scan : works only for 1D HTA
   *  works only for 1-1 mapping of tiles to processors
   */
  void scan (int oplevel,
	     Array<T, DIM,TRAIT>& output) const
  {
    if(this->isLeaf()){
      scan_leaf_(output);
    }
    else {
      //current limitation
      assert (DIM == 1 || this->shape().size()[0] == 1 || this->shape().size()[1] == 1);
      assert (this->level() == 1); //current limitation
      assert (oplevel <= this->level());
      if (oplevel != this->level()) {
	for (int j=0 ; j < this->numTiles_; j++) {
	  int i = this->localTiles_[j];   
	  typename TRAIT::TypeTileImpl* tile = this->tileAt(i);
	  tile->scan(oplevel, *(output.tileAt(i)));
	}
      }
      else {	 	 
	T* sbuf;
	T val; 
	int m;
	int i;
	MPI_Status st;

	assert (this->shape().card() == Traits::Default::nPlaces());

	for (i = 0; i < this->shape().card(); ++i) {
	  if (output.tileAt(i)->Array<T, DIM, TRAIT>::isLocal()) {	  
	    T* val = output.tileAt(i)->raw() + m -1;
	    T result = 0;
	    MPI_Scan (val, &result, 1, MPI::type<T>(), MPI_SUM, MPI::comm());
	    cout << "result " << result << endl;
	    map(binder2nd<plus<T> >(plus<T>(), result), *output.tileAt(i), *output.tileAt(i));
	    break;
	  }
	}
      }  
    }  
  }

 
  //-------------------------------------------
  //    map operations on leaves
  //-------------------------------------------




  // nullary map 
  template <typename OP>
  static void map_leaf_ (const OP& nullary_op, 
		       Array<T, DIM, TRAIT>& dst)
  {
    assert(dst.isLeaf());
    if (dst.Array<T, DIM, TRAIT>::isLocal()) {
      // call implementation in superclass
      base::map_leaf_(nullary_op, dst);
    }
  }

  template <typename OP>
  static void map (const OP& nullary_op, 
		       Array<T, DIM, TRAIT>& dst)
  {
    if (dst.isLeaf()) {
      map_leaf_(nullary_op, dst);
    }
    else {
      base::map(nullary_op, dst);
    }
  }

  // unary map 
  template <typename OP>
  static void map_leaf_ (const OP& unary_op, 
		   const Array<T, DIM, TRAIT>& arg, 
		   Array<T, DIM, TRAIT>& dst)
  {
    assert(arg.isLeaf());
    // owner computes -- call implementation in superclass
    if (dst.Array<T, DIM, TRAIT>::isLocal()) { 
      assert (arg.isAvailable_());
      base::map_leaf_(unary_op, arg, dst);
    }
  }

  template <typename OP>
  static void map (const OP& unary_op, 
		   const Array<T, DIM, TRAIT>& arg, 
		   Array<T, DIM, TRAIT>& dst)
  {
    if (arg.isLeaf()) {
      map_leaf_(unary_op, arg, dst);
    }
    else {
      base::map(unary_op, arg, dst);
    }
  }
  
  // unary map -- with different type of result 
  template <typename OP, typename TRAIT2>
  static void map_leaf_ (const OP& unary_op, 
		   const Array<T, DIM, TRAIT>& arg, 
		   Array<int, DIM, TRAIT2>& dst)
  {
    assert(arg.isLeaf());
    // owner computes -- call implementation in superclass
    if (dst.isLocal()) { 
      assert (arg.isAvailable_());
      base::map_leaf_(unary_op, arg, dst);
    }
  }
  
  //unary map -- with accumulation
  template <typename OP, typename OP2>
  static void mapAccum (const OP& unary_op,
		   const OP2& acc_op,
		   const Array<T, DIM, TRAIT>& arg, 
		   Array<T, DIM, TRAIT>& dst)
  {
    // cout << "here -1 " << endl;
    if (arg.isLeaf()) {
      map_leaf_accum_ (unary_op, acc_op, arg, dst);
    }
    else {
      base::mapAccum (unary_op, acc_op, arg, dst);
    }
  }

  // unary map 
  template <typename OP, typename OP2>
  static void map_leaf_accum (const OP& unary_op, 
			 const OP2& acc_op,
			 const Array<T, DIM, TRAIT>& arg, 
			 Array<T, DIM, TRAIT>& dst)
  {
    assert(arg.isLeaf());
    // owner computes -- call implementation in superclass
    if (dst.Array<T, DIM, TRAIT>::isLocal()) { 
      assert (arg.isAvailable_());
      base::map_leaf_accum (unary_op, acc_op, arg, dst);
    }
  }

  // unary map -- with different type of result 
  template <typename OP, typename TRAIT2>
  static void map (const OP& unary_op, 
		   const Array<T, DIM, TRAIT>& arg, 
		   Array<int, DIM, TRAIT2>& dst)
  {
    if (arg.isLeaf()) {
      map_leaf_(unary_op, arg, dst);
    }
    else {
      base::map(unary_op, arg, dst);
    }
  }

  // binary map 
  template <typename OP, typename T2, typename TRAIT2>
  static void map_leaf_ (const OP& binary_op, 
		   const Array<T, DIM, TRAIT>& larg, 
		   const Array<T2, DIM, TRAIT2>& rarg, 
		   Array<T, DIM, TRAIT>& dst) 
  {
    assert(larg.isLeaf());
    // owner computes -- call implementation in superclass
    if (dst.Array<T, DIM, TRAIT>::isLocal()) { 
      assert (larg.isAvailable_());
      assert (rarg.isAvailable_());
      base::map_leaf_(binary_op, larg, rarg, dst);
    }
  }

  template <typename OP, typename T2, typename TRAIT2>
  static void map (const OP& binary_op, 
		   const Array<T, DIM, TRAIT>& larg, 
		   const Array<T2, DIM, TRAIT2>& rarg, 
			 Array<T, DIM, TRAIT>& dst) {
    if (larg.isLeaf()) {
      map_leaf_(binary_op, larg, rarg, dst);
    }
    else {
      base::map(binary_op, larg, rarg, dst);
    }
  }


  // map-reduce ----------------------------------------------------------------------
  
  template <typename OP>
  void mapReduce (OP& mr_op)
  { 
    if(this->isLeaf()) {
      base::mapReduce(mr_op);
    }
    else {
      // first map locally
      typename Shape<DIM>::iterator i = this->shape().begin();
      typename Shape<DIM>::iterator end = this->shape().end();
      for ( ; i != end; ++i) {
	Tuple<DIM> t = *i;
	typename TRAIT::TypeTileImpl* tile = this->tileAt(t);
	
	if (!tile->Array<T, DIM, TRAIT>::isLocal()) continue;
	
	MapContext<T, DIM> context (t, this, tile);
	mr_op.init(context);
	
	tile->mapReduce (mr_op);	
      }
      
      
      if (mr_op.doReduce()) {
	// then communicate and reduce globally
	MPIExchangeArray<typename OP::XData> ea;
	ea.set(mr_op.result());
	ea.exchange();
	for (int i = 0; i < TRAIT::nPlaces(); ++i) {
	  if (i != TRAIT::myPlace()) 
	  mr_op.reduce(ea[i]); 
	}	
      }
    }
  }  

template <typename OP>
void mapReduce (OP& mr_op,
		  typename TRAIT::TypeImpl& arg1)
  
  { 
    if(this->isLeaf()) {
      base::mapReduce(mr_op, arg1);
    }
    else {
      // first map locally
      typename Shape<DIM>::iterator i = this->shape().begin();
      typename Shape<DIM>::iterator end = this->shape().end();
      for ( ; i != end; ++i) {
	Tuple<DIM> t = *i;
	typename TRAIT::TypeTileImpl* tile = this->tileAt(t);
	
	if (!tile->Array<T, DIM, TRAIT>::isLocal()) continue;
	
	MapContext<T, DIM> context (t, this, tile);
	mr_op.init(context);
	
	tile->mapReduce (mr_op, *arg1.tileAt(t));	
      }
      
      
      if (mr_op.doReduce()) {
	// then communicate and reduce globally
	MPIExchangeArray<typename OP::XData> ea;
	ea.set(mr_op.result());
	ea.exchange();
	for (int i = 0; i < TRAIT::nPlaces(); ++i) {
	  if (i != TRAIT::myPlace()) 
	  mr_op.reduce(ea[i]); 
	}
      }
    }
  }  

  /** O(log P) reduction */
  template <typename OP>
  void reduceL (OP& mr_op)
  {
    int nprocs = MPI::nThreads();
    int rank = MPI::myThread();
    MPI_Datatype mpi_type = MPI_BYTE;

    MPI_Status st;

    typename OP::XData tmp1;

    //works only for nprocs divisible by 2, (BBF: or for just one processor)
    assert (!(nprocs & 1) || (nprocs == 1));    

    int d = 1;
    int t = nprocs;    
    while (t > 1) 
      {	
	//find the neighbor in this round 
	int neighbor = (rank / d) % 2 == 0 ? rank + d : rank - d; 	

	//exchange with neighbor 
	const typename OP::XData& tmp0 = mr_op.result();    	
	MPI_Send (&tmp0, sizeof(typename OP::XData), mpi_type, neighbor, 0, MPI::comm());
	MPI_Recv (&tmp1, sizeof(typename OP::XData), mpi_type, neighbor, 0, MPI::comm(), &st);
	
	//add the result to currently accumlated result
	mr_op.reduce (tmp1);
	
	d = d * 2;	
	t /= 2;
      }
  }
  
  
  //O(P) reduction -- i haven't kept it here just for experimental reason
  // will be removed soon
  template <typename OP>
  void reducep (OP& mr_op)
  {
    // then communicate and reduce globally
    MPIExchangeArray<typename OP::XData> ea;
    ea.set(mr_op.result());
    ea.exchange();
    for (int i = 0; i < TRAIT::nPlaces(); ++i) 
      {
	if (i != TRAIT::myPlace()) 
	  mr_op.reduce(ea[i]); 
      }    
  }
  
  // dotproduct ----------------------------------------------------------------------

  static T dotproduct (const Array<T, DIM, TRAIT>& larg, 
		       const Array<T, DIM, TRAIT>& rarg)
  {
    assert (larg.shape() == rarg.shape());
    MPIReductionArray<T, plus<T> > ra();
      
    // call dotproduct on all tiles ...
    typename Shape<DIM>::iterator i = larg.shape().begin();
    typename Shape<DIM>::iterator end = rarg.shape().end();
    for ( ; i != end; ++i) {
      Tuple <DIM> t = *i;
      typename TRAIT::TypeTileImpl* tile = larg.tileAt(t);
      if (tile->Array<T, DIM, TRAIT>::isLocal()) {
	T tile_val = TRAIT::TypeTileImpl::dotproduct (*tile, *rarg.tileAt(t));
	ra.sample(tile_val);
      }
    }
    // then return reduction value
    return ra.reduce();
  }

  void copy_leaf_ (const Tuple<DIM>* perm,
		   typename TRAIT::TypeImpl* dst,
		   unsigned permute_mask = 0xFF) const
  {
    /* a temporary hack */
    //if (!dst->Array<T, DIM, TRAIT>::isLocal())
       //this->communicate_ (dst->dist(), NULL);
    //else
      base::copy_leaf_(perm, dst, permute_mask);
  }

  // matmul ----------------------------------------------------------------------
  static void matmul_leaf_ (const Array<T, DIM, TRAIT>& larg, 
			    const Array<T, DIM, TRAIT>& rarg, 
			    Array<T, DIM, TRAIT>& dst) 
  {

    // communicate arguments if necessary
    MPI::async();
    larg.actual_().communicate_leaf_(dst.dist(), NULL);
    rarg.actual_().communicate_leaf_(dst.dist(), NULL);
    MPI::sync();

    if (dst.Array<T, DIM, TRAIT>::isLocal()) {
      base::matmul_leaf_(larg, rarg, dst);
    }

    dst.actual_().invalidate_leaf_();
  }

    /** reduction over all dimensions */
  template <typename OP> 
  T reduce_leaf_ (const OP& binary_op) const 
  {
    // call implementation in the superclass - compiler asks 
    // for this method because another method with the same name 
    // overrides the superclass implementation
    return this->HTAImpl<T, DIM, TRAIT>::reduce_leaf_(binary_op);
  }

  /** all-to-all reduction over all dimensions */
  template <typename OP> 
  T reduce (const OP& binary_op) const 
  {
    if(this->isLeaf()){
      return reduce_leaf_(binary_op);
    }
    else{
      T ret;
      if (! this->isDistributed()) {
	// call default implementation in the base class
	ret = Array<T, DIM, TRAIT>::reduce(binary_op);
      } else {
	MPIReductionArray<T, OP> ra;
	// TODO: this could be done in parallel for each tile
	typename Shape<DIM>::iterator i = this->shape().begin();
	typename Shape<DIM>::iterator end = this->shape().end();
	for ( ; i != end; ++i) {
	  Tuple <DIM> t = *i;
	  typename TRAIT::TypeTileImpl* tile = tileAt(t);
	  if (tile->Array<T, DIM, TRAIT>::isLocal()) {
	    T tile_val = tile->reduce(binary_op);
	    ra.sample(tile_val);
	  }
	}
	ret = ra.reduce();
      }
      return ret;
    }
  }
  
  template <typename OP> 
  void reduce (const OP& binary_op, 
	       int dim,
	       typename TRAIT::TypeImpl& dst) const
  {
    // compiler asks for this method because another method with the same name 
    // is defined in this class and shadown the inherited variant of this method.
    // call base-class version of method
    // communicate 
    Array<T, DIM, TRAIT>::reduce(binary_op, dim, dst);
  }
  
  
  template <typename OP> 
  void reduce (int oplevel, 
	       const OP& binary_op, 
	       int dim,
	       typename TRAIT::TypeImpl& dst) const
  {
    // compiler asks for this method because another method with the same name 
    // is defined in this class and shadown the inherited variant of this method.
    // call base-class version of method
    // communicate 
    reduce_(oplevel, binary_op, dim, dst);
  }
  
  static void dpermute_ (const typename TRAIT::TypeImpl& src, typename TRAIT::TypeImpl& dst) 
  {
    int rank = TRAIT::myPlace();
    
    typename TRAIT::TypeScalar* sbuf = src.tileAt(rank)->tileAt(0)->raw();
    typename TRAIT::TypeScalar* rbuf = dst.tileAt(rank)->tileAt(0)->raw();
    
    if (src.tileAt(rank)->tileAt(0)->memMap().isContiguous() && 
	src.tileAt(rank)->tileAt(0)->shape().isContiguous() &&
	dst.tileAt(rank)->tileAt(0)->memMap().isContiguous() && 
	dst.tileAt(rank)->tileAt(0)->shape().isContiguous())
      {
	int size = src.tileAt(0)->tileAt(0)->shape().card();	    
	MPI_Datatype type = MPI::type<typename TRAIT::TypeScalar>();      
	MPI_Alltoall (sbuf, size, type, 
		      rbuf, size, type,
		      MPI::comm());      
      } else {
	MPI_Datatype stype = MPI::arrayType<typename TRAIT::TypeScalar, DIM>(src.tileAt(rank)->tileAt(0)->memMap().leafSize(),
									     src.tileAt(rank)->tileAt(0)->memMap().linearStep(),
									     src.tileAt(rank)->memMap().order());     
	MPI_Datatype rtype = MPI::arrayType<typename TRAIT::TypeScalar, DIM>(src.tileAt(rank)->tileAt(0)->memMap().leafSize(), 
									     dst.tileAt(rank)->tileAt(0)->memMap().linearStep(),
									     dst.tileAt(rank)->memMap().order());     	
	MPI_Alltoall (sbuf, 1, stype, 
		      rbuf, 1, rtype,
		      MPI::comm());  
      }
  }

 /** Optimized dpermute (BBF)
   *
   * From the analysis of the original dpermute, now renamed to intl_dpermute, and the
   * dpermute_ function it invokes, one sees that the routine sends basically from 
   * src.tileAt(rank) to result->tileAt(rank). The HTAs are required to be at least level 2
   * and it is an MPI_Alltoall in which all the first sub-tiles are sent to the first
   * processor, all the second sub-tiles to the second processor, etc. Also all the tiles
   * are supposed to have the same size, and the condition to consider that the area of
   * storage of a hta.tileAt(rank) is consecutive, with consecutive layout per tile is
   *    hta.tileAt(rank)->tileAt(0)->memMap().isContiguous() && 
   *    hta.tileAt(rank)->tileAt(0)->shape().isContiguous()
   *
   *  Also, since the communication is MPI_Alltoall for all of them, it follows that
   * each hta.tileAt(rank) has TRAIT::nPlaces() tiles
   */
 inline typename TRAIT::TypeImpl* dpermute (const Tuple<DIM> perm,
                                            typename TRAIT::TypeImpl* result,
                                            bool in_place)
 {   
   //If we have an input and output, both of level 2, try to optimize
   if( (this->level() == 2) && (result->level() == 2) ) {
     typename TRAIT::TypeScalar * __restrict__ sbuf, * __restrict__ rbuf;
     
     const int rank = TRAIT::myPlace();

     typename TRAIT::TypeTileImpl *tileInput  = this->tileAt(rank)->tileAt(0);
     typename TRAIT::TypeTileImpl *tileOutput = result->tileAt(rank)->tileAt(0);

     const bool inputL1Contiguous  = this->tileAt(rank)->memMap().isContiguous() &&
                                      this->tileAt(rank)->shape().isContiguous();
     const bool outputL1Contiguous = result->tileAt(rank)->memMap().isContiguous() &&
                                      result->tileAt(rank)->shape().isContiguous();
     const bool inputL2Contiguous  = tileInput->memMap().isContiguous() &&
                                      tileInput->shape().isContiguous();
     //const bool outputL2Contiguous = tileOutput->memMap().isContiguous() &&
     //                                 tileOutput->shape().isContiguous();

     const int ntiles = TRAIT::nPlaces();
    
     const Shape<DIM>& tileshape = tileInput->shape();
     const Tuple<DIM>& tsize = tileshape.size();
     const int tileSize = tileshape.card();

     //PROFILE timer_start (T_COPYIN);

     //If the input tiles are contiguous, general stage 1 is not needed
     //and the data can be sent directly from the input. Also, intermediate
     //recv buffer needs to be allocated, to copy from it to result
     if(inputL1Contiguous && inputL2Contiguous) {
       sbuf = tileInput->raw();
       rbuf = static_cast<typename TRAIT::TypeScalar *>(malloc(sizeof(typename TRAIT::TypeScalar) * ntiles * tileSize));
     } 
     else {
       // If this = result, then two intermediate buffers are required
       // and in_place does not play any role. Unfortunately this == result
       // does not seem to detect correctly whether the dpermute is being assigned
       // to its input, so I resort to comparing the data pointers
       // Allocation is made using malloc() instead of new because it is much faster
       if (tileInput->raw() == tileOutput->raw()) {
	 sbuf = static_cast<typename TRAIT::TypeScalar *>(malloc(sizeof(typename TRAIT::TypeScalar) * ntiles * tileSize));
	 rbuf = static_cast<typename TRAIT::TypeScalar *>(malloc(sizeof(typename TRAIT::TypeScalar) * ntiles * tileSize));
       } else {
	 sbuf = (outputL1Contiguous) ? tileOutput->raw() : static_cast<typename TRAIT::TypeScalar *>(malloc(sizeof(typename TRAIT::TypeScalar) * ntiles * tileSize));
	 rbuf = (in_place && inputL1Contiguous) ? tileInput->raw() : static_cast<typename TRAIT::TypeScalar *>(malloc(sizeof(typename TRAIT::TypeScalar) * ntiles * tileSize));
       }
     
       //1. Copy to sending buffer
       const Tuple<DIM> tstride = tileInput->memMapping__->linearStep() * tileshape.step();
       for(int i = 0; i < ntiles; ++i) {
	 CopyOps<typename TRAIT::TypeScalar, DIM>::copyTileBuf(this->tileAt(rank)->tileAt(i)->raw(), 
							     sbuf + tileSize * i, tsize, tstride, true);
       }
     }

     //PROFILE timer_stop (T_COPYIN);

     //2. Global communication
     //PROFILE timer_start (T_GLOBALCOM);

     MPI_Datatype type = MPI::type<typename TRAIT::TypeScalar>();
     MPI_Alltoall (sbuf, tileSize, type, 
		   rbuf, tileSize, type,
		   MPI::comm());

     //PROFILE timer_stop (T_GLOBALCOM);

     //3. Copy to output with transposition
     //PROFILE timer_start (T_COPYOUT);

     const Tuple<DIM> tstrideout = (tileOutput->memMapping__->linearStep() * tileOutput->shape().step()).permute(perm);
     for(int i = 0; i < ntiles; ++i) {
       CopyOps<typename TRAIT::TypeScalar, DIM>::copyTileBuf(result->tileAt(rank)->tileAt(i)->raw(), 
							     rbuf + tileSize * i, tsize, tstrideout, false);
     }
     
     //PROFILE timer_stop (T_COPYOUT);

     //4. Deallocation of temporaries
     if( (sbuf != tileOutput->raw()) && (sbuf != tileInput->raw()) )
       free(sbuf);

     if(rbuf != tileInput->raw())
       free(rbuf);
     
     return result;
   } else
     return intl_dpermute(perm, result);
 }

/// BBF: This is what used to be the dpermute before optimization
typename TRAIT::TypeImpl* intl_dpermute (const Tuple<DIM> perm,
				         typename TRAIT::TypeImpl* result)
  {
    //(1) create a clone of *this*  (for destination -- no copy of values)
    //The ORDER of this is ROW, but dst is TILE. TILE major
    //order is efficient for SEND/RECV for various reasons like,
    //no strided type, good cache utilization while copying between memories etc.

    int rank = TRAIT::myPlace();

    typename Tuple<DIM>::Seq tiling = this->tiling();
    MemMapping<DIM>* mmap = this->memMap().create(tiling, this->dist(), TILE);

    typename TRAIT::TypeAllocator alloc = TRAIT::TypeHelper::getAllocator_(this->memMapping__->linearCard(),
									   (*this->memMapping__)[rank].linearCard(), 
									   NULL);
	 
    typename TRAIT::TypeImpl* dst = this->actual_().clone_(NULL, alloc, *mmap, false);
             
    typename TRAIT::TypeImpl* src;
    
    if (this->tileAt(rank)->tileAt(0)->memMap().isContiguous() &&
        this->tileAt(rank)->tileAt(0)->shape().isContiguous())
      {
        src = this;
      } else
        {
          //(2) create another clone and copy to consecutive locations
          // ORDER of src is also tile (See above for reasons).
          MemMapping<DIM>* mmap1 = this->memMap().create(tiling, this->dist(), TILE);
          src = this->actual_().clone_(NULL, alloc.clone(), *mmap1, true);
        }

    //(3) peform the exchange
    dpermute_ (*src, *dst);

    //(4) copy back to this + local transpose of the leaves
    dst->copy_ (&perm, result, 1);
   
    delete dst;

    delete src;

    return result;
  }
  
/* BBF: This is actually not used. Remove?
#if (FT_Z==0)
  
 // This is for z-distributed HTAs
 inline typename TRAIT::TypeImpl* dpermutex (const Tuple<2> perm)
  {
    //(1) create a clone of *this* 
       
    typename Tuple<DIM>::Seq tiling = this->tiling();
    MemMapping<DIM>* mmap = this->memMap().create(tiling, this->dist(), ROW);
    typename TRAIT::TypeImpl* ret = this->actual_().clone_(NULL, this->alloc_.clone(), *mmap, false);
    
    //(2) peform the exchange 
    dpermuteGeneral_ (*this, *ret, perm);
    
    //(3) local transpose -- only the leaves -- does not create a copy
    ret->inPlaceTrans (perm);
    
    int ntiles = this->shape().card();

    int dim = 0;
    for (int i = 0; i < DIM; ++i)
      if ((this->memMap().linearStep())[i] ==1) 
	{ 
	  dim = i;
	  break;
	}

    Tuple<DIM> tile_size = this->memMap().leafSize() / this->shape().size();
        
    int size = tile_size[dim];  
    
    tile_size[dim] = 1;
    
    Shape<DIM> s(tile_size);     //shape with the dim_th dimension = 1
        
    for (int i = 0 ; i < ntiles; ++i) {
      
      typename TRAIT::TypeTileImpl* tile = this->tileAt (i);
      typename TRAIT::TypeTileImpl* retTile = ret->tileAt (i);
      
      if (!tile->Array<T, DIM, TRAIT>::isLocal()) continue; //if not local, skip;
      
      for (typename Shape<DIM>::iterator j = s.begin(); j != s.end(); ++j) {
	
	memcpy (&tile->scalarAt(*j), &retTile->scalarAt(*j), size * sizeof (T));
      }    
    } 

    delete ret;

    return this;

  }

#endif

  ///Dpermute using MPI
  ///General implementation    

  static void dpermuteGeneral_ (const typename TRAIT::TypeImpl& src, typename TRAIT::TypeImpl& dst, Tuple<2> perm) 
  {       
    int rank = TRAIT::Default::myPlace();

    //(1) organize send/recv buffers    
    int nTiles = TRAIT::Default::nPlaces(); 
    int* scount = new int [nTiles];
    int* rcount = new int [nTiles];

    //int* sabs = new  int [nTiles];
    //int* rabs = new  int [nTiles];    
  
    T** sdispls = new T* [nTiles];
    T** rdispls = new T* [nTiles];

    typename Shape<DIM>::iterator i = src.shape().begin();
    typename Shape<DIM>::iterator end = src.shape().end();
    for (int i = 0; i < nTiles; ++i) 
      {
	scount[i] = 0;
	rcount[i] = 0;
      }
 
    for (; i != end; ++i) {

      typename Shape<DIM>::iterator j = src.tileAt(0)->shape().begin();
      typename Shape<DIM>::iterator end_j = src.tileAt(0)->shape().end();
      
      typename TRAIT::TypeTileImpl* dtile  =  dst.tileAt(*i); 

      for (; j != end_j; ++j) {
	
	Tuple<DIM> ii =(*i);
	Tuple<DIM> jj = (*j);
	crossSwap(ii, jj, perm);

	typename TRAIT::TypeTileImpl* stile = src.tileAt(ii);

	typename TRAIT::TraitSubref::TypeTileImpl* dtiletile = dtile->tileAt(*j);
	typename TRAIT::TraitSubref::TypeTileImpl* stiletile = stile->tileAt(jj);
	
	if (stile->Array<T, DIM, TRAIT>::isLocal()) //send buffer
	  {
	    int receiver = dtiletile->home();
	    sdispls[receiver] = &stiletile->scalarAt_ (0);
	    //sabs[receiver] = ((int) (&stiletile->scalarAt_ (0) - dummy1)) / size;
	    scount[receiver]++; 
	    assert (scount[receiver]==1);
	  }
      	
	if (dtile->Array<T, DIM, TRAIT>::isLocal()) //recv buffer
	  {
	    int sender = stiletile->home();
	    rdispls[sender] = &dtiletile->scalarAt_ (0); 
	    //rabs[sender] = ((int) (&dtiletile->scalarAt_ (0) - dummy2)) / size;
	    rcount[sender]++;
	    assert (rcount[sender]==1);
	  }
      }

    }
    
    MPI_Datatype type = MPI::arrayType<typename TRAIT::TypeScalar, DIM>(src.tileAt(rank)->tileAt(0)->shape().size(), src.tileAt(rank)->tileAt(0)->memMap().linearStep());     
    MPI_Datatype rtype = MPI::arrayType<typename TRAIT::TypeScalar, DIM>(dst.tileAt(rank)->tileAt(0)->shape().size(), dst.tileAt(rank)->tileAt(0)->memMap().linearStep());     
      
    MPI_Status st;
    for (int i = 0; i < TRAIT::nPlaces(); ++i)
      {
	MPI_Sendrecv (sdispls[i], 1, type, i, 0, 
		      rdispls[i], 1, rtype, i, 0,
		      MPI::comm(), &st);

	assert (rcount[i] == 1);
	assert (scount[i] == 1);      
      }    
    
    delete [] sdispls;
    delete [] rdispls;
    delete [] scount;
    delete [] rcount;
  }

 END actually not used */

  void htranspose (typename TRAIT::TypeImpl& dst) 
  { typename TRAIT::TypeTileImpl *stile, *dtile, *tile;
    T* dummy = 0;

    const int nTiles = TRAIT::Default::nPlaces();
    
    //assert (this->memMap().isContiguous());
    assert (DIM == 1);
    assert (this->level() == 2);
    //numTiles_ and localTiles_ seem not to be correctly implemented for shell HTAs
    //assert (this->numTiles_ == 1);
    assert(nTiles == this->shape().card());
    assert(nTiles == dst.shape().card());

    //(0) for Itanium systems
#ifdef __ia64__
    T *maxp = 0;
    //Gather minimum ptr in dummy, maximum in maxp
    for (int i = 0; i < nTiles; ++i) {
      stile = this->tileAt(i);
      if (stile->Array<T, DIM, TRAIT>::isLocal())
	for (int j = 0; j < nTiles; ++j) {
	  T * const p = &(stile->tileAt(j)->scalarAt_(0));

	  if(p > maxp)
	    maxp = p;
	
	  if(dummy == 0)
	    dummy = p;
	  else {
	    if(p < dummy)
	      dummy = p;
	  }
	}
    }
      
    for (int i = 0; i < nTiles; ++i) {
      dtile  =  dst.tileAt(i);
      if (dtile->Array<T, DIM, TRAIT>::isLocal()) {
	T * const p = dtile->raw();
	if(p > maxp)
	  maxp = p;
	if(p < dummy)
	  dummy = p;
      }
    }

    //printf("%p\n%p\n", maxp, dummy);
    assert((maxp - dummy) < 0xFFFFFFFF);
#endif

    //(1) organize send/recv buffers

    int scount[nTiles], rcount[nTiles], sabs[nTiles], rabs[nTiles];
  
    for (int i = 0; i < nTiles; ++i) {
      scount[i] = 0;
      rcount[i] = 0;
    }

    for (int i = 0; i < nTiles; ++i) {
      stile = this->tileAt(i);
      if (stile->Array<T, DIM, TRAIT>::isLocal()) {
	assert(nTiles == stile->shape().card());
	for (int j = 0; j < nTiles; ++j) {
	  dtile  =  dst.tileAt(j);
	  int receiver = dtile->home();
	  sabs[receiver] = (int) (&(stile->tileAt(j)->scalarAt_(0)) - dummy);
	  scount[receiver] = stile->tileAt(j)->shape().card();
	}
      }
    }

    MPI_Alltoall (scount, 1, MPI_INT,
		  rcount, 1, MPI_INT,
		  MPI::comm());

    bool dofillin = (dst.memMapping__ == NULL); //Shell to be filled-in
    if(!dofillin) {
      assert(dst.level() == 2);
      //DIRTY dst.level_ = 2; //the dynamic partitioning will turn current L0 HTAs into L1
    }

    for (int i = 0; i < nTiles; ++i) {
      dtile  =  dst.tileAt(i);
      if (dtile->Array<T, DIM, TRAIT>::isLocal()) {
	
	assert( !dofillin || (nTiles == dtile->shape().card()) );
	
	for (int j = 0; j < nTiles; ++j) {
	  stile = this->tileAt(j);
	  int sender = stile->home();
	  Tuple<1> size(rcount[sender]);
	  if(dofillin) {
	    typename Tuple<DIM>::Seq tiling(size);
	    tile = allocLocal (0, tiling, NULL, ROW, dtile->home());
	    dtile->initTile (Tuple<1>(j), tile);
	  } else {
	    dtile->addPartition(Tuple<1>(j), size);
	    tile = dtile->tileAt(j);
	  }
	  rabs[sender] = (int) (tile->raw() - dummy);
	}
	
	if (dofillin)
	  dtile->initMemMapping();
	else {
	  //hardwired: memory mapping is not recalculated
	  // change ref coutns;
	  dst.data_[i]->refCount_(-1); // not sure this one is needed
	  dst.data_[i] = dtile->tileAt(Shape<1>(Tuple<1>(nTiles)));
	  dst.data_[i]->refCount_(1); // JCB added.
	}
	
      } 
      /*else if (!dofillin) { // Do some random partitioning to justify the top level HTA has 2 levels of tiling
	// otherwise HTA cache hash calculation may break; but this is very ugly
	for (int j = 0; j < nTiles; ++j)
	  dtile->addPartition(Tuple<1>(j), Tuple<1>::one);
      }
      */
    }
    
    
    MPI_Alltoallv (dummy, scount, sabs, MPI::type<T>(),
		   dummy, rcount, rabs, MPI::type<T>(),
		   MPI::comm());
 
  }


 /**
   * returns a new HTA with permuted structure and values
   */
 inline typename TRAIT::TypeImpl* permute (const Tuple<DIM>& perm, 
					   typename TRAIT::TypeImpl* dst = NULL,
					   unsigned permute_mask = 0xFF) const  
  {

    if(!this->isDistributed()){
      return base::permute(perm,dst,permute_mask);
    }
    else {
      
      if (dst == NULL ) 
	{
	  typename TRAIT::TypeImpl* ret;
	  typename TRAIT::TypeAllocator alloc = this->alloc_.clone();
	  typename Tuple<DIM>::Seq tiling_permuted = 
	    Tuple<DIM>::permute(this->tiling(), perm, permute_mask);
	  
	  //gti if (this->isDistributed() && permute_mask & (0x1 << this->level())) {
	  
	  // permute the distribution
	  PermutedDistribution<DIM>* pd = new PermutedDistribution<DIM>(this->dist(), this->shape().size(), perm); 
	  // permute the memory mapping
	  MemMapping<DIM>* mmap = this->memMap().create(tiling_permuted, *pd);
	  // then recursively re-create the HTA-tree using this allocator
	  ret = this->actual_().clone_(&perm, alloc, *mmap, true, permute_mask);
	  return ret;
      //}
	} else {
	  this->actual_().copy_(&perm, dst);
	  return dst;
	}      
    }
  }
    
  typename TRAIT::TypeImpl* clone_ (const Tuple<DIM>* perm,
				    const typename TRAIT::TypeAllocator& alloc,
				    MemMapping<DIM>& mmap, 
				    bool copy_values,
				    unsigned permute_mask = 0xFF) const
  {
    if(this->isLeaf()) {
      return clone_leaf_(perm,alloc,mmap,copy_values, permute_mask);
    }
    else {
      bool no_permute = (perm == NULL) || ((permute_mask & (1 << this->level())) == 0);
      typename TRAIT::TypeTileImpl** children;
      typename TRAIT::TypeImpl* ret;
      
      if (no_permute) {
	const Shape<DIM>& s = this->shape();
	int len = s.card();
	children = new typename TRAIT::TypeTileImpl*[len];
	
	//cout << "Here 2 " << alloc.size() << endl;
	for (int i = 0; i < len; ++i) {
	  children[i] = this->data_[i]->clone_(perm, alloc, mmap[i], copy_values, permute_mask);
	}
	ret = new typename TRAIT::TypeImpl(this->level(), children, s, alloc, &mmap, this->home()); 
      } else {
	const Tuple<DIM> t = this->shape().size().permute(*perm);
	const Shape<DIM> s = Shape<DIM>(t); 
	int len = s.card();
	children = new typename TRAIT::TypeTileImpl*[len];
	
	typename Shape<DIM>::iterator it = s.begin();
	
	for (int i = 0; i < len; it++, ++i) {
	  Tuple<DIM> t = (*it).permute(*perm);
	  children[i] = this->tileAt(t)->clone_(perm, alloc, mmap[i], copy_values, permute_mask);
	}
	
	ret = new typename TRAIT::TypeImpl(this->level(), children, s, alloc, &mmap, this->home()); 
      }
   
      if (this->isDistributed()) {
	
	const Distribution<DIM>* dist = NULL;
	
	if (!no_permute) { //yes
	  dist = ((MPIMemMapping<DIM>&)mmap).get_distribution();//new CustomDistribution<T, DIM> (*ret);
	}
	else {
	  dist = TRAIT::TypeHelper::getDistribution_();	
	}
	ret->initDistribution (dist);
      }
      return ret;
    }
  }

  //------------------- updateShape -------------------
  /**
   * Update the shape of *leaves* of the HTA. 
   * Should be called before initMemMapping for Distributed HTAs,
   * whose leafs could be empty (null). 
   * GB: Generalize to update shape of any of the levels. 
   */
  void updateShape() 
  {
    bool ret;
        
    // (1) set up the meta data structures for the exchange
    
    // processors involed are currently MPI::comm()
    int nprocs, rank;
    MPI_Comm_size (MPI::comm(), &nprocs);
    MPI_Comm_rank (MPI::comm(), &rank);
        
    // assumption: a processor does not send/recv
    // more than bufSize tiles to another processor.
    // this should be generalized...      
    int bufSize = 64;

    int* sendbuf = new int[DIM*64];
    int* stiles = new int[bufSize];    
    int* recvbuf = new int[DIM*nprocs*64];
    Shape<DIM>* shapes = new Shape<DIM>[nprocs*64];
    int* rtiles = new int[nprocs*64];
    int count = 0;
    int globalCount = 0;

    //for (int i = 0; i < DIM*bufSize; i++) {
    //sendbuf[i] = 0;
    //}

    //    for (int i = 0; i < DIM*nprocs*bufSize; ++i) {
      //	recvbuf[i] = 0;
    //}
    
    // (2) collect the bounds of each leaf through a recursive 
    // walk over all tiles of the HTA, recurse into the tiles ...
    // this method collectExchangeMetaData is only implemented for the 
    // MPI variant of HTAs    
    this->mpiCollectExchangeLeafShape_ (sendbuf, stiles, count, globalCount);

    /* GB: current limitations */
    assert (count <= bufSize);
    assert (globalCount <= nprocs*bufSize);
   
    //temporary buffers for alltoallv
    int* sdispls = new int[count];
    int* scounts = new int[count];
    int* rdispls = new int[count];
    int* rcounts = new int[count];

    // (3) perform an alltoall exchange of the bounds
    for (int i = 0; i < count; ++i) {
      sdispls[i] = 0;
      scounts[i] = DIM*count;
      rdispls[i] =  DIM*i*nprocs;
      rcounts[i] = DIM*count;
    }
    
    MPI_Alltoallv (sendbuf, scounts, sdispls, MPI_INT, 
		   recvbuf, rcounts, rdispls, MPI_INT, 
		   MPI::comm()); 
    
    // (4) perform an alltoall exchange of the tile positions
    //This is required if the processors are not stored 
    // in the same order as iteration order (GB: CHECK)
    //  for (int i = 0; i < count; i++) {
    // scounts[i] = count;
    // rcounts[i] = count;
    //rdispls[i] = i*nprocs;
    //}
    
    //    MPI_Alltoallv (stiles, scounts, sdispls, MPI_INT, 
    //	   rtiles, rcounts, rdispls, MPI_INT, 
    //	   MPI::comm());
    
    //delete the buffers
    delete [] sdispls;
    delete [] scounts;
    delete [] rdispls;
    delete [] rcounts;
        
    //(5) Convert the raw buffer to Shapes.
    //sort based on rtiles
    for (int i = 0; i < nprocs*count; ++i) {
      Tuple<DIM> t;
      for (int j = 0; j < DIM; ++j) {
	t[j] = recvbuf[DIM*i + j];
      }

      //cout << "shapes " << rank << " " << t << endl;
      shapes[i] = Shape<DIM>(t);
    }
    
    //(6) initialize each of the leaf 
    globalCount = 0;
    this->setLeafTiles_ (shapes, globalCount); 
    
    delete [] sendbuf;
    delete [] stiles;
    delete [] shapes;
    delete [] recvbuf;
    delete [] rtiles;
  }
  
  /**
   * an helper function 
   * GB: Should generalize to non-leaf tiles
   */
  void mpiCollectExchangeLeafShape_ (int* sendbuf, int* stiles, int& count, int& globalOrd)
  {
    // recurse into the tiles ...
    int num_tiles = this->shape().card();
    for (int i = 0; i < num_tiles; ++i) {      
      if (this->level() > 1) {
	this->data_[i]->mpiCollectExchangeLeafShape_(sendbuf, stiles, count, globalOrd); 
      }
      else {
	if (this->data_[i]) {
	  //assert (this->data_[i]->Array<T, DIM, TRAIT>::isLocal());
	  Tuple<DIM> bounds = this->data_[i]->shape().size();
	  for (int i = 0; i < DIM; ++i) {
	    sendbuf[DIM*count + i] = bounds[i];
	  }
	  stiles[count] = globalOrd;
	  count++;
	} 	  
	globalOrd++;
      }
    }   
  }
  
  /**
   * an helper function used 
   * GB: Should generalize to non-leaf tiles
   */
  void setLeafTiles_ (Shape<DIM>* shapes, int& globalOrd)
  {
    // recurse into the tiles ...
    int rank;
    MPI_Comm_rank (MPI::comm(), &rank);
    int num_tiles = this->shape().card();
    for (int i = 0; i < num_tiles; ++i) {       
      if (this->level() > 1) {
	this->data_[i]->setLeafTiles_(shapes, globalOrd); 
      }
      else {
	if (this->data_[i] == NULL) {
	  /* GB: this need to be properly initialized?? */
	  typename TRAIT::TypeAllocator alloc;
	  Shape<DIM> s = shapes[globalOrd];
	  typename Tuple<DIM>::Seq tiling(s.size());
	  MemMapping<DIM>* mmap = TRAIT::TypeTileImpl::getMemMapping_(TILE, tiling, 0); 
	  typename TRAIT::TypeTileImpl* tile = new typename TRAIT::TypeTileImpl(this->level()-1, NULL, s, alloc, mmap, this->home());
	  const_cast <typename TRAIT::TypeTileImpl**> (this->data_) [i] = tile;
	  tile->refCount_(1);
	} 	  
	globalOrd++;
      }
    }
  }

  /* GB: To cheat the compiler */
  static MemMapping<TRAIT::dim>* getMemMapping_(Order order, 
						const typename Tuple<TRAIT::dim>::Seq& tiling, 
						int dist_level) 
  {
    //Not implemented yet
    //assert(false);
    //return NULL;
    return TRAIT::TypeHelper::getMemMapping_(order, tiling, dist_level, dist_level);
  }
  
  //-----------------initRemoteTile----------
  
  /** 
   *  init a remote tile to this tile 
   * GB: we have to merge it with initTile
   */
  void initRemoteTile (const Tuple<DIM>& t, typename TRAIT::TypeTileImpl* tile)
  {
    typename TRAIT::TypeTileImpl* local = tile;
    if (this->home() != TRAIT::rootPlace())
      if ((this->Array<T, DIM, TRAIT>::isLocal() && !tile->Array<T, DIM, TRAIT>::isLocal()) || (!this->Array<T, DIM, TRAIT>::isLocal() && tile->Array<T, DIM, TRAIT>::isLocal())) 
	local = tile->localize(this->home());
    this->HTAImpl<T, DIM, TRAIT>::initTile(t, local);
  }
  
  /*
   * localize a tile on a given processor
   * In general, it has to be a distribution
   */
  typename TRAIT::TypeImpl* localize_leaf_(int processor)
  {    
    this->communicate_ (ConstDistribution<DIM>::get(processor));
    typename Tuple<DIM>::Seq tiling(this->shape().size());
    typename TRAIT::TypeImpl* tile = allocLocal (0, tiling, NULL, this->memMap().order(), processor);
    //communicate this to tile 
    *tile = *this;
    return tile;
  }

  typename TRAIT::TypeImpl* localize(int processor)
  {
    if(this->isLeaf())
      return localize_leaf_(processor);
    else {
      assert (false);
      return NULL;
    }
  }

  /** reduction over one dimension 
   *
   */
  template <typename OP> 
  void reduce_ (const OP& binary_op, 
		int dim, 
		typename TRAIT::TypeImpl& dst)
  {
    if (!dst.isDistributed()) {
      // call serial implementation in the superclass 
      base::reduce_(binary_op, dim, dst);
    } else {
      typename TRAIT::TypeTileImpl* this_tile;
      
      // limitations of the current implementation
      assert (dst.isDistributed());
      assert (this->shape_.low() == Tuple<DIM>::zero);
      assert (this->shape_.step() == Tuple<DIM>::one);

      bool all_to_all = dst.shape().size()[dim] == this->shape_.size()[dim];

      assert (all_to_all);   
  
      assert (dst.shape_.step() == Tuple<DIM>::one);
      assert (dst.shape_.low() == Tuple<DIM>::zero);      
      
      Tuple<DIM> size_tuple = this->shape_.size();
      int dim_size = size_tuple[dim];
      assert (!(dim_size & 1) || dim_size == 1);
  
      typename TRAIT::TypeImpl* dstptr = &dst;

      //perform local reduction (recursive)
      /*
      int n = this->shape_.card();
      for (int i = 0; i < n; i++) {
	typename TRAIT::TypeTileImpl* tmp_tile = dstptr->tileAt(i);
	typename TRAIT::TypeTileImpl* this_tile = this->tileAt(i);
	
	if (this_tile->Array<T, DIM, TRAIT>::isLocal())
	  this_tile->reduce_ (binary_op, dim, *tmp_tile);
      }
      */
      
      for (int i = 0; i < this->numTiles_; i++) {
	int lindx = this->localTiles_[i];
	this_tile = dstptr->tileAt(lindx);
	this->tileAt(lindx)->reduce_ (binary_op, dim, *this_tile);
      }
      
      int rank = TRAIT::Default::myPlace();
      
      if( (this->numTiles_ == 1) && (this->level() == 1) && this_tile->memMap().isContiguous()) {
	MPI_Status status;
	MPI_Datatype dt = MPI::type<T>();

	Tuple<DIM> t = this->shape_.coord(this->localTiles_[0]);
	Tuple<DIM> s = t;
	int t_dim = t[dim];
	
	T *this_tile_raw = this_tile->raw();
	int nelems = this_tile->memMap().linearCard();
	T *other_tile_raw = static_cast<T *>(alloca(nelems * sizeof(T)));

	for(int d = 1; d < dim_size; d *= 2) {
	  
	  int neighbor = (t_dim / d) % 2 == 0 ? t_dim + d : t_dim - d;
	  
	  if (neighbor >= dim_size) {
	    assert (false);
	    continue;
	  }
	  
	  s[dim] = neighbor;
	  typename TRAIT::TypeTileImpl* other_tile = dstptr->tileAt(s);
	  
	  int other_rank = other_tile->home();

	  MPI_Sendrecv(this_tile_raw, nelems, dt , other_rank, 0,
		       other_tile_raw, nelems, dt, other_rank, 0,
		       MPI::comm(), &status);
	  
	  for(int i = 0; i < nelems; ++i)
	    this_tile_raw[i] = binary_op(this_tile_raw[i], other_tile_raw[i]);
	  
	}
	
      }
      else
	for(int d = 1; d < dim_size; d *= 2)
	  for (int i = 0; i < this->numTiles_; i++) {
	    int lindx = this->localTiles_[i];
	    Tuple<DIM> t = this->shape_.coord(lindx); 
	    this_tile = dstptr->tileAt(lindx);
	    int t_dim = t[dim];
	    int neighbor = (t_dim / d) % 2 == 0 ? t_dim + d : t_dim - d;
	    
	    if (neighbor >= dim_size) {
	      assert (false);
	      continue;
	    }
	    
	    //communicate the "other" tile to "this" and "this" to "other;
	    Tuple<DIM> s = t;
	    s[dim] = neighbor;
	    typename TRAIT::TypeTileImpl* other_tile = dstptr->tileAt(s);	    
	    //cout << "Before " << endl;
	    
	    
	    if( other_tile->home() != rank ) { 
	      TRAIT::async(); 
	      this_tile->communicate_(other_tile->dist());
	      other_tile->communicate_(this_tile->dist());
	      TRAIT::sync();
	    }
	    
	    TRAIT::TypeTileImpl::map (binary_op, *this_tile, *other_tile, *this_tile);      	    
	}
	    
    }
      
  }
  
  /** reduction over one dimension */
  template <typename OP> 
  void reduce_ (int oplevel,
		const OP& binary_op, 
		int dim, 
		typename TRAIT::TypeImpl& dst) const
  {
    if (!dst.isDistributed()) {

      // call serial implementation in the superclass 
      // compiler error here
      this->HTAImpl<T, DIM, TRAIT>::reduce_(oplevel, binary_op, dim, dst);

    } else { 
      // limitations of the current implementation
      assert (dst.isDistributed());
      assert (this->shape_.low() == Tuple<DIM>::zero);
      assert (this->shape_.step() == Tuple<DIM>::one);

      bool all_to_all = dst.shape().size()[dim] == this->shape_.size()[dim];

      // (1) do reductions in all tiles ... (could be done in parallel along dst)
      typename Shape<DIM>::iterator h = this->shape_.begin();
      typename Shape<DIM>::iterator h_end = this->shape_.end();
      for ( ; h != h_end; h++) {
	Tuple<DIM> t = *h;
	Tuple<DIM> t_dst = all_to_all ? t : t.mask(dim);
	typename TRAIT::TypeTileImpl* dst_tile = dst.tileAt(t_dst);
	typename TRAIT::TypeTileImpl* tile = tileAt(t);
	tile->reduce_ (oplevel, binary_op, dim, *dst_tile);
      }
      
      TRAIT::barrier();
      
      if (all_to_all && oplevel <= this->level()) {
	// (2) gather the results in the tiles where value of dimension dim = 0
	// this involves communication (all->one)
	Tuple<DIM> size_tuple = this->shape_.size();
	Shape<DIM> red_shape (size_tuple.mask(dim, 1));
	int dim_size = size_tuple[dim];
	typename Shape<DIM>::iterator i = red_shape.begin();
	typename Shape<DIM>::iterator end = red_shape.end();
	for ( ; i != end; ++i) {
	  Tuple <DIM> t = *i;
	  typename TRAIT::TypeTileImpl* dst_tile = dst.tileAt(t);
	  for (int j = 1; j < dim_size; ++j) {
	    t[dim] = j;
	    typename TRAIT::TypeTileImpl* src_tile = dst.tileAt(t);
	    src_tile->communicate_(dst_tile->dist());
	    TRAIT::TypeTileImpl::map(binary_op, *src_tile, *dst_tile, *dst_tile);
	  }
	}

	TRAIT::barrier();

	// (3) if all-to-all, scatter results to other tiles ....
	// this involves communication (one->all)     
	assert (dst.shape_.step() == Tuple<DIM>::one);
	assert (dst.shape_.low() == Tuple<DIM>::zero);
	
	typename Shape<DIM>::iterator k = red_shape.begin();
	for ( ; k != end; ++k) {
	  Tuple <DIM> t = *k;
	  typename TRAIT::TypeTileImpl* src_tile = dst.tileAt(t);
	  for (int j = 1; j < dim_size; ++j) {
	    t[dim] = j;
	    typename TRAIT::TypeTileImpl* dst_tile = dst.tileAt(t);
	    src_tile->communicate_(dst_tile->dist());
	    *dst_tile = *src_tile;
	  }
	}
      }
    }
  }
  protected:
  
  // all other template instance of this class should be friends (required when accessing print_)
  template<class T2, int DIM2, typename TRAIT2>
    friend class HTADistImpl;
  
  // all other template instance of this class should be friends (required when accessing print_)
  template<class T2, int DIM2, typename TRAIT2>
    friend class HTAImpl;
  
  // to allow forwarding class to private methods form Array to this class.
  template<class T2, int DIM2, typename TRAIT2>
    friend class Array;
  
  virtual void print_ (ostream& ost, int indent = 0) const 
    {
      if(this->isLeaf()){
	base::print_(ost,indent);
      }
      else { 
	// let all threads advance to this point, otherwise we might print data 
	// that is not yet initialized  (by other threads)
	for (typename Shape<DIM>::iterator i = this->shape_.begin(); i != this->shape_.end(); ++i) {
	  Tuple<DIM> t = *i;
	  typename TRAIT::TypeTileImpl* tile = tileAt(t);
	  if (tile->Array<T, DIM, TRAIT>::isLocal()) { 
	    tile->print_(ost, 8);
	    ost << endl;
	  }
	}
      }
    }
  
};  // class HTADistImpl

template<class T, int DIM, typename TRAIT>
  T HTADistImpl<T, DIM, TRAIT>::dummyLocation_ = T(); //BBF -1 only good for numeric types

#endif /* __HTA_DIST_IMPL_H__ */
  
  
