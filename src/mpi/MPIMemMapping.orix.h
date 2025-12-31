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
 * Version: $Id: MPIMemMapping.h,v 1.19.2.2 2007/05/10 18:58:21 jiaguo Exp $
 * Authors: Ganesh Bikshandi, Christoph von Praun
 */


#ifndef __MPI_MEM_MAPPING_H__
#define __MPI_MEM_MAPPING_H__

#include <cassert>

#include "Distribution.h"
#include "CyclicDistribution.h"
#include "MemMapping.h"
#include "LeafMemMapping.h"
#include "LocalMemMapping.h"
#include "Tuple.h"
#include "mpi/MPI.h"

/**
 * Mimics MPI's block cyclic distribution
 */
template <int DIM>
class MPIMemMapping : public MemMapping<DIM>
{

  const Distribution<DIM>* dist_;

public:
  
  /**
   * @param order   layout of the children. 
   * @param level   number of the current level which is the 
   *                total number of hierarchies in the tiling.
   */
  /*  MPIMemMapping (const typename Tuple<DIM>::Seq& tiling, int level, Order order, const Distribution<DIM>* dist) :
    MemMapping<DIM>(DIST, level, 0, level, tiling),dist_(dist)
  {

    dist_->refCount_(1);

    Shape<DIM> s (tiling[level]);
    int n_tiles = s.card();
    children_ = new const MemMapping<DIM>* [n_tiles];
    
    // calculate size of one tile at leaf level
    int tile_size = n_tiles;
    for (int i = 0; i < level; ++i)
      tile_size *= VectorOps<Tuple<DIM>, DIM>::selfProduct(tiling[i]);
    
    // limitation of the current implementation - children should be a 
    // partitioning of the data space with partitions of equal size.
    assert (tile_size % n_tiles == 0);
    tile_size /= n_tiles;

    HTA_DEBUG(1, "MPIMemMapping::<init> n_tiles=" << n_tiles << " tile_size=" << tile_size);

    // initialize the children recursively - order is TILED, because memory in each tile 
    // below the root is contiguous
    //int offset = 0;
    int j = 0;
    
    //if (this->level_ > 1)
    //assert (order == TILE); // current limitation
    //int nprocs = MPI::nThreads();
    for (typename Shape<DIM>::iterator i = s.begin(); i != s.end(); i++, j++) {
      int offsetx =  tile_size * dist->course(j);
      
//       int place = j % nprocs; 
      
      // if (j > 0 && place == 0) { 
// 	// the local allocator provides a contiguous chunk of memory that is partitioned 
// 	// among all tiles that are allocated in that processor.
// 	offset += tile_size;
//       }
//       assert (offset == offsetx);
      MemMapping<DIM>* tmp = (this->level_ > 1) ? 
	(MemMapping<DIM>*) new LocalMemMapping<DIM> (level - 1, offsetx, level-1, tiling, order, (*i)) :
	//(MemMapping<DIM>*) new LocalMemMapping<DIM> (level - 1, 0, level-1, tiling, order, Tuple<DIM>::zero) :
	(MemMapping<DIM>*) new LeafMemMapping<DIM> (offsetx, level-1, tiling, (*i) * tiling[0]);
      tmp->refCount_(1);
      children_[j] = tmp;

      //HTA_DEBUG(3, "MPIMemMapping::<init> tile=" << j <<  " offset=" << offset << " addr=" << tmp);
    }
  }
  */
  /**
   * New constructor: if a dimension is not distributed, allocate it in a row major.
   *                  the dimension that is distributed, allocate it in a Tile layout
   */

  MPIMemMapping (const typename Tuple<DIM>::Seq& tiling, int level, Order order, const Distribution<DIM>* dist) :
    MemMapping<DIM>(DIST, level, 0, level, tiling),dist_(dist)
  {
    dist_->refCount_(1);

    Shape<DIM> s (tiling[level]);
    int n_tiles = s.card();
    children_ = new const MemMapping<DIM>* [n_tiles];
    
    // calculate size of one tile at leaf level
    int tile_size = 1;
    Tuple<DIM> tsize=Tuple<DIM>::one;
    for (int i = 0; i < level; ++i){
      tile_size *= VectorOps<Tuple<DIM>, DIM>::selfProduct(tiling[i]);
      tsize = tsize*tiling[i];
    }
    
    Tuple<DIM> local_shape = Tuple<DIM>::one;
    Tuple<DIM> dist_linearStep = s.linearStep();
    // find the dimensions that are not distributed
    //    cout<<"s.linearStep: "<<s.linearStep()<<" nplaces: "<<dist->nPlaces()<<endl;
    //    cout<<"tiling[level]: "<<tiling[level]<<endl;
    for(int i=0; i<DIM; i++){
      //      cout<<"i: "<<i<<" "<<s.linearStep()[i]<<endl;
      if(s.linearStep()[i] % dist->nPlaces()==0 && i<1){
	local_shape[i] = tiling[level][i];
	dist_linearStep[i]=0;
	//	cout<<"in here: local_shape: "<<local_shape<<endl;
      }else{
	break;
      } 
    }
    int n_local_tiles = VectorOps<Tuple<DIM>, DIM>::selfProduct(local_shape) ;
    int local_tile_size=tile_size* n_local_tiles;
    int j = 0;
    Shape<DIM> localS(local_shape);
    Shape<DIM> localLeafS(tsize * local_shape);
    //    cout<<"n_local_tiles: "<< n_local_tiles<<" tsize: "<<tsize<<" local_shape: "<<local_shape<<endl;
    //    cout<<" local_tile_size: "<< local_tile_size<<endl;
    //    cout<<"localLeafS.linearStep() "<<localLeafS.linearStep()<<endl;
    for (typename Shape<DIM>::iterator i = s.begin(); i != s.end(); i++, j++) {
      int offsetx;
      //      cout<<"i: "<<*i<<" linearStep: "<<dist_linearStep<<" nplaces: "<<dist->nPlaces()<<endl;
      int k= VectorOps<Tuple<DIM>, DIM>::dotProduct(*i, dist_linearStep)/dist->nPlaces();
      int localIdx = (*i)[0]; // asume only one dimension not distributed.
      Tuple<DIM> pos_cur_level = localS.coord(localIdx);
      pos_cur_level = pos_cur_level * tsize;
      int localOffset = VectorOps<Tuple<DIM>, DIM>::dotProduct(pos_cur_level, localLeafS.linearStep());
      offsetx = k * local_tile_size +  localOffset;
      //  cout<<*i<<"offset: "<<offsetx<<" k: "<<k<<" localOffset: "<<localOffset<<" pos_cur_level: "<<pos_cur_level<<endl;
      MemMapping<DIM>* tmp = (this->level_ > 1) ? 
	(MemMapping<DIM>*) new LocalMemMapping<DIM> (level - 1, offsetx, level-1, tiling, order, (*i), &localLeafS.linearStep()) :
	//(MemMapping<DIM>*) new LocalMemMapping<DIM> (level - 1, 0, level-1, tiling, order, Tuple<DIM>::zero) :
	(MemMapping<DIM>*) new LeafMemMapping<DIM> (offsetx, level-1, tiling, (*i) * tiling[0], &localLeafS.linearStep());
      tmp->refCount_(1);
      children_[j] = tmp;
      
      //HTA_DEBUG(3, "MPIMemMapping::<init> tile=" << j <<  " offset=" << offset << " addr=" << tmp);
    }
  }

  const Distribution<DIM>* get_distribution() const {
    return dist_;
  }

  virtual ~MPIMemMapping () 
  {
   
    int n_children = VectorOps<Tuple<DIM>, DIM>::selfProduct(this->tiling_[this->level_]);
    for (int i = 0; i < n_children; ++ i) {
      const MemMapping<DIM>* tmp = children_[i];
      if (tmp->refCount_(-1) == 0)
	delete tmp;
    }

    delete[] children_;

    if (dist_ && dist_->refCount_(-1) == 0)
      delete dist_;
    
  }

  /**
   * New new constructor: if a dimension is not distributed, allocate it in a row major.
   *                  the dimension that is distributed, allocate it in a Tile layout
   *                  also always make the least significant dims non-distributed.
   */

  /*  MPIMemMapping (const typename Tuple<DIM>::Seq& tiling, int level, Order order, const Distribution<DIM>* dist) :
    MemMapping<DIM>(DIST, level, 0, level, tiling),dist_(dist)
  {
    dist_->refCount_(1);

    Shape<DIM> s (tiling[level]);
    int n_tiles = s.card();
    children_ = new const MemMapping<DIM>* [n_tiles];
    
    // calculate size of one tile at leaf level
    int tile_size = 1;
    Tuple<DIM> tsize=Tuple<DIM>::one;
    for (int i = 0; i < level; ++i){
      tile_size *= VectorOps<Tuple<DIM>, DIM>::selfProduct(tiling[i]);
      tsize = tsize*tiling[i];
    }
    
    Tuple<DIM> local_shape = Tuple<DIM>::one;
    Tuple<DIM> local_mask = Tuple<DIM>::zero;
    Tuple<DIM> dist_shape = s.size();

    //Tuple<DIM> dist_linearStep = s.linearStep();
    // find the dimensions that are not distributed from the most significant dim
    int ntiles = 1;
    int distDim;
    for(int i= 0; i<DIM; i++){
      ntiles *= s.size()[i];
      if( ntiles / dist->nPlaces()>0 && i>1){
	local_shape[i] = tiling[level][i];
	dist_shape[i]=1;
	local_mask[i]=1;
      }else{
	distDim = i;
      }
    }

    // calculate the dist linear step
    Tuple<DIM> dist_linearStep= Shape<DIM>(dist_shape).linearStep();
    for(int i=distDim+1; i<DIM; i++){
      dist_linearStep[i]=0;
    }
    
    int n_local_tiles = VectorOps<Tuple<DIM>, DIM>::selfProduct(local_shape) ;
    int local_tile_size=tile_size* n_local_tiles;
    int j = 0;
    Shape<DIM> localS(local_shape);
    Shape<DIM> localLeafS(tsize * local_shape);
    cout<<"n_local_tiles: "<< n_local_tiles<<" tsize: "<<tsize<<" local_shape: "<<local_shape<<endl;
    cout<<" local_tile_size: "<< local_tile_size<<" nplaces: "<<dist->nPlaces()<<endl;
    cout<<"localLeafS.linearStep() "<<localLeafS.linearStep()<<endl;
    for (typename Shape<DIM>::iterator i = s.begin(); i != s.end(); i++, j++) {
      int offsetx;
      //      cout<<"i: "<<*i<<" linearStep: "<<dist_linearStep<<" nplaces: "<<dist->nPlaces()<<endl;
      int k=  VectorOps<Tuple<DIM>, DIM>::dotProduct(*i, dist_linearStep)/dist->nPlaces();
      Tuple<DIM> pos_cur_level = local_mask * (*i);
      pos_cur_level = pos_cur_level * tsize;
      int localOffset = VectorOps<Tuple<DIM>, DIM>::dotProduct(pos_cur_level, localLeafS.linearStep());
      offsetx = k * local_tile_size +  localOffset;
      cout<<*i<<"offset: "<<offsetx<<" k: "<<k<<" localOffset: "<<localOffset<<" pos_cur_level: "<<pos_cur_level<<endl;
      MemMapping<DIM>* tmp = (this->level_ > 1) ? 
	(MemMapping<DIM>*) new LocalMemMapping<DIM> (level - 1, offsetx, level-1, tiling, order, (*i), &localLeafS.linearStep()) :
	(MemMapping<DIM>*) new LeafMemMapping<DIM> (offsetx, level-1, tiling, (*i) * tiling[0], &localLeafS.linearStep());
      tmp->refCount_(1);
      children_[j] = tmp;
    }
  }
  */  
  const MemMapping<DIM>* clone () const
  { 
    //GBDEBUG: for some reason this->dist_ is NULL
    //assert (this->dist_);
    
    Distribution<DIM>* dist = new CyclicDistribution<DIM>(MPI::nThreads());      
    return new MPIMemMapping<DIM> (this->tiling_, this->level_, TILE, dist) ;
  }

  virtual const MemMapping<DIM>* select (const MemMapping<DIM>** children, const Tuple<DIM>& new_tiling) const
  {
    typename Tuple<DIM>::Seq tmp_tiling;
    
    // adjust the tiling at the level of the children
    for (int i = 0; i < this->level(); ++i)
      tmp_tiling[i] = children[0]->tiling()[i];
    // adjust the tiling at the current level
    tmp_tiling[this->level()] = new_tiling;

    return new MPIMemMapping(*this, children, tmp_tiling);
  }

  virtual const MemMapping<DIM>& operator[] (int idx) const
  {
    assert (idx >= 0);
    assert (idx < (VectorOps<Tuple<DIM>, DIM>::selfProduct(this->tiling_[this->level_])));
    return *children_[idx];
  }

  /**
   * Virtual constructor, creates a new distribution according to a specified tiling
   */
  virtual const MemMapping<DIM>* create (typename Tuple<DIM>::Seq& tiling, 
					 const Distribution<DIM>& dist) const 
  {
    return new MPIMemMapping<DIM>(tiling, this->level_, this->order(), &dist);
  }

  /**
   * Virtual constructor, creates a new distribution according to a specified tiling
   */
  virtual const MemMapping<DIM>* create (typename Tuple<DIM>::Seq& tiling, 
					 const Distribution<DIM>& dist,
					 Order order) const 
  {
    return new MPIMemMapping<DIM>(tiling, this->level_, order, &dist);
  }
  
  virtual const MemMapping<DIM>* create (typename Tuple<DIM>::Seq& tiling) const 
  {
    Distribution <DIM>* tmp = new CyclicDistribution<DIM>;
    return create(tiling, *tmp);
  }

  virtual Order order() const 
  {
    return this->order_;
  }

  virtual Tuple<DIM> linearStep() const 
  {
    // not defined for the this distribution
    assert (false);
    return Tuple<DIM>::zero;
  }
  
  virtual int offset() const
  {
    // not defined for this type of distribution
    assert (false);
    return 0;
  }

private:
  
  /**
   * private constructor which is only used by the virtual 
   * factory method select().
   */
  MPIMemMapping (const MPIMemMapping& ld, 
		   const MemMapping<DIM>** children, 
		   const typename Tuple<DIM>::Seq tiling) :
    MemMapping<DIM>(ld.order(), ld.level(), 0, ld.nlevels_, tiling), 
    dist_(NULL),
    children_(children)
  {
    assert (children != NULL);
    // increment reference count for children
    int n_children = VectorOps<Tuple<DIM>, DIM>::selfProduct(tiling[this->level_]);
    //cout << "Here " << n_children << " " << tiling[this->level_] << endl;
    for (int i = 0; i < n_children; ++i) 
      children[i]->refCount_(1);
  }

  virtual void print_(ostream& ost, int indent = 0) const 
  {
    ost << "MPIMemMapping<" << DIM << ">(level=" << this->level_ << ")";
  }

  const MemMapping<DIM>** children_;
  
};

#endif /* __MPI_DISTRIBUTION_H__ */
