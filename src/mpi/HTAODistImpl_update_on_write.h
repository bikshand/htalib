#ifndef __HTA_O_DIST_IMPL_H__
#define __HTA_O_DIST_IMPL_H__

#include <cassert>
#include <iostream>
#include <functional>
#include <unistd.h>
#include "mpi/HTADistImpl.h"
#include "Overlap.h"
#include "NeighborList.h"
using namespace std;

/**
 * Overlaped Distributed HTA implementation based on MPI.
 */

template<class T, int DIM, typename TRAIT>
class HTAODistImpl : public HTADistImpl<T, DIM, TRAIT>
{
private: 
  typedef HTAImpl<T,DIM,TRAIT> base;
  Overlap<DIM> * ol_;  
  NeighborList<DIM> * nblist_;
public:
  /**
   *  Constructor. The same as HTADistImpl except for the overlap handling.
   */
  HTAODistImpl (size_t level,
		typename TRAIT::TypeTileImpl** data,
		const Shape<DIM>& s,
		const typename TRAIT::TypeAllocator& alloc,
		const MemMapping<DIM>* mmap,
		int home,
		Overlap<DIM>* ol=NULL,
		NeighborList<DIM> * nblist=NULL) :
    HTADistImpl<T, DIM, TRAIT>(level, data, s, alloc, mmap, home),
    ol_(ol),
    nblist_(nblist)
  {
    if(ol_){
      ol_->refCount_(1);
    }
    if(nblist_){
      nblist_->refCount_(1);
    }
  }
  

  ~HTAODistImpl(){
    if(ol_ &&ol_->refCount_(-1)==0){
      delete ol_;
    }
    if(nblist_ && nblist_->refCount_(-1)==0){
      delete nblist_;
    }
  }
  
  Overlap<DIM> * ol () const{
    return ol_;
  }

  Overlap<DIM> *& ol () {
    return ol_;
  }

  NeighborList<DIM> * nl () const{
    return nblist_;
  }
  
  void setNL (int len){
    if(nblist_ && nblist_->refCount_(-1)==0){
      delete nblist_;
    }
    nblist_ = new NeighborList<DIM> (len);
    nblist_->refCount_(1);
    for(int j=0; j<this->numTiles_; j++){
      int i = this->localTiles_[j];
      nblist_->create_NT_list(j, i, this->shape_, *ol_);
    }
  }

  inline int get_parent_idx(int cIdx)const 
  {
    if(ol_){
      return cIdx;
    }else if(this->parent__){
      Tuple<DIM> pos = this->memMap()[cIdx].leafPos();
      pos = pos/this->memMap()[0].leafSize(); //used to be cIdx

      Shape<DIM> pShape = this->parent().shape();
      return pShape.ord(pos);
    }else{
      return -1;
    }
  }


  //TODO: make set_send_on_write() and the other functions 
  // a call to their parent original OL-HTA. Pass pShape__ as a parameter.
  // this will reduce indirect visit. 
  inline int get_in_range_child_idx(int pIdx, bool * mask) const 
  {
    if(ol_ && (!mask || mask[pIdx])){
      return pIdx;
    }else if(this->parent__){
      Tuple<DIM> pos = this->parent().memMap()[pIdx].leafPos();
      pos = pos/this->parent().memMap()[0].leafSize();//used to be pIdx
      if( this->pShape__.contains(pos)){
	int ret= this->pShape__.ord(pos);
	if(!mask|| mask[ret]){
	  return ret;
	}
      }
    }
    return -1;
  }
      
   
  inline void set_send_on_write(bool *mask) const
  {
    const typename TRAIT::TypeImpl * parent;
    if(ol_){
      parent = this;
    }else if(this->parent__){
      parent = this->parent__;
    }else{
      return;
    }
    for(int i=0; i<parent->numTiles_; i++){
     

      int j = parent->localTiles_[i];
      int flag = get_in_range_child_idx(j, mask);
      if(flag >=0){
	//	parent->nl()->set_all_send_flag(i, 1);
	NT_list* nlist= parent->nblist_->get_list(i);
	for(int k=0; k<nlist->num_NT; k++){
	  NT_record * node = &nlist->NT_node[k];
	  int nt_pIdx = node->NT_index;
	  Tuple<DIM> pos = parent->nblist_->coord(node->position);
	  parent->post_send(j, nt_pIdx, pos);

	}
      }
    }
  }
  
  inline void set_recv_on_write(bool *mask) const
  { 
    const typename TRAIT::TypeImpl * parent;
    if(ol_){
      parent = this;
    }else if(this->parent__){
      parent = this->parent__;
    }else{
      return;
    }
    for(int i=0; i<parent->numTiles_; i++){
      int j =parent->localTiles_[i];
	
      NT_list* nlist= parent->nblist_->get_list(i);
      assert(nlist);
      for(int k=0; k< nlist->num_NT; k++){
	NT_record * node = &nlist->NT_node[k];
	int nt_pIdx = node->NT_index;
	int recvFrom = this->get_in_range_child_idx(nt_pIdx, mask);
	if(recvFrom >=0){
	  //	  parent->nblist_->set_one_recv_flag(i, k, 1);
	  int position = node->position;
	  Tuple<DIM> pos = parent->nl()->coord(position);
	  parent->post_recv(j, nt_pIdx, pos);
	}
	  
      }
    }
  }
  

  /*  inline void set_recv_on_read(bool *mask) const
  {  
    const typename TRAIT::TypeImpl * parent;
    if(ol_){
      parent = this;
    }else if(this->parent__){
      parent = this->parent__;
    }else{
      return;
    }
    for(int i=0; i<parent->numTiles_; i++){
      int j = parent->localTiles_[i];
      int flag = get_in_range_child_idx(j, mask);
      if(flag >=0){
	//post recv message
	NT_list * nlist = parent->nblist_->get_list(i);
	assert (nlist);
	for(int k=0; k< nlist->num_NT; k++){
	  NT_record * node = &nlist->NT_node[k];
	  if(node->recv_flag){
	    int nt_pIdx = node->NT_index;
	    int position = node->position;
	    Tuple<DIM> pos = parent->nl()->coord(position);
	    parent->post_recv(j, nt_pIdx, pos);
	  }
	}
	parent->nl()->set_all_recv_flag(i, 0);
      }
    }
  }

  inline void set_send_on_read(bool *mask) const
  {
    const typename TRAIT::TypeImpl * parent;
    if(ol_){
      parent = this;
    }else if(this->parent__){
      parent = this->parent__;
    }else{
      return;
    }

    for(int i=0; i<parent->numTiles_; i++){
      NT_list* nlist= parent->nblist_->get_list(i);
      for(int k=0; k<nlist->num_NT; k++){
	NT_record * node = &nlist->NT_node[k];
	int nt_pIdx = node->NT_index;
	int recvFrom = get_in_range_child_idx(nt_pIdx, mask);
	if(recvFrom >=0 && node->send_flag){
	  Tuple<DIM> pos = parent->nblist_->coord(node->position);
	  int j = parent->localTiles_[i];
	  parent->post_send(j, nt_pIdx, pos);
	  parent->nblist_->set_one_send_flag(i, k, 0);
	}
      }
    }
  }
  */
  void post_recv(int myIdx, int nIdx, Tuple<DIM> pos) const
  {
    assert (ol_);
    int dimension;
    int dir;
    // calcualte the position and size 
    // assume no diagonal neighbors.
    for(int i=0; i<DIM; i++){
      if(pos[i]){
	dimension = i;
	dir = pos[i];
	break;
      }
    }
    assert(dimension >=0);
    assert(dir == 1 || dir == -1);
    int ol_size = (dir==-1)? ol_->neg()[dimension]: ol_->pos()[dimension];

    Tuple<DIM> tsize = this->data_[myIdx]->shape().size();
    Tuple<DIM> size = tsize;
    size[dimension]=ol_size;
    int peer = this->dist()[nIdx];
    bool cont = false;
    Tuple<DIM> step =  this->memMap()[myIdx].linearStep();

    T * addrToRecv;
    Tuple<DIM> idxRecv = Tuple<DIM>::zero;
    if(dir == -1){
      idxRecv[dimension] = -ol_->neg()[dimension];//shape1[dimension];
    }else{
      idxRecv[dimension] = tsize[dimension];
    }
    
    //cout<<"recv from "<<nIdx <<" to "<<myIdx<<" tag: "<<myIdx<<" pos: "<<idxRecv<<" size: "<<size<<" ol_size "<<ol_size<<endl;
    addrToRecv = this->data_[myIdx]->raw()+VectorOps<Tuple<DIM>,DIM>::dotProduct(idxRecv, step);
    MPIExecutor<T,DIM>::post(RECEIVE, peer, addrToRecv, size, step, cont, myIdx);

  }
  
  
 void post_send(int myIdx, int nIdx, Tuple<DIM> pos) const
  {
    assert (ol_);
    int dimension;
    int dir;
    // calcualte the position and size 
    // assume no diagonal neighbors.
    for(int i=0; i<DIM; i++){
      if(pos[i]){
	dimension = i;
	dir = pos[i];
	break;
      }
    }
    assert(dimension >=0);
    assert(dir == 1 || dir == -1);
    int ol_size = (dir==-1)? ol_->pos()[dimension]: ol_->neg()[dimension]; // opposite of post recv

    Tuple<DIM> tsize = this->data_[myIdx]->shape().size();
    Tuple<DIM> size = tsize;
    size[dimension]=ol_size;
    int peer = this->dist()[nIdx];
    bool cont = false;
    Tuple<DIM> step =  this->memMap()[myIdx].linearStep();
    T * addrToSend;
    Tuple<DIM> idxSend = Tuple<DIM>::zero;
    if(dir == -1){
      idxSend[dimension] = 0;
    }else{
      idxSend[dimension] = tsize[dimension]-ol_->neg()[dimension];
    }
    //cout<<"send from "<<myIdx <<" to "<<nIdx<<" tag: "<<nIdx<<" pos: "<<idxSend<<endl;
    addrToSend= this->data_[myIdx]->raw()+VectorOps<Tuple<DIM>,DIM>::dotProduct(idxSend,step);
    MPIExecutor<T,DIM>::post(SEND, peer, addrToSend, size, step, cont, nIdx);
  }
   void set_on_write(bool * mask=NULL) const{
    /* empty
     */

  }

  void update_on_write(bool * mask=NULL) const{
    /* this is the update on write policy 
     * the function set_send_on_write() and set_recv_on_write are modified so that 
     * it immediately send and recevie updated data instead of set the bit 
     */
    Traits::Default::async();
    set_recv_on_write(mask);
    set_send_on_write(mask);
    Traits::Default::sync();

  }

  void update_on_read(bool * mask=NULL) const{
    
    /*  if( ol_&& ol_->needUpdate() || this->parent__&& this->parent__->ol()->needUpdate()){
      Traits::Default::async();
      set_recv_on_read(mask);
      set_send_on_read(mask);

      Traits::Default::sync();

      }*/
  }

  void setUpdate(bool update)const
  {
    if(ol_){
      ol_->setUpdate(update);
    }
  }
  typename TRAIT::TypeImpl& operator= (const typename TRAIT::TypeImpl & rhs) 
  {
    if(this->isLeaf()){
      if (this->isLocal()) { 
	//assert(rhs.isAvailable_());
	HTAImpl<T, DIM, TRAIT>::operator=(rhs);
      } 
      return *this;   
    }
    else{      
      // resort to implementation in the superclass
      rhs.update_on_read();
      Array<T, DIM, TRAIT>::operator=(rhs);
      TRAIT::barrier();
      set_on_write(); //JG: can be optimzed to detect wether 
                      //the write is to the shadow in regions or not.
      return this->actual_();
    }
  }

  
  typename TRAIT::TypeImpl& operator= (const T& rhs) 
  {
    if (this->isLocal()) {
      // owner computes
      HTAImpl<T, DIM, TRAIT>::operator=(rhs);
      if(this->memMap().order()==TILE || this->memMap().order()==DIST){
	set_on_write();
      }
      return *this;
    }
    else {
      // resort to implementation in the superclass
      Array<T, DIM, TRAIT>::map (Operator::cnst<T>(rhs), *this);
      TRAIT::barrier();
      set_on_write();
      return this->actual_();
    }
  }


  /*
   * to manually update the shadow regions so that it is consistent 
   */
  void sendUpdate(bool* idx) const
  {
    Overlap<DIM> * ol;
    if(ol_){
      ol = ol_;
    }else if(this->parent__){
      ol = this->parent__->ol_;
    }else{
      return;
    }
    bool tmp = ol->needUpdate();
    ol->setUpdate(true);
    this->set_send_on_read(idx);
    ol->setUpdate(tmp);      
  }

  void recvUpdate(bool* idx) const
  {
    Overlap<DIM> * ol;
    if(ol_){
      ol = ol_;
    }else if(this->parent__){
      ol = this->parent__->ol_;
    }else{
      return;
    }
    bool tmp = ol->needUpdate();
    ol->setUpdate(true);
    Traits::Default::async();
    this->set_recv_on_read(idx);
    Traits::Default::sync();
    ol->setUpdate(tmp);      
  }


  void update (bool * idx = NULL, int myDim = -1) const
  {
    switch(DIM){
    case 1:
      update1D_(this->dist(), myDim);
      break;
    case 2: 
      update2D_(this->dist(), myDim);
      break;
    case 3: 
      update3D_(this->dist(), myDim);
      break;
    case 4: {
      Overlap<DIM> * ol;
      if(ol_){
	ol = ol_;
      }else if(this->parent__){
	ol = this->parent__->ol_;
      }else{
	return;
      }
      bool tmp = ol->needUpdate();
      ol->setUpdate(true);
      update_on_write(idx);
      ol->setUpdate(tmp);
      
      break;
    }
    default:
      assert(false);
      
    }

  }
  
  void update1D_ (const Distribution<DIM>& dist, int myDim =-1) const{
    assert(DIM==1);

    const Tuple<DIM>& step = this->memMap()[0].linearStep();
    // iterate the whole tiles to find the ones that are local
    int xdim = this->shape().size()[0];
    Tuple<DIM> current;
    if(ol_->mode()==PERIODIC){
      if(myDim==0 || myDim ==-1){
	Traits::Default::async();
	
	for(int i=0; i< xdim; i++){
	  current[0]=i;
	  int ol_dir = -1;
	  send_recv_same_shadow_regions(current, dist, 0, ol_dir, step);
	  ol_dir = 1;
	  send_recv_same_shadow_regions(current, dist, 0, ol_dir, step);
	}
	Traits::Default::sync();
      }
    }else{
      assert(false);
    }
    
  }

  void update2D_ (const Distribution<DIM> & dist, int myDim =-1) const{
    assert(DIM==2);
    const Tuple<DIM>& step = this->memMap()[0].linearStep();
    int xdim = this->shape().size()[0];
    int ydim = this->shape().size()[1];
    Tuple<DIM> current;

    if(ol_->mode()==PERIODIC){
      int dim = 0;  // x dim
      if(myDim==dim || myDim ==-1){
	Traits::Default::async();
	for(int i=0; i<xdim; i++){
	  current[0]=i;
	  for(int j=0; j<ydim; j++){
	    current[1]=j;
	    int ol_dir = -1; // negative direction
	    send_recv_same_shadow_regions(current, dist, dim, ol_dir, step);
	    ol_dir = 1;
	    send_recv_same_shadow_regions(current, dist, dim, ol_dir, step);
	  }
	}
	Traits::Default::sync();
      }
      
      dim = 1; // y dim
      if(dim == myDim || myDim ==-1){

	Traits::Default::async();      
	
	for(int i=0; i<xdim; i++){
	  current[0]=i;
	  for(int j=0; j<ydim; j++){
	    current[1]=j;
	    int ol_dir = -1; // negative direction
	    send_recv_same_shadow_regions(current, dist, dim, ol_dir, step);
	    ol_dir = 1;
	    send_recv_same_shadow_regions(current, dist, dim, ol_dir, step);
	  }
	}
	Traits::Default::sync();
      }
    }else{
      // not implemented yet.
      assert(false);
    }
  }

  /** 
   * myDim: specify the update dimension. -1 means all dimensions need to
   * be updated
   */
  void update3D_ (const Distribution<DIM> & dist, int myDim=-1) const{
    assert(DIM==3);
    const Tuple<DIM>& step = this->memMap()[0].linearStep();
    int xdim = this->shape().size()[0];
    int ydim = this->shape().size()[1];
    int zdim = this->shape().size()[2];

    if(ol_->mode()==PERIODIC){
      switch(myDim){
      case 0:
	update_periodic_3D_(0, xdim, ydim, zdim, dist, step);
	break;
      case 1: 
	update_periodic_3D_(1, xdim, ydim, zdim, dist, step);
	break;
      case 2: 
	update_periodic_3D_(2, xdim, ydim, zdim, dist, step);
	break;
      case -1:
	//	update_periodic_3D_(0, xdim, ydim, zdim, dist, step);
	//	update_periodic_3D_(1, xdim, ydim, zdim, dist, step);
	//	update_periodic_3D_(2, xdim, ydim, zdim, dist, step);
	// Now test the 27 update part.
	update_periodic_27(xdim, ydim, zdim, dist, step);
	break;
      default: 
	assert(false);
      }

    }else{
      switch(myDim){
      case 0:
	update_non_periodic_3D_(0, xdim, ydim, zdim, dist, step);
	break;
      case 1:
	update_non_periodic_3D_(1, xdim, ydim, zdim, dist, step);
	break;	
      case 2:
	update_non_periodic_3D_(2, xdim, ydim, zdim, dist, step);
	break;
      case -1:
	update_non_periodic_3D_(0, xdim, ydim, zdim, dist, step);
	update_non_periodic_3D_(1, xdim, ydim, zdim, dist, step);
	update_non_periodic_3D_(2, xdim, ydim, zdim, dist, step);
	break;
      }
    }
  }

  void update_periodic_3D_ (const int dim, const int xdim, 
			    const int ydim, const int zdim, 
			    const Distribution<DIM>& dist, 
			    const Tuple<DIM>& step) const
  {
    
    Tuple<DIM> current;
    Traits::Default::async();      	
    for(int i=0; i<xdim; i++){
      current[0]=i;
      for(int j=0; j<ydim; j++){
	current[1]=j;
	for(int k=0; k<zdim; k++){
	  current[2]=k;
	  int ol_dir = -1; // negative direction
	  send_recv_same_shadow_regions(current, dist, dim, ol_dir, step);
	  ol_dir = 1;
	  send_recv_same_shadow_regions(current, dist, dim, ol_dir, step);
	}
      }
    }
    Traits::Default::sync();
  }
  
  void update_non_periodic_3D_(const int dim,const int xdim, 
			       const int ydim, const int zdim,  
			       const Distribution<DIM>& dist,
			       const Tuple<DIM>& step) const 
  {
    
    Tuple<DIM> current;
    int xstart, xend, ystart, yend, zstart, zend;
    xstart=ystart=zstart=0;
    xend=xdim;    
    yend=ydim;    
    zend=zdim;
    Traits::Default::async();      	
    int ol_dir = 1;
    switch(dim){
    case 0:
      xstart++;
      xend--;
      break;
    case 1:
      ystart++;
      yend--;
      break;
    case 2:
      zstart++;
      zend--;
      break;
    default:
      assert(false);
    }
    for(int i = 0; i<xend; i++){
      current[0]=i;
      for(int j = 0; j<yend; j++){
	current[1]=j;
	for(int k = 0; k<zend; k++){
	  current[2]=k;
	  send_recv_same_shadow_regions(current, dist, dim, ol_dir, step);
	}
      }
    }

    ol_dir = -1;
    for(int i = xstart; i<xdim; i++){
      current[0]=i;
      for(int j = ystart; j<ydim; j++){
	current[1]=j;
	for(int k = zstart; k<zdim; k++){
	  current[2]=k;
	  send_recv_same_shadow_regions(current, dist, dim, ol_dir, step);
	}
      }
    }

    Traits::Default::sync();
  }


  /** 
   * This function is to update the ghost regions for a given dimension and a given direction.
   * @parameters:
   * current: the current tuple being processed
   * dist: the distribution. It is used to calculate the neighbors in a given dim and dir.
   * dimension: the dimension wanted.
   * ol_dir: -1 for negative direction and 1 for positive direction
   * step: the linear step for each tile considering  the total size including ghost regions.
   * How it works: 
   * Given a dimension and a direction, we can identify only one neighbor, and its rank.
   * Then, the processor who owns the neighber should send the shadow-in data located in the negative 
   * direction or positive direction to the current node. The processor who owns the current node should 
   * receive the data from the neighbor and put it in the opposite direction. The ol_dir given 
   * is to describe the direction in the current node. (receiver side)
   * 
   * Note that for different dimension, the sizes of update regions are different because of the 
   * update for the diagonal shadows. 
   */
 
  void send_recv_same_shadow_regions (const Tuple<DIM>& current, 
				      const Distribution<DIM> &dist,
				      const int dimension,
				      const int ol_dir,
				      const Tuple<DIM>& step) const
  {
      //find the peer to send

      int ol_size = (ol_dir==-1)? ol_->neg()[dimension]: ol_->pos()[dimension];
      if(ol_size==0){
	return;
      }
      int size_dir;
      Tuple<DIM> nb = current;
      int ord = this->shape().ord(current);      
      Tuple<DIM> shape1 = this->data_[ord]->shape().size();
      Tuple<DIM> shape2 = shape1+ol_->pos()+ol_->neg();
      Tuple<DIM> size= shape1;

      size_dir = this->shape().size()[dimension];
      
      nb[dimension]= (nb[dimension]+ol_dir+ size_dir) % size_dir;
      int nb_ord = this->shape().ord(nb);
      

      if(this->data_[ord]->isLocal()){
	int peer = dist[nb_ord];
	bool cont =  false;
	T * addrToRecv;
	Tuple<DIM> idxRecv = Tuple<DIM>::zero;
	size[dimension]= ol_size;
	switch(dimension){
	case 0:{
	  if(ol_dir == -1){
	    idxRecv[0]= -ol_->neg()[0];
	  }else{
	    idxRecv[0]=shape1[0];
	  }
	  break;
	}
	case 1:{
	  size[0]=shape2[0];
	  int neg0=ol_->neg()[0];
	  if(ol_dir ==-1){
	    idxRecv[0]=-neg0;
	    idxRecv[1]=-ol_->neg()[1];
	  }else{
	    idxRecv[0]=-neg0;
	    idxRecv[1]= shape1[1];
	  }
	  break;
	}
	case 2:{
	  size[0]=shape2[0];
	  size[1]=shape2[1];
	  
	  int neg0=ol_->neg()[0];
	  int neg1=ol_->neg()[1];
	  if(ol_dir ==-1){
	    idxRecv[0]= -neg0;
	    idxRecv[1]= -neg1;
	    idxRecv[2]= -ol_->neg()[2];
	  }else{
	    idxRecv[0]=-neg0;
	    idxRecv[1]= -neg1;
	    idxRecv[2]=shape1[2];
	  }
	}
	}
	addrToRecv = this->data_[ord]->raw()+VectorOps<Tuple<DIM>,DIM>::dotProduct(idxRecv, step);
	MPIExecutor<T,DIM>::post(RECEIVE, peer, addrToRecv, size, step, cont);
      }
      if(this->data_[nb_ord]->isLocal()){
	int host = dist[ord];
	bool cont =  false;
	T * addrToSend;
	Tuple<DIM> idxSend = Tuple<DIM>::zero;
	size[dimension]= (ol_dir==-1)? ol_->neg()[dimension]: ol_->pos()[dimension];
	switch(dimension){
	case 0:{
	  
	  if(ol_dir ==-1){
	    idxSend[0] = shape1[0]-ol_->pos()[0];
	  }else{
	    idxSend[0]= 0;
	  }
	  break;
	}
	case 1:{ // y dimension
	  size[0]=shape2[0];
	  int neg0 = ol_->neg()[0];
	  if(ol_dir ==-1){
	    idxSend[0]=-neg0;
	    idxSend[1]=shape1[1]-ol_->pos()[1];
	  }else{
	    idxSend[0]= -neg0;
	  }
	  
	  break;
	}
	case 2:{ // z dimension
	  size[0]=shape2[0];
	  size[1]=shape2[1];
	  
	  int neg0=ol_->neg()[0];
	  int neg1=ol_->neg()[1];
	  if(ol_dir ==-1){
	     idxSend[0]=-neg0;
	     idxSend[1]= -neg1;
	     idxSend[2]=shape1[2]-ol_->pos()[2];
	  }else{
	    idxSend[0]= -neg0;
	    idxSend[1]= -neg1;
	  }
	}
	}
	addrToSend = this->data_[nb_ord]->raw()+VectorOps<Tuple<DIM>,DIM>::dotProduct(idxSend, step);
	MPIExecutor<T,DIM>::post(SEND,host, addrToSend, size, step, cont);
      }
  }

  void 	update_periodic_27(const int xdim, const int ydim, const int zdim, 
			   const Distribution<DIM> &dist, 
			   const Tuple<DIM>& step)const
  {
    
    Tuple<DIM> current;
    Traits::Default::async();      	
    for(int i=0; i<xdim; i++){
      current[0]=i;
      for(int j=0; j<ydim; j++){
	current[1]=j;
	for(int k=0; k<zdim; k++){
	  current[2]=k;
	  // 6 plane exchanges
	  send_recv_same_shadow_regions_plane(current, dist, 0, -1, step);
	  send_recv_same_shadow_regions_plane(current, dist, 0, 1, step);
	  send_recv_same_shadow_regions_plane(current, dist, 1, -1, step);
	  send_recv_same_shadow_regions_plane(current, dist, 1, 1, step);
	  send_recv_same_shadow_regions_plane(current, dist, 2, -1, step);
	  send_recv_same_shadow_regions_plane(current, dist, 2, 1, step);
	  // 12 thread-like exchanges
	  for(int m=0; m<DIM; m++){
	    send_recv_same_shadow_regions_thread(current, dist, m, 1, 1, step);
	    send_recv_same_shadow_regions_thread(current, dist, m, -1, 1, step);
	    send_recv_same_shadow_regions_thread(current, dist, m, 1, -1, step);
	    send_recv_same_shadow_regions_thread(current, dist, m, -1, -1, step);
	  }
	  // 8 dot-like exchanges
	  send_recv_same_shadow_regions_dot(current, dist, 1, 1, 1, step);
	  send_recv_same_shadow_regions_dot(current, dist, 1, 1, -1, step);
	  send_recv_same_shadow_regions_dot(current, dist, 1, -1, 1, step);
	  send_recv_same_shadow_regions_dot(current, dist, 1, -1, -1, step);
	  send_recv_same_shadow_regions_dot(current, dist, -1, 1, 1, step);
	  send_recv_same_shadow_regions_dot(current, dist, -1, 1, -1, step);
	  send_recv_same_shadow_regions_dot(current, dist, -1, -1, 1, step);
	  send_recv_same_shadow_regions_dot(current, dist, -1, -1, -1, step);
	}
      }
    }
    Traits::Default::sync();
  }

/**
 * this function will send and receive true size of shadow regions from the 
 * orthogonal neighbors. It does not consider the neighbors on the diagonals. 
 * The shadow regions exchanges will never overlap so that the communication 
 * can be fully overlapped.
 */

void send_recv_same_shadow_regions_plane (const Tuple<DIM>& current, 
					  const Distribution<DIM> &dist,
					  const int dimension,
					  const int ol_dir,
					  const Tuple<DIM>& step) const
{
  //find the peer to send

  int ol_size = (ol_dir==-1)? ol_->neg()[dimension]: ol_->pos()[dimension];
  if(ol_size==0){
    return;
  }

  Tuple<DIM> nb = current;
  int ord = this->shape().ord(current);      
  Tuple<DIM> shape1 = this->data_[ord]->shape().size();
  Tuple<DIM> size= shape1;
  size[dimension]= ol_size;
  
  int size_dir = this->shape().size()[dimension];
  
  nb[dimension]= (nb[dimension]+ol_dir+ size_dir) % size_dir;
  int nb_ord = this->shape().ord(nb);
  
  
  if(this->data_[ord]->isLocal()){
    int peer = dist[nb_ord];
    bool cont =  false;
    T * addrToSend;
    Tuple<DIM> idxSend = Tuple<DIM>::zero;

    
    if(ol_dir == -1){
      idxSend[dimension]= 0;
    }else{
      idxSend[dimension]= shape1[dimension]-ol_->pos()[dimension];
    }
    
    addrToSend = this->data_[ord]->raw()+VectorOps<Tuple<DIM>,DIM>::dotProduct(idxSend, step);
    MPIExecutor<T,DIM>::post(SEND, peer, addrToSend, size, step, cont);
  }
  if(this->data_[nb_ord]->isLocal()){
    int host = dist[ord];
    bool cont =  false;
    T * addrToRecv;
    Tuple<DIM> idxRecv = Tuple<DIM>::zero;
    if(ol_dir == -1){
      idxRecv[dimension]=shape1[dimension];
    }else{
      idxRecv[dimension]=-ol_->pos()[dimension];//JG: is it a pos?
    }
    
    addrToRecv = this->data_[nb_ord]->raw()+VectorOps<Tuple<DIM>,DIM>::dotProduct(idxRecv, step);
    MPIExecutor<T,DIM>::post(RECEIVE, host, addrToRecv, size, step, cont);
  }
}

/** 
 * This function is in charge of thread like boundary regions' exchange with the neighbors 
 * on the diagonal plane (like shoulders). 
 */

void send_recv_same_shadow_regions_thread(const Tuple<DIM>& current,
					  const Distribution<DIM> &dist,
					  const int dimension,
					  const int bit1,
					  const int bit2,
					  const Tuple<DIM>& step) const

{
  // check the overlapped regions. For example, in x dimension, the overlap on 
  // y,z dimensions should both be non-zero in order to proceed.
  // assume that all overlapped regions are not zeros.
  int nelem =  VectorOps<Tuple<DIM>,DIM>::selfProduct(ol_->neg());
  assert( nelem!=0);
  nelem =  VectorOps<Tuple<DIM>,DIM>::selfProduct(ol_->pos());
  assert( nelem!=0);
  assert( DIM==3);
  assert (bit1 ==1 || bit1 == -1);
  assert (bit2 ==1 || bit2 == -1); 
  // find four neighbors (in 3D case).
  int dim1, dim2;
  Tuple<DIM> hsize = this->shape().size();
  int ord = this->shape().ord(current);      
  
  Tuple<DIM> shape1 = this->data_[ord]->shape().size();
  Tuple<DIM> size = shape1;
  Tuple<DIM> ol;
 
  switch(dimension){
  case 0: 
    dim1 =1;
    dim2 =2;
    break;
  case 1:
    dim1=0;
    dim2=2;
    break;
  case 2:
    dim1=0;
    dim2=1;
    break;
  default:
    assert(false);
  }
  
  ol[dim1]= (bit1==1)? ol_->pos()[dim1]: ol_->neg()[dim1];
  ol[dim2]= (bit2==1)? ol_->pos()[dim2]: ol_->neg()[dim2];
  
  size[dim1]=ol[dim1];
  size[dim2]=ol[dim2];
  Tuple<DIM> nb = current;
  
  nb[dim1]= (nb[dim1]+bit1+hsize[dim1])%hsize[dim1];
  nb[dim2]= (nb[dim2]+bit2+hsize[dim2])%hsize[dim2];
  int nb_ord = this->shape().ord(nb);
  if(this->data_[ord]->isLocal()){
    int peer = dist[nb_ord];
    bool cont = false;
    T * addrToSend;
   
    Tuple<DIM> idxSend = Tuple<DIM>::zero;
    if(bit1 ==1){
      idxSend[dim1]= shape1[dim1]-ol[dim1];
    }else{
      idxSend[dim1]= 0;
    }
    if(bit2 ==1){
      idxSend[dim2]= shape1[dim2]-ol[dim2];
    }else{
      idxSend[dim2]= 0;
    }

    addrToSend = this->data_[ord]->raw()+VectorOps<Tuple<DIM>,DIM>::dotProduct(idxSend, step);
    MPIExecutor<T,DIM>::post(SEND, peer, addrToSend, size, step, cont);
  }
  if(this->data_[nb_ord]->isLocal()){
    int host = dist[ord];
    bool cont = false;
    T * addrToRecv;
    
    Tuple<DIM> idxRecv = Tuple<DIM>::zero;
    if(bit1==1){
      idxRecv[dim1]=-ol[dim1];
    }else{
      idxRecv[dim1]=shape1[dim1];
    }
    if(bit2==1){
      idxRecv[dim2]=-ol[dim2];
    }else{
      idxRecv[dim2]=shape1[dim2];
    }


    addrToRecv = this->data_[nb_ord]->raw()+VectorOps<Tuple<DIM>,DIM>::dotProduct(idxRecv, step);
    MPIExecutor<T,DIM>::post(RECEIVE, host, addrToRecv, size, step, cont);
  }
}


void send_recv_same_shadow_regions_dot(const Tuple<DIM>& current, 
				       const Distribution<DIM> &dist,
				       const int bit1,
				       const int bit2,
				       const int bit3,
				       const Tuple<DIM>& step) const
{
  assert(DIM==3);
  int nelem = VectorOps<Tuple<DIM>,DIM>::selfProduct(ol_->neg());
  assert (nelem !=0);
  nelem= VectorOps<Tuple<DIM>,DIM>::selfProduct(ol_->pos());
  assert (nelem!=0);
  assert (bit1 ==1 || bit1 == -1);
  assert (bit2 ==1 || bit2 == -1);
  assert (bit3 ==1 || bit3 == -1);
  Tuple<DIM> hsize = this->shape().size();
  int ord = this->shape().ord(current);      
  
  Tuple<DIM> shape1 = this->data_[ord]->shape().size();
  Tuple<DIM> ol;
  ol[0]=(bit1==1)?ol_->pos()[0]: ol_->neg()[0];
  ol[1]=(bit2==1)?ol_->pos()[1]: ol_->neg()[1];
  ol[2]=(bit3==1)?ol_->pos()[2]: ol_->neg()[2];
  Tuple<DIM> size=ol;
  Tuple<DIM> nb;
  nb[0]=(current[0]+bit1+hsize[0])%hsize[0];
  nb[1]=(current[1]+bit2+hsize[1])%hsize[1];
  nb[2]=(current[2]+bit3+hsize[2])%hsize[2];
  int nb_ord = this->shape().ord(nb);
  if(this->data_[ord]->isLocal()){
    int peer = dist[nb_ord];
    bool cont = false;
    T * addrToSend;
   
    Tuple<DIM> idxSend;
    if(bit1 ==1){
      idxSend[0]= shape1[0]-ol[0];
    }else{
      idxSend[0]= 0;
    }
    if(bit2 ==1){
      idxSend[1]= shape1[1]-ol[1];
    }else{
      idxSend[1]= 0;
    }
    if(bit3 ==1){
      idxSend[2]= shape1[2]-ol[2];
    }else{
      idxSend[2]=0;
    }
    addrToSend = this->data_[ord]->raw()+VectorOps<Tuple<DIM>,DIM>::dotProduct(idxSend, step);
    MPIExecutor<T,DIM>::post(SEND, peer, addrToSend, size, step, cont);
  }
  if(this->data_[nb_ord]->isLocal()){
    int host = dist[ord];
    bool cont = false;
    T * addrToRecv;
    
    Tuple<DIM> idxRecv;
    if(bit1==1){
      idxRecv[0]=-ol[0];
    }else{
      idxRecv[0]=shape1[0];
    }
    if(bit2==1){
      idxRecv[1]=-ol[1];
    }else{
      idxRecv[1]=shape1[1];
    }
    if(bit3==1){
      idxRecv[2]=-ol[2];
    }else{
      idxRecv[2]=shape1[2];
    }
    
    addrToRecv = this->data_[nb_ord]->raw()+VectorOps<Tuple<DIM>,DIM>::dotProduct(idxRecv, step);
    MPIExecutor<T,DIM>::post(RECEIVE, host, addrToRecv, size, step, cont);
  }
}


  /**
   *  Overlapped version of lconv3D_
   */
   static void lconv3D_ (const T w0, const T w1, const T w2, const T w3,
			const typename TRAIT::TypeImpl& arg,
			typename TRAIT::TypeImpl& dst)
  {
    assert (DIM == 3);
    assert (arg.shape().step() == Tuple<DIM>::one);
    assert (dst.shape().step() == Tuple<DIM>::one);
    
    const Tuple<DIM> step_arg = arg.memMapping__->linearStep() * arg.shape().step();
    int step_arg_0 = step_arg[0];
    int step_arg_1 = step_arg[1];
    
    //int step_arg_2 = step_arg[2];
    assert(step_arg[2] == 1);
    
    const Tuple<DIM> step_dst = dst.memMapping__->linearStep() * dst.shape().step();
    int step_dst_0 = step_dst[0];
    int step_dst_1 = step_dst[1];

    int size_0 = arg.shape().size()[0]; // most significant
    int size_1 = arg.shape().size()[1];
    int size_2 = arg.shape().size()[2];
    
    double u1[size_2+2];
    double u2[size_2+2];
    
    const T* const a = arg.raw();
    T* const d = dst.raw();
    
    for (int i = 0; i < size_0; i++) {
      for (int j = 0; j < size_1 ; j++) {
	
        for (int k = 0; k < size_2+2; k++) {
	  // can the compiler hoist + k from the index computation here ?
	  u1[k] = 
	    a[i * step_arg_0    + (j-1) * step_arg_1 + k] + 
	    a[i * step_arg_0   + (j+1) * step_arg_1 + k] + 
	    a[(i-1) * step_arg_0 + j * step_arg_1    + k] + 
	    a[(i+1) * step_arg_0 + j * step_arg_1    + k];
	  u2[k] = 
	    a[(i-1) * step_arg_0 + (j-1) * step_arg_1 + k] +
	    a[(i-1) * step_arg_0 + (j+1) * step_arg_1 + k] + 
	    a[(i+1) * step_arg_0 + (j-1) * step_arg_1 + k] + 
	    a[(i+1) * step_arg_0 + (j+1) * step_arg_1 + k];
	}
	
        for (int k = 0; k < size_2 ; k++) {
	  d[i * step_dst_0  + j * step_dst_1 + k] = 
	    w0 * a[i * step_arg_0 + j * step_arg_1 + k]  +
	    w1 * (u1[k+1] + a[i * step_arg_0 + j * step_arg_1 + k-1] + a[i * step_arg_0 + j * step_arg_1 + k+1]) +
	    w2 * (u2[k+1] + u1[k] + u1[k+2]) +
	    w3 * (u2[k] + u2[k+2]);
	}
      }
    }
  }


  inline typename TRAIT::TypeImpl* scalarAt (const Shape<DIM>& s) const 
  {
    return base::scalarAt(s);
  }

  inline T& scalarAt (const Tuple<DIM>& t) const
  {
    if(this->isLeaf()){
      return base::scalarAt_leaf_(t);
    }
    else {
      assert (this->level() > 0);
      assert (this->shape().low() == Tuple<DIM>::zero);
      assert (this->shape().step() == Tuple<DIM>::one);
      Order ord = this->memMap().order();
      
      switch (ord) {
      case DIST:
      case TILE: {
	Tuple<DIM> tiles = this->shape().size();
	Tuple<DIM> linear_size_scalarAt = this->memMap().leafSize();
	Tuple<DIM> tile_idx, rest_idx;
	
	for (int i = 0; i < DIM; ++i) {
	  int size = linear_size_scalarAt[i] / tiles[i];
	  tile_idx[i]= t[i] / size;
	  rest_idx[i]= t[i] % size;
	}
	
	typename TRAIT::TypeTileImpl* tile = tileAt(tile_idx);
	
	T& ret = tile->isLocal() ?  tile->scalarAt(rest_idx) : HTADistImpl<T,DIM,TRAIT>::dummyLocation_;//should be dummyLocation_

	if (this->home() == -1)	 
	  {
	    MPI_Bcast (&ret, 1, MPI::type<T>(), tile->home(), MPI_COMM_WORLD);
	  }
	return ret;
      }
      case ROW: 
      case COL: 
      default: {
	assert (!this->isDistributed());
	assert (ord == ROW); 
	//	Tuple<DIM> linear_size_scalarAt = this->memMap().leafSize();
	//	assert (t >= Tuple<DIM>::zero && t < linear_size_scalarAt); // bounds check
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


  void print_ (ostream& ost, int isOverlapped=0)const
  {
    
    if(this->isLeaf()){
      if(isOverlapped){
	printOverlap_(ost);
      }else{
	printLeaf_(this->shape().size(), this->raw(), ost);
      }
    }
    else { 
      // let all threads advance to this point, otherwise we might print data 
      // that is not yet initialized  (by other threads)
      int ol = 0;
      if(ol_){
	ol = 1;
      }
      for (typename Shape<DIM>::iterator i = this->shape_.begin(); i != this->shape_.end(); ++i) {
	Tuple<DIM> t = *i;
	typename TRAIT::TypeTileImpl* tile = tileAt(t);
	if (tile->isLocal()) { 
	  sleep( MPI::myThread());
	  tile->print_(ost, ol);
	  ost << endl;
	}
      }
    }
  }
      

  void printLeaf_ (const Tuple<DIM>& leafSize, T* ptr, ostream& ost) const{
    assert (this->isAvailable_());
    HTA_DEBUG (2, "HTAImpl<LEVEL=0>::print_ this=" << this << " data_=" << this->data_);
    switch(DIM){
    case 1:{
      for(int i=0; i<leafSize[0]; i++){
	ost<< ptr[i]<<"\t";
      }
      break;
    }
    case 2:{
      int mod = this->memMap().linearStep()[0];
      
      for(int i=0; i<leafSize[0]; i++){
	for(int j=0; j<leafSize[1]; j++){
	  int ord = i*mod+j;
	  ost << ptr[ord] << "\t";
	}
	ost<<endl;
      }
      break;
    }
    case 3:{

      int lda = this->memMap().linearStep()[0];
      int ldb = this->memMap().linearStep()[1];
      
      for(int i=0; i<leafSize[0]; i++){
	for(int j=0; j<leafSize[1]; j++){
	  for(int z=0; z<leafSize[2]; z++){
	    
	    int ord = i*lda+j*ldb+z;
	    ost << ptr[ord] << "\t";
	  }
	  ost << endl;
	}
	ost << endl;
      }
      break;
    }
    case 4:{
      int lda = this->memMap().linearStep()[0];
      int ldb = this->memMap().linearStep()[1];
      int ldc = this->memMap().linearStep()[2];
      
      for(int i=0; i<leafSize[0]; i++){
	for(int j=0; j<leafSize[1]; j++){
	  for(int z=0; z<leafSize[2]; z++){
	    for(int m=0; m<leafSize[3]; m++){
	      int ord = i*lda+j*ldb+z*ldc+m;
	      ost << ptr[ord] << "\t";
	    }
	    ost << endl;
	  }
	  ost << endl;
	}
	ost<<endl;
      }
      break;
    }
    }
  }


  
  void printOverlap_ (ostream& ost) const{
    assert (this->isAvailable_());
    
    HTA_DEBUG (2, "HTAImpl<LEVEL=0>::print_ this=" << this << " data_=" << this->data_);
    T* ptr = this->raw();
    int offset = VectorOps<Tuple<DIM>,DIM>::dotProduct(ol_->neg(), this->memMap().linearStep());
    ptr = ptr -offset;
    Tuple<DIM> leafSize = this->shape().size()+ol_->pos()+ol_->neg();
    printLeaf_(leafSize, ptr, ost);
  }
  
    
}; // clase HTAODistImpl

#endif //__HTA_O_DIST_IMPL_H__
