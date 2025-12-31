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
 * Version: $Id: MPIRequest.h,v 1.12 2007/10/14 11:12:44 fraguela Exp $
 * Authors: Ganesh Bikshandi, Christoph von Praun
 */

#ifndef  __MPI_REQUEST_H__
#define  __MPI_REQUEST_H__

#include "MPI.h"
#include "util/Copy.h"

using namespace std;

enum MPIOperation { SEND, RECEIVE }; 

template<typename T, int DIM>
class MPIRequest {

public:

  MPIRequest() : type_(MPI::type<T>())
  {}
  
  // ----------------- initialization ------------------

  void init (MPIOperation kind, int peer, T* addr, const Tuple<DIM>& size, const Tuple<DIM>& step, bool contiguous = false, int tag = 0) 
  {
    kind_ = kind;
    peer_ = peer;
    linearSize_ = VectorOps<Tuple<DIM>, DIM>::selfProduct(size);
    addr_ = addr;
    size_ = size;
    step_ = step;
    tag_  = tag;
    //buf_ = contiguous ? addr : builtinBuf_;
    buf_ = contiguous ? addr : NULL;

#ifndef NDEBUG
    if (!contiguous) {
	if (linearSize_ >= MAX_SIZE_)
	    HTA_WARN(0, "MPIRequest::init size=" << linearSize_ << " MAX_SIZE=" << MAX_SIZE_);  
        //cout << "GBDEBUG " << linearSize_ << " " << MAX_SIZE_ << endl;
	assert (linearSize_ < MAX_SIZE_);
    }
#endif
    HTA_DEBUG(3, "MPIRequest::init cont=" << contiguous << " size=" << linearSize_);
    
    assert (addr != NULL);
    assert (linearSize_ > 0);
  }

  MPIOperation kind () const
  {
    return kind_;
  }

  void issue (bool blocking) 
  {
    if (blocking)
      issueSync_();
    else 
      issueAsync_();
  }
  
  void wait() 
  {
    MPI_Status status;
    MPI_Wait (&request_, &status); 
    // if request is a receive, then copy the buffer
    if (kind_ == RECEIVE) 
      copyOut_();

    if (addr_ != buf_)
      delete [] buf_;
    buf_ = NULL;
  }

private:

  static const unsigned  MAX_SIZE_ = 8000000;

  /* peer processors (receiver for send, sender for receive) */
  int peer_;
  int linearSize_;
  T* addr_;
  Tuple<DIM> step_;
  Tuple<DIM> size_;
  T* buf_;
  MPIOperation kind_;
  int tag_;
//  T builtinBuf_ [MAX_SIZE_];
  MPI_Request request_;
  const MPI_Datatype type_;

  void issueSync_ ()
  { MPI_Status status;

    if (addr_ != buf_)
      buf_ = static_cast<T *>(alloca(sizeof(T) * linearSize_)); //new  T [linearSize_];

    assert (buf_ != NULL);    
   
//    cout << " IssueSYnc 1.1 " << kind_ << endl; 
    switch (kind_) {
    case SEND:
      copyIn_();
      HTA_DEBUG(3, "MPIRequest::send proc-" << MPI::myThread() << " to proc-" << peer_ <<  " size=" << linearSize_);
      MPI_Send (buf_, linearSize_, type_, peer_, tag_, MPI_COMM_WORLD);
      break;
    case RECEIVE: 
      HTA_DEBUG(3, "MPIRequest::receive proc-" << MPI::myThread() << " to proc-" << peer_ <<  " size=" << linearSize_);
      MPI_Recv (buf_, linearSize_, type_, peer_, tag_, MPI_COMM_WORLD, &status);
      copyOut_();
      break;
    }
//    cout << " IssueSYnc 1.2 " << endl; 


    //if (addr_ != buf_)
    //  delete [] buf_;

    buf_ = NULL;
  }

  void issueAsync_ ()
  { 
    if (addr_ != buf_)
       buf_ = new  T [linearSize_];
    
    assert (buf_ != NULL);
    
    switch (kind_) {
    case SEND:
      copyIn_();
      HTA_DEBUG(3, "MPIReques::isend proc-" << MPI::myThread() << " to proc-" << peer_ <<  " size=" << linearSize_);
      MPI_Isend (buf_, linearSize_, type_, peer_, tag_, MPI_COMM_WORLD, &request_);
      break;
    case RECEIVE:  
      HTA_DEBUG(3, "MPIReques::ireceive proc-" << MPI::myThread() << " to proc-" << peer_ <<  " size=" << linearSize_);
      MPI_Irecv (buf_, linearSize_, type_, peer_, tag_, MPI_COMM_WORLD, &request_);
      break;
    }
  }

  /* copies data from the buffer to the array */
  void copyOut_ ()
  {
    if (addr_ != buf_)
      CopyOps<T, DIM>::copyTileBuf(addr_, buf_, size_, step_, false);
  }
  
  /* copies data from the array to the buffer */
  void copyIn_ ()
  {   
    if (addr_ != buf_)
      CopyOps<T, DIM>::copyTileBuf(addr_, buf_, size_, step_, true); 
  }
  
};

#endif  /* __MPI_REQUEST_H__ */
