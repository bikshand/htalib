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
 * Version: $Id: MPIRequest.h,v 1.8.2.3 2007/05/10 18:58:22 jiaguo Exp $
 * Authors: Ganesh Bikshandi, Christoph von Praun
 */

#ifndef  __MPI_REQUEST_H__
#define  __MPI_REQUEST_H__

#include "MPI.h"

using namespace std;

enum MPIOperation { SEND, RECEIVE }; 
int eventFlag=0;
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
   if(eventFlag){
	timer_start(18);
   }
    MPI_Wait (&request_, &status); 
   if(eventFlag){
	timer_stop(18);
    }
    // if request is a receive, then copy the buffer
    if (kind_ == RECEIVE) 
      copyOut_();
    if (addr_ != buf_)
      delete [] buf_;
    buf_ = NULL;
  }

private:

  static const int  MAX_SIZE_ = 8000000;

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
  { 
    if (addr_ != buf_)
      buf_ = new  T [linearSize_];
    assert (buf_ != NULL);
    MPI_Status status;
   
//    cout << " IssueSYnc 1.1 " << kind_ << endl; 
    switch (kind_) {
    case SEND:
      copyIn_();
      HTA_DEBUG(0, "MPIRequest::send proc-" << MPI::myThread() << " to proc-" << peer_ <<  " size=" << linearSize_);
      MPI_Send (buf_, linearSize_, type_, peer_, tag_, MPI_COMM_WORLD);
      break;
    case RECEIVE: 
      HTA_DEBUG(0, "MPIRequest::receive proc-" << MPI::myThread() << " to proc-" << peer_ <<  " size=" << linearSize_);
      MPI_Recv (buf_, linearSize_, type_, peer_, tag_, MPI_COMM_WORLD, &status);
      copyOut_();
      break;
    }
//    cout << " IssueSYnc 1.2 " << endl; 

    if (addr_ != buf_)
      delete [] buf_;
    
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
      HTA_DEBUG(0, "MPIReques::isend proc-" << MPI::myThread() << " to proc-" << peer_ <<  " size=" << linearSize_);
      MPI_Isend (buf_, linearSize_, type_, peer_, tag_, MPI_COMM_WORLD, &request_);
      break;
    case RECEIVE:  
      HTA_DEBUG(0, "MPIReques::ireceive proc-" << MPI::myThread() << " to proc-" << peer_ <<  " size=" << linearSize_);
      MPI_Irecv (buf_, linearSize_, type_, peer_, tag_, MPI_COMM_WORLD, &request_);
      break;
    }
  }

  /* copies data from the buffer to the array */
  void copyOut_ ()
  {
    if (addr_ == buf_)
      return;

    switch (DIM) {
    case 1:
      assert (false);
      break;
    case 2:
      //assert (false);
      copyOut2D_();
      break;
    case 3:
      copyOut3D_();
      break;
    case 4:
      copyOut4D_();
      break;
    default:
      assert(false);
      break;
    }
  }
  
  /* copies data from the array to the buffer */
  void copyIn_ ()
  {   
//    cout << "copyIn 1.1 " << endl; 
    if (addr_ == buf_)
      return;

//    cout << "copyIn 1.2" << endl; 
    switch (DIM) {
    case 1:
      assert (false);
      break;
    case 2:
      copyIn2D_();
      break;
    case 3:
      copyIn3D_();
      break;
    case 4:
      copyIn4D_();
      break;
    default:
      assert(false);
      break;
    }
    //cout << "copyIn 1.3" << endl; 
  }
  
  void copyOut4D_ ()
  {
    assert (DIM == 4);
    assert (addr_ != buf_);

    int size_0 = size_[0];
    int step_0 = step_[0];
    
    int size_1 = size_[1];
    int step_1 = step_[1];
    
    int size_2 = size_[2];
    int step_2 = step_[2]; 

    int size_3 = size_[3];
    int step_3 = step_[3]; 

    int l = 0;
    for (int k = 0; k < size_0; ++ k)  
      for (int j = 0; j < size_1; ++ j)
	for (int i = 0; i < size_2; ++ i)
	  for (int m = 0; m < size_3; ++m)
	    addr_[m * step_3 + i * step_2 + j * step_1 + k * step_0] = buf_[l++];
    
    // index check for the communication buffer
    assert (l == linearSize_);
    // index check for the array
    assert ((size_2-1) * step_2 + (size_1-1) * step_1 + (size_0-1) * step_0 < size_0 * step_0);
  }
  

  void copyOut3D_ ()
  {
    assert (DIM == 3);
    assert (addr_ != buf_);

    int size_0 = size_[0];
    int step_0 = step_[0];
    
    int size_1 = size_[1];
    int step_1 = step_[1];
    
    int size_2 = size_[2];
    int step_2 = step_[2]; 

    int l = 0;

    //    cout <<  "step "<< step_ << endl;
    for (int k = 0; k < size_0; ++ k)  
      for (int j = 0; j < size_1; ++ j)
	for (int i = 0; i < size_2; ++ i)       
	  addr_[i + j * step_1 + k * step_0] = buf_[l++];

    // index check for the communication buffer
    assert (l == linearSize_);
    // index check for the array
    assert ((size_2-1) * step_2 + (size_1-1) * step_1 + (size_0-1) * step_0 < size_0 * step_0);
  }
  
 void copyIn4D_ ()
  {
    assert (DIM == 4);
    assert (addr_ != buf_);

    int size_0 = size_[0];
    int step_0 = step_[0];
    
    int size_1 = size_[1];
    int step_1 = step_[1];
    
    int size_2 = size_[2];
    int step_2 = step_[2]; 

    int size_3 = size_[3];
    int step_3 = step_[3]; 

    int l = 0;
    for (int k = 0; k < size_0; ++ k)  
      for (int j = 0; j < size_1; ++ j)
	for (int i = 0; i < size_2; ++ i)
	  for (int m = 0; m < size_3; ++ m)
	  buf_[l++] = addr_[m * step_3 + i * step_2 + j * step_1 + k * step_0];

    // index check for the communication buffer
    assert (l == linearSize_);
    // index check for the array
    assert (size_2-1 * step_2 + size_1-1 * step_1 + size_0-1 * step_0 < size_0 * step_0); 
  }


  void copyIn3D_ ()
  {
    assert (DIM == 3);
    assert (addr_ != buf_);

    int size_0 = size_[0];
    int step_0 = step_[0];
    
    int size_1 = size_[1];
    int step_1 = step_[1];
    
    int size_2 = size_[2];
    int step_2 = step_[2]; 

    int l = 0;
    for (int k = 0; k < size_0; ++ k)  
      for (int j = 0; j < size_1; ++ j)
	for (int i = 0; i < size_2; ++ i) 
	  buf_[l++] = addr_[i + j * step_1 + k * step_0];

    // index check for the communication buffer
    assert (l == linearSize_);
    // index check for the array
    assert (size_2-1 * step_2 + size_1-1 * step_1 + size_0-1 * step_0 < size_0 * step_0); 
  }

  void copyIn2D_ ()
  {
    assert (DIM == 2);
    assert (addr_ != buf_);

    int size_0 = size_[0];
    int step_0 = step_[0];
    
    int size_1 = size_[1];
    int step_1 = step_[1];
  
    int l = 0;
  
    //cout << "copyIn 1.1 " << endl;
    for (int k = 0; k < size_0; ++ k)  
      for (int j = 0; j < size_1; ++ j)
	  buf_[l++] = addr_[j * step_1 + k * step_0];
    //cout << "copyIn 1.2 " << endl;

    // index check for the communication buffer
    assert (l == linearSize_);
    // index check for the array
    assert (size_1-1 * step_1 + size_0-1 * step_0 < size_0 * step_0); 
  }

  void copyOut2D_()
  {
    assert (DIM == 2);
    assert (addr_ != buf_);

    int size_0 = size_[0];
    int step_0 = step_[0];
    
    int size_1 = size_[1];
    int step_1 = step_[1];
  
    int l = 0;
  
    //cout << "copyIn 1.1 " << endl;
    for (int k = 0; k < size_0; ++ k)  
      for (int j = 0; j < size_1; ++ j)
	  addr_[j * step_1 + k * step_0]=buf_[l++];
    //cout << "copyIn 1.2 " << endl;

    // index check for the communication buffer
    assert (l == linearSize_);
    // index check for the array
    assert (size_1-1 * step_1 + size_0-1 * step_0 < size_0 * step_0);
  }

};

#endif  /* __MPI_REQUEST_H__ */
