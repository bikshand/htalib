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
 * Version: $Id: AbstractMPIExecutor.h,v 1.1 2006/05/22 16:49:46 vonpraun Exp $
 * Authors: Ganesh Bikshandi, Christoph von Praun
 */

#ifndef __ABSTRACT_MPI_EXECUTOR_H__
#define __ABSTRACT_MPI_EXECUTOR_H__

#include <set>

#include "util/Finalizable.h"

class AbstractMPIExecutor : public Finalizable {

public:

  static void syncAll () 
  {
    for (set<AbstractMPIExecutor*>::iterator it = items_.begin(); it != items_.end(); ++it)
      (*it)->sync();
  }

protected:
  
  AbstractMPIExecutor () 
  {
    items_.insert(this);
  }

  virtual ~AbstractMPIExecutor () 
  {
    items_.erase(this);
  }

  /**
   * wait for all pending requests and enable sync mode
   */
  virtual void sync () = 0;

  virtual void finalize () 
  {
    sync ();
  }

private:

  static set<AbstractMPIExecutor*> items_;

};

set<AbstractMPIExecutor*> AbstractMPIExecutor::items_;



#endif /* __ABSTRACT_MPI_EXECUTOR_H__ */
