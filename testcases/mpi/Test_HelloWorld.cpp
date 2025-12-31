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
 * Version: $Id: Test_HelloWorld.cpp,v 1.3 2006/04/26 18:53:01 vonpraun Exp $
 * Authors: Ganesh Bikshandi
 */

#define TESTNAME "HelloWorld"
#ifdef NDEBUG
#warning Testing without assertions!
#endif

#include "htalib_mpi.h"

using namespace std;

int run() {
  cout << "Starting thread-" << MPI::myThread() << " of total " << MPI::nThreads() << " threads." << endl;
  cout << TESTNAME << " PASSED on " << MPI::nThreads() << " processors." << endl;
  return 0;
}

int main( int argc, char** argv) {
   MPI::init(&argc, &argv);
   run();
   MPI::finalize();
   return 0;
}
