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
 * Version: $Id: Test_HelloWorld.cpp,v 1.2 2006/02/12 18:41:50 vonpraun Exp $
 * Authors: Ganesh Bikshandi
 */

#define TESTNAME "HelloWorld"
#ifdef NDEBUG
#warning Testing without assertions!
#endif

#include "htalib_upc.h"

using namespace std;

int run() {
  cout << "Starting thread-" << UPC::myThread() << " of total " << UPC::nThreads() << " threads." << endl;
  cout << TESTNAME << " PASSED" << endl;
  return 0;
}

int upc_main( int argc, char** argv) {
  return run();
}
