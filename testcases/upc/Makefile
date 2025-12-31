#
# IBM SOFTWARE DISCLAIMER 
# 
# This file is part of htalib, a library for hierarchically tiled arrays.
# Copyright (c) 2005 IBM Corporation.
# 
# Permission to use, copy, modify and distribute this software for
# any noncommercial purpose and without fee is hereby granted,
# provided that this copyright and permission notice appear on all
# copies of the software. The name of the IBM Corporation may not be
# used in any advertising or publicity pertaining to the use of the
# software. IBM makes no warranty or representations about the
# suitability of the software for any purpose.  It is provided "AS
# IS" without any express or implied warranty, including the implied
# warranties of merchantability, fitness for a particular purpose and
# non-infringement.  IBM shall not be liable for any direct,
# indirect, special or consequential damages resulting from the loss
# of use, data or projects, whether in an action of contract or tort,
# arising out of or in connection with the use or performance of this
# software.  
# 

#
# To compile and link a program named named Test_hello
#    make PROG=Test_hello [DLEVEL=0] [WLEVEL=0]
#
# Version: $Id: Makefile,v 1.13 2006/02/24 14:10:12 vonpraun Exp $
# Authors: Christoph von Praun
#

include ../../config/upc.def
include ../../config/make.def

HTA_DLEVEL=0
HTA_WLEVEL=0

PROGS =  Test_HelloWorld
PROGS += Test_HTA_add
PROGS += Test_HTA_permute
PROGS += Test_UPC_1
PROGS += Test_HTA_reduce
PROGS += Test_HTA_matmul
PROGS += Test_HTA_matvecmul
PROGS += Test_HTA_alloc
PROGS += Test_HTA_mapReduce
PROGS += Test_HTA_flatten2

all: all main.o

clean::
	rm -rf ${PROGS}

