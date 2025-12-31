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
# Version: $Id: Makefile,v 1.50 2007/09/12 23:36:55 fraguela Exp $
# Authors: Christoph von Praun
#

include ../../config/make.def

CXXFLAGS += -g 
#CXXFLAGS += -pg -g -Wall 
#LDFLAGS += -pg
#CXXFLAGS += -O5 -DNDEBUG=1

PROGS = Test_HTA_add
PROGS += stencil
PROGS += Test_HTA_allocShell
PROGS += Test_HTA_map
PROGS += Test_HTA_map_1D
PROGS += Test_HTA_permute
PROGS += Test_HTA_flatten
PROGS += Test_HTA_flatten2
PROGS += Test_HTA_flatten3
PROGS += Test_HTA_matmul
PROGS += Test_HTA_reduce
PROGS += Test_HTA_matvecmul
#PROGS += Test_HTA_subref_multi
PROGS += Test_HTA_subref_multi2
PROGS += Test_HTA_subref_multi3
PROGS += Test_HTA_subref
PROGS += Test_HTA_mapReduce
PROGS += Test_HTA_lconv
PROGS += Test_HTA_dpermute
PROGS += Test_HTA_flatten_multilevel
PROGS += Test_HTA_flatten_multilevel2
#PROGS += Test_HTA_ft
PROGS += Test_HTA_binexpr
# PROGS += Test_HTA_collectives
PROGS += Test_HTA_StridedOp
PROGS += Test_HTA_heterogenous
#PROGS += Test_HTA_dpermute_3D
PROGS += Test_HTA_hmap
PROGS += Test_HTA_hmap2
PROGS += Test_HTA_reinterpret

clean::
	rm -rf ${PROGS}
