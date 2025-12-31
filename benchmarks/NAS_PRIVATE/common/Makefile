#####################################################################
#                     I.B.M. CONFIDENTIAL                           #
#      (c) COPYRIGHT IBM CORP. 2005 ALL RIGHTS RESERVED.            #
#                                                                   #
#                LICENSED MATERIALS-PROPERTY OF IBM.                #
#                                                                   #
#####################################################################

#
# Version: $Id: Makefile,v 1.2 2007/08/16 16:12:03 fraguela Exp $
# Author: Christoph von Praun
#

CC = gcc
CFLAGS = -O3 -funroll-loops
CCC = g++
CCFLAGS = -O3 -funroll-loops -Wno-non-template-friend  -fpermissive
INCLUDE = -I. 

.SUFFIXES:
.SUFFIXES: .c .cpp .o

.c.o:$<
	$(CC) $(CFLAGS) $(INCLUDE) -c $<

.cpp.o:$<
	$(CCC) $(CCFLAGS) $(INCLUDE) -c $<

all: c_randdp.o

clean:
	rm -f *.o *.exe *~

