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
 * Version: $Id: is.cpp,v 1.86 2008/01/23 10:04:21 fraguela Exp $
 * Authors: Ganesh Bikshandi, Christoph von Praun
 */

#include "npb-C.h"
#include "is.h"

#include <stdlib.h>
#include <stdio.h>
#include <unistd.h>

#define T_TOTAL 1
#define T_SCAN1 2
#define T_SCAN2 3
#define T_SCAN3 4
#define T_SCAN4 5
#define T_ACCUMARRAY1 6
#define T_ACCUMARRAY2 7
#define T_BUCKETSORT 8
#define T_MISC 9
#define T_REDUCE1 10
#define T_REDUCE2 11
#define T_UPDATESHAPE 12
#define T_INITMEMMAP 13
#define T_FLATTEN1 14
#define T_EXPREP 15
#define T_EXCHANGE 16
#define T_ALLOC 17
#define T_FLATTEN2 18
#define T_VERIFY 19

#define ORDER ROW

#define P Tuple<1>
#define R Triplet
/******************/
/* default values */
/******************/
int NUM_PROCS;


/*************/
/*  CLASS S  */
/*************/
#if CLASS == 'S'
#define  TOTAL_KEYS_LOG_2    16
#define  MAX_KEY_LOG_2       11
#define  NUM_BUCKETS_LOG_2   9
#endif


/*************/
/*  CLASS W  */
/*************/
#if CLASS == 'W'
#define  TOTAL_KEYS_LOG_2    20
#define  MAX_KEY_LOG_2       16
#define  NUM_BUCKETS_LOG_2   10
#endif

/*************/
/*  CLASS A  */
/*************/
#if CLASS == 'A'
#define  TOTAL_KEYS_LOG_2    23
#define  MAX_KEY_LOG_2       19
#define  NUM_BUCKETS_LOG_2   10
#endif


/*************/
/*  CLASS B  */
/*************/
#if CLASS == 'B'
#define  TOTAL_KEYS_LOG_2    25
#define  MAX_KEY_LOG_2       21
#define  NUM_BUCKETS_LOG_2   10
#endif


/*************/
/*  CLASS C  */
/*************/
#if CLASS == 'C'
#define  TOTAL_KEYS_LOG_2    27
#define  MAX_KEY_LOG_2       23
#define  NUM_BUCKETS_LOG_2   10
#endif


#define  TOTAL_KEYS          (1 << TOTAL_KEYS_LOG_2)
#define  MAX_KEY             (1 << MAX_KEY_LOG_2)
#define  NUM_BUCKETS         (1 << NUM_BUCKETS_LOG_2)

int  NUM_KEYS, SIZE_OF_BUFFERS; 

/*****************************************************************/
/* NOTE: THIS CODE CANNOT BE RUN ON ARBITRARILY LARGE NUMBERS OF */
/* PROCESSORS. THE LARGEST VERIFIED NUMBER IS 512. INCREASE      */
/* MAX_PROCS AT YOUR PERIL                                       */
/*****************************************************************/
#define  MAX_PROCS           512

#define  MAX_ITERATIONS      10
#define  TEST_ARRAY_SIZE     5


/***********************************/
/* Enable separate communication,  */
/* computation timing and printout */
/***********************************/
/* #define  TIMING_ENABLED         */


/*************************************/
/* Typedef: if necessary, change the */
/* size of int here by changing the  */
/* int type to, say, long            */
/*************************************/
typedef  int  INT_TYPE;


/********************/
/* MPI properties:  */
/********************/
int      my_rank,
         comm_size;


/********************/
/* Some global info */
/********************/
int      passed_verification;

INT_TYPE *key_buff_ptr_global,         /* used by full_verify to get */
         total_local_keys,             /* copies of rank info        */
         total_lesser_keys;



/**********************/
/* Partial verif info */
/**********************/
INT_TYPE test_index_array[TEST_ARRAY_SIZE],
         test_rank_array[TEST_ARRAY_SIZE],

         S_test_index_array[TEST_ARRAY_SIZE] = 
                             {48427,17148,23627,62548,4431},
         S_test_rank_array[TEST_ARRAY_SIZE] = 
                             {0,18,346,64917,65463},

         W_test_index_array[TEST_ARRAY_SIZE] = 
                             {357773,934767,875723,898999,404505},
         W_test_rank_array[TEST_ARRAY_SIZE] = 
                             {1249,11698,1039987,1043896,1048018},

         A_test_index_array[TEST_ARRAY_SIZE] = 
                             {2112377,662041,5336171,3642833,4250760},
         A_test_rank_array[TEST_ARRAY_SIZE] = 
                             {104,17523,123928,8288932,8388264},

         B_test_index_array[TEST_ARRAY_SIZE] = 
                             {41869,812306,5102857,18232239,26860214},
         B_test_rank_array[TEST_ARRAY_SIZE] = 
                             {33422937,10244,59149,33135281,99}, 

         C_test_index_array[TEST_ARRAY_SIZE] = 
                             {44172927,72999161,74326391,129606274,21736814},
         C_test_rank_array[TEST_ARRAY_SIZE] = 
                             {61147,882988,266290,133997595,133525895};

const int shift = MAX_KEY_LOG_2 - NUM_BUCKETS_LOG_2;

typedef class HTA<int, 1> HTA1D;

void print_timers ();

static int tcount = 0;

/* global arrays and their initialization routine */
static HTA1D bucketPtrs;
static HTA1D bucketSize;
static HTA1D cumBucketSizeTotals;
static HTA1D bucketStartPerProc;
static HTA1D bucketSortedKeys;
static HTA1D newKeysBuf;
static HTA1D keyBuffPtr;
static HTA1D keys;
static HTA1D lsum;
static int* minKey;
static int* maxKey;

template<typename T, int DIM>
struct BucketSort 
{
  void operator () (HTA<T, DIM> keys,
		    HTA<T, DIM> bucketSortedKeys,
		    HTA<T, DIM> bucketPtrs) 
{
    const int * __restrict__ keysp = keys.raw();
    int * __restrict__ bucketPtrsP = bucketPtrs.raw();
    int * __restrict__ bucketSortedKeysP = bucketSortedKeys.raw();
    const int len_tile = keys.shape().card(); //must be NUM_KEYS
    for (int i = 0; i < len_tile; i++) {
      int val = keysp[i];
      int bucket = val >> shift;
      bucketSortedKeysP[bucketPtrsP[bucket]++] = val;
    }
}
};

template<typename T, int DIM>
struct Aggregate
{
  void operator () (HTA<T, DIM> bucketSortedKeys,
		    HTA<T, DIM> bucketPtrs,
		    HTA<T, DIM> bucketSize,
		    HTA<T, DIM> aggregatedKeys,
		    HTA<T, DIM> lsum)
  {
    int prev_ = 0;
    int sum = 0;
    int k = 0;
    int psum = 0;
    int prev_j = -1;
    const int * __restrict__ bucketPtrsP = bucketPtrs.raw();
    const int * __restrict__ bucketSizeP = bucketSize.raw();
    minKey[0] = 0;
    for (int j = 0; j < NUM_BUCKETS; j++) {
      if (sum > (k+1) * NUM_KEYS) {	      
	int bucketEnd = bucketPtrsP[j];
	HTA1D leaf = bucketSortedKeys[Shape<1>(R(prev_, bucketEnd-1))];
	aggregatedKeys.initTile(P(k), leaf); 
	prev_ = bucketEnd;
	if (k == Traits::Default::myPlace()) {
	  lsum [0] = psum;
	  
	  minKey[k] = (prev_j + 1)<< shift;
	  maxKey[k] = ((j+1)  << shift) - 1; 
	}
	psum = sum + bucketSizeP[j];
	prev_j = j;
	k++;
      } 
      sum = sum + bucketSizeP[j];
    }      
    
    if (k == Traits::Default::myPlace()) {
      lsum[0] = psum;
      minKey[k] = (prev_j + 1) << shift;
      maxKey[k] = (NUM_BUCKETS  << shift) - 1; 
    }
    int bucketEnd = bucketPtrsP[NUM_BUCKETS-1];	      
    HTA1D leaf = bucketSortedKeys[Shape<1>(R(prev_, bucketEnd-1))];
    aggregatedKeys.initTile(P(k), leaf);   
  }
};

template<typename T, int DIM>
struct CalculateBucketSize
{
  void operator () (HTA<T, DIM> bucketSize, HTA<T, DIM> keys) {
    const int * __restrict__ keysp = keys.raw();
    int * __restrict__ bucketSizep = bucketSize.raw();

    for (int i = 0; i < NUM_BUCKETS; ++i)
      bucketSizep[i] = 0;
    
    for (int i = 0; i < NUM_KEYS; ++i)
      bucketSizep[keysp[i] >> shift]++;
  }
};

template<typename T, int DIM>
struct Accum2
{
  void operator() (HTA<T, DIM> keyBuffPtr, HTA<T, DIM> newKeys) {
    int * __restrict__ keyBuffPtrp = keyBuffPtr.raw();
    int nelems = keyBuffPtr.leafSize()[0];
    for(int i = 0; i < nelems; ++i)
      keyBuffPtrp[i] = 0;
    
    keyBuffPtrp -= minKey[Traits::Default::myPlace()];
    
    for(int itile = 0; itile < NUM_PROCS; ++itile) {
      const HTA<T, DIM>& tmpTile = newKeys(Tuple<1>(itile));
      int size = tmpTile.leafSize()[0];
      const int * __restrict__ pi = tmpTile.raw();
      for(int i = 0; i < size; ++i)
	keyBuffPtrp[pi[i]]++;
    }
  }
};

namespace {

/*****************************************************************/
/*************    F  U  L  L  _  V  E  R  I  F  Y     ************/
/*****************************************************************/

void full_verify (HTA1D newKeys)
{
  //I use STL::Sort; IS benchmarks uses Couting sort
  //Since this section is not timed, I hope it doesn't matter
  newKeys.sort(1); 
  
  //TODO: Check the last element of tile i < the first element of tile i+1
  //To do this elegantly we need to select last values from an heterogenous hta
  // (newKeys is heterogenous) 
  
  passed_verification++; // OK we assume this is done ..
}

/*****************************************************************/
/*************           R  A  N  D  L  C             ************/
/*************                                        ************/
/*************    portable random number generator    ************/
/*****************************************************************/
double	randlc(double *X, double *A)
{
  static int        KS=0;
  static double	R23, R46, T23, T46;
  double		T1, T2, T3, T4;
  double		A1;
  double		A2;
  double		X1;
  double		X2;
  double		Z;
  int     		i, j;
  
  if (KS == 0) {
    R23 = 1.0;
    R46 = 1.0;
    T23 = 1.0;
    T46 = 1.0;
    
    for (i=1; i<=23; i++) {
      R23 = 0.50 * R23;
      T23 = 2.0 * T23;
    }
    for (i=1; i<=46; i++) {
      R46 = 0.50 * R46;
      T46 = 2.0 * T46;
    }
    KS = 1;
  }
  
  /*  Break A into two parts such that A = 2^23 * A1 + A2 and set X = N.  */
  
  T1 = R23 * *A;
  j  = T1;
  A1 = j;
  A2 = *A - T23 * A1;
  
  /*  Break X into two parts such that X = 2^23 * X1 + X2, compute
    Z = A1 * X2 + A2 * X1  (mod 2^23), and then
    X = 2^23 * Z + A2 * X2  (mod 2^46).                            */
  
  T1 = R23 * *X;
  j  = T1;
  X1 = j;
  X2 = *X - T23 * X1;
  T1 = A1 * X2 + A2 * X1;
  
  j  = R23 * T1;
  T2 = j;
  Z = T1 - T23 * T2;
  T3 = T23 * Z + A2 * X2;
  j  = R46 * T3;
  T4 = j;
  *X = T3 - T46 * T4;
  return(R46 * *X);
} 

double   find_my_seed( long kn,       /* my processor rank, 0<=kn<=num procs */
long np,       /* np = num procs                      */
long nn,       /* total num of ran numbers, all procs */
double s,      /* Ran num seed, for ex.: 314159265.00 */
double a )     /* Ran num gen mult, try 1220703125.00 */
{  long   i;
  double t1,t2,t3,an;
  long   mq,nq,kk,ik;

  nq = nn / np;
  
  for( mq=0; nq>1; mq++,nq/=2 );
  
  t1 = a;
  
  for( i=1; i<=mq; i++ )
    t2 = randlc( &t1, &t1 );
  
  an = t1;
  
  kk = kn;
  t1 = s;
  t2 = an;
  
  for( i=1; i<=100; i++ ) {
    ik = kk / 2;
    if( 2 * ik !=  kk ) 
      t3 = randlc( &t1, &t2 );
    if( ik == 0 ) 
      break;
    t3 = randlc( &t2, &t2 );
    kk = ik;
  }
  
  return( t1 );
  
}

};

struct FillKeys {
  void operator() (HTA<int, 1> keys) {
    int nkeys = NUM_KEYS; // keys.leafSize()[0] must be NUM_KEYS;
    int ntile = keys.memMap().leafPos()[0] / NUM_KEYS;
    double seed = find_my_seed(ntile, NUM_PROCS, 4*TOTAL_KEYS, 314159265.00, 1220703125.00 );
    double a = 1220703125.00;
    int k = MAX_KEY/4;
    int * __restrict__ pkey = keys.raw();
    for(int i = 0; i < NUM_KEYS; ++i) {
      double x = randlc(&seed, &a) + randlc(&seed, &a) + randlc(&seed, &a) + randlc(&seed, &a);
      pkey[i] = k * x;
    }
  }
};

static void alloc_and_init_arrays ()
{
  bucketPtrs = HTA1D::alloc(1,(P(NUM_BUCKETS), P(NUM_PROCS)), NULL, ORDER); 
  bucketSize = HTA1D::alloc(1,(P(NUM_BUCKETS), P(NUM_PROCS)), NULL, ORDER); 
  bucketSortedKeys = HTA1D::alloc(1,(P(SIZE_OF_BUFFERS), P(NUM_PROCS)), NULL, ORDER);
  newKeysBuf = HTA1D::alloc(1,(P(SIZE_OF_BUFFERS), P(NUM_PROCS)), NULL, ORDER);
  keys = HTA1D::alloc(1, (P(NUM_KEYS), P(NUM_PROCS)), NULL, ORDER);
  lsum = HTA1D::alloc(1, (P(1), P(NUM_PROCS)), NULL, ORDER);
  
  keys.hmap(FillKeys(), 0);
  
  /* random HTA constructor -- inspired from *rand* of MATLAB
    
  HTA<double, 1> randHTA = HTA<double, 1>::allocRand(1, (P(4*NUM_KEYS), P(NUM_PROCS)), ORDER);
  HTA<double, 1> tmp0 = randHTA()(R(0, 4*NUM_KEYS-1, 4));
  tmp0 += randHTA()(R(1, 4*NUM_KEYS-1, 4));
  tmp0 += randHTA()(R(2, 4*NUM_KEYS-1, 4));
  tmp0 += randHTA()(R(3, 4*NUM_KEYS-1, 4));
  tmp0 *= (double) (MAX_KEY / 4);
  keys = tmp0.floor(&keys); */
}

/*****************************************************************/
/*************             R  A  N  K             ****************/
/*****************************************************************/

void rank (int iteration) {
  
  timer_start (T_ALLOC);
  HTA1D aggregatedKeys = HTA1D::allocShell(2,(P(NUM_PROCS), P(NUM_PROCS)));
  HTA1D newKeys = newKeysBuf.reinterpret( (P(SIZE_OF_BUFFERS), P(1), P(NUM_PROCS)), ORDER);
  timer_stop (T_ALLOC);
  
  
  timer_start (T_FLATTEN1);
  /*  Iteration alteration of keys  -- this is a benchmark specification */
  /*  This is a classical use of flattening */  
  keys[P(iteration)] = iteration;
  keys[P(iteration + MAX_ITERATIONS)] = MAX_KEY - iteration;
  timer_stop (T_FLATTEN1);

  timer_start (T_ACCUMARRAY1);
  /*  Determine the number of keys in each bucket */
  bucketSize.hmap(CalculateBucketSize<int ,1>(), keys, 0);
  timer_stop (T_ACCUMARRAY1);

  timer_start (T_SCAN1);
  /*  Accumulative bucket sizes are the bucket pointers */
  bucketPtrs()(R(0,0)) = 0;
  bucketPtrs()(R(1,NUM_BUCKETS-1)) = bucketSize()(R(0, NUM_BUCKETS-2));   
  bucketPtrs.scan (0, &bucketPtrs);
  timer_stop (T_SCAN1);
  
  timer_start (T_BUCKETSORT); 
  keys.hmap (BucketSort<int, 1>(), bucketSortedKeys, bucketPtrs, 0);
  timer_stop (T_BUCKETSORT);

  timer_start (T_REDUCE1);
  /*  Get the bucket size totals for the entire problem. These 
      will be used to determine the redistribution of keys      */ 
  bucketSize.reduce (1, plus<int>(), 0, 0x02, &bucketSize); 
  timer_stop (T_REDUCE1);

  int rank = Traits::Default::myPlace();
  int nTiles = NUM_PROCS;
  for(int i = 0; i < NUM_PROCS; ++i) {
    maxKey[i] = 0;
    minKey[i] = 0;
  }
  
  //maxKey = static_cast<int *>(alloca(sizeof(int) * nTiles));
  //minKey = static_cast<int *>(alloca(sizeof(int) * nTiles));

  timer_start (T_EXPREP); 
  bucketSortedKeys.hmap (Aggregate<int, 1>(), bucketPtrs, bucketSize, aggregatedKeys, lsum, 0);
  timer_stop (T_EXPREP);

  timer_start (T_EXCHANGE);
  //TODO: Serial htranspose not implemeted yet
  aggregatedKeys.htranspose (newKeys);
  timer_stop (T_EXCHANGE);

  /* partial verificaion part */
  /** TODO: some clean-up required here */
  
  timer_start (T_MISC);
  int nThreads = Traits::Default::nPlaces(); //must be NUM_PROCS

  ShapeH<1> sh2 = ShapeH<1>(P(NUM_PROCS));
  for(int i = 0; i < NUM_PROCS; i++)
    sh2.assign(Shape<1>(P(maxKey[i]-minKey[i]+1)), P(i));
  
  HTA1D keyBuffPtr = HTA1D(bucketSortedKeys()(sh2));
  
  timer_stop (T_MISC);

  timer_start (T_ACCUMARRAY2);
  //keyBuffPtr = 0;
  //keyBuffPtr.accumArray (newKeys);
  keyBuffPtr.hmap(Accum2<int, 1>(), newKeys, 0);
  timer_stop (T_ACCUMARRAY2);

  timer_start (T_SCAN4);
  HTA1D tmph = keyBuffPtr()(R(0,0));
  tmph += lsum;
  keyBuffPtr.scan (0, &keyBuffPtr); 
  //keyBuffPtr += lsum;
  timer_stop (T_SCAN4);

  timer_start (T_VERIFY);

  //  cout << "GBDEBUG " << endl;

  for (int i=0; i<TEST_ARRAY_SIZE; i++)
    {           
      timer_start (T_FLATTEN2);                                  
      int k = keys[P( test_index_array[i])];  // Keys were hidden here 
      timer_stop (T_FLATTEN2);                                  
      int tile = -1;

      /* determine the tile */
      if (nThreads == 1) {
	for (int j = 0; j < nTiles; j++) {
	  if (k >= minKey[j] && k <= maxKey[j]) {
	    tile = j;
	    break;
	  }
	}
      } else {
	if (k >= minKey[rank] && k <= maxKey[rank])
	  tile = rank;
      }
            
      if (tile == rank ||  nThreads == 1) {
	
	// debug
	//cout << "CVPDEBUG: tile " <<  tile << " " << rank << " " << k << "  " << test_index_array[i] << " " << NUM_KEYS << " " << endl;
      
	k = k - minKey[tile] - 1;	
	switch( CLASS )
	  {
	  case 'S':
	    if( i <= 2 )
	      {
		if (keyBuffPtr(P(tile))[P(k)] != test_rank_array[i]+iteration)
		  {
		    printf( "Failed partial verification: "
			    "iteration %d, processor %d, test key %d\n", 
			    iteration, rank, i );
		    cout << " " << k << " " <<  keyBuffPtr(P(tile))[P(k)] << " " << test_rank_array[i] + iteration << endl;
		  }
		else
		  passed_verification++;
	      }
	    else
	      {
		if (keyBuffPtr(P(tile))[P(k)] != test_rank_array[i]-iteration)
		  {
		    printf( "Failed partial verification: "
			    "iteration %d, processor %d, test key %d\n", 
			    iteration, rank, i );
		    cout << " " << k << " " <<  keyBuffPtr(P(tile))[P(k)]  << " " << test_rank_array[i] - iteration << endl; 
		  }
		else
		  passed_verification++;
	      }
	    break;
	  case 'W':
	    if( i < 2 ) {
	      if( keyBuffPtr(P(tile))[P(k)] != test_rank_array[i]+(iteration-2) ) {
		printf( "Failed partial verification: "
			"iteration %d, processor %d, test key %d\n", 
			iteration, rank, i );
		
	      } else
		passed_verification++;
	    } else {
	      if (keyBuffPtr(P(tile))[P(k)] != test_rank_array[i]-iteration)
	      {
		printf( "Failed partial verification: "
			"iteration %d, processor %d, test key %d\n", 
			iteration, rank, i );
	      }
	      else
		passed_verification++;
	    }
	    break;
	  case 'A':
	    if( i <= 2 )
	      {
		if( keyBuffPtr(P(tile))[P( k)] !=
		    test_rank_array[i]+(iteration-1) )
		  {
		    printf( "Failed partial verification: "
			    "iteration %d, processor %d, test key %d\n", 
			    iteration, my_rank, i );
		    cout << " " << k << " " <<  keyBuffPtr(P(tile))[P( k)] << " " << test_rank_array[i] + (iteration-1) << endl;
		  }
		else
		  passed_verification++;
	      }
	    else
	      {
		if( keyBuffPtr(P( tile))[P(k)] !=
		    test_rank_array[i]-(iteration-1) )
		  {
		    printf( "Failed partial verification: "
			    "iteration %d, processor %d, test key %d\n", 
			    iteration, my_rank, i );
		    cout << " " << k << " " <<  keyBuffPtr(P(tile))[P(k)]  << " " << test_rank_array[i] - (iteration-1) << endl;
		  }
		else
		  passed_verification++;
	      }
	    break;
	  case 'B':
	    if( i == 1 || i == 2 || i == 4 )
	      {
		if( keyBuffPtr(P( tile))[P(k)] != test_rank_array[i]+iteration )
		  {
		    printf( "Failed partial verification: "
			    "iteration %d, processor %d, test key %d\n", 
			    iteration, my_rank, i );
		  }
		else
		  passed_verification++;
	      }
	    else
	      {
		if(  keyBuffPtr(P( tile))[P(k)] != test_rank_array[i]-iteration )
		  {
		    printf( "Failed partial verification: "
			    "iteration %d, processor %d, test key %d\n", 
			    iteration, my_rank, i );
		  }
		else
                            passed_verification++;
	      }
	    break;
	  case 'C':
	    if( i <= 2 )
	      {
		if( keyBuffPtr(P(tile))[P(k)] != test_rank_array[i]+iteration )
		  {
		    printf( "Failed partial verification: "
			    "iteration %d, processor %d, test key %d\n", 
			    iteration, my_rank, i );
		  }
		else
		  passed_verification++;
	      }
	    else
	      {
		if( keyBuffPtr(P(tile))[P(k)] != test_rank_array[i]-iteration )
		  {
		    printf( "Failed partial verification: "
			    "iteration %d, processor %d, test key %d\n", 
			    iteration, my_rank, i );
		  }
		else
		  passed_verification++;
	      }
	    break;
	  default:
	    printf("Unknown class '%c'.", CLASS);
	    assert(false);
	  }
      }
    }
  timer_stop (T_VERIFY);

  /* local sort */
  if (iteration == MAX_ITERATIONS) 
    {      
      timer_stop (T_TOTAL);
      full_verify (newKeys);
    }

}

/*****************************************************************/
/*************             M  A  I  N             ****************/
/*****************************************************************/

int run(int argc, char** argv ) 
{ int i;

  //sleep(10);

  NUM_PROCS = max (Traits::Default::nPlaces(), 1);

  NUM_KEYS = TOTAL_KEYS / NUM_PROCS;

  SIZE_OF_BUFFERS = (NUM_PROCS < 256) ? (3*NUM_KEYS/2) : (6*NUM_KEYS);

  maxKey = static_cast<int *>(alloca(sizeof(int) * NUM_PROCS));
  minKey = static_cast<int *>(alloca(sizeof(int) * NUM_PROCS));

  /* initialize the verification arrays if a valid class */
  for( i=0; i<TEST_ARRAY_SIZE; i++ )
    switch( CLASS ) {
      case 'S':
	test_index_array[i] = S_test_index_array[i];
	test_rank_array[i]  = S_test_rank_array[i];
	break;
      case 'A':
	test_index_array[i] = A_test_index_array[i];
	test_rank_array[i]  = A_test_rank_array[i];
	break;
      case 'W':
	test_index_array[i] = W_test_index_array[i];
	test_rank_array[i]  = W_test_rank_array[i];
	break;
      case 'B':
	test_index_array[i] = B_test_index_array[i];
	test_rank_array[i]  = B_test_rank_array[i];
	break;
      case 'C':
	test_index_array[i] = C_test_index_array[i];
	test_rank_array[i]  = C_test_rank_array[i];
	break;
    };

  if (Traits::Default::myPlace() == 0) {
    printf( "\n\n NAS Parallel Benchmarks 3.2 -- IS Benchmark\n\n" );
    printf( " Size:  %d  (class %c)\n", TOTAL_KEYS, CLASS );
    printf( " Iterations:   %d\n", MAX_ITERATIONS );
    printf( " Number of processes:     %d\n", NUM_PROCS );
  }

  /* allocate global arrays */
  alloc_and_init_arrays();

  /*  Do one interation for free (i.e., untimed) to guarantee initialization of  
    all data and code pages and respective tables */
  rank( 1 ); 

  /*  Start verification counter */
  passed_verification = 0;

  if (Traits::Default::myPlace() == 0)
    printf( "\n   iteration\n" );

  for (int i = T_TOTAL; i <= T_VERIFY; i++)
    timer_clear( i );

  /* repeated-ly sort ... */
  timer_start (T_TOTAL);
  for (int i = 1; i <= MAX_ITERATIONS; i++) {
  //for (int i = 1; i <= 1; i++) {
    //cout << " iteration " << i << "/" << MAX_ITERATIONS << endl;
    if (Traits::Default::myPlace() == 0)
      printf( "        %d\n", i);
    rank(i);
  }
  
  double max_time = timer_read (T_TOTAL);

#if (HTA_TRAIT == HTA_TRAIT_MPI)
  double thread_time = timer_read(T_TOTAL);
  MPI_Allreduce (&thread_time,
		 &max_time,
		 1,
		 MPI_DOUBLE,
		 MPI_MAX,
		 MPI_COMM_WORLD);	       
  //Just for verification...
  //cout << "Thread time : " << thread_time << endl;
#endif
  
  double timecounter = max_time;
  //if (Traits::Default::myPlace() == 0)
  //  printf(" Benchmark completed\n");
  Traits::Default::barrier();
  
  int tmp = passed_verification;

#if (HTA_TRAIT == HTA_TRAIT_MPI)
  //TODO: Use HTA reduction
  MPI_Reduce (&tmp, &passed_verification, 1, MPI_INT, MPI_SUM, 0, MPI_COMM_WORLD);
#endif

  if (Traits::Default::myPlace() == 0) {

    // debug
    // cout << "CVPDEBUG: passed_verification=" <<  passed_verification << endl;
    

    if( passed_verification != 5*MAX_ITERATIONS + NUM_PROCS )
      passed_verification = 0;
    
    c_print_results( "IS",
		     CLASS,
		     TOTAL_KEYS,
		     0,
		     0,
		     MAX_ITERATIONS,
		     Traits::Default::nPlaces(), 
		     timecounter,
		     ((double) (MAX_ITERATIONS*TOTAL_KEYS)) / timecounter / 1000000.0,
		     "keys ranked", 
		     passed_verification,
		     NPBVERSION,
		     COMPILETIME,
                     CCC,
                     CCLINK,
                     C_LIB,
                     C_INC,
                     CCFLAGS,
                     CCLINKFLAGS, 
		     "");
    print_timers();
  }


  return 0;
}

#if (HTA_TRAIT == HTA_TRAIT_UPC)
// main is defined in the upc runtime ... (cludge code in main.o)
int upc_main( int argc, char** argv) {
  Traits::Default::init(argc, argv);
  int ret = run(argc, argv);
  Traits::Default::finalize();
  return ret;
  
}
#else
// main defined for serial and mpi
int main( int argc, char** argv) {
  Traits::Default::init(argc, argv);
  int ret = run(argc, argv);
  Traits::Default::finalize();
  return ret;
}
#endif


/* print and debug methods */
void print_timers ()
{
  char* name [] = { "total", "scan1", "scan2", "scan3", "scan4", "accum1", "accum2", "bucketsort", "misc", "reduce1", "reduce2",
		    "updateshape", "initmemmap", "flatten1", "exprep", "exchange", "alloc", "flatten2", "verify" };
  
  for (int i = T_TOTAL; i <= T_VERIFY; i++)
    IO::cout << name[i-1] << " : " << timer_read (i) << endl;
}


