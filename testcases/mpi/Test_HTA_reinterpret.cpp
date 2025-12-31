
/** Copyright (c) 2007 Basilio B. Fraguela Universidade da Coruna */

#include <iostream>
#include "htalib_mpi.h"

#define TESTNAME "HTA_reinterpret"
#ifdef NDEBUG
#warning Testing without assertions!
#endif

typedef Tuple<1> T1;
typedef Tuple<2> T2;

typedef HTA<int, 1> H1;
typedef HTA<int, 2> H2;

static void test1()
{

  H1 h1 = H1::alloc(2,  (T1(4), T1(2), T1(2)), NULL, ROW);
  H1 r1 = h1.reinterpret( (T1(8), T1(2)), ROW);

  Shape<1> s(T1(16));
  int j = 0;
  for(Shape<1>::iterator i = s.begin(); i != s.end(); ++i)
    h1[*i] = j++;

  cout << h1 << endl;
  
  cout << r1 << endl;
  
  if( h1(T1(0)).isLocal() )
    assert( h1(T1(0))(T1(1))[T1(1)] == r1(T1(0))[T1(5)] );
}

/* Should print (may be disordered...) on two processors

        0 1 2 3 

        4 5 6 7 

        8 9 10 11 

        12 13 14 15 
        
        
        0 1 2 3 4 5 6 7 
        
        8 9 10 11 12 13 14 15 
 */


static void test2()
{

  H2 h2 = H2::alloc(1, (T2(2, 4), T2(2, 2)), NULL, ROW);
  
  H2 r2 = h2.reinterpret( (T2(4, 2), T2(2, 2)), ROW);

  Shape<2> s(T2(4, 8));
  int j = 0;
  for(Shape<2>::iterator i = s.begin(); i != s.end(); ++i)
    h2[*i] = j++;

  Shape<2> toptiles(T2(2, 2));
  for(Shape<2>::iterator i = toptiles.begin(); i != s.end(); ++i) {
    if( h2(*i).isLocal() ) {

      cout << "Tile " << *i << endl;
      
      cout << h2(*i) << endl; 
  
      cout << r2(*i) << endl;
    }
    
    h2[T2(0,0)] = 0;
  }

}


/* Should print

Tile (0, 0)
0       1       2       3
8       9       10      11

0       1
2       3
8       9
10      11

Tile (1, 0)
16      17      18      19
24      25      26      27

16      17
18      19
24      25
26      27

Tile (0, 1)
4       5       6       7
12      13      14      15

4       5
6       7
12      13
14      15

Tile (1, 1)
20      21      22      23
28      29      30      31

20      21
22      23
28      29
30      31

 */

int main(int argc, char **argv)
{
  Traits::Default::init(argc, argv);
  
  test1();

  test2();

  Traits::Default::finalize();

  cout << TESTNAME << " PASSED" << endl;
  return 0;
}
