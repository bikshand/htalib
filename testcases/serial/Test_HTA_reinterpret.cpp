
/** Copyright (c) 2007 Basilio B. Fraguela Universidade da Coruna */

#include <iostream>
#include "htalib_serial.h"

#define TESTNAME "HTA_reinterpret"
#ifdef NDEBUG
#warning Testing without assertions!
#endif

typedef Tuple<1> T1;
typedef Tuple<2> T2;

typedef int Type;

typedef HTA<Type, 1> H1;
typedef HTA<Type, 2> H2;

static void test1()
{

  H1 h1 = H1::alloc(1,  (T1(4), T1(4)), NULL, ROW);
  H1 r1 = h1.reinterpret( (T1(2), T1(8)), ROW);

  Type * ph1 = h1.raw();
  Type * pr1 = r1.raw();
  
  assert(ph1 == pr1);
  
  for(int i=0; i < 16; ++i) {
    ph1[i] = i;
  }

  cout << h1 << endl;
  
  cout << r1 << endl;

  for(int i=0; i < 16; ++i)
    assert(pr1[i] == ph1[i]);
    
 assert(h1[T1(5)] == r1[T1(5)]);
}

/* Should print

        0 1 2 3 

        4 5 6 7 

        8 9 10 11 

        12 13 14 15 
        
        
        
        0 1 

        2 3 

        4 5 

        6 7 

        8 9 

        10 11 

        12 13 

        14 15 
 */


static void test2()
{

  H2 h2 = H2::alloc(1, (T2(2, 2), T2(2, 2)), NULL, ROW);
  
  H2 r2 = h2.reinterpret( (T2(4, 2), T2(1, 2)), ROW);
  H2 r2b = h2.reinterpret( (T2(2, 2), T2(1, 4)), ROW);

  Type * ph2 = h2.raw();
  Type * pr2 = r2.raw();

  assert(ph2 == pr2);

  for(int i=0; i < 16; ++i) {
    ph2[i] = i;
  }

  h2[T2(2,2)] = -10;

  cout << h2 << endl;
  
  cout << r2 << endl;

  cout << r2b << endl;

  Shape<2> s(T2(4,4));
  for(Shape<2>::iterator i = s.begin(); i != s.end(); ++i)
    assert(h2[*i] == r2[*i]);

}


/* Should print

0       1       |       2       3
4       5       |       6       7
----------------------------------------------------------------
8       9       |       -10     11
12      13      |       14      15


0       1       |       2       3
4       5       |       6       7
8       9       |       -10     11
12      13      |       14      15


0       1       |       2       3       |       4       5       |       6      7
8       9       |       -10     11      |       12      13      |       14     15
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
