#include "htalib_serial.h"

/**
 * I need to get this working for BT, LU, SP
 */
typedef HTA<double, 2, 0> MATRIX;
typedef HTA<double, 2, 2> HTA_2H;
int main (int argc, char** argv) 
{
  // allocate and initialize row vectors
  Tuple<2>::Seq tiling_x  = (Tuple<2>(2, 2), Tuple<2>(2, 2), Tuple<2>(2,2)); 
  HTA_2H a = HTA_2H::alloc(tiling_x);

  a = 1.0;

  cout << a << endl;
  return 0;
}

