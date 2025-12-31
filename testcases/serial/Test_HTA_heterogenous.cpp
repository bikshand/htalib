#include <iostream>
#include "htalib_serial.h"

#define TESTNAME "TEST_HETEROGENOUS"
using namespace std;

typedef HTA<double, 2> HTA_T;
typedef Triplet R;
typedef Tuple<2> T;
int main (int argc, char** argv)
{
  HTA_T h = HTA_T::allocShell(1, (T(2,2)));
  HTA_T r = HTA_T::allocShell(1, (T(2,2)));
  
  HTA_T h00 = HTA_T::alloc((T(2,2)));
  HTA_T h01 = HTA_T::alloc((T(2,2), T(1, 2)));
  HTA_T h10 = HTA_T::alloc((T(2,2), T(2,1)));
  HTA_T h11 = HTA_T::alloc((T(2,2), T(2,2)));
  h00 = 1;
  h01= 2;
  h10 = 3;
  h11 = 4;

  h.initTile (T(0, 0), h00);
  //  h.initTile (T(0, 1), h01);
  // h.initTile (T(1, 0), h10);
  //h.initTile (T(1, 1), h11);

  //  r.initTile (T(0, 0), h00);
  //r.initTile (T(0, 1), h01);
  //r.initTile (T(1, 0), h10);
  //r.initTile (T(1, 1), h11);

  //  HTA_T s = h + r;
  cout << h << endl;
  cout << TESTNAME << " PASSED" << endl;
  return 0;
}
