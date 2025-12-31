#include "htalib_serial.h"

#define ORDER TILE

typedef HTA<double, 3> HTA_1;

using namespace std;

int main (int* argc, char** argv) 
{
  HTA_1 h = HTA_1::alloc((Tuple<3>(5, 5, 1), Tuple<3>(6, 6, 6), Tuple<3>(2, 2, 2)));
  
  h = 1.0;
      

  while (true)
    h () ((Triplet(0,5), Triplet(5,5), Triplet(0, 5)))() = 
      h () ((Triplet(0,5), Triplet(0,0), Triplet(0, 5)))();
  
  
}
