#include "exact.h"
#include "globals.h"
#define T_total 0
#define T_rhs   1
#define T_blts  2
#define T_buts  3
#define T_exch1 4
#define T_exch2 5
#define T_misc1 6
#define T_misc2 7
#define T_misc3 8
#define T_misc4 9
#define T_misc5 10
#define T_rhs_main 11
#define T_rhs_comm  12
#define T_jacld  13
#define T_jacu  14
#define T_real_jacld  15
#define T_real_jacu  16
#define T_comm6  17
#define T_wait 18
#define T_zero  19

namespace {
//int debug_vec[10];
int numMsgs = 0;
int optMsgs = 0;
ShapeH<4> shape2;
int reminder_x;
int reminder_y;
int reminder_z;
Tuple<4> isize;
Tuple<4> mm;
double * a, * b, * c, *d, *tvArray;


#include "blts.h"
#include "buts.h"

};

/**
 * map-reduce operator to compute the square sum and find maxiumum
 */
template<typename T, int DIM>
struct SquareSum : public Operator::MapReduce<T, SquareSum<T, DIM>, DIM>  
{
  SquareSum() : sqsum(0), max (0) {}
  void reduce (const SquareSum<T, DIM>& d) 
  { 
    sqsum += d.sqsum;
    Operator::setIfLarger<double>()(max, d.max);
  }
  
  void map_none (const T& val) {
    sqsum += std::pow(val, 2.0);
    Operator::setIfLarger<double>()(max, std::fabs(val));
  }

  virtual const SquareSum<T, DIM>& result () const 
  {
    return *this;
  }
  
  Operator::MapReduceKey keyType () const { return Operator::MR_NONE; }
  
  T sqsum;
  T max;
}; // struct SquareSum

/**
 * GB: Norm is a very basic vector/matrix operation
 * Hence this should be defined in htalib...
 */
void norm2u3 (HTA_1H& r, double *rnm2, double *rnmu)
{
  

  double n =ISIZ1*ISIZ2*ISIZ3*5.0;
  SquareSum <double, 4> mr = SquareSum <double, 4>();
  r.mapReduce(mr);
  *rnm2 = sqrt (mr.sqsum / (double) n);
  *rnmu = mr.max;
}

void rep_nrm (HTA_1H &x, char* callee)
{
  double rnm2;
  double rnmu;
  norm2u3 (x, &rnm2, &rnmu);
  IO::cout << callee << " rep_nrm:: rnm2=" << rnm2 << " rnmu=" << rnmu <<endl;
}

/* print and debug methods */

void print_timers ()

{
  char* name [] = { "total", "rhs", "blts", "buts", "exch1", "exch2", "misc1", "misc2", "misc3", "misc4",
		    "misc5", "rhs_main", "rhs_comm", "jacld", "jacu", "r_jacld", "r_jacu", "comm6", "wait","zero"};
  
  for (int i = T_total; i <= T_zero; i++)
    IO::cout << name[i] << " : " << timer_read (i) << endl;
}

static void verify(double xcr[5], double xce[5], double xci,
		   char *Class, bool *verified);

template<typename TYPE, int DIM>
struct SetBV_E :  public OperatorHTA::MapReduceHTA<TYPE, TYPE, DIM,  Traits::HTA_DEFAULT_TRAIT<double, 4> >  
{
  SetBV_E() {}

  SetBV_E (int level):
    OperatorHTA::MapReduceHTA<TYPE, TYPE, DIM,  Traits::HTA_DEFAULT_TRAIT<double, 4> > (level) {}

  void init (MapContext<TYPE, DIM>& context)
  {
    this->context_ = context;
  }
  
  void map_hta_tuple (const Tuple<DIM>& pos, HTA<TYPE, DIM,  Traits::HTA_DEFAULT_TRAIT<double, 4> > h) 
  {  
    Tuple<DIM> size = h.shape().size();
    Tuple<DIM> spos;
    
    for(int d=0; d<DIM; d++){
      if(pos[d] <mm[d] || mm [d]==0){
	spos[d]= pos[d]*isize[d];
      }else{
	spos[d]= pos[d]*(isize[d]-1)+mm[d];
      }
    }
    Tuple<DIM> tpos = spos;

    for (int i = 0; i < size[0]; i++, tpos[0]++) 
      {
	tpos[1] = spos[1];
	for (int j = 0; j < size[1]; j++, tpos[1]++) {
	  tpos[2] = spos[2];    
	  for (int k = 0; k < size[2]; k++, tpos[2]++) { 
	    
	    exact (ISIZ1-1, tpos[1], tpos[2], 
		   i, j, k,		   
		   h);
	  }    
	}
      }
  }
  virtual const TYPE& result () const {} 
  
  bool doReduce () { return false; }
  
  OperatorHTA::MapReduceKey keyType () const { return OperatorHTA::MR_TUPLE; }
  
};

template<typename TYPE, int DIM>
struct SetBV_W :  public OperatorHTA::MapReduceHTA<TYPE, TYPE, DIM,  Traits::HTA_DEFAULT_TRAIT<double, 4> >  
{
  SetBV_W() {}
  
  SetBV_W (int level):
    OperatorHTA::MapReduceHTA<TYPE, TYPE, DIM,  Traits::HTA_DEFAULT_TRAIT<double, 4> > (level) {}

  void init (MapContext<TYPE, DIM>& context)
  {
    this->context_ = context;
  }
  
  void map_hta_tuple (const Tuple<DIM>& pos, HTA<TYPE, DIM,  Traits::HTA_DEFAULT_TRAIT<double, 4> > h) 
  {
    Tuple<DIM> size = h.shape().size();
    Tuple<DIM> spos;
    
    for(int d=0; d<DIM; d++){
      if(pos[d] <mm[d] || mm [d]==0){
	spos[d]= pos[d]*isize[d];
      }else{
	spos[d]= pos[d]*(isize[d]-1)+mm[d];
      }
    }
    Tuple<DIM> tpos = spos;

    for (int i = 0; i < size[0]; i++, tpos[0]++) 
      {
	tpos[1] = spos[1];
	for (int j = 0; j < size[1]; j++, tpos[1]++) {
	  tpos[2] = spos[2];    	
	  for (int k = 0; k < size[2]; k++, tpos[2]++) { 
	    exact (0, tpos[1], tpos[2],
		   i, j, k,
		   h);
	  }
	}
        
      }
  }
  
  virtual const TYPE& result () const {} 
  
  bool doReduce () { return false; }
  
  OperatorHTA::MapReduceKey keyType () const { return OperatorHTA::MR_TUPLE; }
  
};


template<typename TYPE, int DIM>
struct SetBV_N :  public OperatorHTA::MapReduceHTA<TYPE, TYPE, DIM,  Traits::HTA_DEFAULT_TRAIT<double, 4> >  
{
  SetBV_N() {}

  SetBV_N (int level):
    OperatorHTA::MapReduceHTA<TYPE, TYPE, DIM,  Traits::HTA_DEFAULT_TRAIT<double, 4> > (level) {}

  void init (MapContext<TYPE, DIM>& context)
  {
    this->context_ = context;
  }
  
  void map_hta_tuple (const Tuple<DIM>& pos, HTA<TYPE, DIM,  Traits::HTA_DEFAULT_TRAIT<double, 4> > h) 
  {    
    Tuple<DIM> size = h.shape().size();
    Tuple<DIM> spos;
    
    for(int d=0; d<DIM; d++){
      if(pos[d] <mm[d] || mm [d]==0){
	spos[d]= pos[d]*isize[d];
      }else{
	spos[d]= pos[d]*(isize[d]-1)+mm[d];
      }
    }
    Tuple<DIM> tpos = spos;

    for (int i = 0; i < size[0]; i++, tpos[0]++) 
      {
	tpos[1] = spos[1];
	for (int j = 0; j < size[1]; j++, tpos[1]++) {
	  tpos[2] = spos[2];    
	  for (int k = 0; k < size[2]; k++, tpos[2]++) { 
	    exact (tpos[0], 0, tpos[2], 
		   i, j, k,
		   h);
	  }
	}
      }
  }

  virtual const TYPE& result () const {} 
  
  bool doReduce () { return false; }
    
  OperatorHTA::MapReduceKey keyType () const { return OperatorHTA::MR_TUPLE; }

};

template<typename TYPE, int DIM>
struct SetBV_S :  public OperatorHTA::MapReduceHTA<TYPE, TYPE, DIM,  Traits::HTA_DEFAULT_TRAIT<double, 4> >  
{
  SetBV_S() {}

  SetBV_S (int level):
    OperatorHTA::MapReduceHTA<TYPE, TYPE, DIM,  Traits::HTA_DEFAULT_TRAIT<double, 4> > (level) {}

  void init (MapContext<TYPE, DIM>& context)
  {
    this->context_ = context;
  }
  
  void map_hta_tuple (const Tuple<DIM>& pos, HTA<TYPE, DIM,  Traits::HTA_DEFAULT_TRAIT<double, 4> > h) 
  {  
    Tuple<DIM> size = h.shape().size();
    Tuple<DIM> spos;
    
    for(int d=0; d<DIM; d++){
      if(pos[d] <mm[d] || mm [d]==0){
	spos[d]= pos[d]*isize[d];
      }else{
	spos[d]= pos[d]*(isize[d]-1)+mm[d];
      }
    }
    Tuple<DIM> tpos = spos;

    for (int i = 0; i < size[0]; i++, tpos[0]++) 
      {
	tpos[1] = spos[1];
	for (int j = 0; j < size[1]; j++, tpos[1]++) {
	  tpos[2] = spos[2];    	
	  for (int k = 0; k < size[2]; k++, tpos[2]++) { 
	    exact (tpos[0], ISIZ2-1, tpos[2], 
		   i, j, k,		   
		   h);
	  }
	}
      }
  }
  
  virtual const TYPE& result () const {} 
  
  bool doReduce () { return false; }
    
  OperatorHTA::MapReduceKey keyType () const { return OperatorHTA::MR_TUPLE; }

};

template<typename TYPE, int DIM>
struct SetBV_F :  public OperatorHTA::MapReduceHTA<TYPE, TYPE, DIM,  Traits::HTA_DEFAULT_TRAIT<double, 4> >  
{
  SetBV_F() {}

  SetBV_F (int level):
    OperatorHTA::MapReduceHTA<TYPE, TYPE, DIM,  Traits::HTA_DEFAULT_TRAIT<double, 4> > (level) {}

  void init (MapContext<TYPE, DIM>& context)
  {
    this->context_ = context;
  }
  
  void map_hta_tuple (const Tuple<DIM>& pos, HTA<TYPE, DIM,  Traits::HTA_DEFAULT_TRAIT<double, 4> > h) 
  {

    Tuple<DIM> size = h.shape().size();
    Tuple<DIM> spos;
    
    for(int d=0; d<DIM; d++){
      if(pos[d] <mm[d] || mm [d]==0){
	spos[d]= pos[d]*isize[d];
      }else{
	spos[d]= pos[d]*(isize[d]-1)+mm[d];
      }
    }
    Tuple<DIM> tpos = spos;

    for (int i = 0; i < size[0]; i++, tpos[0]++) 
      {
	tpos[1] = spos[1];
	for (int j = 0; j < size[1]; j++, tpos[1]++) {
	  tpos[2] = spos[2];
	  for (int k = 0; k < size[2]; k++, tpos[2]++) { 
	    exact (tpos[0], tpos[1],0, 
		   i, j, k,
		   h);
	  }
	}
      }
  }

  virtual const TYPE& result () const {} 
  
  bool doReduce () { return false; }
    
  OperatorHTA::MapReduceKey keyType () const { return OperatorHTA::MR_TUPLE; }

};

template<typename TYPE, int DIM>
struct SetBV_B :  public OperatorHTA::MapReduceHTA<TYPE, TYPE, DIM,  Traits::HTA_DEFAULT_TRAIT<double, 4> >  
{
  SetBV_B () {}

  SetBV_B (int level):
    OperatorHTA::MapReduceHTA<TYPE, TYPE, DIM,  Traits::HTA_DEFAULT_TRAIT<double, 4> > (level) {}

  void init (MapContext<TYPE, DIM>& context)
  {
    this->context_ = context;
  }
  
  void map_hta_tuple (const Tuple<DIM>& pos, HTA<TYPE, DIM,  Traits::HTA_DEFAULT_TRAIT<double, 4> > h) 
  {   
    Tuple<DIM> size = h.shape().size();
    Tuple<DIM> spos;
    
    for(int d=0; d<DIM; d++){
      if(pos[d] <mm[d] || mm [d]==0){
	spos[d]= pos[d]*isize[d];
      }else{
	spos[d]= pos[d]*(isize[d]-1)+mm[d];
      }
    }
    Tuple<DIM> tpos = spos;

    for (int i = 0; i < size[0]; i++, tpos[0]++) 
      {
	tpos[1] = spos[1];
	for (int j = 0; j < size[1]; j++, tpos[1]++) {
	  tpos[2] = spos[2];	
	  for (int k = 0; k < size[2]; k++, tpos[2]++) { 	
	    exact (tpos[0], tpos[1], ISIZ3-1,
		   i, j, k,
		   h);
	  }
	}
      }
  }
  
  virtual const TYPE& result () const {} 
  
  bool doReduce () { return false; }
    
  OperatorHTA::MapReduceKey keyType () const { return OperatorHTA::MR_TUPLE; }

};



template<typename TYPE, int DIM>
struct SetIV :  public OperatorHTA::MapReduceHTA<TYPE, TYPE, DIM,  Traits::HTA_DEFAULT_TRAIT<double, 4> >  
{
  SetIV () {}

  SetIV (int level) :
    OperatorHTA::MapReduceHTA<TYPE, TYPE, DIM,  Traits::HTA_DEFAULT_TRAIT<double, 4> > (level) {}
  
  void init (MapContext<TYPE, DIM>& context)
  {
    this->context_ = context;
  }
  
  void map_hta_tuple (const Tuple<DIM>& pos, HTA<TYPE, DIM,  Traits::HTA_DEFAULT_TRAIT<double, 4> > h) 
  {
    double  pxi, peta, pzeta;
    double  ue_1jk[5],ue_nx0jk[5],ue_i1k[5],
      ue_iny0k[5],ue_ij1[5],ue_ijnz[5];
    int iglob, jglob, kglob;

    Tuple<DIM> size = h.shape().size();
    Tuple<DIM> spos;

    for(int d=0; d<DIM; d++){
      if(pos[d] <mm[d] || mm [d]==0){
	spos[d]= pos[d]*isize[d];
      }else{
	spos[d]= pos[d]*(isize[d]-1)+mm[d];
      }
    }
    Tuple<DIM> tpos = spos;

    for (int i = 0; i < size[0]; i++, tpos[0]++) {
      tpos[1] = spos[1];
      for (int j = 0; j < size[1]; j++, tpos[1]++) {
	tpos[2] = spos[2];
	for (int k = 0; k < size[2]; k++, tpos[2]++) { 

	  iglob = tpos[0];
	  jglob = tpos[1];
	  kglob = tpos[2];
	  
	  //cout << "GBDEBUG " << tpos << endl;

	  double zeta = (double) iglob / (double) (ISIZ1 - 1);
	  double eta =  (double) jglob / (double) (ISIZ2 - 1);
	  double xi =   (double) kglob / (double) (ISIZ3 - 1);   
	  exact (iglob, jglob, 0, ue_1jk);
	  exact (iglob,jglob, ISIZ3-1, ue_nx0jk);
	  exact (iglob,0,kglob, ue_i1k);
	  exact (iglob,ISIZ2-1,kglob, ue_iny0k);
	  exact (0,jglob, kglob, ue_ij1);
	  exact (ISIZ1-1,jglob, kglob, ue_ijnz);
	  
	  for (int m = 0; m < 5; m++) {
	    pxi =   ( 1.0 - xi ) * ue_1jk[m]
	      + xi   * ue_nx0jk[m];
	    peta =  ( 1.0 - eta ) * ue_i1k[m]
	      + eta   * ue_iny0k[m];
	    pzeta = ( 1.0 - zeta ) * ue_ij1[m]
	      + zeta   * ue_ijnz[m];
	    
	    //cout << " here " << Tuple<3>(m, 0, 0) << " " <<  h.shape() << endl;
	    
	    double tmp = pxi + peta + pzeta
	      - pxi * peta - peta * pzeta - pzeta * pxi
	      + pxi * peta * pzeta;
	    
	    h[T(i, j, k, m)] = tmp;
	  }
	}
      }
    }
  }
  
  
  virtual const TYPE& result () const {} 
  
  bool doReduce () { return false; }
  
  OperatorHTA::MapReduceKey keyType () const { return OperatorHTA::MR_TUPLE; }
  
};


template<typename TYPE, int DIM>
struct RSD :  public OperatorHTA::MapReduceHTA<TYPE, TYPE, DIM,  Traits::HTA_DEFAULT_TRAIT<double, 4> >  
{
  RSD () {}

  RSD (int level) :
    OperatorHTA::MapReduceHTA<TYPE, TYPE, DIM,  Traits::HTA_DEFAULT_TRAIT<double, 4> > (level) {}
  
  void init (MapContext<TYPE, DIM>& context)
  {
    this->context_ = context;
  }
  
  void map_hta_tuple (const Tuple<DIM>& pos, HTA<TYPE, DIM,  Traits::HTA_DEFAULT_TRAIT<double, 4> > rsd)
  {    
    Tuple<DIM> size = rsd.shape().size();
    Tuple<DIM> spos;
    
    for(int d=0; d<DIM; d++){
      if(pos[d] <mm[d] || mm [d]==0){
	spos[d]= pos[d]*isize[d];
      }else{
	spos[d]= pos[d]*(isize[d]-1)+mm[d];
      }
    }
    Tuple<DIM> tpos = spos;

    for (int i = 0; i < size[0]; i++, tpos[0]++) {
      tpos[1] = spos[1];
      for (int j = 0; j < size[1]; j++, tpos[1]++) {	
	tpos[2] = spos[2];
	for (int k = 0; k < size[2]; k++, tpos[2]++) { 
	  
	  int iglob = tpos[0];
	  int jglob = tpos[1];
	  int kglob = tpos[2];
	  
	  double xi = ( (double)(iglob) ) / (double) (ISIZ1 - 1 );
	  double eta = ( (double)(jglob) ) / (double) (ISIZ2 - 1 );
	  double zeta = ( (double)(kglob) ) / (double) (ISIZ3- 1 );
	  
	  for (int m = 0; m < 5; m++) {

	    rsd[T(i, j, k, m)] =  ce[m][0]
	      + ce[m][1] * xi
	      + ce[m][2] * eta
	      + ce[m][3] * zeta
	      + ce[m][4] * xi * xi
	      + ce[m][5] * eta * eta
	      + ce[m][6] * zeta * zeta
	      + ce[m][7] * xi * xi * xi
	      + ce[m][8] * eta * eta * eta
	      + ce[m][9] * zeta * zeta * zeta
	      + ce[m][10] * xi * xi * xi * xi
	      + ce[m][11] * eta * eta * eta * eta
	      + ce[m][12] * zeta * zeta * zeta * zeta;
	  }	  	
	}
      }
    }
  }
  
  virtual const TYPE& result () const {} 
  
  bool doReduce () { return false; }
  
  OperatorHTA::MapReduceKey keyType () const { return OperatorHTA::MR_TUPLE; }
  
};
  
struct dVector
{
  double val[5];
};

int tcount = 0;

/**
 * map-reduce operator to compute the square sum and find maxiumum
 */
template<typename TYPE, int DIM>
struct Error : public  OperatorHTA::MapReduceHTA<TYPE, dVector, DIM, Traits::HTA_DEFAULT_TRAIT<double, 4> >  
{
  Error () {}
  
  void init (MapContext<TYPE, DIM>& context)
  {
    this->context_ = context;
  }
  
  Error(int level):
    OperatorHTA::MapReduceHTA<TYPE, dVector, DIM,  Traits::HTA_DEFAULT_TRAIT<double, 4> > (level) {
    for  (int i = 0; i < 5; i++)
      sqsum.val[i] = 0.0;
  }
  
  void reduce (const dVector & d) 
  { 
    for (int i = 0; i < 5; i++)
      sqsum.val[i] += d.val[i];
  }
  
  void map_hta_tuple (const Tuple<DIM>& pos, HTA<TYPE, DIM,  Traits::HTA_DEFAULT_TRAIT<double, 4> >  u) {
    
    double u0[5];    
    
    tcount++;
    Tuple<DIM> size = u.shape().size();
    Tuple<DIM> spos;
    
    for(int d=0; d<DIM; d++){
      if(pos[d] <mm[d] || mm [d]==0){
	spos[d]= pos[d]*isize[d];
      }else{
	spos[d]= pos[d]*(isize[d]-1)+mm[d];
      }
    }
    Tuple<DIM> tpos = spos;

    for (int i = 0; i < size[0]; i++, tpos[0]++) {
      tpos[1] = spos[1];
      for (int j = 0; j < size[1]; j++, tpos[1]++) {	
	tpos[2] = spos[2];
	for (int k = 0; k < size[2]; k++, tpos[2]++) { 	
	  int iglob = tpos[0];
	  int jglob = tpos[1];
	  int kglob = tpos[2];  
	  exact(iglob, jglob, kglob, u0);
	  for (int m = 0; m < 5; m++) {
	    double tmp = u0[m] - u[T(i, j, k, m)];
	    sqsum.val[m] +=  tmp * tmp;
	  }
	}
      }
    }
  }

  virtual const dVector& result () const 
  {
    return sqsum;
  }

  bool doReduce () { return true; }

  OperatorHTA::MapReduceKey keyType () const { return OperatorHTA::MR_TUPLE; }
  
  dVector sqsum;
}; // struct Error


/*--------------------------------------------------------------------
  --------------------------------------------------------------------*/

static void setcoeff(void) 
{
  
  /*--------------------------------------------------------------------
    c   set up coefficients
    --------------------------------------------------------------------*/
  
  dxi = 1.0 / (double) ( ISIZ1 - 1 );
  deta = 1.0 / (double) ( ISIZ2 - 1 );
  dzeta = 1.0 / (double) ( ISIZ3 - 1 );
  
  tx1 = 1.0 / (double) ( dxi * dxi );
  tx2 = 1.0 / (double) ( 2.0 * dxi );
  tx3 = 1.0 / (double) dxi;

  ty1 = 1.0 / (double) ( deta * deta );
  ty2 = 1.0 / (double) ( 2.0 * deta );
  ty3 = 1.0 / (double) deta;

  tz1 = 1.0 / (double) ( dzeta * dzeta );
  tz2 = 1.0 / (double) ( 2.0 * dzeta );
  tz3 = 1.0 / (double) dzeta;

  ii1 = 1;
  ii2 = ISIZ1 - 2;
  ji1 = 1;
  ji2 = ISIZ2 - 3;
  ki1 = 2;
  ki2 = ISIZ3 - 2;

  /*--------------------------------------------------------------------
    c   diffusion coefficients
    --------------------------------------------------------------------*/
  dx1 = 0.75;
  dx2 = dx1;
  dx3 = dx1;
  dx4 = dx1;
  dx5 = dx1;

  dy1 = 0.75;
  dy2 = dy1;
  dy3 = dy1;
  dy4 = dy1;
  dy5 = dy1;

  dz1 = 1.00;
  dz2 = dz1;
  dz3 = dz1;
  dz4 = dz1;
  dz5 = dz1;

  /*--------------------------------------------------------------------
    c   fourth difference dissipation
    --------------------------------------------------------------------*/
  dssp = ( max (dx1, max(dy1, dz1) ) ) / 4.0;

  /*--------------------------------------------------------------------
    c   coefficients of the exact solution to the first pde
    --------------------------------------------------------------------*/
  ce[0][0] = 2.0;
  ce[0][1] = 0.0;
  ce[0][2] = 0.0;
  ce[0][3] = 4.0;
  ce[0][4] = 5.0;
  ce[0][5] = 3.0;
  ce[0][6] = 5.0e-01;
  ce[0][7] = 2.0e-02;
  ce[0][8] = 1.0e-02;
  ce[0][9] = 3.0e-02;
  ce[0][10] = 5.0e-01;
  ce[0][11] = 4.0e-01;
  ce[0][12] = 3.0e-01;

  /*--------------------------------------------------------------------
    c   coefficients of the exact solution to the second pde
    --------------------------------------------------------------------*/
  ce[1][0] = 1.0;
  ce[1][1] = 0.0;
  ce[1][2] = 0.0;
  ce[1][3] = 0.0;
  ce[1][4] = 1.0;
  ce[1][5] = 2.0;
  ce[1][6] = 3.0;
  ce[1][7] = 1.0e-02;
  ce[1][8] = 3.0e-02;
  ce[1][9] = 2.0e-02;
  ce[1][10] = 4.0e-01;
  ce[1][11] = 3.0e-01;
  ce[1][12] = 5.0e-01;

  /*--------------------------------------------------------------------
    c   coefficients of the exact solution to the third pde
    --------------------------------------------------------------------*/
  ce[2][0] = 2.0;
  ce[2][1] = 2.0;
  ce[2][2] = 0.0;
  ce[2][3] = 0.0;
  ce[2][4] = 0.0;
  ce[2][5] = 2.0;
  ce[2][6] = 3.0;
  ce[2][7] = 4.0e-02;
  ce[2][8] = 3.0e-02;
  ce[2][9] = 5.0e-02;
  ce[2][10] = 3.0e-01;
  ce[2][11] = 5.0e-01;
  ce[2][12] = 4.0e-01;

  /*--------------------------------------------------------------------
    c   coefficients of the exact solution to the fourth pde
    --------------------------------------------------------------------*/
  ce[3][0] = 2.0;
  ce[3][1] = 2.0;
  ce[3][2] = 0.0;
  ce[3][3] = 0.0;
  ce[3][4] = 0.0;
  ce[3][5] = 2.0;
  ce[3][6] = 3.0;
  ce[3][7] = 3.0e-02;
  ce[3][8] = 5.0e-02;
  ce[3][9] = 4.0e-02;
  ce[3][10] = 2.0e-01;
  ce[3][11] = 1.0e-01;
  ce[3][12] = 3.0e-01;

  /*--------------------------------------------------------------------
    c   coefficients of the exact solution to the fifth pde
    --------------------------------------------------------------------*/
  ce[4][0] = 5.0;
  ce[4][1] = 4.0;
  ce[4][2] = 3.0;
  ce[4][3] = 2.0;
  ce[4][4] = 1.0e-01;
  ce[4][5] = 4.0e-01;
  ce[4][6] = 3.0e-01;
  ce[4][7] = 5.0e-02;
  ce[4][8] = 4.0e-02;
  ce[4][9] = 3.0e-02;
  ce[4][10] = 1.0e-01;
  ce[4][11] = 3.0e-01;
  ce[4][12] = 2.0e-01;
}

void setiv (HTA_1H u)
{
  //set initial values
  SetIV<double, 4> setiv (1);
  //  HTA_1H t = u()((R(2, isiz1+1), R(2, isiz2+1), R(2, isiz3+1), R(0, 4)));
  u.mapReduceHTA (setiv);
  //  u.setClean();
  // if(debug_vec[0]) rep_nrm(u, "setiv");
}

void setbv (HTA_1H u)
{

  //set boundary values;
  SetBV_E<double, 4> setbv_e (1);
  SetBV_W<double, 4> setbv_w (1);
  SetBV_N<double, 4> setbv_n (1);
  SetBV_S<double, 4> setbv_s (1);
  SetBV_F<double, 4> setbv_f (1);
  SetBV_B<double, 4> setbv_b (1);

  /* a really good usage of HTAs */
  /* marred by the poor syntax and several mapReduce classes (see above) */


  //north face
  HTA_1H u_north = HTA_1H (u((R(0, 0), R(0, np2-1), R(0, np3-1), R(0,0)))((R(0, 0), R(0, isiz2-1), R(0, isiz3-1), R(0, 4))));
  u_north.mapReduceHTA (setbv_w);

  
  // if(debug_vec[0]) rep_nrm(u, "setbv_north");
  
  //south face
  HTA_1H u_south = HTA_1H ( u((R(np1-1, np1-1), R(0, np2-1), R(0, np3-1), R(0,0)))((R(isiz1-1+reminder_x, isiz1-1+reminder_x), R(0, isiz2-1), R(0, isiz3-1),  R(0, 4)))); 
  u_south.mapReduceHTA (setbv_e);

  //if(debug_vec[0]) rep_nrm(u, "setbv_south");
  

  //east face
  HTA_1H u_east = HTA_1H ( u((R(0, np1-1), R(0, 0), R(0, np3-1), R(0,0)))((R(0, isiz1-1), R(0, 0), R(0, isiz3-1),  R(0, 4))));
  u_east.mapReduceHTA (setbv_n);  
  //if(debug_vec[0]) rep_nrm(u, "setbv_east");
  


  //west face
  HTA_1H u_west =
    HTA_1H (u((R(0, np1-1), R(np2-1, np2-1), R(0, np3-1), R(0,0)))((R(0, isiz1-1), R(isiz2-1+reminder_y, isiz2-1+reminder_y), R(0, isiz3-1),  R(0, 4))));
  u_west.mapReduceHTA (setbv_s);

  //if(debug_vec[0]) rep_nrm(u, "setbv_west");
  
  
  //front face
  HTA_1H u_front =
    HTA_1H( u((R(0, np1-1), R(0, np2-1), R(0, 0), R(0,0)))((R(0, isiz1-1), R(0, isiz2-1), R(0, 0),  R(0, 4))));
  u_front.mapReduceHTA (setbv_f);
    
  //if(debug_vec[0]) rep_nrm(u, "setbv_front");


  //back face
  HTA_1H u_back=
    HTA_1H( u((R(0, np1-1), R(0, np2-1), R(np3-1, np3-1), R(0,0)))((R(0, isiz1-1), R(0, isiz2-1), R(isiz3-1+reminder_z, isiz3-1+reminder_z),  R(0, 4))));
  u_back.mapReduceHTA (setbv_b);
   
  //if(debug_vec[0]) rep_nrm(u, "setbv_back");

}


void erhs (HTA_1H rsd, 
	   HTA_1H frct, 
	   HTA_1H flux)
{  

  RSD<double, 4> rsdMap(1);
  rsd.mapReduceHTA (rsdMap);

 
  
  //JG: It seems we can group the communication of South-north, east-west together.
  //    in automatic update. No correctness issues.
  
  frct()() = 0.0;
  rsd.update();
  erhs1 (rsd, flux, frct); //HTA version

  /*
  if(debug_vec[0]){
    rep_nrm( rsd, "rsdmap");
    rep_nrm( frct, "erhs1-frct");
    rep_nrm(flux, "erhs1-flux");
  }
  */
}


void rhs (HTA_1H u, HTA_1H rsd, HTA_1H flux, HTA_1H frct)
{
  /*
  if(debug_vec[0]){
    rep_nrm( rsd, "rhs1-rsd");
    rep_nrm( frct, "rhs1-frct");
  }
  */
  timer_start(T_rhs_main);

  //rsd= frct; -rsd; //JG: seems this is the only way to do it right. Need to correct it.
  rsd = -frct;
  timer_stop(T_rhs_main);

  /*
  if(debug_vec[0]){
    rep_nrm( u, "rhs2-u");
    rep_nrm( rsd, "rhs2-rsd");
    rep_nrm(flux, "rhs2-flux");
  }
  */

  timer_start(T_rhs_comm);
  u.update();
  timer_stop(T_rhs_comm);

  timer_start(T_rhs_main);
  erhs1 (u, flux, rsd);
  timer_stop(T_rhs_main);
  /*
  if(debug_vec[0]){
    rep_nrm( u, "rhs3-u");
    rep_nrm( rsd, "rhs3-rsd");
    rep_nrm(flux, "rhs3-flux");
  }
  */
}

void initBool(bool * ind)
{
 
  for (int i = 0; i < np1; i++)
    for (int j = 0; j < np2; j++)
      for (int k = 0; k < np3; k++)
	ind[i*np2*np3 + j * np3 + k]= false;
}

void fill (bool* ind, int m)
{
  //  initBool(ind);
  for (int i = 0; i < np1; i++){
    if(i > m )
      break;
    for (int j = 0; j < np2; j++){
      int k = m -i - j;
      if(k< 0)
      	break;
      if(k< np3)
	ind[i*np2*np3 + j * np3 + k] = true;
      else
	continue;
      if(k > 0)
	ind[i*np2*np3 + j * np3 + k-1] = false;
      if(j > 0)
	ind[i*np2*np3 + (j-1)*np3 + k] = false;
      if(i > 0)
	ind[(i-1)*np2*np3 + j*np3 + k] = false;
      if(k < np3-1)
	ind[i*np2*np3 + j * np3 + k+1] = false;
      if(j < np2-1)
	ind[i*np2*np3 + (j+1)*np3 + k] = false;
      if(i < np1-1)
	ind[(i+1)*np2*np3 + j*np3 + k] = false;
    }
    
  }
}


void print (bool* ind)
{      
  for (int i = 0; i < np1; i++){
    for (int j = 0; j < np2; j++){
      for (int k = 0; k < np3; k++)
	{
	  cout <<  ind[i*np2*np3 + j * np3 + k] <<" ";
	}
      cout<< endl;
    }
  }
}


dVector error (HTA_1H u)
{
  Error<double, 4> err(1);
  u.mapReduceHTA (err);
  return err.result();
}

void ssor (HTA_1H u, 
	   HTA_1H rsd, 
	   HTA_1H flux, 
	   HTA_1H frct,
	   int myItmax)
{

  r43 = ( 4.0 / 3.0 );
  c1345 = C1 * C3 * C4 * C5;
  c34 = C3 * C4;
 
  const int nPlanes = np1 + np2 + np3 - 2;
  const int size = np1 * np2 * np3;
  bool ind[size];
    
  double tmp = 1.0 / (omega * (2.0 - omega));
  
  timer_start (T_rhs);
  rhs (u, rsd, flux, frct);
  timer_stop (T_rhs);

  Overlap<4> * ol1 = new Overlap<4> (Tuple<4>(0,1,1,0), Tuple<4>(0,1,1,0), ZERO, false);
  HTA_1H rsd1 = HTA_1H(rsd, ol1);

  ShapeH<4> shapeInner2 = shape2.intersect (Shape<4>((R(1, ISIZ1-2), R(1,ISIZ2-2), R(1,ISIZ3-2), R(0,4))));
  HTA_1H rsdInner = rsd(shapeInner2.myshape())(shapeInner2);
  initBool(ind);

  // prepare for the timers
  for (int i = T_total; i <= T_zero; i++)
    timer_clear(i);

  timer_start (T_total);
  for (int i = 0; i < myItmax; i++)
    {
      timer_start (T_misc1);
      rsdInner *= dt;
      timer_stop (T_misc1);
      rsd.setClean();
      /*
      if(debug_vec[0]){
	rep_nrm(rsd1, "mul-rsd1");
	rep_nrm(u, "mul-u");
      }
      */
      for (int m = 0; m < nPlanes; m++)
	{
	  timer_start (T_misc3);
	  fill (ind, m);
	  timer_stop (T_misc3);

	  timer_start (T_exch1);
	  rsd1.sendUpdate(ind);
//	  rsd1.update(ind);
	  timer_stop (T_exch1);
	  
	  timer_start (T_jacld);
	  u.hmap(Jacld(),0, ind);
	  timer_stop (T_jacld);

	  timer_start (T_exch2);
	  rsd1.recvUpdate(ind);
	  timer_stop (T_exch2);


	  timer_start (T_blts);
	  //	  rsd1.hmap (JacldBlts(),u,
	  rsd1.hmap (Blts(),
		     0,
		     ind);
	  
	  timer_stop (T_blts);

	}

      /*
      if(debug_vec[0]){
	rep_nrm(rsd1, "blts-rsd1");
	rep_nrm(u, "blts-u");
      }
      */

      for (int m = nPlanes - 1; m >= 0; m--)
	{
	  
	  timer_start (T_misc3);
	  fill (ind, m);
	  timer_stop (T_misc3);

	  timer_start (T_exch1);
	  rsd1.sendUpdate(ind);
	  //rsd1.update(ind);
	  timer_stop (T_exch1);

	  timer_start(T_jacu);
	  u.hmap(Jacu(), 0, ind);
	  timer_stop(T_jacu);

	  timer_start (T_exch2);
	  rsd1.recvUpdate(ind);
	  timer_stop (T_exch2);

	  timer_start (T_buts);
	  //rsd1.hmap (JacuButs(),u,
	  rsd1.hmap(Buts(),
		    0,
		    ind);
	  timer_stop (T_buts);
	}

      /*
      if(debug_vec[0]){
	rep_nrm(rsd1, "buts-rsd1");
	rep_nrm(u, "buts-u");
      }
      */      

      timer_start (T_misc5);
      u += rsd * tmp ;
      timer_stop (T_misc5);

      //if(debug_vec[0]) rep_nrm(u, "misc0-u");

      timer_start (T_rhs);
      rhs (u, rsd, flux, frct);      
      timer_stop (T_rhs);

      /*
      if(debug_vec[0]){
	rep_nrm(rsd1, "misc-rsd1");
	rep_nrm(u, "misc-u");
      }
      */
    }
  timer_stop (T_total);
  //delete [] ind;
}


int run(char** argv)
{
  //sleep (20);
  //debug_vec[0]=0;
  ipr = IPR_DEFAULT;
  inorm = INORM_DEFAULT;
  itmax = ITMAX_DEFAULT;
  dt = DT_DEFAULT;
  omega = OMEGA_DEFAULT;
  
  int fnum = MPI::nThreads(); //max (MPI::nThreads(), 2); 
  int ndim = int(log((double) fnum)/log(2.0) + 0.00001);
  np1   = int(pow(2.0, (double) (ndim/2)));
  if (ndim % 2 == 1) np1 = np1 + np1;
  np2 = fnum / np1;
  np3 = np1;
  np1 = ISIZ1/1;
  //  np1 = ISIZ1/2; 
  /* Important: the TILED layout can be irregularly partitioned.
   * However, the ROW layout cannot be irregularly partitioned because
   * the ajacency of neighbors is destroyed and the shadow-in region and 
   * shadow-out region of its neighbors is not the same after this partition.
   */
  if (itmax == 300) { /* CLASS = W */
    if (fnum == 3) {
      np1 = 3;
      np2 = 3;
      np3 = 3;
    } else if (fnum == 9) {
      np1 = 3;
      np2 = 3;
      np3 = 3;
    }else if (fnum == 33){
      np1 = 11;
      np2 = 3;
      np3 = 11;
    } else if (fnum == 99) {
      np1 = 33;
      np2 = 3;
      np3 = 33;
    } else if (fnum == 121) {
      np1 = 11;
      np2 = 11;
      np3 = 11;
    }    
  }  


  //  int factor = atoi (argv[argc-1]);  
 
  int factor = 1;
  np1 *= factor; 
  np2 *= factor; 
  np3 *= factor; 

  isiz1 = (int)ceil((double)ISIZ1  / (double)np1);
  isiz2 = (int)ceil((double)ISIZ2  / (double)np2);
  isiz3 = (int)ceil((double)ISIZ3  / (double)np3);
  
  int m1 = ISIZ1%np1;
  int m2 = ISIZ2%np2;
  int m3 = ISIZ3%np3;
  mm[0]=m1;
  mm[1]=m2;
  mm[2]=m3;
  mm[3]=0;
  // make a tuple containing the size for regular tiles.
  isize[0]=isiz1;
  isize[1]=isiz2;
  isize[2]=isiz3;
  isize[3]=5;

  reminder_x = (m1==0)?0:-1;
  reminder_y = (m2==0)?0:-1;
  reminder_z = (m3==0)?0:-1;

  GX = (isiz1) * np1 + reminder_x;//JG: modified
  GY = (isiz2+4) * np2 + reminder_y;
  GZ = (isiz3+4) * np3 + reminder_z;

  //cout << "ITMAX " << itmax << " " << ndim << " " << np1 << " " << np2 << " " << np3 <<" "<< reminder_x << " " << reminder_y << " " << reminder_z << endl;
;
  nx0 = ISIZ1;
  ny0 = ISIZ2;
  nz0 = ISIZ3;
  
  setcoeff();
  
  Overlap<4> * ol = new Overlap<4> (Tuple<4>(0,2,2,0), Tuple<4>(0,2,2,0), ZERO, false);
  Overlap<4> * ol1 = new Overlap<4> (Tuple<4>(0,1,1,0), Tuple<4>(0,1,1,0), ZERO, false);

  HTA_1H t_u    = HTA_1H::alloc (1, (Tuple<4>(isiz1, isiz2, isiz3, 5), Tuple<4>(np1, np2, np3, 1)), ol, NULL, TILE);
  HTA_1H t_rsd  = HTA_1H::alloc (1, (Tuple<4>(isiz1, isiz2, isiz3, 5), Tuple<4>(np1, np2, np3, 1)), ol, NULL, TILE);
  HTA_1H t_flux = HTA_1H::alloc (1, (Tuple<4>(isiz1, isiz2, isiz3, 5), Tuple<4>(np1, np2, np3, 1)), ol1,NULL, TILE);
  HTA_1H t_frct = HTA_1H::alloc (1, (Tuple<4>(isiz1, isiz2, isiz3, 5), Tuple<4>(np1, np2, np3, 1)), ol, NULL, TILE);

  a = new double[/*isiz1* */isiz2*isiz3*5*5];
  b = new double[/*isiz1* */isiz2*isiz3*5*5];
  c = new double[/*isiz1* */isiz2*isiz3*5*5];
  d = new double[/*isiz1* */isiz2*isiz3*5*5];
  tvArray = new double [isiz2*isiz3*5];
  shape2= ShapeH<4>(T(np1, np2, np3, 1));
  //shape2 =  Shape<4> ((R(0, isiz1-1), R(0, isiz2-1),  R(0, isiz3-1), R(0, 4)));

  
  for(int i=0; i<np1; i++)
    for(int j=0; j<np2; j++)
      for(int k=0; k<np3; k++){
	int sx = i<m1? isiz1-1: isiz1-1+reminder_x;
	int sy = j<m2? isiz2-1: isiz2-1+reminder_y;
	int sz = k<m3? isiz3-1: isiz3-1+reminder_z;
	Shape<4> small_shape = Shape<4>((R(0,sx),R(0, sy),  R(0, sz), R(0, 4)));
	shape2.assign(small_shape, T(i,j,k,0));
      }
  
  HTA_1H u0 = HTA_1H(t_u()(shape2));
  HTA_1H rsd0 = HTA_1H(t_rsd()(shape2));
  HTA_1H flux0 = HTA_1H(t_flux()(shape2));
  HTA_1H frct0 = HTA_1H(t_frct()(shape2));

  HTA_1H u =    HTA_1H( u0, ol);
  HTA_1H rsd =  HTA_1H( rsd0, ol);
  HTA_1H flux = HTA_1H( flux0, ol1);
  HTA_1H frct = HTA_1H( frct0, ol);

  setiv (u);
  setbv (u);
  erhs (rsd, frct, flux);
  ssor(u, rsd, flux, frct, 1);
  setiv(u);
  setbv(u);
  ssor(u, rsd, flux, frct, itmax);

  double max_time = timer_read (T_total);
#if (HTA_TRAIT == HTA_TRAIT_MPI)
  double thread_time = timer_read(T_total);
  MPI_Allreduce (&thread_time,
		 &max_time,
		 1,
		 MPI_DOUBLE,
		 MPI_MAX,
		 MPI_COMM_WORLD);
  //Just for verification...
#endif
  
  maxtime = max_time;

  int sumMsgs;
  MPI_Allreduce(&optMsgs, &sumMsgs, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);

  dVector err = error (u);

  double errnm[5];
  double rsdnm[5]; //TODO: Not yet computed
  double frc; //TODO: Not yet computed

  for (int i = 0; i < 5; i++) {
    errnm[i] = sqrt (err.val[i]/((ISIZ1-2)*(ISIZ2-2)*(ISIZ3-2)));
    //   cout << "error " << errnm[i]  << endl;
  }
  
  if (Traits::Default::myPlace() == 0) {
    
    bool verified = false;
    char Class;
    double mflops;
    verify (rsdnm, errnm, frc, &Class, &verified);
    mflops = (double)itmax*(1984.77*(double)nx0
			    *(double)ny0
			    *(double)nz0
			    -10923.3*pow2((double)( nx0+ny0+nz0 )/3.0)
			    +27770.9* (double)( nx0+ny0+nz0 )/3.0
			    -144010.0)
      / (maxtime*1000000.0);
    cout<<" num of messages in focused area is : "<<numMsgs<<endl;
    print_timers();
    c_print_results("LU", Class, nx0,
		    ny0, nz0, itmax, fnum,
		    maxtime, mflops, "          floating point", verified, 
		    NPBVERSION, COMPILETIME, CS1, CS2, CS3, CS4, CS5, CS6, 
		    "(none)");
  }  
  MPI_Barrier (MPI_COMM_WORLD);
  if(Traits::Default::myPlace()==1) {
        sleep (2);
        cout<<"++++++++++++++++++\n";
	print_timers();
  }
  MPI_Barrier (MPI_COMM_WORLD);
  delete [] a;
  delete [] b;
  delete [] c;
  delete [] d;
  delete [] tvArray;
  return 0;
  
}


/*--------------------------------------------------------------------
  --------------------------------------------------------------------*/

static void verify(double xcr[5], double xce[5], double xci,
		   char *Class, bool *verified) {
  
  /*--------------------------------------------------------------------
    c  verification routine                         
    --------------------------------------------------------------------*/
  
  double xcrref[5],xceref[5],xciref, 
    xcrdif[5],xcedif[5],xcidif,
    epsilon, dtref;
  int m;

  /*--------------------------------------------------------------------
    c   tolerance level
    --------------------------------------------------------------------*/
  epsilon = 1.0e-08;

  *Class = 'U';
  *verified = TRUE;

  for (m = 0; m < 5; m++) {
    xcrref[m] = 1.0;
    xceref[m] = 1.0;
  }
  xciref = 1.0;
  if ( nx0 == 12 && ny0 == 12 && nz0 == 12 && itmax == 50)  {
    *Class = 'S';
    dtref = 5.0e-1;

    /*--------------------------------------------------------------------
      c   Reference values of RMS-norms of residual, for the (12X12X12) grid,
      c   after 50 time steps, with  DT = 5.0d-01
      --------------------------------------------------------------------*/
    xcrref[0] = 1.6196343210976702e-02;
    xcrref[1] = 2.1976745164821318e-03;
    xcrref[2] = 1.5179927653399185e-03;
    xcrref[3] = 1.5029584435994323e-03;
    xcrref[4] = 3.4264073155896461e-02;

    /*--------------------------------------------------------------------
      c   Reference values of RMS-norms of solution error, for the (12X12X12) grid,
      c   after 50 time steps, with  DT = 5.0d-01
      --------------------------------------------------------------------*/
    xceref[0] = 6.4223319957960924e-04;
    xceref[1] = 8.4144342047347926e-05;
    xceref[2] = 5.8588269616485186e-05;
    xceref[3] = 5.8474222595157350e-05;
    xceref[4] = 1.3103347914111294e-03;

    /*--------------------------------------------------------------------
      c   Reference value of surface integral, for the (12X12X12) grid,
      c   after 50 time steps, with DT = 5.0d-01
      --------------------------------------------------------------------*/
    xciref = 7.8418928865937083;

  } else if ( nx0 == 33 && ny0 == 33 && nz0 == 33 && itmax == 300) {

    *Class = 'W';   /* SPEC95fp size */
    dtref = 1.5e-3;
    /*--------------------------------------------------------------------
      c   Reference values of RMS-norms of residual, for the (33x33x33) grid,
      c   after 300 time steps, with  DT = 1.5d-3
      --------------------------------------------------------------------*/
    xcrref[0] =   0.1236511638192e+02;
    xcrref[1] =   0.1317228477799e+01;
    xcrref[2] =   0.2550120713095e+01;
    xcrref[3] =   0.2326187750252e+01;
    xcrref[4] =   0.2826799444189e+02;

    /*--------------------------------------------------------------------
      c   Reference values of RMS-norms of solution error, for the (33X33X33) grid,
      --------------------------------------------------------------------*/
    xceref[0] =   0.4867877144216;
    xceref[1] =   0.5064652880982e-01;
    xceref[2] =   0.9281818101960e-01;
    xceref[3] =   0.8570126542733e-01;
    xceref[4] =   0.1084277417792e+01;

    /*--------------------------------------------------------------------
      c   Reference value of surface integral, for the (33X33X33) grid,
      c   after 300 time steps, with  DT = 1.5d-3
      --------------------------------------------------------------------*/
    xciref    =   0.1161399311023e+02;

  } else if ( nx0 == 64 && ny0 == 64 && nz0 == 64 && itmax == 250) {

    *Class = 'A';
    dtref = 2.0e+0;
    /*--------------------------------------------------------------------
      c   Reference values of RMS-norms of residual, for the (64X64X64) grid,
      c   after 250 time steps, with  DT = 2.0d+0.0
      --------------------------------------------------------------------*/
    xcrref[0] = 7.7902107606689367e+02;
    xcrref[1] = 6.3402765259692870e+01;
    xcrref[2] = 1.9499249727292479e+02;
    xcrref[3] = 1.7845301160418537e+02;
    xcrref[4] = 1.8384760349464247e+03;

    /*--------------------------------------------------------------------
      c   Reference values of RMS-norms of solution error, for the (64X64X64) grid,
      c   after 250 time steps, with  DT = 2.0d+0.0
      --------------------------------------------------------------------*/
    xceref[0] = 2.9964085685471943e+01;
    xceref[1] = 2.8194576365003349;
    xceref[2] = 7.3473412698774742;
    xceref[3] = 6.7139225687777051;
    xceref[4] = 7.0715315688392578e+01;

    /*--------------------------------------------------------------------
      c   Reference value of surface integral, for the (64X64X64) grid,
      c   after 250 time steps, with DT = 2.0d+0.0
      --------------------------------------------------------------------*/
    xciref = 2.6030925604886277e+01;

  } else if ( nx0 == 102 && ny0 == 102 && nz0 == 102 && itmax == 250) {

    *Class = 'B';
    dtref = 2.0e+0;

    /*--------------------------------------------------------------------
      c   Reference values of RMS-norms of residual, for the (102X102X102) grid,
      c   after 250 time steps, with  DT = 2.0d+0.0
      --------------------------------------------------------------------*/
    xcrref[0] = 3.5532672969982736e+03;
    xcrref[1] = 2.6214750795310692e+02;
    xcrref[2] = 8.8333721850952190e+02;
    xcrref[3] = 7.7812774739425265e+02;
    xcrref[4] = 7.3087969592545314e+03;

    /*--------------------------------------------------------------------
      c   Reference values of RMS-norms of solution error, for the (102X102X102) 
      c   grid, after 250 time steps, with  DT = 2.0d+0.0
      --------------------------------------------------------------------*/
    xceref[0] = 1.1401176380212709e+02;
    xceref[1] = 8.1098963655421574;
    xceref[2] = 2.8480597317698308e+01;
    xceref[3] = 2.5905394567832939e+01;
    xceref[4] = 2.6054907504857413e+02;

    /*--------------------------------------------------------------------
      c   Reference value of surface integral, for the (102X102X102) grid,
      c   after 250 time steps, with DT = 2.0d+0.0
      --------------------------------------------------------------------*/
    xciref = 4.7887162703308227e+01;

  } else if ( nx0 == 162 && ny0 == 162 && nz0 == 162 && itmax == 250) {

    *Class = 'C';
    dtref = 2.0e+0;

    /*--------------------------------------------------------------------
      c   Reference values of RMS-norms of residual, for the (162X162X162) grid,
      c   after 250 time steps, with  DT = 2.0d+0.0
      --------------------------------------------------------------------*/
    xcrref[0] = 1.03766980323537846e+04;
    xcrref[1] = 8.92212458801008552e+02;
    xcrref[2] = 2.56238814582660871e+03;
    xcrref[3] = 2.19194343857831427e+03;
    xcrref[4] = 1.78078057261061185e+04;

    /*--------------------------------------------------------------------
      c   Reference values of RMS-norms of solution error, for the (162X162X162) 
      c   grid, after 250 time steps, with  DT = 2.0d+0.0
      --------------------------------------------------------------------*/
    xceref[0] = 2.15986399716949279e+02;
    xceref[1] = 1.55789559239863600e+01;
    xceref[2] = 5.41318863077207766e+01;
    xceref[3] = 4.82262643154045421e+01;
    xceref[4] = 4.55902910043250358e+02;

    /*--------------------------------------------------------------------
      c   Reference value of surface integral, for the (162X162X162) grid,
      c   after 250 time steps, with DT = 2.0d+0.0
      --------------------------------------------------------------------*/
    xciref = 6.66404553572181300e+01;
  } else if ( nx0 == 408 && ny0 == 408 && nz0 == 408 && itmax == 300) {
    
    *Class = 'D';
    dtref = 1.0e+0;
    
    /*---------------------------------------------------------------------
      c   Reference values of RMS-norms of residual, for the (408X408X408) grid,
      c   after 300 time steps, with  DT = 1.0d+00
      ---------------------------------------------------------------------*/
    xcrref[0] = 0.4868417937025e+05;
    xcrref[1] = 0.4696371050071e+04;
    xcrref[2] = 0.1218114549776e+05;
    xcrref[3] = 0.1033801493461e+05;
    xcrref[4] = 0.7142398413817e+05;
	
    /*---------------------------------------------------------------------
	   Reference values of RMS-norms of solution error, for the (408X408X408) 
	   grid, after 300 time steps, with  DT = 1.0d+00
      ---------------------------------------------------------------------*/
    xceref[0] = 0.3752393004482e+03;
    xceref[1] = 0.3084128893659e+02;
    xceref[2] = 0.9434276905469e+02;
    xceref[3] = 0.8230686681928e+02;
    xceref[4] = 0.7002620636210e+03;
	    
    /*---------------------------------------------------------------------
      c   Reference value of surface integral, for the (408X408X408) grid,
      c   after 300 time steps, with DT = 1.0d+00
      c---------------------------------------------------------------------*/
    xciref =    0.8334101392503e+02;

  } else {
    *verified = FALSE;
  }

  /*--------------------------------------------------------------------
    c    verification test for residuals if gridsize is either 12X12X12 or 
    c    64X64X64 or 102X102X102 or 162X162X162
    --------------------------------------------------------------------*/

  /*--------------------------------------------------------------------
    c    Compute the difference of solution values and the known reference values.
    --------------------------------------------------------------------*/
  for (m = 0; m < 5; m++) {
           
    // xcrdif[m] = fabs((xcr[m]-xcrref[m])/xcrref[m]);
    xcedif[m] = fabs((xce[m]-xceref[m])/xceref[m]);
           
  }
  //  xcidif = fabs((xci - xciref)/xciref);

  /*--------------------------------------------------------------------
    c    Output the comparison of computed results to known cases.
    --------------------------------------------------------------------*/

  if (*Class != 'U') {
    printf("\n Verification being performed for Class %1c\n", *Class);
    printf(" Accuracy setting for epsilon = %20.13e\n", epsilon);
    if (fabs(dt-dtref) > epsilon) {  
      *verified = FALSE;
      *Class = 'U';
      printf(" DT does not match the reference value of %15.8e\n", dtref);
    }
  } else {
    printf(" Unknown Class\n");
  }

  if (*Class != 'U') {
    printf(" Comparison of RMS-norms of residual\n");
  } else {
    printf(" RMS-norms of residual\n");
  }

  /*  for (m = 0; m < 5; m++) {
      if (*Class  ==  'U') {
      printf("          %2d  %20.13e\n", m, xcr[m]);
      } else if (xcrdif[m] > epsilon) {
      *verified = FALSE;
      printf(" FAILURE: %2d  %20.13e%20.13e%20.13e\n",
      m,xcr[m],xcrref[m],xcrdif[m]);
      } else {
      printf("          %2d  %20.13e%20.13e%20.13e\n",
      m,xcr[m],xcrref[m],xcrdif[m]);
      }
      }*/

  if (*Class != 'U') {
    printf(" Comparison of RMS-norms of solution error\n");
  } else {
    printf(" RMS-norms of solution error\n");
  }
        
  for (m = 0; m < 5; m++) {
    if (*Class  ==  'U') {
      printf("          %2d  %20.13e\n", m, xce[m]);
    } else if (xcedif[m] > epsilon) {
      *verified = FALSE;
      printf(" FAILURE: %2d  %20.13e%20.13e%20.13e\n",
	     m,xce[m],xceref[m],xcedif[m]);
    } else {
      printf("          %2d  %20.13e%20.13e%20.13e\n",
	     m,xce[m],xceref[m],xcedif[m]);
    }
  }
        
  if (*Class != 'U') {
    printf(" Comparison of surface integral\n");
  } else {
    printf(" Surface integral\n");
  }

  /*
    if (*Class  ==  'U') {
    printf("              %20.13e\n", xci);
    } else if (xcidif > epsilon) {
    *verified = FALSE;
    printf(" FAILURE:     %20.13e%20.13e%20.13e\n", 
    xci, xciref, xcidif);
    } else {
    printf("              %20.13e%20.13e%20.13e\n",
    xci, xciref, xcidif);
    }
  */

  if (*Class  ==  'U') {
    printf(" No reference values provided\n");
    printf(" No verification performed\n");
  } else if (*verified) {
    printf(" Verification Successful\n");
  } else {
    printf(" Verification failed\n");
  }
}


#if (HTA_TRAIT == HTA_TRAIT_UPC)
// main is defined in the upc runtime ... (cludge code in main.o)
int upc_main(int argc, char** argv) {
  Traits::Default::init(argc, argv);
  int ret = run(argc, argv);
  Traits::Default::finalize();
  return ret;
}
#else
int main(int argc, char** argv) {
  Traits::Default::init(argc, argv);
  int rank = Traits::Default::myPlace();
  char ranks[50];
  //  sprintf (ranks, "/home/bikshand/htalib/benchmarks/NAS_PRIVATE/bin/rank%d/", rank);
  //  cout << rank << endl;
  //  chdir (ranks);
  int ret = run(argv);
  Traits::Default::finalize();
  return ret;
}
#endif /* HTA */
