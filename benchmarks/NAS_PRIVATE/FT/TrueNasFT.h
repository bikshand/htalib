/* Copyright (c) 2007 Basilio B. Fraguela. Universidade da Coruna */

#ifndef __TRUE_NAS_FT_H__
#define __TRUE_NAS_FT_H__

#include "util/complex"


struct FT
{
  static const int FftBlock = 16;
  static const int FftBlockPad = 18;
  static complex<double> u[MAXDIM];

  static void init()
  { static const double Pi = 3.141592653589793238e+0;

    int m,nu,ku,i,j,ln;
    double t, ti;
    
    nu = MAXDIM;
    m = log2(MAXDIM);
    real (u[0]) = (double)m;
    imag (u[0]) = 0.0;
    ku = 1;
    ln = 1;
    
    for (j = 1; j <= m; j++) {
      t = Pi / ln;
      
      for (i = 0; i <= ln - 1; i++) {
	ti = i * t;
	real (u[i+ku]) = cos(ti);
	imag (u[i+ku]) = sin(ti);
      }
      
      ku = ku + ln;
      ln = 2 * ln;
    }   

  }

  FT (int dim, int dir) : 
    dim_(dim), dir_ (dir) {}

  void operator () (HTA_2H h) const 
  { complex<double> y[2][MAXDIM][FftBlockPad];

    assert (dim_ >=0 && dim_ < 3);

    const MemMapping<3>& mmap = h.memMap();
    const T& tile_size = mmap.leafSize();
    const int d3 = tile_size[0];
    const int d2 = tile_size[1];
    const int d1 = tile_size[2];

    //const T& linear_step = mmap.linearStep();

    /* NY, NX sizings from the pointer come from/match mmap.linearStep() 
    if (Traits::Default::myPlace() == 0) {
      cout << "FT: " << NZ << ' ' << NY << ' ' << NX 
           << " | TSZ=" << tile_size << " | LST=" << mmap.linearStep() << endl;
    }
    */
    
    complex<double> (*const __restrict__ x)[NY][NX] = reinterpret_cast<complex<double> (*)[NY][NX]>(h.raw());
    switch(dim_) {
    case 2: 
      { const int lgsz = log2(d1);

	for(int k = 0 ; k < d3; ++k) {
	  for(int jj = 0; jj < d2; jj += FftBlock) {
	    for(int j = 0; j < FftBlock; ++j)
	      for(int i = 0; i < d1; ++i)
		y[0][i][j] = x[k][jj + j][i];

	    cfftz (lgsz, d1, y[0], y[1]);

	    for(int j = 0; j < FftBlock; ++j)
	      for(int i = 0; i < d1; ++i)
		 x[k][jj + j][i] = y[0][i][j];

	  }
	}

      }
      break;

    case 1:
      { const int lgsz = log2(d2);
	
	for(int k = 0 ; k < d3; ++k) {
	  for(int ii = 0; ii < d1; ii += FftBlock) {
	    for(int j = 0; j < d2; ++j)
	      for(int i = 0; i < FftBlock; ++i)
		y[0][j][i] = x[k][j][ii + i];

	    cfftz (lgsz, d2, y[0], y[1]);

	    for(int j = 0; j < d2; ++j)
	      for(int i = 0; i < FftBlock; ++i)
		x[k][j][ii + i] = y[0][j][i];

	  }
	}

      }
      break;
    }

  }

  void cfftz(int m, int n, complex<double> x[MAXDIM][FftBlockPad], complex<double> y[MAXDIM][FftBlockPad]) const
  { int i, j, l, mx;

    mx = (int)(real (u[0]));
    if ((dir_ != 1 && dir_ != -1) || (m < 1) || (m > mx)) {
      printf("CFFTZ: Either U has not been initialized, or else\n"
	     "one of the input parameters is invalid%5d%5d%5d\n",
	     dir_, m, mx);
      exit(1);
    }

/*--------------------------------------------------------------------
c   Perform one variant of the Stockham FFT.
c-------------------------------------------------------------------*/
    for (l = 1; l <= m; l+=2) {
      fftz2 (l, m, n, FftBlock, FftBlockPad, reinterpret_cast<complex<double>*>(x), reinterpret_cast<complex<double>*>(y));
      if (l == m) break;
      fftz2 (l + 1, m, n, FftBlock, FftBlockPad, reinterpret_cast<complex<double>*>(y), reinterpret_cast<complex<double>*>(x));
    }

    if(l == m) //use memcpy? FftBlockPad * n * sizeof(complex<double>)
      for(j = 0; j < n; ++j)
	for(i = 0; i < FftBlock; ++i)
	  x[j][i] = y[j][i];
  }

  void fftz2 (int l, int m, int n, int ny, int ny1, complex<double>* x, complex<double>* y) const
  {
    /*--------------------------------------------------------------------
      c-------------------------------------------------------------------*/

    /*--------------------------------------------------------------------
      c   Performs the L-th iteration of the second variant of the Stockham FFT.
      c-------------------------------------------------------------------*/
    
    int k,n1,li,lj,lk,ku,i,j,i11,i12,i21,i22;
    complex<double> u1,x11,x21;
    
    /*--------------------------------------------------------------------
      c   Set initial parameters.
      c-------------------------------------------------------------------*/
    
    n1 = n / 2;
    if (l-1 == 0) {
      lk = 1;
    } else {
      lk = 2 << ((l - 1)-1);
    }
    if (m-l == 0) {
      li = 1;
    } else {
      li = 2 << ((m - l)-1);
    }
    lj = 2 * lk;
    ku = li;

    for (i = 0; i < li; i++) {
      
      i11 = i * lk;
      i12 = i11 + n1;
      i21 = i * lj;
      i22 = i21 + lk;
      if (dir_ >= 1) {
	real(u1) = real(u[ku+i]);
	imag(u1) = imag(u[ku+i]);
      } else {
	real(u1) = real(u[ku+i]);
	imag(u1) = -imag(u[ku+i]);
      }

      /*--------------------------------------------------------------------
	c   This loop is vectorizable.
	c-------------------------------------------------------------------*/
      for (k = 0; k < lk; k++) {
	for (j = 0; j < ny; j++) {

	  assert ((i11 + k) < n);
	  double x11real, x11imag;
	  double x21real, x21imag;

	  x11real = real (x[(i11 + k) * ny1 + j]);
	  x11imag = imag (x[(i11 + k) * ny1 + j]);
	  x21real = real (x[(i12 + k) * ny1 + j]);
	  x21imag = imag (x[(i12 + k) * ny1 + j]);
	  real (y[(i21 + k) * ny1 + j]) = x11real + x21real;
	  imag (y[(i21 + k) * ny1 + j]) = x11imag + x21imag;
	  real (y[(i22 + k) * ny1 + j]) = real (u1) * (x11real - x21real)
	    - imag (u1) * (x11imag - x21imag);
	  imag (y[(i22 + k) * ny1 + j]) = real (u1) * (x11imag - x21imag)
	    + imag (u1) * (x11real - x21real);
	}
      }
    }
  }

private : 
  const int dim_;
  const int dir_;
};

complex<double> FT::u[MAXDIM];

#endif
