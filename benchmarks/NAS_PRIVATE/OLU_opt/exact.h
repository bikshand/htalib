#include "lu.h"
#include "applu.h"
#include "ShapeH.h"
#include "MapReduceHTA.h"

double  r43;
double  c1345;
double  c34;


typedef HTA<double, 4> HTA_2H;

typedef Triplet R;
typedef Tuple<4> T;
int isiz1;
int isiz2;
int isiz3;

int np1;
int np2;
int np3;

struct Erhs   
{
  void operator() (HTA_2H rsd1,
		   HTA_2H flux1,
		   HTA_2H frct1)
  {        

    /*--------------------------------------------------------------------
      c   xi-direction flux differences
      --------------------------------------------------------------------*/
    double * __restrict__ rsd = rsd1.raw();
    double * __restrict__ flux = flux1.raw();
    double * __restrict__ frct = frct1.raw();
    const int step_frct_0 = frct1.memMap().linearStep()[0];
    const int step_frct_1 = frct1.memMap().linearStep()[1];
    const int step_frct_2 = 5; //frct1.memMap().linearStep()[2];
    //int step_frct_3 = frct1.memMap().linearStep()[3];

    const int step_flux_0 = flux1.memMap().linearStep()[0];
    const int step_flux_1 = flux1.memMap().linearStep()[1];
    const int step_flux_2 = 5; //flux1.memMap().linearStep()[2];
    //int step_flux_3 = flux1.memMap().linearStep()[3];

    const int step_rsd_0 = rsd1.memMap().linearStep()[0];
    const int step_rsd_1 = rsd1.memMap().linearStep()[1];
    const int step_rsd_2 = 5; //rsd1.memMap().linearStep()[2];
    //int step_rsd_3 = rsd1.memMap().linearStep()[3];

    Tuple<4> pos = rsd1.memMap().leafPos();
    Tuple<4> size = rsd1.shape().size();  
    int ist, jst, kst, iend, jend, kend;
    ist = jst = kst = 0;
    iend = size[0]-1;
    jend = size[1]-1;
    kend = size[2]-1;
    
    if(pos[0]==0){
      ist = 1;
    }
    if(pos[0]+size[0] == GX){//JG no overlap
      iend = size[0]-2;
    }
    if(pos[1]==0){
      jst = 1;
    }
    if(pos[1]+size[1]+4==GY){
      jend = size[1]-2;
    }
    
    if(pos[2]==0){
      kst = 1;
    }
    if(pos[2]+size[2]+4==GZ){
      kend = size[2]-2;
    }
    
    int L1 = -1;
    if(pos[0]==0){
      L1 = 0;
    }
    int L2 = size[0];
    if(pos[0]+size[0]==GX){
      L2 = size[0]-1;
    }
    for (int i = L1; i <= L2; i++)
      for (int j = jst; j <=jend; j++)
	for (int k = kst; k <=kend; k++)
	  {

	    flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (0)] =  
	      rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (1)];
	    double u21 =  
	      rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (1)] /  
	      rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (0)];
	    double q = 0.50 * ( 
			       rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (1)] *  
			       rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (1)]
			       +  
			       rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (2)] *  
			       rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (2)]
			       +  
			       rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (3)] *  
			       rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (3)])
	      /  
	      rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (0)];
	     
	    flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (1)] =  
	      rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (1)] * u21 + C2 * 
	      ( 
	       rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (4)] - q);
	     
	    flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (2)] =  
	      rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (2)] * u21;
	     
	    flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (3)] =  
	      rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (3)] * u21;
	     
	    flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (4)] = 
	      (C1 *
	       rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (4)] - C2 * q) * u21; 	 
	  }

    for (int i = ist; i <=iend; i++)
      for (int j = jst; j <=jend; j++)
	for (int k = kst; k <=kend; k++)
	  for (int m = 0; m < 5; m++)
	    frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (m)] =   
	      frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (m)] 
	      -  tx2 * (  flux[(i+1) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (m)] -  
			  flux[(i-1) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (m)]);  


    for (int i = ist; i <= L2; i++)
      for (int j = jst; j <=jend; j++)
	for (int k = kst; k <=kend; k++)
	  {
	    
	    double tmp =  1.0 /  
	      rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (0)];
	    double u21i = tmp *  
	      rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (1)];
	    double u31i = tmp *  
	      rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (2)];
	    double u41i = tmp *  
	      rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (3)];
	    double u51i = tmp *  
	      rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (4)];
	    
	    tmp = 1.0 /  
	      rsd[(i-1) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (0)];
	    double u21im1 = tmp *  
	      rsd[(i-1) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (1)];
	    double u31im1 = tmp *  
	      rsd[(i-1) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (2)];
	    double u41im1 = tmp *  
	      rsd[(i-1) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (3)];
	    double u51im1 = tmp *  
	      rsd[(i-1) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (4)];
	    
	     
	    flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (1)] = (4.0/3.0) * tx3 *  ( u21i - u21im1 );
	     
	    flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (2)] = tx3 * ( u31i - u31im1 );
	     
	    flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (3)] = tx3 * ( u41i - u41im1 );
	     
	    flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (4)] = 0.50 * ( 1.0 - C1*C5 )
	      * tx3 * ( ( u21i * u21i + u31i * u31i + u41i * u41i )
			- ( u21im1*u21im1 + u31im1*u31im1 + u41im1*u41im1 ) )
	      + (1.0/6.0) * tx3 * ( u21i*u21i - u21im1*u21im1 )
	      + C1 * C5 * tx3 * ( u51i - u51im1 ); 	
	  }     

    for (int i = ist; i <=iend; i++)
      for (int j = jst; j <=jend; j++)
	for (int k = kst; k <=kend; k++)
	  {	  	    
	     
	    frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (0)] =   
	      frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (0)]
	      + tx1  * dx1 * ( 
			      rsd[(i-1) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (0)]
			      - 2.0 *  
			      rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (0)]
			      +       	     
			      rsd[(i+1) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (0)]);    
	     
	    frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (1)] =  
	      frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (1)]
	      + tx3 * C3 * C4 * (  
				 flux[(i+1) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (1)] -  
				 flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (1)])
	      + dx2 * tx1 * (             
			     rsd[(i-1) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (1)]
			     - 2.0 *  
			     rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (1)]
			     +            
			     rsd[(i+1) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (1)]) ;    
	     
	    frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (2)] =   
	      frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (2)]
	      + tx3 * C3 * C4 * (  
				 flux[(i+1) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (2)] -  
				 flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (2)] )
	      + dx3 * tx1 * (             
			     rsd[(i-1) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (2)]
			     - 2.0 *  
			     rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (2)]
			     +            
			     rsd[(i+1) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (2)]);    
	     
	    frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (3)] =   
	      frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (3)]
	      + tx3 * C3 * C4 * (  
				 flux[(i+1) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (3)] -  
				 flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (3)] )
	      + dx4 * tx1 * (             
			     rsd[(i-1) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (3)]
			     - 2.0 *  
			     rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (3)]
			     +            
			     rsd[(i+1) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (3)]);    
	     
	    frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (4)] = 
	       
	      frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (4)]
	      + tx3 * C3 * C4 * (  
				 flux[(i+1) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (4)] -  
				 flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (4)] )
	      + dx5 * tx1 * (             
			     rsd[(i-1) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (4)]
			     - 2.0 *  
			     rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (4)]
			     +            
			     rsd[(i+1) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (4)]);
	  }

    if (pos[0] == 0) //JG: need to modify the number index since the starting pos is different.
      {
	for (int j = jst; j <=jend; j++)
	  for (int k = kst; k <=kend; k++)
	    {
	      
	      for (int m = 0; m < 5; m++) {
		 
                frct[(1) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (m)] =  
		  frct[(1) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (m)] - 
		  dssp * (
			  + 5.0 *  
			  rsd[(1) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (m)]
			  - 4.0 *  
			  rsd[(2) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (m)]
			  +  
			  rsd[(3) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (m)]);  
		
		 
                frct[(2) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (m)] =  
		  frct[(2) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (m)] - 
		  dssp * (
			  - 4.0 *  
			  rsd[(1) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (m)]
			  + 6.0 *  
			  rsd[(2) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (m)]
			  - 4.0 *  
			  rsd[(3) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (m)]
			  +  
			  rsd[(4) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (m)]);  
	      }
	    }
      }

    int ist1 = 0;
    int iend1 = size[0] -1;
    if (pos[0] < 3) ist1 = 3-pos[0];
    if (pos[0]+size[0]>GX-3){iend1 = GX-pos[0]-4;}

    for (int i = ist1; i <=iend1 ; i++)
      for (int j = jst; j <=jend; j++)
	for (int k = kst; k <=kend; k++)
	  {
	    
	    for (int m = 0; m < 5; m++)
	       
	      frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (m)] =  
                frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (m)] - 
		dssp * ( 
			rsd[(i-2) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (m)]
			- 4.0 *  
			rsd[(i-1) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (m)]
			+ 6.0 *  
			rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (m)]
			- 4.0 *  
			rsd[(i+1) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (m)]
			+  
			rsd[(i+2) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (m)]);  
	  }
    
    if (pos[0] + size[0] == GX)       //JG: no overlap
      {
	for (int j = jst; j <=jend; j++)
	  for (int k = kst; k <=kend; k++)
	    {
	      for (int m = 0; m < 5; m++)
		frct[(size[0]-3) *  step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (m)] +=  
		  -dssp * (rsd[ (size[0]-5) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (m)]
			   - 4.0 * rsd[(size[0]-4) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (m)]
			   + 6.0 * rsd[(size[0]-3) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (m)]
			   - 4.0 * rsd[(size[0]-2) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (m)]);
	      for (int m = 0; m < 5; m++)
		frct[(size[0]-2) *  step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (m)]+=
		  -dssp * (rsd[(size[0]-4) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (m)]
			   - 4.0 * rsd[(size[0]-3) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (m)]
			   + 5.0 * rsd[(size[0]-2) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (m)]);
	    }
      }


    /*--------------------------------------------------------------------
      c   Eta-direction flux differences
      --------------------------------------------------------------------*/


     
    L1 = -1;
    if(pos[1]==0){
      L1 = 0;
    }
    L2 = size[1];
    if(pos[1]+size[1]+4==GY){
      L2 = size[1]-1;
    }


    for (int i = ist; i <= iend ; i++)
      for (int j = L1; j <=L2; j++)
	for (int k = kst; k <=kend; k++) {
	   
	  flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (0)] =  
	    rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (2)];
	  double u31 =  
	    rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (2)] /  
	    rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (0)];
	  double q = 0.50 * (   
			     rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (1)] *  
			     rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (1)]
			     +  
			     rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (2)] *  
			     rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (2)]
			     +  
			     rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (3)] *  
			     rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (3)] )
	    /  
	    rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (0)];
	   
	  flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (1)] =  
	    rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (1)] * u31;
	   
	  flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (2)] =  
	    rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (2)] * u31 + C2 * 
	    (  
	     rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (4)] - q );
	   
	  flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (3)] =  
	    rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (3)] * u31;
	   
	  flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (4)] = 
	    ( C1 *  
	      rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (4)] - C2 * q ) * u31;
	  assert (q != 0);
	  assert (u31 != 0);
	}

    for (int i = ist; i <=iend; i++)
      for (int j = jst; j <=jend; j++)
	for (int k = kst; k <=kend; k++)
	  {
	   
	    for (int m = 0; m < 5; m++)
	       
	      frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (m)] =   
                frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (m)] -  
		tx2 * ( 
		       flux[(i) * step_flux_0 + (j+1) * step_flux_1 + (k) * step_flux_2 + (m)] -  
		       flux[(i) * step_flux_0 + (j-1) * step_flux_1 + (k) * step_flux_2 + (m)]);  
	  }
    
    for (int i = ist; i <=iend; i++)
      for (int j = jst; j <=L2; j++)
	for (int k = kst; k <=kend; k++) {
	  
  
	  double tmp =  1.0 /  
	    rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (0)];
	  double u21j = tmp *  
	    rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (1)];
	  double u31j = tmp *  
	    rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (2)];
	  double u41j = tmp *  
	    rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (3)];
	  double u51j = tmp *  
	    rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (4)];
	  
	  tmp = 1.0 /  
	    rsd[(i) * step_rsd_0 + (j-1) * step_rsd_1 + (k) * step_rsd_2 + (0)];
	  double u21jm1 = tmp *  
	    rsd[(i) * step_rsd_0 + (j-1) * step_rsd_1 + (k) * step_rsd_2 + (1)];
	  double u31jm1 = tmp *  
	    rsd[(i) * step_rsd_0 + (j-1) * step_rsd_1 + (k) * step_rsd_2 + (2)];
	  double u41jm1 = tmp *  
	    rsd[(i) * step_rsd_0 + (j-1) * step_rsd_1 + (k) * step_rsd_2 + (3)];
	  double u51jm1 = tmp *  
	    rsd[(i) * step_rsd_0 + (j-1) * step_rsd_1 + (k) * step_rsd_2 + (4)];
	  
	   
	  flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (1)] = ty3 * ( u21j - u21jm1 );
	   
	  flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (2)] = (4.0/3.0) * ty3 *
	    ( u31j - u31jm1 );
	   
	  flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (3)] = ty3 * ( u41j - u41jm1 );
	   
	  flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (4)] = 0.50 * ( 1.0 - C1*C5 )
	    * ty3 * ( ( u21j * u21j + u31j * u31j + u41j * u41j )
		      - ( u21jm1*u21jm1 + u31jm1*u31jm1 + u41jm1*u41jm1 ) )
	    + (1.0/6.0) * ty3 * ( u31j*u31j - u31jm1*u31jm1 )
	    + C1 * C5 * ty3 * ( u51j - u51jm1 ); 	
	}
    
    for (int i = ist; i <=iend; i++)
      for (int j = jst; j <=jend; j++)
	for (int k = kst; k <=kend; k++) {
	  
	   
	   
	  frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (0)] =   
	    frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (0)]
	    + ty1  * dy1 * ( 
			    rsd[(i) * step_rsd_0 + (j-1) * step_rsd_1 + (k) * step_rsd_2 + (0)]
			    - 2.0 *  
			    rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (0)]
			    +       	     
			    rsd[(i) * step_rsd_0 + (j+1) * step_rsd_1 + (k) * step_rsd_2 + (0)]);    
	   
	  frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (1)] =  
	    frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (1)]
	    + ty3 * C3 * C4 * (  
			       flux[(i) * step_flux_0 + (j+1) * step_flux_1 + (k) * step_flux_2 + (1)] -  
			       flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (1)])
	    + dy2 * ty1 * (             
			   rsd[(i) * step_rsd_0 + (j-1) * step_rsd_1 + (k) * step_rsd_2 + (1)]
			   - 2.0 *  
			   rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (1)]
			   +            
			   rsd[(i) * step_rsd_0 + (j+1) * step_rsd_1 + (k) * step_rsd_2 + (1)]) ;    
	   
	  frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (2)] =   
	    frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (2)]
	    + ty3 * C3 * C4 * (  
			       flux[(i) * step_flux_0 + (j+1) * step_flux_1 + (k) * step_flux_2 + (2)] -  
			       flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (2)] )
	    + dy3 * ty1 * (             
			   rsd[(i) * step_rsd_0 + (j-1) * step_rsd_1 + (k) * step_rsd_2 + (2)]
			   - 2.0 *  
			   rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (2)]
			   +            
			   rsd[(i) * step_rsd_0 + (j+1) * step_rsd_1 + (k) * step_rsd_2 + (2)]);    
	   
	  frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (3)] =   
	    frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (3)]
	    + ty3 * C3 * C4 * (  
			       flux[(i) * step_flux_0 + (j+1) * step_flux_1 + (k) * step_flux_2 + (3)] -  
			       flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (3)] )
	    + dy4 * ty1 * (             
			   rsd[(i) * step_rsd_0 + (j-1) * step_rsd_1 + (k) * step_rsd_2 + (3)]
			   - 2.0 *  
			   rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (3)]
			   +            
			   rsd[(i) * step_rsd_0 + (j+1) * step_rsd_1 + (k) * step_rsd_2 + (3)]);    
	   
	  frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (4)] = 
	     
	    frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (4)]
	    + ty3 * C3 * C4 * (  
			       flux[(i) * step_flux_0 + (j+1) * step_flux_1 + (k) * step_flux_2 + (4)] -  
			       flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (4)] )
	    + dy5 * ty1 * (             
			   rsd[(i) * step_rsd_0 + (j-1) * step_rsd_1 + (k) * step_rsd_2 + (4)]
			   - 2.0 *  
			   rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (4)]
			   +            
			   rsd[(i) * step_rsd_0 + (j+1) * step_rsd_1 + (k) * step_rsd_2 + (4)]);
	}
    
    if (pos[1] == 0)
      {
	for (int i = ist; i <=iend; i++)
	  for (int k = kst; k <=kend; k++)
	    {
	      
	      for (int m = 0; m < 5; m++) {
		 
                frct[(i) * step_frct_0 + (1) * step_frct_1 + (k) * step_frct_2 + (m)] =  
		  frct[(i) * step_frct_0 + (1) * step_frct_1 + (k) * step_frct_2 + (m)] - 
		  dssp * (
			  + 5.0 *  
			  rsd[(i) * step_rsd_0 + (1) * step_rsd_1 + (k) * step_rsd_2 + (m)]
			  - 4.0 *  
			  rsd[(i) * step_rsd_0 + (2) * step_rsd_1 + (k) * step_rsd_2 + (m)]
			  +  
			  rsd[(i) * step_rsd_0 + (3) * step_rsd_1 + (k) * step_rsd_2 + (m)]);  
		
		 
                frct[(i) * step_frct_0 + (2) * step_frct_1 + (k) * step_frct_2 + (m)] =  
		  frct[(i) * step_frct_0 + (2) * step_frct_1 + (k) * step_frct_2 + (m)] - 
		  dssp * (
			  - 4.0 *  
			  rsd[(i) * step_rsd_0 + (1) * step_rsd_1 + (k) * step_rsd_2 + (m)]
			  + 6.0 *  
			  rsd[(i) * step_rsd_0 + (2) * step_rsd_1 + (k) * step_rsd_2 + (m)]
			  - 4.0 *  
			  rsd[(i) * step_rsd_0 + (3) * step_rsd_1 + (k) * step_rsd_2 + (m)]
			  +  
			  rsd[(i) * step_rsd_0 + (4) * step_rsd_1 + (k) * step_rsd_2 + (m)]);  
	      }
	    }
      }
    
    int jst1 = 0;
    int jend1 = size[1] - 1;
    
    if (pos[1] == 0) jst1 = 3;
    if (pos[1] + size[1] +4 == GY)  { jend1 = size[1]-4; }
    
    for (int i = ist; i <=iend; i++)
      for (int j = jst1; j <=jend1; j++)
	for (int k = kst; k <=kend; k++)
	  {	    
	    for (int m = 0; m < 5; m++)
	       
	      frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (m)] =  
                frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (m)]
		- dssp * ( 
			  rsd[(i) * step_rsd_0 + (j-2) * step_rsd_1 + (k) * step_rsd_2 + (m)]
			  - 4.0 *
			  rsd[(i) * step_rsd_0 + (j-1) * step_rsd_1 + (k) * step_rsd_2 + (m)]
			  + 6.0 *
			  rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (m)]
			  - 4.0 *
			  rsd[(i) * step_rsd_0 + (j+1) * step_rsd_1 + (k) * step_rsd_2 + (m)]
			  +
			  rsd[(i) * step_rsd_0 + (j+2) * step_rsd_1 + (k) * step_rsd_2 + (m)]);
	  }
    
    if (pos[1] + size[1] +4 == GY)       
      {
	for (int i = ist; i <=iend; i++)
	  for (int k = kst; k <=kend; k++)
	    {
	      for (int m = 0; m < 5; m++)
		frct[(i) * step_frct_0 + (size[1]-3) * step_frct_1 + (k) * step_frct_2 + (m)] =
		  frct[(i) * step_frct_0 + (size[1]-3) * step_frct_1 + (k) * step_frct_2 + (m)]-
		  dssp * (rsd[(i) * step_rsd_0 + (size[1]-5) * step_rsd_1 + (k) * step_rsd_2 + (m)]
			  - 4.0 * rsd[(i) * step_rsd_0 + (size[1]-4) * step_rsd_1 + (k) * step_rsd_2 + (m)]
			  + 6.0 * rsd[(i) * step_rsd_0 + (size[1]-3) * step_rsd_1 + (k) * step_rsd_2 + (m)]
			  - 4.0 * rsd[(i) * step_rsd_0 + (size[1]-2) * step_rsd_1 + (k) * step_rsd_2 + (m)]);
	       
	      for (int m = 0; m < 5; m++)
		frct[(i) * step_frct_0 + (size[1]-2) * step_frct_1 + (k) * step_frct_2 + (m)] =
                  frct[(i) * step_frct_0 + (size[1]-2) * step_frct_1 + (k) * step_frct_2 + (m)]-
		  dssp * (rsd[(i) * step_rsd_0 + (size[1]-4) * step_rsd_1 + (k) * step_rsd_2 + (m)]
			  - 4.0 *  rsd[(i) * step_rsd_0 + (size[1]-3) * step_rsd_1 + (k) * step_rsd_2 + (m)]
			  + 5.0 * rsd[(i) * step_rsd_0 + (size[1]-2) * step_rsd_1 + (k) * step_rsd_2 + (m)]);
	    }
	 
      }

    /*--------------------------------------------------------------------
      c   Zeta-direction flux differences
      --------------------------------------------------------------------*/

    
    L1 = -1;
    if(pos[2]==0){
      L1 = 0;
    }
    L2 = size[2];
    if(pos[2]+size[2]+4==GZ){
      L2 = size[2]-1;
    }
    
    for (int i = ist; i <=iend; i++)
      for (int j = jst; j <=jend; j++)
	for (int k = L1; k <=L2; k++) {
	   
	  flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (0)] =  
	    rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (3)];
	  double u41 =  
	    rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (3)] /  
	    rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (0)];
	  double q = 0.50 * (   
			     rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (1)] *  
			     rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (1)]
			     +  
			     rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (2)] *  
			     rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (2)]
			     +  
			     rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (3)] *  
			     rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (3)] )
	    /  
	    rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (0)];
	   
	  flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (1)] =  
	    rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (1)] * u41;
	   
	  flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (2)] =  
	    rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (2)] * u41;
	   
	  flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (3)] =  
	    rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (3)] * u41 + 
	    C2 * (  
		  rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (4)] - q);
	   
	  flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (4)] = 
	    ( C1 *  
	      rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (4)] - C2 * q ) * u41;
	  assert (q != 0);
	  assert (u41 != 0);
	}


    for (int i = ist; i <=iend; i++)
      for (int j = jst; j <=jend; j++)
	for (int k = kst; k <=kend; k++)
	  {
	   
	    for (int m = 0; m < 5; m++)
	       
	      frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (m)] =   
                frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (m)] -  
		tx2 * ( 
		       flux[(i) * step_flux_0 + (j) * step_flux_1 + (k+1) * step_flux_2 + (m)] -  
		       flux[(i) * step_flux_0 + (j) * step_flux_1 + (k-1) * step_flux_2 + (m)]);  
	  }

    for (int i = ist; i <=iend; i++)
      for (int j = jst; j <=jend; j++)
	for (int k = kst; k <=L2; k++) {
	  double tmp =  1.0 /  
	    rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (0)];
	  double u21j = tmp *  
	    rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (1)];
	  double u31j = tmp *  
	    rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (2)];
	  double u41j = tmp *  
	    rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (3)];
	  double u51j = tmp *  
	    rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (4)];
	  
	  tmp = 1.0 /  
	    rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k-1) * step_rsd_2 + (0)];
	  double u21jm1 = tmp *  
	    rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k-1) * step_rsd_2 + (1)];
	  double u31jm1 = tmp *  
	    rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k-1) * step_rsd_2 + (2)];
	  double u41jm1 = tmp *  
	    rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k-1) * step_rsd_2 + (3)];
	  double u51jm1 = tmp *  
	    rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k-1) * step_rsd_2 + (4)];
    
	   
	  flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (1)] = tz3 * ( u21j - u21jm1 );
	   
	  flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (2)] =  tz3 * ( u31j - u31jm1 );     
	   
	  flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (3)] =  (4.0/3.0) * tz3 *
	    ( u41j - u41jm1 );
	   
	  flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (4)] = 0.50 * ( 1.0 - C1*C5 )
	    * tz3 * ( ( u21j * u21j + u31j * u31j + u41j * u41j )
		      - ( u21jm1*u21jm1 + u31jm1*u31jm1 + u41jm1*u41jm1 ) )
	    + (1.0/6.0) * tz3 * ( u41j*u41j - u41jm1*u41jm1 )
	    + C1 * C5 * tz3 * ( u51j - u51jm1 ); 	
	}

    for (int i = ist; i <=iend; i++)
      for (int j = jst; j <=jend; j++)
	for (int k = kst; k <=kend; k++) {
	   
	  frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (0)] =   
	    frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (0)]
	    + tz1  * dz1 * ( 
			    rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k-1) * step_rsd_2 + (0)]
			    - 2.0 *  
			    rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (0)]
			    +       	     
			    rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k+1) * step_rsd_2 + (0)]);    
	   
	  frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (1)] =  
	    frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (1)]
	    + tz3 * C3 * C4 * (  
			       flux[(i) * step_flux_0 + (j) * step_flux_1 + (k+1) * step_flux_2 + (1)] -  
			       flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (1)])
	    + dz2 * tz1 * (             
			   rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k-1) * step_rsd_2 + (1)]
			   - 2.0 *  
			   rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (1)]
			   +            
			   rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k+1) * step_rsd_2 + (1)]) ;    
	   
	  frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (2)] =   
	    frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (2)]
	    + tz3 * C3 * C4 * (  
			       flux[(i) * step_flux_0 + (j) * step_flux_1 + (k+1) * step_flux_2 + (2)] -  
			       flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (2)] )
	    + dz3 * tz1 * (             
			   rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k-1) * step_rsd_2 + (2)]
			   - 2.0 *  
			   rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (2)]
			   +            
			   rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k+1) * step_rsd_2 + (2)]);    
	   
	  frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (3)] =   
	    frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (3)]
	    + tz3 * C3 * C4 * (  
			       flux[(i) * step_flux_0 + (j) * step_flux_1 + (k+1) * step_flux_2 + (3)] -  
			       flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (3)] )
	    + dz4 * tz1 * (             
			   rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k-1) * step_rsd_2 + (3)]
			   - 2.0 *  
			   rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (3)]
			   +            
			   rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k+1) * step_rsd_2 + (3)]);    
	   
	  frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (4)] = 
	     
	    frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (4)]
	    + tz3 * C3 * C4 * (  
			       flux[(i) * step_flux_0 + (j) * step_flux_1 + (k+1) * step_flux_2 + (4)] -  
			       flux[(i) * step_flux_0 + (j) * step_flux_1 + (k) * step_flux_2 + (4)] )
	    + dz5 * tz1 * (             
			   rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k-1) * step_rsd_2 + (4)]
			   - 2.0 *  
			   rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (4)]
			   +            
			   rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k+1) * step_rsd_2 + (4)]);
	}

    if (pos[2] == 0)
      {
	for (int i = ist; i <=iend; i++)
	  for (int j = jst; j <=jend; j++)
	    for (int m = 0; m < 5; m++) {
	      frct[(i) * step_frct_0 + (j) * step_frct_1 + (1) * step_frct_2 + (m)] =
		frct[(i) * step_frct_0 + (j) * step_frct_1 + (1) * step_frct_2 + (m)]
		- dssp * (
			  + 5.0 *  
			  rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (1) * step_rsd_2 + (m)]
			  - 4.0 *  
			  rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (2) * step_rsd_2 + (m)]
			  +  
			  rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (3) * step_rsd_2 + (m)]);


	      frct[(i) * step_frct_0 + (j) * step_frct_1 + (2) * step_frct_2 + (m)] =  
		frct[(i) * step_frct_0 + (j) * step_frct_1 + (2) * step_frct_2 + (m)] -
		dssp * (
			- 4.0 *  
			rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (1) * step_rsd_2 + (m)]
			+ 6.0 *  
			rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (2) * step_rsd_2 + (m)]
			- 4.0 *  
			rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (3) * step_rsd_2 + (m)]
			+  
			rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (4) * step_rsd_2 + (m)]);  
	    }
      }

    int kst1 = 0;
    int kend1 = size[2] - 1;
    
    if (pos[2] == 0) kst1 = 3;
    if (pos[2] + size[2]+4 == GZ)  { kend1 = size[2]-4; }
    
    for (int i = ist; i <=iend; i++)
      for (int j = jst; j <=jend; j++)
	for (int k = kst1; k <=kend1; k++)
	  {	    
	    for (int m = 0; m < 5; m++)
	       
	      frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (m)] =  
                frct[(i) * step_frct_0 + (j) * step_frct_1 + (k) * step_frct_2 + (m)] - 
		dssp * ( 
			rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k-2) * step_rsd_2 + (m)]
			- 4.0 *  
			rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k-1) * step_rsd_2 + (m)]
			+ 6.0 *  
			rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k) * step_rsd_2 + (m)]
			- 4.0 *  
			rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k+1) * step_rsd_2 + (m)]
			+  
			rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (k+2) * step_rsd_2 + (m)]);  
	  }

    if (pos[2] + size[2]+4 == GZ)       
      {
	for (int i = ist; i <=iend; i++)
	  for (int j = jst; j <=jend; j++)
	    {
	      for (int m = 0; m < 5; m++)
		frct[(i) * step_frct_0 + (j) * step_frct_1 + (size[2]-3) * step_frct_2 + (m)] =
		  frct[(i) * step_frct_0 + (j) * step_frct_1 + (size[2]-3) * step_frct_2 + (m)] -
		  dssp * (rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (size[2]-5) * step_rsd_2 + (m)]
			  - 4.0 * rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (size[2]-4) * step_rsd_2 + (m)]
			  + 6.0 * rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (size[2]-3) * step_rsd_2 + (m)]
			  - 4.0 * rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (size[2]-2) * step_rsd_2 + (m)]);
	       
	      for (int m = 0; m < 5; m++)
		frct[(i) * step_frct_0 + (j) * step_frct_1 + (size[2]-2) * step_frct_2 + (m)] =
                  frct[(i) * step_frct_0 + (j) * step_frct_1 + (size[2]-2) * step_frct_2 + (m)] -
		  dssp * (rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (size[2]-4) * step_rsd_2 + (m)]
			  - 4.0 * rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (size[2]-3) * step_rsd_2 + (m)]
			  + 5.0 * rsd[(i) * step_rsd_0 + (j) * step_rsd_1 + (size[2]-2) * step_rsd_2 + (m)]);
	    }
	 
      }    

  }

};

void erhs1(HTA_2H rsd, 
	   HTA_2H flux,
	   HTA_2H frct)
{   
 
  rsd.hmap(Erhs(),
	   flux,
	   frct,
	   0);

}


static void exact( int i, int j, int k, double u000ijk[5] ) {

  /*--------------------------------------------------------------------
    c
    c   compute the exact solution at (i,j,k)
    c
    --------------------------------------------------------------------*/

  /*--------------------------------------------------------------------
    c  local variables
    --------------------------------------------------------------------*/
  int m;
  double xi, eta, zeta;

  xi  = ((double)i) / (double) (ISIZ1 - 1);
  eta  = ((double)j) / (double) (ISIZ2 - 1);
  zeta = ((double)k) / (double) (ISIZ3 - 1);

  for (m = 0; m < 5; m++) {
    u000ijk[m] =  ce[m][0]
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


static void exact (int i, int j, int k, int iL, int jL, int kL, HTA<double, 4> h) {

  /*--------------------------------------------------------------------
    c
    c   compute the exact solution at (i,j,k)
    c
    --------------------------------------------------------------------*/

  /*--------------------------------------------------------------------
    c  local variables
    --------------------------------------------------------------------*/
  int m;
  double xi, eta, zeta;

  xi  = ((double)i) / (double) (ISIZ1 - 1);
  eta  = ((double)j) / (double) (ISIZ2 - 1);
  zeta = ((double)k) / (double) (ISIZ3 - 1);

  for (m = 0; m < 5; m++) {
    h[T(iL, jL, kL, m)] =  ce[m][0]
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
