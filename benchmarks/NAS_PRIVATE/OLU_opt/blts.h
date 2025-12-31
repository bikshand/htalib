//extern double * a, * b, * c, *d;

struct Jacld 
{
  void operator() (HTA_2H uv)
  { int ist, jst, kst, iend, jend, kend;
    double tmp1, tmp2, tmp, tmp3;
    
    timer_start(15);

    const int step_u_0 = uv.memMap().linearStep()[0];
    const int step_u_1 = uv.memMap().linearStep()[1];
    const int step_u_2 = 5; //uv.memMap().linearStep()[2];
    //const int step_u_3 = uv.memMap().linearStep()[3];

    //const int step_0 = 5*5*isiz3*isiz2;
    const int step_1 = 5*5*isiz3;
    const int step_2 = 5*5;
    const int step_3 = 5;

    Tuple<4> size = uv.shape().size();
    Tuple<4> pos =  uv.memMap().leafPos();
    double * const __restrict__ u = uv.raw();

    ist = jst = kst = 0;
    iend = size[0]-1;
    jend = size[1]-1;
    kend = size[2]-1;
    
    if(pos[0]==0){
      ist = 1;
    }
    if(pos[0]+size[0] == GX){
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

    for (int i = ist; i <= iend; i++)
      for (int j = jst; j <= jend; j++)
	for (int k = kst; k <= kend; k++)
	  {
		    tmp1 = 1.0 /  
                u[(i) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (0)];
	    tmp2 = tmp1 * tmp1;
	    tmp3 = tmp1 * tmp2;
	    
	    d [ j*step_1 + k*step_2 + 0*step_3 +0] =  1.0
	      + dt * 2.0 * (tx1 * dx1
			       + ty1 * dy1
			       + tz1 * dz1 );
	    d [ j*step_1 + k*step_2 + 0*step_3 +1] =  0.0;
	    d [ j*step_1 + k*step_2 + 0*step_3 +2] =  0.0;
	    d [ j*step_1 + k*step_2 + 0*step_3 +3] =  0.0;
	    d [ j*step_1 + k*step_2 + 0*step_3 +4] =  0.0;
	    
	    d [ j*step_1 + k*step_2 + 1*step_3 +0] =  dt * 2.0
	      * (  tx1 * ( - r43 * c34 * tmp2 *  
                u[(i) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (1)] )
		   + ty1 * ( -       c34 * tmp2 *  
               u[(i) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (1)] )
		   + tz1 * ( -       c34 * tmp2 *  
                u[(i) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (1)] ) );	    
	    
	    d [ j*step_1 + k*step_2 + 1*step_3 +1] =  1.0
	      + dt * 2.0 
	      * (  tx1 * r43 * c34 * tmp1
		   + ty1 *       c34 * tmp1
		   + tz1 *       c34 * tmp1 )
	      + dt * 2.0 * (   tx1 * dx2
			       + ty1 * dy2
			       + tz1 * dz2  );
	    d [ j*step_1 + k*step_2 + 1*step_3 +2] = 0.0;
	    d [ j*step_1 + k*step_2 + 1*step_3 +3] = 0.0;
	    d [ j*step_1 + k*step_2 + 1*step_3 +4] = 0.0;
    
	    d [ j*step_1 + k*step_2 + 2*step_3 +0] = dt * 2.0
	      * (  tx1 * ( -       c34 * tmp2 *  
                u[(i) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (2)] )
		   + ty1 * ( - r43 * c34 * tmp2 *  
                u[(i) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (2)] )
		   + tz1 * ( -       c34 * tmp2 *  
                u[(i) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (2)] ) );
	    d [ j*step_1 + k*step_2 + 2*step_3 +1] = 0.0;
	    d [ j*step_1 + k*step_2 + 2*step_3 +2] = 1.0
	      + dt * 2.0
	      * (  tx1 *       c34 * tmp1
		   + ty1 * r43 * c34 * tmp1
		   + tz1 *       c34 * tmp1 )
	      + dt * 2.0 * (  tx1 * dx3
			      + ty1 * dy3
			      + tz1 * dz3 );
	    d [ j*step_1 + k*step_2 + 2*step_3 +3] = 0.0;
	    d [ j*step_1 + k*step_2 + 2*step_3 +4] = 0.0;
      
	    d [ j*step_1 + k*step_2 + 3*step_3 +0] = dt * 2.0
	      * (  tx1 * ( -       c34 * tmp2 *  
                u[(i) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (3)] )
		   + ty1 * ( -       c34 * tmp2 *  
                u[(i) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (3)] )
		   + tz1 * ( - r43 * c34 * tmp2 *  
                u[(i) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (3)] ) );
	    d [ j*step_1 + k*step_2 + 3*step_3 +1] = 0.0;
	    d [ j*step_1 + k*step_2 + 3*step_3 +2] = 0.0;
	    d [ j*step_1 + k*step_2 + 3*step_3 +3] = 1.0
	      + dt * 2.0
	      * (  tx1 *       c34 * tmp1
		   + ty1 *       c34 * tmp1
		   + tz1 * r43 * c34 * tmp1 )
	      + dt * 2.0 * (  tx1 * dx4
			      + ty1 * dy4
			      + tz1 * dz4 );
	    d [ j*step_1 + k*step_2 + 3*step_3 +4] = 0.0;
      
	    d [ j*step_1 + k*step_2 + 4*step_3 +0] = dt * 2.0
	      * ( tx1 * ( - ( r43*c34 - c1345 ) * tmp3 * ( pow2( 
                u[(i) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (1)]) )
			  - ( c34 - c1345 ) * tmp3 * ( pow2( 
                u[(i) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (2)]) )
			  - ( c34 - c1345 ) * tmp3 * ( pow2( 
                u[(i) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (3)]) )
			  - ( c1345 ) * tmp2 *  
                u[(i) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (4)] )
		  + ty1 * ( - ( c34 - c1345 ) * tmp3 * ( pow2( 
                u[(i) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (1)]) )
			    - ( r43*c34 - c1345 ) * tmp3 * ( pow2( 
                u[(i) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (2)]) )
			    - ( c34 - c1345 ) * tmp3 * ( pow2( 
                u[(i) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (3)]) )
			    - ( c1345 ) * tmp2 *  
                u[(i) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (4)] )
		  + tz1 * ( - ( c34 - c1345 ) * tmp3 * ( pow2( 
                u[(i) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (1)]) )
			    - ( c34 - c1345 ) * tmp3 * ( pow2( 
                u[(i) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (2)]) )
			    - ( r43*c34 - c1345 ) * tmp3 * ( pow2( 
                u[(i) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (3)]) )
			    - ( c1345 ) * tmp2 *  
                u[(i) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (4)] ) );
	    d [ j*step_1 + k*step_2 + 4*step_3 +1] = dt * 2.0
	      * ( tx1 * ( r43*c34 - c1345 ) * tmp2 *  
                u[(i) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (1)]
		  + ty1 * (     c34 - c1345 ) * tmp2 *  
                u[(i) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (1)]
		  + tz1 * (     c34 - c1345 ) * tmp2 *  
                u[(i) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (1)] );
	    d [ j*step_1 + k*step_2 + 4*step_3 +2] = dt * 2.0
	      * ( tx1 * ( c34 - c1345 ) * tmp2 *  
                u[(i) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (2)]
		  + ty1 * ( r43*c34 -c1345 ) * tmp2 *  
                u[(i) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (2)]
		  + tz1 * ( c34 - c1345 ) * tmp2 *  
                u[(i) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (2)] );
	    d [ j*step_1 + k*step_2 + 4*step_3 +3] = dt * 2.0
	      * ( tx1 * ( c34 - c1345 ) * tmp2 *  
                u[(i) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (3)]
		  + ty1 * ( c34 - c1345 ) * tmp2 *  
                u[(i) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (3)]
		  + tz1 * ( r43*c34 - c1345 ) * tmp2 *  
                u[(i) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (3)] );
	    d [ j*step_1 + k*step_2 + 4*step_3 +4] = 1.0
	      + dt * 2.0 * ( tx1 * c1345 * tmp1
			     + ty1 * c1345 * tmp1
			     + tz1 * c1345 * tmp1 )
	      + dt * 2.0 * (  tx1 * dx5
			      +  ty1 * dy5
			      +  tz1 * dz5 );

      
	    tmp1 = 1.0 / (double)  
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (0)];
	    tmp2 = tmp1 * tmp1;
	    tmp3 = tmp1 * tmp2;
    
	    a [ j*step_1 + k*step_2 + 0*step_3 +0] = - dt * tz1 * dz1;
	    a [ j*step_1 + k*step_2 + 0*step_3 +1] =   0.0;
	    a [ j*step_1 + k*step_2 + 0*step_3 +2] =   0.0;
	    a [ j*step_1 + k*step_2 + 0*step_3 +3] = - dt * tz2;
	    a [ j*step_1 + k*step_2 + 0*step_3 +4] =   0.0;
    
	    a [ j*step_1 + k*step_2 + 1*step_3 +0] = - dt * tz2
	      * ( - (  
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (1)]* 
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (3)] ) * tmp2 )
	      - dt * tz1 * ( - c34 * tmp2 *  
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (1)] );
	    a [ j*step_1 + k*step_2 + 1*step_3 +1] = - dt * tz2 * (  
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (3)] * tmp1 )
	      - dt * tz1 * c34 * tmp1
	      - dt * tz1 * dz2 ;
	    a [ j*step_1 + k*step_2 + 1*step_3 +2] = 0.0;
	    a [ j*step_1 + k*step_2 + 1*step_3 +3] = - dt * tz2 * (  
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (1)] * tmp1 );
	    a [ j*step_1 + k*step_2 + 1*step_3 +4] = 0.0;
    
	    a [ j*step_1 + k*step_2 + 2*step_3 +0] = - dt * tz2
	      * ( - (  
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (2)]* 
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (3)] ) * tmp2 )
	      - dt * tz1 * ( - c34 * tmp2 *  
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (2)] );
	    a [ j*step_1 + k*step_2 + 2*step_3 +1] = 0.0;
	    a [ j*step_1 + k*step_2 + 2*step_3 +2] = - dt * tz2 * (  
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (3)] * tmp1 )
	      - dt * tz1 * ( c34 * tmp1 )
	      - dt * tz1 * dz3;
	    a [ j*step_1 + k*step_2 + 2*step_3 +3] = - dt * tz2 * (  
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (2)] * tmp1 );
	    a [ j*step_1 + k*step_2 + 2*step_3 +4] = 0.0;
    
	    a [ j*step_1 + k*step_2 + 3*step_3 +0] = - dt * tz2
	      * ( - (  
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (3)] * tmp1 ) *(  
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (3)] * tmp1 )
		  + 0.50 * C2
		  * ( (  
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (1)] *  
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (1)]
			+  
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (2)] *  
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (2)]
			+  
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (3)] *  
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (3)] ) * tmp2 ) )
	      - dt * tz1 * ( - r43 * c34 * tmp2 *  
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (3)] );
	    a [ j*step_1 + k*step_2 + 3*step_3 +1] = - dt * tz2
	      * ( - C2 * (  
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (1)] * tmp1 ) );
	    a [ j*step_1 + k*step_2 + 3*step_3 +2] = - dt * tz2
	      * ( - C2 * (  
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (2)] * tmp1 ) );
	    a [ j*step_1 + k*step_2 + 3*step_3 +3] = - dt * tz2 * ( 2.0 - C2 )
	      * (  
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (3)] * tmp1 )
	      - dt * tz1 * ( r43 * c34 * tmp1 )
	      - dt * tz1 * dz4;
	    a [ j*step_1 + k*step_2 + 3*step_3 +4] = - dt * tz2 * C2;
    
	    a [ j*step_1 + k*step_2 + 4*step_3 +0] = - dt * tz2
	      * ( ( C2 * (   
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (1)] *  
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (1)]
			    +  
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (2)] *  
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (2)]
			    +  
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (3)] *  
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (3)] ) * tmp2
		    - C1 * (  
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (4)] * tmp1 ) )
		  * (  
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (3)] * tmp1 ) )
	      - dt * tz1
	      * ( - ( c34 - c1345 ) * tmp3 * ( 
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (1)]* 
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (1)])
		  - ( c34 - c1345 ) * tmp3 * ( 
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (2)]* 
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (2)])
		  - ( r43*c34 - c1345 )* tmp3 * ( 
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (3)]* 
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (3)])
		  - c1345 * tmp2 *  
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (4)] );
	    a [ j*step_1 + k*step_2 + 4*step_3 +1] = - dt * tz2
	      * ( - C2 * (  
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (1)]* 
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (3)] ) * tmp2 )
	      - dt * tz1 * ( c34 - c1345 ) * tmp2 *  
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (1)];
	    a [ j*step_1 + k*step_2 + 4*step_3 +2] = - dt * tz2
	      * ( - C2 * (  
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (2)]* 
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (3)] ) * tmp2 )
	      - dt * tz1 * ( c34 - c1345 ) * tmp2 *  
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (2)];
	    a [ j*step_1 + k*step_2 + 4*step_3 +3] = - dt * tz2
	      * ( C1 * (  
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (4)] * tmp1 )
		  - 0.50 * C2
		  * ( (   
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (1)]* 
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (1)]
			 +  
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (2)]* 
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (2)]
			 + 3.0* 
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (3)]* 
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (3)] ) * tmp2 ) )
	      - dt * tz1 * ( r43*c34 - c1345 ) * tmp2 *  
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (3)];
	    a [ j*step_1 + k*step_2 + 4*step_3 +4] = - dt * tz2
	      * ( C1 * (  
                u[(i) * step_u_0 + (j) * step_u_1 + (k-1) * step_u_2 + (3)] * tmp1 ) )
	      - dt * tz1 * c1345 * tmp1
	      - dt * tz1 * dz5;
 
	    
	    tmp1 = 1.0 /  
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (0)];
	    tmp2 = tmp1 * tmp1;
	    tmp3 = tmp1 * tmp2;

	    b [ j*step_1 + k*step_2 + 0*step_3 +0] = - dt * ty1 * dy1;
	    b [ j*step_1 + k*step_2 + 0*step_3 +1] =   0.0;
	    b [ j*step_1 + k*step_2 + 0*step_3 +2] = - dt * ty2;
	    b [ j*step_1 + k*step_2 + 0*step_3 +3] =   0.0;
	    b [ j*step_1 + k*step_2 + 0*step_3 +4] =   0.0;

	    b [ j*step_1 + k*step_2 + 1*step_3 +0] = - dt * ty2
	      * ( - (  
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (1)]* 
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (2)] ) * tmp2 )
	      - dt * ty1 * ( - c34 * tmp2 *  
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (1)] );
	    b [ j*step_1 + k*step_2 + 1*step_3 +1] = - dt * ty2 * (  
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (2)] * tmp1)
	      - dt * ty1 * ( c34 * tmp1 )
	      - dt * ty1 * dy2;
	    b [ j*step_1 + k*step_2 + 1*step_3 +2] = - dt * ty2 * (  
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (1)] * tmp1 );
	    b [ j*step_1 + k*step_2 + 1*step_3 +3] = 0.0;
	    b [ j*step_1 + k*step_2 + 1*step_3 +4] = 0.0;

	    b [ j*step_1 + k*step_2 + 2*step_3 +0] = - dt * ty2
	      * ( - (  
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (2)] * tmp1 ) *(  
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (2)] * tmp1 )
		  + 0.50 * C2 * ( (   
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (1)] *  
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (1)]
				     +  
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (2)] *  
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (2)]
				     +  
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (3)] *  
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (3)] )
				  * tmp2 ) )
	      - dt * ty1 * ( - r43 * c34 * tmp2 *  
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (2)] );
	    b [ j*step_1 + k*step_2 + 2*step_3 +1] = - dt * ty2
	      * ( - C2 * (  
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (1)] * tmp1 ) );
	    b [ j*step_1 + k*step_2 + 2*step_3 +2] = - dt * ty2 * ( ( 2.0 - C2 )
					   * (  
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (2)] * tmp1 ) )
	      - dt * ty1 * ( r43 * c34 * tmp1 )
	      - dt * ty1 * dy3;
	    b [ j*step_1 + k*step_2 + 2*step_3 +3] = - dt * ty2
	      * ( - C2 * (  
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (3)] * tmp1 ) );
	    b [ j*step_1 + k*step_2 + 2*step_3 +4] = - dt * ty2 * C2;

	    b [ j*step_1 + k*step_2 + 3*step_3 +0] = - dt * ty2
	      * ( - (  
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (2)]* 
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (3)] ) * tmp2 )
	      - dt * ty1 * ( - c34 * tmp2 *  
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (3)] );
	    b [ j*step_1 + k*step_2 + 3*step_3 +1] = 0.0;
	    b [ j*step_1 + k*step_2 + 3*step_3 +2] = - dt * ty2 * (  
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (3)] * tmp1 );
	    b [ j*step_1 + k*step_2 + 3*step_3 +3] = - dt * ty2 * (  
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (2)] * tmp1 )
	      - dt * ty1 * ( c34 * tmp1 )
	      - dt * ty1 * dy4;
	    b [ j*step_1 + k*step_2 + 3*step_3 +4] = 0.0;

	    b [ j*step_1 + k*step_2 + 4*step_3 +0] = - dt * ty2
	      * ( ( C2 * (   
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (1)] *  
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (1)]
			    +  
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (2)] *  
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (2)]
			    +  
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (3)] *  
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (3)] ) * tmp2
		    - C1 * (  
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (4)] * tmp1 ) )
		  * (  
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (2)] * tmp1 ) )
	      - dt * ty1
	      * ( - (     c34 - c1345 )*tmp3*(pow2( 
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (1)]))
		  - ( r43*c34 - c1345 )*tmp3*(pow2( 
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (2)]))
		  - (     c34 - c1345 )*tmp3*(pow2( 
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (3)]))
		  - c1345*tmp2* 
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (4)] );
	    b [ j*step_1 + k*step_2 + 4*step_3 +1] = - dt * ty2
	      * ( - C2 * (  
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (1)]* 
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (2)] ) * tmp2 )
	      - dt * ty1
	      * ( c34 - c1345 ) * tmp2 *  
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (1)];
	    b [ j*step_1 + k*step_2 + 4*step_3 +2] = - dt * ty2
	      * ( C1 * (  
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (4)] * tmp1 )
		  - 0.50 * C2 
		  * ( (   
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (1)]* 
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (1)]
			 + 3.0 *  
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (2)]* 
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (2)]
			 +  
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (3)]* 
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (3)] ) * tmp2 ) )
	      - dt * ty1
	      * ( r43*c34 - c1345 ) * tmp2 *  
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (2)];
	    b [ j*step_1 + k*step_2 + 4*step_3 +3] = - dt * ty2
	      * ( - C2 * (  
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (2)]* 
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (3)] ) * tmp2 )
	      - dt * ty1 * ( c34 - c1345 ) * tmp2 *  
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (3)];
	    b [ j*step_1 + k*step_2 + 4*step_3 +4] = - dt * ty2
	      * ( C1 * (  
                u[(i) * step_u_0 + (j-1) * step_u_1 + (k) * step_u_2 + (2)] * tmp1 ) )
	      - dt * ty1 * c1345 * tmp1
	      - dt * ty1 * dy5;
          
	    tmp1 = 1.0 /  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (0)];
	    tmp2 = tmp1 * tmp1;
	    tmp3 = tmp1 * tmp2;
    
	    c [ j*step_1 + k*step_2 + 0*step_3 +0] = - dt * tx1 * dx1;
	    c [ j*step_1 + k*step_2 + 0*step_3 +1] = - dt * tx2;
	    c [ j*step_1 + k*step_2 + 0*step_3 +2] =   0.0;
	    c [ j*step_1 + k*step_2 + 0*step_3 +3] =   0.0;
	    c [ j*step_1 + k*step_2 + 0*step_3 +4] =   0.0;
    
	    c [ j*step_1 + k*step_2 + 1*step_3 +0] = - dt * tx2
	      * ( - (  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (1)] * tmp1 ) *(  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (1)] * tmp1 )
		  + C2 * 0.50 * (   
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (1)] *  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (1)]
				   +  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (2)] *  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (2)]
				   +  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (3)] *  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (3)] ) * tmp2 )
	      - dt * tx1 * ( - r43 * c34 * tmp2 *  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (1)] );
	    c [ j*step_1 + k*step_2 + 1*step_3 +1] = - dt * tx2
	      * ( ( 2.0 - C2 ) * (  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (1)] * tmp1 ) )
	      - dt * tx1 * ( r43 * c34 * tmp1 )
	      - dt * tx1 * dx2;
	    c [ j*step_1 + k*step_2 + 1*step_3 +2] = - dt * tx2
	      * ( - C2 * (  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (2)] * tmp1 ) );
	    c [ j*step_1 + k*step_2 + 1*step_3 +3] = - dt * tx2
	      * ( - C2 * (  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (3)] * tmp1 ) );
	    c [ j*step_1 + k*step_2 + 1*step_3 +4] = - dt * tx2 * C2;
    
	    c [ j*step_1 + k*step_2 + 2*step_3 +0] = - dt * tx2
	      * ( - (  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (1)] *  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (2)] ) * tmp2 )
	      - dt * tx1 * ( - c34 * tmp2 *  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (2)] );
	    c [ j*step_1 + k*step_2 + 2*step_3 +1] = - dt * tx2 * (  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (2)] * tmp1);
	    c [ j*step_1 + k*step_2 + 2*step_3 +2] = - dt * tx2 * (  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (1)] * tmp1)
	      - dt * tx1 * ( c34 * tmp1 )
	      - dt * tx1 * dx3;
	    c [ j*step_1 + k*step_2 + 2*step_3 +3] = 0.0;
	    c [ j*step_1 + k*step_2 + 2*step_3 +4] = 0.0;
    
	    c [ j*step_1 + k*step_2 + 3*step_3 +0] = - dt * tx2
	      * ( - (  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (1)]* 
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (3)] ) * tmp2 )
	      - dt * tx1 * ( - c34 * tmp2 *  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (3)] );
	    c [ j*step_1 + k*step_2 + 3*step_3 +1] = - dt * tx2 * (  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (3)] * tmp1);
	    c [ j*step_1 + k*step_2 + 3*step_3 +2] = 0.0;
	    c [ j*step_1 + k*step_2 + 3*step_3 +3] = - dt * tx2 * (  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (1)] * tmp1)
	      - dt * tx1 * ( c34 * tmp1 )
	      - dt * tx1 * dx4;
	    c [ j*step_1 + k*step_2 + 3*step_3 +4] = 0.0;
    
	    c [ j*step_1 + k*step_2 + 4*step_3 +0] = - dt * tx2
	      * ( ( C2 * (   
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (1)] *  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (1)]
			    +  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (2)] *  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (2)]
			    +  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (3)] *  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (3)] ) * tmp2
		    - C1 * (  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (4)] * tmp1 ) )
		  * (  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (1)] * tmp1 ) )
	      - dt * tx1
	      * ( - ( r43*c34 - c1345 ) * tmp3 * ( pow2( 
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (1)]) )
		  - (     c34 - c1345 ) * tmp3 * ( pow2( 
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (2)]) )
		  - (     c34 - c1345 ) * tmp3 * ( pow2( 
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (3)]) )
		  - c1345 * tmp2 *  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (4)] );
	    c [ j*step_1 + k*step_2 + 4*step_3 +1] = - dt * tx2
	      * ( C1 * (  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (4)] * tmp1 )
		  - 0.50 * C2
		  * ( (  3.0* 
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (1)]* 
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (1)]
			 +  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (2)]* 
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (2)]
			 +  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (3)]* 
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (3)] ) * tmp2 ) )
	      - dt * tx1
	      * ( r43*c34 - c1345 ) * tmp2 *  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (1)];
	    c [ j*step_1 + k*step_2 + 4*step_3 +2] = - dt * tx2
	      * ( - C2 * (  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (2)]* 
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (1)] ) * tmp2 )
	      - dt * tx1
	      * (  c34 - c1345 ) * tmp2 *  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (2)];
	    c [ j*step_1 + k*step_2 + 4*step_3 +3] = - dt * tx2
	      * ( - C2 * (  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (3)]* 
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (1)] ) * tmp2 )
	      - dt * tx1
	      * (  c34 - c1345 ) * tmp2 *  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (3)];
	    c [ j*step_1 + k*step_2 + 4*step_3 +4] = - dt * tx2
	      * ( C1 * (  
                u[(i-1) * step_u_0 + (j) * step_u_1 + (k) * step_u_2 + (1)] * tmp1 ) )
	      - dt * tx1 * c1345 * tmp1
	      - dt * tx1 * dx5;  
	  }
    timer_stop(15);
    /*    for (int i = ist; i <= iend; i++)
      for (int j = jst; j <= jend; j++)
	for (int k = kst; k <= kend; k++)
	  {
	    
	    for (int m = 0; m < 5; m++)
	      {
		for (int n = 0 ; n < 5; n++){
		  cout<<a [ j*step_1 + k*step_2 + m*step_3 +n]<<" ";
		}
	      }
	    cout<<endl;
	  }
    */
    //    cout<<"============after Jacld ===========\n";
  }
	
};

struct Blts 
{
  void operator() (HTA_2H vv)
  { double tmat[5][5], sum[5], tmp1, tmp2, tmp, tmp3;
    int ist, jst, kst, iend, jend, kend;

    const int step_v_0 = vv.memMap().linearStep()[0];
    const int step_v_1 = vv.memMap().linearStep()[1];
    const int step_v_2 = 5; //vv.memMap().linearStep()[2];
    //const int step_v_3 = vv.memMap().linearStep()[3];
    
    //const int step_0 = 5*5*isiz3*isiz2;
    const int step_1 = 5*5*isiz3;
    const int step_2 = 5*5;
    const int step_3 = 5;

    Tuple<4> size = vv.shape().size();
    Tuple<4> pos =  vv.memMap().leafPos();
    double * const __restrict__ v = vv.raw();
    
    ist = jst = kst = 0;
    iend = size[0]-1;
    jend = size[1]-1;
    kend = size[2]-1;
    
    if(pos[0]==0){
      ist = 1;
    }
    if(pos[0]+size[0] == GX){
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

    for (int i = ist; i <= iend; i++){
      
      for (int j = jst; j <= jend; j++)
	for (int k = kst; k <= kend; k++)
	  {
	    
	    for (int m = 0; m < 5; m++)
	      {
		v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (m)] = v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (m)] - omega*
		  (  c [ j*step_1 + k*step_2 + m*step_3 +0] * v[(i-1) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (0)] +
		     c [ j*step_1 + k*step_2 + m*step_3 +1] * v[(i-1) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (1)] +
		     c [ j*step_1 + k*step_2 + m*step_3 +2] * v[(i-1) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (2)] +
		     c [ j*step_1 + k*step_2 + m*step_3 +3] * v[(i-1) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (3)] +
		     c [ j*step_1 + k*step_2 + m*step_3 +4] * v[(i-1) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (4)] );
	      }
	  }
    
      for (int j = jst; j <= jend; j++)
	for (int k = kst; k <= kend; k++)
	  {
	    
	    for (int m = 0; m < 5; m++){

	      v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (m)]  =  v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (m)] - omega*
		(  a [ j*step_1 + k*step_2 + m*step_3 +0] * v[(i) * step_v_0 + (j) * step_v_1 + (k-1) * step_v_2 + (0)] + 
		   b [ j*step_1 + k*step_2 + m*step_3 +0] * v[(i) * step_v_0 + (j-1) * step_v_1 + (k) * step_v_2 + (0)] + 
		   a [ j*step_1 + k*step_2 + m*step_3 +1] * v[(i) * step_v_0 + (j) * step_v_1 + (k-1) * step_v_2 + (1)] + 
		   b [ j*step_1 + k*step_2 + m*step_3 +1] * v[(i) * step_v_0 + (j-1) * step_v_1 + (k) * step_v_2 + (1)] + 
		   a [ j*step_1 + k*step_2 + m*step_3 +2] * v[(i) * step_v_0 + (j) * step_v_1 + (k-1) * step_v_2 + (2)] + 
		   b [ j*step_1 + k*step_2 + m*step_3 +2] * v[(i) * step_v_0 + (j-1) * step_v_1 + (k) * step_v_2 + (2)] + 
		   a [ j*step_1 + k*step_2 + m*step_3 +3] * v[(i) * step_v_0 + (j) * step_v_1 + (k-1) * step_v_2 + (3)] + 
		   b [ j*step_1 + k*step_2 + m*step_3 +3] * v[(i) * step_v_0 + (j-1) * step_v_1 + (k) * step_v_2 + (3)] + 
		   a [ j*step_1 + k*step_2 + m*step_3 +4] * v[(i) * step_v_0 + (j) * step_v_1 + (k-1) * step_v_2 + (4)] + 
		   b [ j*step_1 + k*step_2 + m*step_3 +4] * v[(i) * step_v_0 + (j-1) * step_v_1 + (k) * step_v_2 + (4)] );


	    }
	    for (int m = 0; m < 5; m++) 
	      {
		tmat[m][0] = d [ j*step_1 + k*step_2 + m*step_3 +0];
		tmat[m][1] = d [ j*step_1 + k*step_2 + m*step_3 +1];
		tmat[m][2] = d [ j*step_1 + k*step_2 + m*step_3 +2];
		tmat[m][3] = d [ j*step_1 + k*step_2 + m*step_3 +3];
		tmat[m][4] = d [ j*step_1 + k*step_2 + m*step_3 +4];				
	      }	   
	    
	    tmp1 = 1.0 / tmat[0][0];
	    tmp = tmp1 * tmat[1][0];
	    tmat[1][1] =  tmat[1][1]
	      - tmp * tmat[0][1];
	    tmat[1][2] =  tmat[1][2]
	      - tmp * tmat[0][2];
	    tmat[1][3] =  tmat[1][3]
	      - tmp * tmat[0][3];
	    tmat[1][4] =  tmat[1][4]
	      - tmp * tmat[0][4];
	    
	     
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (1)] =  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (1)]
	      -  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (0)] * tmp;
	    
	    tmp = tmp1 * tmat[2][0];
	    tmat[2][1] =  tmat[2][1]
	      - tmp * tmat[0][1];
	    tmat[2][2] =  tmat[2][2]
	      - tmp * tmat[0][2];
	    tmat[2][3] =  tmat[2][3]
	      - tmp * tmat[0][3];
	    tmat[2][4] =  tmat[2][4]
	      - tmp * tmat[0][4];
	     
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (2)] =  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (2)]
	      -  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (0)] * tmp;
	    
	    
	    tmp = tmp1 * tmat[3][0];
	    tmat[3][1] =  tmat[3][1]
	      - tmp * tmat[0][1];
	    tmat[3][2] =  tmat[3][2]
	      - tmp * tmat[0][2];
	    tmat[3][3] =  tmat[3][3]
	      - tmp * tmat[0][3];
	    tmat[3][4] =  tmat[3][4]
	      - tmp * tmat[0][4];
	     
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (3)] =  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (3)]
	      -  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (0)] * tmp;
	    
	    tmp = tmp1 * tmat[4][0];
	    tmat[4][1] =  tmat[4][1]
	      - tmp * tmat[0][1];
	    tmat[4][2] =  tmat[4][2]
	      - tmp * tmat[0][2];
	    tmat[4][3] =  tmat[4][3]
	      - tmp * tmat[0][3];
	    tmat[4][4] =  tmat[4][4]
	      - tmp * tmat[0][4];
	     
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (4)] =  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (4)]
      -  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (0)] * tmp;
	    
	    
	    tmp1 = 1.0 / tmat[ 1][1];
	    tmp = tmp1 * tmat[ 2][1];
	    tmat[2][2] =  tmat[2][2]
	      - tmp * tmat[1][2];
	    tmat[2][3] =  tmat[2][3]
	      - tmp * tmat[1][3];
	    tmat[2][4] =  tmat[2][4]
	      - tmp * tmat[1][4];
	     
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (2)] =  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (2)]
	      -  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (1)] * tmp;
	    
	    tmp = tmp1 * tmat[3][1];
	    tmat[3][2] =  tmat[3][2]
	      - tmp * tmat[1][2];
	    tmat[3][3] =  tmat[3][3]
	      - tmp * tmat[1][3];
	    tmat[3][4] =  tmat[3][4]
	      - tmp * tmat[1][4];
	     
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (3)] =  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (3)]
	      -  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (1)] * tmp;
	    
	    tmp = tmp1 * tmat[4][1];
	    tmat[4][2] =  tmat[4][2]
	      - tmp * tmat[1][2];
	    tmat[4][3] =  tmat[4][3]
	      - tmp * tmat[1][3];
	    tmat[4][4] =  tmat[4][4]
	      - tmp * tmat[1][4];
	     
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (4)] =  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (4)]
	      -  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (1)] * tmp;
	    
	    
	    tmp1 = 1.0 / tmat[2][2];
	    tmp = tmp1 * tmat[3][2];
	    tmat[3][3] =  tmat[3][3]
	      - tmp * tmat[2][3];
	    tmat[3][4] =  tmat[3][4]
	      - tmp * tmat[2][4];
	     
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (3)] =  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (3)]
	      -  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (2)] * tmp;
	    
	    tmp = tmp1 * tmat[4][2];
	    tmat[4][3] =  tmat[4][3]
	      - tmp * tmat[2][3];
	    tmat[4][4] =  tmat[4][4]
	      - tmp * tmat[2][4];
	     
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (4)] =  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (4)]
	      -  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (2)] * tmp;
	    
	    tmp1 = 1.0 / tmat[3][3];
	    tmp = tmp1 * tmat[4][3];
	    tmat[4][4] =  tmat[4][4]
	      - tmp * tmat[3][4];
	     
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (4)] =  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (4)]
	      -  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (3)] * tmp;
	    
	    /*--------------------------------------------------------------------
	      c   back substitution
	      --------------------------------------------------------------------*/
	    
	    
	     
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (4)] =  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (4)]
	      / tmat[4][4];
	    
	     
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (3)] =  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (3)]
	      - tmat[3][4] *  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (4)];
	     
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (3)] =  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (3)]
	      / tmat[3][3];
	    
	     
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (2)] =  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (2)]
	      - tmat[2][3] *  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (3)]
	      - tmat[2][4] *  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (4)];
	     
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (2)] =  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (2)]
      / tmat[2][2];
	    
	     
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (1)] =  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (1)]
	      - tmat[1][2] *  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (2)]
	      - tmat[1][3] *  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (3)]
	      - tmat[1][4] *  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (4)];
	     
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (1)] =  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (1)]
	      / tmat[1][1];
	    
	     
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (0)] =  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (0)]
	      - tmat[0][1] *  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (1)]
	      - tmat[0][2] *  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (2)]
	      - tmat[0][3] *  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (3)]
	      - tmat[0][4] *  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (4)];
	     
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (0)] =  
                v[(i) * step_v_0 + (j) * step_v_1 + (k) * step_v_2 + (0)]
	      / tmat[0][0];
	    
	  }  
    }
  }
};

