struct Rprj3
{
  Rprj3 (int d0, int d1, int d2):
    d0_(d0), d1_(d1), d2_(d2) {}
  
  void operator() ( Grid dst, 		     
		    Grid arg)
  {
    double w0 = 0.5;
    double w1 = 0.25;
    double w2 = 0.125;
    double w3 = 0.0625;    
    
    const Tuple<3> step_arg = arg.memMap().linearStep() * arg.shape().step();
    int step_arg_0 = step_arg[0];
    int step_arg_1 = step_arg[1];
    int step_arg_2 = step_arg[2];
    
    const Tuple<3> step_dst = dst.memMap().linearStep() * dst.shape().step();
    int step_dst_0 = step_dst[0];
    int step_dst_1 = step_dst[1];

    int size_0 = dst.shape().size()[0]; // most significant
    int size_1 = dst.shape().size()[1];
    int size_2 = dst.shape().size()[2];

    double u1[2 * (size_2+2)];
    double u2[2 * (size_2+2)];
    
    const double*  __restrict__ a = arg.raw();
    double*  __restrict__ d = dst.raw();

    int i_a, j_a, k_a;

    /* if(MPI::myThread()==1 && (d2_ ==1||d1_==1||d0_==1)){
      cout<<"step dest: "<<step_dst_0<<" "<<step_dst_1<<endl;
      }*/
    
    for (int i = 0; i < size_0 ; i++) {
      i_a = 2 * i - d0_+1;
      for (int j = 0; j < size_1 ; j++) {
	j_a = 2 * j - d1_+1;
        for (int k = 0; k < size_2+1; k++) {
	  k_a = 2 * k - d2_+1;
	  
	  // can the compiler hoist + k from the index computation here ?
	  u1[k_a] = 
	    a[i_a * step_arg_0    + (j_a-1) * step_arg_1 + k_a - 1] + 
	    a[i_a * step_arg_0   +  (j_a+1) * step_arg_1 + k_a - 1] + 
	    a[(i_a-1) * step_arg_0 + j_a * step_arg_1    + k_a - 1] + 
	    a[(i_a+1) * step_arg_0 + j_a * step_arg_1    + k_a - 1];
	  u2[k_a] = 
	    a[(i_a-1) * step_arg_0 + (j_a-1) * step_arg_1 + k_a - 1] +
	    a[(i_a-1) * step_arg_0 + (j_a+1) * step_arg_1 + k_a - 1] + 
	    a[(i_a+1) * step_arg_0 + (j_a-1) * step_arg_1 + k_a - 1] + 
	    a[(i_a+1) * step_arg_0 + (j_a+1) * step_arg_1 + k_a - 1] ;
	  //	  cout<<" u1[" <<k_a-1<<"]="<<u1[k_a-1]<<endl;

	}
       
        for (int k = 0; k < size_2 ; k++) {    

	  k_a = 2 * k - d2_+1;

	  double y2 = a[(i_a-1) * step_arg_0 + (j_a-1) * step_arg_1 + k_a] +
	    a[(i_a + 1) * step_arg_0 + (j_a - 1) * step_arg_1 + k_a] + 
	    a[(i_a - 1) * step_arg_0 + (j_a + 1) * step_arg_1 + k_a] + 
	    a[(i_a + 1) * step_arg_0 + (j_a + 1) * step_arg_1 + k_a];
	    
	  double x2 = a[i_a * step_arg_0 + (j_a-1) * step_arg_1 + k_a] + 
	    a[i_a * step_arg_0 + (j_a+1) * step_arg_1 + k_a] + 
	    a[(i_a - 1) * step_arg_0 + j_a * step_arg_1 + k_a] + 
	    a[(i_a + 1) * step_arg_0 + j_a * step_arg_1 + k_a]; 
	    
	  d[i * step_dst_0  + j * step_dst_1 + k] = 
	    w0 * a[i_a * step_arg_0 + j_a * step_arg_1 + k_a] +
	    w1 * (x2 + a[i_a * step_arg_0 + j_a * step_arg_1 + k_a-1] + a[i_a * step_arg_0 + j_a * step_arg_1 + k_a+1]) +
	    w2 * (y2 + u1[k_a] + u1[k_a+2]) +
	    w3 * (u2[k_a] + u2[k_a+2]);
	  /*	  if(MPI::myThread()==1 && d2_ ==1){
	    cout<<"y2 = "<<y2<< " x2= "<<x2<<" d["<<i<<","<<j<<","<<k<<"]="<<d[i*step_dst_0+j*step_dst_1+k]<<endl;
	    cout<<" a["<<i_a<<","<<j_a-1<<","<<k_a<<"]: "<<a[i_a * step_arg_0 + (j_a-1) * step_arg_1 + k_a];
	    cout<<" a["<<i_a<<","<<j_a+1<<","<<k_a<<"]: "<< a[i_a * step_arg_0 + (j_a+1) * step_arg_1 + k_a];
	    cout<<" a["<<i_a-1<<","<<j_a<<","<<k_a<<"]: "<<a[(i_a - 1) * step_arg_0 + j_a * step_arg_1 + k_a];
	    cout<<" a["<<i_a+1<<","<<j_a<<","<<k_a<<"]: "<<a[(i_a + 1) * step_arg_0 + j_a * step_arg_1 + k_a]<<endl;
	  }
	  */
	}
      }
    
    }
    
    //    delete [] u1;
    //delete [] u2;
  }


private:

  int d0_;
  int d1_;
  int d2_;
};
