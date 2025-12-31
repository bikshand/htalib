function [st,pt, ht] = read_time(X, Class, nprocs, PNAME, statistic, Z, dummy)
     
  file = fopen ('matlab.txt', 'r');
  
  name = fscanf (file, '%s\n', 6);
  times = fscanf(file, '%f\n', [11 8]);

  l2times = log2(times);
 
  proc = [1 4 8 16 32 64 128];
  for i=2:5
%     figure;
     h = subplot(2, 2, i-1), plot (0:7, l2times(2*i,:), '--', 0:7, l2times(2*i+1,:), '-'); 
%      h = subplot(2, 2, i-1), plot (proc, times(2*i,:), '--', proc, times(2*i+1,:), '-'); 
     times(2*i,:)
     times(2*i+1,:)
     xlabel ('processors (Log2)');
     ylabel ('Running time (seconds, Log2)');
     prog = [name(2*i+1) name(2*i+2)];
     title (prog);

 end
     legend (h, 'F77+MPI', 'MATLAB+HTA');
     saveas (gcf, 'matlab', 'png');
  fclose(file);
  name
  times
