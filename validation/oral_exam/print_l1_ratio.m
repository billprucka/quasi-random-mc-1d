C = [1:num_col]';
for i = 1:num_groups
   figure(i);
   plot(C,squeeze(p1_l1_error(:,1,i))./squeeze(sp3_l1_error(:,3,i)),'bx-',C,squeeze(p1_l1_error(:,2,i))./squeeze(sp3_l1_error(:,3,i)),'rx-',C,squeeze(p1_l1_error(:,3,i))./squeeze(sp3_l1_error(:,3,i)),'gx-',C,squeeze(sp3_l1_error(:,1,i))./squeeze(sp3_l1_error(:,3,i)),'b+-',C,squeeze(sp3_l1_error(:,2,i))./squeeze(sp3_l1_error(:,3,i)),'r+-');
   v = axis;
   v(3) = 0.0;
   clf;
   hold on;
   axis(v);
   plot(C,squeeze(p1_l1_error(:,1,i))./squeeze(sp3_l1_error(:,3,i)),'bx-',C,squeeze(p1_l1_error(:,2,i))./squeeze(sp3_l1_error(:,3,i)),'rx-',C,squeeze(p1_l1_error(:,3,i))./squeeze(sp3_l1_error(:,3,i)),'gx-',C,squeeze(sp3_l1_error(:,1,i))./squeeze(sp3_l1_error(:,3,i)),'b+-',C,squeeze(sp3_l1_error(:,2,i))./squeeze(sp3_l1_error(:,3,i)),'r+-');
   title(strcat('Ratio of the Absolute Error in the Scalar Flux vs. Number of Collisions. Group  ',num2str(i),' of  ',num2str(num_groups)));
   xlabel('Number of Collisions');
   ylabel('L1 Error of Scalar Flux / L1 Error of SP3 Modified');
   legend('P1 Isotropic.','P1 Anisotropic','P1 Modified Isotropic','SP3 Isotropic','SP3 Anisotropic');
   hold off;
end