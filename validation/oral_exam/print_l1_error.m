C = [1:num_col]';
for i = 1:num_groups
   figure(i);
   plot(C,squeeze(p1_l1_error(:,1,i)),'bx-',C,squeeze(p1_l1_error(:,2,i)),'rx-',C,squeeze(p1_l1_error(:,3,i)),'gx-',C,squeeze(sp3_l1_error(:,1,i)),'b+-',C,squeeze(sp3_l1_error(:,2,i)),'r+-',C,squeeze(sp3_l1_error(:,3,i)),'g+-');
   title(strcat('Absolute Error in the Scalar Flux vs. Number of Collisions. Group  ',num2str(i),' of  ',num2str(num_groups)));
   xlabel('Number of Collisions');
   ylabel('L1 Error of Scalar Flux');
   legend(strcat('P1 Isotropic. SUM: ',num2str(sum(squeeze(p1_l1_error(:,1,i))))),strcat('P1 Anisotropic. SUM: ',num2str(sum(squeeze(p1_l1_error(:,2,i))))),strcat('P1 Modified Isotropic. SUM: ',num2str(sum(squeeze(p1_l1_error(:,3,i))))),strcat('SP3 Isotropic. SUM: ',num2str(sum(squeeze(sp3_l1_error(:,1,i))))),strcat('SP3 Anisotropic. SUM: ',num2str(sum(squeeze(sp3_l1_error(:,2,i))))),strcat('SP3 Modified Isotropic. SUM: ',num2str(sum(squeeze(sp3_l1_error(:,3,i))))));
end