group = input('What group? ');
for i = 1:num_col
   figure(i);
   plot(x_center,squeeze(p1_data(i,1,1,:,group)),'bx-',x_center,squeeze(p1_data(i,2,1,:,group)),'rx-',x_center,squeeze(p1_data(i,3,1,:,group)),'gx-',x_center,squeeze(sp3_data(i,1,1,:,group)),'b+-',x_center,squeeze(sp3_data(i,2,1,:,group)),'r+-',x_center,squeeze(sp3_data(i,3,1,:,group)),'g+-',x_center,squeeze(sn_data(i,1,:,group)),'k-');
   title(strcat('Scalar Flux vs. Position. Number of Collisions ',num2str(i)));
   xlabel('X [cm]');
   ylabel(strcat('Scalar Flux (group  ',num2str(group),')'));
   legend('P1 Isotropic','P1 Anisotropic','P1 Modified Isotropic','SP3 Isotropic','SP3 Anisotropic','SP3 Modified Isotropic','SN (Exact)');
end

