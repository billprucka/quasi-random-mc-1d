
c_points = 10;
mu_bar_points = 20;
num_cells = 100;
c_low = 0.95;
slab_width = 10;

for j = 1:mu_bar_points
	mu_bar(j) = (j-1)/mu_bar_points;
end

for j = 1:c_points
	c(j) = c_low + (1.0-c_low)*(j-1)/c_points;
end

for j = 1:mu_bar_points
	for i = 1:c_points
		eval(strcat('diff_',num2str(i-1),'_',num2str(j-1)));
		sn_data(:,i,j) = sn_psi(1,:,1);

         	p1_data(:,i,j) = p1_2_psi(1,:,1);
		p1_l1_error(i,j) = sum( abs( sn_data(:,i,j) - p1_data(:,i,j) ) )/num_cells;
		
		p1_analytic(:,1,i,j) = p1_analytic_beam(c(i),mu_bar(j),1.0,num_cells,slab_width,0);
		p1_analytic_l1_error(i,j,1) = sum( abs( sn_data(:,i,j) - p1_analytic(:,1,i,j) ) )/num_cells;
		p1_analytic(:,2,i,j) = p1_analytic_beam(c(i),mu_bar(j),1.0,num_cells,slab_width,1);
		p1_analytic_l1_error(i,j,2) = sum( abs( sn_data(:,i,j) - p1_analytic(:,2,i,j) ) )/num_cells;
	end
end
figure(1);
mesh(mu_bar,c,p1_analytic_l1_error(:,:,1));
title('P1 Absolute L1 Error as a function of c and g. Truncated Isotropic Source');
xlabel('g');
ylabel('c');
zlabel('Absolute L1 Error of P1 - SN');
v = axis;
figure(2);
mesh(mu_bar,c,p1_analytic_l1_error(:,:,2));
axis(v);
title('P1 Absolute L1 Error as a function of c and g. Explicit Anisotropic Source');
xlabel('g');
ylabel('c');
zlabel('Absolute L1 Error of P1 - SN');
figure(3);
mesh(mu_bar,c,p1_l1_error(:,:));
axis(v);
title('P1 Absolute L1 Error as a function of c and g. Transport Modified Isotropic Source');
xlabel('g');
ylabel('c');
zlabel('Absolute L1 Error of P1 - SN');
figure(4);
plot(x_center,sn_data(:,6,18),'k-',x_center,p1_analytic(:,1,6,18),'bx-',x_center,p1_analytic(:,2,6,18),'rx-',x_center,p1_data(:,6,18),'gx-')
title('Comparison of the Scalar Flux of Several Methods. c = 0.98, g = 0.90');
xlabel('Optical Depth [mean free paths]');
ylabel('Scalar Flux');
legend('SN','P1-Isotropic Analytic','P1-Anisotropic Analytic','P1-Modified Isotropic');
figure(5);
x(1) = 0.0;
x(2) = slab_width;
b(1) = 0.0;
b(2) = 0.0;
plot(x_center,p1_analytic(:,1,6,18)-sn_data(:,6,18),'bx-',x_center,p1_analytic(:,2,6,18)-sn_data(:,6,18),'rx-',x_center,p1_data(:,6,18)-sn_data(:,6,18),'gx-',x,b,'k-')
title('Error of Several Methods as a function of Optical Depth. c = 0.98, g = 0.90');
xlabel('Optical Depth [mean free paths]');
ylabel('Scalar Flux');
legend('P1-Isotropic Analytic','P1-Anisotropic Analytic','P1-Modified Isotropic');
