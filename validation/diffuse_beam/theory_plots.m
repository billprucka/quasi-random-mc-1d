c = 0.98;
g = 0.90;

D = 1/(3*(1-g*c));
XsecR = (1-c);

cell_width = ;
num_cells = ;
L = total_width;
k = sqrt(XsecR/D);
beta = 1.0;

%Isotropic
Q = ( c/beam_cosine )/(-D);
a = [ -0.5*D 0.25  0.0 ];	%left bc
b = [ 0.5*D  0.25  0.0 ];	%right bc	

%Solve for solution coefficients
A = [	a(1)*k+a(2)					a(2)-k*a(1)
		(b(1)*k+b(2))*exp(k*L)	(b(2)-b(1)*k)*exp(-k*L)];

y = [	a(3)-Q*a(2)/(beta^2-k^2)+a(1)*beta*Q/(beta^2-k^2)
	b(3)+(-Q*b(2)/(beta^2-k^2)+b(1)*beta*Q/(beta^2-k^2))*exp(-beta*L)];

coef = A\y;
phi_analytic(:,1) = Q/(beta^2-k^2)*exp(-beta*x_center) + coef(1)*exp(k*x_center) + coef(2)*exp(-k*x_center) + exp(-beta*x_center);

Q_iso = -D*cell_width^2*Q*exp(-beta*x_edge);
%Now Anisotropic
Q = ( XsecS(1,1,1)/beam_cosine + XsecS(1,1,2)*beta/(XsecT-XsecS(1,1,2)))/(-D(1));
a = [ -0.5*D 0.25  -3.0/4.0*D*XsecS(1,1,2) ];	%left bc
b = [ 0.5*D  0.25  3.0/4.0*D*XsecS(1,1,2)*exp(-beta*L) ];	%right bc	

%Solve for solution coefficients
A = [	a(1)*k+a(2)					a(2)-k*a(1)
		(b(1)*k+b(2))*exp(k*L)	(b(2)-b(1)*k)*exp(-k*L)];

y = [	a(3)-Q*a(2)/(beta^2-k^2)+a(1)*beta*Q/(beta^2-k^2)
	b(3)+(-Q*b(2)/(beta^2-k^2)+b(1)*beta*Q/(beta^2-k^2))*exp(-beta*L)];

coef = A\y;
phi_analytic(:,2) = Q/(beta^2-k^2)*exp(-beta*x_center) + coef(1)*exp(k*x_center) + coef(2)*exp(-k*x_center) + exp(-beta*x_center)/beam_cosine;
Q_aniso = -D*cell_width^2*Q*exp(-beta*x_center);

first_psi = exp(-beta*x_center)/beam_cosine;

figure(1); %Answer
plot(x_center,squeeze(data(1,1,:,group)),'k-',x_center,squeeze(data(2,1,:,group)),'bx-',x_center,squeeze(data(3,1,:,group)),'rx-',x_center,squeeze(data(4,1,:,group)),'go-',x_center,phi_analytic(:,1),'b+-',x_center,phi_analytic(:,2),'r+-');
title('Scalar Flux vs. Position.');
xlabel('X [cm]');
ylabel(strcat('Scalar Flux (group ',num2str(group),')'));
legend('SN ','P1 Isotropic','P1 Anisotropic','P1 Modified Isotropic','P1 Exact Iso.','P1 Exact Aniso.');

center_line = zeros(size(x_edge,1),1);
figure(2);
plot(x_center,squeeze(data(2,1,:,1)-data(1,1,:,1))./squeeze(data(1,1,:,1)),'bx-',x_center,(phi_analytic(:,1)-squeeze(data(1,1,:,1)))./squeeze(data(1,1,:,1)),'b+-',x_center,squeeze(data(3,1,:,1)-data(1,1,:,1))./squeeze(data(1,1,:,1)),'rx-',x_center,(phi_analytic(:,2)-squeeze(data(1,1,:,1)))./squeeze(data(1,1,:,1)),'r+-',x_center,squeeze(data(4,1,:,1)-data(1,1,:,1))./squeeze(data(1,1,:,1)),'go-',x_edge,center_line,'k--');
title('Relative Error in the SN Scalar Flux vs. Position.');
xlabel('X [cm]');
ylabel(strcat('Relative Error in the SN Scalar Flux'));
legend(strcat('P1 Isotropic. (L1: ',num2str(sum(abs(squeeze(data(2,1,:,group)-data(1,1,:,group))./squeeze(data(1,1,:,group))))*cell_width),')'),strcat('P1 Iso. Analytic. (L1: ',num2str(sum(abs((phi_analytic(:,1)-squeeze(data(1,1,:,1)))./squeeze(data(1,1,:,1))))*cell_width),')'),strcat('P1 Anisotropic. (L1: ',num2str(cell_width*sum(abs(squeeze(data(3,1,:,group)-data(1,1,:,group))./squeeze(data(1,1,:,group))))),')'),strcat('P1 Aniso. Analytic (L1: ',num2str(sum(abs((phi_analytic(:,2)-squeeze(data(1,1,:,group)))./squeeze(data(1,1,:,group))))*cell_width),')'),strcat('P1 Modified Isotropic. (L1: ',num2str(sum(abs(squeeze(data(4,1,:,group)-data(1,1,:,group))./squeeze(data(1,1,:,group))))*cell_width),')'));

figure(3); %Error
plot(x_center,(squeeze(data(2,1,:,group))-phi_analytic(:,1))./phi_analytic(:,1),'bx-',x_center,(squeeze(data(3,1,:,group))-phi_analytic(:,2))./phi_analytic(:,2),'r+-');
title('Error in Scalar Flux Relative to the Analytic P1 Solution vs. Position');
xlabel('X [cm]');
ylabel('Relative Error in Scalar Flux');
legend(strcat('P1 Iso. - Exact P1 Iso. L1 Error: ',num2str(sum(abs((squeeze(data(2,1,:,group))-phi_analytic(:,1))./phi_analytic(:,1)))*cell_width)),strcat('P1 Aniso. - Exact P1 Aniso. L1 Error: ',num2str(sum(abs((squeeze(data(3,1,:,group))-phi_analytic(:,2))./phi_analytic(:,2)))*cell_width)));