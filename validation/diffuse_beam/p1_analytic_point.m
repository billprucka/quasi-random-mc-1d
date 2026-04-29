function [f,x] = p1_analytic_point( c, g, Q, x_zero, num_cells, L )
%P1_ANALYTIC_BEAM( c, g, mu_zero, num_cells, slab_width, source_type )
%
%Written by William R. Prucka
%
D = 1.0/(3.0*(1.0-g*c));
kappa = sqrt((1-c)/D);
cell_width = L/num_cells;

a(1) = -0.5*D;
a(2) = 0.25;
a(3) = 0.0;
b(1) = 0.5*D;
b(2) = 0.25;
b(3) = 0.0;

M = [	exp(kappa*x_zero)				exp(-kappa*x_zero)				-1											-1
   	kappa*exp(kappa*x_zero)		-kappa*exp(-kappa*x_zero)		-kappa									kappa
   	(a(2)+a(1)*kappa)				(a(2)-a(1)*kappa)					0											0
      0									0										(b(2)+b(1)*kappa)*exp(kappa*L)	(b(2)-b(1)*kappa)*exp(-kappa*L)];

y = [ 0
   	Q
   	a(3)
      b(3)];
   
coef = M\y

f = zeros(num_cells,1);
x = zeros(num_cells,1);
for i = 1:num_cells
   x(i) = (0.5+i-1)*cell_width;
   if x(i) < x_zero
      f(i) = coef(1)*exp(kappa*x(i)) + coef(2)*exp(-kappa*x(i));
   else
      f(i) = coef(3)*exp(kappa*(x(i)-x_zero)) + coef(4)*exp(-kappa*(x(i)-x_zero));
   end
end