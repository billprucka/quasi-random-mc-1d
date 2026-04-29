function [f] = p1_analytic_beam( a, b, c, g, mu_zero, num_cells, L, source_type )
%P1_ANALYTIC_BEAM( left_bc(1:3), right_bc(1:3), c, g, mu_zero, num_cells, slab_width, source_type )
%
%Written by William R. Prucka
%
beta = -1/mu_zero; 
kappa = sqrt(3*(1-c*(1+g)+g*c^2));
cell_width = slab_width/num_cells;

if source_type == 0
	alpha = -3*(1-c*g)*c/mu_zero;
else
	alpha = -3*(1-c*g)*c/mu_zero*(1+3*g*c/((1-g*c)*c));
end

M = [ (a(2)+a(1)*kappa)						(a(2)-a(1)*kappa)
   (b(2)+b(1)*kappa)*exp(kappa*L)	(b(2)-b(1)*kappa)*exp(-kappa*L)];
y = [  	(a(3) - alpha/(beta^2-kappa^2)*(a(2)+a(1)*beta))
   (b(3) - alpha/(beta^2-kappa^2)*(b(2)*exp(beta*L)+b(1)*beta*exp(-beta*L)))];
   
coef = M\y;
   
c_points = 10;
mu_bar_points = 20;
num_cells = 100;
c_low = 0.95;

f = zeros(num_cells+1,1);
for i = 1:num_cells+1
	f(i) = coef(1)*exp(-kappa*(i-1)*cell_width) + coef(2)*exp(-kappa*(i-1)*cell_width) + alpha/(beta^2-kappa^2)*exp(beta*(i-1)*cell_width);
end