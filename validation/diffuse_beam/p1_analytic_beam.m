function [f,x] = p1_analytic_beam( c, g, mu_zero, num_cells, L, source_type )
%P1_ANALYTIC_BEAM( c, g, mu_zero, num_cells, slab_width, source_type )
%
%Written by William R. Prucka
%
D = 1.0/(3.0*(1.0-g*c));
beta = -1/mu_zero; 
kappa = sqrt((1-c)/D);
cell_width = L/num_cells;

if source_type == 0
   alpha = -c/(mu_zero*D);
   a(3) = 0.0;
   b(3) = 0.0;
else
   alpha = -c/(mu_zero*D)*(1 + 3*D*g);
   a(3) = -3.0*D*(g*c)/2.0;
   b(3) = 3.0*D*(g*c)*exp(beta*L)/2.0;
end

a(1) = -0.5*D;
a(2) = 0.25;
b(1) = 0.5*D;
b(2) = 0.25;

M = [ (a(2)+a(1)*kappa)					  (a(2)-a(1)*kappa)
      (b(2)+b(1)*kappa)*exp(kappa*L)  (b(2)-b(1)*kappa)*exp(-kappa*L)];

y = [ (a(3) - alpha*(a(2)+a(1)*beta)/(beta^2 - kappa^2))
      (b(3) - alpha*(b(2)+b(1)*beta)*exp(beta*L)/(beta^2 - kappa^2))];
   
coef = M\y;

f = zeros(num_cells,1);
x = zeros(num_cells,1);
for i = 1:num_cells
   x(i) = (0.5+i-1)*cell_width;
   f(i) = (1 + alpha/(beta^2-kappa^2))*exp(beta*x(i)) + coef(1)*exp(kappa*x(i)) + coef(2)*exp(-kappa*x(i));
end