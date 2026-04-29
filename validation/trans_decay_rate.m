function [c, chi, chi_p1, chi_p2, chi_p3] = trans_decay_rate(c_points,EPSILON,MAX_IT)

c = [0:1/c_points:1]';
chi = zeros(c_points,1);

for j = 1:size(c,1)
	chi_t_old = 1.0 - EPSILON;
	for i = 1:MAX_IT
		e = 1.0 - c(j);
		chi(j) = chi_t_old - (c(j)*log((1.0+chi_t_old)/(1.0-chi_t_old))- 2.0*chi_t_old)/(2.0*(c(j)/(1.0 - chi_t_old*chi_t_old) - 1.0));
      if ( abs(chi(j) - chi_t_old) <= EPSILON ) 
         break;
      else 
			chi_t_old = chi(j);
      end
	end
   
   if ( abs(chi(j)) < EPSILON )
      chi(j) = 1;
   end
   chi_p1(j) = sqrt(3*(1-c(j)));
   chi_p2(j) = sqrt(3*(1-c(j))/(1+0.8*(1-c(j))));
   chi_p3(j) = sqrt(35/6*(1/3+11/21*(1-c(j))-sqrt( (1/3+11/21*(1-c(j)))^2-12/35*(1-c(j)))));
end

figure(1);
plot(c, chi, 'k-', c, chi_p1, 'b-', c, chi_p2, 'r-', c, chi_p3, 'g-');
v = axis;
v(3) = 0;
axis(v);
title('Asymptotic Decay Rate vs. C');
xlabel('Scattering Ratio (C)');
ylabel('Asymptotic Decay Rate');
legend('Transport','P1','P2','P3');