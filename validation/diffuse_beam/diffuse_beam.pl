######################################################################
#This is the perl batch file for the DIFFUSE BEAM 1 Group analysis
#It runs a series of 1D P1 and SP3 solutions

$run_command = 'c:\windows\desktop\transport\debug\mcsn_1d';
$xsec_file_name = 'diff_ascii.txt';
$num_cells = 100;			#number of spatial cells
$slab_width = 10;			#number of mean free paths of the system
$use_dsa = 1;			#will not use dsa
$mod_type = 0;			#full modification
$XsecT = 1.0;			#Total cross section. Set to 1 so we are looking at mean free paths
$expansion_order = 51;		#expansion order for the flux
$scatter_order = 51;		#scattering order for the problem
$sn_quad_order = 32;		#quad order for SN
$aniso_transfer = 1;		#allow aniso group to group
$mu_bar_points = 20;		#number of values for the mean scattering angle. evenly distributed from 0 to 1 (excluding 1)
$c_points = 10;			#Number of c's evenly distributed from c_low to 1 (excluding 1)
$c_low = 0.95;			#Lowest Scattering Ratio to consider

for( $j = 0; $j < $mu_bar_points; $j++ ) {
	for( $i = 0; $i < $c_points; $i++ ) {
		$mu_bar = $j/$mu_bar_points;
		$c = $c_low + (1.0-$c_low)*$i/$c_points;

##Build cross section file for the code############
$xsec_file = "XsecT	$XsecT
XsecS";
$XsecSn = 1.0;
for( $k = 0; $k <= $scatter_order+1; $k++ ) {
	$xsec_file = $xsec_file . " " . $c*$XsecSn*$XsecT . " ";
	$XsecSn = $XsecSn*$mu_bar;
}
open( XSEC_FILE, ">$xsec_file_name" );	
print XSEC_FILE $xsec_file;
close(XSEC_FILE);
################
##Build file to run
$base_file = "problem $expansion_order 1 1 2
groups     1  0
mesh       $slab_width $num_cells 0.0
region     1  1  0.0  $slab_width
material   1  $xsec_file_name  $scatter_order $aniso_transfer 0
beam       1.0 0.0 1.0
spectrum   1.0
wgt_win    0  3.0
sn  0  0  $sn_quad_order 1000  1.0e-5 $use_dsa 100  1.0e-4 0 sn
p1  0  0  2 $mod_type 0 100  1.0e-4   16  p1_2";

	$file_name = 'diff_' . "$i" . '_' . "$j";
	open( INPUT_FILE, ">input.txt" );	
	print INPUT_FILE "$base_file";
	close(INPUT_FILE);
	#run the problem
	print "Running SN & P1, c: $c, mu_avg: $mu_bar.\n";
	system("$run_command < input.txt > $file_name.m");
	}
}

$m_file = "
c_points = $c_points;
mu_bar_points = $mu_bar_points;
num_cells = $num_cells;
c_low = $c_low;
slab_width = $slab_width;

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
";
$m_file_name = "read_data";
open( INPUT_FILE, ">$m_file_name.m" );	
print INPUT_FILE "$m_file";
close(INPUT_FILE);
