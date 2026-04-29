$run_data = 0;
$run_mc = 0;

$num_col = 5;

$run_command = 'c:\windows\desktop\transport\debug\mcsn_1d';
$output_path = '';

$mc_hist = 50000;
$num_hist = 10000;

$num_cells = 100;
$slab_width = 30.0;
$use_dsa = 1;
$mod_type = 0;
$num_groups = 10;
$num_thermal = 7;

#Orders of expansion
$scatter_order = 1;
$aniso_transfer = 1;
$expansion_order = 3;
$tally_order = 3;
$sn_quad_order = 32;

if ( $run_mc ) {
$base_file = "problem $expansion_order 1 1 2
groups     10  7
mesh       $slab_width $num_cells 0.0
region     1  1  0.0  $slab_width
material   1  10group.txt  $scatter_order $aniso_transfer 1
beam       1.0 0.0 1.0
spectrum   1.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0
wgt_win    0  3.0
sn  0  0  $sn_quad_order 1000  1.0e-5 $use_dsa 100  1.0e-4 0 sn
mc  0  0  $mc_hist 100  1  0  $tally_order  0  mc
";

	$file_name = 'mc_hist';
	open( INPUT_FILE, ">input.txt" );	
	print INPUT_FILE "$base_file\n$the_file";
	close(INPUT_FILE);
	#run the problem
	print "Running MC run with $mc_hist histories.\n";
	system("$run_command < input.txt > $output_path$file_name.m");
}

if ( $run_data ) {

$base_file = "problem $expansion_order 1 1 10
groups     10  7
mesh       $slab_width $num_cells 0.0
region     1  1  0.0  $slab_width
material   1  10group.txt  $scatter_order $aniso_transfer 1
beam       1.0 0.0 1.0
spectrum   1.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0
wgt_win    0  3.0";

for( $i = 1; $i <= $num_col; $i++ ) {

$the_file = "mc  0  0  $num_hist 100  1  1  $tally_order  $i  mc_$i
mc  0  0  5000 100  1  1  $tally_order  $i  mc_few_$i
sn  1  0  $sn_quad_order 1000  1.0e-5 $use_dsa 100  1.0e-4 0 sn_$i
sp3 1  0  0 $mod_type 0 100  1.0e-5 100  1.0e-4 16  sp3_0_$i
sp3 1  0  1 $mod_type 0 100  1.0e-5 100  1.0e-4 16  sp3_1_$i
sp3 1  0  2 $mod_type 0 100  1.0e-5 100  1.0e-4 16  sp3_2_$i
p1  1  0  0 $mod_type 0 100  1.0e-4 16  p1_0_$i
p1  1  0  1 $mod_type 0 100  1.0e-4 16  p1_1_$i
p1  1  0  2 $mod_type 0 100  1.0e-4 16  p1_2_$i
mc  0  0  1000000 100  1  1  $tally_order  $i  mc_ex_$i
";

	$file_name = 'mc_' . "$i" . '_all';
	open( INPUT_FILE, ">input.txt" );	
	print INPUT_FILE "$base_file\n$the_file";
	close(INPUT_FILE);
	#run the problem
	print "Running MC, $num_hist histories with $i collisions. SN, P3, and P1 remainder flux.\n";
	system("$run_command < input.txt > $output_path$file_name.m");
}
}

$mfile = "num_col = $num_col;

groups = $num_groups;
thermal_groups = $num_thermal;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%THIS IS ALL THE COMPLETE DATA
mc_hist

sn_complete(:,:,:) = sn_psi;	%Groupwise flux

%FAST FLUX
sn_complete_groups(1,:) = sn_complete(1,:,1);
for k = 2:groups-thermal_groups-1
	sn_complete_groups(1,:) = sn_complete_groups(1,:) + sn_complete(1,:,k);
end

%THERMAL FLUX
sn_complete_groups(2,:) = sn_complete(1,:,groups-thermal_groups);
for k = groups-thermal_groups+1:groups
	sn_complete_groups(2,:) = sn_complete_groups(2,:) + sn_complete(1,:,k);
end

mc_complete(:,:,:) = mc_psi;

mc_complete_groups(1,:) = mc_complete(1,:,1);	%FAST FLUX
for k = 2:groups-thermal_groups-1
	mc_complete_groups(1,:) = mc_complete_groups(1,:) + mc_complete(1,:,k);
end

mc_complete_groups(2,:) = mc_complete(1,:,groups-thermal_groups);	%THERMAL FLUX
for k = groups-thermal_groups+1:groups
	mc_complete_groups(2,:) = mc_complete_groups(2,:) + mc_complete(1,:,k);
end

for k = 1:2
	mc_complete_groups_rel(k,:) = abs( squeeze(sn_complete_groups(k,:)) - squeeze(mc_complete_groups(k,:)))./squeeze(sn_complete_groups(k,:));
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%The data in this section is not complete MC + SN, P1, SP3 give the complete solution
for i = 1:num_col
	eval(strcat('mc_',num2str(i),'_all'));
	sn_data(i,:,:,:) = eval(strcat('sn_',num2str(i),'_psi'));
	mc_data(i,:,:,:) = eval(strcat('mc_',num2str(i),'_psi'));
	mc_data_ncol(i,:,:,:) = eval(strcat('mc_',num2str(i),'_psi_ncol'));
	mc_ex_data(i,:,:,:) = eval(strcat('mc_ex_',num2str(i),'_psi'));
	mc_few_data(i,:,:,:) = eval(strcat('mc_few_',num2str(i),'_psi'));

	mc_ex_data_ncol(i,:,:,:) = eval(strcat('mc_ex_',num2str(i),'_psi_ncol'));
	mc_few_data_ncol(i,:,:,:) = eval(strcat('mc_few_',num2str(i),'_psi_ncol'));

	sn_groups(i,1,:) = sn_data(i,1,:,1);	%FAST FLUX
	mc_groups(i,1,:) = mc_data(i,1,:,1);
	mc_groups_ncol(i,1,:) = mc_data_ncol(i,1,:,1);
	mc_ex_groups(i,1,:) = mc_ex_data(i,1,:,1);
	mc_few_groups(i,1,:) = mc_few_data(i,1,:,1);
	mc_ex_groups_ncol(i,1,:) = mc_ex_data_ncol(i,1,:,1);
	mc_few_groups_ncol(i,1,:) = mc_few_data_ncol(i,1,:,1);
	for k = 2:groups-thermal_groups-1
		sn_groups(i,1,:) = sn_groups(i,1,:) + sn_data(i,1,:,k);
		mc_groups(i,1,:) = mc_groups(i,1,:) + mc_data(i,1,:,k);
		mc_groups_ncol(i,1,:) = mc_groups_ncol(i,1,:) + mc_data_ncol(i,1,:,k);
		mc_ex_groups(i,1,:) = mc_ex_groups(i,1,:) + mc_ex_data(i,1,:,k);
		mc_few_groups(i,1,:) = mc_few_groups(i,1,:) + mc_few_data(i,1,:,k);
		mc_ex_groups(i,1,:) = mc_ex_groups(i,1,:) + mc_ex_data_ncol(i,1,:,k);
		mc_few_groups(i,1,:) = mc_few_groups(i,1,:) + mc_few_data_ncol(i,1,:,k);
	end

	sn_groups(i,2,:) = sn_data(i,1,:,groups-thermal_groups);	%THERMAL FLUX
	mc_groups(i,2,:) = mc_data(i,1,:,groups-thermal_groups);
	mc_groups_ncol(i,2,:) = mc_data_ncol(i,1,:,groups-thermal_groups);
	mc_ex_groups(i,2,:) = mc_ex_data(i,1,:,groups-thermal_groups);
	mc_few_groups(i,2,:) = mc_few_data(i,1,:,groups-thermal_groups);
	mc_ex_groups_ncol(i,2,:) = mc_ex_data_ncol(i,1,:,groups-thermal_groups);
	mc_few_groups_ncol(i,2,:) = mc_few_data_ncol(i,1,:,groups-thermal_groups);
	for k = groups-thermal_groups+1:groups
		sn_groups(i,2,:) = sn_groups(i,2,:) + sn_data(i,1,:,k);
		mc_groups(i,2,:) = mc_groups(i,2,:) + mc_data(i,1,:,k);
		mc_groups_ncol(i,2,:) = mc_groups_ncol(i,2,:) + mc_data_ncol(i,1,:,k);
		mc_ex_groups(i,2,:) = mc_ex_groups(i,2,:) + mc_ex_data(i,1,:,k);
		mc_few_groups(i,2,:) = mc_few_groups(i,2,:) + mc_few_data(i,1,:,k);
		mc_ex_groups_ncol(i,2,:) = mc_ex_groups_ncol(i,2,:) + mc_ex_data_ncol(i,1,:,k);
		mc_few_groups_ncol(i,2,:) = mc_few_groups_ncol(i,2,:) + mc_few_data_ncol(i,1,:,k);
	end

   	num_cells = size(sn_data,3);
   	num_groups = size(sn_data,4);
   	for j = 1:3
      	p1_data(i,j,:,:,:) = eval(strcat('p1_',num2str(j-1),'_',num2str(i),'_psi'));
      	p3_data(i,j,:,:,:) = eval(strcat('sp3_',num2str(j-1),'_',num2str(i),'_psi'));
 
		%FAST FLUX
		p1_groups(i,j,1,:) = p1_data(i,j,1,:,1);
		p3_groups(i,j,1,:) = p3_data(i,j,1,:,1);
		for k = 2:groups-thermal_groups-1
			p1_groups(i,j,1,:) = p1_groups(i,j,1,:) + p1_data(i,j,1,:,k);
			p3_groups(i,j,1,:) = p3_groups(i,j,1,:) + p3_data(i,j,1,:,k);
		end

		%THERMAL FLUX
		p1_groups(i,j,2,:) = p1_data(i,j,1,:,groups-thermal_groups);
		p3_groups(i,j,2,:) = p3_data(i,j,1,:,groups-thermal_groups);
		for k = groups-thermal_groups+1:groups
			p1_groups(i,j,2,:) = p1_groups(i,j,2,:) + p1_data(i,j,1,:,k);
			p3_groups(i,j,2,:) = p3_groups(i,j,2,:) + p3_data(i,j,1,:,k);
		end

		for k = 1:2
			p1_group_l1(i,j,k) = sum( abs( squeeze(sn_groups(i,k,:)) - squeeze(p1_groups(i,j,k,:)) ) );
			p3_group_l1(i,j,k) = sum( abs( squeeze(sn_groups(i,k,:)) - squeeze(p3_groups(i,j,k,:)) ) );

			p1_complete_groups(i,j,k,:) = squeeze(mc_groups(i,k,:)) + squeeze(p1_groups(i,j,k,:));
			p3_complete_groups(i,j,k,:) = squeeze(mc_groups(i,k,:)) + squeeze(p3_groups(i,j,k,:));

			p1_complete_groups_rel(i,j,k,:) = abs( squeeze(sn_complete_groups(k,:))' - squeeze(p1_complete_groups(i,j,k,:)))./squeeze(sn_complete_groups(k,:))';
			p3_complete_groups_rel(i,j,k,:) = abs( squeeze(sn_complete_groups(k,:))' - squeeze(p3_complete_groups(i,j,k,:)))./squeeze(sn_complete_groups(k,:))';
		end

      	for k = 1:num_groups
         		p1_l1_error(i,j,k) = sum( abs(squeeze(sn_data(i,1,:,k)) - squeeze(p1_data(i,j,1,:,k))))/num_cells;
         		p3_l1_error(i,j,k) = sum( abs(squeeze(sn_data(i,1,:,k)) - squeeze(p3_data(i,j,1,:,k))))/num_cells;
      	end
   	end
end 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

figure(1);
plot(x_center, sn_complete_groups(1,:), 'b-', x_center, sn_complete_groups(2,:), 'r-' )
%legend('Fast Flux','Thermal Flux');
%xlabel('X [cm]');
%ylabel('Flux');
%title('\"Exact\" S_{32} Fast and Thermal Flux vs. Position');

figure(2);
subplot(1,2,1);
plot(x_center, squeeze(p1_complete_groups_rel(4,3,1,:)), 'b-', x_center, squeeze(p3_complete_groups_rel(2,3,1,:)), 'r-',x_center, squeeze(mc_complete_groups_rel(1,:)), 'g-',[0 30], [0.05 0.05], 'k--' )
%legend( 'P1 Histories: $num_hist', 'P3 Histories: $num_hist','MC Histories: $mc_hist');
%xlabel('X [cm]');
%ylabel('Flux');
%title('Relative Error in the Fast Flux vs. Position (2 MC Collisions)');

subplot(1,2,2);
plot(x_center, squeeze(p1_complete_groups_rel(4,3,2,:)), 'b-', x_center, squeeze(p3_complete_groups_rel(2,3,2,:)), 'r-',x_center, squeeze(mc_complete_groups_rel(2,:)), 'g-',[0 30], [0.05 0.05], 'k--' )
%legend( 'P1 Histories: $num_hist', 'P3 Histories: $num_hist','MC Histories: $mc_hist');
%xlabel('X [cm]');
%ylabel('Fractional Error');
%title('Relative Error in the Thermal Flux vs. Position (2 MC Collisions)');

figure(3);
subplot(1,2,1);
plot(x_center, squeeze(p3_groups(2,1,2,:)), 'b-', x_center, squeeze(p3_groups(2,2,2,:)), 'r-', x_center, squeeze(p3_groups(2,3,2,:)), 'g-',x_center, squeeze(sn_groups(2,2,:)), 'k-' )
%legend( 'P3 Isotropic Source', 'P3 Anisotropic Source','P3 Modified Source', '\"Exact\" SN' );
%xlabel('X [cm]');
%ylabel('Flux');
%title('Thermal Remainder Flux vs. Position (2 MC Collisions)');

subplot(1,2,2);
plot(x_center, (squeeze(sn_groups(2,2,:))-squeeze(p3_groups(2,1,2,:)))./squeeze(sn_groups(2,2,:)), 'b-', x_center, (squeeze(sn_groups(2,2,:))-squeeze(p3_groups(2,2,2,:)))./squeeze(sn_groups(2,2,:)), 'r-', x_center, (squeeze(sn_groups(2,2,:))-squeeze(p3_groups(2,3,2,:)))./squeeze(sn_groups(2,2,:)), 'g-' )
%legend( 'P3 Isotropic Source', 'P3 Anisotropic Source','P3 Modified Source');
%xlabel('X [cm]');
%ylabel('Flux');
%title('Absolute Error in the Thermal Remainder Flux vs. Position (2 MC Collisions)');

figure(4);
subplot(1,2,1);
plot(x_center, squeeze(p3_groups(2,3,2,:)), 'b-', x_center, squeeze(p1_groups(2,3,2,:)), 'r-', x_center, squeeze(sn_groups(2,2,:)), 'k-' )
%legend( 'P3', 'P1', '\"Exact\" SN' );
%xlabel('X [cm]');
%ylabel('Flux');
%title('Thermal Remainder Flux vs. Position (2 MC Collisions)');

subplot(1,2,2);
plot(x_center, abs(squeeze(sn_groups(2,2,:))-squeeze(p3_groups(2,3,2,:)))./squeeze(sn_groups(2,2,:)), 'b-', x_center, abs(squeeze(sn_groups(2,2,:))-squeeze(p1_groups(2,3,2,:)))./squeeze(sn_groups(2,2,:)), 'r-' )
%legend( 'P3 Isotropic Source', 'P3 Anisotropic Source','P3 Modified Source');
%xlabel('X [cm]');
%ylabel('Flux');
%title('Absolute Error in the Thermal Remainder Flux vs. Position (2 MC Collisions)');

figure(5);
subplot(1,2,1);
plot(x_center, squeeze(mc_groups(2,1,:)), 'b-', x_center, squeeze(mc_few_groups(2,1,:)), 'r-', x_center, squeeze(mc_ex_groups(2,1,:)), 'k-', x_center, sn_complete_groups(1,:), 'g-' )
%legend( 'P3', 'P1', '\"Exact\" SN' );
%xlabel('X [cm]');
%ylabel('Flux');
%title('Thermal Remainder Flux vs. Position (2 MC Collisions)');

subplot(1,2,2);
plot(x_center, abs(squeeze(mc_ex_groups(2,1,:))-squeeze(mc_groups(2,1,:)))./squeeze(mc_ex_groups(2,1,:)), 'b-', x_center, abs(squeeze(mc_ex_groups(2,1,:))-squeeze(mc_few_groups(2,1,:)))./squeeze(mc_ex_groups(2,1,:)), 'r-' )
%legend( 'P3 Isotropic Source', 'P3 Anisotropic Source','P3 Modified Source');
%xlabel('X [cm]');
%ylabel('Flux');
%title('Absolute Error in the Thermal Remainder Flux vs. Position (2 MC Collisions)');

figure(6);
subplot(1,2,1);
plot(x_center, squeeze(mc_groups_ncol(2,1,:)), 'b-', x_center, squeeze(mc_few_groups_ncol(2,1,:)), 'r-', x_center, squeeze(mc_ex_groups_ncol(2,1,:)), 'k-' )
%legend( 'P3', 'P1', '\"Exact\" SN' );
%xlabel('X [cm]');
%ylabel('Flux');
%title('Thermal Remainder Flux vs. Position (2 MC Collisions)');

subplot(1,2,2);
plot(x_center, abs(squeeze(mc_ex_groups_ncol(2,1,:))-squeeze(mc_groups_ncol(2,1,:)))./squeeze(mc_ex_groups_ncol(2,1,:)), 'b-', x_center, abs(squeeze(mc_ex_groups_ncol(2,1,:))-squeeze(mc_few_groups_ncol(2,1,:)))./squeeze(mc_ex_groups_ncol(2,1,:)), 'r-' )
%legend( 'P3 Isotropic Source', 'P3 Anisotropic Source','P3 Modified Source');
%xlabel('X [cm]');
%ylabel('Flux');
%title('Absolute Error in the Thermal Remainder Flux vs. Position (2 MC Collisions)');
";

open( M_FILE, ">read_data.m" );	
print M_FILE "$mfile";
close(M_FILE);
