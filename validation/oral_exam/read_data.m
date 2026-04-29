num_col = 5;

groups = 10;
thermal_groups = 7;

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
%title('"Exact" S_{32} Fast and Thermal Flux vs. Position');

figure(2);
subplot(1,2,1);
plot(x_center, squeeze(p1_complete_groups_rel(4,3,1,:)), 'b-', x_center, squeeze(p3_complete_groups_rel(2,3,1,:)), 'r-',x_center, squeeze(mc_complete_groups_rel(1,:)), 'g-',[0 30], [0.05 0.05], 'k--' )
%legend( 'P1 Histories: 10000', 'P3 Histories: 10000','MC Histories: 50000');
%xlabel('X [cm]');
%ylabel('Flux');
%title('Relative Error in the Fast Flux vs. Position (2 MC Collisions)');

subplot(1,2,2);
plot(x_center, squeeze(p1_complete_groups_rel(4,3,2,:)), 'b-', x_center, squeeze(p3_complete_groups_rel(2,3,2,:)), 'r-',x_center, squeeze(mc_complete_groups_rel(2,:)), 'g-',[0 30], [0.05 0.05], 'k--' )
%legend( 'P1 Histories: 10000', 'P3 Histories: 10000','MC Histories: 50000');
%xlabel('X [cm]');
%ylabel('Fractional Error');
%title('Relative Error in the Thermal Flux vs. Position (2 MC Collisions)');

figure(3);
subplot(1,2,1);
plot(x_center, squeeze(p3_groups(2,1,2,:)), 'b-', x_center, squeeze(p3_groups(2,2,2,:)), 'r-', x_center, squeeze(p3_groups(2,3,2,:)), 'g-',x_center, squeeze(sn_groups(2,2,:)), 'k-' )
%legend( 'P3 Isotropic Source', 'P3 Anisotropic Source','P3 Modified Source', '"Exact" SN' );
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
%legend( 'P3', 'P1', '"Exact" SN' );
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
%legend( 'P3', 'P1', '"Exact" SN' );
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
%legend( 'P3', 'P1', '"Exact" SN' );
%xlabel('X [cm]');
%ylabel('Flux');
%title('Thermal Remainder Flux vs. Position (2 MC Collisions)');

subplot(1,2,2);
plot(x_center, abs(squeeze(mc_ex_groups_ncol(2,1,:))-squeeze(mc_groups_ncol(2,1,:)))./squeeze(mc_ex_groups_ncol(2,1,:)), 'b-', x_center, abs(squeeze(mc_ex_groups_ncol(2,1,:))-squeeze(mc_few_groups_ncol(2,1,:)))./squeeze(mc_ex_groups_ncol(2,1,:)), 'r-' )
%legend( 'P3 Isotropic Source', 'P3 Anisotropic Source','P3 Modified Source');
%xlabel('X [cm]');
%ylabel('Flux');
%title('Absolute Error in the Thermal Remainder Flux vs. Position (2 MC Collisions)');
