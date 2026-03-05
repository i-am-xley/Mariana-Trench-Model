%{ 
Authors: Tenley Hollman and Jessica Cavarra
Assignment: APPM 2360 Project 2 - Mariana Trench
Inputs: mariana_longitude.csv, mariana_latitude.csv, mariana_depth.csv
Outputs: SpyU.png, SpySigma.png, SpyEvectors.png, OriginalDataFlat.png,
OriginalDataTopo.png, GSTopo.png, GSFlat.png, FirstEVector.png,
EValuesSemiLog.png
Purpose: Create a simplified model of the depth of the Mariana Trench by
utilizing Singular Value Decomposition (SVD), Incomplete SVD, Eigenvalues,
and Eigenvectors
%}
close all
clear
clc

%% Import Data

% Import given data
depth = importdata('mariana_depth.csv');
long = importdata('mariana_longitude.csv');
lat = importdata('mariana_latitude.csv');

% Convert depth to kilometers and transpose to allow longitude in x and
% latitude in y directions
km_depth = transpose(depth./1000);


%% Create Image and Topographic Respresentations 

% Create a colored image of the Mariana Trench depth with respect to
% longitude and latitude


figure(1)
clim([-11,11]);
contourf(long, lat, km_depth, EdgeColor='flat')
c = colorbar;
c.Label.String = 'Depth (km from sea level)';
xlabel('Longitude (degrees)')
ylabel('Latitude (degrees)')
title('Representation of Mariana Trench Depth')
hold off
print('OrignalDataFlat','-dpng','-r300')

% Create a topographic map of the Mariana Trench with respect to longitude
% and latitude
figure(2)
hold on
clim([-11,11]);
[C, h] = contour(long, lat, km_depth);
clabel(C, h);
c = colorbar;
c.Label.String = 'Depth (km from sea level)';
xlabel('Longitude (degrees)')
ylabel('Latitude (degrees)')
title('Topographic Map of Mariana Trench')
print('OriginalDataTopo','-dpng','-r300')
hold off


%% Calculate the deepest point of the trench

% Deepest point and respective longitude and latitude
max_depth = min(km_depth, [], 'all');
[lat_index, long_index] = find(km_depth == max_depth);
max_depth_long = long(long_index);
max_depth_lat = lat(lat_index);

%% Calculate the mean depth of points below sea floor

% the sea floor is at 6km below sea level, or -6
depth_below_sf = km_depth(km_depth<-6);
mean_below_sf = mean(depth_below_sf);

%% Create the EigenVectors and EigenValues of Depth
A = depth;
AtA = A' * A;

for n = 1:10
    x = rand(length(AtA(1,:)), 1);
    u = AtA*x;
    u = (u)/norm(u);
    x = u;
end
lambda_highest = transpose(u)*AtA*u;
V_1 = u;

% Plot of first Eigenvector
figure()
hold on
plot(V_1, 'k', 'LineWidth', 2)
xlabel('Index')
ylabel('Eigenvector')
title('Plot of First Eigenvector')
hold off
print('FirstEVector','-dpng','-r300')

% Gram-Schmidt Orthogonalization
[EigenValues, V] = Gram_Schmidt(AtA, 50);
EigenValuesVector = 1;50;
for i = 1:50
    EigenValuesVector(i) = EigenValues(i,i);
end
% Semilog eigenvalue plot from Gram-Schmidt
figure()
grid on
semilogy(EigenValuesVector, 'LineWidth', 2)
xlabel('Index')
ylabel('Log of the Eigenvalue')
title('Semilog Plot of Gram-Schmidt Eigenvalues')
print('EValuesSemiLog','-dpng','-r300')
hold off

%% SVD Decomposition
% Calculate Sigma
Sigma = zeros(50,50);
VectorSigma = 1;50;
for j = 1:50
    Sigma(j,j) = sqrt(EigenValues(j,j));
    VectorSigma(j) = Sigma(j,j);
end

% Define U
U = (A*V)./VectorSigma;

% Create spy figures
figure()
hold on
spy(V')
title('Spy Figure of Eigenvectors')
print('SpyEvectors','-dpng','-r300')
hold off

figure()
hold on
spy(Sigma)
title('Spy Figure of Sigma')
print('SpySigma','-dpng','-r300')
hold off

figure()
hold on
spy(U)
title('Spy Figure of U')
print('SpyU','-dpng','-r300')
hold off

% Calculate U*Sigma*V^T
USigmaVt = (U*Sigma*V')/1000;

% Create graphs with new data
figure()
clim([-11,11]);
contourf(long, lat, USigmaVt', EdgeColor='flat')
c = colorbar;
c.Label.String = 'Depth (km from sea level)';
xlabel('Longitude (degrees)')
ylabel('Latitude (degrees)')
title('Representation of Mariana Trench Depth G-S')
print('GSFlat','-dpng','-r300')
hold off

figure()
hold on
clim([-11,11]);
[C, h] = contour(long, lat, USigmaVt');
clabel(C, h);
c = colorbar;
c.Label.String = 'Depth (km from sea level)';
xlabel('Longitude (degrees)')
ylabel('Latitude (degrees)')
title('Topographic Map of Mariana Trench G-S')
print('GSTopo','-dpng','-r300')
hold off

% Find difference in Gram-Schmidt condensed data elements vs original
nU = numel(U);
nzU = nnz(U);
zU = nU-nzU;
nV = numel(V);
nzV = nnz(V);
zV = nV-nzV;
nS = numel(Sigma);
nzS = nnz(Sigma);
zS = nS-nzS;
totalElements = nzU+nzV+nzS;
ElementsA = numel(A);
ElementDifference = ElementsA-totalElements;

% Calculate new data mean and max depths
max_depth_GS = min(USigmaVt, [], 'all');
[lat_index_GS, long_index_GS] = find(USigmaVt == max_depth_GS);
max_depth_long_GS = long(long_index_GS);
max_depth_lat_GS = lat(lat_index_GS);
depth_below_sf_GS = USigmaVt(USigmaVt<-6);
mean_below_sf_GS = mean(depth_below_sf_GS);

error_mean = abs((mean_below_sf_GS-mean_below_sf)/mean_below_sf) * 100;
error_max_depth = abs((max_depth_GS-max_depth)/max_depth) * 100;
%% Functions
function [Values, Vectors] = Gram_Schmidt(A, l)
    % Initialize sizes for rows, columns are iterations l
    [n,k] = size(A);
    Values = zeros(l,l);
    Vectors = zeros(n,l);
    Vectors(:,1) = A(:,1)/norm(A(:,1));
    Values(1,1) = norm(A(:,1));
    for i = 2:l
        Vectors(:,i) = A(:,i);
        for j = 1:i-1
            Vectors(:,i) = Vectors(:,i) - (Vectors(:,j)' * Vectors(:,i))*Vectors(:,j);
        end
        % Store Eigenvalue in a diagonal
        Values(i,i) = norm(Vectors(:,i));
        % Store Eigenvector in a column
        Vectors(:,i) = Vectors(:,i)/norm(Vectors(:,i));
    end
end

