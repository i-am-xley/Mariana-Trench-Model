%{ 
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
hold off

%% Calculate the deepest point of the trench

% Deepest point and respective longitude and latitude
max_depth = min(km_depth, [], 'all');
[lat_index, long_index] = find(km_depth == max_depth);
max_depth_long = long(long_index);
max_depth_lat = lat(lat_index);

answers.MaximumDepth = abs(max_depth);
answers.MaxDepthLongitude = max_depth_long;
answers.MaxDepthLatitude = max_depth_lat;
%% Calculate the mean depth of points below sea floor

% the sea floor is at 6km below sea level, or -6
depth_below_sf = km_depth(km_depth<-6);
mean_below_sf = mean(depth_below_sf);

answers.MeanBelowSeaFloor = abs(mean_below_sf);

%% Create the EigenVectors and EigenValues of Depth
A = transpose(depth)*depth;

for n = 1:10
    x = rand(length(A(1,:)), 1);
    u = A*x;
    u = (u)/norm(u);
    x = u;
end
lambda_highest = transpose(u)*A*u;
V_1 = u;

answers.firstEValue = lambda_highest;
answers.firstEVector = V_1;

% Gram-Schmidt Orthogonalization
V = zeros(length(A(1,:)),50);
eValues = zeros(1,50);
u = rand(length(A(1,:)),1);
u = u/norm(u);
for j = 1:50
    ustar = A * u;
    for i = 1:j-1
        new = (transpose(ustar) * V(:,i)) * V(:,i);
        ustar = ustar - new;
    end
    ustar = ustar/norm(ustar);

    if norm(ustar-u) < 1e-3
        break;
    end
end

% MIT Gram-Schmidt in Matlab
% [m, n] = size(A);
% Q = zeros(m,n);
% R = zeros(n,n);
% for j = 1:n
%     v = A(:,j);
%     for i = 1:j-1
%         R(i,j) = transpose(Q(i,j))*v;
%         v = v - R(i,j)*Q(:,i);
%     end
%     R(j,j) = norm(v);
%     Q(:,j) = v/R(j,j);
% end

% for i = 1:50
%     u = A*V(:,i);
%     u = u/norm(u);
%     V(i) = u;
%     eValues(i) = transpose(u)*u*A;
% end


%% Eigenvector Plots

% Plot of V1

% Semilog eigenvalue plot from Gram-Schmidt

%% SVD Decomposition

%% Functions
function 
% Gram-Schmidt Orthogonalization
V = zeros(length(A(1,:)), 50);
eValues = zeros(1,50);
u = rand(length(A(1,:)),1);
u = u/norm(u);
for j = 1:50
    ustar = A * u;
    for i = 1:j-1
        new = (transpose(ustar) * V(:,i)) * V(:,i);
        ustar = ustar - new;
    end
    ustar = ustar/norm(ustar);

    if norm(ustar-u) < 1e-3
        break;
    end
end

