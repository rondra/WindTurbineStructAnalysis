% ============================================================
% SECOND MOMENT OF AREA OF A SOLID AIRFOIL SECTION
%
% - Imports standard airfoil .dat coordinates
% - Treats the ENTIRE enclosed airfoil as solid area
% - Centroid is taken as origin
% - Chordwise direction is the y-axis
%
% Computes:
%   Area
%   Centroid
%   Ixx, Iyy, Ixy
%   Principal moments
%
% ============================================================

%% ============================================================
% LOAD AIRFOIL FILE
% ============================================================

function [Cx,Cy,A,Izz,Iyy,Iyz]=momentsOfArea()
load("AirfoilAF300.mat","XCoords","Ycoords")
%% ============================================================
% IMPORT COORDINATES
%
% Standard DAT format:
%   Column 1 -> chordwise coordinate
%   Column 2 -> thickness coordinate
%
% YOU requested:
%   chordwise = y-axis
%   thickness = x-axis
% ============================================================


y = XCoords;   % chordwise direction
x = Ycoords;   % thickness direction

%% ============================================================
% REMOVE BAD POINTS
% ============================================================

valid = ~(isnan(x) | isnan(y));

x = x(valid);
y = y(valid);

%% ============================================================
% ENSURE POLYGON IS CLOSED
% ============================================================

if x(1) ~= x(end) || y(1) ~= y(end)

    x(end+1) = x(1);
    y(end+1) = y(1);

end

%% ============================================================
% CREATE SOLID AIRFOIL REGION
%
% polyshape treats the entire enclosed region as area
% ============================================================

pgon = polyshape(x,y);

%% ============================================================
% AREA
% ============================================================

A = area(pgon);

%% ============================================================
% CENTROID
% ============================================================

[Cx,Cy] = centroid(pgon);

%% ============================================================
% SHIFT TO CENTROIDAL AXES
% ============================================================

x = x - Cx;
y = y - Cy;

%% ============================================================
% SECOND MOMENTS OF AREA
%
% Polygon integration formulas
% ============================================================

Izz = 0;
Iyy = 0;
Iyz = 0;

n = length(x);

for i = 1:n-1

    dA = x(i)*y(i+1) - x(i+1)*y(i);

    Izz = Izz + ...
        ( y(i)^2 + y(i)*y(i+1) + y(i+1)^2 ) * dA;

    Iyy = Iyy + ...
        ( x(i)^2 + x(i)*x(i+1) + x(i+1)^2 ) * dA;

    Iyz = Iyz + ...
        ( x(i)*y(i+1) ...
        + 2*x(i)*y(i) ...
        + 2*x(i+1)*y(i+1) ...
        + x(i+1)*y(i) ) * dA;

end

Izz = abs(Izz/12);
Iyy = abs(Iyy/12);
Iyz = abs(Iyz/24);