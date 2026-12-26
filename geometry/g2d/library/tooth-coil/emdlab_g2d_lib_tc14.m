% EMDLAB: Electrical Machines Design Laboratory
% Stator tooth and coil geometry template for outer-rotor machines
% Constant slot width with an open slot and circular slot bottom
%
% This function creates a half-slot geometry consisting of:
%   1. Stator iron region
%   2. Stator coil arm region
%
% The slot sides are parallel to the slot centerline, resulting
% in a constant slot width. The slot bottom is a circular arc
% concentric with the stator.
%
% The slot is fully open at the outer stator diameter.
% The stator tooth width decreases toward the stator yoke.
%
% INPUTS:
%   g       : EMDLAB geometry database
%   ID      : Inner stator diameter
%   OD      : Outer stator diameter
%   Nslots  : Number of stator slots
%   dslot   : Radial slot depth
%   wslot   : Stator slot width
%   name1   : Name of stator iron face
%   name2   : Name of stator coil arm face
%
% GEOMETRICAL RELATIONS:
%   Slot pitch angle       = 2*pi/Nslots
%   Slot root radius       = OD/2-dslot
%   Stator yoke thickness  = (OD-ID)/2-dslot
%   Slot angle at tip      = 2*asin(wslot/OD)
%   Slot angle at root     = 2*asin(wslot/(OD-2*dslot))
%
%   Maximum allowable slot width:
%
%       wslot_max = (OD-2*dslot)*sin(pi/Nslots)
%
% All length parameters must have consistent units.
% All geometry loops are created in the counterclockwise direction.
%
% EXAMPLE:
%   g = emdlab_g2d_db;
%   emdlab_g2d_lib_tc14(g,80,120,24,12,7,...
%                       'stator','sca');
%
% DEBUG:
%   emdlab_g2d_lib_tc14

function emdlab_g2d_lib_tc14(g,ID,OD,Nslots,dslot,wslot,...
                             name1,name2)

%% Default arguments for debugging

debugMode = nargin == 0;

if debugMode

    g      = emdlab_g2d_db;
    ID     = 80;
    OD     = 120;
    Nslots = 24;
    dslot  = 12;
    wslot  = 7;

    name1 = 'stator';
    name2 = 'sca';

elseif nargin ~= 8

    error('EMDLAB:tc14:InvalidInputCount', ...
        'The function requires either zero or eight arguments.');

end

%% Input validation

validateattributes(g,{'emdlab_g2d_db'},{'scalar'}, ...
    mfilename,'g',1);

% Common attributes for geometrical dimensions
attrs = {'real','scalar','finite','positive'};

validateattributes(ID,{'numeric'},attrs,mfilename,'ID',2);
validateattributes(OD,{'numeric'},attrs,mfilename,'OD',3);

validateattributes(Nslots,{'numeric'}, ...
    {'real','scalar','finite','integer','>=',2}, ...
    mfilename,'Nslots',4);

validateattributes(dslot,{'numeric'},attrs,mfilename,'dslot',5);
validateattributes(wslot,{'numeric'},attrs,mfilename,'wslot',6);

% Validate face names
validateattributes(name1,{'char'}, ...
    {'row','nonempty'},mfilename,'name1',7);

validateattributes(name2,{'char'}, ...
    {'row','nonempty'},mfilename,'name2',8);

% Check for empty or whitespace-only face names
faceNames = {name1,name2};

if any(cellfun(@(s) isempty(strtrim(s)),faceNames))
    error('EMDLAB:tc14:InvalidFaceName', ...
        'Face names must not contain only whitespace.');
end

% Face names must be distinct
if strcmp(name1,name2)
    error('EMDLAB:tc14:DuplicateFaceNames', ...
        'The stator iron and coil arm face names must be distinct.');
end

%% Convert numerical inputs to double precision

ID     = double(ID);
OD     = double(OD);
Nslots = double(Nslots);
dslot  = double(dslot);
wslot  = double(wslot);

%% Fundamental geometrical dimensions

% Inner stator radius
Ri = ID/2;

% Outer stator radius
Ro = OD/2;

% Slot root radius
Rs = Ro-dslot;

% Stator yoke thickness
hy = Rs-Ri;

% Half-slot width
ys = wslot/2;

% Stator slot pitch angle
alpha_s = 2*pi/Nslots;

% Half-slot pitch angle
alpha_h = alpha_s/2;

% Geometrical tolerance
tol = max(g.gtol,100*eps(Ro));

%% Basic geometry feasibility checks

% Check stator diameters
if Ro <= Ri
    error('EMDLAB:tc14:InvalidDiameters', ...
        'OD must be greater than ID.');
end

% Check minimum geometrical dimensions
if min([Ri,dslot,ys]) <= tol
    error('EMDLAB:tc14:InvalidDimensions', ...
        'Geometrical dimensions must exceed the geometrical tolerance.');
end

% Check stator yoke thickness
if hy <= tol
    error('EMDLAB:tc14:InvalidYokeThickness', ...
        'Slot depth must be smaller than the stator radial thickness.');
end

% Maximum available slot width at the slot root radius
%
% The slot root must remain inside the half-slot pitch.
%
% Therefore:
%
%   asin(wslot/(2*Rs)) < alpha_h
%
% Consequently:
%
%   wslot < 2*Rs*sin(alpha_h)

wslot_max = 2*Rs*sin(alpha_h);

if wslot >= wslot_max
    error('EMDLAB:tc14:InvalidSlotWidth', ...
        'Slot width must be smaller than %.6g.',wslot_max);
end

%% Angular dimensions and unit vectors

% Stator slot angle at the tooth tip
gamma_sst = 2*asin(ys/Ro);

% Stator slot angle at the tooth root
gamma_ssr = 2*asin(ys/Rs);

% Stator tooth angle at the tooth tip
gamma_stt = alpha_s-gamma_sst;

% Stator tooth angle at the tooth root
gamma_str = alpha_s-gamma_ssr;

% Half-slot angle at the tooth tip
theta_tip = gamma_sst/2;

% Half-slot angle at the tooth root
theta_root = gamma_ssr/2;

% Unit vector along the slot centerline
us = [1,0];

% Unit vector along the tooth centerline
ut = [cos(alpha_h),sin(alpha_h)];

% Unit normal vector of the tooth centerline
nt = [-sin(alpha_h),cos(alpha_h)];

%% Calculate stator tooth widths

% Tooth width at the outer stator radius
wt_tip = 2*Ro*sin(gamma_stt/2);

% Tooth width at the slot root radius
wt_root = 2*Rs*sin(gamma_str/2);

% Minimum stator tooth width
wt_min = min(wt_tip,wt_root);

%% Additional geometry feasibility checks

% Check angular position of the slot opening
if theta_tip <= 0 || theta_tip >= alpha_h
    error('EMDLAB:tc14:InvalidSlotOpeningAngle', ...
        'The slot opening is outside the half-slot geometry.');
end

% Check angular position of the slot root
if theta_root <= 0 || theta_root >= alpha_h
    error('EMDLAB:tc14:InvalidSlotRootAngle', ...
        'The slot root is outside the half-slot geometry.');
end

% Check minimum stator tooth width
if wt_min <= 2*tol
    error('EMDLAB:tc14:InvalidToothWidth', ...
        'The specified slot width produces an invalid tooth width.');
end

%% Calculate geometrical points

% Point at the outer stator radius on the slot centerline
p2 = Ro*us;

% Point at the slot root radius on the slot centerline
p3 = Rs*us;

% Point at the inner stator radius on the slot centerline
p4 = Ri*us;

% Point at the inner stator radius on the tooth centerline
p5 = Ri*ut;

% Point at the outer stator radius on the tooth centerline
p6 = Ro*ut;

%% Analytical calculation of points p7 and p8

% The straight slot side is parallel to the slot centerline.
% Its reference line is defined by:
%
%   y = wslot/2
%
% Point p7 is located on the outer stator circle:
%
%   x7^2+y7^2 = Ro^2
%
% Therefore:
%
%   x7 = sqrt(Ro^2-(wslot/2)^2)
%   y7 = wslot/2
%
% Point p8 is located on the slot root circle:
%
%   x8^2+y8^2 = Rs^2
%
% Therefore:
%
%   x8 = sqrt(Rs^2-(wslot/2)^2)
%   y8 = wslot/2

% Intersection of the slot side and outer stator circle
p7 = [sqrt(Ro^2-ys^2),ys];

% Intersection of the slot side and slot root circle
p8 = [sqrt(Rs^2-ys^2),ys];

%% Check slot and tooth dimensions

% Length of the straight slot side
L78 = p7(1)-p8(1);

% Check available straight slot side length
if L78 <= tol
    error('EMDLAB:tc14:InvalidSlotSideLength', ...
        'The available straight slot side length is too small.');
end

% Check perpendicular distance between the slot opening
% and the tooth centerline
if -dot(nt,p7) <= tol
    error('EMDLAB:tc14:InvalidToothTipWidth', ...
        'Insufficient tooth width at the outer stator radius.');
end

% Check perpendicular distance between the slot root
% and the tooth centerline
if -dot(nt,p8) <= tol
    error('EMDLAB:tc14:InvalidToothRootWidth', ...
        'Insufficient tooth width at the slot root radius.');
end

% Check the constant slot width condition
if abs(p7(2)-p8(2)) > tol
    error('EMDLAB:tc14:InconsistentSlotWidth', ...
        'The slot side must be parallel to the slot centerline.');
end

%% Check distances between geometrical points

% Assemble point coordinates
P = [p2;
     p3;
     p4;
     p5;
     p6;
     p7;
     p8];

% Check for invalid coordinates
if any(~isfinite(P(:)))
    error('EMDLAB:tc14:InvalidCoordinates', ...
        'The calculated geometrical coordinates must be finite.');
end

% Check for coincident or nearly coincident points
for i = 1:size(P,1)-1

    distances = vecnorm(P(i+1:end,:)-P(i,:),2,2);

    if any(distances <= tol)
        error('EMDLAB:tc14:CoincidentPoints', ...
            'The specified geometry contains nearly coincident points.');
    end

end

%% Add points to EMDLAB geometry database

% Origin used as the center of circular arcs
p1 = g.addPoint(0,0);

% Geometrical points
p2 = g.addPoint(p2);
p3 = g.addPoint(p3);
p4 = g.addPoint(p4);
p5 = g.addPoint(p5);
p6 = g.addPoint(p6);
p7 = g.addPoint(p7);
p8 = g.addPoint(p8);

%% Create geometry edges

% Slot centerline
e1 = g.addSegment(p2,p3);

% Stator yoke boundary on the slot centerline
e2 = g.addSegment(p3,p4);

% Inner stator circular boundary
e3 = g.addArc(p1,p4,p5,1);

% Tooth centerline
e4 = g.addSegment(p5,p6);

% Outer stator circular boundary
e5 = g.addArc(p1,p6,p7,0);

% Straight slot side parallel to the slot centerline
e6 = g.addSegment(p7,p8);

% Circular slot bottom
e7 = g.addArc(p1,p8,p3,0);

% Circular slot opening
e8 = g.addArc(p1,p7,p2,0);

%% Create geometry loops

% Stator iron region
l1 = g.addLoop(-e7,-e6,-e5,-e4,-e3,-e2);

% Stator coil arm region
l2 = g.addLoop(-e1,-e8,e6,e7);

%% Create geometry faces

g.addFace(name1,l1);
g.addFace(name2,l2);

%% Assign face colors

% Stator iron: gray
g.setFaceColor(name1,200,200,200);

% Stator coil arm: orange
g.setFaceColor(name2,255,137,39);

%% Visualization for debugging

if debugMode

    g.showSketch;
    g.showFaces;

end

end