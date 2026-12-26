% EMDLAB: Electrical Machines Design Laboratory
% Stator tooth and coil geometry template for outer-rotor machines
% Constant tooth width with an open slot and circular slot bottom
%
% This function creates a half-slot geometry consisting of:
%   1. Stator iron region
%   2. Stator coil arm region
%
% The tooth sides are parallel to the tooth centerline, resulting
% in a constant tooth width. The slot bottom is a circular arc
% concentric with the stator.
%
% The slot is fully open at the outer stator diameter.
% The stator slot width decreases toward the stator yoke.
%
% INPUTS:
%   g       : EMDLAB geometry database
%   ID      : Inner stator diameter
%   OD      : Outer stator diameter
%   Nslots  : Number of stator slots
%   dslot   : Radial slot depth
%   wtooth  : Stator tooth width
%   name1   : Name of stator iron face
%   name2   : Name of stator coil arm face
%
% GEOMETRICAL RELATIONS:
%   Slot pitch angle       = 2*pi/Nslots
%   Slot root radius       = OD/2-dslot
%   Stator yoke thickness  = (OD-ID)/2-dslot
%   Tooth angle at tip     = 2*asin(wtooth/OD)
%   Tooth angle at root    = 2*asin(wtooth/(OD-2*dslot))
%
%   Maximum allowable tooth width:
%
%       wtooth_max = (OD-2*dslot)*sin(pi/Nslots)
%
% All length parameters must have consistent units.
% All geometry loops are created in the counterclockwise direction.
%
% EXAMPLE:
%   g = emdlab_g2d_db;
%   emdlab_g2d_lib_tc16(g,80,120,24,12,7,...
%                       'stator','sca');
%
% DEBUG:
%   emdlab_g2d_lib_tc16

function emdlab_g2d_lib_tc16(g,ID,OD,Nslots,dslot,wtooth,...
                             name1,name2)

%% Default arguments for debugging

debugMode = nargin == 0;

if debugMode

    g      = emdlab_g2d_db;
    ID     = 80;
    OD     = 120;
    Nslots = 24;
    dslot  = 12;
    wtooth = 7;

    name1 = 'stator';
    name2 = 'sca';

elseif nargin ~= 8

    error('EMDLAB:tc16:InvalidInputCount', ...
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
validateattributes(wtooth,{'numeric'},attrs,mfilename,'wtooth',6);

% Validate face names
validateattributes(name1,{'char'}, ...
    {'row','nonempty'},mfilename,'name1',7);

validateattributes(name2,{'char'}, ...
    {'row','nonempty'},mfilename,'name2',8);

% Check for empty or whitespace-only face names
faceNames = {name1,name2};

if any(cellfun(@(s) isempty(strtrim(s)),faceNames))
    error('EMDLAB:tc16:InvalidFaceName', ...
        'Face names must not contain only whitespace.');
end

% Face names must be distinct
if strcmp(name1,name2)
    error('EMDLAB:tc16:DuplicateFaceNames', ...
        'The stator iron and coil arm face names must be distinct.');
end

%% Convert numerical inputs to double precision

ID     = double(ID);
OD     = double(OD);
Nslots = double(Nslots);
dslot  = double(dslot);
wtooth = double(wtooth);

%% Fundamental geometrical dimensions

% Inner stator radius
Ri = ID/2;

% Outer stator radius
Ro = OD/2;

% Slot root radius
Rs = Ro-dslot;

% Stator yoke thickness
hy = Rs-Ri;

% Half-tooth width
yt = wtooth/2;

% Stator slot pitch angle
alpha_s = 2*pi/Nslots;

% Half-slot pitch angle
alpha_h = alpha_s/2;

% Geometrical tolerance
tol = max(g.gtol,100*eps(Ro));

%% Basic geometry feasibility checks

% Check stator diameters
if Ro <= Ri
    error('EMDLAB:tc16:InvalidDiameters', ...
        'OD must be greater than ID.');
end

% Check minimum geometrical dimensions
if min([Ri,dslot,yt]) <= tol
    error('EMDLAB:tc16:InvalidDimensions', ...
        'Geometrical dimensions must exceed the geometrical tolerance.');
end

% Check stator yoke thickness
if hy <= tol
    error('EMDLAB:tc16:InvalidYokeThickness', ...
        'Slot depth must be smaller than the stator radial thickness.');
end

% Maximum available tooth width at the slot root radius
%
% The tooth root must remain inside the half-slot pitch.
%
% Therefore:
%
%   asin(wtooth/(2*Rs)) < alpha_h
%
% Consequently:
%
%   wtooth < 2*Rs*sin(alpha_h)

wtooth_max = 2*Rs*sin(alpha_h);

if wtooth >= wtooth_max
    error('EMDLAB:tc16:InvalidToothWidth', ...
        'Tooth width must be smaller than %.6g.',wtooth_max);
end

%% Angular dimensions and unit vectors

% Stator tooth angle at the tooth tip
gamma_stt = 2*asin(yt/Ro);

% Stator tooth angle at the tooth root
gamma_str = 2*asin(yt/Rs);

% Stator slot angle at the tooth tip
gamma_sst = alpha_s-gamma_stt;

% Stator slot angle at the tooth root
gamma_ssr = alpha_s-gamma_str;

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

%% Calculate stator slot widths

% Slot width at the outer stator radius
ws_tip = 2*Ro*sin(theta_tip);

% Slot width at the slot root radius
ws_root = 2*Rs*sin(theta_root);

% Minimum stator slot width
ws_min = min(ws_tip,ws_root);

%% Additional geometry feasibility checks

% Check angular position of the slot opening
if theta_tip <= 0 || theta_tip >= alpha_h
    error('EMDLAB:tc16:InvalidSlotOpeningAngle', ...
        'The slot opening is outside the half-slot geometry.');
end

% Check angular position of the slot root
if theta_root <= 0 || theta_root >= alpha_h
    error('EMDLAB:tc16:InvalidSlotRootAngle', ...
        'The slot root is outside the half-slot geometry.');
end

% Check minimum stator slot width
if ws_min <= 2*tol
    error('EMDLAB:tc16:InvalidSlotWidth', ...
        'The specified tooth width produces an invalid slot width.');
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

% The tooth side is parallel to the tooth centerline.
% Its reference line is defined by:
%
%   dot(nt,p) = -wtooth/2
%
% Any point on the tooth side can be expressed as:
%
%   p = t*ut-yt*nt
%
% Since ut and nt are perpendicular unit vectors:
%
%   dot(p,p) = t^2+yt^2
%
% For a point located at radius R:
%
%   t^2+yt^2 = R^2
%
% Therefore:
%
%   t = sqrt(R^2-yt^2)
%
% Consequently:
%
%   p = sqrt(R^2-yt^2)*ut-yt*nt

% Projection of point p7 along the tooth centerline
t7 = sqrt(Ro^2-yt^2);

% Projection of point p8 along the tooth centerline
t8 = sqrt(Rs^2-yt^2);

% Intersection of the tooth side and outer stator circle
p7 = t7*ut-yt*nt;

% Intersection of the tooth side and slot root circle
p8 = t8*ut-yt*nt;

%% Check slot and tooth dimensions

% Length of the straight tooth side
L78 = dot(p7-p8,ut);

% Check available straight tooth side length
if L78 <= tol
    error('EMDLAB:tc16:InvalidToothSideLength', ...
        'The available straight tooth side length is too small.');
end

% Check available slot width at the outer stator radius
if p7(2) <= tol
    error('EMDLAB:tc16:InvalidSlotOpeningWidth', ...
        'Insufficient slot width at the outer stator radius.');
end

% Check available slot width at the slot root radius
if p8(2) <= tol
    error('EMDLAB:tc16:InvalidSlotRootWidth', ...
        'Insufficient slot width at the slot root radius.');
end

% Calculate tooth width at the outer stator radius
wt_tip = -2*dot(nt,p7);

% Calculate tooth width at the slot root radius
wt_root = -2*dot(nt,p8);

% Check the constant tooth width condition
if abs(wt_tip-wtooth) > tol || abs(wt_root-wtooth) > tol
    error('EMDLAB:tc16:InconsistentToothWidth', ...
        'The calculated tooth width is inconsistent.');
end

% Check parallelism between tooth side and tooth centerline
if abs(dot(p7-p8,nt)) > tol
    error('EMDLAB:tc16:InvalidToothSideDirection', ...
        'The tooth side must be parallel to the tooth centerline.');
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
    error('EMDLAB:tc16:InvalidCoordinates', ...
        'The calculated geometrical coordinates must be finite.');
end

% Check for coincident or nearly coincident points
for i = 1:size(P,1)-1

    distances = vecnorm(P(i+1:end,:)-P(i,:),2,2);

    if any(distances <= tol)
        error('EMDLAB:tc16:CoincidentPoints', ...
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

% Straight tooth side parallel to the tooth centerline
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