% EMDLAB: Electrical Machines Design Laboratory
% Stator tooth and coil geometry template for inner-rotor machines
% Constant tooth width with a rounded slot bottom
%
% This function creates a half-slot geometry consisting of:
%   1. Stator iron region
%   2. Stator coil arm region
%   3. Stator air pocket region
%
% The tooth sides are parallel to the tooth centerline, resulting
% in a constant tooth width. The slot bottom is a circular arc
% tangent to the tooth side, with its center located on the
% slot centerline.
%
% The interface between the coil arm and air pocket is a
% circular arc concentric with the stator.
%
% INPUTS:
%   g       : EMDLAB geometry database
%   ID      : Inner stator diameter
%   OD      : Outer stator diameter
%   Ns      : Number of stator slots
%   wst     : Stator tooth width
%   dss     : Radial slot depth measured along the slot centerline
%   bs0     : Slot opening width at the inner stator diameter
%   hs0     : Radial slot opening height
%   tta     : Tooth tip angle in degrees
%   name1   : Name of stator iron face
%   name2   : Name of stator coil arm face
%   name3   : Name of stator air pocket face
%
% GEOMETRICAL RELATIONS:
%   Slot pitch angle       = 2*pi/Ns
%   Slot opening angle     = 2*asin(bs0/ID)
%   Slot bottom radius     = ID/2+dss along the slot centerline
%   Slot opening radius    = ID/2+hs0 at the opening root
%   Minimum yoke thickness = (OD-ID)/2-dss
%
%   Radius of the rounded slot bottom:
%
%       r = (Rs*sin(pi/Ns)-wst/2)/(1+sin(pi/Ns))
%
%   where Rs = ID/2+dss.
%
% The slot opening is located at the inner stator diameter.
% All length parameters must have consistent units.
% All geometry loops are created in the counterclockwise direction.
%
% EXAMPLE:
%   g = emdlab_g2d_db;
%   emdlab_g2d_lib_tc3(g,80,125,36,3,12,2.4,0.5,20,...
%                      'stator','sca','sap');
%
% DEBUG:
%   emdlab_g2d_lib_tc3

function emdlab_g2d_lib_tc3(g,ID,OD,Ns,wst,dss,bs0,hs0,tta,...
                            name1,name2,name3)

%% Default arguments for debugging

debugMode = nargin == 0;

if debugMode

    g    = emdlab_g2d_db;
    ID   = 80;
    OD   = 125;
    Ns   = 36;
    wst  = 3;
    dss  = 12;
    bs0  = 2.4;
    hs0  = 0.5;
    tta  = 20;

    name1 = 'stator';
    name2 = 'sca';
    name3 = 'sap';

elseif nargin ~= 12

    error('EMDLAB:tc3:InvalidInputCount', ...
        'The function requires either zero or twelve arguments.');

end

%% Input validation

validateattributes(g,{'emdlab_g2d_db'},{'scalar'}, ...
    mfilename,'g',1);

% Common attributes for geometrical dimensions
attrs = {'real','scalar','finite','positive'};

validateattributes(ID,{'numeric'},attrs,mfilename,'ID',2);
validateattributes(OD,{'numeric'},attrs,mfilename,'OD',3);

validateattributes(Ns,{'numeric'}, ...
    {'real','scalar','finite','integer','>=',3}, ...
    mfilename,'Ns',4);

validateattributes(wst,{'numeric'},attrs,mfilename,'wst',5);
validateattributes(dss,{'numeric'},attrs,mfilename,'dss',6);
validateattributes(bs0,{'numeric'},attrs,mfilename,'bs0',7);
validateattributes(hs0,{'numeric'},attrs,mfilename,'hs0',8);

validateattributes(tta,{'numeric'}, ...
    {'real','scalar','finite','>',0,'<',90}, ...
    mfilename,'tta',9);

% Validate face names
validateattributes(name1,{'char'}, ...
    {'row','nonempty'},mfilename,'name1',10);

validateattributes(name2,{'char'}, ...
    {'row','nonempty'},mfilename,'name2',11);

validateattributes(name3,{'char'}, ...
    {'row','nonempty'},mfilename,'name3',12);

% Check for empty or whitespace-only face names
faceNames = {name1,name2,name3};

if any(cellfun(@(s) isempty(strtrim(s)),faceNames))
    error('EMDLAB:tc3:InvalidFaceName', ...
        'Face names must not contain only whitespace.');
end

% Face names must be distinct
if numel(unique(faceNames)) ~= 3
    error('EMDLAB:tc3:DuplicateFaceNames', ...
        'The three face names must be distinct.');
end

%% Convert numerical inputs to double precision

ID  = double(ID);
OD  = double(OD);
Ns  = double(Ns);
wst = double(wst);
dss = double(dss);
bs0 = double(bs0);
hs0 = double(hs0);
tta = double(tta);

%% Fundamental geometrical dimensions

% Inner stator radius
Ri = ID/2;

% Outer stator radius
Ro = OD/2;

% Slot bottom radius along the slot centerline
Rs = Ri+dss;

% Slot opening root radius
Rso = Ri+hs0;

% Minimum stator yoke thickness
hy = Ro-Rs;

% Stator slot pitch angle
alpha_s = 2*pi/Ns;

% Half-slot pitch angle
alpha_h = alpha_s/2;

% Tooth tip angle in radians
tta = deg2rad(tta);

% Geometrical tolerance
tol = max(g.gtol,100*eps(Ro));

%% Basic geometry feasibility checks

% Check stator diameters
if Ro <= Ri
    error('EMDLAB:tc3:InvalidDiameters', ...
        'OD must be greater than ID.');
end

% Check minimum geometrical dimensions
if min([Ri,wst/2,dss,bs0/2,hs0]) <= tol
    error('EMDLAB:tc3:InvalidDimensions', ...
        'Geometrical dimensions must exceed the geometrical tolerance.');
end

% Check stator yoke thickness
if hy <= tol
    error('EMDLAB:tc3:InvalidYokeThickness', ...
        'Slot depth must be smaller than the stator radial thickness.');
end

% Check slot opening height
if Rs-Rso <= tol
    error('EMDLAB:tc3:InvalidSlotOpeningHeight', ...
        'Slot opening height must be smaller than the slot depth.');
end

% Maximum available slot opening width
bs0_max = 2*Ri*sin(alpha_h);

if bs0 >= bs0_max
    error('EMDLAB:tc3:InvalidSlotOpeningWidth', ...
        'Slot opening width must be smaller than %.6g.',bs0_max);
end

% Maximum available tooth width for a positive slot bottom radius
wst_max = 2*Rs*sin(alpha_h);

if wst >= wst_max
    error('EMDLAB:tc3:InvalidToothWidth', ...
        'Stator tooth width must be smaller than %.6g.',wst_max);
end

%% Angular dimensions and unit vectors

% Stator slot opening angle
gamma_so = 2*asin(bs0/(2*Ri));

% Half of the slot opening angle
theta1 = gamma_so/2;

% Unit vector along the slot centerline
us = [1,0];

% Unit vector along the slot opening boundary
ur = [cos(theta1),sin(theta1)];

% Unit vector along the tooth centerline
ut = [cos(alpha_h),sin(alpha_h)];

% Unit normal vector of the tooth centerline
nt = [-sin(alpha_h),cos(alpha_h)];

%% Calculate points p1 and p2

% Point at the inner stator radius on the slot opening boundary
p1 = Ri*ur;

% Point at the slot opening root radius
p2 = Rso*ur;

%% Analytical calculation of point p3

% Angular direction of the tooth tip surface
theta23 = theta1+pi/2-tta;

% Unit vector from p2 toward p3
u23 = [cos(theta23),sin(theta23)];

% The tooth side reference line is defined by:
%
%   dot(nt,p) = -wst/2
%
% The tooth tip surface is defined by:
%
%   p3 = p2+t23*u23
%
% Therefore:
%
%   t23 = (-wst/2-dot(nt,p2))/dot(nt,u23)

den = dot(nt,u23);

% Check for parallel or nearly parallel lines
if abs(den) <= 1e-12
    error('EMDLAB:tc3:ParallelLines', ...
        'The tooth tip and tooth side lines are nearly parallel.');
end

% Distance from p2 to p3
t23 = (-wst/2-dot(nt,p2))/den;

% Check intersection direction
if ~isfinite(t23) || t23 <= tol
    error('EMDLAB:tc3:InvalidToothTip', ...
        'The tooth tip intersection must be ahead of point p2.');
end

% Intersection of the tooth tip and tooth side
p3 = p2+t23*u23;

% Radial and angular positions of point p3
R3     = hypot(p3(1),p3(2));
theta3 = atan2(p3(2),p3(1));

%% Analytical calculation of the rounded slot bottom radius

% The center of the rounded slot bottom is located on the
% slot centerline.
%
% The coordinates of the arc center are:
%
%   p11 = [Rs-r,0]
%
% The tooth side reference line is defined by:
%
%   dot(nt,p) = -wst/2
%
% To obtain a circular arc tangent to the tooth side, the
% perpendicular distance from p11 to the tooth side must
% be equal to the arc radius r.
%
% Therefore:
%
%   r = (Rs-r)*sin(alpha_h)-wst/2
%
% Rearranging gives:
%
%   r*(1+sin(alpha_h)) = Rs*sin(alpha_h)-wst/2
%
% Consequently:
%
%   r = (Rs*sin(alpha_h)-wst/2)/(1+sin(alpha_h))

% Radius of the rounded slot bottom
r = (Rs*sin(alpha_h)-wst/2)/(1+sin(alpha_h));

% Check calculated arc radius
if ~isfinite(r) || r <= tol
    error('EMDLAB:tc3:InvalidSlotBottomRadius', ...
        'The radius of the rounded slot bottom must be positive.');
end

%% Analytical calculation of points p4, p5 and p11

% Point at the slot bottom on the slot centerline
p5 = Rs*us;

% Center of the rounded slot bottom
p11 = (Rs-r)*us;

% The radius connecting the arc center to the tangency
% point must be perpendicular to the tooth side.
%
% Therefore:
%
%   p4 = p11+r*nt

% Tangency point between the tooth side and slot bottom
p4 = p11+r*nt;

% Radial and angular positions of point p4
R4     = hypot(p4(1),p4(2));
theta4 = atan2(p4(2),p4(1));

%% Additional geometry feasibility checks

% Point p3 must be outside the slot opening root radius
if R3-Rso <= tol
    error('EMDLAB:tc3:InvalidPointP3', ...
        'Point p3 must be outside the slot opening root radius.');
end

% Point p3 must be inside the slot bottom radius
if Rs-R3 <= tol
    error('EMDLAB:tc3:InvalidSlotDepth', ...
        'The tooth tip extends beyond the available slot depth.');
end

% Check angular position of the tooth tip
if theta3 <= 0 || theta3 >= alpha_h
    error('EMDLAB:tc3:InvalidToothTipAngle', ...
        'Point p3 is outside the half-slot geometry.');
end

% Check angular position of the tangency point
if theta4 <= 0 || theta4 >= alpha_h
    error('EMDLAB:tc3:InvalidTangencyPoint', ...
        'The tangency point is outside the half-slot geometry.');
end

% Check radial position of the tangency point
if R4-Ri <= tol || Ro-R4 <= tol
    error('EMDLAB:tc3:InvalidTangencyRadius', ...
        'Point p4 must lie between the stator radii.');
end

% Calculate the available straight tooth side length
% The vector from p3 to p4 must follow the tooth centerline.
L34 = dot(p4-p3,ut);

% Check tooth side length
if L34 <= tol
    error('EMDLAB:tc3:InvalidToothSideLength', ...
        ['Insufficient straight tooth side length. Increase ', ...
         'the slot depth or modify the tooth tip geometry.']);
end

% Check radial clearance between the circular coil interface
% and the rounded slot bottom
if R4-R3 <= tol
    error('EMDLAB:tc3:InvalidCoilClearance', ...
        'The rounded slot bottom intersects the coil interface.');
end

% Check available coil width at both ends of the tooth side
if p3(2) <= tol || p4(2) <= tol
    error('EMDLAB:tc3:InvalidCoilWidth', ...
        'The available coil region is too narrow.');
end

%% Check slot bottom tangency

% The radius vector from p11 to p4 must be perpendicular
% to the tooth side direction.

tangencyError = abs(dot(p4-p11,ut));

if tangencyError > tol
    error('EMDLAB:tc3:InvalidTangency', ...
        'The slot bottom arc is not tangent to the tooth side.');
end

% Check consistency of the calculated arc radius
if abs(norm(p4-p11)-r) > tol || abs(norm(p5-p11)-r) > tol
    error('EMDLAB:tc3:InconsistentArcRadius', ...
        'The calculated slot bottom arc radius is inconsistent.');
end

%% Calculate remaining geometrical points

% Point at the outer stator radius on the slot centerline
p6 = Ro*us;

% Point at the outer stator radius on the tooth centerline
p7 = Ro*ut;

% Point at the inner stator radius on the tooth centerline
p8 = Ri*ut;

% Point at the inner stator radius on the slot centerline
p9 = Ri*us;

% Point separating the coil arm and air pocket regions
p10 = R3*us;

%% Check coil and air pocket dimensions

% Radial coil depth along the slot centerline
dc = Rs-R3;

if dc <= tol
    error('EMDLAB:tc3:InvalidCoilDepth', ...
        'The available radial coil depth is too small.');
end

% Radial air pocket depth along the slot centerline
dap = R3-Ri;

if dap <= tol
    error('EMDLAB:tc3:InvalidAirPocketDepth', ...
        'The available air pocket depth is too small.');
end

%% Check distances between geometrical points

% Assemble boundary point coordinates
P = [p1;
     p2;
     p3;
     p4;
     p5;
     p6;
     p7;
     p8;
     p9;
     p10];

% Check for invalid coordinates
if any(~isfinite(P(:))) || any(~isfinite(p11))
    error('EMDLAB:tc3:InvalidCoordinates', ...
        'The calculated geometrical coordinates must be finite.');
end

% Check for coincident or nearly coincident boundary points
for i = 1:size(P,1)-1

    distances = vecnorm(P(i+1:end,:)-P(i,:),2,2);

    if any(distances <= tol)
        error('EMDLAB:tc3:CoincidentPoints', ...
            'The specified geometry contains nearly coincident points.');
    end

end

%% Add points to EMDLAB geometry database

% Origin used as the center of concentric circular arcs
o = g.addPoint(0,0);

% Geometrical points
p1  = g.addPoint(p1);
p2  = g.addPoint(p2);
p3  = g.addPoint(p3);
p4  = g.addPoint(p4);
p5  = g.addPoint(p5);
p6  = g.addPoint(p6);
p7  = g.addPoint(p7);
p8  = g.addPoint(p8);
p9  = g.addPoint(p9);
p10 = g.addPoint(p10);

% Center of the rounded slot bottom
p11 = g.addPoint(p11);

%% Create geometry edges

% Slot opening boundary
e1 = g.addSegment(p1,p2);

% Tooth tip boundary
e2 = g.addSegment(p2,p3);

% Straight tooth side boundary
e3 = g.addSegment(p3,p4);

% Rounded slot bottom tangent to the tooth side
e4 = g.addArc(p11,p4,p5,0);

% Stator yoke boundary on the slot centerline
e5 = g.addSegment(p5,p6);

% Outer stator circular boundary
e6 = g.addArc(o,p6,p7,1);

% Tooth centerline
e7 = g.addSegment(p7,p8);

% Inner stator circular boundary
e8 = g.addArc(o,p8,p1,0);

% Air pocket boundary on the slot centerline
e9 = g.addSegment(p9,p10);

% Coil arm boundary on the slot centerline
e10 = g.addSegment(p10,p5);

% Inner air pocket circular boundary
e11 = g.addArc(o,p9,p1,1);

% Circular interface between the coil arm and air pocket
e12 = g.addArc(o,p10,p3,1);

%% Create geometry loops

% Stator iron region
l1 = g.addLoop(e1,e2,e3,e4,e5,e6,e7,e8);

% Stator coil arm region
l2 = g.addLoop(e10,-e4,-e3,-e12);

% Stator air pocket region
l3 = g.addLoop(e9,e12,-e2,-e1,-e11);

%% Create geometry faces

g.addFace(name1,l1);
g.addFace(name2,l2);
g.addFace(name3,l3);

%% Assign face colors

% Stator iron: gray
g.setFaceColor(name1,200,200,200);

% Stator coil arm: orange
g.setFaceColor(name2,255,137,39);

% Stator air pocket: cyan
g.setFaceColor(name3,0,255,255);

%% Visualization for debugging

if debugMode

    g.showSketch;
    g.showFaces;

end

end