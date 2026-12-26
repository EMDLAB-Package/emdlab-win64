% EMDLAB: Electrical Machines Design Laboratory
% Stator tooth and coil geometry template for outer-rotor machines
% Constant tooth width with a straight slot bottom
%
% This function creates a half-slot geometry consisting of:
%   1. Stator iron region
%   2. Stator coil arm region
%   3. Stator air pocket region
%
% The tooth sides are parallel to the tooth centerline, resulting
% in a constant tooth width. The slot bottom and the interface
% between the coil arm and air pocket are straight lines
% perpendicular to the tooth centerline.
%
% INPUTS:
%   g       : EMDLAB geometry database
%   ISD     : Inner stator diameter
%   OSD     : Outer stator diameter
%   Ns      : Number of stator slots
%   wst     : Stator tooth width
%   dss     : Radial slot depth measured along the slot centerline
%   bs0     : Slot opening width at the outer stator diameter
%   hs0     : Radial slot opening height
%   tta     : Tooth tip angle in degrees
%   name1   : Name of stator iron face
%   name2   : Name of stator coil arm face
%   name3   : Name of stator air pocket face
%
% GEOMETRICAL RELATIONS:
%   Slot pitch angle    = 2*pi/Ns
%   Slot opening angle  = 2*asin(bs0/OSD)
%   Slot bottom radius  = OSD/2-dss along the slot centerline
%   Slot opening radius = OSD/2-hs0 at the opening root
%
% GEOMETRICAL CONSTRAINTS:
%   Minimum tooth tip angle in degrees:
%
%       tta_min = 180/Ns-asind(bs0/OSD)
%
%   The tooth tip angle must be greater than tta_min to prevent
%   overlapping tooth tip and coil interface boundaries.
%
% The minimum stator yoke thickness occurs at the intersection
% of the tooth side and the straight slot bottom.
%
% The slot opening is located at the outer stator diameter.
% All length parameters must have consistent units.
% All geometry loops are created in the counterclockwise direction.
%
% EXAMPLE:
%   g = emdlab_g2d_db;
%   emdlab_g2d_lib_tc18(g,92,140,12,13,16,5,2,20,...
%                       'stator','sca','sap');
%
% DEBUG:
%   emdlab_g2d_lib_tc18

function emdlab_g2d_lib_tc18(g,ISD,OSD,Ns,wst,dss,bs0,hs0,tta,...
                             name1,name2,name3)

%% Default arguments for debugging

debugMode = nargin == 0;

if debugMode

    g    = emdlab_g2d_db;
    ISD  = 92;
    OSD  = 140;
    Ns   = 12;
    wst  = 13;
    dss  = 16;
    bs0  = 5;
    hs0  = 2;
    tta  = 20;

    name1 = 'stator';
    name2 = 'sca';
    name3 = 'sap';

elseif nargin ~= 12

    error('EMDLAB:tc18:InvalidInputCount', ...
        'The function requires either zero or twelve arguments.');

end

%% Input validation

validateattributes(g,{'emdlab_g2d_db'},{'scalar'}, ...
    mfilename,'g',1);

% Common attributes for geometrical dimensions
attrs = {'real','scalar','finite','positive'};

validateattributes(ISD,{'numeric'},attrs,mfilename,'ISD',2);
validateattributes(OSD,{'numeric'},attrs,mfilename,'OSD',3);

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
    error('EMDLAB:tc18:InvalidFaceName', ...
        'Face names must not contain only whitespace.');
end

% Face names must be distinct
if numel(unique(faceNames)) ~= 3
    error('EMDLAB:tc18:DuplicateFaceNames', ...
        'The three face names must be distinct.');
end

%% Convert numerical inputs to double precision

ISD = double(ISD);
OSD = double(OSD);
Ns  = double(Ns);
wst = double(wst);
dss = double(dss);
bs0 = double(bs0);
hs0 = double(hs0);
tta = double(tta);

%% Fundamental geometrical dimensions

% Inner stator radius
Ri = ISD/2;

% Outer stator radius
Ro = OSD/2;

% Slot bottom radius along the slot centerline
Rs = Ro-dss;

% Slot opening root radius
Rso = Ro-hs0;

% Stator slot pitch angle
alpha_s = 2*pi/Ns;

% Half-slot pitch angle
alpha_h = alpha_s/2;

% Tooth tip angle in radians
tta = deg2rad(tta);

% Geometrical tolerance
tol = max(g.gtol,100*eps(Ro));

% Angular tolerance in radians
angleTol = 1e-10;

%% Basic geometry feasibility checks

% Check stator diameters
if Ro <= Ri
    error('EMDLAB:tc18:InvalidDiameters', ...
        'OSD must be greater than ISD.');
end

% Check minimum geometrical dimensions
if min([Ri,wst/2,dss,bs0/2,hs0]) <= tol
    error('EMDLAB:tc18:InvalidDimensions', ...
        'Geometrical dimensions must exceed the geometrical tolerance.');
end

% Check slot depth along the slot centerline
if Rs-Ri <= tol
    error('EMDLAB:tc18:InvalidSlotDepth', ...
        'Slot depth must be smaller than the stator radial thickness.');
end

% Check slot opening height
if Rso-Rs <= tol
    error('EMDLAB:tc18:InvalidSlotOpeningHeight', ...
        'Slot opening height must be smaller than the slot depth.');
end

% Maximum available slot opening width
bs0_max = 2*Ro*sin(alpha_h);

if bs0 >= bs0_max
    error('EMDLAB:tc18:InvalidSlotOpeningWidth', ...
        'Slot opening width must be smaller than %.6g.',bs0_max);
end

% Maximum available tooth width at the slot bottom
wst_max = 2*Rs*sin(alpha_h);

if wst >= wst_max
    error('EMDLAB:tc18:InvalidToothWidth', ...
        'Stator tooth width must be smaller than %.6g.',wst_max);
end

%% Angular dimensions and unit vectors

% Stator slot opening angle
gamma_so = 2*asin(bs0/(2*Ro));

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

%% Check minimum tooth tip angle

% The tooth tip surface must remain outside the interface
% between the coil arm and the air pocket.
%
% The angular direction of the tooth tip surface is:
%
%   theta23 = theta1+pi/2+tta
%
% The angular direction of the coil interface is:
%
%   theta_interface = alpha_h+pi/2
%
% To prevent overlapping boundaries:
%
%   theta23 > theta_interface
%
% Therefore:
%
%   tta > alpha_h-theta1

% Minimum allowable tooth tip angle
tta_min = alpha_h-theta1;

% Check minimum tooth tip angle
if tta <= tta_min+angleTol
    error('EMDLAB:tc18:InvalidToothTipAngle', ...
        ['The tooth tip angle must be greater than %.6f degrees ', ...
         'to prevent overlapping tooth tip and coil boundaries.'], ...
        rad2deg(tta_min));
end

%% Calculate points p1 and p2

% Point at the outer stator radius on the slot opening boundary
p1 = Ro*ur;

% Point at the slot opening root radius
p2 = Rso*ur;

%% Analytical calculation of point p3

% Angular direction of the tooth tip surface
theta23 = theta1+pi/2+tta;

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
    error('EMDLAB:tc18:ParallelLines', ...
        'The tooth tip and tooth side lines are nearly parallel.');
end

% Distance from p2 to p3
t23 = (-wst/2-dot(nt,p2))/den;

% Check intersection direction
if ~isfinite(t23) || t23 <= tol
    error('EMDLAB:tc18:InvalidToothTip', ...
        'The tooth tip intersection must be ahead of point p2.');
end

% Intersection of the tooth tip and tooth side
p3 = p2+t23*u23;

% Radial and angular positions of point p3
R3     = hypot(p3(1),p3(2));
theta3 = atan2(p3(2),p3(1));

%% Check tooth tip clearance

% The coil interface passes through p3 and is perpendicular
% to the tooth centerline.
%
% Its reference line is defined by:
%
%   dot(ut,p-p3) = 0
%
% Point p2 must remain on the outer side of this line.
%
% The signed perpendicular distance from p2 to the coil
% interface is therefore:
%
%   clearance = dot(ut,p2-p3)

clearance = dot(ut,p2-p3);

% Check the clearance between the tooth tip and coil interface
if clearance <= tol
    error('EMDLAB:tc18:InsufficientToothTipClearance', ...
        ['Insufficient clearance between the tooth tip and ', ...
         'the coil interface. Increase the tooth tip angle.']);
end

%% Analytical calculation of points p4 and p5

% Point at the slot bottom on the slot centerline
p5 = Rs*us;

% The slot bottom is perpendicular to the tooth centerline.
% Its parametric equation is:
%
%   p4 = p5+t54*nt
%
% Point p4 must also satisfy the tooth side equation:
%
%   dot(nt,p4) = -wst/2
%
% Since dot(nt,nt) = 1:
%
%   t54 = -wst/2-dot(nt,p5)

% Distance from p5 to p4
t54 = -wst/2-dot(nt,p5);

% Check available slot bottom width
if ~isfinite(t54) || t54 <= tol
    error('EMDLAB:tc18:InvalidSlotBottom', ...
        'The available slot bottom width is too small.');
end

% Intersection of the tooth side and slot bottom
p4 = p5+t54*nt;

% Radial and angular positions of point p4
R4     = hypot(p4(1),p4(2));
theta4 = atan2(p4(2),p4(1));

%% Calculate remaining stator points

% Point at the inner stator radius on the slot centerline
p6 = Ri*us;

% Point at the inner stator radius on the tooth centerline
p7 = Ri*ut;

% Point at the outer stator radius on the tooth centerline
p8 = Ro*ut;

% Point at the outer stator radius on the slot centerline
p9 = Ro*us;

%% Analytical calculation of point p10

% The interface between the coil arm and air pocket is
% perpendicular to the tooth centerline.
%
% Its parametric equation is:
%
%   p10 = p3+t310*nt
%
% Point p10 lies on the slot centerline. Therefore:
%
%   p10(2) = 0
%
% Consequently:
%
%   t310 = -p3(2)/nt(2)

% Check for parallel or nearly parallel lines
if abs(nt(2)) <= 1e-12
    error('EMDLAB:tc18:InvalidSlotPitch', ...
        'The coil interface is parallel to the slot centerline.');
end

% Signed distance from p3 to p10
t310 = -p3(2)/nt(2);

% Intersection of the coil interface and slot centerline
p10 = p3+t310*nt;

% Remove numerical roundoff along the slot centerline
p10(2) = 0;

%% Additional geometry feasibility checks

% Check radial position of the tooth tip
if R3-Ri <= tol || Ro-R3 <= tol
    error('EMDLAB:tc18:InvalidPointP3', ...
        'Point p3 must lie between the stator radii.');
end

% Check angular position of the tooth tip
if theta3 <= 0 || theta3 >= alpha_h
    error('EMDLAB:tc18:InvalidPointP3Angle', ...
        'Point p3 is outside the half-slot geometry.');
end

% Check angular position of the slot bottom
if theta4 <= 0 || theta4 >= alpha_h
    error('EMDLAB:tc18:InvalidSlotBottomAngle', ...
        'Point p4 is outside the half-slot geometry.');
end

% Minimum stator yoke thickness
hy = R4-Ri;

% Check minimum stator yoke thickness
if hy <= tol
    error('EMDLAB:tc18:InvalidYokeThickness', ...
        'The slot bottom intersects the inner stator boundary.');
end

% Calculate the available tooth side length
% The vector from p4 to p3 must follow the tooth centerline.
L43 = dot(p3-p4,ut);

if L43 <= tol
    error('EMDLAB:tc18:InvalidToothSideLength', ...
        'The tooth tip extends beyond the available slot depth.');
end

% Check the air pocket depth along the slot centerline
if Ro-p10(1) <= tol
    error('EMDLAB:tc18:InvalidAirPocketDepth', ...
        'Insufficient air pocket depth along the slot centerline.');
end

% Check the coil depth along the slot centerline
if p10(1)-Rs <= tol
    error('EMDLAB:tc18:InvalidCoilDepth', ...
        'Insufficient coil depth along the slot centerline.');
end

% Check available coil width at both ends
if p3(2) <= tol || p4(2) <= tol
    error('EMDLAB:tc18:InvalidCoilWidth', ...
        'The available coil region is too narrow.');
end

% Check the length of the coil and air pocket interface
L310 = norm(p3-p10);

if L310 <= tol
    error('EMDLAB:tc18:InvalidCoilInterface', ...
        'The coil and air pocket interface is too short.');
end

%% Check distances between geometrical points

% Assemble point coordinates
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
if any(~isfinite(P(:)))
    error('EMDLAB:tc18:InvalidCoordinates', ...
        'The calculated geometrical coordinates must be finite.');
end

% Check for coincident or nearly coincident points
for i = 1:size(P,1)-1

    distances = vecnorm(P(i+1:end,:)-P(i,:),2,2);

    if any(distances <= tol)
        error('EMDLAB:tc18:CoincidentPoints', ...
            'The specified geometry contains nearly coincident points.');
    end

end

%% Add points to EMDLAB geometry database

% Origin used as the center of circular arcs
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

%% Create geometry edges

% Slot opening boundary
e1 = g.addSegment(p1,p2);

% Tooth tip boundary
e2 = g.addSegment(p2,p3);

% Tooth side boundary
e3 = g.addSegment(p3,p4);

% Straight slot bottom
e4 = g.addSegment(p4,p5);

% Stator yoke boundary on the slot centerline
e5 = g.addSegment(p5,p6);

% Inner stator circular boundary
e6 = g.addArc(o,p6,p7,1);

% Tooth centerline
e7 = g.addSegment(p7,p8);

% Outer stator circular boundary
e8 = g.addArc(o,p8,p1,0);

% Air pocket boundary on the slot centerline
e9 = g.addSegment(p9,p10);

% Coil arm boundary on the slot centerline
e10 = g.addSegment(p10,p5);

% Outer air pocket circular boundary
e11 = g.addArc(o,p9,p1,1);

% Straight interface between the coil arm and air pocket
e12 = g.addSegment(p10,p3);

%% Create geometry loops

% Stator iron region
l1 = g.addLoop(-e8,-e7,-e6,-e5,-e4,-e3,-e2,-e1);

% Stator coil arm region
l2 = g.addLoop(-e10,e12,e3,e4);

% Stator air pocket region
l3 = g.addLoop(-e9,e11,e1,e2,-e12);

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