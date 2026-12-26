% EMDLAB: Electrical Machines Design Laboratory
% Stator tooth and coil geometry template
%
% This function creates a half-slot geometry consisting of:
%   1. Stator iron region
%   2. Stator coil arm region
%   3. Stator air pocket region
%
% INPUTS:
%   g       : EMDLAB geometry database
%   ISD     : Inner stator diameter
%   OSD     : Outer stator diameter
%   Ns      : Number of stator slots
%   wst     : Stator tooth width
%   dss     : Slot radial depth
%   bs0     : Slot opening width
%   hs0     : Slot opening height
%   tta     : Tooth tip angle in degrees
%   name1   : Name of stator iron face
%   name2   : Name of stator coil arm face
%   name3   : Name of stator air pocket face
%
% All length parameters must have consistent units.
%
% EXAMPLE:
%   g = emdlab_g2d_db;
%   emdlab_g2d_lib_tc1(g,80,125,18,6,12,5,1,20,...
%                      'stator','sca','sap');
%
% DEBUG:
%   emdlab_g2d_lib_tc1

function emdlab_g2d_lib_tc1(g,ISD,OSD,Ns,wst,dss,bs0,hs0,tta,...
                            name1,name2,name3)

%% Default arguments for debugging

debugMode = nargin == 0;

if debugMode

    g    = emdlab_g2d_db;
    ISD  = 80;
    OSD  = 125;
    Ns   = 18;
    wst  = 6;
    dss  = 12;
    bs0  = 5;
    hs0  = 1;
    tta  = 20;

    name1 = 'stator';
    name2 = 'sca';
    name3 = 'sap';

elseif nargin ~= 12

    error('EMDLAB:tc1:InvalidInputCount', ...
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
    {'real','scalar','finite','integer','>=',2}, ...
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
    error('EMDLAB:tc1:InvalidFaceName', ...
        'Face names must not contain only whitespace.');
end

% Face names must be distinct
if numel(unique(faceNames)) ~= 3
    error('EMDLAB:tc1:DuplicateFaceNames', ...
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

% Slot root radius
Rs = Ri+dss;

% Slot opening root radius
Rso = Ri+hs0;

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
    error('EMDLAB:tc1:InvalidDiameters', ...
        'OSD must be greater than ISD.');
end

% Check stator yoke thickness
if Ro-Rs <= tol
    error('EMDLAB:tc1:InvalidYokeThickness', ...
        'Slot depth must be smaller than the stator radial thickness.');
end

% Check slot opening height
if hs0 <= tol || Rs-Rso <= tol
    error('EMDLAB:tc1:InvalidSlotOpeningHeight', ...
        'Slot opening height must be positive and smaller than dss.');
end

% Maximum available slot opening width
bs0_max = 2*Ri*sin(alpha_h);

if bs0 >= bs0_max
    error('EMDLAB:tc1:InvalidSlotOpeningWidth', ...
        'Slot opening width must be smaller than %.6g.',bs0_max);
end

% Maximum available tooth width at the slot root
wst_max = 2*Rs*sin(alpha_h);

if wst >= wst_max
    error('EMDLAB:tc1:InvalidToothWidth', ...
        'Stator tooth width must be smaller than %.6g.',wst_max);
end

%% Angular dimensions

% Half of the slot opening angle
theta1 = asin(bs0/(2*Ri));

% Angular position of point p4
theta4 = alpha_h-asin(wst/(2*Rs));

%% Calculate points p1 and p2

% Unit vector along the slot opening boundary
ur = [cos(theta1),sin(theta1)];

% Point at the inner stator radius
p1 = Ri*ur;

% Point at the slot opening root radius
p2 = Rso*ur;

%% Analytical calculation of point p3

% Angular direction of the tooth tip surface
theta23 = theta1+pi/2-tta;

% Unit vector from p2 toward p3
u23 = [cos(theta23),sin(theta23)];

% Unit vector along the tooth centerline
ut = [cos(alpha_h),sin(alpha_h)];

% Unit normal vector of the tooth centerline
nt = [-ut(2),ut(1)];

% The tooth side reference line is defined by:
%
%   dot(nt,p) = -wst/2
%
% Point p3 is defined by:
%
%   p3 = p2+t*u23
%
% Therefore:
%
%   t = (-wst/2-dot(nt,p2))/dot(nt,u23)

den = dot(nt,u23);

% Check for parallel or nearly parallel lines
if abs(den) <= 1e-12
    error('EMDLAB:tc1:ParallelLines', ...
        'The tooth tip and tooth side lines are nearly parallel.');
end

% Distance from p2 to p3
t = (-wst/2-dot(nt,p2))/den;

% Check intersection direction
if ~isfinite(t) || t <= tol
    error('EMDLAB:tc1:InvalidToothTip', ...
        'The tooth tip intersection must be ahead of point p2.');
end

% Calculate the intersection point
p3 = p2+t*u23;

% Radial and angular positions of point p3
R3     = hypot(p3(1),p3(2));
theta3 = atan2(p3(2),p3(1));

%% Additional geometry feasibility checks

% Point p3 must be outside the slot opening root
if R3-Rso <= tol
    error('EMDLAB:tc1:InvalidPointP3', ...
        'Point p3 must be outside the slot opening root radius.');
end

% Point p3 must be inside the slot root radius
if Rs-R3 <= tol
    error('EMDLAB:tc1:InvalidSlotDepth', ...
        'The tooth tip extends beyond the available slot depth.');
end

% Angular position of p3 must be within the half-slot
if theta3 <= 0 || theta3 >= alpha_h
    error('EMDLAB:tc1:InvalidToothTipAngle', ...
        'Point p3 is outside the half-slot geometry.');
end

% Check available coil width
if R3*sin(theta3) <= tol || Rs*sin(theta4) <= tol
    error('EMDLAB:tc1:InvalidCoilWidth', ...
        'The available coil region is too narrow.');
end

%% Calculate remaining geometrical points

% Point at the intersection of tooth side and slot root
p4 = Rs*[cos(theta4),sin(theta4)];

% Point at the slot root on the slot centerline
p5 = [Rs,0];

% Point at the outer stator radius on the slot centerline
p6 = [Ro,0];

% Point at the outer stator radius on the tooth centerline
p7 = Ro*ut;

% Point at the inner stator radius on the tooth centerline
p8 = Ri*ut;

% Point at the inner stator radius on the slot centerline
p9 = [Ri,0];

% Point separating the coil and air pocket regions
p10 = [R3,0];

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

% Check for coincident or nearly coincident points
for i = 1:size(P,1)-1

    distances = vecnorm(P(i+1:end,:)-P(i,:),2,2);

    if any(distances <= tol)
        error('EMDLAB:tc1:CoincidentPoints', ...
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

% Stator iron boundary
e1 = g.addSegment(p1,p2);
e2 = g.addSegment(p2,p3);
e3 = g.addSegment(p3,p4);
e4 = g.addArc(o,p4,p5,0);
e5 = g.addSegment(p5,p6);
e6 = g.addArc(o,p6,p7,1);
e7 = g.addSegment(p7,p8);
e8 = g.addArc(o,p8,p1,0);

% Slot centerline
e9  = g.addSegment(p9,p10);
e10 = g.addSegment(p10,p5);

% Inner air pocket boundary
e11 = g.addArc(o,p9,p1,1);

% Interface between coil and air pocket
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