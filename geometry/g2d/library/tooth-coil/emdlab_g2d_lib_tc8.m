% EMDLAB: Electrical Machines Design Laboratory
% Stator tooth and coil geometry template for outer-rotor machines
% Constant slot width with a semicircular slot bottom
%
% This function creates a half-slot geometry consisting of:
%   1. Stator iron region
%   2. Stator coil arm region
%   3. Stator air pocket region
%
% The slot sides are parallel to the slot centerline, resulting
% in a constant slot width. The slot bottom is semicircular
% and tangent to both straight slot sides.
%
% The interface between the coil arm and air pocket is a
% straight line perpendicular to the slot centerline.
%
% The slot opening sides are parallel to the slot centerline.
% The stator tooth width decreases along the straight slot
% sides toward the stator yoke.
%
% INPUTS:
%   g       : EMDLAB geometry database
%   ID      : Inner stator diameter
%   OD      : Outer stator diameter
%   Nslots  : Number of stator slots
%   wslot   : Stator slot width
%   dslot   : Radial slot depth measured along the slot centerline
%   bs0     : Slot opening width at the outer stator diameter
%   hs0     : Slot opening height measured parallel to the
%             slot centerline
%   tta     : Tooth tip angle in degrees
%   name1   : Name of stator iron face
%   name2   : Name of stator coil arm face
%   name3   : Name of stator air pocket face
%
% GEOMETRICAL RELATIONS:
%   Slot pitch angle       = 2*pi/Nslots
%   Slot opening angle     = 2*asin(bs0/OD)
%   Slot bottom radius     = OD/2-dslot along the slot centerline
%   Rounded slot radius    = wslot/2
%   Minimum yoke thickness = (OD-ID)/2-dslot
%
%   Center of the semicircular slot bottom:
%
%       xc = OD/2-dslot+wslot/2
%       yc = 0
%
% The slot opening is located at the outer stator diameter.
% All length parameters must have consistent units.
% All geometry loops are created in the counterclockwise direction.
%
% EXAMPLE:
%   g = emdlab_g2d_db;
%   emdlab_g2d_lib_tc8(g,75,125,36,4,12,2.4,0.6,30,...
%                      'stator','sca','sap');
%
% DEBUG:
%   emdlab_g2d_lib_tc8

function emdlab_g2d_lib_tc8(g,ID,OD,Nslots,wslot,dslot,bs0,hs0,tta,...
                            name1,name2,name3)

%% Default arguments for debugging

debugMode = nargin == 0;

if debugMode

    g      = emdlab_g2d_db;
    ID     = 75;
    OD     = 125;
    Nslots = 36;
    wslot  = 4;
    dslot  = 12;
    bs0    = 2.4;
    hs0    = 0.6;
    tta    = 30;

    name1 = 'stator';
    name2 = 'sca';
    name3 = 'sap';

elseif nargin ~= 12

    error('EMDLAB:tc8:InvalidInputCount', ...
        'The function requires either zero or twelve arguments.');

end

%% Input validation

validateattributes(g,{'emdlab_g2d_db'},{'scalar'}, ...
    mfilename,'g',1);

% Common attributes for geometrical dimensions
attrs = {'real','scalar','finite','positive'};

validateattributes(ID,{'numeric'},attrs,mfilename,'ID',2);
validateattributes(OD,{'numeric'},attrs,mfilename,'OD',3);

validateattributes(Nslots,{'numeric'}, ...
    {'real','scalar','finite','integer','>=',3}, ...
    mfilename,'Nslots',4);

validateattributes(wslot,{'numeric'},attrs,mfilename,'wslot',5);
validateattributes(dslot,{'numeric'},attrs,mfilename,'dslot',6);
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
    error('EMDLAB:tc8:InvalidFaceName', ...
        'Face names must not contain only whitespace.');
end

% Face names must be distinct
if numel(unique(faceNames)) ~= 3
    error('EMDLAB:tc8:DuplicateFaceNames', ...
        'The three face names must be distinct.');
end

%% Convert numerical inputs to double precision

ID     = double(ID);
OD     = double(OD);
Nslots = double(Nslots);
wslot  = double(wslot);
dslot  = double(dslot);
bs0    = double(bs0);
hs0    = double(hs0);
tta    = double(tta);

%% Fundamental geometrical dimensions

% Inner stator radius
Ri = ID/2;

% Outer stator radius
Ro = OD/2;

% Slot bottom radius along the slot centerline
Rs = Ro-dslot;

% Minimum stator yoke thickness
hy = Rs-Ri;

% Half-slot width
ys = wslot/2;

% Half-slot opening width
yso = bs0/2;

% Radius of the semicircular slot bottom
r = wslot/2;

% Radial position of the slot bottom arc center
Rc = Rs+r;

% Stator slot pitch angle
alpha_s = 2*pi/Nslots;

% Half-slot pitch angle
alpha_h = alpha_s/2;

% Tooth tip angle in radians
tta = deg2rad(tta);

% Geometrical tolerance
tol = max(g.gtol,100*eps(Ro));

%% Basic geometry feasibility checks

% Check stator diameters
if Ro <= Ri
    error('EMDLAB:tc8:InvalidDiameters', ...
        'OD must be greater than ID.');
end

% Check minimum geometrical dimensions
if min([Ri,ys,dslot,yso,hs0]) <= tol
    error('EMDLAB:tc8:InvalidDimensions', ...
        'Geometrical dimensions must exceed the geometrical tolerance.');
end

% Check minimum stator yoke thickness
if hy <= tol
    error('EMDLAB:tc8:InvalidYokeThickness', ...
        'Slot depth must be smaller than the stator radial thickness.');
end

% Check semicircular slot bottom radius
if dslot-r <= tol
    error('EMDLAB:tc8:InvalidSlotBottomRadius', ...
        'Slot depth must be greater than half of the slot width.');
end

% Check slot opening width
if ys-yso <= tol
    error('EMDLAB:tc8:InvalidSlotOpeningWidth', ...
        'Slot opening width must be smaller than the slot width.');
end

% Maximum available slot opening width at the outer stator radius
bs0_max = 2*Ro*sin(alpha_h);

if bs0 >= bs0_max
    error('EMDLAB:tc8:ExcessiveSlotOpeningWidth', ...
        'Slot opening width must be smaller than %.6g.',bs0_max);
end

% Maximum allowable slot width considering the rounded bottom
%
% The perpendicular distance between the arc center and
% the tooth centerline is:
%
%   D = Rc*sin(alpha_h)
%
% To prevent overlapping adjacent rounded slot bottoms:
%
%   Rc*sin(alpha_h) > r
%
% Substituting Rc = Rs+r gives:
%
%   (Rs+r)*sin(alpha_h) > r
%
% Consequently:
%
%   wslot < 2*Rs*sin(alpha_h)/(1-sin(alpha_h))

wslot_max = 2*Rs*sin(alpha_h)/(1-sin(alpha_h));

if wslot >= wslot_max
    error('EMDLAB:tc8:InvalidSlotWidth', ...
        ['Slot width must be smaller than %.6g to prevent ', ...
         'overlapping adjacent rounded slot bottoms.'],wslot_max);
end

%% Angular dimensions and unit vectors

% Stator slot opening angle
gamma_so = 2*asin(bs0/(2*Ro));

% Half of the slot opening angle
theta1 = gamma_so/2;

% Unit vector along the slot centerline
us = [1,0];

% Unit vector along the tooth centerline
ut = [cos(alpha_h),sin(alpha_h)];

% Unit normal vector of the tooth centerline
nt = [-sin(alpha_h),cos(alpha_h)];

%% Calculate points p2 and p3

% Point at the outer stator radius on the slot opening boundary
p2 = Ro*[cos(theta1),sin(theta1)];

% Point at the slot opening root
% The slot opening boundary is parallel to the slot centerline.
p3 = p2-[hs0,0];

% Check available straight slot depth after the slot opening
if p3(1)-Rc <= tol
    error('EMDLAB:tc8:InvalidSlotOpeningHeight', ...
        ['The slot opening height leaves insufficient space ', ...
         'for the straight slot side.']);
end

%% Analytical calculation of point p4

% The tooth tip surface starts at point p3 and intersects
% the straight slot side at point p4.
%
% The angular direction of the tooth tip surface is:
%
%   theta34 = pi/2+tta
%
% The slot side is defined by:
%
%   y = wslot/2
%
% The circumferential projection of the tooth tip is:
%
%   dy = (wslot-bs0)/2
%
% The magnitude of the radial projection is:
%
%   dx = dy*tan(tta)
%
% Therefore:
%
%   p4 = p3+[-dx,dy]

% Circumferential projection of the tooth tip surface
dy = ys-yso;

% Radial projection of the tooth tip surface
dx = dy*tan(tta);

% Check calculated tooth tip dimensions
if ~isfinite(dx) || dx <= tol
    error('EMDLAB:tc8:InvalidToothTip', ...
        'The radial projection of the tooth tip is too small.');
end

% Intersection of the tooth tip and slot side
p4 = [p3(1)-dx,ys];

% Radial and angular positions of point p4
R4     = hypot(p4(1),p4(2));
theta4 = atan2(p4(2),p4(1));

%% Check allowable tooth tip angle

% Point p4 must remain inside the outer stator circle.
%
% Therefore:
%
%   p4(1)^2+ys^2 < Ro^2
%
% Substituting the coordinates of point p4 gives:
%
%   p3(1)-dy*tan(tta) < sqrt(Ro^2-ys^2)
%
% The minimum allowable tooth tip angle is therefore:
%
%   tta_min = atan((p3(1)-sqrt(Ro^2-ys^2))/dy)
%
% A positive straight slot side length also requires:
%
%   p3(1)-dy*tan(tta) > Rc
%
% Therefore:
%
%   tta_max = atan((p3(1)-Rc)/dy)

% Minimum allowable tooth tip angle
tta_min = max(0,atan2(p3(1)-sqrt(Ro^2-ys^2),dy));

% Maximum allowable tooth tip angle
tta_max = atan2(p3(1)-Rc,dy);

% Check available tooth tip angle range
if tta_min >= tta_max
    error('EMDLAB:tc8:InfeasibleToothTipGeometry', ...
        'No feasible tooth tip angle exists.');
end

% Check minimum tooth tip angle
if tta <= tta_min
    error('EMDLAB:tc8:InsufficientToothTipAngle', ...
        'Tooth tip angle must be greater than %.6f degrees.', ...
        rad2deg(tta_min));
end

% Check maximum tooth tip angle
if tta >= tta_max
    error('EMDLAB:tc8:ExcessiveToothTipAngle', ...
        'Tooth tip angle must be smaller than %.6f degrees.', ...
        rad2deg(tta_max));
end

%% Analytical calculation of the rounded slot bottom

% The slot bottom is semicircular and tangent to the
% straight slot sides.
%
% The radius of the semicircular slot bottom is:
%
%   r = wslot/2
%
% The coordinates of the arc center are:
%
%   p12 = [Rs+r,0]
%
% The tangency point between the straight slot side and
% the circular slot bottom is:
%
%   p5 = [Rs+r,r]
%
% The deepest point of the slot is:
%
%   p6 = [Rs,0]

% Center of the rounded slot bottom
p12 = Rc*us;

% Tangency point between the slot side and rounded slot bottom
p5 = p12+[0,r];

% Point at the slot bottom on the slot centerline
p6 = Rs*us;

% Radial and angular positions of point p5
R5     = hypot(p5(1),p5(2));
theta5 = atan2(p5(2),p5(1));

%% Calculate remaining geometrical points

% Point at the inner stator radius on the slot centerline
p7 = Ri*us;

% Point at the inner stator radius on the tooth centerline
p8 = Ri*ut;

% Point at the outer stator radius on the tooth centerline
p9 = Ro*ut;

% Point at the outer stator radius on the slot centerline
p10 = Ro*us;

% Point separating the coil arm and air pocket regions
p11 = [p4(1),0];

%% Check minimum stator tooth width

% The signed perpendicular distance between a point and
% the tooth centerline is defined by:
%
%   d = -dot(nt,p)
%
% The corresponding tooth width after reflection about the
% tooth centerline is equal to twice this distance.

% Tooth width at the slot opening
wt2 = -2*dot(nt,p2);

% Tooth width at the slot opening root
wt3 = -2*dot(nt,p3);

% Tooth width at the beginning of the straight slot side
wt4 = -2*dot(nt,p4);

% Tooth width at the tangency point
wt5 = -2*dot(nt,p5);

% Minimum tooth width along the rounded slot bottom
%
% The closest point on the rounded slot bottom to the
% tooth centerline is located in the direction nt from
% the center of the circular arc.
%
% Its coordinates are:
%
%   pmin = p12+r*nt
%
% The corresponding tooth width is:
%
%   wt_arc = 2*(Rc*sin(alpha_h)-r)

wt_arc = 2*(Rc*sin(alpha_h)-r);

% Minimum stator tooth width
wt_min = min([wt2,wt3,wt4,wt5,wt_arc]);

% Check minimum tooth width
if wt_min <= 2*tol
    error('EMDLAB:tc8:InvalidToothWidth', ...
        ['The specified slot geometry produces an invalid tooth ', ...
         'width. Reduce the slot width or slot depth.']);
end

%% Calculate coil arm dimensions

% Coil arm width along the straight slot side
wc = ys;

% Length of the straight slot side
Lc = p4(1)-p5(1);

% Total radial coil depth along the slot centerline
dc = p11(1)-Rs;

% Check available coil width
if wc <= tol
    error('EMDLAB:tc8:InvalidCoilWidth', ...
        'The available coil width is too small.');
end

% Check straight slot side length
if Lc <= tol
    error('EMDLAB:tc8:InvalidStraightSlotLength', ...
        ['Insufficient straight slot length. Increase the slot ', ...
         'depth or reduce the tooth tip angle.']);
end

% Check total radial coil depth
if dc <= r+tol
    error('EMDLAB:tc8:InvalidCoilDepth', ...
        'The coil depth must exceed the rounded slot bottom radius.');
end

%% Additional geometry feasibility checks

% Check radial position of the tooth tip
if R4-Ri <= tol || Ro-R4 <= tol
    error('EMDLAB:tc8:InvalidToothTipRadius', ...
        'Point p4 must lie between the stator radii.');
end

% Check angular position of the tooth tip
if theta4 <= 0 || theta4 >= alpha_h
    error('EMDLAB:tc8:InvalidToothTipAngle', ...
        'Point p4 is outside the half-slot geometry.');
end

% Check radial position of the tangency point
if R5-Ri <= tol || Ro-R5 <= tol
    error('EMDLAB:tc8:InvalidTangencyRadius', ...
        'Point p5 must lie between the stator radii.');
end

% Check angular position of the tangency point
if theta5 <= 0 || theta5 >= alpha_h
    error('EMDLAB:tc8:InvalidTangencyPoint', ...
        'The tangency point is outside the half-slot geometry.');
end

% Radial air pocket depth along the slot centerline
dap = Ro-p11(1);

% Check air pocket depth
if dap <= tol
    error('EMDLAB:tc8:InvalidAirPocketDepth', ...
        'Insufficient air pocket depth along the slot centerline.');
end

% Length of the tooth tip surface
L34 = norm(p4-p3);

% Check tooth tip length
if L34 <= tol
    error('EMDLAB:tc8:InvalidToothTipLength', ...
        'The tooth tip surface is too short.');
end

% Check the length of the coil and air pocket interface
L411 = norm(p4-p11);

if L411 <= tol
    error('EMDLAB:tc8:InvalidCoilInterface', ...
        'The coil and air pocket interface is too short.');
end

%% Check slot bottom tangency

% The radius vector from p12 to p5 must be perpendicular
% to the straight slot side.

tangencyError = abs(dot(p5-p12,us));

if tangencyError > tol
    error('EMDLAB:tc8:InvalidTangency', ...
        'The slot bottom arc is not tangent to the slot side.');
end

% Check consistency of the calculated arc radius
if abs(norm(p5-p12)-r) > tol || abs(norm(p6-p12)-r) > tol
    error('EMDLAB:tc8:InconsistentArcRadius', ...
        'The calculated slot bottom arc radius is inconsistent.');
end

%% Check distances between geometrical points

% Assemble boundary point coordinates and arc center
P = [p2;
     p3;
     p4;
     p5;
     p6;
     p7;
     p8;
     p9;
     p10;
     p11;
     p12];

% Check for invalid coordinates
if any(~isfinite(P(:)))
    error('EMDLAB:tc8:InvalidCoordinates', ...
        'The calculated geometrical coordinates must be finite.');
end

% Check for coincident or nearly coincident points
for i = 1:size(P,1)-1

    distances = vecnorm(P(i+1:end,:)-P(i,:),2,2);

    if any(distances <= tol)
        error('EMDLAB:tc8:CoincidentPoints', ...
            'The specified geometry contains nearly coincident points.');
    end

end

%% Add points to EMDLAB geometry database

% Origin used as the center of concentric circular arcs
p1 = g.addPoint(0,0);

% Geometrical points
p2  = g.addPoint(p2);
p3  = g.addPoint(p3);
p4  = g.addPoint(p4);
p5  = g.addPoint(p5);
p6  = g.addPoint(p6);
p7  = g.addPoint(p7);
p8  = g.addPoint(p8);
p9  = g.addPoint(p9);
p10 = g.addPoint(p10);
p11 = g.addPoint(p11);

% Center of the semicircular slot bottom
p12 = g.addPoint(p12);

%% Create geometry edges

% Slot opening boundary
e1 = g.addSegment(p2,p3);

% Tooth tip boundary
e2 = g.addSegment(p3,p4);

% Straight slot side boundary
e3 = g.addSegment(p4,p5);

% Rounded slot bottom tangent to the slot side
e4 = g.addArc(p12,p5,p6,1);

% Stator yoke boundary on the slot centerline
e5 = g.addSegment(p6,p7);

% Inner stator circular boundary
e6 = g.addArc(p1,p7,p8,1);

% Tooth centerline
e7 = g.addSegment(p8,p9);

% Outer stator circular boundary
e8 = g.addArc(p1,p9,p2,0);

% Outer air pocket circular boundary
e9 = g.addArc(p1,p2,p10,0);

% Air pocket boundary on the slot centerline
e10 = g.addSegment(p10,p11);

% Coil arm boundary on the slot centerline
e11 = g.addSegment(p11,p6);

% Straight interface between the coil arm and air pocket
e12 = g.addSegment(p4,p11);

%% Create geometry loops

% Stator iron region
l1 = g.addLoop(-e8,-e7,-e6,-e5,-e4,-e3,-e2,-e1);

% Stator coil arm region
l2 = g.addLoop(-e12,e3,e4,-e11);

% Stator air pocket region
l3 = g.addLoop(e1,e2,e12,-e10,-e9);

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