% EMDLAB: Electrical Machines Design Laboratory
% Stator tooth and coil geometry template for outer-rotor machines
% Constant tooth width with a rectangular coil arm
%
% This function creates a half-slot geometry consisting of:
%   1. Stator iron region
%   2. Rectangular stator coil arm region
%   3. Stator air pocket and coil separation region
%
% The tooth sides are parallel to the tooth centerline, resulting
% in a constant tooth width. The slot bottom and the interface
% between the coil arm and air pocket are straight lines
% perpendicular to the tooth centerline.
%
% The coil separation boundary is parallel to the tooth centerline,
% resulting in a rectangular coil arm with a constant width.
% The separation width between adjacent coil arms decreases
% toward the slot bottom.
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
%   bw0     : Separation width between adjacent coil arms
%             measured at the coil end near the slot opening
%   name1   : Name of stator iron face
%   name2   : Name of stator coil arm face
%   name3   : Name of stator air pocket and coil separation face
%
% GEOMETRICAL RELATIONS:
%   Slot pitch angle    = 2*pi/Ns
%   Slot opening angle  = 2*asin(bs0/OSD)
%   Slot bottom radius  = OSD/2-dss along the slot centerline
%   Slot opening radius = OSD/2-hs0 at the opening root
%   Half separation width = bw0/2 at the coil opening side
%
% GEOMETRICAL CONSTRAINTS:
%   Minimum tooth tip angle in degrees:
%
%       tta_min = 180/Ns-asind(bs0/OSD)
%
%   Minimum coil separation width at the opening side:
%
%       bw0_min = 2*dc*sin(pi/Ns)
%
%   Maximum coil separation width at the opening side:
%
%       bw0_max = 2*y3
%
%   Coil separation width at the slot bottom:
%
%       bw1 = bw0-2*dc*sin(pi/Ns)
%
%   Here, dc is the rectangular coil depth measured parallel
%   to the tooth centerline.
%
% The minimum stator yoke thickness occurs at the intersection
% of the tooth side and the straight slot bottom.
%
% The slot opening is located at the outer stator diameter.
% The coil separation region is included in the air pocket face.
% All length parameters must have consistent units.
% All geometry loops are created in the counterclockwise direction.
%
% EXAMPLE:
%   g = emdlab_g2d_db;
%   emdlab_g2d_lib_tc22(g,92,140,12,13,16,5,2,20,9,...
%                       'stator','sca','sap');
%
% DEBUG:
%   emdlab_g2d_lib_tc22

function emdlab_g2d_lib_tc22(g,ISD,OSD,Ns,wst,dss,bs0,hs0,tta,...
                             bw0,name1,name2,name3)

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
    bw0  = 9;

    name1 = 'stator';
    name2 = 'sca';
    name3 = 'sap';

elseif nargin ~= 13

    error('EMDLAB:tc22:InvalidInputCount', ...
        'The function requires either zero or thirteen arguments.');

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

validateattributes(bw0,{'numeric'},attrs,mfilename,'bw0',10);

% Validate face names
validateattributes(name1,{'char'}, ...
    {'row','nonempty'},mfilename,'name1',11);

validateattributes(name2,{'char'}, ...
    {'row','nonempty'},mfilename,'name2',12);

validateattributes(name3,{'char'}, ...
    {'row','nonempty'},mfilename,'name3',13);

% Check for empty or whitespace-only face names
faceNames = {name1,name2,name3};

if any(cellfun(@(s) isempty(strtrim(s)),faceNames))
    error('EMDLAB:tc22:InvalidFaceName', ...
        'Face names must not contain only whitespace.');
end

% Face names must be distinct
if numel(unique(faceNames)) ~= 3
    error('EMDLAB:tc22:DuplicateFaceNames', ...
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
bw0 = double(bw0);

%% Fundamental geometrical dimensions

% Inner stator radius
Ri = ISD/2;

% Outer stator radius
Ro = OSD/2;

% Slot bottom radius along the slot centerline
Rs = Ro-dss;

% Slot opening root radius
Rso = Ro-hs0;

% Half of the coil separation width at the opening side
yw = bw0/2;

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
    error('EMDLAB:tc22:InvalidDiameters', ...
        'OSD must be greater than ISD.');
end

% Check minimum geometrical dimensions
if min([Ri,wst/2,dss,bs0/2,hs0,yw]) <= tol
    error('EMDLAB:tc22:InvalidDimensions', ...
        'Geometrical dimensions must exceed the geometrical tolerance.');
end

% Check slot depth along the slot centerline
if Rs-Ri <= tol
    error('EMDLAB:tc22:InvalidSlotDepth', ...
        'Slot depth must be smaller than the stator radial thickness.');
end

% Check slot opening height
if Rso-Rs <= tol
    error('EMDLAB:tc22:InvalidSlotOpeningHeight', ...
        'Slot opening height must be smaller than the slot depth.');
end

% Maximum available slot opening width
bs0_max = 2*Ro*sin(alpha_h);

if bs0 >= bs0_max
    error('EMDLAB:tc22:InvalidSlotOpeningWidth', ...
        'Slot opening width must be smaller than %.6g.',bs0_max);
end

% Maximum available tooth width at the slot bottom
wst_max = 2*Rs*sin(alpha_h);

if wst >= wst_max
    error('EMDLAB:tc22:InvalidToothWidth', ...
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
    error('EMDLAB:tc22:InvalidToothTipAngle', ...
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
    error('EMDLAB:tc22:ParallelLines', ...
        'The tooth tip and tooth side lines are nearly parallel.');
end

% Distance from p2 to p3
t23 = (-wst/2-dot(nt,p2))/den;

% Check intersection direction
if ~isfinite(t23) || t23 <= tol
    error('EMDLAB:tc22:InvalidToothTip', ...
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
    error('EMDLAB:tc22:InsufficientToothTipClearance', ...
        ['Insufficient clearance between the tooth tip and ', ...
         'the coil interface. Increase the tooth tip angle.']);
end

%% Analytical calculation of points p4 and p6

% Point at the slot bottom on the slot centerline
p6 = Rs*us;

% The slot bottom is perpendicular to the tooth centerline.
% Its parametric equation is:
%
%   p4 = p6+t64*nt
%
% Point p4 must also satisfy the tooth side equation:
%
%   dot(nt,p4) = -wst/2
%
% Since dot(nt,nt) = 1:
%
%   t64 = -wst/2-dot(nt,p6)

% Distance from p6 to p4
t64 = -wst/2-dot(nt,p6);

% Check available slot bottom width
if ~isfinite(t64) || t64 <= tol
    error('EMDLAB:tc22:InvalidSlotBottom', ...
        'The available slot bottom width is too small.');
end

% Intersection of the tooth side and slot bottom
p4 = p6+t64*nt;

% Radial and angular positions of point p4
R4     = hypot(p4(1),p4(2));
theta4 = atan2(p4(2),p4(1));

%% Calculate rectangular coil depth

% The rectangular coil depth is measured parallel to the
% tooth centerline from the slot bottom toward the tooth tip.
%
% Therefore:
%
%   dc = dot(ut,p3-p4)

dc = dot(ut,p3-p4);

% Check rectangular coil depth
if ~isfinite(dc) || dc <= tol
    error('EMDLAB:tc22:InvalidCoilDepth', ...
        'The available rectangular coil depth is too small.');
end

%% Check minimum and maximum coil separation widths

% The coil separation boundary is parallel to the tooth
% centerline.
%
% The separation width decreases toward the slot bottom.
%
% The separation width at the slot bottom is:
%
%   bw1 = bw0-2*dc*sin(alpha_h)
%
% To prevent overlapping adjacent coil arms:
%
%   bw1 > 0
%
% Therefore:
%
%   bw0 > 2*dc*sin(alpha_h)
%
% To maintain a positive rectangular coil width:
%
%   bw0 < 2*p3(2)

% Minimum allowable coil separation width
bw0_min = 2*dc*sin(alpha_h);

% Maximum allowable coil separation width
bw0_max = 2*p3(2);

% Check available range of coil separation width
if bw0_max-bw0_min <= 4*tol
    error('EMDLAB:tc22:InfeasibleCoilGeometry', ...
        'No feasible coil separation width exists.');
end

% Check minimum coil separation width
if bw0-bw0_min <= 2*tol
    error('EMDLAB:tc22:InsufficientCoilSeparation', ...
        ['Coil separation width must be greater than %.6g ', ...
         'to prevent overlapping adjacent coil arms.'],bw0_min);
end

% Check maximum coil separation width
if bw0_max-bw0 <= 2*tol
    error('EMDLAB:tc22:ExcessiveCoilSeparation', ...
        'Coil separation width must be smaller than %.6g.',bw0_max);
end

%% Analytical calculation of point p11

% The interface between the coil arm and air pocket is
% perpendicular to the tooth centerline.
%
% Its parametric equation is:
%
%   p11 = p3+t311*nt
%
% Point p11 must satisfy the following condition:
%
%   p11(2) = bw0/2
%
% Consequently:
%
%   t311 = (bw0/2-p3(2))/nt(2)

% Check for parallel or nearly parallel lines
if abs(nt(2)) <= 1e-12
    error('EMDLAB:tc22:InvalidSlotPitch', ...
        'The coil interface is parallel to the slot centerline.');
end

% Signed distance from p3 to p11
t311 = (yw-p3(2))/nt(2);

% Check intersection direction
if ~isfinite(t311) || t311 >= -tol
    error('EMDLAB:tc22:InvalidPointP11', ...
        'The coil separation width is too large.');
end

% Intersection of the coil interface and separation boundary
p11 = p3+t311*nt;

% Remove numerical roundoff
p11(2) = yw;

%% Analytical calculation of point p5

% The coil separation boundary is parallel to the tooth
% centerline and extends inward toward the slot bottom.
%
% Its parametric equation is:
%
%   p5 = p11-t115*ut
%
% The slot bottom is perpendicular to the tooth centerline
% and passes through point p6.
%
% Its reference line is defined by:
%
%   dot(ut,p5-p6) = 0
%
% Substituting the parametric equation gives:
%
%   dot(ut,p11-t115*ut-p6) = 0
%
% Since dot(ut,ut) = 1:
%
%   t115 = dot(ut,p11-p6)
%
% For a rectangular coil arm:
%
%   t115 = dc

% Intersection of the coil separation boundary and slot bottom
p5 = p11-dc*ut;

% Position of point p5 along the slot bottom
t65 = dot(nt,p5-p6);

% Check position of p5 along the slot bottom
if ~isfinite(t65) || t65 <= tol || t64-t65 <= tol
    error('EMDLAB:tc22:InvalidPointP5', ...
        'Point p5 must lie between points p6 and p4.');
end

%% Calculate remaining stator points

% Point at the inner stator radius on the slot centerline
p7 = Ri*us;

% Point at the inner stator radius on the tooth centerline
p8 = Ri*ut;

% Point at the outer stator radius on the tooth centerline
p9 = Ro*ut;

% Point at the outer stator radius on the slot centerline
p10 = Ro*us;

%% Calculate rectangular coil dimensions

% Coil arm width perpendicular to the tooth centerline
wc = dot(nt,p3-p11);

% Coil separation width at the slot bottom
bw1 = 2*p5(2);

% Check rectangular coil width
if ~isfinite(wc) || wc <= tol
    error('EMDLAB:tc22:InvalidCoilWidth', ...
        'The rectangular coil width must be positive.');
end

% Check coil separation width at the slot bottom
if bw1 <= 2*tol
    error('EMDLAB:tc22:InvalidCoilSeparation', ...
        'Adjacent coil arms overlap at the slot bottom.');
end

% Check variation of the coil separation width
if bw1 >= bw0
    error('EMDLAB:tc22:InvalidCoilSeparationGeometry', ...
        ['The coil separation width at the slot bottom must ', ...
         'be smaller than the separation width at the opening side.']);
end

%% Additional geometry feasibility checks

% Check radial position of the tooth tip
if R3-Ri <= tol || Ro-R3 <= tol
    error('EMDLAB:tc22:InvalidPointP3', ...
        'Point p3 must lie between the stator radii.');
end

% Check angular position of the tooth tip
if theta3 <= 0 || theta3 >= alpha_h
    error('EMDLAB:tc22:InvalidPointP3Angle', ...
        'Point p3 is outside the half-slot geometry.');
end

% Check angular position of the slot bottom
if theta4 <= 0 || theta4 >= alpha_h
    error('EMDLAB:tc22:InvalidSlotBottomAngle', ...
        'Point p4 is outside the half-slot geometry.');
end

% Minimum stator yoke thickness
hy = R4-Ri;

% Check minimum stator yoke thickness
if hy <= tol
    error('EMDLAB:tc22:InvalidYokeThickness', ...
        'The slot bottom intersects the inner stator boundary.');
end

% Check available coil width at the tooth tip
if p3(2)-p11(2) <= tol
    error('EMDLAB:tc22:InvalidCoilTipWidth', ...
        'Insufficient coil width near the tooth tip.');
end

% Check available coil width at the slot bottom
if p4(2)-p5(2) <= tol
    error('EMDLAB:tc22:InvalidCoilRootWidth', ...
        'Insufficient coil width at the slot bottom.');
end

% Check radial position of point p5
R5 = hypot(p5(1),p5(2));

if R5-Ri <= tol || Ro-R5 <= tol
    error('EMDLAB:tc22:InvalidPointP5Radius', ...
        'Point p5 must lie between the stator radii.');
end

% Check radial position of point p11
R11 = hypot(p11(1),p11(2));

if R11-Ri <= tol || Ro-R11 <= tol
    error('EMDLAB:tc22:InvalidPointP11Radius', ...
        'Point p11 must lie between the stator radii.');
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
     p10;
     p11];

% Check for invalid coordinates
if any(~isfinite(P(:)))
    error('EMDLAB:tc22:InvalidCoordinates', ...
        'The calculated geometrical coordinates must be finite.');
end

% Check for coincident or nearly coincident points
for i = 1:size(P,1)-1

    distances = vecnorm(P(i+1:end,:)-P(i,:),2,2);

    if any(distances <= tol)
        error('EMDLAB:tc22:CoincidentPoints', ...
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
p11 = g.addPoint(p11);

%% Create geometry edges

% Slot opening boundary
e1 = g.addSegment(p1,p2);

% Tooth tip boundary
e2 = g.addSegment(p2,p3);

% Tooth side boundary
e3 = g.addSegment(p3,p4);

% Straight slot bottom adjacent to the coil arm
e4 = g.addSegment(p4,p5);

% Straight slot bottom adjacent to the coil separation region
e5 = g.addSegment(p5,p6);

% Stator yoke boundary on the slot centerline
e6 = g.addSegment(p6,p7);

% Inner stator circular boundary
e7 = g.addArc(o,p7,p8,1);

% Tooth centerline
e8 = g.addSegment(p8,p9);

% Outer stator circular boundary
e9 = g.addArc(o,p9,p1,0);

% Coil separation boundary parallel to the tooth centerline
e10 = g.addSegment(p11,p5);

% Straight interface between the coil arm and air pocket
e11 = g.addSegment(p3,p11);

% Outer air pocket circular boundary
e12 = g.addArc(o,p1,p10,0);

% Slot centerline
e13 = g.addSegment(p10,p6);

%% Create geometry loops

% Stator iron region
l1 = g.addLoop(-e9,-e8,-e7,-e6,-e5,-e4,-e3,-e2,-e1);

% Rectangular stator coil arm region
l2 = g.addLoop(-e11,e3,e4,-e10);

% Stator air pocket and coil separation region
l3 = g.addLoop(-e12,e1,e2,e11,e10,e5,-e13);

%% Create geometry faces

g.addFace(name1,l1);
g.addFace(name2,l2);
g.addFace(name3,l3);

%% Assign face colors

% Stator iron: gray
g.setFaceColor(name1,200,200,200);

% Rectangular stator coil arm: orange
g.setFaceColor(name2,255,137,39);

% Stator air pocket and coil separation: cyan
g.setFaceColor(name3,0,255,255);

%% Visualization for debugging

if debugMode

    g.showSketch;
    g.showFaces;

end

end