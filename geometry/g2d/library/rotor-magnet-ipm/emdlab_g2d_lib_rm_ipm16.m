% EMDLAB: Electrical Machines Design Laboratory
% Rotor geometry template:
% inner-rotor double-layer interior permanent magnet synchronous
% motor (IPMSM) with V-shaped permanent magnets
%
% Input parameters:
%   g       : EMDLAB 2D geometry database
%   ID      : Rotor inner diameter [mm]
%   OD      : Rotor outer diameter [mm]
%   p       : Number of rotor poles
%   dm1     : First-layer permanent magnet thickness [mm]
%   dm2     : Second-layer permanent magnet thickness [mm]
%   alpha_v : First-layer magnet opening angle [deg]
%   g_v     : Second-layer to first-layer opening angle ratio
%   wtrib   : Minimum tangential iron rib thickness [mm]
%   wrrib   : Full central radial iron rib width [mm]
%             Zero removes the central radial iron rib
%   d0      : Interpolar iron bridge width [mm]
%   d1      : Second-layer center positioning parameter [mm]
%             Measured vertically from the outer magnet line
%             of the first layer, before radius compensation
%   name1   : Rotor iron core face name
%   name2   : Permanent magnet face name prefix
%   name3   : Flux barrier face name prefix
%
% The template generates one half of a rotor pole, including:
%   - Rotor iron core
%   - Two inclined rectangular permanent magnets
%   - Two semicircular outer flux barriers
%   - Two triangular inner flux barriers
%
% The second-layer magnet opening angle is calculated as:
%
%   alpha_v2 = max(alpha_v,min(alpha_v*g_v,179))
%
% Permanent magnet face names:
%   [name2,'1']
%   [name2,'2']
%
% Flux barrier face names:
%   [name3,'1'] : First-layer semicircular flux barrier
%   [name3,'2'] : First-layer triangular flux barrier
%   [name3,'3'] : Second-layer semicircular flux barrier
%   [name3,'4'] : Second-layer triangular flux barrier
%
% Both zero-width and nonzero-width central radial ribs
% are supported.
%
% All closed loops, including hole loops, are counterclockwise.

function emdlab_g2d_lib_rm_ipm16(g, ID, OD, p, dm1, dm2, ...
    alpha_v, g_v, wtrib, wrrib, d0, d1, name1, name2, name3)

% detect debug mode
debugMode = nargin == 0;

% default arguments for debug mode
if debugMode

    g = emdlab_g2d_db;
    ID = 90;
    OD = 150;
    p = 8;

    dm1 = 4;
    dm2 = 3;

    alpha_v = 130;
    g_v = 1.1;

    wtrib = 1;
    wrrib = 1;

    d0 = 3;
    d1 = 13;

    name1 = 'rotor';
    name2 = 'magnet';
    name3 = 'rap';

end

% check number of input arguments
if ~debugMode && nargin ~= 15
    error('Invalid number of input arguments.');
end

% check input arguments
validateattributes(g,{'emdlab_g2d_db'},{'scalar'});

validateattributes(ID,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(OD,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(p,{'double'}, ...
    {'scalar','real','finite','integer','even','>=',2});

validateattributes(dm1,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(dm2,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(alpha_v,{'double'}, ...
    {'scalar','real','finite','>',0,'<=',179});

validateattributes(g_v,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(wtrib,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(wrrib,{'double'}, ...
    {'scalar','real','finite','nonnegative'});

validateattributes(d0,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(d1,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(name1,{'char'},{'row','nonempty'});
validateattributes(name2,{'char'},{'row','nonempty'});
validateattributes(name3,{'char'},{'row','nonempty'});

% define permanent magnet face names
name2a = [name2,'1'];
name2b = [name2,'2'];

% define flux barrier face names
name3a = [name3,'1'];
name3b = [name3,'2'];
name3c = [name3,'3'];
name3d = [name3,'4'];

% check geometry face names
faceNames = {name1,name2a,name2b, ...
    name3a,name3b,name3c,name3d};

if numel(unique(faceNames)) ~= numel(faceNames)
    error('Geometry face names must be different.');
end

% geometry database tolerance
tol = g.gtol;

% check rotor diameters
if ID >= OD
    error('OD must be greater than ID.');
end

% calculate rotor radii
ri = ID/2;
ro = OD/2;

% calculate radial rotor build
build = ro-ri;

% calculate rotor pole pitch angle
alpha_p = 2*pi/p;

% calculate half-pole pitch angle
theta = alpha_p/2;

% unit vector parallel to the half-pole boundary
up = [cos(theta),sin(theta)];

% unit normal vector directed toward the pole centerline
np = [sin(theta),-cos(theta)];

% calculate inner radius of the tangential iron rib
rt = ro-wtrib;

% calculate half-width of the central radial iron rib
yrib = wrrib/2;

% check tangential iron rib thickness
if wtrib <= tol || rt <= ri+tol
    error('Invalid tangential iron rib thickness.');
end

% check permanent magnet thicknesses
if min(dm1,dm2)/2 <= tol
    error('Permanent magnet thickness is too small.');
end

if dm1+dm2+wtrib >= build
    error('Insufficient radial space for two magnet layers.');
end

% check central radial iron rib thickness
if wrrib > 0 && yrib <= tol
    error('Central radial iron rib width is too small.');
end

% check interpolar iron bridge width
if d0/2 <= tol
    error('Interpolar iron bridge width is too small.');
end

% check magnet layer positioning parameter
if d1 <= tol
    error('The second-layer positioning parameter is too small.');
end

% *********************************************************************
% calculate permanent magnet opening angles
% *********************************************************************

% calculate second-layer opening angle
%
% Preserve the original opening-angle limitation.

alpha_v2 = alpha_v*g_v;

alpha_v2 = min(alpha_v2,179);
alpha_v2 = max(alpha_v2,alpha_v);

% convert opening angles to radians
alpha_v1 = deg2rad(alpha_v);
alpha_v2 = deg2rad(alpha_v2);

% first-layer unit vector parallel to magnet length
u1 = [cos(alpha_v1/2),sin(alpha_v1/2)];

% first-layer unit vector parallel to magnet thickness
v1 = [sin(alpha_v1/2),-cos(alpha_v1/2)];

% second-layer unit vector parallel to magnet length
u2 = [cos(alpha_v2/2),sin(alpha_v2/2)];

% second-layer unit vector parallel to magnet thickness
v2 = [sin(alpha_v2/2),-cos(alpha_v2/2)];

% *********************************************************************
% calculate rotor boundary coordinates
% *********************************************************************

% shaft point on the pole centerline
P1 = [ri,0];

% rotor outer surface point on the pole centerline
P4 = [ro,0];

% rotor outer surface point on the half-pole boundary
P5 = ro*up;

% shaft point on the half-pole boundary
P6 = ri*up;

% *********************************************************************
% calculate first-layer permanent magnet and flux barriers
% *********************************************************************

% radius of the first semicircular flux barrier
ra1 = dm1/2;

% radial position of the first flux barrier center
rc1 = rt-ra1;

% perpendicular distance from the half-pole boundary
d = d0/2+ra1;

% check available space for the first flux barrier
if rc1 <= tol || d >= rc1

    error(['Insufficient space for the first-layer ', ...
        'semicircular flux barrier.']);

end

% calculate first flux barrier center
lambda1 = sqrt((rc1-d)*(rc1+d));

P9 = lambda1*up+d*np;

% calculate upper permanent magnet corners
P7 = P9-ra1*v1;
P8 = P9+ra1*v1;

% calculate first-layer magnet length
Lm1 = (P8(2)-yrib)/u1(2);

if Lm1 <= tol
    error('Invalid first-layer permanent magnet length.');
end

% calculate lower permanent magnet corners
P3 = P8-Lm1*u1;

% enforce exact radial rib coordinate
P3(2) = yrib;

P2 = P3-dm1*v1;

% calculate inner triangular flux barrier corner
P10 = [P2(1),yrib];

% *********************************************************************
% calculate second-layer permanent magnet and flux barriers
% *********************************************************************

% radius of the second semicircular flux barrier
ra2 = dm2/2;

% radial position of the second flux barrier center
rc2 = rt-ra2;

if rc2 <= tol
    error('Invalid second-layer flux barrier radius.');
end

% The original second-layer positioning equation is:
%
%   y = y3 + tan(alpha_v1/2)*(x-x3) - (d1+ra2)
%
% Instead of solving a quadratic equation in x, use
% a line-circle intersection in vector form.

% reference point on the second-layer center line
Q = P3-[0,d1+ra2];

% perpendicular projection of Q onto v1
h = dot(Q,v1);

% check line-circle intersection
if abs(h) >= rc2

    error(['The second-layer flux barrier center ', ...
        'cannot be calculated. Adjust d1.']);

end

% calculate the positive intersection
lambda2 = sqrt((rc2-h)*(rc2+h));

P16 = lambda2*u1+h*v1;

% check selected intersection
if P16(1) <= 0 || P16(2) <= 0

    error(['The second-layer flux barrier center ', ...
        'is outside the available rotor sector.']);

end

% calculate upper second-layer permanent magnet corners
P14 = P16-ra2*v2;
P13 = P16+ra2*v2;

% calculate second-layer magnet length
Lm2 = (P13(2)-yrib)/u2(2);

if Lm2 <= tol
    error('Invalid second-layer permanent magnet length.');
end

% calculate lower second-layer permanent magnet corners
P12 = P13-Lm2*u2;

% enforce exact radial rib coordinate
P12(2) = yrib;

P15 = P12-dm2*v2;

% calculate second-layer triangular flux barrier corner
P11 = [P15(1),yrib];

% *********************************************************************
% check calculated geometry coordinates
% *********************************************************************

P = [P1;
     P2;
     P3;
     P4;
     P5;
     P6;
     P7;
     P8;
     P9;
     P10;
     P11;
     P12;
     P13;
     P14;
     P15;
     P16];

% check coordinate validity
if ~isreal(P) || any(~isfinite(P(:)))
    error('Invalid permanent magnet or flux barrier coordinates.');
end

% check permanent magnet thicknesses
if abs(norm(P3-P2)-dm1) > max(tol,1e-10*dm1) || ...
        abs(norm(P8-P7)-dm1) > max(tol,1e-10*dm1)

    error('Invalid first-layer permanent magnet thickness.');

end

if abs(norm(P12-P15)-dm2) > max(tol,1e-10*dm2) || ...
        abs(norm(P13-P14)-dm2) > max(tol,1e-10*dm2)

    error('Invalid second-layer permanent magnet thickness.');

end

% check permanent magnet lengths
if abs(norm(P7-P2)-Lm1) > max(tol,1e-10*Lm1)

    error('Invalid first-layer permanent magnet length.');

end

if abs(norm(P14-P15)-Lm2) > max(tol,1e-10*Lm2)

    error('Invalid second-layer permanent magnet length.');

end

% check triangular flux barrier dimensions
if P3(1)-P10(1) <= tol || ...
        P2(2)-P10(2) <= tol

    error('First-layer triangular flux barrier is too small.');

end

if P12(1)-P11(1) <= tol || ...
        P15(2)-P11(2) <= tol

    error('Second-layer triangular flux barrier is too small.');

end

% check radial ordering of magnet layers
%
% The first layer must be closer to the shaft at
% the pole centerline than the second layer.

if P11(1)-P3(1) <= tol

    error(['The two magnet layers intersect or have ', ...
        'insufficient separation near the pole centerline.']);

end

% check clearance from the shaft surface
%
% This is a conservative sufficient condition.

idx = [2,3,7,8,10,11,12,13,14,15];

if min(P(idx,1)) <= ri+tol

    error(['Insufficient clearance between the magnet ', ...
        'assembly and the shaft.']);

end

% check clearance from the rotor outer surface
if any(hypot(P(idx,1),P(idx,2)) >= ro-tol)

    error(['Permanent magnet or flux barrier intersects ', ...
        'the rotor outer surface.']);

end

% check clearance from the half-pole pitch boundary
if any(P(idx,:)*np.' <= tol)

    error(['Permanent magnet or flux barrier intersects ', ...
        'the half-pole pitch boundary.']);

end

% check clearance from the central radial rib
if any(P(idx,2) < yrib-tol)

    error('Invalid central radial iron rib geometry.');

end

% check semicircular flux barrier clearance from shaft
if norm(P9)-ra1 <= ri+tol || ...
        norm(P16)-ra2 <= ri+tol

    error('A semicircular flux barrier intersects the shaft.');

end

% check semicircular flux barrier clearance from rotor rim
if ro-(norm(P9)+ra1) <= tol || ...
        ro-(norm(P16)+ra2) <= tol

    error('Insufficient tangential iron rib thickness.');

end

% check semicircular flux barrier clearance
% from the half-pole pitch boundary
if dot(P9,np)-ra1 <= tol || ...
        dot(P16,np)-ra2 <= tol

    error('Insufficient clearance from the half-pole boundary.');

end

% check semicircular flux barrier clearance
% from the pole centerline
if P9(2)-ra1 <= yrib+tol || ...
        P16(2)-ra2 <= yrib+tol

    error('Invalid semicircular flux barrier position.');

end

% *********************************************************************
% check intersection between magnet layers
% *********************************************************************

% The complete magnet and flux barrier envelopes
% are convex regions.
%
% Use the separating axis theorem with sampled
% semicircular boundaries to detect intersections.

% sample first-layer semicircular flux barrier
t = linspace(0,pi,129).';

arc1 = P9+ra1*(cos(t)*v1+sin(t)*u1);

% sample second-layer semicircular flux barrier
arc2 = P16+ra2*(cos(t)*v2+sin(t)*u2);

% first-layer envelope in counterclockwise orientation
Q1 = [P10;
      P3;
      arc1;
      P2];

% second-layer envelope in counterclockwise orientation
Q2 = [P11;
      P12;
      arc2;
      P15];

% check intersection between magnet layer envelopes
if localConvexOverlap(Q1,Q2,tol)

    error(['The two permanent magnet layers or their ', ...
        'flux barriers intersect. Adjust d1, g_v, ', ...
        'dm1 or dm2.']);

end

% *********************************************************************
% add points to the geometry database
% *********************************************************************

% origin
o = g.addPoint(0,0);

% rotor boundary points
p1 = g.addPoint(P1(1),P1(2));
p4 = g.addPoint(P4(1),P4(2));
p5 = g.addPoint(P5(1),P5(2));
p6 = g.addPoint(P6(1),P6(2));

% first-layer permanent magnet corners
p2 = g.addPoint(P2(1),P2(2));
p3 = g.addPoint(P3(1),P3(2));
p7 = g.addPoint(P7(1),P7(2));
p8 = g.addPoint(P8(1),P8(2));

% first-layer flux barrier points
p9  = g.addPoint(P9(1),P9(2));
p10 = g.addPoint(P10(1),P10(2));

% second-layer permanent magnet corners
p12 = g.addPoint(P12(1),P12(2));
p13 = g.addPoint(P13(1),P13(2));
p14 = g.addPoint(P14(1),P14(2));
p15 = g.addPoint(P15(1),P15(2));

% second-layer flux barrier points
p11 = g.addPoint(P11(1),P11(2));
p16 = g.addPoint(P16(1),P16(2));

% *********************************************************************
% generate geometry without a central radial iron rib
% *********************************************************************

if wrrib == 0

    % add straight and circular edges

    % edges on the pole centerline
    e1 = g.addSegment(p1,p10);
    e2 = g.addSegment(p10,p3);
    e3 = g.addSegment(p3,p11);
    e4 = g.addSegment(p11,p12);
    e5 = g.addSegment(p12,p4);

    % rotor outer surface
    e6 = g.addArc(o,p4,p5,1);

    % half-pole pitch boundary
    e7 = g.addSegment(p5,p6);

    % shaft surface
    e8 = g.addArc(o,p6,p1,0);

    % first-layer permanent magnet edges
    e9  = g.addSegment(p2,p3);
    e10 = g.addSegment(p3,p8);
    e11 = g.addSegment(p8,p7);
    e12 = g.addSegment(p7,p2);

    % first-layer semicircular flux barrier
    e13 = g.addArc(p9,p8,p7,1);

    % first-layer triangular flux barrier
    e14 = g.addSegment(p2,p10);

    % second-layer permanent magnet edges
    e15 = g.addSegment(p12,p13);
    e16 = g.addSegment(p13,p14);
    e17 = g.addSegment(p14,p15);
    e18 = g.addSegment(p15,p12);

    % second-layer semicircular flux barrier
    e19 = g.addArc(p16,p13,p14,1);

    % second-layer triangular flux barrier
    e20 = g.addSegment(p15,p11);

    % add closed loops (counterclockwise orientation)

    % rotor iron core
    l1 = g.addLoop( ...
        e1,-e14,-e12,-e13,-e10, ...
        e3,-e20,-e17,-e19,-e15, ...
        e5,e6,e7,e8);

    % first-layer permanent magnet
    l2 = g.addLoop(e9,e10,e11,e12);

    % second-layer permanent magnet
    l3 = g.addLoop(e15,e16,e17,e18);

    % first-layer semicircular flux barrier
    l4 = g.addLoop(e13,-e11);

    % first-layer triangular flux barrier
    l5 = g.addLoop(e2,-e9,e14);

    % second-layer semicircular flux barrier
    l6 = g.addLoop(e19,-e16);

    % second-layer triangular flux barrier
    l7 = g.addLoop(e4,-e18,e20);

    % add faces
    g.addFace(name1,l1);

    g.addFace(name2a,l2);
    g.addFace(name2b,l3);

    g.addFace(name3a,l4);
    g.addFace(name3b,l5);
    g.addFace(name3c,l6);
    g.addFace(name3d,l7);

% *********************************************************************
% generate geometry with a central radial iron rib
% *********************************************************************

else

    % add straight and circular edges

    % pole centerline
    e1 = g.addSegment(p1,p4);

    % rotor outer surface
    e2 = g.addArc(o,p4,p5,1);

    % half-pole pitch boundary
    e3 = g.addSegment(p5,p6);

    % shaft surface
    e4 = g.addArc(o,p6,p1,0);

    % first-layer permanent magnet edges
    e5 = g.addSegment(p2,p3);
    e6 = g.addSegment(p3,p8);
    e7 = g.addSegment(p8,p7);
    e8 = g.addSegment(p7,p2);

    % first-layer semicircular flux barrier
    e9 = g.addArc(p9,p8,p7,1);

    % first-layer triangular flux barrier edges
    e10 = g.addSegment(p2,p10);
    e11 = g.addSegment(p10,p3);

    % second-layer triangular flux barrier edge
    e12 = g.addSegment(p11,p12);

    % second-layer permanent magnet edges
    e13 = g.addSegment(p12,p13);
    e14 = g.addSegment(p13,p14);
    e15 = g.addSegment(p14,p15);

    % second-layer triangular flux barrier edge
    e16 = g.addSegment(p15,p11);

    % second-layer permanent magnet transverse edge
    e17 = g.addSegment(p15,p12);

    % second-layer semicircular flux barrier
    e18 = g.addArc(p16,p13,p14,1);

    % add closed loops (counterclockwise orientation)

    % rotor iron core outer boundary
    l1 = g.addLoop(e1,e2,e3,e4);

    % first-layer combined magnet and flux barrier hole
    l2 = g.addLoop(e11,e6,e9,e8,e10);

    % second-layer combined magnet and flux barrier hole
    l3 = g.addLoop(e12,e13,e18,e15,e16);

    % first-layer permanent magnet
    l4 = g.addLoop(e5,e6,e7,e8);

    % second-layer permanent magnet
    l5 = g.addLoop(e13,e14,e15,e17);

    % first-layer semicircular flux barrier
    l6 = g.addLoop(e9,-e7);

    % first-layer triangular flux barrier
    l7 = g.addLoop(e11,-e5,e10);

    % second-layer semicircular flux barrier
    l8 = g.addLoop(e18,-e14);

    % second-layer triangular flux barrier
    l9 = g.addLoop(e12,-e17,e16);

    % add faces
    g.addFace(name1,l1,l2,l3);

    g.addFace(name2a,l4);
    g.addFace(name2b,l5);

    g.addFace(name3a,l6);
    g.addFace(name3b,l7);
    g.addFace(name3c,l8);
    g.addFace(name3d,l9);

end

% *********************************************************************
% set face colors
% *********************************************************************

g.setFaceColor(name1,200,200,200);

g.setFaceColor(name2a,160,78,146);
g.setFaceColor(name2b,160,78,146);

g.setFaceColor(name3a,0,255,255);
g.setFaceColor(name3b,0,255,255);
g.setFaceColor(name3c,0,255,255);
g.setFaceColor(name3d,0,255,255);

% visualize geometry in debug mode
if debugMode

    close all;

    g.setMeshMaxLength(0.2);

    g.showSketch;
    g.showFaces;

end

end

% *********************************************************************
% local functions
% *********************************************************************

function flag = localConvexOverlap(P,Q,tol)
% Check intersection between two convex polygons
% using the separating axis theorem.
%
% Polygons that touch or have a separation smaller
% than the geometry tolerance are considered overlapping.

flag = true;

% check edge normals of both polygons
for k = 1:2

    if k == 1
        R = P;
    else
        R = Q;
    end

    % calculate polygon edges
    E = R([2:end,1],:)-R;

    for i = 1:size(E,1)

        % calculate edge length
        L = norm(E(i,:));

        if L <= tol
            continue;
        end

        % calculate unit normal vector
        n = [-E(i,2),E(i,1)]/L;

        % project both polygons onto the normal vector
        a = P*n.';
        b = Q*n.';

        % check existence of a separating axis
        if max(a)+tol < min(b) || ...
                max(b)+tol < min(a)

            flag = false;
            return;

        end

    end

end

end