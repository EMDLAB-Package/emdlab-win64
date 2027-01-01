% EMDLAB: Electrical Machines Design Laboratory
% Rotor geometry template:
% inner-rotor interior permanent magnet synchronous motor (IPMSM)
% with central and inclined rectangular permanent magnets
%
% Input parameters:
%   g      : EMDLAB 2D geometry database
%   ID     : Rotor inner diameter [mm]
%   OD     : Rotor outer diameter [mm]
%   p      : Number of rotor poles
%   dm     : Permanent magnet thickness [mm]
%   wsm    : Inclined permanent magnet length [mm]
%   w1     : Interpolar iron bridge width [mm]
%   w2     : Iron separation between magnets and flux barriers [mm]
%   w3     : Intermediate flux barrier extension length [mm]
%   w4     : Minimum tangential iron rib thickness [mm]
%   name1  : Rotor iron core face name
%   name2  : Permanent magnet face name prefix
%   name3  : Flux barrier face name prefix
%
% The template generates one half of a rotor pole, including:
%   - Rotor iron core
%   - Central rectangular permanent magnet
%   - Inclined rectangular permanent magnet
%   - Intermediate flux barrier
%   - Semicircular outer flux barrier
%
% Permanent magnet face names:
%   [name2,'1']
%   [name2,'2']
%
% Flux barrier face names:
%   [name3,'1']
%   [name3,'2']
%
% All closed loops, including hole loops, are counterclockwise.
%
% Geometry coordinates are calculated analytically without
% requiring polynomial root calculations or numerical optimization.

function emdlab_g2d_lib_rm_ipm15(g, ID, OD, p, dm, ...
    wsm, w1, w2, w3, w4, name1, name2, name3)

% detect debug mode
debugMode = nargin == 0;

% default arguments for debug mode
if debugMode

    g = emdlab_g2d_db;
    ID = 40;
    OD = 100;
    p = 6;
    dm = 4;
    wsm = 10;
    w1 = 4;
    w2 = 0.6;
    w3 = 1;
    w4 = 1;

    name1 = 'rotor';
    name2 = 'magnet';
    name3 = 'rap';

end

% check number of input arguments
if ~debugMode && nargin ~= 13
    error('Invalid number of input arguments.');
end

% check input arguments
validateattributes(g,{'emdlab_g2d_db'},{'scalar'});

validateattributes(ID,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(OD,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(p,{'double'}, ...
    {'scalar','real','finite','integer','even','>=',4});

validateattributes(dm,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(wsm,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(w1,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(w2,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(w3,{'double'}, ...
    {'scalar','real','finite','nonnegative'});

validateattributes(w4,{'double'}, ...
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

% check geometry face names
faceNames = {name1,name2a,name2b,name3a,name3b};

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

% calculate trigonometric coefficients
c = cos(theta);
s = sin(theta);

% unit vector parallel to the half-pole boundary
u = [c,s];

% unit normal vector directed toward the pole centerline
v = [s,-c];

% unit vector for intermediate flux barrier extension
%
% Equivalent to rotating -u by pi/2-alpha_p.

q = [-s,-c];

% calculate radius of the semicircular flux barrier
ra = dm/2;

% calculate inner radius of the tangential iron rib
rt = ro-w4;

% check tangential iron rib thickness
if w4 <= tol || rt <= ri+tol
    error('Invalid tangential iron rib thickness.');
end

% check permanent magnet thickness
if ra <= tol || dm+w4 >= build
    error('Invalid permanent magnet thickness.');
end

% check inclined permanent magnet length
if wsm <= tol
    error('Inclined permanent magnet length is too small.');
end

% check interpolar iron bridge thickness
if w1/2 <= tol
    error('Interpolar iron bridge thickness is too small.');
end

% check iron separation thickness
if w2 <= tol
    error('Iron separation thickness is too small.');
end

% calculate radial position of the semicircular
% flux barrier center
%
% The semicircular flux barrier is internally tangent
% to the circle defining the tangential iron rib.

rc = rt-ra;

% calculate perpendicular distance of the flux barrier
% center from the half-pole boundary

d = w1/2+ra;

% check available space for the semicircular flux barrier
if rc <= tol || d >= rc

    error(['Insufficient space for the outer flux barrier. ', ...
        'Reduce dm, w1 or w4.']);

end

% calculate semicircular flux barrier center analytically
%
% The following conditions must be satisfied:
%
%   norm(P17) = rc
%   dot(P17,v) = d

lambda = sqrt((rc-d)*(rc+d));

P17 = lambda*u+d*v;

% *********************************************************************
% calculate rotor boundary coordinates
% *********************************************************************

% shaft point on the pole centerline
P1 = [ri,0];

% rotor outer surface point on the pole centerline
P4 = [ro,0];

% rotor outer surface point on the half-pole boundary
P5 = ro*u;

% shaft point on the half-pole boundary
P6 = ri*u;

% *********************************************************************
% calculate inclined permanent magnet coordinates
% *********************************************************************

% upper permanent magnet corners
%
% These points also define the diameter of the
% semicircular outer flux barrier.

P7 = P17+ra*v;
P8 = P17-ra*v;

% lower permanent magnet corners
%
% The inclined permanent magnet length is wsm.

P9  = P8-wsm*u;
P10 = P7-wsm*u;

% *********************************************************************
% calculate intermediate flux barrier coordinates
% *********************************************************************

% upper intermediate flux barrier corners
%
% The distance from the inclined permanent magnet
% to the intermediate flux barrier is w2.

P14 = P10-w2*u;
P15 = P9-w2*u;

% lower outer intermediate flux barrier corner
P13 = P14+w3*q;

% lower inner intermediate flux barrier corner
P16 = P13-[dm,0];

% *********************************************************************
% calculate central permanent magnet coordinates
% *********************************************************************

% upper permanent magnet corners
%
% The distance between the central permanent magnet
% and the intermediate flux barrier is w2.

P11 = P13-[0,w2];
P12 = P16-[0,w2];

% lower permanent magnet corners
%
% These points are located on the pole centerline.

P2 = [P12(1),0];
P3 = [P11(1),0];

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
     P16;
     P17];

% check coordinate validity
if ~isreal(P) || any(~isfinite(P(:)))
    error('Invalid permanent magnet or flux barrier coordinates.');
end

% check central permanent magnet height
if P11(2) <= tol || P12(2) <= tol

    error(['Insufficient height for the central permanent ', ...
        'magnet. Reduce wsm, w2 or w3.']);

end

% check central permanent magnet thickness
if P3(1)-P2(1) <= tol
    error('Invalid central permanent magnet thickness.');
end

% check central permanent magnet thickness accuracy
if abs(norm(P3-P2)-dm) > max(tol,1e-10*dm)
    error('Invalid central permanent magnet thickness.');
end

% check inclined permanent magnet thickness accuracy
if abs(norm(P7-P8)-dm) > max(tol,1e-10*dm) || ...
        abs(norm(P9-P10)-dm) > max(tol,1e-10*dm)

    error('Invalid inclined permanent magnet thickness.');

end

% check inclined permanent magnet length accuracy
if abs(norm(P7-P10)-wsm) > max(tol,1e-10*wsm) || ...
        abs(norm(P8-P9)-wsm) > max(tol,1e-10*wsm)

    error('Invalid inclined permanent magnet length.');

end

% check clearance from the shaft surface
%
% This is a conservative sufficient condition.

idx = [2,3,7:16];

if min(P(idx,1)) <= ri+tol

    error(['Insufficient clearance between the magnet ', ...
        'assembly and the shaft.']);

end

% check clearance from the rotor outer surface
if any(hypot(P(idx,1),P(idx,2)) >= ro-tol)

    error(['Permanent magnet or flux barrier intersects ', ...
        'the rotor outer surface.']);

end

% check clearance from the half-pole boundary
if any(P(idx,:)*v.' <= tol)

    error(['Permanent magnet or flux barrier intersects ', ...
        'the half-pole pitch boundary.']);

end

% check clearance from the pole centerline
if any(P(7:16,2) <= tol)

    error(['Permanent magnet or flux barrier intersects ', ...
        'the pole centerline.']);

end

% check semicircular flux barrier clearance from shaft
if norm(P17)-ra <= ri+tol
    error('Semicircular flux barrier intersects the shaft.');
end

% check tangential iron rib thickness
if ro-(norm(P17)+ra) <= tol
    error('Insufficient tangential iron rib thickness.');
end

% check interpolar iron bridge thickness
if dot(P17,v)-ra <= tol
    error('Insufficient interpolar iron bridge thickness.');
end

% check semicircular flux barrier position
if P17(2)-ra <= tol
    error('Invalid semicircular flux barrier position.');
end

% *********************************************************************
% detect special intermediate flux barrier configuration
% *********************************************************************

% For w3 = 0, points 13 and 14 coincide.
% The intermediate flux barrier becomes triangular.
%
% Avoid creating a zero-length edge between these points.

triangularBarrier = w3 <= tol;

if triangularBarrier

    P13 = P14;
    P16 = P13-[dm,0];

    P11 = P13-[0,w2];
    P12 = P16-[0,w2];

    P2 = [P12(1),0];
    P3 = [P11(1),0];

    % update calculated coordinates
    P(2,:)  = P2;
    P(3,:)  = P3;
    P(11,:) = P11;
    P(12,:) = P12;
    P(13,:) = P13;
    P(16,:) = P16;

end

% check intermediate flux barrier orientation
if triangularBarrier

    Q = [P14;
         P15;
         P16];

else

    Q = [P13;
         P14;
         P15;
         P16];

end

Qnext = Q([2:end,1],:);

areaFB = 0.5*sum( ...
    Q(:,1).*Qnext(:,2)-Qnext(:,1).*Q(:,2));

if areaFB <= tol^2
    error('Invalid intermediate flux barrier geometry.');
end

% check intermediate flux barrier edge lengths
if any(hypot(Qnext(:,1)-Q(:,1), ...
        Qnext(:,2)-Q(:,2)) <= tol)

    error('Intermediate flux barrier contains a short edge.');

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

% central permanent magnet corners
p2  = g.addPoint(P2(1),P2(2));
p3  = g.addPoint(P3(1),P3(2));
p11 = g.addPoint(P11(1),P11(2));
p12 = g.addPoint(P12(1),P12(2));

% inclined permanent magnet corners
p7  = g.addPoint(P7(1),P7(2));
p8  = g.addPoint(P8(1),P8(2));
p9  = g.addPoint(P9(1),P9(2));
p10 = g.addPoint(P10(1),P10(2));

% intermediate flux barrier corners
p14 = g.addPoint(P14(1),P14(2));
p15 = g.addPoint(P15(1),P15(2));
p16 = g.addPoint(P16(1),P16(2));

if triangularBarrier

    % points 13 and 14 coincide
    p13 = p14;

else

    p13 = g.addPoint(P13(1),P13(2));

end

% semicircular flux barrier center
p17 = g.addPoint(P17(1),P17(2));

% *********************************************************************
% add straight and circular edges
% *********************************************************************

% edges on the pole centerline
e1 = g.addSegment(p1,p2);
e2 = g.addSegment(p2,p3);
e3 = g.addSegment(p3,p4);

% rotor outer surface
e4 = g.addArc(o,p4,p5,1);

% half-pole pitch boundary
e5 = g.addSegment(p5,p6);

% shaft surface
e6 = g.addArc(o,p6,p1,0);

% central permanent magnet edges
e7 = g.addSegment(p3,p11);
e8 = g.addSegment(p11,p12);
e9 = g.addSegment(p12,p2);

% intermediate flux barrier edges
%
% Edge e10 is omitted for w3 = 0.

if ~triangularBarrier

    e10 = g.addSegment(p13,p14);

end

e11 = g.addSegment(p14,p15);
e12 = g.addSegment(p15,p16);
e13 = g.addSegment(p16,p13);

% inclined permanent magnet edges
e14 = g.addSegment(p7,p8);
e15 = g.addSegment(p8,p9);
e16 = g.addSegment(p9,p10);
e17 = g.addSegment(p10,p7);

% semicircular outer flux barrier edge
e18 = g.addArc(p17,p7,p8,1);

% *********************************************************************
% add closed loops (counterclockwise orientation)
% *********************************************************************

% rotor iron core outer boundary
%
% The central permanent magnet is open at the
% pole centerline and is therefore incorporated
% into the outer rotor iron boundary.

l1 = g.addLoop( ...
    e1,-e9,-e8,-e7,e3,e4,e5,e6);

% intermediate flux barrier hole
if triangularBarrier

    % triangular intermediate flux barrier
    l2 = g.addLoop(e11,e12,e13);

else

    % quadrilateral intermediate flux barrier
    l2 = g.addLoop(e10,e11,e12,e13);

end

% combined inclined magnet and outer flux barrier hole
l3 = g.addLoop(e17,e18,e15,e16);

% central permanent magnet
l4 = g.addLoop(e2,e7,e8,e9);

% inclined permanent magnet
l5 = g.addLoop(e14,e15,e16,e17);

% semicircular outer flux barrier
l6 = g.addLoop(e18,-e14);

% *********************************************************************
% add faces
% *********************************************************************

% rotor iron core
g.addFace(name1,l1,l2,l3);

% permanent magnet faces
g.addFace(name2a,l4);
g.addFace(name2b,l5);

% flux barrier faces
g.addFace(name3a,l2);
g.addFace(name3b,l6);

% *********************************************************************
% set face colors
% *********************************************************************

g.setFaceColor(name1,200,200,200);

g.setFaceColor(name2a,160,78,146);
g.setFaceColor(name2b,160,78,146);

g.setFaceColor(name3a,0,255,255);
g.setFaceColor(name3b,0,255,255);

% visualize geometry in debug mode
if debugMode

    close all;

    g.setMeshMaxLength(0.2);

    g.showSketch;
    g.showFaces;

end

end