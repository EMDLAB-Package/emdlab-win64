% EMDLAB: Electrical Machines Design Laboratory
% Rotor geometry template:
% inner-rotor interior permanent magnet synchronous motor (IPMSM)
% with rectangular magnets and inclined air pockets
%
% Input parameters:
%   g      : 2D geometry database
%   ID     : Rotor inner diameter [mm]
%   OD     : Rotor outer diameter [mm]
%   p      : Number of rotor poles
%   dm     : Permanent magnet thickness [mm]
%   wtrib  : Tangential iron rib thickness [mm]
%   wrrib  : Full central radial iron rib width [mm]
%            Zero removes the central radial rib
%   bm0    : Iron bridge width between adjacent poles [mm]
%   t0     : Air pocket extension below the magnet tip [mm]
%   name1  : Rotor iron core face name
%   name2  : Permanent magnet face name
%   name3  : Rotor air pocket face name
%
% The template generates one half of a rotor pole, including
% the rotor iron core, rectangular permanent magnet and air pocket.
%
% Both zero-width and nonzero-width central radial ribs are supported.
% All closed loops, including hole loops, are counterclockwise.
%
% Magnet corner coordinates are calculated analytically without
% requiring numerical optimization.

function emdlab_g2d_lib_rm_ipm3(g, ID, OD, p, dm, wtrib, wrrib, bm0, t0, name1, name2, name3)

% detect debug mode
debugMode = nargin == 0;

% default arguments for debug mode
if debugMode

    g = emdlab_g2d_db;
    ID = 50;
    OD = 90;
    p = 8;
    dm = 4;
    wtrib = 1;
    wrrib = 0;
    bm0 = 3;
    t0 = 1;
    name1 = 'rotor';
    name2 = 'magnet';
    name3 = 'rap';

end

% check number of input arguments
if ~debugMode && nargin ~= 12
    error('Invalid number of input arguments.');
end

% check input arguments
validateattributes(g,{'emdlab_g2d_db'},{'scalar'});
validateattributes(ID,{'double'},{'scalar','real','finite','positive'});
validateattributes(OD,{'double'},{'scalar','real','finite','positive'});
validateattributes(p,{'double'},{'scalar','real','finite','integer','even','>=',2});
validateattributes(dm,{'double'},{'scalar','real','finite','positive'});
validateattributes(wtrib,{'double'},{'scalar','real','finite','positive'});
validateattributes(wrrib,{'double'},{'scalar','real','finite','nonnegative'});
validateattributes(bm0,{'double'},{'scalar','real','finite','positive'});
validateattributes(t0,{'double'},{'scalar','real','finite','positive'});

validateattributes(name1,{'char'},{'row','nonempty'});
validateattributes(name2,{'char'},{'row','nonempty'});
validateattributes(name3,{'char'},{'row','nonempty'});

% check face names
if numel(unique({name1,name2,name3})) ~= 3
    error('Geometry face names must be different.');
end

% check existing geometry face names
if ~isempty(g.faces) && ...
        any(ismember({name1,name2,name3},{g.faces.name}))

    error('One or more geometry face names are already in use.');

end

% geometry database tolerance
tol = g.gtol;

% check unfeasible geometries
if ID >= OD
    error('OD must be greater than ID.');
end

% calculate rotor radii
ri = ID/2;
ro = OD/2;

% rotor pole pitch angle
alpha_p = 2*pi/p;

% half-pole pitch angle
theta = alpha_p/2;

% calculate trigonometric coefficients
c = cos(theta);
s = sin(theta);

% calculate inner radius of the tangential iron rib
r = ro-wtrib;

% check tangential iron rib thickness
if r <= ri+tol
    error('Tangential iron rib thickness is too large.');
end

if wtrib <= tol
    error('Tangential iron rib thickness is too small.');
end

% check central radial iron rib thickness
if wrrib > 0 && wrrib/2 <= tol
    error('Central radial rib width is smaller than the geometry tolerance.');
end

% check permanent magnet thickness
if dm <= tol || dm >= r-ri
    error('Invalid permanent magnet thickness.');
end

% check interpolar iron bridge width
if bm0/2 <= tol || bm0/2 >= r*s
    error('Invalid iron bridge width between adjacent poles.');
end

% check air pocket extension
if t0 <= tol
    error('Air pocket extension is too small.');
end

% define geometry point coordinates

% shaft point on the pole centerline
x1 = ri;
y1 = 0;

% rotor outer surface point on the pole centerline
x4 = ro;
y4 = 0;

% rotor outer surface point on the half-pole boundary
x5 = ro*c;
y5 = ro*s;

% shaft point on the half-pole boundary
x6 = ri*c;
y6 = ri*s;

% calculate the inclined air pocket boundary
%
% The boundary is parallel to the half-pole pitch boundary.
% Its perpendicular distance from that boundary is bm0/2.
%
% The corresponding straight-line equation is:
%
%   x*sin(theta)-y*cos(theta) = bm0/2

d = bm0/2;

% calculate intersection of the inclined boundary
% with the inner surface of the tangential iron rib

lambda9 = sqrt(r^2-d^2);

x9 = lambda9*c+d*s;
y9 = lambda9*s-d*c;

% calculate magnet-tip coordinates analytically
%
% The following geometric conditions must be satisfied:
%
%   x8-x7 = dm
%   y8 = y7
%   x8^2+y8^2 = r^2
%   x7*sin(theta)-y7*cos(theta) = bm0/2
%
% Point 8 is located to the right of point 7.
% Therefore, its perpendicular distance from the
% half-pole pitch boundary increases by dm*sin(theta).

d8 = d+dm*s;

% check intersection with the tangential rib circle
if d8 >= r
    error('Invalid permanent magnet thickness or bridge width.');
end

% calculate intersection of the shifted inclined boundary
% with the tangential rib circle
lambda8 = sqrt(r^2-d8^2);

x8 = lambda8*c+d8*s;
y8 = lambda8*s-d8*c;

% calculate inner magnet-tip corner
x7 = x8-dm;
y7 = y8;

% calculate upper permanent magnet corners
x10 = x7;
y10 = y7-t0;

x11 = x8;
y11 = y8-t0;

% calculate lower permanent magnet corners
x2 = x7;
y2 = wrrib/2;

x3 = x8;
y3 = wrrib/2;

% check calculated geometry coordinates
if any(~isfinite([x7,y7,x8,y8,x9,y9,x10,y10,x11,y11]))
    error('Invalid magnet or air pocket coordinates.');
end

% check permanent magnet clearance from the shaft
if x7 <= ri+tol
    error('Insufficient radial space between the magnet and shaft.');
end

% check permanent magnet height
if y10 <= y2+tol

    error(['Insufficient space for the permanent magnet. ', ...
        'Reduce wrrib, bm0, dm or t0.']);

end

% check permanent magnet radial thickness
if x3-x2 <= tol
    error('Permanent magnet thickness is too small.');
end

% check inclined air pocket dimensions
if y9 <= y8+tol
    error('Invalid inclined air pocket geometry.');
end

% check air pocket angular position
if atan2(y9,x9) >= theta
    error('Air pocket intersects the half-pole pitch boundary.');
end

% check permanent magnet clearance from the outer surface
if hypot(x11,y11) >= ro-tol
    error('Permanent magnet intersects the rotor outer surface.');
end

% check permanent magnet clearance from the half-pole boundary
if x10*s-y10*c <= tol
    error('Permanent magnet intersects the half-pole pitch boundary.');
end

% check inclined air pocket boundary length
if hypot(x9-x7,y9-y7) <= tol
    error('Inclined air pocket boundary is too short.');
end

% add points to the geometry database

% shaft point
p1 = g.addPoint(x1,y1);

% lower permanent magnet corners
p2 = g.addPoint(x2,y2);
p3 = g.addPoint(x3,y3);

% rotor outer surface points
p4 = g.addPoint(x4,y4);
p5 = g.addPoint(x5,y5);

% shaft point on the half-pole boundary
p6 = g.addPoint(x6,y6);

% air pocket corner points
p7 = g.addPoint(x7,y7);
p8 = g.addPoint(x8,y8);
p9 = g.addPoint(x9,y9);

% upper permanent magnet corners
p10 = g.addPoint(x10,y10);
p11 = g.addPoint(x11,y11);

% origin
o = g.addPoint(0,0);

% generate geometry without a central radial iron rib
if wrrib == 0

    % add straight and circular edges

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

    % permanent magnet and air pocket edges
    e7  = g.addSegment(p3,p11);
    e8  = g.addSegment(p11,p8);
    e9  = g.addSegment(p11,p10);
    e10 = g.addSegment(p7,p10);
    e11 = g.addSegment(p10,p2);

    % air pocket outer circular surface
    e12 = g.addArc(o,p8,p9,1);

    % inclined air pocket boundary
    e13 = g.addSegment(p9,p7);

    % add closed loops (counterclockwise orientation)

    % rotor iron core
    l1 = g.addLoop( ...
        e1,-e11,-e10,-e13,-e12,-e8,-e7, ...
        e3,e4,e5,e6);

    % permanent magnet
    l2 = g.addLoop(e2,e7,e9,e11);

    % rotor air pocket
    l3 = g.addLoop(e8,e12,e13,e10,-e9);

    % add faces
    g.addFace(name1,l1);
    g.addFace(name2,l2);
    g.addFace(name3,l3);

% generate geometry with a central radial iron rib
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

    % permanent magnet and air pocket edges
    e5  = g.addSegment(p2,p3);
    e6  = g.addSegment(p3,p11);
    e7  = g.addSegment(p11,p8);
    e8  = g.addSegment(p11,p10);
    e9  = g.addSegment(p7,p10);
    e10 = g.addSegment(p10,p2);

    % air pocket outer circular surface
    e11 = g.addArc(o,p8,p9,1);

    % inclined air pocket boundary
    e12 = g.addSegment(p9,p7);

    % add closed loops (counterclockwise orientation)

    % rotor iron core outer boundary
    l1 = g.addLoop(e1,e2,e3,e4);

    % combined permanent magnet and air pocket hole
    l2 = g.addLoop(e5,e6,e7,e11,e12,e9,e10);

    % permanent magnet
    l3 = g.addLoop(e5,e6,e8,e10);

    % rotor air pocket
    l4 = g.addLoop(e7,e11,e12,e9,-e8);

    % add faces
    g.addFace(name1,l1,l2);
    g.addFace(name2,l3);
    g.addFace(name3,l4);

end

% set face colors
g.setFaceColor(name1,200,200,200);
g.setFaceColor(name2,160,78,146);
g.setFaceColor(name3,0,255,255);

% visualize geometry in debug mode
if debugMode

    close all;

    g.showSketch;
    g.showFaces;

end

end