% EMDLAB: Electrical Machines Design Laboratory
% Rotor geometry template:
% inner-rotor interior permanent magnet synchronous motor (IPMSM)
% with rectangular magnets and semicircular air pockets
%
% Input parameters:
%   g      : 2D geometry database
%   ID     : Rotor inner diameter [mm]
%   OD     : Rotor outer diameter [mm]
%   p      : Number of rotor poles
%   dm     : Permanent magnet thickness [mm]
%   wtrib  : Minimum tangential iron rib thickness [mm]
%   wrrib  : Full central radial iron rib width [mm]
%            Zero removes the central radial rib
%   bm0    : Iron bridge width between adjacent poles [mm]
%   name1  : Rotor iron core face name
%   name2  : Permanent magnet face name
%   name3  : Rotor air pocket face name
%
% The template generates one half of a rotor pole, including:
%   - Rotor iron core
%   - Rectangular permanent magnet
%   - Semicircular air pocket at the magnet tip
%
% The radius of the semicircular air pocket is equal to half
% of the permanent magnet thickness.
%
% Both zero-width and nonzero-width central radial ribs
% are supported.
%
% All closed loops, including hole loops, are counterclockwise.
%
% Geometry coordinates are calculated analytically without
% requiring polynomial root calculations.

function emdlab_g2d_lib_rm_ipm9(g, ID, OD, p, dm, wtrib, wrrib, bm0, name1, name2, name3)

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
    name1 = 'rotor';
    name2 = 'magnet';
    name3 = 'rap';

end

% check number of input arguments
if ~debugMode && nargin ~= 11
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

validateattributes(dm,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(wtrib,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(wrrib,{'double'}, ...
    {'scalar','real','finite','nonnegative'});

validateattributes(bm0,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(name1,{'char'},{'row','nonempty'});
validateattributes(name2,{'char'},{'row','nonempty'});
validateattributes(name3,{'char'},{'row','nonempty'});

% check geometry face names
faceNames = {name1,name2,name3};

if numel(unique(faceNames)) ~= 3
    error('Geometry face names must be different.');
end

% check existing geometry face names
if ~isempty(g.faces) && ...
        any(ismember(faceNames,{g.faces.name}))

    error('One or more geometry face names are already in use.');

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

% rotor pole pitch angle
alpha_p = 2*pi/p;

% half-pole pitch angle
theta = alpha_p/2;

% calculate trigonometric coefficients
c = cos(theta);
s = sin(theta);

% unit vector parallel to the half-pole boundary
up = [c,s];

% normal vector of the half-pole boundary
np = [s,-c];

% calculate radius of the semicircular air pocket
ra = dm/2;

% calculate inner radius of the tangential iron rib
r = ro-wtrib;

% calculate half-width of the central radial iron rib
yrib = wrrib/2;

% check tangential iron rib thickness
if wtrib <= tol || r <= ri+tol
    error('Invalid tangential iron rib thickness.');
end

% check permanent magnet thickness
if ra <= tol || dm >= r-ri
    error('Invalid permanent magnet thickness.');
end

% check central radial iron rib width
if wrrib > 0 && yrib <= tol
    error('Central radial iron rib width is too small.');
end

% check interpolar iron bridge width
if bm0/2 <= tol
    error('Iron bridge width between adjacent poles is too small.');
end

% calculate radial position of the air pocket center
%
% The semicircular air pocket is internally tangent
% to the circle defining the tangential iron rib.
%
% Therefore:
%
%   norm(P9) + ra = ro-wtrib

rc = r-ra;

% calculate perpendicular distance of the air pocket
% center from the half-pole pitch boundary
%
% The air pocket is tangent to a line parallel to
% the half-pole boundary at a distance bm0/2.
%
% Therefore:
%
%   dot(P9,np) = bm0/2+ra

d = bm0/2+ra;

% check available space for the semicircular air pocket
if rc <= tol || d >= rc
    error(['Insufficient space for the semicircular air pocket. ', ...
        'Reduce dm, wtrib or bm0.']);
end

% calculate the air pocket center analytically
%
% The following conditions must be satisfied:
%
%   norm(P9) = rc
%   dot(P9,np) = d
%
% The positive intersection is selected.

lambda9 = sqrt((rc-d)*(rc+d));

P9 = lambda9*up+d*np;

x9 = P9(1);
y9 = P9(2);

% define rotor boundary point coordinates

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

% calculate upper permanent magnet corners
% these points also define the semicircular air pocket

x7 = x9-ra;
y7 = y9;

x8 = x9+ra;
y8 = y9;

% calculate lower permanent magnet corners
x2 = x7;
y2 = yrib;

x3 = x8;
y3 = yrib;

% collect calculated geometry coordinates
P = [x1,y1;
     x2,y2;
     x3,y3;
     x4,y4;
     x5,y5;
     x6,y6;
     x7,y7;
     x8,y8;
     x9,y9];

% check calculated geometry coordinates
if any(~isfinite(P(:)))
    error('Invalid permanent magnet or air pocket coordinates.');
end

% check permanent magnet height
if y9 <= yrib+tol

    error(['Insufficient space for the permanent magnet. ', ...
        'Reduce wrrib, dm, wtrib or bm0.']);

end

% check permanent magnet clearance from the shaft
if hypot(x2,y2) <= ri+tol
    error('Permanent magnet intersects the shaft surface.');
end

% check semicircular air pocket clearance from the shaft
if hypot(x7,y7) <= ri+tol
    error('Semicircular air pocket intersects the shaft surface.');
end

% check permanent magnet thickness
if x3-x2 <= tol
    error('Permanent magnet thickness is too small.');
end

% check permanent magnet clearance from the rotor rim
if hypot(x8,y8) >= ro-tol
    error('Permanent magnet intersects the rotor outer surface.');
end

% check permanent magnet clearance from the half-pole boundary
clearance = P([2,3,7,8],:)*np.';

if any(clearance <= tol)
    error('Permanent magnet intersects the half-pole boundary.');
end

% check minimum tangential iron rib thickness
if ro-(norm(P9)+ra) <= tol
    error('Insufficient tangential iron rib thickness.');
end

% check minimum interpolar iron bridge thickness
if dot(P9,np)-ra <= tol
    error('Insufficient iron bridge width between adjacent poles.');
end

% add points to the geometry database

% origin
o = g.addPoint(0,0);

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

% upper permanent magnet corners
p7 = g.addPoint(x7,y7);
p8 = g.addPoint(x8,y8);

% semicircular air pocket center
p9 = g.addPoint(x9,y9);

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

    % permanent magnet edges
    e7 = g.addSegment(p3,p8);
    e8 = g.addSegment(p8,p7);
    e9 = g.addSegment(p7,p2);

    % semicircular air pocket edge
    e10 = g.addArc(p9,p8,p7,1);

    % add closed loops (counterclockwise orientation)

    % rotor iron core
    l1 = g.addLoop( ...
        e1,-e9,-e10,-e7,e3,e4,e5,e6);

    % permanent magnet
    l2 = g.addLoop(e2,e7,e8,e9);

    % semicircular air pocket
    l3 = g.addLoop(-e8,e10);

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

    % permanent magnet edges
    e5 = g.addSegment(p2,p3);
    e6 = g.addSegment(p3,p8);
    e7 = g.addSegment(p8,p7);
    e8 = g.addSegment(p7,p2);

    % semicircular air pocket edge
    e9 = g.addArc(p9,p8,p7,1);

    % add closed loops (counterclockwise orientation)

    % rotor iron core outer boundary
    l1 = g.addLoop(e1,e2,e3,e4);

    % combined permanent magnet and air pocket hole
    l2 = g.addLoop(e5,e6,e9,e8);

    % permanent magnet
    l3 = g.addLoop(e5,e6,e7,e8);

    % semicircular air pocket
    l4 = g.addLoop(e9,-e7);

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

    g.setMeshMaxLength(0.2);

    g.showSketch;
    g.showFaces;

end

end