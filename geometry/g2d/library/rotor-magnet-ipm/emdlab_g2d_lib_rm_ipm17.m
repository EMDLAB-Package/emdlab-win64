% EMDLAB: Electrical Machines Design Laboratory
% Rotor geometry template:
% inner-rotor double-layer interior permanent magnet synchronous
% motor (IPMSM) with V-shaped permanent magnets and an additional
% semicircular flux barrier near the shaft surface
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
%   d1      : Perpendicular positioning distance of the second
%             flux barrier relative to the first magnet [mm]
%   d2      : Radial distance between the shaft surface and
%             the additional semicircular flux barrier [mm]
%   hD      : Diameter of the additional semicircular
%             flux barrier [mm]
%             Zero removes the additional flux barrier
%   name1   : Rotor iron core face name
%   name2   : Permanent magnet face name prefix
%   name3   : Flux barrier face name prefix
%
% The template generates one half of a rotor pole, including:
%   - Rotor iron core
%   - Two inclined rectangular permanent magnets
%   - Two semicircular magnet-tip flux barriers
%   - Two triangular inner flux barriers
%   - One optional semicircular flux barrier near the shaft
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
%   [name3,'5'] : Additional semicircular flux barrier
%
% Both zero-width and nonzero-width central radial ribs
% are supported.
%
% All semicircular arcs are constructed using two quarter arcs.
%
% All closed loops, including hole loops, are counterclockwise.

function emdlab_g2d_lib_rm_ipm17(g, ID, OD, p, dm1, dm2, ...
    alpha_v, g_v, wtrib, wrrib, d0, d1, d2, hD, ...
    name1, name2, name3)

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

    d0 = 6;
    d1 = 5;
    d2 = 3;
    hD = 8;

    name1 = 'rotor';
    name2 = 'magnet';
    name3 = 'rap';

end

% check number of input arguments
if ~debugMode && nargin ~= 17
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

validateattributes(d2,{'double'}, ...
    {'scalar','real','finite','nonnegative'});

validateattributes(hD,{'double'}, ...
    {'scalar','real','finite','nonnegative'});

validateattributes(name1,{'char'},{'row','nonempty'});
validateattributes(name2,{'char'},{'row','nonempty'});
validateattributes(name3,{'char'},{'row','nonempty'});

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

% rotor pole pitch angle
alpha_p = 2*pi/p;

% half-pole pitch angle
theta = alpha_p/2;

% unit vector parallel to the half-pole boundary
up = [cos(theta),sin(theta)];

% unit normal vector directed toward the pole centerline
np = [sin(theta),-cos(theta)];

% calculate inner radius of the tangential iron rib
rt = ro-wtrib;

% calculate half-width of the central radial iron rib
yrib = wrrib/2;

% detect central radial rib
hasRib = wrrib > 0;

% detect additional semicircular flux barrier
hasD = hD > 0;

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

% check central radial rib thickness
if hasRib && yrib <= tol
    error('Central radial iron rib width is too small.');
end

% check interpolar iron bridge thickness
if d0/2 <= tol
    error('Interpolar iron bridge thickness is too small.');
end

% check interlayer positioning distance
if d1 <= tol
    error('Interlayer positioning distance is too small.');
end

% *********************************************************************
% check geometry face names
% *********************************************************************

magnetNames = { ...
    [name2,'1'], ...
    [name2,'2']};

airNames = cell(1,4+hasD);

for i = 1:numel(airNames)
    airNames{i} = [name3,num2str(i)];
end

faceNames = [{name1},magnetNames,airNames];

if numel(unique(faceNames)) ~= numel(faceNames)
    error('Geometry face names must be different.');
end

% *********************************************************************
% calculate permanent magnet opening angles
% *********************************************************************

% preserve the original second-layer angle limitation
alpha_v2 = max(alpha_v,min(alpha_v*g_v,179));

% convert opening angles to radians
a1 = deg2rad(alpha_v);
a2 = deg2rad(alpha_v2);

% first-layer unit vectors
u1 = [cos(a1/2),sin(a1/2)];
v1 = [sin(a1/2),-cos(a1/2)];

% second-layer unit vectors
u2 = [cos(a2/2),sin(a2/2)];
v2 = [sin(a2/2),-cos(a2/2)];

% *********************************************************************
% calculate first-layer flux barrier center
% *********************************************************************

% radius of the semicircular flux barrier
ra1 = dm1/2;

% radial position of the flux barrier center
rc1 = rt-ra1;

% perpendicular distance from the half-pole boundary
h1 = d0/2+ra1;

% check available space
if rc1 <= tol || h1 >= rc1

    error(['Insufficient space for the first-layer ', ...
        'semicircular flux barrier.']);

end

% calculate first-layer flux barrier center analytically
C1 = sqrt((rc1-h1)*(rc1+h1))*up+h1*np;

% calculate first-layer magnet and flux barrier coordinates
L1 = localMagnetLayer(C1,u1,v1,dm1,yrib,tol);

% *********************************************************************
% calculate second-layer flux barrier center
% *********************************************************************

% radius of the second semicircular flux barrier
ra2 = dm2/2;

% radial position of the second flux barrier center
rc2 = rt-ra2;

% The original positioning equation is:
%
%   y = y3 + tan(a1/2)*(x-x3) ...
%       - (d1+ra2)/cos(a1/2)
%
% In vector form:
%
%   dot(C2-L1.B,v1) = d1+ra2
%
% Therefore, the original perpendicular positioning
% distance can be preserved without solving a quadratic.

h2 = dot(L1.B,v1)+d1+ra2;

% check available space
if rc2 <= tol || abs(h2) >= rc2

    error(['Insufficient space for the second-layer ', ...
        'semicircular flux barrier. Adjust d1.']);

end

% calculate second-layer flux barrier center analytically
C2 = sqrt((rc2-h2)*(rc2+h2))*u1+h2*v1;

% calculate second-layer magnet and flux barrier coordinates
L2 = localMagnetLayer(C2,u2,v2,dm2,yrib,tol);

% *********************************************************************
% check magnet layer geometry
% *********************************************************************

localCheckLayer(L1,ri,ro,np,yrib,tol,1);
localCheckLayer(L2,ri,ro,np,yrib,tol,2);

% check radial ordering at the pole centerline
if L2.A(1)-L1.B(1) <= tol

    error(['Insufficient separation between the two ', ...
        'magnet layers near the pole centerline.']);

end

% check intersection between magnet layers
if localConvexOverlap(L1.polygon,L2.polygon,tol)

    error(['The two permanent magnet layers or their ', ...
        'flux barriers intersect.']);

end

% *********************************************************************
% calculate additional semicircular flux barrier
% *********************************************************************

if hasD

    % radius of the additional flux barrier
    raD = hD/2;

    % check flux barrier diameter
    if raD <= tol
        error('Additional flux barrier diameter is too small.');
    end

    % check shaft clearance
    if d2 <= tol

        error(['The additional flux barrier must have ', ...
            'positive clearance from the shaft.']);

    end

    % check rotor outer surface clearance
    if ri+d2+hD >= ro-tol

        error(['The additional flux barrier intersects ', ...
            'the rotor outer surface.']);

    end

    % lower endpoint on the half-pole boundary
    D1 = (ri+d2)*up;

    % semicircular flux barrier center
    DC = (ri+d2+raD)*up;

    % upper endpoint on the half-pole boundary
    D2 = (ri+d2+hD)*up;

    % midpoint of the semicircular arc
    DM = DC+raD*np;

    % check clearance from the pole centerline
    if DC(2)-raD*cos(theta) <= tol

        error(['The additional flux barrier intersects ', ...
            'the pole centerline.']);

    end

    % sample the additional semicircular flux barrier
    t = linspace(0,pi,257).';

    polygonD = DC+raD*( ...
        -cos(t)*up+sin(t)*np);

    % check intersection with first magnet layer
    if localConvexOverlap( ...
            polygonD,L1.polygon,tol)

        error(['The additional flux barrier intersects ', ...
            'the first magnet layer.']);

    end

    % check intersection with second magnet layer
    if localConvexOverlap( ...
            polygonD,L2.polygon,tol)

        error(['The additional flux barrier intersects ', ...
            'the second magnet layer.']);

    end

end

% *********************************************************************
% add rotor boundary points
% *********************************************************************

% origin
o = g.addPoint(0,0);

% shaft surface on the pole centerline
p1 = g.addPoint(ri,0);

% rotor outer surface on the pole centerline
p4 = g.addPoint(ro,0);

% rotor outer surface on the half-pole boundary
p5 = g.addPoint(ro*up(1),ro*up(2));

% shaft surface on the half-pole boundary
p6 = g.addPoint(ri*up(1),ri*up(2));

% *********************************************************************
% construct permanent magnet layers
% *********************************************************************

% construct first-layer permanent magnet and flux barriers
E1 = localAddLayer(g,L1, ...
    magnetNames{1},airNames{1},airNames{2});

% construct second-layer permanent magnet and flux barriers
E2 = localAddLayer(g,L2, ...
    magnetNames{2},airNames{3},airNames{4});

% *********************************************************************
% construct rotor pole centerline boundary
% *********************************************************************

holeLoops = [];

if hasRib

    % both magnet layers are enclosed internal holes
    axisEdges = g.addSegment(p1,p4);

    % add first-layer hole
    holeLoops(1) = g.addLoop(E1.boundary);

    % add second-layer hole
    holeLoops(2) = g.addLoop(E2.boundary);

else

    % both magnet layers are open at the pole centerline
    %
    % Their lower edges must not be included in the
    % rotor iron boundary.

    % iron segment before the first magnet layer
    eLink1 = g.addSegment(p1,E1.pA);

    % iron segment between the two magnet layers
    eLink2 = g.addSegment(E1.pB,E2.pA);

    % iron segment after the second magnet layer
    eLink3 = g.addSegment(E2.pB,p4);

    % construct the centerline boundary with two detours
    axisEdges = [ ...
        eLink1, ...
        -fliplr(E1.boundary(2:end)), ...
        eLink2, ...
        -fliplr(E2.boundary(2:end)), ...
        eLink3];

end

% *********************************************************************
% construct rotor outer surface
% *********************************************************************

eRim = g.addArc(o,p4,p5,1);

% *********************************************************************
% construct half-pole pitch boundary
% *********************************************************************

if hasD

    % add additional flux barrier points
    pD1 = g.addPoint(D1(1),D1(2));
    pDC = g.addPoint(DC(1),DC(2));
    pD2 = g.addPoint(D2(1),D2(2));
    pDM = g.addPoint(DM(1),DM(2));

    % add half-pole boundary segments
    eSide1 = g.addSegment(p5,pD2);
    eSide2 = g.addSegment(pD1,p6);

    % add diameter of the semicircular flux barrier
    eDiameter = g.addSegment(pD2,pD1);

    % add two quarter-circle arcs
    %
    % Counterclockwise orientation:
    % pD1 -> pDM -> pD2

    eArc1 = g.addArc(pDC,pD1,pDM,1);
    eArc2 = g.addArc(pDC,pDM,pD2,1);

    % add additional flux barrier loop
    lD = g.addLoop(eArc1,eArc2,eDiameter);

    % add additional flux barrier face
    g.addFace(airNames{5},lD);

    % construct rotor half-pole boundary
    %
    % The semicircular flux barrier is open at the
    % half-pole boundary and is therefore incorporated
    % into the outer rotor iron loop.

    sideEdges = [ ...
        eSide1,-eArc2,-eArc1,eSide2];

else

    % no additional semicircular flux barrier
    sideEdges = g.addSegment(p5,p6);

end

% *********************************************************************
% construct shaft surface
% *********************************************************************

eShaft = g.addArc(o,p6,p1,0);

% *********************************************************************
% add rotor iron face
% *********************************************************************

% rotor iron outer boundary
lr = g.addLoop( ...
    axisEdges,eRim,sideEdges,eShaft);

% add rotor iron face with or without internal holes
if isempty(holeLoops)

    g.addFace(name1,lr);

else

    g.addFace(name1,lr,holeLoops);

end

% *********************************************************************
% set face colors
% *********************************************************************

% rotor iron core
g.setFaceColor(name1,200,200,200);

% permanent magnets
for i = 1:numel(magnetNames)
    g.setFaceColor(magnetNames{i},160,78,146);
end

% flux barriers
for i = 1:numel(airNames)
    g.setFaceColor(airNames{i},0,255,255);
end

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

function L = localMagnetLayer(C,u,v,dm,yrib,tol)
% Calculate the coordinates of one permanent magnet layer.
%
% Each layer consists of a rectangular permanent magnet,
% a semicircular outer flux barrier and a triangular
% inner flux barrier.
%
% Point definitions:
%
%   A : Inner corner on the radial rib boundary
%   B : Lower outer magnet corner
%   T : Lower inner magnet corner
%   U : Upper outer magnet corner
%   V : Upper inner magnet corner
%   C : Semicircular flux barrier center
%   M : Semicircular flux barrier arc midpoint

% semicircular flux barrier radius
ra = dm/2;

% upper permanent magnet corners
U = C+ra*v;
V = C-ra*v;

% permanent magnet length
Lm = (U(2)-yrib)/u(2);

if Lm <= tol
    error('Invalid permanent magnet length.');
end

% lower permanent magnet corners
B = U-Lm*u;
B(2) = yrib;

T = B-dm*v;

% inner triangular flux barrier corner
A = [T(1),yrib];

% semicircular flux barrier midpoint
M = C+ra*u;

% check triangular flux barrier dimensions
if B(1)-A(1) <= tol || T(2)-A(2) <= tol
    error('Triangular flux barrier is too small.');
end

% sample semicircular flux barrier
t = linspace(0,pi,257).';

arcPoints = C+ra*(cos(t)*v+sin(t)*u);

% store layer coordinates
L.A = A;
L.B = B;
L.T = T;
L.U = U;
L.V = V;
L.C = C;
L.M = M;

% store layer dimensions
L.ra = ra;
L.dm = dm;
L.Lm = Lm;

% store convex envelope in counterclockwise orientation
L.polygon = [A;B;arcPoints;T];

end

% *********************************************************************

function localCheckLayer(L,ri,ro,np,yrib,tol,index)
% Check geometric feasibility of one magnet layer.

P = [L.A;
     L.B;
     L.T;
     L.U;
     L.V;
     L.C;
     L.M];

% check coordinate validity
if ~isreal(P) || any(~isfinite(P(:)))
    error('Invalid coordinates in magnet layer %d.',index);
end

% check permanent magnet thickness
if abs(norm(L.U-L.V)-L.dm) > max(tol,1e-10*L.dm)

    error('Invalid magnet thickness in layer %d.',index);

end

% check permanent magnet length
if abs(norm(L.U-L.B)-L.Lm) > max(tol,1e-10*L.Lm)

    error('Invalid magnet length in layer %d.',index);

end

% check shaft clearance
%
% This is a conservative sufficient condition.

if min(P(:,1)) <= ri+tol

    error(['Insufficient shaft clearance in ', ...
        'magnet layer %d.'],index);

end

% check rotor outer surface clearance
if any(hypot(P(:,1),P(:,2)) >= ro-tol)

    error('Magnet layer %d intersects the rotor rim.',index);

end

% check half-pole boundary clearance
if any(P*np.' <= tol)

    error(['Magnet layer %d intersects the ', ...
        'half-pole boundary.'],index);

end

% check radial rib boundary
if any(P(:,2) < yrib-tol)

    error('Invalid radial rib geometry in layer %d.',index);

end

% check complete circular envelope clearance from shaft
if norm(L.C)-L.ra <= ri+tol

    error('Flux barrier %d intersects the shaft.',index);

end

% check complete circular envelope clearance from rim
if norm(L.C)+L.ra >= ro-tol

    error('Flux barrier %d intersects the rotor rim.',index);

end

% check complete circular envelope clearance
% from the half-pole boundary
if dot(L.C,np)-L.ra <= tol

    error('Flux barrier %d intersects the pole boundary.',index);

end

% check semicircular flux barrier position
if L.C(2)-L.ra <= yrib+tol

    error('Invalid semicircular flux barrier in layer %d.',index);

end

end

% *********************************************************************

function E = localAddLayer(g,L,nameM,nameA1,nameA2)
% Construct one magnet layer using shared geometry edges.
%
% All loops are counterclockwise.

% add points
pA = g.addPoint(L.A(1),L.A(2));
pB = g.addPoint(L.B(1),L.B(2));
pT = g.addPoint(L.T(1),L.T(2));
pU = g.addPoint(L.U(1),L.U(2));
pV = g.addPoint(L.V(1),L.V(2));
pC = g.addPoint(L.C(1),L.C(2));
pM = g.addPoint(L.M(1),L.M(2));

% add lower flux barrier boundary
e1 = g.addSegment(pA,pB);

% add outer permanent magnet longitudinal edge
e2 = g.addSegment(pB,pU);

% add two quarter-circle flux barrier arcs
e3 = g.addArc(pC,pU,pM,1);
e4 = g.addArc(pC,pM,pV,1);

% add inner permanent magnet longitudinal edge
e5 = g.addSegment(pV,pT);

% add inner triangular flux barrier edge
e6 = g.addSegment(pT,pA);

% add upper permanent magnet transverse edge
e7 = g.addSegment(pU,pV);

% add lower permanent magnet transverse edge
e8 = g.addSegment(pT,pB);

% add permanent magnet loop
lm = g.addLoop(e2,e7,e5,e8);

% add semicircular outer flux barrier loop
la1 = g.addLoop(e3,e4,-e7);

% add triangular inner flux barrier loop
la2 = g.addLoop(e1,-e8,e6);

% add faces
g.addFace(nameM,lm);
g.addFace(nameA1,la1);
g.addFace(nameA2,la2);

% store complete flux barrier boundary
E.boundary = [e1,e2,e3,e4,e5,e6];

% store lower boundary points
E.pA = pA;
E.pB = pB;

end

% *********************************************************************

function flag = localConvexOverlap(P,Q,tol)
% Check overlap between two convex polygonal envelopes
% using the separating axis theorem.
%
% Touching polygons are considered overlapping.

flag = true;

% check edge normals of both polygons
for k = 1:2

    if k == 1
        R = P;
    else
        R = Q;
    end

    % calculate polygon edges
    edges = R([2:end,1],:)-R;

    for i = 1:size(edges,1)

        % calculate edge length
        Le = norm(edges(i,:));

        if Le <= tol
            continue;
        end

        % calculate unit normal vector
        n = [-edges(i,2),edges(i,1)]/Le;

        % project polygons onto the normal vector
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