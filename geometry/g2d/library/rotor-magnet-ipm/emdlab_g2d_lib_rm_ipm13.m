% EMDLAB: Electrical Machines Design Laboratory
% Rotor geometry template:
% multilayer interior permanent magnet synchronous motor (IPMSM)
% with central and inclined rectangular permanent magnets
%
% Input parameters:
%   g       : EMDLAB 2D geometry database
%   ID      : Rotor inner diameter [mm]
%   OD      : Rotor outer diameter [mm]
%   poles   : Number of rotor poles
%   Kair    : Ratio of total barrier thickness to radial rotor build
%   g_wry   : Successive iron layer thickness ratios
%   g_dm    : Successive flux barrier thickness ratios
%   g_wm    : Successive central section width ratios
%   wrribs  : Full central radial rib widths [mm]
%             Zero removes the corresponding central radial rib
%   wtrib   : Tangential iron rib thickness [mm]
%   name1   : Rotor iron core face name
%   name2   : Permanent magnet face name prefix
%   name3   : Flux barrier face name prefix
%
% Number of flux barrier layers:
%   Nfb = numel(g_wry)
%
% Required vector lengths:
%   numel(g_wry)  = Nfb
%   numel(g_dm)   = Nfb-1
%   numel(g_wm)   = Nfb
%   numel(wrribs) = Nfb
%
% For a single flux barrier layer, g_dm must be empty.
%
% Each flux barrier layer contains:
%   - Central rectangular permanent magnet
%   - Inclined rectangular permanent magnet
%   - Three air pockets
%
% Permanent magnet face names:
%   [name2,'c',num2str(i)]
%   [name2,'s',num2str(i)]
%
% Both open and enclosed flux barriers are supported.
%
% All closed loops, including hole loops, are counterclockwise.

function emdlab_g2d_lib_rm_ipm13(g, ID, OD, poles, Kair, ...
    g_wry, g_dm, g_wm, wrribs, wtrib, name1, name2, name3)

% detect debug mode
debugMode = nargin == 0;

% default arguments for debug mode
if debugMode

    g = emdlab_g2d_db;
    ID = 40;
    OD = 90;
    poles = 4;

    Kair = 0.35;

    g_wry = [1,1,1];
    g_dm = [1,1];
    g_wm = [0.5,0.65,0.55];

    wrribs = [0,1,0];
    wtrib = 1;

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

validateattributes(poles,{'double'}, ...
    {'scalar','real','finite','integer','even','>=',4});

validateattributes(Kair,{'double'}, ...
    {'scalar','real','finite','>',0,'<',1});

validateattributes(g_wry,{'double'}, ...
    {'row','real','finite','positive','nonempty'});

if ~isempty(g_dm)

    validateattributes(g_dm,{'double'}, ...
        {'row','real','finite','positive'});

end

validateattributes(g_wm,{'double'}, ...
    {'row','real','finite','positive','nonempty'});

validateattributes(wrribs,{'double'}, ...
    {'row','real','finite','nonnegative','nonempty'});

validateattributes(wtrib,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(name1,{'char'},{'row','nonempty'});
validateattributes(name2,{'char'},{'row','nonempty'});
validateattributes(name3,{'char'},{'row','nonempty'});

% geometry database tolerance
tol = g.gtol;

% number of flux barrier layers
Nfb = numel(g_wry);

% check parameter vector lengths
if numel(g_dm) ~= Nfb-1
    error('The length of g_dm must be Nfb-1.');
end

if numel(g_wm) ~= Nfb
    error('The length of g_wm must be Nfb.');
end

if numel(wrribs) ~= Nfb
    error('The length of wrribs must be Nfb.');
end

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
alpha_p = 2*pi/poles;

% calculate half-pole pitch angle
theta = alpha_p/2;

% calculate inner radius of the tangential iron rib
rt = ro-wtrib;

% check tangential iron rib thickness
if wtrib <= tol || rt <= ri+tol
    error('Invalid tangential iron rib thickness.');
end

% detect flux barriers with central radial ribs
hasRib = wrribs > 0;

% check nonzero radial rib widths
if any(wrribs(hasRib)/2 <= tol)
    error('One or more radial ribs are too small.');
end

% calculate unit vector parallel to the pole boundary
u = [cos(theta),sin(theta)];

% calculate unit normal vector directed toward
% the inner side of the inclined flux barrier
v = [-sin(theta),cos(theta)];

% calculate unit normal vector of the pole boundary
np = [sin(theta),-cos(theta)];

% calculate radial thickness of iron layers
gv_wry = localWidths(g_wry,build*(1-Kair));

% calculate radial thickness of flux barrier layers
gv_dm = localWidths(g_dm,build*Kair);

% check minimum layer thicknesses
if any(gv_wry <= tol)
    error('One or more iron layers are too thin.');
end

if any(gv_dm <= tol)
    error('One or more flux barrier layers are too thin.');
end

% calculate radial positions of flux barrier layers
xa = ri+cumsum(gv_wry(1:Nfb)) + ...
    [0,cumsum(gv_dm(1:end-1))];

xb = xa+gv_dm;

% check radial position of the outermost flux barrier
if xb(end) >= rt-tol

    error(['Insufficient space between the outermost ', ...
        'flux barrier and the tangential iron rib.']);

end

% calculate maximum width of the first central section
wm_max = 2*xb(1)*tan(theta);

% calculate central section widths
%
% The first value is relative to wm_max.
% Subsequent values are relative to the previous width.

wm = wm_max*cumprod(g_wm);

% check central section widths
if any(~isfinite(wm)) || any(wm <= tol)
    error('Invalid central flux barrier widths.');
end

% define central magnet placement ratios
%
% 10 percent: lower air pocket
% 80 percent: central permanent magnet
% 10 percent: upper air pocket

ratioC = [0.1,0.8,0.1];

% define inclined magnet placement ratios
%
% 20 percent: lower air pocket
% 60 percent: inclined permanent magnet
% 20 percent: upper air pocket

ratioS = [0.2,0.6,0.2];

% allocate geometry data
layers = cell(1,Nfb);

% allocate polygon representations for feasibility checks
polygons = cell(1,Nfb);

% *********************************************************************
% calculate flux barrier and magnet coordinates
% *********************************************************************

for i = 1:Nfb

    % radial thickness of the current flux barrier
    d = gv_dm(i);

    % half-width of the central radial rib
    yrib = wrribs(i)/2;

    % height of the central flux barrier section
    h = wm(i)/2;

    % lower inner flux barrier corner
    A = [xa(i),yrib];

    % lower outer flux barrier corner
    B = [xb(i),yrib];

    % outer junction between central and inclined sections
    C = [xb(i),yrib+h];

    % calculate outer tip of the inclined flux barrier
    [D,Ls] = localRayCircle(C,u,rt,tol);

    % calculate inner junction between central and
    % inclined flux barrier sections
    F = [xa(i), ...
        yrib+h+d/tan((pi/2+theta)/2)];

    % calculate inner tip of the inclined flux barrier
    E = localRayCircle(F,u,rt,tol);

    % calculate central permanent magnet corners
    %
    % C1 and C2 are on the outer vertical boundary.
    % C3 and C4 are on the inner vertical boundary.

    C1 = B+[0,ratioC(1)*h];

    C2 = B+[0,sum(ratioC(1:2))*h];

    C3 = C1+[-d,0];

    C4 = C2+[-d,0];

    % calculate inclined permanent magnet corners
    %
    % S1 and S2 are on the outer inclined boundary.
    % S3 and S4 are on the inner inclined boundary.

    S1 = C+ratioS(1)*Ls*u;

    S2 = C+sum(ratioS(1:2))*Ls*u;

    S3 = S1+d*v;

    S4 = S2+d*v;

    % collect calculated geometry coordinates
    P = [A;
         B;
         C;
         D;
         E;
         F;
         C1;
         C2;
         C3;
         C4;
         S1;
         S2;
         S3;
         S4];

    % check calculated geometry coordinates
    if ~isreal(P) || any(~isfinite(P(:)))

        error('Invalid coordinates in flux barrier layer %d.',i);

    end

    % check central magnet and air pocket lengths
    if any(ratioC*h <= tol)

        error(['Central magnet or air pocket is too ', ...
            'small in flux barrier layer %d.'],i);

    end

    % check inclined magnet and air pocket lengths
    if any(ratioS*Ls <= tol)

        error(['Inclined magnet or air pocket is too ', ...
            'small in flux barrier layer %d.'],i);

    end

    % check clearance from the shaft surface
    if min(P(:,1)) <= ri+tol

        error(['Insufficient shaft clearance in ', ...
            'flux barrier layer %d.'],i);

    end

    % check clearance from the rotor outer surface
    if any(hypot(P(:,1),P(:,2)) >= ro-tol)

        error('Flux barrier layer %d intersects the rotor rim.',i);

    end

    % check clearance from the half-pole pitch boundary
    if any(P*np.' <= tol)

        error(['Flux barrier layer %d intersects ', ...
            'the half-pole pitch boundary.'],i);

    end

    % check clearance from the pole centerline
    if any(P(:,2) < -tol)

        error('Flux barrier layer %d crosses the pole centerline.',i);

    end

    % check angular order of the flux barrier tip
    thetaD = atan2(D(2),D(1));
    thetaE = atan2(E(2),E(1));

    if thetaD <= 0 || ...
            (thetaE-thetaD)*rt <= tol || ...
            thetaE >= theta

        error('Invalid circular tip in flux barrier layer %d.',i);

    end

    % check inner inclined boundary point order
    tF = dot(F,u);
    tS3 = dot(S3,u);
    tS4 = dot(S4,u);
    tE = dot(E,u);

    if tS3-tF <= tol || ...
            tS4-tS3 <= tol || ...
            tE-tS4 <= tol

        error(['Invalid inclined magnet position in ', ...
            'flux barrier layer %d.'],i);

    end

    % check inner central boundary point order
    if C3(2)-A(2) <= tol || ...
            C4(2)-C3(2) <= tol || ...
            F(2)-C4(2) <= tol

        error(['Invalid central magnet position in ', ...
            'flux barrier layer %d.'],i);

    end

    % check magnet thicknesses
    if abs(norm(C1-C3)-d) > max(tol,1e-10*d) || ...
            abs(norm(S1-S3)-d) > max(tol,1e-10*d)

        error('Invalid magnet thickness in layer %d.',i);

    end

    % store layer coordinates
    layers{i} = P;

    % sample the circular flux barrier tip
    ta = linspace(thetaD,thetaE,65).';

    arcPoints = rt*[cos(ta),sin(ta)];

    % create polygon representation of the flux barrier
    polygons{i} = [A;
                   B;
                   C;
                   arcPoints;
                   F];

    % check flux barrier area and orientation
    if localSignedArea(polygons{i}) <= tol^2

        error('Invalid flux barrier area in layer %d.',i);

    end

end

% *********************************************************************
% check intersection between flux barrier layers
% *********************************************************************

for i = 1:Nfb-1

    for j = i+1:Nfb

        if localPolygonsIntersect( ...
                polygons{i},polygons{j},tol)

            error(['Flux barrier layers %d and %d ', ...
                'intersect or touch each other.'],i,j);

        end

    end

end

% *********************************************************************
% check geometry face names
% *********************************************************************

faceNames = cell(1,1+5*Nfb);
faceNames{1} = name1;

for i = 1:Nfb

    k = 1+5*(i-1);

    faceNames{k+1} = [name2,'c',num2str(i)];
    faceNames{k+2} = [name2,'s',num2str(i)];

    faceNames{k+3} = [name3,num2str(3*i-2)];
    faceNames{k+4} = [name3,num2str(3*i-1)];
    faceNames{k+5} = [name3,num2str(3*i)];

end

if numel(unique(faceNames)) ~= numel(faceNames)
    error('Geometry face names must be different.');
end

% *********************************************************************
% construct geometry
% *********************************************************************

% origin
o = g.addPoint(0,0);

% rotor boundary points
pShaft1 = g.addPoint(ri,0);
pRim1   = g.addPoint(ro,0);

pRim2 = g.addPoint( ...
    ro*cos(theta),ro*sin(theta));

pShaft2 = g.addPoint( ...
    ri*cos(theta),ri*sin(theta));

% initialize rotor centerline boundary
axisEdges = [];

% initialize enclosed flux barrier loops
holeLoops = [];

% initialize current point on the pole centerline
pAxis = pShaft1;

% construct flux barrier layers
for i = 1:Nfb

    % retrieve calculated coordinates
    P = layers{i};

    % add flux barrier corner points
    pA = g.addPoint(P(1,1),P(1,2));
    pB = g.addPoint(P(2,1),P(2,2));
    pC = g.addPoint(P(3,1),P(3,2));
    pD = g.addPoint(P(4,1),P(4,2));
    pE = g.addPoint(P(5,1),P(5,2));
    pF = g.addPoint(P(6,1),P(6,2));

    % add central permanent magnet corner points
    pC1 = g.addPoint(P(7,1),P(7,2));
    pC2 = g.addPoint(P(8,1),P(8,2));
    pC3 = g.addPoint(P(9,1),P(9,2));
    pC4 = g.addPoint(P(10,1),P(10,2));

    % add inclined permanent magnet corner points
    pS1 = g.addPoint(P(11,1),P(11,2));
    pS2 = g.addPoint(P(12,1),P(12,2));
    pS3 = g.addPoint(P(13,1),P(13,2));
    pS4 = g.addPoint(P(14,1),P(14,2));

    % add lower flux barrier boundary
    s1 = g.addSegment(pA,pB);

    % add outer central section boundary
    s2 = zeros(1,3);

    s2(1) = g.addSegment(pB,pC1);
    s2(2) = g.addSegment(pC1,pC2);
    s2(3) = g.addSegment(pC2,pC);

    % add outer inclined section boundary
    s3 = zeros(1,3);

    s3(1) = g.addSegment(pC,pS1);
    s3(2) = g.addSegment(pS1,pS2);
    s3(3) = g.addSegment(pS2,pD);

    % add circular flux barrier tip
    s4 = g.addArc(o,pD,pE,1);

    % add inner inclined section boundary
    s5 = zeros(1,3);

    s5(1) = g.addSegment(pE,pS4);
    s5(2) = g.addSegment(pS4,pS3);
    s5(3) = g.addSegment(pS3,pF);

    % add inner central section boundary
    s6 = zeros(1,3);

    s6(1) = g.addSegment(pF,pC4);
    s6(2) = g.addSegment(pC4,pC3);
    s6(3) = g.addSegment(pC3,pA);

    % add central magnet transverse edges
    sm1 = g.addSegment(pC1,pC3);
    sm2 = g.addSegment(pC2,pC4);

    % add inclined magnet transverse edges
    sm3 = g.addSegment(pS1,pS3);
    sm4 = g.addSegment(pS2,pS4);

    % *****************************************************************
    % add closed loops (counterclockwise orientation)
    % *****************************************************************

    % lower air pocket
    lair1 = g.addLoop( ...
        s1,s2(1),sm1,s6(3));

    % intermediate air pocket
    lair2 = g.addLoop( ...
        s2(3),s3(1),sm3, ...
        s5(3),s6(1),-sm2);

    % upper air pocket
    lair3 = g.addLoop( ...
        s3(3),s4,s5(1),-sm4);

    % central permanent magnet
    lm1 = g.addLoop( ...
        s2(2),sm2,s6(2),-sm1);

    % inclined permanent magnet
    lm2 = g.addLoop( ...
        s3(2),sm4,s5(2),-sm3);

    % *****************************************************************
    % add permanent magnet and air pocket faces
    % *****************************************************************

    % define face names
    nameC = [name2,'c',num2str(i)];
    nameS = [name2,'s',num2str(i)];

    nameA1 = [name3,num2str(3*i-2)];
    nameA2 = [name3,num2str(3*i-1)];
    nameA3 = [name3,num2str(3*i)];

    % add permanent magnet faces
    g.addFace(nameC,lm1);
    g.addFace(nameS,lm2);

    % add air pocket faces
    g.addFace(nameA1,lair1);
    g.addFace(nameA2,lair2);
    g.addFace(nameA3,lair3);

    % set permanent magnet colors
    g.setFaceColor(nameC,170,218,24);
    g.setFaceColor(nameS,170,218,24);

    % set air pocket colors
    g.setFaceColor(nameA1,0,255,255);
    g.setFaceColor(nameA2,0,255,255);
    g.setFaceColor(nameA3,0,255,255);

    % *****************************************************************
    % construct rotor iron boundary
    % *****************************************************************

    % flux barrier boundary in counterclockwise orientation
    fbEdges = [s1,s2,s3,s4,s5,s6];

    if hasRib(i)

        % enclosed flux barrier
        %
        % The complete flux barrier is an internal
        % hole in the rotor iron face.

        holeLoops(end+1) = g.addLoop(fbEdges);

    else

        % open flux barrier
        %
        % The lower boundary s1 lies on the pole
        % centerline and is excluded from the iron loop.
        %
        % The remaining flux barrier edges are traversed
        % in reverse order as part of the iron boundary.

        % add iron segment before the flux barrier
        eLink = g.addSegment(pAxis,pA);

        % append the flux barrier detour
        axisEdges = [axisEdges,eLink, ...
            -fliplr(fbEdges(2:end))];

        % update current point on the pole centerline
        pAxis = pB;

    end

end

% *********************************************************************
% complete rotor iron boundary
% *********************************************************************

% remaining pole centerline segment
eLast = g.addSegment(pAxis,pRim1);

% rotor outer surface
eRim = g.addArc(o,pRim1,pRim2,1);

% half-pole pitch boundary
eSide = g.addSegment(pRim2,pShaft2);

% shaft surface
eShaft = g.addArc(o,pShaft2,pShaft1,0);

% rotor iron outer boundary
lrOuter = g.addLoop( ...
    axisEdges,eLast,eRim,eSide,eShaft);

% add rotor iron face
if isempty(holeLoops)

    % all flux barriers are open
    g.addFace(name1,lrOuter);

else

    % one or more enclosed flux barriers exist
    g.addFace(name1,lrOuter,holeLoops);

end

% set rotor iron color
g.setFaceColor(name1,200,200,200);

% visualize geometry in debug mode
if debugMode

    close all;

    g.showSketch;
    g.showFaces;

end

end

% *********************************************************************
% local functions
% *********************************************************************

function w = localWidths(ratios,total)
% calculate normalized layer thicknesses using successive ratios
%
% Logarithmic formulation avoids overflow caused by
% repeated multiplication of large ratios.

z = [0,cumsum(log(ratios))];

z = z-max(z);

w = exp(z);

w = total*w/sum(w);

end

% *********************************************************************

function [Q,t] = localRayCircle(P,u,r,tol)
% calculate forward intersection between a ray and a circle
%
% Ray:
%   Q = P+t*u
%
% Circle:
%   norm(Q) = r
%
% The direction vector u must have unit length.

if norm(P) >= r-tol
    error('Ray starting point is outside the available circle.');
end

B = dot(P,u);
C = dot(P,P)-r^2;

D = B^2-C;

if D <= 0
    error('Invalid ray-circle intersection.');
end

% select positive intersection
t = -B+sqrt(D);

if t <= tol
    error('Ray-circle intersection distance is too small.');
end

Q = P+t*u;

end

% *********************************************************************

function A = localSignedArea(P)
% calculate signed area of a closed polygon

Q = P([2:end,1],:);

A = 0.5*sum( ...
    P(:,1).*Q(:,2)-Q(:,1).*P(:,2));

end

% *********************************************************************

function flag = localPolygonsIntersect(P,Q,tol)
% check polygon overlap and boundary intersections

flag = false;

% check whether vertices of P are inside Q
[in,on] = inpolygon( ...
    P(:,1),P(:,2),Q(:,1),Q(:,2));

if any(in | on)
    flag = true;
    return;
end

% check whether vertices of Q are inside P
[in,on] = inpolygon( ...
    Q(:,1),Q(:,2),P(:,1),P(:,2));

if any(in | on)
    flag = true;
    return;
end

% check intersection between polygon edges
Np = size(P,1);
Nq = size(Q,1);

for i = 1:Np

    A = P(i,:);
    B = P(mod(i,Np)+1,:);

    for j = 1:Nq

        C = Q(j,:);
        D = Q(mod(j,Nq)+1,:);

        if localSegmentsIntersect(A,B,C,D,tol)

            flag = true;
            return;

        end

    end

end

end

% *********************************************************************

function flag = localSegmentsIntersect(A,B,C,D,tol)
% check intersection or near-contact between two segments

flag = false;

% bounding box rejection
if any(max(A,B)+tol < min(C,D)) || ...
        any(max(C,D)+tol < min(A,B))

    return;

end

u = B-A;
v = D-C;

% check proper intersection
d1 = localCross(u,C-A);
d2 = localCross(u,D-A);

d3 = localCross(v,A-C);
d4 = localCross(v,B-C);

if ((d1 > 0 && d2 < 0) || ...
        (d1 < 0 && d2 > 0)) && ...
        ((d3 > 0 && d4 < 0) || ...
        (d3 < 0 && d4 > 0))

    flag = true;
    return;

end

% check touching and nearly touching segments
dmin = min([ ...
    localPointSegmentDistance(A,C,D), ...
    localPointSegmentDistance(B,C,D), ...
    localPointSegmentDistance(C,A,B), ...
    localPointSegmentDistance(D,A,B)]);

flag = dmin <= tol;

end

% *********************************************************************

function d = localPointSegmentDistance(P,A,B)
% calculate Euclidean distance from a point to a segment

u = B-A;

L2 = dot(u,u);

if L2 == 0

    d = norm(P-A);
    return;

end

t = dot(P-A,u)/L2;

t = max(0,min(1,t));

d = norm(P-(A+t*u));

end

% *********************************************************************

function c = localCross(a,b)
% calculate scalar cross product of two 2D vectors

c = a(1)*b(2)-a(2)*b(1);

end