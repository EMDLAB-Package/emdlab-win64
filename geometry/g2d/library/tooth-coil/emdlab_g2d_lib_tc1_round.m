function [info,g] = emdlab_g2d_lib_tc1_round(g,ISD,OSD,Ns,wst,dss,bs0,hs0,tta,...
    d,d0,wall,Nw,ironName,airName,wirePrefix)
% EMDLAB_G2D_LIB_TC1_ROUND Full TC1 slot with individual solid round wires.
% EMDLAB - Electrical Machines Design Laboratory
%
%   emdlab_g2d_lib_tc1_round                 % display the example
%   [info,g] = emdlab_g2d_lib_tc1_round(g,80,125,18,6,12,5,1,20,...
%                         1.2,0.10,0.25,56,'stator','sap','wire');
%
% The geometry spans -pi/Ns to +pi/Ns, centered on the positive x-axis.
% Rotate copies by 2*pi/Ns to assemble the stator. Do not mirror this
% full pitch. Each wire is a separate solid disk, including wires whose
% cross sections intersect the slot centerline.
%
% Inputs in a common length unit, normally mm
%   g         EMDLAB geometry database, modified in place
%   ISD,OSD   Inner and outer stator diameters
%   Ns        Number of slots
%   wst       Width of the parallel-sided tooth
%   dss       Radial slot depth measured from the bore
%   bs0,hs0   Opening chord at the bore and radial opening height
%   tta       Tooth tip angle in degrees, as in TC1
%   d         Bare copper diameter
%   d0        Minimum copper surface-to-surface separation
%   wall      Minimum copper clearance from the two tooth flanks, slot
%             root and the virtual winding limit at the tooth tips
%   Nw        Required number of conductor cross sections in one full slot.
%             Must be a positive integer. No partial layout is returned.
%   ironName  Name of the connected iron region
%   airName   Name of the air pocket including the space between wires
%   wirePrefix  Face prefix, for example 'wire' gives wire1, wire2, ...
%
% Outputs
%   info.centers, info.wireNames   Coordinates and corresponding face names
%   info.count, info.copperArea    Wire count and copper area per slot
%   info.packingCount              Largest layout found before trimming
%   info.slotArea, info.fillFactor TC1 winding window area and copper fraction
%   info.minWireGap                Smallest surface gap, Inf for one wire
%   info.minWallGap                Smallest clearance to the winding limits
%   info.wireEdges                 Two shared semicircle edges per conductor
%   g                              Useful when called without arguments
%
% Air represents all non-copper slot space. Enamel and liner thickness can
% be reserved with d0 and wall but no separate dielectric faces are added.
% The search samples triangular lattices. It does not prove optimal packing.

debugMode = nargin==0;
if debugMode
    g = emdlab_g2d_db;
    ISD = 80; OSD = 125; Ns = 18;
    wst = 6; dss = 12; bs0 = 5; hs0 = 1; tta = 20;
    d = 1.2; d0 = 0.5; wall = 0.25; Nw = 30;
    ironName = 'stator'; airName = 'sap'; wirePrefix = 'wire';
else
    if nargin==15
        error('EMDLAB:Round:MissingCount','Supply Nw after wall and before the three face names.');
    end
    narginchk(16,16);
end

%% Check dimensions and naming before adding any geometry
validateattributes(g,{'emdlab_g2d_db'},{'scalar'});
dims = {ISD,OSD,Ns,wst,dss,bs0,hs0,tta,d};
for k = 1:numel(dims)
    validateattributes(dims{k},{'double'},{'scalar','finite','real','positive'});
end
validateattributes(Ns,{'double'},{'integer','>=',3});
validateattributes(tta,{'double'},{'<',90});
validateattributes(d0,{'double'},{'scalar','finite','real','nonnegative'});
validateattributes(wall,{'double'},{'scalar','finite','real','nonnegative'});
% Reject count errors before starting the lattice search or editing g.
if ~isnumeric(Nw) || ~isscalar(Nw) || ~isreal(Nw) || ~isfinite(Nw) || ...
        Nw<1 || fix(Nw)~=Nw || double(Nw)>flintmax
    error('EMDLAB:Round:InvalidCount','Nw must be a finite positive integer per slot.');
end
Nw = double(Nw);
ironName = convertStringsToChars(ironName);
airName = convertStringsToChars(airName);
wirePrefix = convertStringsToChars(wirePrefix);
if ~all(cellfun(@isvarname,{ironName,airName,wirePrefix}))
    error('EMDLAB:Round:Name','Use valid MATLAB identifiers for all face names.');
end

%% Recover the upper TC1 tooth profile and reflect it about the slot axis
Ri = ISD/2;
Ro = OSD/2;
Rs = Ri+dss;
half = pi/Ns;
b = wst/2;
tol = max(g.gtol,128*eps(Ro));
if Ro-Rs<=tol || dss-hs0<=tol || bs0>=2*Ri*sin(half) || ...
        b>=Rs*sin(half) || min([wst,bs0,hs0,d])<=4*tol
    error('EMDLAB:Round:Dimensions','Check yoke, opening, tooth width and wire diameter.');
end
theta = asin(bs0/(2*Ri));
u = [cos(theta),sin(theta)];
p1 = Ri*u;
p2 = (Ri+hs0)*u;
% The tooth flank lies on dot(normal,p) = wst/2.
normal = [sin(half),-cos(half)];
tipAngle = theta+pi/2-deg2rad(tta);
tip = [cos(tipAngle),sin(tipAngle)];
den = dot(normal,tip);
if abs(den)<1e-12
    error('EMDLAB:Round:Parallel','The tip and flank are parallel.');
end
travel = (b-dot(normal,p2))/den;
p3 = p2+travel*tip;
R3 = norm(p3);
a3 = atan2(p3(2),p3(1));
a4 = half-asin(b/Rs);
if travel<=tol || R3<=Ri+hs0+tol || R3>=Rs-tol || ...
        a3<=theta || a3>=a4 || Ri*(half-theta)<=tol
    error('EMDLAB:Round:Tip','The TC1 tip does not meet the flank inside the slot.');
end
p4 = Rs*[cos(a4),sin(a4)];
axisTooth = [cos(half),sin(half)];
upper = [p1;p2;p3;p4;Ri*axisTooth;Ro*axisTooth];
lower = upper.*[1 -1];

%% Pack the full TC1 winding window, excluding the slot mouth
% A small positive reserve prevents tangent circles and zero-width air
% channels if zero clearance is requested. Report actual clearances below.
radius = d/2;
guard = 8*tol;
pitch = d+d0+guard;
margin = radius+wall+guard;
[xy,rotation] = packWindow(R3,Rs,half,b,margin,pitch);
packingCount = size(xy,1);
if Nw>packingCount
    error('EMDLAB:Round:InsufficientSpace', ...
        ['Requested %d wires per slot. The packing search found room for %d ' ...
         'with d=%.6g, d0=%.6g and wall=%.6g. No geometry was added.'], ...
         Nw,packingCount,d,d0,wall);
end
% For a partially filled slot, keep a compact group near the middle of
% the window. Removing unused sites preserves all pairwise clearances.
% Break equal-distance ties consistently by x and then y coordinates.
if Nw<packingCount
    distance = hypot(xy(:,1)-(R3+Rs)/2,xy(:,2));
    [~,order] = sortrows([distance,xy],[1 2 3]);
    xy = xy(order(1:Nw),:);
end
% Radial order makes conductor selection repeatable across calls.
[~,idx] = sortrows([hypot(xy(:,1),xy(:,2)),xy(:,2)],[1 2]);
xy = xy(idx,:);
N = size(xy,1);
wireNames = arrayfun(@(k) [wirePrefix,num2str(k)],1:N,'UniformOutput',false);
names = [{ironName,airName},wireNames];
if numel(unique(names))~=numel(names) || ~all(cellfun(@isvarname,names)) || ...
        any(ismember(names,{g.faces.name}))
    error('EMDLAB:Round:Names','Face names must be distinct, valid and unused.');
end

% Independent checks in physical coordinates. The two flank normals
% have unit length, so their signed distances need no further scaling.
rho = hypot(xy(:,1),xy(:,2));
flank = xy(:,1)*sin(half)-abs(xy(:,2))*cos(half)-b;
minWall = min([rho-R3;Rs-rho;flank])-radius;
minGap = inf;
for k = 1:N-1
    delta = xy(k+1:end,:)-xy(k,:);
    minGap = min(minGap,min(hypot(delta(:,1),delta(:,2)))-d);
end
if minWall<wall || minGap<d0
    error('EMDLAB:Round:Clearance','A clearance check failed before geometry creation.');
end

%% Construct one full pitch with shared edges and CCW outer loops
origin = g.addPoint(0,0);
U = zeros(1,6);
L = zeros(1,6);
for k = 1:6
    U(k) = g.addPoint(upper(k,:));
    L(k) = g.addPoint(lower(k,:));
end
% Follow the slot wall from upper bore to lower bore through the root.
% The upper and lower halves share one continuous clockwise root arc.
side = [g.addSegment(U(1),U(2)),g.addSegment(U(2),U(3)),...
        g.addSegment(U(3),U(4)),g.addArc(origin,U(4),L(4),0),...
        g.addSegment(L(4),L(3)),g.addSegment(L(3),L(2)),...
        g.addSegment(L(2),L(1))];
back = [g.addArc(origin,L(1),L(5),0),g.addSegment(L(5),L(6)),...
        g.addArc(origin,L(6),U(6),1),g.addSegment(U(6),U(5)),...
        g.addArc(origin,U(5),U(1),0)];
ironLoop = g.addLoop(side,back);
mouth = g.addArc(origin,U(1),L(1),0);
airLoop = g.addLoop(mouth,-fliplr(side));

% The first loop of the air face is its outline. EMDLAB reverses all
% subsequent loops when extracting holes. Reuse each CCW disk loop as
% an air hole so copper and air share exactly the same mesh edges.
wireLoops = zeros(1,N);
wireEdges = zeros(N,2);
for k = 1:N
    wireEdges(k,:) = g.addCircle(xy(k,1),xy(k,2),radius);
    wireLoops(k) = g.addLoop(wireEdges(k,:));
end
g.addFace(ironName,ironLoop);
g.addFace(airName,airLoop,wireLoops);
g.setFaceColor(ironName,190,197,204);
g.setFaceColor(airName,190,236,252);
for k = 1:N
    g.addFace(wireNames{k},wireLoops(k));
    g.setFaceColor(wireNames{k},215,113,47);
end

%% Geometric fill factor based on the original TC1 coil region
% Integrate 2*r*(half-asin(b/r)) from the tooth-tip radius to the root.
primitive = @(r) r.^2.*(half-asin(b./r))-b*sqrt(r.^2-b^2);
info.slotArea = primitive(Rs)-primitive(R3);
info.copperArea = N*pi*radius^2;
info.fillFactor = info.copperArea/info.slotArea;
info.count = N;
info.requestedCount = Nw;
info.packingCount = packingCount;
info.centers = xy;
info.wireNames = wireNames;
info.wireEdges = wireEdges;
info.slotEdges = side;
info.minWireGap = minGap;
info.minWallGap = minWall;
info.latticeAngleDeg = rotation;
info.pitch = pitch;
info.innerLimit = R3;
info.rootRadius = Rs;
info.diameter = d;
if debugMode
    g.setMeshMaxLength(0.7);
    g.setEdgeMeshMaxLength(reshape(wireEdges,1,[]),pi*d/24);
    fprintf('%d wires per slot, copper fill %.2f%%\n',N,100*info.fillFactor);
    g.showSketch;
    g.showFaces;
end
end

function [best,angle] = packWindow(ri,ro,a,b,m,h)
% Search triangular lattices at 12 orientations and 100 offsets each.
% h is the center pitch. m includes the wire radius and wall allowance.
% Shrinking the outer radius and offsetting both flanks gives exact
% whole-disk containment. Increasing the inner radius protects the mouth.
best = zeros(0,2);
angle = 0;
rMax = ro-m;
rMin = ri+m;
if rMax<rMin || rMax*sin(a)<b+m, return; end
% Always include a valid axial point for a nearly single-wire window.
anchor = [0.5*(rMax+max(rMin,(b+m)/sin(a))),0];
best = anchor;
maxAngle = a-asin((b+m)/rMax);
ymax = rMax*sin(maxAngle);
xmin = rMin*cos(maxAngle);
corners = [xmin -ymax;xmin ymax;rMax -ymax;rMax ymax]-anchor;
% Row vectors of the primitive lattice cell have equal length and
% enclose 60 degrees. Offsets cover one cell without repeated endpoints.
for deg = 0:5:55
    basis = h*[1 0;0.5 sqrt(3)/2]*[cosd(deg) sind(deg);-sind(deg) cosd(deg)];
    index = corners/basis;
    lo = floor(min(index,[],1))-1;
    hi = ceil(max(index,[],1))+1;
    [i,j] = ndgrid(lo(1):hi(1),lo(2):hi(2));
    base = [i(:),j(:)]*basis+anchor;
    for u = 0:9
        for v = 0:9
            p = base+([u v]/10)*basis;
            r = hypot(p(:,1),p(:,2));
            side = p(:,1)*sin(a)-abs(p(:,2))*cos(a)-b;
            keep = r>=rMin & r<=rMax & side>=m;
            if nnz(keep)>size(best,1)
                best = p(keep,:);
                angle = deg;
            end
        end
    end
end
end
