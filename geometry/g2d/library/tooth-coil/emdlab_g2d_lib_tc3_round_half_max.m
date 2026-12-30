function [info,g] = emdlab_g2d_lib_tc3_round_half_max(g,ISD,OSD,Ns,wst,dss,bs0,hs0,tta,...
    d,d0,wall,ironName,airName,wirePrefix,armGap,buildBoth)
% EMDLAB_G2D_LIB_TC3_ROUND_HALF_MAX Find the densest sampled TC3 arm layout.
% EMDLAB - Electrical Machines Design Laboratory
%
%   emdlab_g2d_lib_tc3_round_half_max                 % display the example
%   [info,g] = emdlab_g2d_lib_tc3_round_half_max(g,80,125,36,3,12,2.4,0.5,20,...
%                         0.8,0.10,0.20,'stator','sap','wire',0.30,false);
%
% By default the x-axis is the slot centerline and the geometry spans
% 0 to pi/Ns. All wires are complete disks above the centerline.
% Set buildBoth=true to create both arms in a single full pitch with one
% connected iron face and one air face. Each wire remains independently
% addressable. Names wireA1 and wireB1 denote mirror partners. A and B
% label spatial groups only. Assign electrical phases and polarities later.
%
% Inputs in a common length unit, normally mm
%   g         EMDLAB geometry database, modified in place
%   ISD,OSD   Inner and outer stator diameters
%   Ns        Number of slots
%   wst       Width of the parallel-sided tooth
%   dss       Radial slot depth measured from the bore
%   bs0,hs0   Opening chord at the bore and radial opening height
%   tta       Tooth tip angle in degrees, as in TC3
%   d         Bare copper diameter
%   d0        Minimum copper surface-to-surface separation
%   wall      Minimum copper clearance from the two tooth flanks, slot
%             root and the virtual winding limit at the tooth tips
%   ironName  Name of the connected iron region
%   airName   Name of the air pocket including the space between wires
%   wirePrefix  Prefix for conductor names, for example 'wire'
%   armGap    Optional minimum copper-to-copper gap across the slot axis.
%             Defaults to d0. The larger of armGap and d0 is enforced.
%   buildBoth Optional logical flag. Default false creates the half only.
%
% Outputs
%   info.centers, info.wireNames   Coordinates and corresponding face names
%   info.count, info.copperArea    Wire count and copper area in model
%   info.Nw, info.wiresPerArm      Largest sampled count per arm
%   info.wiresPerFullSlot          Twice info.Nw, even in half-slot mode
%   info.packingCount              Alias for info.Nw for TC3 compatibility
%   info.armArea, info.slotArea    Winding area per arm and per full slot
%   info.fillFactor                Copper fraction in either arm
%   info.armA, info.armB           Cell arrays of generated conductor names
%   info.minArmGap                 Gap to the mirrored arm, even in half mode
%   info.minWireGap                Smallest surface gap, Inf for one disk
%   info.minWallGap                Smallest clearance to the winding limits
%   info.bottomCenter, info.bottomRadius  TC3 tangent circle in model units
%   info.rootRadius                Distance from bore center to deepest point
%   info.wireEdges                 Two shared semicircle edges per conductor
%   g                              Useful when called without arguments
%
% Air represents all non-copper slot space. Enamel and liner thickness can
% be reserved with d0 and wall but no separate dielectric faces are added.
% The search samples triangular lattices. It does not prove optimal packing.

debugMode = nargin==0;
if debugMode
    g = emdlab_g2d_db;
    ISD = 80; OSD = 125; Ns = 36;
    wst = 3; dss = 15; bs0 = 2.4; hs0 = 0.5; tta = 20;
    d = 0.6; d0 = 0.2; wall = 0.20;
    armGap = 0.30; buildBoth = false;
    ironName = 'stator'; airName = 'sap'; wirePrefix = 'wire';
else
    narginchk(15,17);
    if nargin<16, armGap = d0; end
    if nargin<17, buildBoth = false; end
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
validateattributes(armGap,{'double'},{'scalar','finite','real','nonnegative'});
validateattributes(buildBoth,{'logical'},{'scalar'});
ironName = convertStringsToChars(ironName);
airName = convertStringsToChars(airName);
wirePrefix = convertStringsToChars(wirePrefix);
if ~all(cellfun(@isvarname,{ironName,airName,wirePrefix}))
    error('EMDLAB:TC3HalfMax:Name','Use valid MATLAB identifiers for all face names.');
end

%% Recover the upper TC3 tooth profile and reflect it about the slot axis
Ri = ISD/2;
Ro = OSD/2;
Rs = Ri+dss;
half = pi/Ns;
b = wst/2;
tol = max(g.gtol,128*eps(Ro));
if Ro-Rs<=tol || dss-hs0<=tol || bs0>=2*Ri*sin(half) || ...
        b>=Rs*sin(half) || min([wst,bs0,hs0,d])<=4*tol
    error('EMDLAB:TC3HalfMax:Dimensions','Check yoke, opening, tooth width and wire diameter.');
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
    error('EMDLAB:TC3HalfMax:Parallel','The tip and flank are parallel.');
end
travel = (b-dot(normal,p2))/den;
p3 = p2+travel*tip;
R3 = norm(p3);
a3 = atan2(p3(2),p3(1));
% TC3 has a circular bottom tangent to both straight flanks. Its
% rightmost point is [Rs,0]. Its center is at x=cx, and the distance
% from that center to the flank equals the bottom radius rb.
rb = (Rs*sin(half)-b)/(1+sin(half));
cx = Rs-rb;
axisTooth = [cos(half),sin(half)];
p4 = [cx,0]-rb*normal;
if travel<=tol || R3<=Ri+hs0+tol || R3>=Rs-tol || ...
        a3<=theta || a3>=half || Ri*(half-theta)<=tol || rb<=tol || ...
        dot(p4-p3,axisTooth)<=tol || norm(p4)<=R3+tol
    error('EMDLAB:TC3HalfMax:Tip','Check the TC3 tip and available straight flank length.');
end
upper = [p1;p2;p3;p4;Ri*axisTooth;Ro*axisTooth];
lower = upper.*[1 -1];

%% Pack the upper half of the TC3 winding window, excluding the slot mouth
% A small positive reserve prevents tangent circles and zero-width air
% channels if zero clearance is requested. Report actual clearances below.
radius = d/2;
guard = 8*tol;
pitch = d+d0+guard;
margin = radius+wall+guard;
% Mirroring a center at y gives a pair with surface gap 2*y-d.
% Every cross-arm pair has vertical distance at least twice min(y).
requiredGap = max(d0,armGap);
ymin = radius+requiredGap/2+guard;
% Keep every location in the winning half-slot. Select Nw before mirroring
% so that the reported per-arm count is independent of buildBoth.
[xy,rotation] = packWindow(R3,cx,rb,half,b,margin,pitch,ymin);
Nw = size(xy,1);
if Nw==0
    error('EMDLAB:TC3HalfMax:NoFit', ...
        ['No wire fits the half-slot with d=%.6g, d0=%.6g, wall=%.6g ' ...
         'and effective arm gap %.6g. No geometry was added.'], ...
         d,d0,wall,requiredGap);
end
% Radial order makes conductor selection repeatable across calls.
[~,idx] = sortrows([hypot(xy(:,1),xy(:,2)),xy(:,2)],[1 2]);
xy = xy(idx,:);
minArm = 2*min(xy(:,2))-d;
armA = arrayfun(@(k) [wirePrefix,'A',num2str(k)],1:Nw,'UniformOutput',false);
armB = cell(1,0);
if buildBoth
    % Identical radial numbering on opposite sides facilitates coil setup.
    xy = [xy;xy.*[1 -1]];
    armB = arrayfun(@(k) [wirePrefix,'B',num2str(k)],1:Nw,'UniformOutput',false);
end
N = size(xy,1);
wireNames = [armA,armB];
names = [{ironName,airName},wireNames];
if numel(unique(names))~=numel(names) || ~all(cellfun(@isvarname,names)) || ...
        any(ismember(names,{g.faces.name}))
    error('EMDLAB:TC3HalfMax:Names','Face names must be distinct, valid and unused.');
end

% Independently check the chosen centers against the finite flank and
% the circular arc. Project onto the flank, clamping to its endpoints.
% Past the tangency angle the nearest point of the arc is p4.
q = [xy(:,1),abs(xy(:,2))];
rho = hypot(q(:,1),q(:,2));
frac = max(0,min(1,((q-p3)*(p4-p3).')/sum((p4-p3).^2)));
delta = q-(p3+frac.*(p4-p3));
flank = hypot(delta(:,1),delta(:,2));
phi = atan2(q(:,2),q(:,1)-cx);
bottom = rb-hypot(q(:,1)-cx,q(:,2));
before = phi>pi/2+half;
bottom(before) = hypot(q(before,1)-p4(1),q(before,2)-p4(2));
minWall = min([rho-R3;bottom;flank])-radius;
minGap = inf;
for k = 1:N-1
    delta = xy(k+1:end,:)-xy(k,:);
    minGap = min(minGap,min(hypot(delta(:,1),delta(:,2)))-d);
end
if minWall<wall || minGap<d0 || minArm<requiredGap
    error('EMDLAB:TC3HalfMax:Clearance','A clearance check failed before geometry creation.');
end

%% Construct CCW iron and air outlines with shared slot edges
origin = g.addPoint(0,0);
bottomCenter = g.addPoint(cx,0);
root = g.addPoint(Rs,0);
U = zeros(1,6);
for k = 1:6
    U(k) = g.addPoint(upper(k,:));
end
% Start at the upper bore and follow the opening, tip and straight flank.
side = [g.addSegment(U(1),U(2)),g.addSegment(U(2),U(3)),...
        g.addSegment(U(3),U(4))];
if ~buildBoth
    % Split the symmetry line at the slot root. Its inner portion closes
    % the air pocket and the outer portion closes the iron yoke.
    bore = g.addPoint(Ri,0);
    rim = g.addPoint(Ro,0);
    side = [side,g.addArc(bottomCenter,U(4),root,0)];
    back = [g.addSegment(root,rim),g.addArc(origin,rim,U(6),1),...
            g.addSegment(U(6),U(5)),g.addArc(origin,U(5),U(1),0)];
    airStart = [g.addArc(origin,U(1),bore,0),g.addSegment(bore,root)];
else
    % Connect to the reflected flank through the root. No internal seam
    % is needed in the air or yoke of the complete two-arm slot.
    L = zeros(1,6);
    for k = 1:6
        L(k) = g.addPoint(lower(k,:));
    end
    % Two arcs shorter than pi avoid ambiguity on the full rounded end.
    side = [side,g.addArc(bottomCenter,U(4),root,0),...
            g.addArc(bottomCenter,root,L(4),0),g.addSegment(L(4),L(3)),...
            g.addSegment(L(3),L(2)),g.addSegment(L(2),L(1))];
    back = [g.addArc(origin,L(1),L(5),0),g.addSegment(L(5),L(6)),...
            g.addArc(origin,L(6),U(6),1),g.addSegment(U(6),U(5)),...
            g.addArc(origin,U(5),U(1),0)];
    airStart = g.addArc(origin,U(1),L(1),0);
end
ironLoop = g.addLoop(side,back);
airLoop = g.addLoop(airStart,-fliplr(side));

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
    if k<=Nw
        g.setFaceColor(wireNames{k},215,113,47);
    else
        g.setFaceColor(wireNames{k},41,151,163);
    end
end

%% Geometric fill factor based on the original TC3 coil region
% Evaluate the closed boundary integral of x*dy-y*dx. The two
% mirrored halves cancel the factor 1/2. The rounded arc is measured
% about [cx,0], so its contribution includes the translation cx*p4(2).
turn = pi/2+half;
info.slotArea = rb^2*turn+cx*p4(2)+p4(1)*p3(2)-p4(2)*p3(1)-R3^2*a3;
info.bottomCenter = [cx 0];
info.bottomRadius = rb;
info.copperArea = N*pi*radius^2;
info.armArea = info.slotArea/2;
info.fillFactor = Nw*pi*radius^2/info.armArea;
info.wiresPerArm = Nw;
info.wiresPerFullSlot = 2*Nw;
info.armA = armA;
info.armB = armB;
info.minArmGap = minArm;
info.buildBoth = buildBoth;
info.count = N;
info.Nw = Nw;
info.packingCount = Nw;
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
    fprintf('%d wires per arm, copper fill %.2f%%\n',Nw,100*info.fillFactor);
    g.showSketch;
    g.showFaces;
end
end

function [best,angle] = packWindow(ri,cx,rb,a,b,m,h,ymin)
% Offset the winding limits inward by m = radius + wall + tolerance.
% The offset flank and the smaller bottom circle are still tangent.
% Search 12 orientations and 100 lattice translations per orientation.
best = zeros(0,2);
angle = 0;
rMin = ri+m;
cap = rb-m;
if cap<ymin, return; end
% On a horizontal row the upper x bound always lies on the right arc.
% At the left end use the flank up to tangency and the left arc beyond.
dx = sqrt(max(0,cap^2-ymin^2));
xhi = cx+dx;
if ymin<=cap*cos(a)
    xlo = (b+m+ymin*cos(a))/sin(a);
else
    xlo = cx-dx;
end
xlo = max(xlo,sqrt(max(0,rMin^2-ymin^2)));
if xlo>xhi, return; end
anchor = [(xlo+xhi)/2,ymin];
best = anchor;
% Enclose every feasible center, including the bulge beyond tangency.
xmin = max(rMin*cos(a),(b+m+ymin*cos(a))/sin(a));
corners = [xmin ymin;xmin cap;xhi ymin;xhi cap]-anchor;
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
            % The tangent point divides the two active boundaries.
            % Project onto the tooth direction to select the relevant
            % one. Applying the circle test to the entire straight part
            % would incorrectly discard wires near the slot opening.
            x = p(:,1);
            y = p(:,2);
            onCap = (x-cx)*cos(a)+y*sin(a)>=0;
            inside = x*sin(a)-y*cos(a)-b>=m;
            inside(onCap) = hypot(x(onCap)-cx,y(onCap))<=cap;
            keep = y>=ymin & r>=rMin & inside;
            if nnz(keep)>size(best,1)
                best = p(keep,:);
                angle = deg;
            end
        end
    end
end
end
