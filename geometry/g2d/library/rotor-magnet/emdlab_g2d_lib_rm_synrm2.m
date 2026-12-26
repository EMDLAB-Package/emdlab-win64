% EMDLAB: Electrical Machines Design Laboratory
% Outer-rotor synchronous reluctance motor (SynRM)
% One half-pole pitch with fluid flux-barrier layers.
% Call emdlab_g2d_lib_rm_synrm2 without inputs to display an example.

function emdlab_g2d_lib_rm_synrm2(g, ID, OD, poles, Kair, g_wry, g_db, wtrib, name1, name2)

% Default arguments for debugging
if nargin == 0
    g = emdlab_g2d_db;
    ID = 80;
    OD = 140;
    poles = 4;
    Kair = 0.4;
    g_wry = [0.8 0.8 0.8];
    g_db = [0.8 0.8];
    wtrib = 1;
    name1 = 'rotor';
    name2 = 'fb';
else
    narginchk(10,10);
end

% Input checks
validateattributes(g,{'emdlab_g2d_db'},{'scalar'},mfilename,'g');
dims = {ID,OD,poles,Kair,wtrib};
labels = {'ID','OD','poles','Kair','wtrib'};
for k = 1:numel(dims)
    validateattributes(dims{k},{'double'},{'real','scalar','finite','positive'},mfilename,labels{k});
end
validateattributes(poles,{'double'},{'integer','even'},mfilename,'poles');
validateattributes(Kair,{'double'},{'<',1},mfilename,'Kair');
validateattributes(g_wry,{'double'},{'row','nonempty','real','finite','positive'},mfilename,'g_wry');
validateattributes(g_db,{'double'},{'real','finite','positive'},mfilename,'g_db');
name1 = convertStringsToChars(name1);
name2 = convertStringsToChars(name2);
validateattributes(name1,{'char'},{'row','nonempty'},mfilename,'name1');
validateattributes(name2,{'char'},{'row','nonempty'},mfilename,'name2');

% Check feasibility before modifying the geometry database
Nfb = numel(g_wry);
if OD <= ID
    error('OD must be greater than ID.');
end
if numel(g_db) ~= Nfb-1 || (~isempty(g_db) && ~isvector(g_db))
    error('g_db must contain exactly %d ratios for %d barriers.',Nfb-1,Nfb);
end

% Half-pole pitch and rotor dimensions in millimetres
Ri = ID/2;
Ro = OD/2;
Rtip = Ri + wtrib;
halfPitch = pi/poles;
build = Ro - Ri;
faceNames = cell(1,Nfb);
for i = 1:Nfb
    faceNames{i} = [name2,num2str(i)];
    if strcmp(name1,faceNames{i})
        error('The rotor and barrier face names must be distinct.');
    end
end

% Distribute the radial build between N+1 iron regions and N barriers
% Kair is the air fraction along the x-axis. Both ratio vectors run
% from the air-gap bore toward the outer yoke. Use g_db = [] for one barrier.
iron = cumprod([1,g_wry]);
air = cumprod([1,reshape(g_db,1,[])]);
iron = build*(1-Kair)*(iron/sum(iron));
air = build*Kair*(air/sum(air));

% Interleave iron and air widths to locate both sides of each barrier.
rStart = Ri + cumsum(reshape([iron(1:Nfb); air],1,[]));
if any(~isfinite(rStart)) || any(diff([Ri,rStart,Ro]) <= g.gtol)
    error('The width ratios produce a nonfinite or zero-width region.');
end
if Rtip >= rStart(1) - g.gtol
    error('wtrib must be smaller than the inner iron width (%.8g mm).',iron(1));
end

% Exact auxiliary field in a uniform annulus without currents.
% Az = C*sinh(pp*log(Ro/r))*cos(pp*theta). It vanishes on the outer
% yoke and inclined symmetry line. The x-axis has zero normal derivative.
% At Ri the radial field is sinusoidal. C cancels in the contour equation.
% For an outer rotor, follow the contour INWARD toward the bore rib.
pp = poles/2;
h = min([1,build/20,Ri*halfPitch/20,wtrib,min(air),min(iron)]);
if wtrib <= g.gtol || Rtip >= Ro
    error('The bore rib must be resolvable within the annulus.');
end
xb = cell(1,2*Nfb);
yb = cell(1,2*Nfb);
tipAngle = zeros(1,2*Nfb);
for k = 1:2*Nfb
    [xb{k},yb{k},tipAngle(k)] = traceContour(Ro,rStart(k),Rtip,pp,h);
    if any(hypot(diff(xb{k}),diff(yb{k})) <= g.gtol)
        error('Contour %d has coincident spline points within g.gtol.',k);
    end
end
if any(diff(rStart) <= g.gtol) || any(diff(tipAngle)*Rtip <= g.gtol) || ...
        Rtip*(halfPitch-tipAngle(end)) <= g.gtol
    error('Barrier tips overlap or are out of order. Adjust the layer widths or rib.');
end

% Check the same mesh nodes used by showSketch before adding the edges.
% If the spline mesh collapses to a chord, retain every contour point.
spacing = zeros(1,2*Nfb);
useSpline = false(1,2*Nfb);
for k = 1:2*Nfb
    x = xb{k};
    y = yb{k};
    L = sum(hypot(diff(x),diff(y)));
    spacing(k) = min(h/2,L/24);
    probe = emdlab_g2d_db;
    [id,edge] = probe.addSplineByCoordinates(x,y);
    probe.setEdgeMeshMaxLength(id,spacing(k));
    nodes = edge.ptr.getMeshNodes;
    sag = chordOffset(x,y,x,y);
    if sag <= g.gtol
        error('Flux contour %d is straight within g.gtol. Check the auxiliary field.',k);
    end
    if size(nodes,1) > 2 && all(isfinite(nodes(:)))
        meshSag = chordOffset(nodes(:,1),nodes(:,2),x,y);
        useSpline(k) = meshSag >= 0.9*sag && meshSag <= 1.1*sag;
    end
end

% Spline point IDs from the x-axis to the tangential rib
center = g.addPoint(0,0);
pid = cell(1,2*Nfb);
for k = 1:2*Nfb
    ids = zeros(1,numel(xb{k}));
    for j = 1:numel(ids)
        ids(j) = g.addPoint(xb{k}(j),yb{k}(j));
    end
    if numel(unique(ids)) ~= numel(ids)
        error('Contour %d contains repeated point IDs.',k);
    end
    pid{k} = ids;
end

% Barrier walls from the symmetry axis to the rib
wall = cell(1,2*Nfb);
for k = 1:2*Nfb
    if useSpline(k)
        wall{k} = g.addSpline(pid{k});
        g.setEdgeMeshMaxLength(wall{k},spacing(k));
    else
        % Preserve the traced profile if the spline mesh loses curvature.
        ids = pid{k};
        chain = zeros(1,numel(ids)-1);
        for j = 1:numel(chain)
            chain(j) = g.addSegment(ids(j),ids(j+1));
        end
        wall{k} = chain;
    end
end

% Counterclockwise air loops and shared rotor edges
previous = g.addPoint(Ri,0);
ironEdges = cell(1,Nfb);
for i = 1:Nfb
    a = 2*i-1;
    b = 2*i;
    base = g.addSegment(pid{a}(1),pid{b}(1));
    % Tip angles increase with starting radius. Traverse the bore-side
    % arc clockwise in the air loop and counterclockwise in the iron.
    tip = g.addArc(center,pid{a}(end),pid{b}(end),1);
    g.setEdgeMeshMaxLength(tip,h/2);
    boundary = [wall{b},-tip,-fliplr(wall{a})];
    loop = g.addLoop(base,boundary);
    g.addFace(faceNames{i},loop);
    g.setFaceColor(faceNames{i},0,255,255);

    link = g.addSegment(previous,pid{a}(1));
    ironEdges{i} = [link,-fliplr(boundary)];
    previous = pid{b}(1);
end

% Counterclockwise rotor loop
p0 = g.addPoint(Ri,0);
p1 = g.addPoint(Ro,0);
p2 = g.addPoint(Ro*cos(halfPitch),Ro*sin(halfPitch));
p3 = g.addPoint(Ri*cos(halfPitch),Ri*sin(halfPitch));
e1 = g.addSegment(previous,p1);
e2 = g.addArc(center,p1,p2,1);
e3 = g.addSegment(p2,p3);
e4 = g.addArc(center,p0,p3,1);
loop = g.addLoop([ironEdges{:}],e1,e2,e3,-e4);
g.addFace(name1,loop);
g.setFaceColor(name1,200,200,200);

% Visualizations for debugging
if nargin == 0
    g.setMeshMaxLength(h/2);
    for k = find(useSpline)
        g.setEdgeMeshMaxLength(wall{k},spacing(k));
    end
    g.showSketch;
    g.showFaces;
end

end

function [x,y,thetaTip] = traceContour(Ro,r0,Rtip,pp,h)
% At constant Az, cos(pp*theta) = sinh(u0)/sinh(u).
% Logarithms and expm1 avoid overflow and loss of precision near Ro.
% Quadratic radial sampling resolves the vertical tangent at theta = 0.
u0 = pp*log(Ro/r0);
uTip = pp*log(Ro/Rtip);
thetaTip = angleAt(u0,uTip,pp);
if ~isfinite(thetaTip) || thetaTip <= 0 || thetaTip >= pi/(2*pp)
    error('Cannot resolve the tip of the contour at r = %.8g mm.',r0);
end
n = max(32,ceil(2*((r0-Rtip)+r0*thetaTip)/h));
t = linspace(0,1,n+1);
r = r0-(r0-Rtip)*t.^2;
r(end) = Rtip;
theta = angleAt(u0,pp*log(Ro./r),pp);
theta(1) = 0;
theta(end) = thetaTip;
x = r.*cos(theta);
y = r.*sin(theta);
if any(~isfinite(x)) || any(~isfinite(y)) || any(diff(theta)<=0)
    error('Unresolved contour at r = %.8g mm. Check the dimensions.',r0);
end
end

function theta = angleAt(u0,u,pp)
logRatio = (u0-u) + log(-expm1(-2*u0)) - log(-expm1(-2*u));
theta = acos(min(1,exp(logRatio)))/pp;
end

function sag = chordOffset(xq,yq,x,y)

% Maximum perpendicular distance from the line joining the endpoints
dx = x(end)-x(1);
dy = y(end)-y(1);
sag = max(abs(dx*(yq(:)-y(1))-dy*(xq(:)-x(1))))/hypot(dx,dy);

end
