% EMDLAB: Electrical Machines Design Laboratory
% Stator tooth and coil geometry template:
% linear electrical machine with semi-closed rectangular slots,
% insulation paper and adjustable inter-coil clearance
%
% Input parameters:
%   g      : EMDLAB 2D geometry database
%   yShift : Vertical displacement [mm]
%   wst    : Stator tooth width [mm]
%   wss    : Stator slot width [mm]
%   dss    : Total stator slot depth [mm]
%   dsy    : Stator yoke thickness [mm]
%   bs0    : Slot opening width [mm]
%   hs0    : Slot opening height [mm]
%   tta    : Tooth tip angle [deg]
%   paperT : Slot insulation paper thickness [mm]
%   bw0    : Total clearance between adjacent coils [mm]
%   name1  : Stator iron core face name
%   name2  : Stator coil face name
%   name3  : Stator air pocket face name
%
% The template generates one half of a stator tooth pitch,
% including the stator iron core, rectangular coil and
% surrounding air and insulation region.
%
% The stator tooth tips face the negative y-direction.
%
% The insulation paper thickness controls the clearance
% between the coil and the surrounding stator iron.
%
% The insulation and remaining slot air are represented
% by a single geometry face.
%
% Special geometry configurations:
%   paperT > 0 : Enclosed rectangular coil
%   paperT = 0 : Coil sharing boundaries with stator iron
%   bw0 = 0    : Zero inter-coil clearance when paperT = 0
%   tta = 0    : Horizontal tooth tip
%   tta > 0    : Inclined tooth tip
%
% The minimum inter-coil clearance is limited to paperT.
%
% All closed loops, including hole loops, are counterclockwise.

function emdlab_g2d_lib_tc104(g, yShift, wst, wss, ...
    dss, dsy, bs0, hs0, tta, paperT, bw0, ...
    name1, name2, name3)

% detect debug mode
debugMode = nargin == 0;

% default arguments for debug mode
if debugMode

    g = emdlab_g2d_db;

    % geometry displacement
    yShift = 1;

    % stator tooth and slot dimensions
    wst = 10;
    wss = 18;
    dss = 20;
    dsy = 10;

    % slot opening dimensions
    bs0 = 3;
    hs0 = 2;
    tta = 10;

    % insulation paper thickness
    paperT = 1;

    % clearance between adjacent coils
    bw0 = 2;

    % geometry face names
    name1 = 'stator';
    name2 = 'sca';
    name3 = 'sap';

end

% check number of input arguments
if ~debugMode && nargin ~= 14
    error('Invalid number of input arguments.');
end

% check input arguments
validateattributes(g,{'emdlab_g2d_db'},{'scalar'});

validateattributes(yShift,{'double'}, ...
    {'scalar','real','finite'});

validateattributes(wst,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(wss,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(dss,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(dsy,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(bs0,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(hs0,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(tta,{'double'}, ...
    {'scalar','real','finite','nonnegative','<',90});

validateattributes(paperT,{'double'}, ...
    {'scalar','real','finite','nonnegative'});

validateattributes(bw0,{'double'}, ...
    {'scalar','real','finite','nonnegative'});

validateattributes(name1,{'char'},{'row','nonempty'});
validateattributes(name2,{'char'},{'row','nonempty'});
validateattributes(name3,{'char'},{'row','nonempty'});

% check geometry face names
if numel(unique({name1,name2,name3})) ~= 3
    error('Geometry face names must be different.');
end

% geometry database tolerance
tol = g.gtol;

% *********************************************************************
% calculate dependent geometry parameters
% *********************************************************************

% calculate stator slot pitch
tau_s = wst+wss;

% calculate half-slot pitch
tau_sh = tau_s/2;

% calculate total stator height
hs = dss+dsy;

% calculate half-tooth width
xt = wst/2;

% calculate horizontal tooth tip length
ltmp = (wss-bs0)/2;

% check slot opening width
if bs0/2 <= tol || ltmp <= tol
    error('Slot opening width must be smaller than the slot width.');
end

% convert tooth tip angle to radians
tta = deg2rad(tta);

% calculate vertical height of the inclined tooth tip
hs1 = ltmp*tan(tta);

% detect horizontal tooth tip configuration
flatTip = hs1 <= tol;

if flatTip
    hs1 = 0;
end

% detect zero insulation thickness
if paperT <= tol
    paperT = 0;
end

% limit inter-coil clearance
bw0 = max(bw0,paperT);

% detect zero inter-coil clearance
if paperT == 0 && bw0/2 <= tol
    bw0 = 0;
end

% detect coincident coil and slot opening corners
if paperT == 0 && flatTip && abs(bw0-bs0)/2 <= tol
    bw0 = bs0;
end

% calculate available slot depth
hslot = dss-hs0-hs1;

% calculate rectangular coil dimensions
wcoil = wss/2-paperT-bw0/2;
hcoil = hslot-2*paperT;

% calculate vertical coordinates
y0 = yShift;
y1 = yShift+hs0;
y2 = yShift+hs0+hs1;
y3 = yShift+dss;
y4 = yShift+hs;

% calculate horizontal position of the slot opening
xOpen = tau_sh-bs0/2;

% calculate horizontal coil boundaries
xCoil1 = xt+paperT;
xCoil2 = tau_sh-bw0/2;

% calculate vertical coil boundaries
yCoil1 = y2+paperT;
yCoil2 = y3-paperT;

% *********************************************************************
% check unfeasible geometries
% *********************************************************************

% check stator tooth width
if wst/2 <= tol
    error('Stator tooth width is too small.');
end

% check stator slot width
if wss/2 <= tol
    error('Stator slot width is too small.');
end

% check stator yoke thickness
if dsy <= tol
    error('Stator yoke thickness is too small.');
end

% check slot opening height
if hs0 <= tol
    error('Slot opening height is too small.');
end

% check total tooth tip height
if ~isfinite(hs1) || hslot <= tol

    error(['Insufficient slot depth. Reduce hs0 or tta, ', ...
        'or increase dss.']);

end

% check insulation thickness
if 2*paperT >= hslot-tol

    error(['Insulation paper thickness is too large ', ...
        'for the available slot depth.']);

end

% check available coil width
if wcoil <= tol

    error(['Insufficient coil width. Reduce paperT ', ...
        'or bw0, or increase wss.']);

end

% check available coil height
if hcoil <= tol

    error(['Insufficient coil height. Reduce paperT, ', ...
        'hs0 or tta, or increase dss.']);

end

% check clearance between the coil and slot centerline
if paperT > 0 && bw0/2 <= tol

    error(['Inter-coil clearance is smaller than ', ...
        'the geometry tolerance.']);

end

% check calculated coordinates
if any(~isfinite([ ...
        tau_sh,hs,xOpen,xCoil1,xCoil2, ...
        y0,y1,y2,y3,y4,yCoil1,yCoil2]))

    error('Invalid geometry coordinates.');

end

% *********************************************************************
% add common stator geometry points
% *********************************************************************

% tooth centerline at the air-gap surface
p1 = g.addPoint(0,y0);

% tooth tip at the slot opening
p2 = g.addPoint(xOpen,y0);

% junction between vertical and inclined tooth tip edges
p3 = g.addPoint(xOpen,y1);

% junction between tooth body and tooth tip
p4 = g.addPoint(xt,y2);

% tooth root point
p5 = g.addPoint(xt,y3);

% slot centerline at the stator yoke
p6 = g.addPoint(tau_sh,y3);

% stator yoke outer corner
p7 = g.addPoint(tau_sh,y4);

% tooth centerline at the stator outer surface
p8 = g.addPoint(0,y4);

% slot centerline at the air-gap surface
p9 = g.addPoint(tau_sh,y0);

% *********************************************************************
% generate geometry with insulation paper
% *********************************************************************

if paperT > 0

    % add rectangular coil corner points

    % lower left coil corner
    p10 = g.addPoint(xCoil1,yCoil1);

    % lower right coil corner
    p11 = g.addPoint(xCoil2,yCoil1);

    % upper right coil corner
    p12 = g.addPoint(xCoil2,yCoil2);

    % upper left coil corner
    p13 = g.addPoint(xCoil1,yCoil2);

    % add straight edges

    % stator tooth surface facing the air gap
    e1 = g.addSegment(p1,p2);

    % vertical slot opening edge
    e2 = g.addSegment(p2,p3);

    % horizontal or inclined tooth tip edge
    e3 = g.addSegment(p3,p4);

    % stator tooth side edge
    e4 = g.addSegment(p4,p5);

    % stator yoke inner surface
    e5 = g.addSegment(p5,p6);

    % stator yoke side edge
    e6 = g.addSegment(p6,p7);

    % stator outer surface
    e7 = g.addSegment(p7,p8);

    % stator tooth centerline
    e8 = g.addSegment(p8,p1);

    % slot opening surface facing the air gap
    e9 = g.addSegment(p2,p9);

    % stator slot centerline
    e10 = g.addSegment(p9,p6);

    % rectangular coil edges
    e11 = g.addSegment(p10,p11);
    e12 = g.addSegment(p11,p12);
    e13 = g.addSegment(p12,p13);
    e14 = g.addSegment(p13,p10);

    % add closed loops (counterclockwise orientation)

    % stator iron core
    l1 = g.addLoop( ...
        e1,e2,e3,e4,e5,e6,e7,e8);

    % rectangular coil
    l2 = g.addLoop(e11,e12,e13,e14);

    % outer boundary of the air and insulation region
    l3 = g.addLoop( ...
        e9,e10,-e5,-e4,-e3,-e2);

    % add faces

    % stator iron core
    g.addFace(name1,l1);

    % rectangular coil
    g.addFace(name2,l2);

    % air and insulation region containing the coil hole
    g.addFace(name3,l3,l2);

% *********************************************************************
% generate geometry without insulation paper
% *********************************************************************

else

    % detect zero inter-coil clearance
    zeroClearance = bw0 == 0;

    % detect coincident coil and slot opening corners
    sameOpening = flatTip && bw0 == bs0;

    % upper right coil corner
    if zeroClearance

        % coil reaches the slot centerline
        p10 = p6;

    else

        p10 = g.addPoint(xCoil2,y3);

    end

    % lower right coil corner
    if sameOpening

        % coil corner coincides with the tooth tip corner
        p11 = p3;

    else

        p11 = g.addPoint(xCoil2,y2);

    end

    % add common stator boundary edges

    % stator tooth surface facing the air gap
    e1 = g.addSegment(p1,p2);

    % vertical slot opening edge
    e2 = g.addSegment(p2,p3);

    % common edge between tooth body and coil
    e4 = g.addSegment(p4,p5);

    % stator yoke side edge
    e6 = g.addSegment(p6,p7);

    % stator outer surface
    e7 = g.addSegment(p7,p8);

    % stator tooth centerline
    e8 = g.addSegment(p8,p1);

    % slot opening surface facing the air gap
    e9 = g.addSegment(p2,p9);

    % common edge between the yoke and coil
    e5a = g.addSegment(p5,p10);

    % right vertical boundary of the coil
    e11 = g.addSegment(p11,p10);

    % construct yoke and slot centerline boundaries
    if zeroClearance

        % the entire yoke inner edge belongs to the coil
        yokeEdges = e5a;

        % slot centerline below the coil
        e10 = g.addSegment(p9,p11);

        % right boundary of the air pocket
        airSide = e10;

    else

        % remaining yoke edge adjacent to the air pocket
        e5b = g.addSegment(p10,p6);

        % complete yoke inner boundary
        yokeEdges = [e5a,e5b];

        % complete slot centerline
        e10 = g.addSegment(p9,p6);

        % right boundary of the air pocket
        airSide = [e10,-e5b,-e11];

    end

    % ***************************************************************
    % construct tooth tip, coil and air pocket boundaries
    % ***************************************************************

    if ~flatTip

        % inclined tooth tip

        % inclined tooth tip edge
        e3 = g.addSegment(p3,p4);

        % horizontal coil bottom edge
        e12 = g.addSegment(p4,p11);

        % define boundary paths
        tipEdges = e3;

        coilBottom = e12;

        airBottom = [-e12,-e3];

    elseif sameOpening

        % horizontal tooth tip
        % inter-coil clearance equal to slot opening

        % common edge between tooth tip and coil
        e3 = g.addSegment(p3,p4);

        % define boundary paths
        tipEdges = e3;

        coilBottom = -e3;

        % no additional horizontal air pocket edge
        airBottom = [];

    elseif bw0 < bs0

        % horizontal tooth tip
        % inter-coil clearance smaller than slot opening

        % common edge between tooth tip and coil
        e3 = g.addSegment(p3,p4);

        % common edge between coil and air pocket
        e12 = g.addSegment(p3,p11);

        % define boundary paths
        tipEdges = e3;

        coilBottom = [-e3,e12];

        airBottom = -e12;

    else

        % horizontal tooth tip
        % inter-coil clearance greater than slot opening

        % common edge between tooth tip and air pocket
        e3a = g.addSegment(p3,p11);

        % common edge between tooth tip and coil
        e3b = g.addSegment(p11,p4);

        % define boundary paths
        tipEdges = [e3a,e3b];

        coilBottom = -e3b;

        airBottom = -e3a;

    end

    % ***************************************************************
    % add closed loops (counterclockwise orientation)
    % ***************************************************************

    % stator iron core
    coreEdges = [ ...
        e1,e2,tipEdges,e4,yokeEdges,e6,e7,e8];

    % rectangular coil
    coilEdges = [ ...
        coilBottom,e11,-e5a,-e4];

    % air pocket
    airEdges = [ ...
        e9,airSide,airBottom,-e2];

    % add geometry loops
    l1 = g.addLoop(coreEdges);
    l2 = g.addLoop(coilEdges);
    l3 = g.addLoop(airEdges);

    % add geometry faces
    g.addFace(name1,l1);
    g.addFace(name2,l2);
    g.addFace(name3,l3);

end

% *********************************************************************
% set face colors
% *********************************************************************

g.setFaceColor(name1,200,200,200);
g.setFaceColor(name2,255,137,39);
g.setFaceColor(name3,0,255,255);

% visualize geometry in debug mode
if debugMode

    close all;

    g.showSketch;
    g.showFaces;

end

end