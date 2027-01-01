% EMDLAB: Electrical Machines Design Laboratory
% Stator tooth and coil geometry template:
% linear electrical machine with constant tooth width,
% semi-closed rectangular slots and no stator yoke
%
% Input parameters:
%   g          : EMDLAB 2D geometry database
%   wst        : Stator tooth width [mm]
%   wss        : Stator slot width [mm]
%   dss        : Total stator slot depth [mm]
%   bs0        : Slot opening width [mm]
%   hs0        : Slot opening height [mm]
%   tta        : Tooth tip angle [deg]
%   xShift     : Horizontal displacement [mm]
%   yShift     : Vertical displacement [mm]
%   mirrorFlag : Mirror geometry with respect to the x-axis
%   name1      : Stator tooth face name
%   name2      : Stator coil face name
%   name3      : Stator air pocket face name
%
% The template generates one half of a stator tooth pitch
% and one half of the total slot depth, including the stator
% tooth, rectangular coil and slot-opening air pocket.
%
% The slot opening width is limited to 5-95 percent
% of the stator slot width.
%
% Both horizontal and inclined tooth tips are supported.
%
% The geometry can be mirrored with respect to the x-axis
% before applying horizontal and vertical displacements.
%
% All closed loops are counterclockwise for both normal
% and mirrored configurations.

function emdlab_g2d_lib_tc110(g, wst, wss, dss, ...
    bs0, hs0, tta, xShift, yShift, mirrorFlag, ...
    name1, name2, name3)

% detect debug mode
debugMode = nargin == 0;

% default arguments for debug mode
if debugMode

    g = emdlab_g2d_db;

    % stator tooth and slot dimensions
    wst = 10;
    wss = 18;
    dss = 40;

    % slot opening dimensions
    bs0 = 5;
    hs0 = 2;
    tta = 15;

    % geometry displacement
    xShift = 0;
    yShift = 0;

    % mirror geometry
    mirrorFlag = false;

    % geometry face names
    name1 = 'stator';
    name2 = 'sca';
    name3 = 'sap';

end

% check number of input arguments
if ~debugMode && nargin ~= 13
    error('Invalid number of input arguments.');
end

% check input arguments
validateattributes(g,{'emdlab_g2d_db'},{'scalar'});

validateattributes(wst,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(wss,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(dss,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(bs0,{'double'}, ...
    {'scalar','real','finite','nonnegative'});

validateattributes(hs0,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(tta,{'double'}, ...
    {'scalar','real','finite','<',90});

validateattributes(xShift,{'double'}, ...
    {'scalar','real','finite'});

validateattributes(yShift,{'double'}, ...
    {'scalar','real','finite'});

validateattributes(mirrorFlag,{'logical','numeric'}, ...
    {'scalar','real','finite','binary'});

validateattributes(name1,{'char'},{'row','nonempty'});
validateattributes(name2,{'char'},{'row','nonempty'});
validateattributes(name3,{'char'},{'row','nonempty'});

% convert mirror flag to logical
mirrorFlag = logical(mirrorFlag);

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

% calculate half-tooth width
wth = wst/2;

% calculate half-slot width
wsh = wss/2;

% calculate half-slot depth
dsh = dss/2;

% limit slot opening width
bs0 = min(max(bs0,0.05*wss),0.95*wss);

% limit tooth tip angle
tta = max(tta,0);

% convert tooth tip angle to radians
tta = deg2rad(tta);

% calculate horizontal length of the tooth tip
ltmp = (wss-bs0)/2;

% calculate vertical height of the inclined tooth tip
htip = ltmp*tan(tta);

% detect horizontal tooth tip configuration
%
% If the vertical height of the inclined tooth tip
% is smaller than the geometry tolerance, consider
% the tooth tip horizontal.

flatTip = htip <= tol;

if flatTip
    htip = 0;
end

% calculate total tooth tip height
hs1 = hs0+htip;

% calculate available coil depth
dcoil = dsh-hs1;

% *********************************************************************
% check unfeasible geometries
% *********************************************************************

% check stator tooth width
if wth <= tol
    error('Stator tooth width is too small.');
end

% check stator slot width
if wsh <= tol
    error('Stator slot width is too small.');
end

% check stator slot depth
if dsh <= tol
    error('Stator slot depth is too small.');
end

% check slot opening width
if bs0/2 <= tol
    error('Slot opening width is too small.');
end

% check slot opening height
if hs0 <= tol
    error('Slot opening height is too small.');
end

% check horizontal tooth tip length
if ltmp <= tol
    error('Horizontal tooth tip length is too small.');
end

% check total tooth tip height
if ~isfinite(hs1) || hs1 >= dsh-tol

    error(['Tooth tip height is too large. ', ...
        'Reduce hs0 or tta, or increase dss.']);

end

% check available coil depth
if dcoil <= tol
    error('Insufficient depth for the stator coil.');
end

% *********************************************************************
% define geometry point coordinates
% *********************************************************************

% stator tooth bottom edge
x1 = 0;
y1 = 0;

x2 = wth;
y2 = 0;

% junction between the tooth body and tooth tip
x3 = wth;
y3 = dcoil;

% junction between the inclined tooth tip
% and the vertical slot opening
x4 = tau_sh-bs0/2;
y4 = dsh-hs0;

% tooth tip corner facing the air gap
x5 = x4;
y5 = dsh;

% tooth centerline at the air-gap surface
x6 = 0;
y6 = dsh;

% lower coil corner on the slot centerline
x7 = tau_sh;
y7 = 0;

% upper coil corner on the slot centerline
x8 = tau_sh;
y8 = dcoil;

% slot centerline at the air-gap surface
x9 = tau_sh;
y9 = dsh;

% ensure exact alignment for horizontal tooth tips
if flatTip

    y3 = y4;
    y8 = y4;

end

% *********************************************************************
% mirror geometry with respect to the x-axis
% *********************************************************************

if mirrorFlag

    y1 = -y1;
    y2 = -y2;
    y3 = -y3;
    y4 = -y4;
    y5 = -y5;
    y6 = -y6;
    y7 = -y7;
    y8 = -y8;
    y9 = -y9;

end

% *********************************************************************
% add points to the geometry database
% *********************************************************************

% apply horizontal and vertical displacements
p1 = g.addPoint(x1+xShift,y1+yShift);
p2 = g.addPoint(x2+xShift,y2+yShift);
p3 = g.addPoint(x3+xShift,y3+yShift);
p4 = g.addPoint(x4+xShift,y4+yShift);
p5 = g.addPoint(x5+xShift,y5+yShift);
p6 = g.addPoint(x6+xShift,y6+yShift);
p7 = g.addPoint(x7+xShift,y7+yShift);
p8 = g.addPoint(x8+xShift,y8+yShift);
p9 = g.addPoint(x9+xShift,y9+yShift);

% *********************************************************************
% add straight edges
% *********************************************************************

% stator tooth bottom edge
e1 = g.addSegment(p1,p2);

% common edge between the stator tooth and coil
e2 = g.addSegment(p2,p3);

% horizontal or inclined tooth tip edge
e3 = g.addSegment(p3,p4);

% vertical slot opening edge
e4 = g.addSegment(p4,p5);

% stator tooth surface facing the air gap
e5 = g.addSegment(p5,p6);

% stator tooth centerline
e6 = g.addSegment(p6,p1);

% stator coil bottom edge
e7 = g.addSegment(p2,p7);

% coil edge on the slot centerline
e8 = g.addSegment(p7,p8);

% air pocket edge on the slot centerline
e9 = g.addSegment(p8,p9);

% air pocket surface facing the air gap
e10 = g.addSegment(p9,p5);

% common edge between the coil and air pocket
if flatTip

    % horizontal tooth tip
    e11 = g.addSegment(p8,p4);

else

    % inclined tooth tip
    e11 = g.addSegment(p8,p3);

end

% *********************************************************************
% define closed boundary paths
% *********************************************************************

% stator tooth boundary
coreEdges = [e1,e2,e3,e4,e5,e6];

if flatTip

    % rectangular coil with horizontal tooth tip
    coilEdges = [e7,e8,e11,-e3,-e2];

    % rectangular air pocket
    airEdges = [e9,e10,-e4,-e11];

else

    % rectangular coil with inclined tooth tip
    coilEdges = [e7,e8,e11,-e2];

    % air pocket with inclined boundary
    airEdges = [e9,e10,-e4,-e3,-e11];

end

% *********************************************************************
% correct loop orientations for mirrored geometry
% *********************************************************************

% Mirroring reverses the orientation of all boundary paths.
% Reverse the edge sequence and change the sign of each
% edge to maintain counterclockwise orientation.

if mirrorFlag

    coreEdges = -fliplr(coreEdges);
    coilEdges = -fliplr(coilEdges);
    airEdges  = -fliplr(airEdges);

end

% *********************************************************************
% add closed loops (counterclockwise orientation)
% *********************************************************************

% stator tooth
l1 = g.addLoop(coreEdges);

% stator coil
l2 = g.addLoop(coilEdges);

% stator air pocket
l3 = g.addLoop(airEdges);

% *********************************************************************
% add geometry faces
% *********************************************************************

g.addFace(name1,l1);
g.addFace(name2,l2);
g.addFace(name3,l3);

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