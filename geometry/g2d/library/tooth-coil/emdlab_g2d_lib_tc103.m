% EMDLAB: Electrical Machines Design Laboratory
% Stator tooth and coil geometry template:
% linear electrical machine with constant tooth width,
% semi-closed rectangular slots and inter-coil clearance
%
% Input parameters:
%   g          : EMDLAB 2D geometry database
%   wst        : Stator tooth width [mm]
%   wss        : Stator slot width [mm]
%   dsy        : Stator yoke thickness [mm]
%   dss        : Total stator slot depth [mm]
%   bs0        : Slot opening width [mm]
%   hs0        : Slot opening height [mm]
%   tta        : Tooth tip angle [deg]
%   bw0        : Total clearance between adjacent coils [mm]
%   xShift     : Horizontal displacement [mm]
%   yShift     : Vertical displacement [mm]
%   mirrorFlag : Mirror geometry with respect to the x-axis
%   name1      : Stator iron core face name
%   name2      : Stator coil face name
%   name3      : Stator air pocket face name
%
% The template generates one half of a stator tooth pitch,
% including the stator iron core, rectangular coil and
% slot-opening air pocket.
%
% The slot opening width is limited to 5-95 percent
% of the stator slot width.
%
% The inter-coil clearance is limited to 0-95 percent
% of the stator slot width.
%
% Special geometry configurations:
%   bw0 = 0   : Generate geometry using tc102
%   tta = 0   : Horizontal tooth tip
%   tta > 0   : Inclined tooth tip
%
% For horizontal tooth tips, all three configurations
% are supported:
%   bw0 < bs0
%   bw0 = bs0
%   bw0 > bs0
%
% The geometry can be mirrored with respect to the x-axis
% before applying horizontal and vertical displacements.
%
% All closed loops are counterclockwise for both normal
% and mirrored configurations.

function emdlab_g2d_lib_tc103(g, wst, wss, dsy, dss, ...
    bs0, hs0, tta, bw0, xShift, yShift, mirrorFlag, ...
    name1, name2, name3)

% detect debug mode
debugMode = nargin == 0;

% default arguments for debug mode
if debugMode

    g = emdlab_g2d_db;

    % stator tooth and slot dimensions
    wst = 10;
    wss = 18;
    dsy = 10;
    dss = 20;

    % slot opening dimensions
    bs0 = 5;
    hs0 = 2;
    tta = 15;

    % clearance between adjacent coils
    bw0 = 3;

    % geometry displacement
    xShift = 10;
    yShift = 10;

    % mirror geometry
    mirrorFlag = false;

    % geometry face names
    name1 = 'stator';
    name2 = 'sca';
    name3 = 'sap';

end

% check number of input arguments
if ~debugMode && nargin ~= 15
    error('Invalid number of input arguments.');
end

% check input arguments
validateattributes(g,{'emdlab_g2d_db'},{'scalar'});

validateattributes(wst,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(wss,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(dsy,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(dss,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(bs0,{'double'}, ...
    {'scalar','real','finite','nonnegative'});

validateattributes(hs0,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(tta,{'double'}, ...
    {'scalar','real','finite','<',90});

validateattributes(bw0,{'double'}, ...
    {'scalar','real','finite','nonnegative'});

validateattributes(xShift,{'double'}, ...
    {'scalar','real','finite'});

validateattributes(yShift,{'double'}, ...
    {'scalar','real','finite'});

validateattributes(mirrorFlag,{'logical'}, ...
    {'scalar'});

validateattributes(name1,{'char'},{'row','nonempty'});
validateattributes(name2,{'char'},{'row','nonempty'});
validateattributes(name3,{'char'},{'row','nonempty'});

% check geometry face names
if numel(unique({name1,name2,name3})) ~= 3
    error('Geometry face names must be different.');
end

% geometry database tolerance
tol = g.gtol;

% calculate stator slot pitch
tau_s = wst+wss;

% calculate half-slot pitch
tau_sh = tau_s/2;

% calculate total stator height
hs = dsy+dss;

% limit slot opening width
bs0 = min(max(bs0,0.05*wss),0.95*wss);

% limit clearance between adjacent coils
bw0 = min(bw0,0.95*wss);

% limit tooth tip angle
tta = max(tta,0);

% *********************************************************************
% generate geometry without inter-coil clearance
% *********************************************************************

% If the half-clearance is smaller than the geometry
% tolerance, use the zero-clearance geometry template.

if bw0/2 <= tol

    emdlab_g2d_lib_tc102( ...
        g,wst,wss,dsy,dss,bs0,hs0,tta, ...
        xShift,yShift,mirrorFlag, ...
        name1,name2,name3);

    % visualize geometry in debug mode
    if debugMode

        close all;

        g.showSketch;
        g.showFaces;

    end

    return;

end

% *********************************************************************
% calculate dependent geometry parameters
% *********************************************************************

% convert tooth tip angle to radians
tta = deg2rad(tta);

% calculate horizontal length of the tooth tip
ltmp = (wss-bs0)/2;

% calculate vertical height of the inclined tooth tip
htip = ltmp*tan(tta);

% detect horizontal tooth tip configuration
flatTip = htip <= tol;

if flatTip
    htip = 0;
end

% detect coincident coil and slot opening corners
%
% For horizontal tooth tips, points 7 and 11 coincide
% when the inter-coil clearance equals the slot opening.

sameOpening = flatTip && abs(bw0-bs0)/2 <= tol;

if sameOpening
    bw0 = bs0;
end

% calculate total tooth tip height
hs1 = hs0+htip;

% calculate available coil depth
dcoil = dss-hs1;

% calculate coil width in the half-slot geometry
wcoil = (wss-bw0)/2;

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
if ~isfinite(hs1) || hs1 >= dss-tol

    error(['Tooth tip height is too large. ', ...
        'Reduce hs0 or tta, or increase dss.']);

end

% check available coil depth
if dcoil <= tol
    error('Insufficient depth for the stator coil.');
end

% check available coil width
if wcoil <= tol
    error('Insufficient width for the stator coil.');
end

% *********************************************************************
% define geometry point coordinates
% *********************************************************************

% stator yoke bottom edge
x1 = 0;
y1 = 0;

x2 = tau_sh;
y2 = 0;

% stator yoke corner on the slot centerline
x3 = tau_sh;
y3 = dsy;

% lower coil corner near the slot centerline
x4 = tau_sh-bw0/2;
y4 = dsy;

% lower coil corner on the tooth side
x5 = wst/2;
y5 = dsy;

% junction between the tooth body and tooth tip
x6 = wst/2;
y6 = dsy+dcoil;

% junction between the inclined tooth tip
% and the vertical slot opening
x7 = tau_sh-bs0/2;
y7 = hs-hs0;

% tooth tip corner facing the air gap
x8 = x7;
y8 = hs;

% tooth centerline at the air-gap surface
x9 = 0;
y9 = hs;

% slot centerline at the air-gap surface
x10 = tau_sh;
y10 = hs;

% upper coil corner near the slot centerline
x11 = x4;
y11 = y6;

% ensure exact alignment for horizontal tooth tips
if flatTip

    y6 = y7;
    y11 = y7;

end

% *********************************************************************
% mirror geometry with respect to the x-axis
% *********************************************************************

if mirrorFlag

    y1  = -y1;
    y2  = -y2;
    y3  = -y3;
    y4  = -y4;
    y5  = -y5;
    y6  = -y6;
    y7  = -y7;
    y8  = -y8;
    y9  = -y9;
    y10 = -y10;
    y11 = -y11;

end

% *********************************************************************
% add points to the geometry database
% *********************************************************************

% apply horizontal and vertical displacements
p1  = g.addPoint(x1+xShift,y1+yShift);
p2  = g.addPoint(x2+xShift,y2+yShift);
p3  = g.addPoint(x3+xShift,y3+yShift);
p4  = g.addPoint(x4+xShift,y4+yShift);
p5  = g.addPoint(x5+xShift,y5+yShift);
p6  = g.addPoint(x6+xShift,y6+yShift);
p7  = g.addPoint(x7+xShift,y7+yShift);
p8  = g.addPoint(x8+xShift,y8+yShift);
p9  = g.addPoint(x9+xShift,y9+yShift);
p10 = g.addPoint(x10+xShift,y10+yShift);

% avoid adding duplicate points
if sameOpening

    % points 7 and 11 coincide
    p11 = p7;

else

    p11 = g.addPoint(x11+xShift,y11+yShift);

end

% *********************************************************************
% add common straight edges
% *********************************************************************

% stator yoke bottom edge
e1 = g.addSegment(p1,p2);

% stator yoke side edge
e2 = g.addSegment(p2,p3);

% common edge between the stator yoke and air pocket
e3 = g.addSegment(p3,p4);

% common edge between the stator yoke and coil
e4 = g.addSegment(p4,p5);

% common edge between the stator tooth and coil
e5 = g.addSegment(p5,p6);

% *********************************************************************
% construct geometry according to the tooth tip configuration
% *********************************************************************

if flatTip && bw0 > bs0

    % *****************************************************************
    % horizontal tooth tip
    % inter-coil clearance greater than slot opening
    % *****************************************************************

    % tooth tip edges
    e6 = g.addSegment(p6,p11);
    e7 = g.addSegment(p11,p7);

    % vertical slot opening edge
    e8 = g.addSegment(p7,p8);

    % tooth surface facing the air gap
    e9 = g.addSegment(p8,p9);

    % stator tooth centerline
    e10 = g.addSegment(p9,p1);

    % stator slot centerline
    e11 = g.addSegment(p3,p10);

    % air pocket surface facing the air gap
    e12 = g.addSegment(p10,p8);

    % common edge between the coil and air pocket
    e13 = g.addSegment(p4,p11);

    % define counterclockwise boundary paths

    % stator iron core
    coreEdges = [ ...
        e1,e2,e3,e4,e5,e6,e7,e8,e9,e10];

    % stator coil
    coilEdges = [ ...
        e13,-e6,-e5,-e4];

    % stator air pocket
    airEdges = [ ...
        e11,e12,-e8,-e7,-e13,-e3];

else

    % *****************************************************************
    % common geometry for remaining configurations
    % *****************************************************************

    % horizontal or inclined tooth tip edge
    e6 = g.addSegment(p6,p7);

    % vertical slot opening edge
    e7 = g.addSegment(p7,p8);

    % tooth surface facing the air gap
    e8 = g.addSegment(p8,p9);

    % stator tooth centerline
    e9 = g.addSegment(p9,p1);

    % stator slot centerline
    e10 = g.addSegment(p3,p10);

    % air pocket surface facing the air gap
    e11 = g.addSegment(p10,p8);

    % common vertical edge between the coil and air pocket
    e12 = g.addSegment(p4,p11);

    % stator iron core boundary
    coreEdges = [ ...
        e1,e2,e3,e4,e5,e6,e7,e8,e9];

    if sameOpening

        % *************************************************************
        % horizontal tooth tip
        % inter-coil clearance equal to slot opening
        % *************************************************************

        % points 7 and 11 coincide
        % no additional horizontal edge is required

        % stator coil
        coilEdges = [ ...
            e12,-e6,-e5,-e4];

        % stator air pocket
        airEdges = [ ...
            e10,e11,-e7,-e12,-e3];

    elseif flatTip

        % *************************************************************
        % horizontal tooth tip
        % inter-coil clearance smaller than slot opening
        % *************************************************************

        % horizontal edge between the coil and air pocket
        e13 = g.addSegment(p11,p7);

        % stator coil
        coilEdges = [ ...
            e12,e13,-e6,-e5,-e4];

        % stator air pocket
        airEdges = [ ...
            e10,e11,-e7,-e13,-e12,-e3];

    else

        % *************************************************************
        % inclined tooth tip
        % all positive inter-coil clearances
        % *************************************************************

        % horizontal edge between the coil and air pocket
        e13 = g.addSegment(p11,p6);

        % stator coil
        coilEdges = [ ...
            e12,e13,-e5,-e4];

        % stator air pocket
        airEdges = [ ...
            e10,e11,-e7,-e6,-e13,-e12,-e3];

    end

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

% stator iron core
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