% EMDLAB: Electrical Machines Design Laboratory
% Stator tooth and coil geometry template:
% linear electrical machine with constant tooth width
% and semi-closed rectangular slots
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
% Both horizontal and inclined tooth tips are supported.
%
% The geometry can be mirrored with respect to the x-axis
% before applying horizontal and vertical displacements.
%
% All closed loops are counterclockwise for both normal
% and mirrored configurations.

function emdlab_g2d_lib_tc102(g, wst, wss, dsy, dss, ...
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
    dsy = 10;
    dss = 20;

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
if ~debugMode && nargin ~= 14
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
dcoil = dss-hs1;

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
    error('Insufficient space for the stator coil.');
end

% *********************************************************************
% define geometry point coordinates
% *********************************************************************

% stator yoke bottom edge
x1 = 0;
y1 = 0;

x2 = tau_sh;
y2 = 0;

% stator yoke and coil interface
x3 = tau_sh;
y3 = dsy;

x4 = wst/2;
y4 = dsy;

% junction between the tooth body and tooth tip
x5 = wst/2;
y5 = dsy+dcoil;

% junction between the inclined tooth tip
% and the vertical slot opening
x6 = tau_sh-bs0/2;
y6 = hs-hs0;

% tooth tip corner facing the air gap
x7 = x6;
y7 = hs;

% tooth centerline at the air-gap surface
x8 = 0;
y8 = hs;

% coil corner on the slot centerline
x9 = tau_sh;
y9 = y5;

% slot centerline at the air-gap surface
x10 = tau_sh;
y10 = hs;

% ensure exact alignment for horizontal tooth tips
if flatTip

    y5 = y6;
    y9 = y6;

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

% *********************************************************************
% add straight edges
% *********************************************************************

% stator yoke bottom edge
e1 = g.addSegment(p1,p2);

% stator yoke side edge
e2 = g.addSegment(p2,p3);

% common edge between the stator yoke and coil
e3 = g.addSegment(p3,p4);

% common edge between the stator tooth and coil
e4 = g.addSegment(p4,p5);

% horizontal or inclined tooth tip edge
e5 = g.addSegment(p5,p6);

% vertical slot opening edge
e6 = g.addSegment(p6,p7);

% stator tooth surface facing the air gap
e7 = g.addSegment(p7,p8);

% stator tooth centerline
e8 = g.addSegment(p8,p1);

% coil edge on the slot centerline
e9 = g.addSegment(p3,p9);

% air pocket edge on the slot centerline
e10 = g.addSegment(p9,p10);

% air pocket surface facing the air gap
e11 = g.addSegment(p10,p7);

% common edge between the coil and air pocket
if flatTip

    % horizontal tooth tip
    e12 = g.addSegment(p9,p6);

else

    % inclined tooth tip
    e12 = g.addSegment(p9,p5);

end

% *********************************************************************
% add closed loops (counterclockwise orientation)
% *********************************************************************

if mirrorFlag

    % mirrored stator iron core
    l1 = g.addLoop( ...
        -e8,-e7,-e6,-e5,-e4,-e3,-e2,-e1);

    if flatTip

        % mirrored coil with horizontal tooth tip
        l2 = g.addLoop(e4,e5,-e12,-e9,e3);

        % mirrored rectangular air pocket
        l3 = g.addLoop(e12,e6,-e11,-e10);

    else

        % mirrored coil with inclined tooth tip
        l2 = g.addLoop(e3,e4,-e12,-e9);

        % mirrored air pocket with inclined boundary
        l3 = g.addLoop(e12,e5,e6,-e11,-e10);

    end

else

    % stator iron core
    l1 = g.addLoop( ...
        e1,e2,e3,e4,e5,e6,e7,e8);

    if flatTip

        % coil with horizontal tooth tip
        l2 = g.addLoop(-e3,e9,e12,-e5,-e4);

        % rectangular air pocket
        l3 = g.addLoop(e10,e11,-e6,-e12);

    else

        % coil with inclined tooth tip
        l2 = g.addLoop(e9,e12,-e4,-e3);

        % air pocket with inclined boundary
        l3 = g.addLoop(e10,e11,-e6,-e5,-e12);

    end

end

% *********************************************************************
% add geometry faces
% *********************************************************************

% stator iron core
g.addFace(name1,l1);

% stator coil
g.addFace(name2,l2);

% stator air pocket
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