% EMDLAB: Electrical Machines Design Laboratory
% Stator tooth and coil geometry template:
% linear electrical machine with constant tooth width
% and rectangular slots
%
% Input parameters:
%   g          : EMDLAB 2D geometry database
%   wst        : Stator tooth width [mm]
%   wss        : Stator slot width [mm]
%   dsy        : Stator yoke thickness [mm]
%   dss        : Stator slot depth [mm]
%   xShift     : Horizontal displacement [mm]
%   yShift     : Vertical displacement [mm]
%   mirrorFlag : Mirror geometry with respect to the x-axis
%   name1      : Stator iron core face name
%   name2      : Stator coil face name
%
% The template generates one half of a stator tooth pitch,
% including the stator iron core and rectangular coil region.
%
% The geometry can be mirrored with respect to the x-axis
% before applying horizontal and vertical displacements.
%
% All closed loops are counterclockwise for both normal
% and mirrored configurations.

function emdlab_g2d_lib_tc101(g, wst, wss, dsy, dss, ...
    xShift, yShift, mirrorFlag, name1, name2)

% detect debug mode
debugMode = nargin == 0;

% default arguments for debug mode
if debugMode

    g = emdlab_g2d_db;

    wst = 10;
    wss = 18;
    dsy = 10;
    dss = 20;

    xShift = 0;
    yShift = 0;

    mirrorFlag = false;

    name1 = 'stator';
    name2 = 'sca';

end

% check number of input arguments
if ~debugMode && nargin ~= 10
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

validateattributes(xShift,{'double'}, ...
    {'scalar','real','finite'});

validateattributes(yShift,{'double'}, ...
    {'scalar','real','finite'});

validateattributes(mirrorFlag,{'logical'}, ...
    {'scalar'});

validateattributes(name1,{'char'},{'row','nonempty'});
validateattributes(name2,{'char'},{'row','nonempty'});

% check geometry face names
if strcmp(name1,name2)
    error('Stator and coil face names must be different.');
end

% geometry database tolerance
tol = g.gtol;

% check unfeasible geometries
if wst/2 <= tol
    error('Stator tooth width is too small.');
end

if wss/2 <= tol
    error('Stator slot width is too small.');
end

if dsy <= tol
    error('Stator yoke thickness is too small.');
end

if dss <= tol
    error('Stator slot depth is too small.');
end

% calculate stator slot pitch
tau_s = wst+wss;

% calculate half-slot pitch
tau_sh = tau_s/2;

% calculate total stator height
hs = dsy+dss;

% define geometry point coordinates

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

% stator tooth tip
x5 = wst/2;
y5 = hs;

% stator tooth centerline at the air-gap surface
x6 = 0;
y6 = hs;

% stator slot centerline at the air-gap surface
x7 = tau_sh;
y7 = hs;

% mirror geometry with respect to the x-axis
if mirrorFlag

    y1 = -y1;
    y2 = -y2;
    y3 = -y3;
    y4 = -y4;
    y5 = -y5;
    y6 = -y6;
    y7 = -y7;

end

% add points to the geometry database
% apply horizontal and vertical displacements
p1 = g.addPoint(x1+xShift,y1+yShift);
p2 = g.addPoint(x2+xShift,y2+yShift);
p3 = g.addPoint(x3+xShift,y3+yShift);
p4 = g.addPoint(x4+xShift,y4+yShift);
p5 = g.addPoint(x5+xShift,y5+yShift);
p6 = g.addPoint(x6+xShift,y6+yShift);
p7 = g.addPoint(x7+xShift,y7+yShift);

% add straight edges

% stator yoke bottom edge
e1 = g.addSegment(p1,p2);

% stator yoke side edge
e2 = g.addSegment(p2,p3);

% common edge between the stator yoke and coil
e3 = g.addSegment(p3,p4);

% common edge between the stator tooth and coil
e4 = g.addSegment(p4,p5);

% stator tooth surface facing the air gap
e5 = g.addSegment(p5,p6);

% stator tooth centerline
e6 = g.addSegment(p6,p1);

% stator slot centerline
e7 = g.addSegment(p3,p7);

% coil surface facing the air gap
e8 = g.addSegment(p7,p5);

% add closed loops (counterclockwise orientation)
if mirrorFlag

    % mirrored stator iron core
    l1 = g.addLoop(-e6,-e5,-e4,-e3,-e2,-e1);

    % mirrored stator coil
    l2 = g.addLoop(e3,e4,-e8,-e7);

else

    % stator iron core
    l1 = g.addLoop(e1,e2,e3,e4,e5,e6);

    % stator coil
    l2 = g.addLoop(e7,e8,-e4,-e3);

end

% add faces
g.addFace(name1,l1);
g.addFace(name2,l2);

% set face colors
g.setFaceColor(name1,200,200,200);
g.setFaceColor(name2,255,137,39);

% visualize geometry in debug mode
if debugMode

    close all;

    g.showSketch;
    g.showFaces;

end

end