% EMDLAB: Electrical Machines Design Laboratory
% Stator tooth and coil geometry template:
% linear electrical machine with constant tooth width,
% rectangular slots and no stator yoke
%
% Input parameters:
%   g          : EMDLAB 2D geometry database
%   wst        : Stator tooth width [mm]
%   wss        : Stator slot width [mm]
%   dss        : Total stator slot depth [mm]
%   xShift     : Horizontal displacement [mm]
%   yShift     : Vertical displacement [mm]
%   mirrorFlag : Mirror geometry with respect to the x-axis
%   name1      : Stator tooth face name
%   name2      : Stator coil face name
%
% The template generates one half of a stator tooth pitch
% and one half of the total slot depth, including the
% stator tooth and rectangular coil region.
%
% Both geometry faces contain exactly four straight edges,
% making the template suitable for structured quadrilateral
% mesh generation.
%
% The geometry can be mirrored with respect to the x-axis
% before applying horizontal and vertical displacements.
%
% All closed loops are counterclockwise for both normal
% and mirrored configurations.

function emdlab_g2d_lib_tc109(g, wst, wss, dss, ...
    xShift, yShift, mirrorFlag, name1, name2)

% detect debug mode
debugMode = nargin == 0;

% default arguments for debug mode
if debugMode

    g = emdlab_g2d_db;

    % stator tooth and slot dimensions
    wst = 10;
    wss = 18;
    dss = 20;

    % geometry displacement
    xShift = 0;
    yShift = 0;

    % mirror geometry
    mirrorFlag = false;

    % geometry face names
    name1 = 'stator';
    name2 = 'sca';

end

% check number of input arguments
if ~debugMode && nargin ~= 9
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

validateattributes(xShift,{'double'}, ...
    {'scalar','real','finite'});

validateattributes(yShift,{'double'}, ...
    {'scalar','real','finite'});

validateattributes(mirrorFlag,{'logical','numeric'}, ...
    {'scalar','real','finite','binary'});

validateattributes(name1,{'char'},{'row','nonempty'});
validateattributes(name2,{'char'},{'row','nonempty'});

% convert mirror flag to logical
mirrorFlag = logical(mirrorFlag);

% check geometry face names
if strcmp(name1,name2)
    error('Stator and coil face names must be different.');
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

% *********************************************************************
% define geometry point coordinates
% *********************************************************************

% stator tooth bottom edge
x1 = 0;
y1 = 0;

x2 = wth;
y2 = 0;

% stator tooth upper edge
x3 = wth;
y3 = dsh;

x4 = 0;
y4 = dsh;

% stator coil corner points on the slot centerline
x5 = tau_sh;
y5 = 0;

x6 = tau_sh;
y6 = dsh;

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

% *********************************************************************
% add straight edges
% *********************************************************************

% stator tooth bottom edge
e1 = g.addSegment(p1,p2);

% common edge between the stator tooth and coil
e2 = g.addSegment(p2,p3);

% stator tooth upper edge
e3 = g.addSegment(p3,p4);

% stator tooth centerline
e4 = g.addSegment(p4,p1);

% stator coil bottom edge
e5 = g.addSegment(p2,p5);

% stator slot centerline
e6 = g.addSegment(p5,p6);

% stator coil upper edge
e7 = g.addSegment(p6,p3);

% *********************************************************************
% add closed loops (counterclockwise orientation)
% *********************************************************************

if mirrorFlag

    % mirrored stator tooth
    l1 = g.addLoop(-e4,-e3,-e2,-e1);

    % mirrored stator coil
    l2 = g.addLoop(e2,-e7,-e6,-e5);

else

    % stator tooth
    l1 = g.addLoop(e1,e2,e3,e4);

    % stator coil
    l2 = g.addLoop(e5,e6,e7,-e2);

end

% *********************************************************************
% add geometry faces
% *********************************************************************

g.addFace(name1,l1);
g.addFace(name2,l2);

% *********************************************************************
% set face colors
% *********************************************************************

g.setFaceColor(name1,200,200,200);
g.setFaceColor(name2,255,137,39);

% visualize geometry in debug mode
if debugMode

    close all;

    g.showSketch;
    g.showFaces;

end

end