% EMDLAB: Electrical Machines Design Laboratory
% Stator tooth and coil geometry template:
% linear electrical machine with constant tooth width,
% rectangular slots and double-layer winding
%
% Input parameters:
%   g          : EMDLAB 2D geometry database
%   wst        : Stator tooth width [mm]
%   wss        : Stator slot width [mm]
%   dsy        : Stator yoke thickness [mm]
%   dss        : Total stator slot depth [mm]
%   xShift     : Horizontal displacement [mm]
%   yShift     : Vertical displacement [mm]
%   mirrorFlag : Mirror geometry with respect to the x-axis
%   name1      : Stator iron core face name
%   name2      : Stator coil face name prefix
%
% The template generates one half of a stator tooth pitch,
% including the stator iron core and two rectangular
% winding layers with equal depths.
%
% Coil face names:
%   [name2,'1'] : Coil layer adjacent to the stator yoke
%   [name2,'2'] : Coil layer adjacent to the air gap
%
% The geometry can be mirrored with respect to the x-axis
% before applying horizontal and vertical displacements.
%
% All closed loops are counterclockwise for both normal
% and mirrored configurations.

function emdlab_g2d_lib_tc121(g, wst, wss, dsy, dss, ...
    xShift, yShift, mirrorFlag, name1, name2)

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

    % geometry displacement
    xShift = 0;
    yShift = 0;

    % mirror geometry
    mirrorFlag = true;

    % geometry face names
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

validateattributes(mirrorFlag,{'logical','numeric'}, ...
    {'scalar','real','finite','binary'});

validateattributes(name1,{'char'},{'row','nonempty'});
validateattributes(name2,{'char'},{'row','nonempty'});

% convert mirror flag to logical
mirrorFlag = logical(mirrorFlag);

% define winding layer face names
name2a = [name2,'1'];
name2b = [name2,'2'];

% check geometry face names
if numel(unique({name1,name2a,name2b})) ~= 3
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

% calculate total stator height
hs = dsy+dss;

% calculate winding layer depth
dwl = dss/2;

% calculate position of the winding layer interface
ywl = dsy+dwl;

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

% check stator yoke thickness
if dsy <= tol
    error('Stator yoke thickness is too small.');
end

% check winding layer depth
if dwl <= tol
    error('Stator slot depth is too small for double-layer winding.');
end

% *********************************************************************
% define geometry point coordinates
% *********************************************************************

% stator yoke bottom edge
x1 = 0;
y1 = 0;

x2 = tau_sh;
y2 = 0;

% stator yoke and first winding layer interface
x3 = tau_sh;
y3 = dsy;

x4 = wth;
y4 = dsy;

% stator tooth tip corner
x5 = wth;
y5 = hs;

% tooth centerline at the air-gap surface
x6 = 0;
y6 = hs;

% slot centerline at the air-gap surface
x7 = tau_sh;
y7 = hs;

% winding layer interface on the tooth side
x8 = wth;
y8 = ywl;

% winding layer interface on the slot centerline
x9 = tau_sh;
y9 = ywl;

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

% stator yoke bottom edge
e1 = g.addSegment(p1,p2);

% stator yoke side edge
e2 = g.addSegment(p2,p3);

% common edge between the stator yoke and first coil layer
e3 = g.addSegment(p3,p4);

% common edge between the stator tooth and first coil layer
e4 = g.addSegment(p4,p8);

% stator tooth surface facing the air gap
e5 = g.addSegment(p5,p6);

% stator tooth centerline
e6 = g.addSegment(p6,p1);

% first coil layer edge on the slot centerline
e7 = g.addSegment(p3,p9);

% second coil layer surface facing the air gap
e8 = g.addSegment(p7,p5);

% common edge between the stator tooth and second coil layer
e9 = g.addSegment(p8,p5);

% second coil layer edge on the slot centerline
e10 = g.addSegment(p9,p7);

% common edge between the two winding layers
e11 = g.addSegment(p9,p8);

% *********************************************************************
% define closed boundary paths
% *********************************************************************

% stator iron core boundary
coreEdges = [e1,e2,e3,e4,e9,e5,e6];

% first winding layer boundary
coilEdges1 = [e7,e11,-e4,-e3];

% second winding layer boundary
coilEdges2 = [e10,e8,-e9,-e11];

% *********************************************************************
% correct loop orientations for mirrored geometry
% *********************************************************************

% Mirroring reverses the orientation of all boundary paths.
% Reverse the edge sequence and change the sign of each
% edge to maintain counterclockwise orientation.

if mirrorFlag

    coreEdges = -fliplr(coreEdges);

    coilEdges1 = -fliplr(coilEdges1);
    coilEdges2 = -fliplr(coilEdges2);

end

% *********************************************************************
% add closed loops (counterclockwise orientation)
% *********************************************************************

% stator iron core
l1 = g.addLoop(coreEdges);

% first winding layer adjacent to the stator yoke
l2 = g.addLoop(coilEdges1);

% second winding layer adjacent to the air gap
l3 = g.addLoop(coilEdges2);

% *********************************************************************
% add geometry faces
% *********************************************************************

g.addFace(name1,l1);
g.addFace(name2a,l2);
g.addFace(name2b,l3);

% *********************************************************************
% set face colors
% *********************************************************************

g.setFaceColor(name1,200,200,200);
g.setFaceColor(name2a,255,137,39);
g.setFaceColor(name2b,255,137,39);

% visualize geometry in debug mode
if debugMode

    close all;

    g.showSketch;
    g.showFaces;

end

end