% EMDLAB: Electrical Machines Design Laboratory
% Stator tooth and coil geometry template:
% linear electrical machine with constant tooth width
% and rounded slot-bottom corners
%
% Input parameters:
%   g          : EMDLAB 2D geometry database
%   wst        : Stator tooth width [mm]
%   wss        : Stator slot width [mm]
%   dsy        : Stator yoke thickness [mm]
%   dss        : Stator slot depth [mm]
%   frr        : Slot-bottom fillet radius ratio
%   xShift     : Horizontal displacement [mm]
%   yShift     : Vertical displacement [mm]
%   mirrorFlag : Mirror geometry with respect to the x-axis
%   name1      : Stator iron core face name
%   name2      : Stator coil face name
%
% The template generates one half of a stator tooth pitch,
% including the stator iron core and coil region.
%
% The slot-bottom fillet radius is calculated as:
%
%   r_fillet = frr*wss/2
%
% Special geometry configurations:
%   frr <= 0    : Rectangular slot using tc101
%   0 < frr < 1 : Partially rounded slot bottom
%   frr >= 1    : Fully rounded slot bottom
%
% The geometry can be mirrored with respect to the x-axis
% before applying horizontal and vertical displacements.
%
% All closed loops are counterclockwise for both normal
% and mirrored configurations.

function emdlab_g2d_lib_tc105(g, wst, wss, dsy, dss, ...
    frr, xShift, yShift, mirrorFlag, name1, name2)

% detect debug mode
debugMode = nargin == 0;

% default arguments for debug mode
if debugMode

    g = emdlab_g2d_db;

    % stator tooth and slot dimensions
    wst = 10;
    wss = 12;
    dsy = 7;
    dss = 20;

    % slot-bottom fillet radius ratio
    frr = 0.7;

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
if ~debugMode && nargin ~= 11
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

validateattributes(frr,{'double'}, ...
    {'scalar','real','finite'});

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

% calculate stator slot pitch
tau_s = wst+wss;

% calculate half-slot pitch
tau_sh = tau_s/2;

% calculate total stator height
hs = dsy+dss;

% limit fillet radius ratio
frr = min(max(frr,0),1);

% calculate slot-bottom fillet radius
r_fillet = frr*wss/2;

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

if r_fillet > dss+tol
    error('Fillet radius must not exceed the slot depth.');
end

% *********************************************************************
% generate geometry without a slot-bottom fillet
% *********************************************************************

if r_fillet <= tol

    emdlab_g2d_lib_tc101( ...
        g,wst,wss,dsy,dss, ...
        xShift,yShift,mirrorFlag,name1,name2);

    % visualize geometry in debug mode
    if debugMode

        close all;

        g.setMeshMaxLength(0.2);

        g.showSketch;
        g.showFaces;

    end

    return;

end

% *********************************************************************
% detect special geometry configurations
% *********************************************************************

% detect fully rounded slot bottom
fullFillet = (wss/2-r_fillet) <= tol;

% detect fillet extending over the entire slot depth
fullDepth = abs(dss-r_fillet) <= tol;

% adjust fillet radius for limiting configurations
if fullFillet && fullDepth

    if wss/2 ~= dss
        error('Inconsistent full-depth and full-width fillet dimensions.');
    end

    r_fillet = wss/2;

elseif fullFillet

    r_fillet = wss/2;

elseif fullDepth

    r_fillet = dss;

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

% horizontal tangency point of the fillet
x4 = wst/2+r_fillet;
y4 = dsy;

% vertical tangency point of the fillet
x5 = wst/2;
y5 = dsy+r_fillet;

% stator tooth tip corner
x6 = wst/2;
y6 = hs;

% tooth centerline at the air-gap surface
x7 = 0;
y7 = hs;

% slot centerline at the air-gap surface
x8 = tau_sh;
y8 = hs;

% center of the slot-bottom fillet
x9 = x4;
y9 = y5;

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

% stator yoke bottom corners
p1 = g.addPoint(x1+xShift,y1+yShift);
p2 = g.addPoint(x2+xShift,y2+yShift);

% stator yoke corner on the slot centerline
p3 = g.addPoint(x3+xShift,y3+yShift);

% horizontal tangency point of the fillet
if fullFillet

    % points 3 and 4 coincide
    p4 = p3;

else

    p4 = g.addPoint(x4+xShift,y4+yShift);

end

% vertical tangency point of the fillet
p5 = g.addPoint(x5+xShift,y5+yShift);

% stator tooth tip corner
if fullDepth

    % points 5 and 6 coincide
    p6 = p5;

else

    p6 = g.addPoint(x6+xShift,y6+yShift);

end

% points on the air-gap surface
p7 = g.addPoint(x7+xShift,y7+yShift);
p8 = g.addPoint(x8+xShift,y8+yShift);

% center of the slot-bottom fillet
if fullFillet && fullDepth

    % points 8 and 9 coincide
    p9 = p8;

else

    p9 = g.addPoint(x9+xShift,y9+yShift);

end

% *********************************************************************
% add straight and circular edges
% *********************************************************************

% stator yoke bottom edge
e1 = g.addSegment(p1,p2);

% stator yoke side edge
e2 = g.addSegment(p2,p3);

% horizontal slot-bottom edge
if fullFillet

    % no horizontal edge is required
    e3 = [];

else

    e3 = g.addSegment(p3,p4);

end

% slot-bottom fillet
%
% The circular arc direction is reversed when
% the geometry is mirrored.

e4 = g.addArc(p9,p4,p5,double(mirrorFlag));

% vertical stator tooth side edge
if fullDepth

    % no vertical edge is required
    e5 = [];

else

    e5 = g.addSegment(p5,p6);

end

% stator tooth surface facing the air gap
e6 = g.addSegment(p6,p7);

% stator tooth centerline
e7 = g.addSegment(p7,p1);

% stator slot centerline
e8 = g.addSegment(p3,p8);

% stator coil surface facing the air gap
e9 = g.addSegment(p8,p6);

% *********************************************************************
% define closed boundary paths
% *********************************************************************

% common boundary between the stator iron core and coil
sharedEdges = [e3,e4,e5];

% stator iron core boundary
coreEdges = [e1,e2,sharedEdges,e6,e7];

% stator coil boundary
coilEdges = [e8,e9,-fliplr(sharedEdges)];

% correct loop orientations for mirrored geometry
if mirrorFlag

    coreEdges = -fliplr(coreEdges);
    coilEdges = -fliplr(coilEdges);

end

% *********************************************************************
% add closed loops (counterclockwise orientation)
% *********************************************************************

% stator iron core
l1 = g.addLoop(coreEdges);

% stator coil
l2 = g.addLoop(coilEdges);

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

    g.setMeshMaxLength(0.2);

    g.showSketch;
    g.showFaces;

end

end