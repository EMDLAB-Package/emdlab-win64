% EMDLAB: Electrical Machines Design Laboratory
% Stator tooth and coil geometry template:
% inner-rotor switched reluctance motor (SRM)
% with constant tooth width and semi-rectangular coil
%
% Input parameters:
%   g      : 2D geometry database
%   ID     : Stator inner diameter [mm]
%   OD     : Stator outer diameter [mm]
%   Ntooth : Number of stator teeth
%   g_beta : Ratio of tooth arc angle to tooth pitch angle
%   g_wy   : Ratio of yoke thickness to tooth width
%   name1  : Stator core face name
%   name2  : Stator coil face name
%   name3  : Stator air pocket face name
%
% The template generates one half of a stator tooth pitch,
% including the iron core, coil and air pocket.

function emdlab_g2d_lib_tc_srm7(g, ID, OD, Ntooth, g_beta, g_wy, name1, name2, name3)

% detect debug mode
debugMode = nargin == 0;

% default arguments for debug mode
if debugMode

    g = emdlab_g2d_db;
    ID = 75;
    OD = 125;
    Ntooth = 8;
    g_beta = 0.5;
    g_wy = 0.4;
    name1 = 'stator';
    name2 = 'sca';
    name3 = 'sap';

end

% check number of input arguments
if ~debugMode && nargin ~= 9
    error('Invalid number of input arguments.');
end

% check input arguments
validateattributes(g,{'emdlab_g2d_db'},{'scalar'});
validateattributes(ID,{'double'},{'scalar','real','finite','positive'});
validateattributes(OD,{'double'},{'scalar','real','finite','positive'});
validateattributes(Ntooth,{'double'},{'scalar','real','finite','integer','>=',3});
validateattributes(g_beta,{'double'},{'scalar','real','finite','positive','<',1});
validateattributes(g_wy,{'double'},{'scalar','real','finite','positive'});

validateattributes(name1,{'char'},{'row','nonempty'});
validateattributes(name2,{'char'},{'row','nonempty'});
validateattributes(name3,{'char'},{'row','nonempty'});

% check face names
if numel(unique({name1,name2,name3})) ~= 3
    error('Stator, coil and air pocket face names must be different.');
end

% check unfeasible geometries
if ID >= OD
    error('OD must be greater than ID.');
end

% calculate stator radii
ri = ID/2;
ro = OD/2;

% stator tooth pitch angle
alpha_t = 2*pi/Ntooth;

% stator tooth arc angle
beta_t = g_beta*alpha_t;

% stator tooth width
wt = 2*ri*sin(beta_t/2);

% stator yoke thickness
wy = g_wy*wt;

% stator tooth root radius
rr = ro-wy;

% check stator yoke thickness
if rr <= ri
    error('Stator yoke thickness is too large.');
end

% define geometry point coordinates

% points on the stator tooth centerline
x2 = ri;
y2 = 0;

x3 = ro;
y3 = 0;

% point on the stator outer surface
x4 = ro*cos(alpha_t/2);
y4 = ro*sin(alpha_t/2);

% yoke point on the half-tooth pitch boundary
x5 = rr*cos(alpha_t/2);
y5 = rr*sin(alpha_t/2);

% inner point on the half-tooth pitch boundary
x6 = ri*cos(alpha_t/2);
y6 = ri*sin(alpha_t/2);

% stator tooth tip point
x7 = ri*cos(beta_t/2);
y7 = ri*sin(beta_t/2);

% calculate coil outer corner on the stator yoke
% intersection of the horizontal line passing through
% point p6 with the stator yoke inner circular surface
x8 = sqrt(rr^2-y6^2);
y8 = y6;

% calculate coil outer corner on the tooth side
x9 = x8;
y9 = y7;

% check coil dimensions
if x9 <= x7
    error('Insufficient radial space for the stator coil.');
end

if y8 <= y9
    error('Insufficient tangential space for the stator coil.');
end

% add points to the geometry database

% origin
p1 = g.addPoint(0,0);

% points on the stator tooth centerline
p2 = g.addPoint(x2,y2);
p3 = g.addPoint(x3,y3);

% points on the half-tooth pitch boundary
p4 = g.addPoint(x4,y4);
p5 = g.addPoint(x5,y5);
p6 = g.addPoint(x6,y6);

% stator tooth tip point
p7 = g.addPoint(x7,y7);

% stator coil outer corner points
p8 = g.addPoint(x8,y8);
p9 = g.addPoint(x9,y9);

% add straight and circular edges

% stator tooth centerline
e1 = g.addSegment(p2,p3);

% stator outer surface
e2 = g.addArc(p1,p3,p4,1);

% stator yoke side edge
e3 = g.addSegment(p4,p5);

% air pocket side edge
e4 = g.addSegment(p5,p6);

% stator coil inner circular surface
e5 = g.addArc(p1,p6,p7,0);

% stator tooth inner surface
e6 = g.addArc(p1,p7,p2,0);

% stator tooth side edge
e7 = g.addSegment(p7,p9);

% stator coil outer edge
e8 = g.addSegment(p9,p8);

% stator yoke inner surface
e9 = g.addArc(p1,p8,p5,1);

% common edge between coil and air pocket
e10 = g.addSegment(p8,p6);

% add closed loops (counterclockwise orientation)

% stator iron core
l1 = g.addLoop(e1,e2,e3,-e9,-e8,-e7,e6);

% stator coil
l2 = g.addLoop(e7,e8,e10,e5);

% stator air pocket
l3 = g.addLoop(-e10,e9,e4);

% add faces
g.addFace(name1,l1);
g.addFace(name2,l2);
g.addFace(name3,l3);

% set face colors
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