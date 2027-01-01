% EMDLAB: Electrical Machines Design Laboratory
% Tooth and coil geometry template:
% outer-rotor switched reluctance motor (SRM)
% with constant tooth width and semi-rectangular coil
%
% Input parameters:
%   g      : 2D geometry database
%   ID     : Inner diameter [mm]
%   OD     : Outer diameter [mm]
%   Ntooth : Number of teeth
%   g_beta : Ratio of tooth arc angle to tooth pitch angle
%   g_wy   : Ratio of yoke thickness to tooth width
%   name1  : Iron core face name
%   name2  : Coil face name
%   name3  : Air pocket face name
%
% The template generates one half of a tooth pitch,
% including the iron core, coil and air pocket.

function emdlab_g2d_lib_tc_srm8(g, ID, OD, Ntooth, g_beta, g_wy, name1, name2, name3)

% detect debug mode
debugMode = nargin == 0;

% default arguments for debug mode
if debugMode

    g = emdlab_g2d_db;
    ID = 75;
    OD = 125;
    Ntooth = 8;
    g_beta = 0.3;
    g_wy = 0.4;
    name1 = 'rotor';
    name2 = 'rc';
    name3 = 'rap';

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
    error('Iron core, coil and air pocket face names must be different.');
end

% check unfeasible geometries
if ID >= OD
    error('OD must be greater than ID.');
end

% calculate inner and outer radii
ri = ID/2;
ro = OD/2;

% tooth pitch angle
alpha_t = 2*pi/Ntooth;

% tooth arc angle
beta_t = g_beta*alpha_t;

% tooth width
wt = 2*ro*sin(beta_t/2);

% yoke thickness
wy = g_wy*wt;

% tooth root radius
rr = ri+wy;

% check yoke thickness
if rr >= ro
    error('Yoke thickness is too large.');
end

% check tooth width at the root
if wt >= 2*rr*sin(alpha_t/2)
    error('Tooth width is too large at the tooth root.');
end

% tooth root angle
gamma_tr = 2*asin(wt/(2*rr));

% define geometry point coordinates

% points on the tooth centerline
x2 = ri;
y2 = 0;

x3 = ro;
y3 = 0;

% tooth tip point
x4 = ro*cos(beta_t/2);
y4 = ro*sin(beta_t/2);

% outer point on the half-tooth pitch boundary
x5 = ro*cos(alpha_t/2);
y5 = ro*sin(alpha_t/2);

% inner point on the half-tooth pitch boundary
x6 = ri*cos(alpha_t/2);
y6 = ri*sin(alpha_t/2);

% tooth root point
x7 = rr*cos(gamma_tr/2);
y7 = rr*sin(gamma_tr/2);

% calculate coil inner corner on the half-tooth pitch boundary
% intersection of the vertical line passing through p7
% with the half-tooth pitch boundary
x8 = x7;
y8 = x8*tan(alpha_t/2);

% check coil height
if y8 <= y7
    error('Insufficient tangential space for the coil.');
end

% check coil inner corner position
if hypot(x8,y8) >= ro
    error('The coil inner corner exceeds the outer radius.');
end

% calculate coil outer corner on the outer circular surface
% intersection of the horizontal line passing through p8
% with the outer circular surface
x9 = sqrt(ro^2-y8^2);
y9 = y8;

% check coil dimensions
if x9 <= x8
    error('Insufficient radial space for the coil.');
end

if y9 <= y4 || y9 >= y5
    error('Invalid coil outer corner position.');
end

% add points to the geometry database

% origin
p1 = g.addPoint(0,0);

% points on the tooth centerline
p2 = g.addPoint(x2,y2);
p3 = g.addPoint(x3,y3);

% tooth tip point
p4 = g.addPoint(x4,y4);

% points on the half-tooth pitch boundary
p5 = g.addPoint(x5,y5);
p6 = g.addPoint(x6,y6);

% tooth root point
p7 = g.addPoint(x7,y7);

% coil corner points
p8 = g.addPoint(x8,y8);
p9 = g.addPoint(x9,y9);

% add straight and circular edges

% tooth centerline
e1 = g.addSegment(p2,p3);

% tooth outer surface
e2 = g.addArc(p1,p3,p4,1);

% tooth side edge
e3 = g.addSegment(p4,p7);

% coil inner edge
e4 = g.addSegment(p7,p8);

% yoke side edge
e5 = g.addSegment(p8,p6);

% inner circular surface
e6 = g.addArc(p1,p6,p2,0);

% coil outer circular surface
e7 = g.addArc(p1,p4,p9,1);

% air pocket outer circular surface
e8 = g.addArc(p1,p9,p5,1);

% air pocket side edge
e9 = g.addSegment(p5,p8);

% common edge between coil and air pocket
e10 = g.addSegment(p9,p8);

% add closed loops (counterclockwise orientation)

% iron core
l1 = g.addLoop(e1,e2,e3,e4,e5,e6);

% coil
l2 = g.addLoop(e7,e10,-e4,-e3);

% air pocket
l3 = g.addLoop(e8,e9,-e10);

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