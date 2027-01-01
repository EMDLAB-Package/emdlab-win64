% EMDLAB: Electrical Machines Design Laboratory
% Tooth and coil geometry template:
% outer-rotor switched reluctance motor (SRM)
% with constant tooth width and rectangular coil
% considering clearance between adjacent coils
%
% Input parameters:
%   g      : 2D geometry database
%   ID     : Inner diameter [mm]
%   OD     : Outer diameter [mm]
%   Ntooth : Number of teeth
%   g_beta : Ratio of tooth arc angle to tooth pitch angle
%   g_wy   : Ratio of yoke thickness to tooth width
%   bw0    : Minimum distance between adjacent coils [mm]
%   name1  : Iron core face name
%   name2  : Coil face name
%   name3  : Air pocket face name prefix
%
% The template generates one half of a tooth pitch,
% including the iron core, rectangular coil and three air pockets.

function emdlab_g2d_lib_tc_srm6(g, ID, OD, Ntooth, g_beta, g_wy, bw0, name1, name2, name3)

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
    bw0 = 2;
    name1 = 'rotor';
    name2 = 'rc';
    name3 = 'rap';

end

% check number of input arguments
if ~debugMode && nargin ~= 10
    error('Invalid number of input arguments.');
end

% check input arguments
validateattributes(g,{'emdlab_g2d_db'},{'scalar'});
validateattributes(ID,{'double'},{'scalar','real','finite','positive'});
validateattributes(OD,{'double'},{'scalar','real','finite','positive'});
validateattributes(Ntooth,{'double'},{'scalar','real','finite','integer','>=',3});
validateattributes(g_beta,{'double'},{'scalar','real','finite','positive','<',1});
validateattributes(g_wy,{'double'},{'scalar','real','finite','positive'});
validateattributes(bw0,{'double'},{'scalar','real','finite','positive'});

validateattributes(name1,{'char'},{'row','nonempty'});
validateattributes(name2,{'char'},{'row','nonempty'});
validateattributes(name3,{'char'},{'row','nonempty'});

% define air pocket face names
name31 = [name3,'1'];
name32 = [name3,'2'];
name33 = [name3,'3'];

% check face names
if numel(unique({name1,name2,name31,name32,name33})) ~= 5
    error('Geometry face names must be different.');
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

% half-tooth pitch angle
theta = alpha_t/2;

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
if wt >= 2*rr*sin(theta)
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
x5 = ro*cos(theta);
y5 = ro*sin(theta);

% yoke point on the half-tooth pitch boundary
x6 = rr*cos(theta);
y6 = rr*sin(theta);

% inner point on the half-tooth pitch boundary
x7 = ri*cos(theta);
y7 = ri*sin(theta);

% tooth root point
x8 = rr*cos(gamma_tr/2);
y8 = rr*sin(gamma_tr/2);

% calculate maximum allowable clearance between coils
bw0_max = 2*(x8*sin(theta)-y8*cos(theta));

% check clearance between adjacent coils
if bw0 >= bw0_max
    error(['The clearance between adjacent coils is too large. ', ...
        'bw0 must be smaller than %.6f mm.'],bw0_max);
end

% calculate rectangular coil corner points

% inner coil corner considering inter-coil clearance
x9 = x8;
y9 = x9*tan(theta)-bw0/(2*cos(theta));

% check tangential coil dimensions
if y9 <= y8
    error('Insufficient tangential space for the rectangular coil.');
end

% check inner coil corner position
if hypot(x9,y9) >= ro
    error('The inner coil corner exceeds the outer radius.');
end

% outer coil corner on the outer circular surface
x10 = sqrt(ro^2-y9^2);
y10 = y9;

% outer coil corner on the tooth side
x11 = x10;
y11 = y8;

% check radial coil dimensions
if x10 <= x9
    error('Insufficient radial space for the rectangular coil.');
end

% check outer coil corner position
if x11 >= x4
    error('Invalid coil corner position on the tooth side.');
end

% additional point on the half-tooth pitch boundary
% this point separates the two air pockets
x12 = x8;
y12 = x12*tan(theta);

% check additional point position
if hypot(x12,y12) >= ro
    error('Insufficient space on the half-tooth pitch boundary.');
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
p7 = g.addPoint(x7,y7);

% tooth root point
p8 = g.addPoint(x8,y8);

% rectangular coil corner points
p9  = g.addPoint(x9,y9);
p10 = g.addPoint(x10,y10);
p11 = g.addPoint(x11,y11);

% additional point on the half-tooth pitch boundary
p12 = g.addPoint(x12,y12);

% add straight and circular edges

% tooth centerline
e1 = g.addSegment(p2,p3);

% tooth outer surface
e2 = g.addArc(p1,p3,p4,1);

% tooth side edges
e3 = g.addSegment(p4,p11);
e4 = g.addSegment(p11,p8);

% yoke outer surface
e5 = g.addArc(p1,p8,p6,1);

% yoke side edge
e6 = g.addSegment(p6,p7);

% inner circular surface
e7 = g.addArc(p1,p7,p2,0);

% outer circular surface near the tooth tip
e8 = g.addArc(p1,p4,p10,1);

% remaining outer circular surface
e9 = g.addArc(p1,p10,p5,1);

% edges on the half-tooth pitch boundary
e10 = g.addSegment(p5,p12);
e11 = g.addSegment(p12,p6);

% rectangular coil edges
e12 = g.addSegment(p11,p10);
e13 = g.addSegment(p10,p9);
e14 = g.addSegment(p9,p8);

% additional edge between the coil corner
% and the half-tooth pitch boundary
e15 = g.addSegment(p9,p12);

% add closed loops (counterclockwise orientation)

% iron core
l1 = g.addLoop(e1,e2,e3,e4,e5,e6,e7);

% rectangular coil
l2 = g.addLoop(-e4,e12,e13,e14);

% air pocket near the outer circular surface
l3 = g.addLoop(e8,-e12,-e3);

% air pocket between adjacent coils
l4 = g.addLoop(e9,e10,-e15,-e13);

% air pocket near the yoke
l5 = g.addLoop(-e14,e15,e11,-e5);

% add faces
g.addFace(name1,l1);
g.addFace(name2,l2);
g.addFace(name31,l3);
g.addFace(name32,l4);
g.addFace(name33,l5);

% set face colors
g.setFaceColor(name1,200,200,200);
g.setFaceColor(name2,255,137,39);
g.setFaceColor(name31,0,255,255);
g.setFaceColor(name32,0,255,255);
g.setFaceColor(name33,0,255,255);

% visualize geometry in debug mode
if debugMode

    close all;

    g.showSketch;
    g.showFaces;

end

end