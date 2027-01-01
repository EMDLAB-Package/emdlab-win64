% EMDLAB: Electrical Machines Design Laboratory
% Tooth and coil geometry template:
% outer-rotor switched reluctance motor (SRM)
% with constant tooth width and rectangular coil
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
%   name3  : Air pocket face name prefix
%
% The template generates one half of a tooth pitch, including
% the iron core, rectangular coil and three air pockets.

function emdlab_g2d_lib_tc_srm4(g, ID, OD, Ntooth, g_beta, g_wy, name1, name2, name3)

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

% tooth tip point
x4 = ro*cos(beta_t/2);
y4 = ro*sin(beta_t/2);

% outer point on the half-tooth pitch boundary
x5 = ro*cos(alpha_t/2);
y5 = ro*sin(alpha_t/2);

% yoke point on the half-tooth pitch boundary
x6 = rr*cos(alpha_t/2);
y6 = rr*sin(alpha_t/2);

% tooth root point
x8 = rr*cos(gamma_tr/2);
y8 = rr*sin(gamma_tr/2);

% calculate rectangular coil corner on the pitch boundary
[x9,y9] = g.getIntersectionLineLine( ...
    x8,y8,0,1,0,0,x6,y6);

% check intersection
if isempty(x9) || isempty(y9)
    error('Unable to calculate the rectangular coil corner.');
end

% check rectangular coil width
if ~isfinite(x9) || ~isfinite(y9) || y9 <= y8
    error('Invalid rectangular coil width.');
end

% check coil corner position
if hypot(x9,y9) >= ro
    error('The rectangular coil corner exceeds the outer radius.');
end

% calculate intersection with the outer circular surface
[x10,y10] = g.getIntersectionLineArc( ...
    x9,y9,1,0,0,0,ro,beta_t*90/pi,alpha_t*90/pi);

% check intersection
if isempty(x10) || isempty(y10)
    error('Unable to calculate the coil outer corner.');
end

% calculate rectangular coil corner on the tooth side
[x11,y11] = g.getIntersectionLineLine( ...
    x8,y8,1,0,x10,y10,0,1);

% check intersection
if isempty(x11) || isempty(y11)
    error('Unable to calculate the coil corner on the tooth side.');
end

% check rectangular coil dimensions
if any(~isfinite([x10,y10,x11,y11])) || ...
        x10 <= x9 || x11 <= x8 || x11 >= x4
    error('Invalid rectangular coil dimensions.');
end

% add points to the geometry database

% origin
p1 = g.addPoint(0,0);

% points on the tooth centerline
p2 = g.addPoint(ri,0);
p3 = g.addPoint(ro,0);

% tooth tip point
p4 = g.addPoint(x4,y4);

% points on the half-tooth pitch boundary
p5 = g.addPoint(x5,y5);
p6 = g.addPoint(x6,y6);

p7 = g.addPoint(ri*cos(alpha_t/2), ...
                ri*sin(alpha_t/2));

% tooth root point
p8 = g.addPoint(x8,y8);

% rectangular coil corner points
p9  = g.addPoint(x9,y9);
p10 = g.addPoint(x10,y10);
p11 = g.addPoint(x11,y11);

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

% air pocket outer surfaces
e8 = g.addArc(p1,p4,p10,1);
e9 = g.addArc(p1,p10,p5,1);

% edges on the half-tooth pitch boundary
e10 = g.addSegment(p5,p9);
e11 = g.addSegment(p9,p6);

% rectangular coil edges
e12 = g.addSegment(p11,p10);
e13 = g.addSegment(p10,p9);
e14 = g.addSegment(p9,p8);

% add closed loops (counterclockwise orientation)

% iron core
l1 = g.addLoop(e1,e2,e3,e4,e5,e6,e7);

% rectangular coil
l2 = g.addLoop(e12,e13,e14,-e4);

% air pocket near the tooth tip
l3 = g.addLoop(e8,-e12,-e3);

% air pocket near the outer pitch boundary
l4 = g.addLoop(e9,e10,-e13);

% air pocket near the yoke
l5 = g.addLoop(e11,-e5,-e14);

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