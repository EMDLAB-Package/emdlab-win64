% EMDLAB: Electrical Machines Design Laboratory
% Tooth and coil geometry template:
% outward-facing SRM tooth with constant tooth width
%
% This template is designed for structured quadrilateral
% mesh generation using four-sided geometry faces.
%
% Input parameters:
%   g      : 2D geometry database
%   ID     : Inner diameter [mm]
%   OD     : Outer diameter [mm]
%   Ntooth : Number of teeth
%   g_beta : Ratio of tooth arc angle to tooth pitch angle
%   g_wy   : Ratio of yoke thickness to tooth width
%   name1  : Iron core face name prefix
%   name2  : Coil face name
%
% The template generates one half of a tooth pitch
% using four four-sided faces:
%
%   name1 + "1" : Yoke below the tooth
%   name1 + "2" : Tooth
%   name1 + "3" : Yoke below the slot
%   name2       : Coil

function emdlab_g2d_lib_tc_srm302(g, ID, OD, Ntooth, g_beta, g_wy, name1, name2)

% detect debug mode
debugMode = nargin == 0;

% default arguments for debug mode
if debugMode

    g = emdlab_g2d_db;
    ID = 45;
    OD = 74;
    Ntooth = 6;
    g_beta = 0.4;
    g_wy = 0.4;
    name1 = 'rotor';
    name2 = 'rca';

end

% check number of input arguments
if ~debugMode && nargin ~= 8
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

% define iron core face names
name11 = [name1,'1'];
name12 = [name1,'2'];
name13 = [name1,'3'];

% check face names
if numel(unique({name11,name12,name13,name2})) ~= 4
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

% tooth centerline at the inner surface
x1 = ri;
y1 = 0;

% tooth centerline at the tooth root radius
x2 = rr;
y2 = 0;

% tooth centerline at the outer surface
x3 = ro;
y3 = 0;

% tooth tip point
x4 = ro*cos(beta_t/2);
y4 = ro*sin(beta_t/2);

% tooth root point
x5 = rr*cos(gamma_tr/2);
y5 = rr*sin(gamma_tr/2);

% yoke outer surface on the half-tooth pitch boundary
x6 = rr*cos(alpha_t/2);
y6 = rr*sin(alpha_t/2);

% inner surface on the half-tooth pitch boundary
x7 = ri*cos(alpha_t/2);
y7 = ri*sin(alpha_t/2);

% inner surface below the tooth root
x8 = ri*cos(gamma_tr/2);
y8 = ri*sin(gamma_tr/2);

% outer surface on the half-tooth pitch boundary
x9 = ro*cos(alpha_t/2);
y9 = ro*sin(alpha_t/2);

% add points to the geometry database
p1 = g.addPoint(x1,y1);
p2 = g.addPoint(x2,y2);
p3 = g.addPoint(x3,y3);
p4 = g.addPoint(x4,y4);
p5 = g.addPoint(x5,y5);
p6 = g.addPoint(x6,y6);
p7 = g.addPoint(x7,y7);
p8 = g.addPoint(x8,y8);
p9 = g.addPoint(x9,y9);

% origin
o = g.addPoint(0,0);

% add straight and circular edges

% yoke centerline
e1 = g.addSegment(p1,p2);

% tooth centerline
e2 = g.addSegment(p2,p3);

% tooth outer surface
e3 = g.addArc(o,p3,p4,1);

% common edge between the tooth and coil
e4 = g.addSegment(p4,p5);

% common edge between the yoke and coil
e5 = g.addArc(o,p5,p6,1);

% yoke edge on the half-tooth pitch boundary
e6 = g.addSegment(p6,p7);

% inner surface below the slot
e7 = g.addArc(o,p7,p8,0);

% inner surface below the tooth
e8 = g.addArc(o,p8,p1,0);

% common edge between the tooth and yoke
e9 = g.addArc(o,p2,p5,1);

% common edge between the two yoke faces
e10 = g.addSegment(p5,p8);

% coil edge on the half-tooth pitch boundary
e11 = g.addSegment(p9,p6);

% coil outer circular surface
e12 = g.addArc(o,p4,p9,1);

% add closed loops (counterclockwise orientation)
% each loop consists of exactly four edges

% yoke below the tooth
l1 = g.addLoop(e1,e9,e10,e8);

% tooth
l2 = g.addLoop(e2,e3,e4,-e9);

% yoke below the slot
l3 = g.addLoop(e5,e6,e7,-e10);

% coil
l4 = g.addLoop(e12,e11,-e5,-e4);

% add faces
g.addFace(name11,l1);
g.addFace(name12,l2);
g.addFace(name13,l3);
g.addFace(name2,l4);

% set face colors
g.setFaceColor(name11,200,200,200);
g.setFaceColor(name12,200,200,200);
g.setFaceColor(name13,200,200,200);
g.setFaceColor(name2,255,137,39);

% visualize geometry in debug mode
if debugMode

    close all;

    g.showSketch;
    g.showFaces;

end

end