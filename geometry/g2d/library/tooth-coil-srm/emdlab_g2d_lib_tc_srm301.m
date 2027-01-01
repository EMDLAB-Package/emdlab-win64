% EMDLAB: Electrical Machines Design Laboratory
% Stator tooth and coil geometry template:
% inner-rotor switched reluctance motor (SRM)
% with constant tooth width
%
% This template is designed for structured quadrilateral
% mesh generation using four-sided geometry faces.
%
% Input parameters:
%   g      : 2D geometry database
%   ISD    : Stator inner diameter [mm]
%   OSD    : Stator outer diameter [mm]
%   Ntooth : Number of stator teeth
%   g_beta : Ratio of tooth arc angle to tooth pitch angle
%   g_wy   : Ratio of yoke thickness to tooth width
%   name1  : Stator core face name prefix
%   name2  : Stator coil face name
%
% The template generates one half of a stator tooth pitch
% using four four-sided faces:
%
%   name1 + "1" : Stator tooth
%   name1 + "2" : Stator yoke above the tooth
%   name1 + "3" : Stator yoke above the slot
%   name2       : Stator coil

function emdlab_g2d_lib_tc_srm301(g, ISD, OSD, Ntooth, g_beta, g_wy, name1, name2)

% detect debug mode
debugMode = nargin == 0;

% default arguments for debug mode
if debugMode

    g = emdlab_g2d_db;
    ISD = 75;
    OSD = 125;
    Ntooth = 8;
    g_beta = 0.5;
    g_wy = 0.5;
    name1 = 'stator';
    name2 = 'sca';

end

% check number of input arguments
if ~debugMode && nargin ~= 8
    error('Invalid number of input arguments.');
end

% check input arguments
validateattributes(g,{'emdlab_g2d_db'},{'scalar'});
validateattributes(ISD,{'double'},{'scalar','real','finite','positive'});
validateattributes(OSD,{'double'},{'scalar','real','finite','positive'});
validateattributes(Ntooth,{'double'},{'scalar','real','finite','integer','>=',3});
validateattributes(g_beta,{'double'},{'scalar','real','finite','positive','<',1});
validateattributes(g_wy,{'double'},{'scalar','real','finite','positive'});

validateattributes(name1,{'char'},{'row','nonempty'});
validateattributes(name2,{'char'},{'row','nonempty'});

% define stator core face names
name11 = [name1,'1'];
name12 = [name1,'2'];
name13 = [name1,'3'];

% check face names
if numel(unique({name11,name12,name13,name2})) ~= 4
    error('Geometry face names must be different.');
end

% check unfeasible geometries
if ISD >= OSD
    error('OSD must be greater than ISD.');
end

% calculate stator radii
ri = ISD/2;
ro = OSD/2;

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

% check stator tooth width at the root
if wt >= 2*rr*sin(alpha_t/2)
    error('Stator tooth width is too large at the tooth root.');
end

% stator tooth root angle
gamma_tr = 2*asin(wt/(2*rr));

% define geometry point coordinates

% tooth centerline at the stator inner surface
x1 = ri;
y1 = 0;

% tooth centerline at the tooth root radius
x2 = rr;
y2 = 0;

% tooth centerline at the stator outer surface
x3 = ro;
y3 = 0;

% stator outer surface above the tooth root
x4 = ro*cos(gamma_tr/2);
y4 = ro*sin(gamma_tr/2);

% stator outer surface on the half-tooth pitch boundary
x5 = ro*cos(alpha_t/2);
y5 = ro*sin(alpha_t/2);

% stator yoke inner surface on the half-tooth pitch boundary
x6 = rr*cos(alpha_t/2);
y6 = rr*sin(alpha_t/2);

% stator tooth root point
x7 = rr*cos(gamma_tr/2);
y7 = rr*sin(gamma_tr/2);

% stator tooth tip point
x8 = ri*cos(beta_t/2);
y8 = ri*sin(beta_t/2);

% stator inner surface on the half-tooth pitch boundary
x9 = ri*cos(alpha_t/2);
y9 = ri*sin(alpha_t/2);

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

% tooth centerline
e1 = g.addSegment(p1,p2);

% yoke centerline
e2 = g.addSegment(p2,p3);

% stator outer surface above the tooth
e3 = g.addArc(o,p3,p4,1);

% stator outer surface above the slot
e4 = g.addArc(o,p4,p5,1);

% yoke edge on the half-tooth pitch boundary
e5 = g.addSegment(p5,p6);

% common edge between the yoke and coil
e6 = g.addArc(o,p6,p7,0);

% common edge between the tooth and coil
e7 = g.addSegment(p7,p8);

% stator tooth inner surface
e8 = g.addArc(o,p8,p1,0);

% common edge between the tooth and yoke
e9 = g.addArc(o,p2,p7,1);

% common edge between the two yoke faces
e10 = g.addSegment(p4,p7);

% coil edge on the half-tooth pitch boundary
e11 = g.addSegment(p6,p9);

% stator coil inner surface
e12 = g.addArc(o,p9,p8,0);

% add closed loops (counterclockwise orientation)
% each loop consists of exactly four edges

% stator tooth
l1 = g.addLoop(e1,e9,e7,e8);

% stator yoke above the tooth
l2 = g.addLoop(e2,e3,e10,-e9);

% stator yoke above the slot
l3 = g.addLoop(e4,e5,e6,-e10);

% stator coil
l4 = g.addLoop(-e7,-e6,e11,e12);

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