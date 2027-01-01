% EMDLAB: Electrical Machines Design Laboratory
% Stator tooth and coil geometry template:
% outer-rotor switched reluctance motor (SRM)
% with constant tooth width
%
% Input parameters:
%   g      : 2D geometry database
%   ID     : Stator inner diameter [mm]
%   OD     : Stator outer diameter [mm]
%   Ntooth : Number of stator teeth
%   g_beta : Ratio of tooth arc angle to tooth pitch angle
%   g_wy   : Ratio of stator yoke thickness to tooth width
%   name1  : Stator core face name
%   name2  : Stator coil face name
%
% The template generates one half of a stator tooth pitch,
% including the stator iron core and coil region.

function emdlab_g2d_lib_tc_srm2(g, ID, OD, Ntooth, g_beta, g_wy, name1, name2)

% detect debug mode
debugMode = nargin == 0;

% default arguments for debug mode
if debugMode

    g = emdlab_g2d_db;
    ID = 80;
    OD = 140;
    Ntooth = 8;
    g_beta = 0.4;
    g_wy = 0.6;
    name1 = 'stator';
    name2 = 'sc';

end

% check number of input arguments
if ~debugMode && nargin ~= 8
    error('Invalid number of input arguments.');
end

% check input arguments
validateattributes(g,{'emdlab_g2d_db'},{'scalar'});
validateattributes(ID,{'double'},{'scalar','real','finite','positive'});
validateattributes(OD,{'double'},{'scalar','real','finite','positive'});
validateattributes(Ntooth,{'double'},{'scalar','real','finite','integer','>=',2});
validateattributes(g_beta,{'double'},{'scalar','real','finite','positive','<',1});
validateattributes(g_wy,{'double'},{'scalar','real','finite','positive'});

validateattributes(name1,{'char'},{'row','nonempty'});
validateattributes(name2,{'char'},{'row','nonempty'});

% check face names
if strcmp(name1,name2)
    error('Stator and coil face names must be different.');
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
wt = 2*ro*sin(beta_t/2);

% stator yoke thickness
wy = g_wy*wt;

% stator tooth root radius
rr = ri+wy;

% check stator yoke thickness
if rr >= ro
    error('Stator yoke thickness is too large.');
end

% check stator tooth width at the root
if wt >= 2*rr*sin(alpha_t/2)
    error('Stator tooth width is too large at the tooth root.');
end

% stator tooth root angle
gamma_tr = 2*asin(wt/(2*rr));

% define and add geometry points

% origin
p1 = g.addPoint(0,0);

% points on the stator tooth centerline
p2 = g.addPoint(ri,0);
p3 = g.addPoint(ro,0);

% stator tooth tip point
p4 = g.addPoint(ro*cos(beta_t/2), ...
                ro*sin(beta_t/2));

% points on the half-tooth pitch boundary
p5 = g.addPoint(ro*cos(alpha_t/2), ...
                ro*sin(alpha_t/2));

p6 = g.addPoint(rr*cos(alpha_t/2), ...
                rr*sin(alpha_t/2));

p7 = g.addPoint(ri*cos(alpha_t/2), ...
                ri*sin(alpha_t/2));

% stator tooth root point
p8 = g.addPoint(rr*cos(gamma_tr/2), ...
                rr*sin(gamma_tr/2));

% add straight and circular edges

% stator tooth centerline
e1 = g.addSegment(p2,p3);

% stator tooth outer surface
e2 = g.addArc(p1,p3,p4,1);

% stator tooth side edge
e3 = g.addSegment(p4,p8);

% stator yoke outer surface
e4 = g.addArc(p1,p8,p6,1);

% stator yoke side edge
e5 = g.addSegment(p6,p7);

% stator inner surface
e6 = g.addArc(p1,p7,p2,0);

% coil outer surface
e7 = g.addArc(p1,p4,p5,1);

% coil side edge
e8 = g.addSegment(p5,p6);

% add closed loops (counterclockwise orientation)

% stator iron core
l1 = g.addLoop(e1,e2,e3,e4,e5,e6);

% stator coil
l2 = g.addLoop(e7,e8,-e4,-e3);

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