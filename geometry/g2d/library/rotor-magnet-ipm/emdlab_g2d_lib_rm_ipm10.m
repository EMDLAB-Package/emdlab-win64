% EMDLAB: Electrical Machines Design Laboratory
% Rotor geometry template: V-shaped interior permanent magnet (IPM) rotor
%
% Input parameters:
%   g       : EMDLAB 2D geometry database
%   ID      : Rotor inner diameter [mm]
%   OD      : Rotor outer diameter [mm]
%   p       : Number of rotor poles
%   dm      : Permanent magnet thickness [mm]
%   alpha_v : V-shaped magnet opening angle [deg]
%   wtrib   : Tangential rib width [mm]
%   wrrib   : Radial rib width [mm]
%   bm0     : Outer flux barrier width [mm]
%   name1   : Rotor core face name
%   name2   : Permanent magnet face name
%   name3   : Flux barrier face name prefix

function emdlab_g2d_lib_rm_ipm10(g, ID, OD, p, dm, alpha_v, ...
    wtrib, wrrib, bm0, name1, name2, name3)

% Input arguments and default values for debugging
arguments
    g (1,1) emdlab_g2d_db = emdlab_g2d_db
    ID (1,1) double {mustBePositive,mustBeFinite} = 50
    OD (1,1) double {mustBePositive,mustBeFinite} = 90
    p (1,1) double {mustBePositive,mustBeInteger} = 8
    dm (1,1) double {mustBePositive,mustBeFinite} = 4
    alpha_v (1,1) double {mustBePositive,mustBeFinite} = 150
    wtrib (1,1) double {mustBeNonnegative,mustBeFinite} = 1
    wrrib (1,1) double {mustBeNonnegative,mustBeFinite} = 0
    bm0 (1,1) double {mustBeNonnegative,mustBeFinite} = 3
    name1 (1,:) char = 'rotor'
    name2 (1,:) char = 'magnet'
    name3 (1,:) char = 'rap'
end

% Check unfeasible geometries
if ID >= OD
    error('Rotor outer diameter must be greater than inner diameter.');
end

if p < 2 || mod(p,2) ~= 0
    error('The number of rotor poles must be a positive even integer.');
end

if alpha_v >= 180
    error('The magnet opening angle must be between 0 and 180 degrees.');
end

if dm + wtrib >= (OD-ID)/2
    error('Magnet thickness and tangential rib width are too large.');
end

if wrrib >= OD*sin(pi/p)
    error('The radial rib width is too large.');
end

% Rotor inner and outer radii
Ri = ID/2;
Ro = OD/2;

% Pole pitch angle
alpha_p = 2*pi/p;

% Half-pole pitch angle
alpha_hp = alpha_p/2;

% Convert magnet opening angle to radians
alpha_v = deg2rad(alpha_v);

% Magnet orientation angle
tmp_angle = pi/2 - alpha_v/2;

% Calculate rotor boundary coordinates
x1 = Ri;
y1 = 0;

x4 = Ro;
y4 = 0;

x5 = Ro*cos(alpha_hp);
y5 = Ro*sin(alpha_hp);

x6 = Ri*cos(alpha_hp);
y6 = Ri*sin(alpha_hp);

% Calculate the center of the outer flux barrier
tmp_a = Ro - wtrib - dm/2;
tmp_d = bm0/2 + dm/2;
tmp_m = tan(alpha_hp);

% Solve the quadratic equation
x_sol = roots([ ...
    1 + tmp_m^2, ...
    -2*tmp_m*tmp_d/cos(alpha_hp), ...
    -tmp_a^2 + tmp_d^2/cos(alpha_hp)^2]);

% Check the existence of real solutions
if ~isreal(x_sol) || any(~isfinite(x_sol))
    error('Invalid geometry: the flux barrier center cannot be calculated.');
end

% Select the outer intersection
x9 = max(x_sol);
y9 = -tmp_d/cos(alpha_hp) + tmp_m*x9;

% Calculate the outer magnet corner coordinates
[x7,y7] = g.getIntersectionRayCircle( ...
    x9,y9,-cos(tmp_angle),sin(tmp_angle), ...
    x9,y9,dm/2);

[x8,y8] = g.getIntersectionRayCircle( ...
    x9,y9,cos(tmp_angle),-sin(tmp_angle), ...
    x9,y9,dm/2);

% Calculate the inner magnet corner coordinates
[x3,y3] = g.getIntersectionLineLine( ...
    x8,y8,cos(alpha_v/2),sin(alpha_v/2), ...
    0,wrrib/2,1,0);

[x2,y2] = g.getIntersectionLineLine( ...
    x7,y7,cos(alpha_v/2),sin(alpha_v/2), ...
    x3,y3,cos(tmp_angle),-sin(tmp_angle));

% Calculate the inner flux barrier corner
x10 = x2;
y10 = y3;

% Check calculated coordinates
coordinates = [ ...
    x2,y2;
    x3,y3;
    x7,y7;
    x8,y8;
    x9,y9;
    x10,y10];

if ~isreal(coordinates) || any(~isfinite(coordinates(:)))
    error('Invalid geometry: magnet or flux barrier coordinates are invalid.');
end

% Check magnet and flux barrier locations
r = hypot(coordinates(:,1),coordinates(:,2));

if any(r < Ri) || any(r > Ro)
    error('The magnet or flux barrier is outside the rotor boundaries.');
end

% Add geometry points
o = g.addPoint(0,0);

p1  = g.addPoint(x1,y1);
p2  = g.addPoint(x2,y2);
p3  = g.addPoint(x3,y3);
p4  = g.addPoint(x4,y4);
p5  = g.addPoint(x5,y5);
p6  = g.addPoint(x6,y6);
p7  = g.addPoint(x7,y7);
p8  = g.addPoint(x8,y8);
p9  = g.addPoint(x9,y9);
p10 = g.addPoint(x10,y10);

% Flux barrier face names
name3a = [name3,'1'];
name3b = [name3,'2'];

% Construct geometry without a radial rib
if wrrib == 0

    % Rotor boundary edges
    e1 = g.addSegment(p1,p10);
    e2 = g.addSegment(p10,p3);
    e3 = g.addSegment(p3,p4);
    e4 = g.addArc(o,p4,p5,1);
    e5 = g.addSegment(p5,p6);
    e6 = g.addArc(o,p6,p1,0);

    % Permanent magnet edges
    e7  = g.addSegment(p2,p3);
    e8  = g.addSegment(p3,p8);
    e9  = g.addSegment(p8,p7);
    e10 = g.addSegment(p7,p2);

    % Flux barrier edges
    e11 = g.addArc(p9,p8,p7,1);
    e12 = g.addSegment(p2,p10);

    % Split the outer flux barrier arc
    e13 = g.splitArc(e11);

    % Construct closed loops
    l1 = g.addLoop(e1,-e12,-e10,-e13,-e11, ...
        -e8,e3,e4,e5,e6);

    l2 = g.addLoop(e7,e8,e9,e10);
    l3 = g.addLoop(-e9,e11,e13);
    l4 = g.addLoop(e2,-e7,e12);

    % Create geometry faces
    g.addFace(name1,l1);
    g.addFace(name2,l2);
    g.addFace(name3a,l3);
    g.addFace(name3b,l4);

% Construct geometry with a radial rib
else

    % Rotor boundary edges
    e1 = g.addSegment(p1,p4);
    e2 = g.addArc(o,p4,p5,1);
    e3 = g.addSegment(p5,p6);
    e4 = g.addArc(o,p6,p1,0);

    % Permanent magnet edges
    e5 = g.addSegment(p2,p3);
    e6 = g.addSegment(p3,p8);
    e7 = g.addSegment(p8,p7);
    e8 = g.addSegment(p7,p2);

    % Flux barrier edges
    e9  = g.addArc(p9,p8,p7,1);
    e10 = g.addSegment(p2,p10);
    e11 = g.addSegment(p10,p3);

    % Split the outer flux barrier arc
    e12 = g.splitArc(e9);

    % Construct closed loops
    l1 = g.addLoop(e1,e2,e3,e4);
    l2 = g.addLoop(e11,e6,e9,e12,e8,e10);
    l3 = g.addLoop(e5,e6,e7,e8);
    l4 = g.addLoop(e9,e12,-e7);
    l5 = g.addLoop(e11,-e5,e10);

    % Create geometry faces
    g.addFace(name1,l1,l2);
    g.addFace(name2,l3);
    g.addFace(name3a,l4);
    g.addFace(name3b,l5);

end

% Assign face colors
g.setFaceColor(name1,200,200,200);
g.setFaceColor(name2,160,78,146);
g.setFaceColor(name3a,0,255,255);
g.setFaceColor(name3b,0,255,255);

% Visualization for debugging
if nargin == 0
    close all;
    g.setMeshMaxLength(0.2);
    g.showSketch;
    g.showFaces;
end

end