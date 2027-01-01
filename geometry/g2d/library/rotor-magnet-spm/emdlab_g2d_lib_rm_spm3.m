% EMDLAB: Electrical Machines Design Laboratory
% Rotor geometry template: inner-rotor surface-mounted
% permanent magnet synchronous motor (SPMSM)
% with variable-thickness permanent magnets
%
% Input parameters:
%   g       : 2D geometry database
%   Dsh     : Shaft diameter [mm]
%   ISD     : Stator inner diameter [mm]
%   gap     : Nominal air-gap length [mm]
%   gg      : Air-gap length ratio at the magnet edge
%   Nagl    : Number of air-gap mesh layers
%   p       : Number of rotor poles
%   dm      : Maximum permanent magnet thickness [mm]
%   embrace : Ratio of magnet arc angle to rotor pole pitch angle
%   name1   : Rotor core face name
%   name2   : Permanent magnet face name
%   name3   : Rotor air pocket face name
%
% The template generates one half of a rotor pole, including
% the corresponding inner portion of the air-gap region.

function emdlab_g2d_lib_rm_spm3(g, Dsh, ISD, gap, gg, Nagl, p, dm, embrace, name1, name2, name3)

% detect debug mode
debugMode = nargin == 0;

% default arguments for debug mode
if debugMode

    g = emdlab_g2d_db;
    Dsh = 50;
    ISD = 80;
    gap = 1;
    gg = 2;
    Nagl = 2;
    p = 10;
    dm = 4;
    embrace = 0.8;
    name1 = 'rotor';
    name2 = 'magnet';
    name3 = 'rap';

end

% check number of input arguments
if ~debugMode && nargin ~= 12
    error('Invalid number of input arguments.');
end

% check input arguments
validateattributes(g,{'emdlab_g2d_db'},{'scalar'});
validateattributes(Dsh,{'double'},{'scalar','real','finite','positive'});
validateattributes(ISD,{'double'},{'scalar','real','finite','positive'});
validateattributes(gap,{'double'},{'scalar','real','finite','positive'});
validateattributes(gg,{'double'},{'scalar','real','finite','>=',1});
validateattributes(Nagl,{'double'},{'scalar','real','finite','positive','integer'});
validateattributes(p,{'double'},{'scalar','real','finite','positive','integer'});
validateattributes(dm,{'double'},{'scalar','real','finite','positive'});
validateattributes(embrace,{'double'},{'scalar','real','finite','positive'});

validateattributes(name1,{'char'},{'row','nonempty'});
validateattributes(name2,{'char'},{'row','nonempty'});
validateattributes(name3,{'char'},{'row','nonempty'});

% check unfeasible geometries
if Dsh >= ISD
    error('ISD must be greater than Dsh.');
end

if gap+dm >= (ISD-Dsh)/2
    error('The sum of gap and dm must be smaller than (ISD-Dsh)/2.');
end

if gap*gg >= ISD/2
    error('The air-gap length at the magnet edge is too large.');
end

if p < 2 || mod(p,2) ~= 0
    error('Number of rotor poles must be a positive even integer.');
end

% rotor pole pitch angle
alpha_p = 2*pi/p;

% limit magnet embrace
embrace = min(max(embrace,0.05),0.95);

% magnet arc angle
alpha_m = embrace*alpha_p;

% calculate rotor radii
rsh = Dsh/2;
rs = ISD/2;
rm = rs-gap;
rb = rm-dm;
rag = rm+gap/Nagl;
re = rs-gap*gg;

% define geometry points

% points on the rotor pole centerline
x1 = rsh;
y1 = 0;

x2 = rb;
y2 = 0;

x3 = rm;
y3 = 0;

x4 = rag;
y4 = 0;

% point on the magnet inner edge
x5 = x2;
y5 = x2*tan(alpha_m/2);

% limit the magnet edge position
y5_max = sqrt(rm^2-x2^2);

y5_flag = false;

if y5 > y5_max

    y5_flag = true;
    y5 = y5_max;

end

% calculate the magnet outer edge position
[x6,y6] = g.getIntersectionRayCircle(x5,y5,1,0,0,0,re);

% points on the half-pole boundary
x7 = rag*cos(alpha_p/2);
y7 = rag*sin(alpha_p/2);

r_tmp = hypot(x5,y5);

x8 = r_tmp*cos(alpha_p/2);
y8 = r_tmp*sin(alpha_p/2);

x9 = rsh*cos(alpha_p/2);
y9 = rsh*sin(alpha_p/2);

% generate geometry according to the magnet edge configuration
if isempty(x6) || y5_flag

    % magnet with zero thickness at the outer edge

    % calculate the center of the magnet outer arc
    xc = (x5^2+y5^2-x3^2)/(2*(x5-x3));

    % add points to the geometry database
    p1 = g.addPoint(x1,y1);
    p2 = g.addPoint(x2,y2);
    p3 = g.addPoint(x3,y3);
    p4 = g.addPoint(x4,y4);
    p5 = g.addPoint(x5,y5);
    p6 = g.addPoint(x7,y7);
    p7 = g.addPoint(x8,y8);
    p8 = g.addPoint(x9,y9);

    % add arc centers
    o = g.addPoint(0,0);
    o2 = g.addPoint(xc,0);

    % add straight and circular edges
    e1  = g.addSegment(p1,p2);
    e2  = g.addSegment(p2,p3);
    e3  = g.addSegment(p3,p4);
    e4  = g.addArc(o,p4,p6,1);
    e5  = g.addSegment(p6,p7);
    e6  = g.addSegment(p7,p8);
    e7  = g.addArc(o,p8,p1,0);
    e8  = g.addSegment(p2,p5);
    e9  = g.addArc(o,p5,p7,1);
    e10 = g.addArc(o2,p3,p5,1);

    % add closed loops (counterclockwise orientation)

    % rotor core
    l1 = g.addLoop(e1,e8,e9,e6,e7);

    % permanent magnet
    l2 = g.addLoop(e2,e10,-e8);

    % rotor air pocket
    l3 = g.addLoop(e3,e4,e5,-e9,-e10);

else

    % magnet with nonzero thickness at the outer edge

    % calculate the center of the magnet outer arc
    xc = (x6^2+y6^2-x3^2)/(2*(x6-x3));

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

    % add arc centers
    o = g.addPoint(0,0);
    o2 = g.addPoint(xc,0);

    % add straight and circular edges
    e1  = g.addSegment(p1,p2);
    e2  = g.addSegment(p2,p3);
    e3  = g.addSegment(p3,p4);
    e4  = g.addArc(o,p4,p7,1);
    e5  = g.addSegment(p7,p8);
    e6  = g.addSegment(p8,p9);
    e7  = g.addArc(o,p9,p1,0);
    e8  = g.addSegment(p2,p5);
    e9  = g.addArc(o,p5,p8,1);
    e10 = g.addArc(o2,p3,p6,1);
    e11 = g.addSegment(p6,p5);

    % add closed loops (counterclockwise orientation)

    % rotor core
    l1 = g.addLoop(e1,e8,e9,e6,e7);

    % permanent magnet
    l2 = g.addLoop(e2,e10,e11,-e8);

    % rotor air pocket
    l3 = g.addLoop(e3,e4,e5,-e9,-e11,-e10);

end

% add faces
g.addFace(name1,l1);
g.addFace(name2,l2);
g.addFace(name3,l3);

% set face colors
g.setFaceColor(name1,200,200,200);
g.setFaceColor(name2,160,78,146);
g.setFaceColor(name3,0,255,255);

% visualize geometry in debug mode
if debugMode

    close all;

    g.setMeshMaxLength(0.2);
    g.showSketch;
    g.showFaces;

end

end