% EMDLAB: Electrical Machines Design Laboratory
% Rotor geometry template: outer-rotor surface-mounted
% permanent magnet synchronous motor (SPMSM)
%
% Input parameters:
%   g       : 2D geometry database
%   ID      : Rotor inner diameter including magnets [mm]
%   OD      : Rotor outer diameter [mm]
%   p       : Number of rotor poles
%   dm      : Permanent magnet thickness [mm]
%   embrace : Ratio of magnet arc angle to rotor pole pitch angle
%   name1   : Rotor core face name
%   name2   : Permanent magnet face name
%   name3   : Rotor air pocket face name
%
% The template generates one half of a rotor pole.

function emdlab_g2d_lib_rm_spm2(g, ID, OD, p, dm, embrace, name1, name2, name3)

% detect debug mode
debugMode = nargin == 0;

% default arguments for debug mode
if debugMode

    g = emdlab_g2d_db;
    ID = 100;
    OD = 130;
    p = 10;
    dm = 3;
    embrace = 0.85;
    name1 = 'rotor';
    name2 = 'magnet';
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
validateattributes(p,{'double'},{'scalar','real','finite','positive','integer'});
validateattributes(dm,{'double'},{'scalar','real','finite','positive'});
validateattributes(embrace,{'double'},{'scalar','real','finite','positive'});

validateattributes(name1,{'char'},{'row','nonempty'});
validateattributes(name2,{'char'},{'row','nonempty'});
validateattributes(name3,{'char'},{'row','nonempty'});

% check unfeasible geometries
if ID >= OD
    error('OD must be greater than ID.');
end

if dm >= (OD-ID)/2
    error('Magnet thickness must be smaller than (OD-ID)/2.');
end

if p < 2 || mod(p,2) ~= 0
    error('Number of rotor poles must be a positive even integer.');
end

% rotor pole pitch angle
alpha_p = 2*pi/p;

% limit magnet embrace
embrace = min(max(embrace,0.04),0.96);

% magnet arc angle
alpha_m = embrace*alpha_p;

% calculate rotor radii
ri = ID/2;
ro = OD/2;
rm = ri+dm;

% define geometry points
o = emdlab_g2d_point(0,0);

% points on the rotor pole centerline
p1 = emdlab_g2d_point(ri,0);
p2 = emdlab_g2d_point(rm,0);
p3 = emdlab_g2d_point(ro,0);

% points on the magnet edge
p4 = p1.getRotateAroundOrigin(alpha_m/2);
p5 = p2.getRotateAroundOrigin(alpha_m/2);

% points on the half-pole boundary
p6 = p1.getRotateAroundOrigin(alpha_p/2);
p7 = p2.getRotateAroundOrigin(alpha_p/2);
p8 = p3.getRotateAroundOrigin(alpha_p/2);

% add points to the geometry database
o = g.addPoint(o);

p1 = g.addPoint(p1);
p2 = g.addPoint(p2);
p3 = g.addPoint(p3);
p4 = g.addPoint(p4);
p5 = g.addPoint(p5);
p6 = g.addPoint(p6);
p7 = g.addPoint(p7);
p8 = g.addPoint(p8);

% add straight edges
e1 = g.addSegment(p1,p2);
e2 = g.addSegment(p2,p3);
e3 = g.addSegment(p4,p5);
e4 = g.addSegment(p6,p7);
e5 = g.addSegment(p7,p8);

% add circular edges
e6  = g.addArc(o,p1,p4,1);
e7  = g.addArc(o,p2,p5,1);
e8  = g.addArc(o,p4,p6,1);
e9  = g.addArc(o,p5,p7,1);
e10 = g.addArc(o,p3,p8,1);

% add closed loops (counterclockwise orientation)

% rotor core
l1 = g.addLoop(e2,e10,-e5,-e9,-e7);

% permanent magnet
l2 = g.addLoop(e1,e7,-e3,-e6);

% rotor air pocket
l3 = g.addLoop(e3,e9,-e4,-e8);

% add faces
g.addFace(name1,l1);
g.addFace(name2,l2);
g.addFace(name3,l3);

% set face colors
g.setFaceColor(name1,200,200,200);
g.setFaceColor(name2,28,255,28);
g.setFaceColor(name3,0,255,255);

% visualize geometry in debug mode
if debugMode

    g.showSketch;
    g.showFaces;

end

end