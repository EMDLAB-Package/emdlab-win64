% EMDLAB: Electrical Machines Design Laboratory
% Rotor geometry template:
% inner-rotor interior permanent magnet synchronous motor (IPMSM)
% with V-shaped magnets and inclined flux barriers
%
% Input parameters:
%   g       : EMDLAB 2D geometry database
%   ID      : Rotor inner diameter [mm]
%   OD      : Rotor outer diameter [mm]
%   poles   : Number of rotor poles
%   alpha   : Ratio of flux barrier angular position to
%             the half-pole pitch angle
%   beta    : Magnet inclination from vertical direction [deg]
%   dm      : Permanent magnet thickness [mm]
%   gamma   : Ratio of magnet length to inclined barrier length
%             0 < gamma <= 1
%             gamma < 1: quadrilateral inner flux barrier
%             gamma = 1: triangular inner flux barrier
%   wtrib   : Minimum tangential iron rib thickness [mm]
%   wrrib   : Full central radial iron rib width [mm]
%   name1   : Rotor iron core face name
%   name2   : Permanent magnet face name
%   name3   : Flux barrier face name prefix
%
% The template generates one half of a rotor pole, including
% the rotor iron core, rectangular permanent magnet,
% outer flux barrier and inner flux barrier.
%
% A nonzero central radial iron rib is required.
%
% All closed loops, including hole loops, are counterclockwise.

function emdlab_g2d_lib_rm_ipm11(g, ID, OD, poles, alpha, ...
    beta, dm, gamma, wtrib, wrrib, name1, name2, name3)

% detect debug mode
debugMode = nargin == 0;

% default arguments for debug mode
if debugMode

    g = emdlab_g2d_db;
    ID = 50;
    OD = 90;
    poles = 8;
    alpha = 0.85;
    beta = 30;
    dm = 3;
    gamma = 1;
    wtrib = 1;
    wrrib = 1;
    name1 = 'rotor';
    name2 = 'magnet';
    name3 = 'rap';

end

% check number of input arguments
if ~debugMode && nargin ~= 13
    error('Invalid number of input arguments.');
end

% check input arguments
validateattributes(g,{'emdlab_g2d_db'},{'scalar'});

validateattributes(ID,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(OD,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(poles,{'double'}, ...
    {'scalar','real','finite','integer','even','>=',2});

validateattributes(alpha,{'double'}, ...
    {'scalar','real','finite','>',0,'<',1});

validateattributes(beta,{'double'}, ...
    {'scalar','real','finite','>',0,'<',90});

validateattributes(dm,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(gamma,{'double'}, ...
    {'scalar','real','finite','>',0,'<=',1});

validateattributes(wtrib,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(wrrib,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(name1,{'char'},{'row','nonempty'});
validateattributes(name2,{'char'},{'row','nonempty'});
validateattributes(name3,{'char'},{'row','nonempty'});

% define flux barrier face names
name3a = [name3,'1'];
name3b = [name3,'2'];

% check geometry face names
faceNames = {name1,name2,name3a,name3b};

if numel(unique(faceNames)) ~= 4
    error('Geometry face names must be different.');
end

% geometry database tolerance
tol = g.gtol;

% check rotor diameters
if ID >= OD
    error('OD must be greater than ID.');
end

% calculate rotor radii
ri = ID/2;
ro = OD/2;

% rotor pole pitch angle
alpha_p = 2*pi/poles;

% half-pole pitch angle
theta = alpha_p/2;

% convert magnet inclination angle to radians
beta = deg2rad(beta);

% calculate inner radius of the tangential iron rib
r = ro-wtrib;

% calculate half-width of the central radial iron rib
yrib = wrrib/2;

% check tangential iron rib thickness
if wtrib <= tol || r <= ri+tol
    error('Invalid tangential iron rib thickness.');
end

% check central radial iron rib thickness
if yrib <= tol
    error('Central radial iron rib width is too small.');
end

% check permanent magnet thickness
if dm <= tol || dm >= r-ri
    error('Invalid permanent magnet thickness.');
end

% unit vector parallel to the magnet length
u = [sin(beta),cos(beta)];

% unit vector perpendicular to the magnet length
v = [-cos(beta),sin(beta)];

% normal vector of the half-pole pitch boundary
np = [sin(theta),-cos(theta)];

% calculate angular position of the outer flux barrier
theta1 = alpha*theta;

% calculate point 1 on the inner surface of the
% tangential iron rib
P1 = r*[cos(theta1),sin(theta1)];

% calculate point 2 at the intersection of the inclined
% flux barrier boundary and the central radial rib
lambda2 = (P1(2)-yrib)/u(2);

if lambda2 <= tol
    error('Insufficient space for the inclined flux barrier.');
end

P2 = P1-lambda2*u;

% calculate point 3 on the opposite side of the
% inclined flux barrier
P3 = P2+[dm/cos(beta),0];

% check point 3 before calculating the intersection
if norm(P3) >= r-tol
    error('The flux barrier intersects the tangential iron rib.');
end

% calculate intersection of the outer inclined
% flux barrier boundary with the tangential rib circle
B = dot(P3,u);
C = dot(P3,P3)-r^2;

discriminant = B^2-C;

if discriminant <= 0
    error('Invalid inclined flux barrier intersection.');
end

lambda4 = -B+sqrt(discriminant);

if lambda4 <= tol
    error('Insufficient length for the inclined flux barrier.');
end

P4 = P3+lambda4*u;

% calculate total inclined flux barrier length
Lfb = lambda4;

% calculate inner flux barrier length along the
% outer inclined boundary
La = (1-gamma)*Lfb;

% detect full-length permanent magnet configuration
%
% If the remaining edge is smaller than the geometry
% tolerance, use the triangular flux barrier topology.

fullMagnet = La <= tol;

if fullMagnet

    gamma = 1;
    La = 0;

end

% calculate permanent magnet length
Lm = gamma*Lfb;

if Lm <= tol
    error('Permanent magnet length is too small.');
end

% calculate point 5 separating the permanent magnet
% from the inner flux barrier
P5 = P3+La*u;

% calculate inner permanent magnet corners
P6 = P5+dm*v;
P7 = P4+dm*v;

% collect calculated geometry coordinates
P = [P1;
     P2;
     P3;
     P4;
     P5;
     P6;
     P7];

% check calculated geometry coordinates
if ~isreal(P) || any(~isfinite(P(:)))
    error('Invalid permanent magnet or flux barrier coordinates.');
end

% check permanent magnet thickness
if abs(norm(P6-P5)-dm) > max(tol,1e-10*dm) || ...
        abs(norm(P7-P4)-dm) > max(tol,1e-10*dm)

    error('Invalid permanent magnet thickness.');

end

% check permanent magnet length
if abs(norm(P7-P6)-Lm) > max(tol,1e-10*Lm)
    error('Invalid permanent magnet length.');
end

% check clearance from the shaft surface
if min(P(:,1)) <= ri+tol

    error(['Insufficient clearance between the flux ', ...
        'barrier assembly and the shaft.']);

end

% check clearance from the rotor outer surface
if any(hypot(P(:,1),P(:,2)) >= ro-tol)
    error('Permanent magnet or flux barrier intersects the rotor rim.');
end

% check clearance from the half-pole pitch boundary
clearance = P*np.';

if any(clearance <= tol)

    error(['Permanent magnet or flux barrier intersects ', ...
        'the half-pole pitch boundary.']);

end

% check clearance from the central radial rib
if any(P(:,2) < yrib-tol)
    error('Invalid central radial iron rib geometry.');
end

% check angular order of the outer flux barrier arc
theta4 = atan2(P4(2),P4(1));

if theta4 <= 0 || (theta1-theta4)*r <= tol
    error('Invalid outer flux barrier arc.');
end

% check outer flux barrier geometry
if norm(P7-P1) <= tol
    error('Outer flux barrier edge is too short.');
end

% check inner flux barrier geometry
if norm(P6-P2) <= tol
    error('Inner flux barrier edge is too short.');
end

% check triangular flux barrier height
if fullMagnet && P6(2)-P2(2) <= tol
    error('The triangular inner flux barrier is too small.');
end

% check magnet clearance from the tangential rib circle
if norm(P7) >= r-tol
    error('Invalid outer permanent magnet corner.');
end

% add points to the geometry database

% origin
o = g.addPoint(0,0);

% outer flux barrier corner
p1 = g.addPoint(P1(1),P1(2));

% inner flux barrier corners
p2 = g.addPoint(P2(1),P2(2));
p3 = g.addPoint(P3(1),P3(2));

% outer permanent magnet corner
p4 = g.addPoint(P4(1),P4(2));

% lower outer permanent magnet corner
if fullMagnet

    % points 3 and 5 coincide
    p5 = p3;

else

    p5 = g.addPoint(P5(1),P5(2));

end

% inner permanent magnet corners
p6 = g.addPoint(P6(1),P6(2));
p7 = g.addPoint(P7(1),P7(2));

% add straight and circular edges

% central radial rib boundary
e1 = g.addSegment(p2,p3);

% outer boundary of the inner flux barrier
% this edge does not exist for gamma = 1
if ~fullMagnet

    e2 = g.addSegment(p3,p5);

end

% outer permanent magnet longitudinal edge
e3 = g.addSegment(p5,p4);

% permanent magnet transverse edges
e4 = g.addSegment(p5,p6);
e5 = g.addSegment(p4,p7);

% outer flux barrier circular edge
e6 = g.addArc(o,p4,p1,1);

% outer flux barrier straight edge
e7 = g.addSegment(p1,p7);

% inner permanent magnet longitudinal edge
e8 = g.addSegment(p7,p6);

% inner flux barrier straight edge
e9 = g.addSegment(p6,p2);

% add closed loops (counterclockwise orientation)

% rotor iron core outer boundary
lro = g.addAnnularSectorLoop(ri,ro,0,theta,0,0);

% generate full-length permanent magnet configuration
if fullMagnet

    % combined permanent magnet and flux barrier hole
    lri = g.addLoop(e1,e3,e6,e7,e8,e9);

    % triangular inner flux barrier
    la2 = g.addLoop(e1,e4,e9);

% generate partial-length permanent magnet configuration
else

    % combined permanent magnet and flux barrier hole
    lri = g.addLoop(e1,e2,e3,e6,e7,e8,e9);

    % quadrilateral inner flux barrier
    la2 = g.addLoop(e1,e2,e4,e9);

end

% permanent magnet
lm = g.addLoop(e3,e5,e8,-e4);

% outer flux barrier
la1 = g.addLoop(e6,e7,-e5);

% add faces
g.addFace(name1,lro,lri);
g.addFace(name2,lm);
g.addFace(name3a,la1);
g.addFace(name3b,la2);

% set face colors
g.setFaceColor(name1,200,200,200);
g.setFaceColor(name2,160,78,146);
g.setFaceColor(name3a,0,255,255);
g.setFaceColor(name3b,0,255,255);

% visualize geometry in debug mode
if debugMode

    close all;

    g.showSketch;
    g.showFaces;

end

end