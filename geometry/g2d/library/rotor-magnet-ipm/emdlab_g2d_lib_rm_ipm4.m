% EMDLAB: Electrical Machines Design Laboratory
% Rotor geometry template:
% inner-rotor interior permanent magnet synchronous motor (IPMSM)
% with rectangular magnets and extended inclined air pockets
%
% Input parameters:
%   g      : 2D geometry database
%   ID     : Rotor inner diameter [mm]
%   OD     : Rotor outer diameter [mm]
%   p      : Number of rotor poles
%   dm     : Permanent magnet thickness [mm]
%   wtrib  : Tangential iron rib thickness [mm]
%   wrrib  : Full central radial iron rib width [mm]
%            Zero removes the central radial rib
%   bm0    : Iron bridge width between adjacent poles [mm]
%   t0     : Additional radial air pocket clearance [mm]
%   t1     : Vertical air pocket extension [mm]
%   name1  : Rotor iron core face name
%   name2  : Permanent magnet face name
%   name3  : Rotor air pocket face name
%
% The template generates one half of a rotor pole, including
% the rotor iron core, rectangular permanent magnet and air pocket.
%
% Special geometry configurations:
%   t0 = 0, t1 = 0 : emdlab_g2d_lib_rm_ipm1
%   t0 > 0, t1 = 0 : emdlab_g2d_lib_rm_ipm2
%   t0 = 0, t1 > 0 : emdlab_g2d_lib_rm_ipm3
%   t0 > 0, t1 > 0 : emdlab_g2d_lib_rm_ipm4
%
% Both zero-width and nonzero-width central radial ribs are supported.
% All closed loops, including hole loops, are counterclockwise.
%
% Geometry coordinates are calculated analytically without
% requiring numerical optimization.

function emdlab_g2d_lib_rm_ipm4(g, ID, OD, p, dm, wtrib, wrrib, bm0, t0, t1, name1, name2, name3)

% detect debug mode
debugMode = nargin == 0;

% default arguments for debug mode
if debugMode

    g = emdlab_g2d_db;
    ID = 50;
    OD = 90;
    p = 8;
    dm = 4;
    wtrib = 1;
    wrrib = 1;
    bm0 = 3;
    t0 = 1;
    t1 = 1;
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

validateattributes(p,{'double'}, ...
    {'scalar','real','finite','integer','even','>=',2});

validateattributes(dm,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(wtrib,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(wrrib,{'double'}, ...
    {'scalar','real','finite','nonnegative'});

validateattributes(bm0,{'double'}, ...
    {'scalar','real','finite','positive'});

validateattributes(t0,{'double'}, ...
    {'scalar','real','finite','nonnegative'});

validateattributes(t1,{'double'}, ...
    {'scalar','real','finite','nonnegative'});

validateattributes(name1,{'char'},{'row','nonempty'});
validateattributes(name2,{'char'},{'row','nonempty'});
validateattributes(name3,{'char'},{'row','nonempty'});

% check face names
if numel(unique({name1,name2,name3})) ~= 3
    error('Geometry face names must be different.');
end

% check existing geometry face names
if ~isempty(g.faces) && ...
        any(ismember({name1,name2,name3},{g.faces.name}))

    error('One or more geometry face names are already in use.');

end

% geometry database tolerance
tol = g.gtol;

% check rotor diameters
if ID >= OD
    error('OD must be greater than ID.');
end

% check air pocket extension parameters
if (t0 > 0 && t0 <= tol) || ...
        (t1 > 0 && t1 <= tol)

    error('Air pocket extensions must be zero or greater than g.gtol.');

end

% generate special geometry configurations
if t0 == 0 && t1 == 0

    emdlab_g2d_lib_rm_ipm1( ...
        g,ID,OD,p,dm,wtrib,wrrib,bm0, ...
        name1,name2,name3);

elseif t0 > 0 && t1 == 0

    emdlab_g2d_lib_rm_ipm2( ...
        g,ID,OD,p,dm,wtrib,wrrib,bm0,t0, ...
        name1,name2,name3);

elseif t0 == 0 && t1 > 0

    emdlab_g2d_lib_rm_ipm3( ...
        g,ID,OD,p,dm,wtrib,wrrib,bm0,t1, ...
        name1,name2,name3);

else

    % calculate rotor radii
    ri = ID/2;
    ro = OD/2;

    % rotor pole pitch angle
    alpha_p = 2*pi/p;

    % half-pole pitch angle
    theta = alpha_p/2;

    % calculate trigonometric coefficients
    c = cos(theta);
    s = sin(theta);

    % calculate inner radius of the tangential iron rib
    r = ro-wtrib;

    % check tangential iron rib thickness
    if wtrib <= tol || r <= ri+tol
        error('Invalid tangential iron rib thickness.');
    end

    % check central radial iron rib width
    if wrrib > 0 && wrrib/2 <= tol
        error('Central radial rib width is too small.');
    end

    % check permanent magnet thickness
    if dm <= tol || dm+t0 >= r-ri
        error('Invalid magnet thickness or radial air pocket clearance.');
    end

    % check interpolar iron bridge width
    if bm0/2 <= tol || bm0/2 >= r*s
        error('Invalid iron bridge width between adjacent poles.');
    end

    % define geometry point coordinates

    % shaft point on the pole centerline
    x1 = ri;
    y1 = 0;

    % rotor outer surface point on the pole centerline
    x4 = ro;
    y4 = 0;

    % rotor outer surface point on the half-pole boundary
    x5 = ro*c;
    y5 = ro*s;

    % shaft point on the half-pole boundary
    x6 = ri*c;
    y6 = ri*s;

    % calculate the inclined air pocket boundary
    %
    % The boundary is parallel to the half-pole pitch boundary.
    % Its perpendicular distance from that boundary is bm0/2.
    %
    % The corresponding straight-line equation is:
    %
    %   x*sin(theta)-y*cos(theta) = bm0/2

    d = bm0/2;

    % calculate intersection of the inclined boundary
    % with the inner surface of the tangential iron rib
    lambda9 = sqrt(r^2-d^2);

    x9 = lambda9*c+d*s;
    y9 = lambda9*s-d*c;

    % calculate the inner air pocket corner analytically
    %
    % The total horizontal distance between point 7 and
    % the tangential rib circle is dm+t0.
    %
    % Therefore, the perpendicular distance of the
    % corresponding circle intersection from the
    % half-pole boundary is:
    %
    %   dAux = d+(dm+t0)*sin(theta)

    dAux = d+(dm+t0)*s;

    % check intersection with the tangential rib circle
    if dAux >= r
        error('Invalid magnet thickness or air pocket clearance.');
    end

    % calculate auxiliary intersection coordinates
    lambdaAux = sqrt(r^2-dAux^2);

    xAux = lambdaAux*c+dAux*s;
    yAux = lambdaAux*s-dAux*c;

    % calculate inner air pocket corner
    x7 = xAux-dm-t0;
    y7 = yAux;

    % calculate the starting point of the inclined ray
    % at the outer magnet surface
    xRay = x7+dm;
    yRay = y7;

    % calculate intersection of the inclined ray
    % with the tangential rib circle
    %
    % Ray equation:
    %
    %   x = xRay+lambda*c
    %   y = yRay+lambda*s
    %
    % Circle equation:
    %
    %   x^2+y^2 = r^2

    B = xRay*c+yRay*s;
    C = xRay^2+yRay^2-r^2;

    discriminant = B^2-C;

    if discriminant <= 0
        error('Invalid inclined ray-circle intersection.');
    end

    % positive ray-circle intersection parameter
    lambda8 = -B+sqrt(discriminant);

    if lambda8 <= tol
        error('Insufficient radial air pocket clearance.');
    end

    % calculate outer air pocket corner
    x8 = xRay+lambda8*c;
    y8 = yRay+lambda8*s;

    % calculate upper permanent magnet corners
    % t1 controls the vertical air pocket extension
    x10 = x7;
    y10 = y7-t1;

    x11 = x7+dm;
    y11 = y7-t1;

    % calculate lower permanent magnet corners
    x2 = x7;
    y2 = wrrib/2;

    x3 = x11;
    y3 = wrrib/2;

    % check calculated geometry coordinates
    if any(~isfinite([ ...
            x7,y7,x8,y8,x9,y9, ...
            x10,y10,x11,y11]))

        error('Invalid magnet or air pocket coordinates.');

    end

    % check permanent magnet clearance from the shaft
    if x7 <= ri+tol
        error('Insufficient radial space between the magnet and shaft.');
    end

    % check permanent magnet height
    if y10 <= y2+tol

        error(['Insufficient space for the permanent magnet. ', ...
            'Reduce wrrib, bm0, dm, t0 or t1.']);

    end

    % check permanent magnet thickness
    if x3-x2 <= tol
        error('Permanent magnet thickness is too small.');
    end

    % check inclined air pocket geometry
    if y9 <= y8+tol
        error('Invalid inclined air pocket geometry.');
    end

    % check air pocket angular position
    if atan2(y9,x9) >= theta
        error('Air pocket intersects the half-pole pitch boundary.');
    end

    % check permanent magnet clearance from the outer surface
    if hypot(x11,y11) >= ro-tol
        error('Permanent magnet intersects the rotor outer surface.');
    end

    % check permanent magnet clearance from the half-pole boundary
    if x10*s-y10*c <= tol
        error('Permanent magnet intersects the half-pole pitch boundary.');
    end

    % check inclined air pocket boundary length
    if hypot(x9-x7,y9-y7) <= tol
        error('Inclined air pocket boundary is too short.');
    end

    % check air pocket edge length
    if hypot(x8-x11,y8-y11) <= tol
        error('Outer air pocket boundary is too short.');
    end

    % add points to the geometry database

    % shaft point
    p1 = g.addPoint(x1,y1);

    % lower permanent magnet corners
    p2 = g.addPoint(x2,y2);
    p3 = g.addPoint(x3,y3);

    % rotor outer surface points
    p4 = g.addPoint(x4,y4);
    p5 = g.addPoint(x5,y5);

    % shaft point on the half-pole boundary
    p6 = g.addPoint(x6,y6);

    % air pocket corner points
    p7 = g.addPoint(x7,y7);
    p8 = g.addPoint(x8,y8);
    p9 = g.addPoint(x9,y9);

    % upper permanent magnet corners
    p10 = g.addPoint(x10,y10);
    p11 = g.addPoint(x11,y11);

    % origin
    o = g.addPoint(0,0);

    % generate geometry without a central radial iron rib
    if wrrib == 0

        % add straight and circular edges

        % edges on the pole centerline
        e1 = g.addSegment(p1,p2);
        e2 = g.addSegment(p2,p3);
        e3 = g.addSegment(p3,p4);

        % rotor outer surface
        e4 = g.addArc(o,p4,p5,1);

        % half-pole pitch boundary
        e5 = g.addSegment(p5,p6);

        % shaft surface
        e6 = g.addArc(o,p6,p1,0);

        % permanent magnet and air pocket edges
        e7  = g.addSegment(p3,p11);
        e8  = g.addSegment(p11,p8);
        e9  = g.addSegment(p11,p10);
        e10 = g.addSegment(p7,p10);
        e11 = g.addSegment(p10,p2);

        % air pocket outer circular surface
        e12 = g.addArc(o,p8,p9,1);

        % inclined air pocket boundary
        e13 = g.addSegment(p9,p7);

        % add closed loops (counterclockwise orientation)

        % rotor iron core
        l1 = g.addLoop( ...
            e1,-e11,-e10,-e13,-e12,-e8,-e7, ...
            e3,e4,e5,e6);

        % permanent magnet
        l2 = g.addLoop(e2,e7,e9,e11);

        % rotor air pocket
        l3 = g.addLoop(e8,e12,e13,e10,-e9);

        % add faces
        g.addFace(name1,l1);
        g.addFace(name2,l2);
        g.addFace(name3,l3);

    % generate geometry with a central radial iron rib
    else

        % add straight and circular edges

        % pole centerline
        e1 = g.addSegment(p1,p4);

        % rotor outer surface
        e2 = g.addArc(o,p4,p5,1);

        % half-pole pitch boundary
        e3 = g.addSegment(p5,p6);

        % shaft surface
        e4 = g.addArc(o,p6,p1,0);

        % permanent magnet and air pocket edges
        e5  = g.addSegment(p2,p3);
        e6  = g.addSegment(p3,p11);
        e7  = g.addSegment(p11,p8);
        e8  = g.addSegment(p11,p10);
        e9  = g.addSegment(p7,p10);
        e10 = g.addSegment(p10,p2);

        % air pocket outer circular surface
        e11 = g.addArc(o,p8,p9,1);

        % inclined air pocket boundary
        e12 = g.addSegment(p9,p7);

        % add closed loops (counterclockwise orientation)

        % rotor iron core outer boundary
        l1 = g.addLoop(e1,e2,e3,e4);

        % combined permanent magnet and air pocket hole
        l2 = g.addLoop(e5,e6,e7,e11,e12,e9,e10);

        % permanent magnet
        l3 = g.addLoop(e5,e6,e8,e10);

        % rotor air pocket
        l4 = g.addLoop(e7,e11,e12,e9,-e8);

        % add faces
        g.addFace(name1,l1,l2);
        g.addFace(name2,l3);
        g.addFace(name3,l4);

    end

    % set face colors
    g.setFaceColor(name1,200,200,200);
    g.setFaceColor(name2,160,78,146);
    g.setFaceColor(name3,0,255,255);

end

% visualize geometry in debug mode
if debugMode

    close all;

    g.showSketch;
    g.showFaces;

end

end