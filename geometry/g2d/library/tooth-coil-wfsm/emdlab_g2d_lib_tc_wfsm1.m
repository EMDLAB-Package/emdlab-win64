function [info,g] = emdlab_g2d_lib_tc_wfsm1(g,Dsh,ISD,gap,gg,Nagl,p,...
    embrace,wpole,hs0,ghc,gdc,name1,name2,name3)
% EMDLAB_G2D_LIB_TC_WFSM1  Salient-pole rotor with a rectangular field coil.
% EMDLAB - Electrical Machines Design Laboratory
%
%   emdlab_g2d_lib_tc_wfsm1(g,Dsh,ISD,gap,gg,Nagl,p,embrace,wpole,...
%                           hs0,ghc,gdc,name1,name2,name3)
%   [info,g] = emdlab_g2d_lib_tc_wfsm1()  % build and display an example
%
% The cross section covers one half-pole of an inner-rotor wound-field
% synchronous machine (WFSM). The positive x-axis is the pole axis.
% The ray at pi/p is the interpolar symmetry boundary. Reflect about x
% and repeat at 2*pi/p intervals to obtain the complete rotor. Keep the
% two sides of each field coil separate for opposite current directions.
%
% Inputs (all lengths in the same unit, normally mm)
%   g        EMDLAB geometry database, modified in place.
%   Dsh      Shaft diameter. The shaft itself is outside the iron face.
%   ISD      Stator bore diameter.
%   gap      Radial air gap at the center of the pole shoe.
%   gg       Tip gap divided by center gap. gg=1 gives a concentric shoe.
%   Nagl     Positive integer dividing gap. This template includes the
%            first gap/Nagl of air above the pole center. It does not
%            generate the remaining gap or set a mesh layer count.
%   p        Total number of poles, a positive even integer.
%   embrace  Pole shoe arc span as a fraction of pole pitch, 0 to 1
%            exclusive. Values outside this interval raise an error.
%   wpole    Full pole body width, measured perpendicular to the pole axis.
%   hs0      Radial shoe thickness at the tip.
%   ghc      Fraction of available transverse coil height, in (0,1].
%   gdc      Fraction of available horizontal coil depth, in (0,1].
%   name1    Iron face name, for example 'rotor'.
%   name2    Field coil arm name, for example 'fcoil'.
%   name3    Air prefix. 'rap' produces 'rap1' above the shoe and 'rap2'
%            between the coil, shoe and interpolar symmetry boundary.
%
% Outputs (optional)
%   info     Dimensions, face names, points and geometry IDs. Row k of
%            info.points is Pk. A zero edge ID denotes an omitted edge.
%   g        Geometry handle, also available when running the example.
%
% Example using an existing database
%   g = emdlab_g2d_db;
%   info = emdlab_g2d_lib_tc_wfsm1(g,56,150,1,3,2,6,0.73,25,5,...
%                                  0.8,0.8,'rotor','fcoil','rap');
%   g.showFaces;

%% Defaults for a standalone geometry preview
demo = nargin==0;
if demo
    g = emdlab_g2d_db;
    Dsh = 56;
    ISD = 150;
    gap = 1;
    gg = 3;
    Nagl = 2;
    p = 6;
    embrace = 0.73;
    wpole = 25;
    hs0 = 5;
    ghc = 0.8;
    gdc = 0.8;
    name1 = 'rotor';
    name2 = 'fcoil';
    name3 = 'rap';
else
    narginchk(15,15);
end

%% Validate the input before creating points, edges or faces
validateattributes(g,{'emdlab_g2d_db'},{'scalar'},mfilename,'g');
values = {Dsh,ISD,gap,gg,Nagl,p,embrace,wpole,hs0,ghc,gdc};
labels = {'Dsh','ISD','gap','gg','Nagl','p','embrace','wpole','hs0','ghc','gdc'};
for k = 1:numel(values)
    validateattributes(values{k},{'numeric'},...
        {'real','finite','scalar','positive'},mfilename,labels{k},k+1);
    values{k} = double(values{k});
end
[Dsh,ISD,gap,gg,Nagl,p,embrace,wpole,hs0,ghc,gdc] = values{:};
validateattributes(p,{'double'},{'integer','even','>=',2},mfilename,'p');
validateattributes(Nagl,{'double'},{'integer'},mfilename,'Nagl');
validateattributes(gg,{'double'},{'>=',1},mfilename,'gg');
validateattributes(embrace,{'double'},{'<',1},mfilename,'embrace');
validateattributes(ghc,{'double'},{'<=',1},mfilename,'ghc');
validateattributes(gdc,{'double'},{'<=',1},mfilename,'gdc');

% Normalize string scalars for older EMDLAB methods that expect char rows.
% Check the final air names, since the prefix itself is not a mesh zone.
base = {name1,name2,name3};
for k = 1:3
    base{k} = convertStringsToChars(base{k});
    validateattributes(base{k},{'char'},{'row','nonempty'},mfilename,sprintf('name%d',k));
end
names = {base{1},base{2},[base{3},'1'],[base{3},'2']};
if ~all(cellfun(@isvarname,names)) || numel(unique(names))~=4 || ...
        any(ismember(names,{g.faces.name}))
    error('EMDLAB:WFSM1:Names','All four face names must be valid, distinct and unused.');
end

%% Rotor radii and half-pole angles
Rshaft = Dsh/2;
Rbore = ISD/2;
Rcrown = Rbore-gap;               % P2, at the center of the pole
Rtip = Rbore-gg*gap;              % P13, at the outer corner of the shoe
Rback = Rtip-hs0;                 % P12, at the inner corner of the shoe
Rband = Rcrown+gap/Nagl;          % P3 and P4, circular band interface
alpha = pi/p;                     % Mechanical half-pole angle in radians
beta = embrace*alpha;             % Mechanical half-shoe angle
tol = max(g.gtol,128*eps(Rbore));
if ~all(isfinite([Rcrown,Rtip,Rback,Rband])) || ...
        min([Rshaft,Rback-Rshaft,hs0,gap/Nagl,wpole/2])<=tol
    error('EMDLAB:WFSM1:Radii',...
        'Check the shaft, pole shoe, gap and band dimensions relative to g.gtol.');
end
% With two poles the interpolar ray is exactly vertical. Avoid using
% tan(pi/2) or a very small numerical x-coordinate at this boundary.
axisSide = [cos(alpha),sin(alpha)];
if p==2, axisSide = [0 1]; end
axisTip = [cos(beta),sin(beta)];

%% Circular pole face through P2 and P13
% The center C=[xc,0] makes the mirrored shoe smooth at P2.
% Equating |P2-C| and |P13-C| gives xc=(Rcrown^2-Rtip^2) /
% (2*(Rcrown-Rtip*cos(beta))). Factor the numerator and use a half
% angle identity in the denominator to reduce subtractive cancellation.
dr = Rcrown-Rtip;
if dr==0
    xc = 0;
else
    xc = dr*(Rcrown+Rtip)/(2*(dr+2*Rtip*sin(beta/2)^2));
end
Rshoe = Rcrown-xc;
% Require a single-valued radial pole profile up to the shoe tip.
if ~isfinite(xc) || Rshoe<=tol || Rtip-xc*cos(beta)<=tol
    error('EMDLAB:WFSM1:Shoe','The selected gap ratio and embrace fold the pole face at its tip.');
end

%% Field winding window and rotor yoke
% P12 and P13 lie on the same radial line. The coil starts on the
% upper pole-body surface y=wpole/2 and extends toward the next pole.
P = zeros(13,2);
P(13,:) = Rtip*axisTip;
P(12,:) = Rback*axisTip;
xRight = P(12,1);
yLow = wpole/2;
heightAvailable = P(12,2)-yLow;
if heightAvailable<=tol
    error('EMDLAB:WFSM1:Height',...
        'No transverse coil space. Reduce wpole or hs0, or increase embrace.');
end
height = ghc*heightAvailable;
yHigh = yLow+height;
if ghc==1, yHigh = P(12,2); end
% Intersection of the horizontal coil top with the ray at alpha.
xLimit = yHigh*axisSide(1)/axisSide(2);
depthAvailable = xRight-xLimit;
depth = gdc*depthAvailable;
xLeft = xRight-depth;
if gdc==1, xLeft = xLimit; end
if min([depth,height,xLeft])<=tol
    error('EMDLAB:WFSM1:Coil',...
        'The coil has insufficient width or height, or overlaps the interpolar boundary.');
end
% P8 is the coil corner nearest the shaft. Its radial clearance is the
% minimum iron thickness under the rectangular winding in this sector.
yoke = hypot(xLeft,yLow)-Rshaft;
if yoke<=tol
    error('EMDLAB:WFSM1:Yoke',...
        'The winding reaches the shaft. Reduce gdc or the shaft diameter.');
end
P(8:11,:) = [xLeft yLow; xRight yLow; xRight yHigh; xLeft yHigh];

% P6 is on the concentric yoke arc through the inner top corner P11.
% The order Rshaft < Ryoke < Rtip < Rband prevents reversed side edges.
Ryoke = hypot(xLeft,yHigh);
if min([Ryoke-Rshaft,Rtip-Ryoke,Rband-Rtip])<=tol
    error('EMDLAB:WFSM1:Side','Invalid sequence of radii on the interpolar boundary.');
end
P(1:3,:) = [Rshaft 0; Rcrown 0; Rband 0];
P(4:7,:) = [Rband;Rtip;Ryoke;Rshaft]*axisSide;
if gdc==1, P(6,:) = P(11,:); end

%% Handle limiting coil dimensions without zero-length geometry
% Full coil height merges P10 with P12. Full depth merges P11 with P6.
% Use the same point ID in each case and omit its collapsed edge.
% For a two-pole rotor, full depth would place an entire coil side on
% the vertical sector boundary. That different topology is rejected above.
representative = 1:13;
if ghc==1, representative(10) = 12; end
if gdc==1, representative(6) = 11; end
active = find(representative==(1:13));
for i = 1:numel(active)-1
    diffP = P(active(i+1:end),:)-P(active(i),:);
    if any(hypot(diffP(:,1),diffP(:,2))<=tol)
        error('EMDLAB:WFSM1:Coincident',...
            'Unintended coincident vertices. Check dimensions and winding ratios.');
    end
end
% A nonzero arc center very close to an existing construction point
% could be merged by addPoint. Avoid an unintended change of curvature.
if xc~=0 && (abs(xc)<=tol || (abs(xc-Rshaft)<=tol && xc~=Rshaft))
    error('EMDLAB:WFSM1:Center','Pole arc center is within g.gtol of the origin or shaft vertex.');
end

%% Add geometry points only after the feasibility checks
origin = g.addPoint(0,0);
if xc==0
    center = origin;
else
    center = g.addPoint(xc,0);
end
pid = zeros(1,13);
for k = active
    pid(k) = g.addPoint(P(k,:));
end
pid = pid(representative);

%% Shared boundary edges
% Positive IDs follow the construction direction. Negative IDs reverse
% traversal inside an adjacent face, preserving conforming boundaries.
E = zeros(1,16);
E(1) = g.addSegment(pid(1),pid(2));          % Iron on the pole centerline
E(2) = g.addSegment(pid(2),pid(3));          % Included air on the centerline
E(3) = g.addArc(origin,pid(3),pid(4),1);    % Circular moving-band interface
E(4) = g.addSegment(pid(4),pid(5));          % Outer air symmetry side
E(5) = g.addSegment(pid(5),pid(6));          % Interpolar air symmetry side
E(6) = g.addSegment(pid(6),pid(7));          % Iron symmetry side
E(7) = g.addArc(origin,pid(7),pid(1),0);    % Shaft surface
E(8) = g.addArc(center,pid(2),pid(13),1);   % Shaped pole face
E(9) = g.addSegment(pid(13),pid(12));        % Radial end of the shoe
if ghc<1
    E(10) = g.addSegment(pid(12),pid(10));   % Clearance above coil
end
E(11) = g.addSegment(pid(8),pid(9));         % Coil against pole body
E(12) = g.addSegment(pid(9),pid(10));        % Coil against shoe
E(13) = g.addSegment(pid(10),pid(11));       % Coil against interpolar air
E(14) = g.addSegment(pid(11),pid(8));        % Coil against rotor yoke
if gdc<1
    E(15) = g.addArc(origin,pid(11),pid(6),1); % Exposed yoke arc
end
E(16) = g.addArc(origin,pid(5),pid(13),0);  % Air-to-air interface

%% Counterclockwise loops for iron, field coil and two air pockets
% Filter omitted edges before passing the signed lists to addLoop.
paths = {[1 8 9 10 -12 -11 -14 15 6 7], [11 12 13 14], ...
         [2 3 4 16 -8], [5 -15 -13 -10 -9 -16]};
loops = zeros(1,4);
for k = 1:4
    path = paths{k};
    ids = sign(path).*E(abs(path));
    loops(k) = g.addLoop(ids(ids~=0));
end

%% Add faces and preserve the original EMDLAB color convention
colors = [200 200 200;160 78 146;0 255 255;0 255 255];
for k = 1:4
    g.addFace(names{k},loops(k));
    g.setFaceColor(names{k},colors(k,1),colors(k,2),colors(k,3));
end

%% Optional geometry data for winding calculations and mesh control
info.faceNames = names;
info.points = P;
info.pointIDs = pid;
info.edgeIDs = E;
info.loopIDs = loops;
info.halfPitch = alpha;
info.shoeHalfAngle = beta;
info.shoeCenter = [xc 0];
info.shoeRadius = Rshoe;
info.centerGap = gap;
info.tipGap = gg*gap;
info.bandRadius = Rband;
info.remainingGap = gap*(Nagl-1)/Nagl;
info.coilHeight = height;
info.coilDepth = depth;
info.coilArea = height*depth;
info.minYokeThickness = yoke;

%% Standalone preview only. Preserve the caller's figures and mesh settings.
if demo
    g.setMeshMaxLength(0.2);
    g.showSketch;
    g.showFaces;
end
end
