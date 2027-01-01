% EMDLAB: Electrical Machines Design Laboratory
% Rotor geometry template:
% inner-rotor permanent-magnet-assisted synchronous reluctance motor
% (PMaSynRM) with central rectangular magnets and fluid flux barriers
%
% The template generates one half of a rotor pole with one central
% magnet per layer after mirroring.
% Each magnet end is separated from its fluid air pocket by an iron rib.
% Run without inputs to display the four-layer example. The supplied
% database is modified in place. All loops, including holes, are CCW.
%
% Input parameters:
% g        2D geometry database
% ID, OD   Shaft and rotor outside diameters in mm
% p        Total number of poles (even)
% Kair     Fraction of radial build allocated to magnet/barrier bands
%          before inserting the iron ribs, not the final void area ratio
% g_wry    N consecutive iron width ratios, w(i+1)/w(i)
% g_dm     N-1 consecutive magnet thickness ratios, dm(i+1)/dm(i)
%          Use [] for a single layer
% g_wm     N fractions in (0,1), or a common scalar. The available
%          half-span is measured along y after reserving one side rib.
%          For full magnet widths W, use g_wm = W./(2*(limit-wrribs)).
%          Physical widths must strictly decrease from shaft to rim.
% wrribs   Width of EACH side rib in mm. Supply N strictly positive
%          values or a common positive scalar. Zero is invalid.
% wtrib    Tangential iron thickness at the rim in mm
% name1    Iron face name, e.g. 'rotor'
% name2    Magnet prefix, e.g. 'magnet' gives magnet1, magnet2, ...
% name3    Air pocket prefix, e.g. 'fb' gives fb1, fb2, ...
%
% The x-axis bisects the magnet. Mirroring joins its two halves and
% produces two equal side ribs. Both ribs belong to the rotor iron.
% Assign materials and magnetization separately.

function emdlab_g2d_lib_rm_pmasynrm2(g,ID,OD,p,Kair,g_wry,g_dm,g_wm,wrribs,wtrib,name1,name2,name3)

% detect debug mode
debugMode = nargin == 0;
% default arguments for debug mode
if debugMode

    g = emdlab_g2d_db;
    ID = 24;
    OD = 74;
    p = 4;
    Kair = 0.4;
    g_wry = 0.9*ones(1,4);
    g_dm = 0.7*ones(1,3);
    g_wm = [0.65 0.36 0.31 0.37];
    wrribs = [0.5 0.5 0.5 0.5];
    wtrib = 0.6;
    name1 = 'rotor';
    name2 = 'magnet';
    name3 = 'fb';

end

% check number of input arguments
if ~debugMode && nargin ~= 13
    error('Invalid number of input arguments.');
end

%% Validate dimensions and face names before adding geometry
validateattributes(g,{'emdlab_g2d_db'},{'scalar'},mfilename,'g');
positive = {'real','finite','scalar','positive'};
validateattributes(ID,{'double'},positive,mfilename,'ID');
validateattributes(OD,{'double'},[positive,{'>',ID}],mfilename,'OD');
validateattributes(p,{'double'},[positive,{'integer','even'}],mfilename,'p');
validateattributes(Kair,{'double'},[positive,{'<',1}],mfilename,'Kair');
validateattributes(wtrib,{'double'},positive,mfilename,'wtrib');
row = {'row','real','finite','nonempty','positive'};
validateattributes(g_wry,{'double'},row,mfilename,'g_wry');
N = numel(g_wry);
if N==1 && isempty(g_dm)
    g_dm = zeros(1,0);
else
    validateattributes(g_dm,{'double'},[row,{'numel',N-1}],mfilename,'g_dm');
end
validateattributes(g_wm,{'double'},[row,{'<',1}],mfilename,'g_wm');
validateattributes(wrribs,{'double'},row,mfilename,'wrribs');
if isscalar(g_wm), g_wm = repmat(g_wm,1,N); end
if isscalar(wrribs), wrribs = repmat(wrribs,1,N); end
if numel(g_wm)~=N || numel(wrribs)~=N
    error('g_wm and wrribs must each be scalar or contain %d values.',N);
end
names = {convertStringsToChars(name1),convertStringsToChars(name2),convertStringsToChars(name3)};
for k = 1:3
    validateattributes(names{k},{'char'},{'row','nonempty'});
end
ironName = names{1};
pm = arrayfun(@(i) [names{2},num2str(i)],1:N,'UniformOutput',false);
fb = arrayfun(@(i) [names{3},num2str(i)],1:N,'UniformOutput',false);
allNames = [{ironName},pm,fb];
if ~all(cellfun(@isvarname,allNames)) || numel(unique(allNames))~=2*N+1 ...
        || any(ismember(allNames,{g.faces.name}))
    error('Face names must be distinct, unused MATLAB identifiers.');
end

%% Radial allocation on the half-pole reference axis
Ri = ID/2;
Ro = OD/2;
Rt = Ro-wtrib;
alpha = pi/p;
pp = p/2;
tol = g.gtol;
build = Ro-Ri;
iron = widths(g_wry,build*(1-Kair));
dm = widths(g_dm,build*Kair);
x = Ri+cumsum(reshape([iron(1:N);dm],1,[]));
if any(~isfinite(x)) || min([Ri,iron,dm,wtrib,Rt-x(end)])<=tol
    error('Check layer thicknesses. The tip rib must be thinner than %.6g mm.',iron(end));
end
a = x(1:2:end);
b = x(2:2:end);
% Reserve one full rib between the magnet and air in this half-pole.
% The inner corner is bounded by the pole side and the outer corner
% by the circle at the inner surface of the tangential bridge.
limit = min(a*tan(alpha),sqrt((Rt-b).*(Rt+b)));
halfWidth = g_wm.*(limit-wrribs);
wm = 2*halfWidth;
y1 = halfWidth+wrribs;
if any(min([wrribs;halfWidth;limit-y1],[],1)<=tol)
    error('Each side rib, magnet half-width and tip clearance must exceed g.gtol.');
end

bad = find(diff(wm)>=-tol,1);
if ~isempty(bad)
    error('EMDLAB:PMaSynRM:MagnetWidthOrder', ...
        ['Magnet widths must decrease from shaft to rim by more than %.6g mm. ' ...
         'Layers %d and %d have widths %.8g and %.8g mm. ' ...
         'Reduce g_wm(%d) or increase g_wm(%d).'], ...
        tol,bad,bad+1,wm(bad),wm(bad+1),bad+1,bad);
end
if debugMode
    disp(table((1:N)',dm(:),wm(:),wrribs(:),'VariableNames', ...
        {'Layer','Thickness_mm','FullWidth_mm','EachRib_mm'}));
end

%% Trace two constant-Az walls from the far side of each rib
% Exact solution of the homogeneous auxiliary annular sector problem:
% Az = C*sinh(pp*log(r/Ri))*cos(pp*theta). Az vanishes on the shaft
% and inclined side. Its radial flux density at Ro is sinusoidal.
% C cancels, so no reference mesh or external solver is required.
h = min([1,build/24,Ro*alpha/24,wtrib,min(dm)/2,min(iron)/2,min(wrribs)/2]);
walls = cell(1,2*N);
tip = zeros(1,2*N);
pockets = cell(1,N);
for i = 1:N
    l = 2*i-1;
    r = l+1;
    [walls{l},tip(l)] = fluidWall(a(i),y1(i),Ri,Rt,pp,h,tol);
    [walls{r},tip(r)] = fluidWall(b(i),y1(i),Ri,Rt,pp,h,tol);
    if tip(r)<=tol/Rt || tip(l)>=alpha-tol/Rt || (tip(l)-tip(r))*Rt<=tol ...
            || (i>1 && (tip(l-1)-tip(l))*Rt<=tol)
        error('Invalid tip order in layer %d. Adjust g_wm or the iron ratios.',i);
    end
    % Check the whole layer envelope, including its reserved iron rib.
    th = linspace(tip(r),tip(l),65).';
    P = [a(i),0; b(i),0; walls{r}; ...
        Rt*[cos(th(2:end-1)),sin(th(2:end-1))]; flipud(walls{l})];
    Q = circshift(P,-1,1);
    signedArea = sum(P(:,1).*Q(:,2)-P(:,2).*Q(:,1))/2;
    pockets{i} = polyshape(P);
    if pockets{i}.NumRegions~=1 || pockets{i}.NumHoles~=0 || ...
            abs(area(pockets{i})-signedArea)>max(tol^2,1e-9*abs(signedArea)) || ...
            signedArea<=dm(i)*y1(i)
        error('Invalid pocket outline in layer %d.',i);
    end
    for j = 1:i-1
        if overlaps(pockets{i},pockets{j})
            error('Layers %d and %d intersect. Adjust g_wm or the iron ratios.',j,i);
        end
    end
end

%% Assemble the iron boundary, magnet notches and fluid air holes
o = g.addPoint(0,0);
u = [cos(alpha),sin(alpha)];
v1 = g.addPoint(Ri,0);
v2 = g.addPoint(Ro,0);
v3 = g.addPoint(Ro*u);
v4 = g.addPoint(Ri*u);
% The iron boundary detours around every half-magnet on the x-axis.
% Each air pocket is a separate internal hole. No center rib is drawn.
previous = v1;
axisEdges = cell(1,N);
holes = zeros(1,N);
for i = 1:N
    A = g.addPoint(a(i),0);
    B = g.addPoint(b(i),0);
    C = g.addPoint(b(i),halfWidth(i));
    D = g.addPoint(a(i),halfWidth(i));
    bottom = g.addSegment(A,B);
    right = g.addSegment(B,C);
    top = g.addSegment(C,D);
    left = g.addSegment(D,A);
    magnetLoop = g.addLoop(bottom,right,top,left);

    % The magnet owns A->B. Reverse its other three edges for the iron.
    link = g.addSegment(previous,A);
    axisEdges{i} = [link,-left,-top,-right];
    previous = B;

    % The space between C-D and E-F remains solid rotor iron. Adding
    % vertical edges across this strip would isolate it from the yokes.
    E = g.addPoint(a(i),y1(i));
    F = g.addPoint(b(i),y1(i));
    base = g.addSegment(E,F);
    [wr,tr] = addWall(g,walls{2*i},F,h);
    [wl,tl] = addWall(g,walls{2*i-1},E,h);
    arc = g.addArc(o,tr,tl,1);
    g.setEdgeMeshMaxLength(arc,h/2);
    airLoop = g.addLoop(base,wr,arc,-fliplr(wl));
    holes(i) = airLoop;
    g.addFace(pm{i},magnetLoop);
    g.addFace(fb{i},airLoop);
    g.setFaceColor(pm{i},235,107,55);
    g.setFaceColor(fb{i},80,215,235);
end
lastLink = g.addSegment(previous,v2);
rim = g.addArc(o,v2,v3,1);
side = g.addSegment(v3,v4);
shaft = g.addArc(o,v1,v4,1);
outer = g.addLoop([axisEdges{:}],lastLink,rim,side,-shaft);
g.addFace(ironName,outer,holes);
g.setFaceColor(ironName,190,196,205);
% visualize geometry in debug mode
if debugMode

    close all;

    g.setMeshMaxLength(h/2);
    g.showSketch;
    g.showFaces;

end
end

function w = widths(ratios,total)
% Normalize in log space to avoid overflowing cumulative products.
z = [0,cumsum(log(ratios))];
w = exp(z-max(z));
w = total*(w/sum(w));
end

function [P,tEnd] = fluidWall(x,y,Ri,Rt,pp,h,tol)
r0 = hypot(x,y);
t0 = atan2(y,x);
u0 = pp*log(r0/Ri);
u1 = pp*log(Rt/Ri);
c = cos(pp*t0);
tEnd = acos(c*exp(u0-u1)*expm1(-2*u0)/expm1(-2*u1))/pp;
if ~isfinite(tEnd) || tEnd<=t0 || Rt-r0<=tol
    error('An air-pocket corner is too close to the tip or pole side.');
end
n = max(24,ceil((Rt-r0+Rt*(tEnd-t0))/h));
r = r0+(Rt-r0)*linspace(0,1,n+1)'.^2;
u = pp*log(r/Ri);
theta = acos(min(1,c*exp(u0-u).*expm1(-2*u0)./expm1(-2*u)))/pp;
P = r.*[cos(theta),sin(theta)];
P(1,:) = [x,y];
P(end,:) = Rt*[cos(tEnd),sin(tEnd)];
if any(~isfinite(P(:))) || any(diff(P(:,2))<=0) || any(vecnorm(diff(P),2,2)<=tol)
    error('Unresolved fluid wall. Check the dimensions and width fractions.');
end
end

function [edge,last] = addWall(g,P,first,h)
% Set spline spacing explicitly. EMDLAB defaults to two end nodes.
ids = zeros(1,size(P,1));
ids(1) = first;
for k = 2:numel(ids)
    ids(k) = g.addPoint(P(k,:));
end
last = ids(end);
L = sum(vecnorm(diff(P),2,2));
edge = g.addSpline(ids);
g.setEdgeMeshMaxLength(edge,min(h/2,L/32));
end
