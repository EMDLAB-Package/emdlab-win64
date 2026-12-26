function tipRadius = emdlab_g2d_lib_rm_synrm4(g,ID,OD,poles,Kair,g_wry,g_db,wtrib,name1,name2)
% EMDLAB | Outer-rotor SynRM with fluid barriers and rounded ends
% Build one half-pole in the supplied database. All loops are CCW.
% Call without arguments to display the default example.
%
% Same ten inputs as synrm2. Dimensions and returned radii are in mm.
% ID, OD     Rotor bore and outside diameters
% poles      Total number of poles, positive and even
% Kair       Air fraction along the positive x-axis
% g_wry      N successive iron width ratios from bore to outer yoke
% g_db       N-1 successive barrier width ratios, [] for one barrier
% wtrib      Minimum radial iron thickness between each cap and the bore
% name1      Rotor iron face name
% name2      Air face prefix, e.g. 'fb' produces fb1, fb2, ...
% tipRadius  Optional row of fitted circular radii, bore-side layer first
%
% Each cap is tangent to the two constant-Az contours and externally
% tangent to the limiting circle of radius ID/2+wtrib. Two EMDLAB arcs
% share its center so the point of minimum clearance is a mesh vertex.

debugMode = nargin==0;
if debugMode
    g = emdlab_g2d_db;
    ID = 80;
    OD = 140;
    poles = 4;
    Kair = 0.4;
    g_wry = [0.8 0.8 0.8];
    g_db = [0.8 0.8];
    wtrib = 1;
    name1 = 'rotor';
    name2 = 'fb';
else
    narginchk(10,10);
end

%% Check inputs and allocate the radial widths
validateattributes(g,{'emdlab_g2d_db'},{'scalar'},mfilename,'g');
pos = {'scalar','finite','real','positive'};
validateattributes(ID,{'double'},pos,mfilename,'ID');
validateattributes(OD,{'double'},[pos,{'>',ID}],mfilename,'OD');
validateattributes(poles,{'double'},[pos,{'integer','even'}],mfilename,'poles');
validateattributes(Kair,{'double'},[pos,{'<',1}],mfilename,'Kair');
validateattributes(wtrib,{'double'},pos,mfilename,'wtrib');
validateattributes(g_wry,{'double'},{'row','nonempty','real','finite','positive'},mfilename,'g_wry');
N = numel(g_wry);
if N==1 && isempty(g_db)
    g_db = zeros(1,0);
else
    validateattributes(g_db,{'double'},{'vector','real','finite','positive','numel',N-1},mfilename,'g_db');
end
name1 = convertStringsToChars(name1);
name2 = convertStringsToChars(name2);
validateattributes(name1,{'char'},{'row','nonempty'});
validateattributes(name2,{'char'},{'row','nonempty'});
fb = arrayfun(@(i) [name2,num2str(i)],1:N,'UniformOutput',false);
names = [{name1},fb];
if ~all(cellfun(@isvarname,names)) || numel(unique(names))~=N+1 || any(ismember(names,{g.faces.name}))
    error('Use distinct, unused face names that are valid MATLAB identifiers.');
end
Ri = ID/2;
Ro = OD/2;
Rt = Ri+wtrib;
alpha = pi/poles;
pp = poles/2;
tol = g.gtol;
iron = widths(g_wry,(Ro-Ri)*(1-Kair));
air = widths(g_db,(Ro-Ri)*Kair);
r0 = Ri+cumsum(reshape([iron(1:N);air],1,[]));
if any(~isfinite(r0)) || min([Ri,iron,air,wtrib,r0(1)-Rt])<=tol
    error('Check layer widths. The rib must be thinner than %.6g mm.',iron(1));
end
h = min([1,(Ro-Ri)/20,Ri*alpha/20,wtrib,min(air),min(iron)]);

%% Fit and check all caps before changing the destination database
% The auxiliary homogeneous annulus has the exact field
% Az = C*sinh(pp*log(Ro/r))*cos(pp*theta). The factor C cancels.
% Complex coordinates below represent x + 1i*y.
tipRadius = zeros(1,N);
centers = zeros(1,N);
apex = zeros(1,N);
wall = cell(1,2*N);
pocket = cell(1,N);
for i = 1:N
    a = 2*i-1;
    b = 2*i;
    [rho,C,A,B] = fitCap(r0(a),r0(b),Ro,Rt,pp,tol,i);
    tipRadius(i) = rho;
    centers(i) = C;
    apex(i) = Rt*C/abs(C);
    % The cap apex points from its center toward the shaft (-C).
    % Positive CCW sweeps from B to the apex and then to A.
    d1 = mod(angle(-C/(B-C)),2*pi);
    d2 = mod(angle((A-C)/(-C)),2*pi);
    if max(d1,d2)>=pi || rho*min(d1,d2)<=tol
        error('Layer %d has an invalid cap sweep.',i);
    end
    arc = C+rho*exp(1i*(angle(-C)+[linspace(-d1,0,81),linspace(d2/80,d2,80)]));
    wall{a} = traceWall(r0(a),A,Ro,pp,h,tol);
    wall{b} = traceWall(r0(b),B,Ro,pp,h,tol);
    z = [wall{b}.sample,arc(2:end-1),fliplr(wall{a}.sample)];
    if min(abs(z))<Rt-tol || max(abs(z))>=Ro-tol || min(imag(z)) < -tol || ...
            min(-imag(z*exp(-1i*alpha)))<=tol || min(imag(arc))<=tol
        error('Barrier %d violates the rib, outer yoke or pole boundary.',i);
    end
    signedArea = sum(imag(conj(z).*circshift(z,-1)))/2;
    pocket{i} = polyshape(real(z),imag(z));
    if signedArea<=tol^2 || pocket{i}.NumRegions~=1 || pocket{i}.NumHoles~=0 || ...
            abs(area(pocket{i})-signedArea)>max(tol^2,1e-8*signedArea)
        error('Invalid CCW outline of barrier %d.',i);
    end
    for j = 1:i-1
        if overlaps(pocket{i},pocket{j})
            error('Rounded barriers %d and %d overlap. Adjust the widths.',j,i);
        end
    end
end

%% Create the shared fluid walls and the two concentric pieces of each cap
o = g.addPoint(0,0);
first = g.addPoint(Ri,0);
previous = first;
ironEdges = cell(1,N);
capEdges = zeros(N,2);
wallEdges = zeros(1,2*N);
for i = 1:N
    a = 2*i-1;
    b = 2*i;
    [ea,a0,a1] = addWall(g,wall{a});
    [eb,b0,b1] = addWall(g,wall{b});
    wallEdges([a b]) = [ea eb];
    c = g.addPoint(real(centers(i)),imag(centers(i)));
    t = g.addPoint(real(apex(i)),imag(apex(i)));
    capEdges(i,1) = g.addArc(c,b1,t,1);
    capEdges(i,2) = g.addArc(c,t,a1,1);
    base = g.addSegment(a0,b0);
    boundary = [eb,capEdges(i,:),-ea];
    loop = g.addLoop(base,boundary);
    g.addFace(fb{i},loop);
    g.setFaceColor(fb{i},0,255,255);
    link = g.addSegment(previous,a0);
    ironEdges{i} = [link,-fliplr(boundary)];
    previous = b0;
end
u = [cos(alpha),sin(alpha)];
v1 = g.addPoint(Ro,0);
v2 = g.addPoint(Ro*u);
v3 = g.addPoint(Ri*u);
e1 = g.addSegment(previous,v1);
e2 = g.addArc(o,v1,v2,1);
e3 = g.addSegment(v2,v3);
e4 = g.addArc(o,first,v3,1);
g.addFace(name1,g.addLoop([ironEdges{:}],e1,e2,e3,-e4));
g.setFaceColor(name1,200,200,200);
if debugMode
    g.setMeshMaxLength(h/2);
end
for k = 1:2*N
    g.setEdgeMeshMaxLength(wallEdges(k),min(h/2,wall{k}.length/32));
end
for i = 1:N
    g.setEdgeMeshMaxLength(capEdges(i,:),min(h/3,tipRadius(i)/12));
end
if debugMode
    disp(table((1:N)',tipRadius(:),abs(apex(:))-Ri, ...
        'VariableNames',{'Layer','CapRadius_mm','MinimumRib_mm'}));
    g.showSketch;
    g.showFaces;
end
end

function w = widths(ratio,total)
v = [0,cumsum(log(ratio(:).'))];
v = exp(v-max(v));
w = total*(v/sum(v));
end

function [rho,C,A,B] = fitCap(a,b,Ro,Rt,pp,tol,i)
% For a trial radius, offset each wall along its inward unit normal.
% Both centers lie at radius Rt+rho. Match their polar angles.
gap = @(s) centerGap(s,a,b,Ro,Rt,pp);
hi = (b-Rt)/2*(1-1e-9);
if hi<=tol || gap(0)<=0 || gap(hi)>=0
    error('Cannot bracket a tangent cap for layer %d. Check wtrib and ratios.',i);
end
rho = fzero(gap,[0 hi]);
[A,Ca] = contact(a,1,rho,Ro,Rt,pp);
[B,Cb] = contact(b,-1,rho,Ro,Rt,pp);
C = (Ca+Cb)/2;
if rho<=tol || abs(Ca-Cb)>tol/10 || abs(abs(C)-rho-Rt)>tol/10
    error('Cap fit failed for layer %d.',i);
end
end

function d = centerGap(rho,a,b,Ro,Rt,pp)
[~,Ca] = contact(a,1,rho,Ro,Rt,pp);
[~,Cb] = contact(b,-1,rho,Ro,Rt,pp);
d = angle(Cb)-angle(Ca);
end

function [P,C] = contact(r0,side,rho,Ro,Rt,pp)
% Solve |P + side*rho*n|^2 = (Rt+rho)^2 on the analytic wall.
if rho==0
    r = Rt;
else
    r = fzero(@(x) residual(x,r0,side,rho,Ro,Rt,pp),[Rt r0]);
end
[P,n] = contourPoint(r,r0,Ro,pp);
C = P+side*rho*n;
end

function y = residual(r,r0,side,rho,Ro,Rt,pp)
[P,n] = contourPoint(r,r0,Ro,pp);
y = (r-Rt)*(r+Rt)+2*rho*(-Rt+side*real(conj(P)*n));
end

function [z,n] = contourPoint(r,r0,Ro,pp)
% Stable sinh(u0)/sinh(u) and the unit normal pointing toward larger starting radii.
u0 = pp*log(Ro/r0);
u = pp*log(Ro./r);
c = min(1,exp(u0-u).*expm1(-2*u0)./expm1(-2*u));
c(r==r0) = 1;
s = sqrt(max(0,1-c.^2));
v = exp(1i*acos(c)/pp);
z = r.*v;
n = v.*(c+1i*tanh(u).*s);
n = n./abs(n);
end

function W = traceWall(r0,E,Ro,pp,h,tol)
% Clamped cubic splines have the analytic tangent at both ends.
N = max(64,ceil(2*(r0-abs(E)+r0*angle(E))/h));
r = r0+(abs(E)-r0)*linspace(0,1,N+1).^2;
[z,n] = contourPoint(r,r0,Ro,pp);
z(1) = r0;
z(end) = E;
ds = abs(diff(z));
if any(ds<=tol) || any(~isfinite(z))
    error('Unresolved fluid wall. Check the layer dimensions.');
end
L = sum(ds);
t = [0,cumsum(ds)]/L;
dz = 1i*L*n([1 end]);
W.sx = spline(t,[real(dz(1)),real(z),real(dz(2))]);
W.sy = spline(t,[imag(dz(1)),imag(z),imag(dz(2))]);
W.length = L;
W.z = z;
u = linspace(0,1,4*N+1);
W.sample = ppval(W.sx,u)+1i*ppval(W.sy,u);
end

function [id,first,last] = addWall(g,W)
ids = zeros(size(W.z));
for j = 1:numel(ids)
    ids(j) = g.addPoint(real(W.z(j)),imag(W.z(j)));
end
[id,edge] = g.addSpline(ids);
% Replace the default end conditions with known flux-line tangents.
edge.ptr.sx = W.sx;
edge.ptr.sy = W.sy;
first = ids(1);
last = ids(end);
end
