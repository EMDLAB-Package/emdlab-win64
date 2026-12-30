function [mz,info] = emdlab_m2d_mg4(f,v,f1,v1,options)
% EMDLAB_M2D_MG4 Generate a graded, constrained triangular mesh for one face.
% EMDLAB - Electrical Machines Design Laboratory
% Revision MG4-H3. Preserve fixed segments and diagnose residual errors.
% info.unresolved contains local element IDs, centroid coordinates, the
% longest edge, the length limit and any oversized fixed segment ID.
% A zero segment ID means that no fixed edge exceeds the current limit.
%
%   mz = emdlab_m2d_mg4(f,v,f1,v1)
%   [mz,info] = emdlab_m2d_mg4(f,v,f1,v1,options)
%
% f contains one-based endpoint pairs. v contains [x y] coordinates in
% one consistent length unit. Use closed nonintersecting polygon loops
% without repeated endpoint coordinates. Include holes as additional
% loops. Extra rows of v may prescribe fixed points inside the material.
% All input nodes retain their coordinates and indices throughout refinement.
% f1,v1 are the simplified loops from getFacesVerticesMinimal. They are
% used only in 'signed' mode. Pass [],[] for ordinary closed loops.
%
% mz is an emdlab_m2d_tmz with counterclockwise elements. info.history
% contains the initial mesh and each accepted refinement pass. Always
% inspect info.converged when fixed geometry can prevent the requested
% element sizes or shapes. An invalid mesh raises an error.
%
% Optional scalar structure fields and defaults
%   MaxIterations    50       Maximum insertion passes
%   MaxNodes         100000   Total point budget, including input nodes
%   MinQuality       0.45     Minimum 4*sqrt(3)*area/sum(edge.^2)
%   MaxLengthFactor  1.20     Allowed longest edge / local target
%   Growth           0.25     Target length increase per unit distance
%   Separation       0.35     Minimum insertion distance / target
%   Relaxation       0.60     Fraction of a Laplacian displacement
%   SmoothSteps      5        Smoothing sweeps per insertion pass
%   MoveTolerance    1e-3     Relative motion threshold, local edge units
%   StallLimit       5        Passes without progress before stopping
%   Domain           'loops'  'loops' uses isInterior on closed constraints
%                             'signed' uses ext_dpoly2d with f1,v1
%   SizeFcn          []       Optional @(xy) returning one positive target
%                             per row or a scalar, replacing boundary sizing
%   Display          false    Print pass statistics
%   Warn             true     Warn when returning unresolved elements
%
% Size is evaluated at triangle centroids. Refine shared geometry edges
% before meshing if shorter boundary segments are needed. This routine
% never splits constrained segments or moves prescribed points.
%
% Example
%   opt = struct('Display',true,'MinQuality',0.5);
%   [mz,info] = emdlab_m2d_mg4(f,v,[],[],opt);
%   triplot(mz.cl,mz.nodes(:,1),mz.nodes(:,2)); axis equal
%
% See also delaunayTriangulation, isInterior, emdlab_m2d_tmz.

narginchk(4,5);
if nargin<5, options = struct(); end
o = settingsMG4(options);
validateattributes(v,{'numeric'},{'real','finite','2d','ncols',2,'nonempty'});
validateattributes(f,{'numeric'},{'real','finite','2d','ncols',2,'nonempty',...
    'integer','positive','<=',size(v,1)});
v = double(v);
f = double(f);
fixed = size(v,1);
if fixed<3 || fixed>o.MaxNodes || size(unique(v,'rows'),1)~=fixed
    error('EMDLAB:MG4:Nodes','Check for duplicate vertices or an invalid input node count.');
end
if any(f(:,1)==f(:,2)) || size(unique(sort(f,2),'rows'),1)~=size(f,1)
    error('EMDLAB:MG4:Edges','Remove repeated and zero-length constraints.');
end
emdlab_g2d_validateFV(f,v);
degree = accumarray(f(:),1,[fixed 1]);
if strcmp(o.Domain,'loops')
    if any(degree~=0 & degree~=2)
        error('EMDLAB:MG4:Loops','Use closed loops or select signed mode for internal segments.');
    end
else
    if isempty(f1) || isempty(v1)
        error('EMDLAB:MG4:Domain','Signed mode requires the simplified face loops.');
    end
    emdlab_g2d_validateFV(f1,v1);
end

% Cache geometry for sizing and point-to-segment clearance tests.
% The tolerance accounts for both model extent and coordinate magnitude.
s.a = v(f(:,1),:);
s.e = v(f(:,2),:)-s.a;
s.len = hypot(s.e(:,1),s.e(:,2));
s.mid = s.a+0.5*s.e;
s.tol = 64*eps(max(abs(v(:))));
if min(s.len)<=s.tol
    error('EMDLAB:MG4:Scale','Boundary spacing is below coordinate resolution.');
end
s.hmin = min(s.len);
s.hmax = max(s.len);
s.f = sort(f,2);
s.f1 = f1;
s.v1 = v1;
p = v;
[dt,t] = triangulateFace(p,f,s,o);
initialArea = sum(area2(p,t))/2;
% The face dispatcher requests only mz. In that case keep just the
% preceding scalar record for stagnation detection and skip the log.
if nargout>1
    records = cell(1,o.MaxIterations+1);
end
stale = 0;
added = 0;
reason = 'iteration limit';
if o.Display
    fprintf(' Pass   Nodes   Elements    Qmin    Qmean   Large    Poor   Added   MaxL/h\n');
end

for pass = 0:o.MaxIterations
    % Compute each undirected edge length once and reuse it for both
    % size and shape checks. A failure of either criterion is sufficient.
    z = measure(p,t,s,o);
    row = struct('pass',pass,'nodes',size(p,1),'elements',size(t,1),...
        'minQuality',min(z.q),'meanQuality',mean(z.q),...
        'large',nnz(z.large),'poor',nnz(z.poor),'bad',nnz(z.bad),...
        'added',added,'maxLengthRatio',max(z.ratio));
    % Cell assignment accepts a complete record even on the first pass.
    if nargout>1
        records{pass+1} = row;
    end
    if o.Display
        fprintf('%5d %7d %10d %7.3f %8.3f %7d %7d %7d %8.3f\n',...
            pass,row.nodes,row.elements,row.minQuality,row.meanQuality,...
            row.large,row.poor,added,row.maxLengthRatio);
    end
    if row.bad==0
        reason = 'targets met';
        break
    end
    if pass==o.MaxIterations, break; end
    if row.nodes>=o.MaxNodes
        reason = 'node limit';
        break
    end

    % An early pass can create more bad elements while reducing the
    % largest size error. Count either form of progress.
    if pass>0
        progress = row.bad<prev.bad || row.maxLengthRatio<0.99*prev.maxLengthRatio ...
            || (row.poor>0 && row.minQuality>prev.minQuality+1e-3);
        if progress, stale = 0; else, stale = stale+1; end
        if stale>=o.StallLimit
            reason = 'stagnation';
            break
        end
    end

    prev = row;

    % Accept primary proposals first. A rejected primary proposal may
    % use a centroid only when it also passes all clearance tests.
    x = propose(p,t,z,dt,s,o,o.MaxNodes-row.nodes);
    % If the standard candidates fail, try alternate points along
    % oversized unconstrained edges. Accept only measurable improvement.
    if isempty(x) && row.large>0
        x = retryFreeEdges(p,t,z,f,s,o,o.MaxNodes-row.nodes);
    end
    added = size(x,1);
    if added==0
        reason = 'no admissible insertion';
        break
    end
    p = [p;x]; %#ok<AGROW>
    [dt,t] = triangulateFace(p,f,s,o);
    if o.SmoothSteps>0
        trial = smoothInterior(p,t,fixed,o);
        if ~isequal(trial,p)
            % Restore constrained Delaunay connectivity after smoothing.
            % Keep the pre-smoothing mesh if edge flips worsen the
            % minimum quality or increase the number of failed elements.
            [dtNew,tNew] = triangulateFace(trial,f,s,o);
            before = measure(p,t,s,o);
            after = measure(trial,tNew,s,o);
            if min(after.q)+64*eps>=min(before.q) && nnz(after.bad)<=nnz(before.bad)
                p = trial;
                dt = dtNew;
                t = tNew;
            end
        end
    end
end

% Audit the actual mesh returned to the solver, including hole boundaries.
finalArea = sum(area2(p,t))/2;
if ~isequal(p(1:fixed,:),v) || any(area2(p,t)<=0) || ...
        abs(finalArea-initialArea)>1e-9*initialArea
    error('EMDLAB:MG4:Final','Orientation, fixed coordinates or total area changed.');
end
mz = emdlab_m2d_tmz(t,p);
if nargout>1 || (row.bad>0 && o.Warn)
    residual = diagnostics(t,z,s,o);
end
if nargout>1
    % Preserve the public structure-array format for existing callers.
    info = struct('converged',row.bad==0,'reason',reason,'iterations',pass,...
        'history',[records{1:pass+1}],'final',row,'area',finalArea,...
        'largeElements',find(z.large),'poorElements',find(z.poor),'fixedNodes',fixed,'unresolved',residual);
end
if row.bad>0 && o.Warn
    [worst,k] = max(residual.length./residual.limit);
    xy = residual.center(k,:);
    warning('EMDLAB:MG4:Unresolved',...
        ['Pass %d (%s). %d oversized, %d poor. %d triangles have an oversized ' ...
         'fixed segment. Largest length/limit among flagged triangles %.4g ' ...
         'at centroid (%.7g, %.7g).'],pass,reason,row.large,row.poor,...
         nnz(residual.segment),worst,xy(1),xy(2));
end
end

function o = settingsMG4(user)
% Validate options once. Reject unknown names to catch misspellings.
o = struct('MaxIterations',50,'MaxNodes',100000,'MinQuality',0.45,...
    'MaxLengthFactor',1.2,'Growth',0.25,'Separation',0.35,...
    'Relaxation',0.6,'SmoothSteps',5,'MoveTolerance',1e-3,...
    'StallLimit',5,'Domain','loops','SizeFcn',[],'Display',false,'Warn',true);
validateattributes(user,{'struct'},{'scalar'});
names = fieldnames(user);
for k = 1:numel(names)
    key = names{k};
    if ~isfield(o,key), error('EMDLAB:MG4:Option','Unknown option %s.',key); end
    o.(key) = user.(key);
end
scalar = {'real','finite','scalar'};
for name = {'MaxIterations','SmoothSteps','MaxNodes','StallLimit'}
    validateattributes(o.(name{1}),{'double'},[scalar,{'integer','nonnegative'}]);
end
if o.MaxNodes<3 || o.StallLimit<1
    error('EMDLAB:MG4:Budget','MaxNodes must be at least 3 and StallLimit at least 1.');
end
for name = {'MinQuality','Separation','Relaxation'}
    validateattributes(o.(name{1}),{'double'},[scalar,{'positive','<=',1}]);
end
validateattributes(o.MaxLengthFactor,{'double'},[scalar,{'>=',1}]);
validateattributes(o.Growth,{'double'},[scalar,{'nonnegative'}]);
validateattributes(o.MoveTolerance,{'double'},[scalar,{'nonnegative'}]);
validateattributes(o.Display,{'logical'},{'scalar'});
validateattributes(o.Warn,{'logical'},{'scalar'});
o.Domain = validatestring(o.Domain,{'loops','signed'});
if ~isempty(o.SizeFcn) && ~isa(o.SizeFcn,'function_handle')
    error('EMDLAB:MG4:SizeFcn','SizeFcn must be a function handle.');
end
end

function [dt,t] = triangulateFace(p,f,s,o)
% Reuse the original constraints at every pass. Reject automatic changes
% to the point list, for example intersections creating extra vertices.
dt = delaunayTriangulation(p,f);
if ~isequal(dt.Points,p)
    error('EMDLAB:MG4:Input','Triangulation changed the vertices. Check intersections and duplicates.');
end
if strcmp(o.Domain,'loops')
    keep = isInterior(dt);
else
    % For internal constraints, classify against the separate face outline.
    d = ext_dpoly2d(incenter(dt),s.f1,s.v1);
    keep = d(:)<-s.tol;
end
t = dt.ConnectivityList(keep,:);
if isempty(t) || numel(unique(t(:)))~=size(p,1)
    error('EMDLAB:MG4:Domain','Empty face or unused nodes. Check loops, holes and fixed points.');
end
a = area2(p,t);
if any(~isfinite(a) | a==0)
    error('EMDLAB:MG4:Area','Degenerate triangle in the selected domain.');
end
t(a<0,[2 3]) = t(a<0,[3 2]);
[e,~,map] = unique(sort([t(:,[1 2]);t(:,[2 3]);t(:,[3 1])],2),'rows');
counts = accumarray(map,1);
boundary = e(counts==1,:);
if any(counts>2) || ~all(ismember(s.f,e,'rows')) || ...
        ~all(ismember(boundary,s.f,'rows')) || ...
        (strcmp(o.Domain,'loops') && size(boundary,1)~=size(s.f,1))
    error('EMDLAB:MG4:Topology','A constraint was split, omitted or an extra boundary appeared.');
end
end

function a = area2(p,t)
% Signed double areas from the 2-D cross product. Positive denotes CCW.
u = p(t(:,2),:)-p(t(:,1),:);
v = p(t(:,3),:)-p(t(:,1),:);
a = u(:,1).*v(:,2)-u(:,2).*v(:,1);
end

function h = target(x,s,o)
% Lower envelope of boundary size cones, capped at the largest chord.
% Block evaluation bounds temporary memory for large point sets.
n = size(x,1);
if ~isempty(o.SizeFcn)
    h = o.SizeFcn(x);
    validateattributes(h,{'numeric'},{'real','finite','positive','vector'});
    if isscalar(h), h = repmat(h,n,1); end
    if numel(h)~=n, error('EMDLAB:MG4:Size','Expected one target per query point.'); end
    h = double(h(:));
elseif s.hmax-s.hmin<=s.tol || o.Growth==0
    h = repmat(s.hmin,n,1);
else
    h = zeros(n,1);
    block = max(1,floor(250000/numel(s.len)));
    for k = 1:block:n
        id = k:min(n,k+block-1);
        d = hypot(x(id,1)-s.mid(:,1).',x(id,2)-s.mid(:,2).');
        h(id) = min(s.hmax,min(s.len.'+o.Growth*d,[],2));
    end
end
end

function z = measure(p,t,s,o)
% Column j of length data corresponds to the edge opposite vertex j.
[e,~,idx] = unique(sort([t(:,[2 3]);t(:,[3 1]);t(:,[1 2])],2),'rows');
d = p(e(:,1),:)-p(e(:,2),:);
len = hypot(d(:,1),d(:,2));
L = reshape(len(idx),[],3);
[long,z.opposite] = max(L,[],2);
z.center = (p(t(:,1),:)+p(t(:,2),:)+p(t(:,3),:))/3;
z.q = 2*sqrt(3)*area2(p,t)./sum(L.^2,2);
z.length = long;
z.h = target(z.center,s,o);
z.ratio = long./z.h;
z.large = z.ratio>o.MaxLengthFactor;
z.poor = z.q<o.MinQuality;
z.bad = z.large | z.poor;
z.acute = 2*long.^2<sum(L.^2,2);
end

function r = diagnostics(t,z,s,o)
% Identify a fixed segment that violates each triangle's current limit.
% The segment index addresses the input rows of f. If several violate
% the limit, report the longest one. A centroid may move on refinement,
% so this flag alone does not prove that the local target is impossible.
id = find(z.bad);
id = id(:);
r.element = id;
r.center = z.center(id,:);
r.length = z.length(id);
r.limit = o.MaxLengthFactor*z.h(id);
r.quality = z.q(id);
r.segment = zeros(numel(id),1);
r.fixedLength = zeros(numel(id),1);
for j = 1:3
    edge = sort(t(id,[j,mod(j,3)+1]),2);
    [on,ix] = ismember(edge,s.f,'rows');
    len = zeros(size(ix));
    len(on) = s.len(ix(on));
    use = len>r.limit & len>r.fixedLength;
    r.segment(use) = ix(use);
    r.fixedLength(use) = len(use);
end
end

function x = retryFreeEdges(p,t,z,f,s,o,budget)
% A constrained longest edge cannot be bisected independently on one face.
% Examine all other over-limit edges, including edges of acute elements
% where the usual circumcenter failed the distance checks.
x = zeros(0,2);
tri = t(z.large,:);
edges = sort([tri(:,[1 2]);tri(:,[2 3]);tri(:,[3 1])],2);
limit = repmat(o.MaxLengthFactor*z.h(z.large),3,1);
d = p(edges(:,1),:)-p(edges(:,2),:);
take = hypot(d(:,1),d(:,2))>limit & ~ismember(edges,s.f,'rows');
edges = unique(edges(take,:),'rows');
if isempty(edges), return; end
a = p(edges(:,1),:);
d = p(edges(:,2),:)-a;
% Try midpoints then small offsets along the interior edge. These points
% remain inside the union of the two incident triangles. Keep the same
% separation threshold as the original proposals.
points = [a+0.5*d;a+0.4*d;a+0.6*d];
owner = repmat((1:size(a,1))',3,1);
trial = separate(points,owner,size(a,1),p,s,o,budget);
if isempty(trial), return; end
candidate = [p;trial];
[~,tc] = triangulateFace(candidate,f,s,o);
zc = measure(candidate,tc,s,o);
% Avoid trading a size warning for a quality failure. Reject a batch
% if it increases the worst size error or fails to reduce the bad count.
if nnz(zc.bad)<nnz(z.bad) && nnz(zc.poor)<=nnz(z.poor) && ...
        min(zc.q)>=min(o.MinQuality,min(z.q))-64*eps && ...
        max(zc.ratio)<=max(z.ratio)+64*eps
    x = trial;
end
end

function x = propose(p,t,z,dt,s,o,budget)
% Prioritize severe violations. Only acute, oversized, well-shaped
% triangles use their circumcenters, which lie strictly inside them.
% Other elements first try the longest edge. Fixed midpoints fail clearance.
id = find(z.bad);
id = id(:);
severity = max(z.ratio(id)/o.MaxLengthFactor,o.MinQuality./z.q(id));
[~,order] = sort(severity,'descend');
id = id(order);
tri = t(id,:);
n = numel(id);
a = p(tri(:,1),:);
b = p(tri(:,2),:);
c = p(tri(:,3),:);
j = z.opposite(id);
oppositeNode = tri(sub2ind([n 3],(1:n)',j));
mid = 0.5*((a+b+c)-p(oppositeNode,:));
primary = mid;
useCC = z.acute(id) & z.large(id) & ~z.poor(id);
if any(useCC)
    % Solve the two perpendicular-bisector equations in local coordinates.
    u = b(useCC,:)-a(useCC,:);
    v = c(useCC,:)-a(useCC,:);
    den = 2*(u(:,1).*v(:,2)-u(:,2).*v(:,1));
    uu = sum(u.^2,2);
    vv = sum(v.^2,2);
    primary(useCC,:) = a(useCC,:)+...
        [(uu.*v(:,2)-vv.*u(:,2))./den,(vv.*u(:,1)-uu.*v(:,1))./den];
end

% Primary proposals lie inside their source triangles or on shared edges.
% A centroid fallback is useful for size errors. Avoid repeatedly inserting
% centroids into a small sliver whose shape is limited by fixed geometry.
fallback = find(z.large(id));
points = [primary;z.center(id(fallback),:)];
owner = [(1:n)';fallback];
x = separate(points,owner,n,dt.Points,s,o,budget);
end

function x = separate(points,owner,n,p,s,o,budget)
% Apply identical clearance and point-budget rules to all proposals.
radius = max(4*s.tol,o.Separation*target(points,s,o));

% Use the complete vertex set for nearest-neighbor queries. An unconstrained
% Delaunay search avoids visibility restrictions across constrained edges.
search = delaunayTriangulation(p);
[~,dist] = nearestNeighbor(search,points);
valid = dist(:)>=radius;
valid(valid) = clearSegments(points(valid,:),radius(valid),s);

% Greedy separation in priority order. A candidate must satisfy both its
% own exclusion radius and those of all previously accepted points.
% Binning by the largest radius limits comparisons to neighboring cells.
x = zeros(min(budget,n),2);
accepted = false(n,1);
count = 0;
if any(valid)
    cellWidth = max(radius(valid));
    bins = floor((points-min(points,[],1))/cellWidth);
    [cells,~,whichCell] = unique(bins,'rows');
    head = zeros(size(cells,1),1);
    link = zeros(size(points,1),1);
    [dx,dy] = ndgrid(-1:1,-1:1);
    neighbors = zeros(size(cells,1),9);
    for k = 1:9
        [~,neighbors(:,k)] = ismember(cells+[dx(k),dy(k)],cells,'rows');
    end
    for k = find(valid).'
        if accepted(owner(k)), continue; end
        cellID = whichCell(k);
        ok = true;
        for neighbor = neighbors(cellID,:)
            if neighbor==0, continue; end
            j = head(neighbor);
            while j~=0
                d = points(k,:)-points(j,:);
                if d*d.'<max(radius(k),radius(j))^2
                    ok = false;
                    break
                end
                j = link(j);
            end
            if ~ok, break; end
        end
        if ok
            count = count+1;
            x(count,:) = points(k,:);
            accepted(owner(k)) = true;
            link(k) = head(cellID);
            head(cellID) = k;
            if count==budget, break; end
        end
    end
end
x = x(1:count,:);
end

function ok = clearSegments(x,radius,s)
% Clamp the projection on every finite segment to its two endpoints.
% A midpoint on a fixed edge has zero clearance and is always rejected.
ok = false(size(x,1),1);
block = max(1,floor(200000/numel(s.len)));
ex = s.e(:,1).';
ey = s.e(:,2).';
for k = 1:block:size(x,1)
    id = k:min(k+block-1,size(x,1));
    dx = x(id,1)-s.a(:,1).';
    dy = x(id,2)-s.a(:,2).';
    lambda = max(0,min(1,(dx.*ex+dy.*ey)./(s.len.'.^2)));
    dist = hypot(dx-lambda.*ex,dy-lambda.*ey);
    ok(id) = all(dist>=radius(id),2);
end
end

function p = smoothInterior(p,t,fixed,o)
% Relax only inserted vertices. The original boundary and all embedded
% mesh points are fixed. Reuse sparse adjacency for successive sweeps.
nn = size(p,1);
free = (fixed+1:nn)';
if isempty(free), return; end
e = [t(:,[1 2]);t(:,[2 3]);t(:,[3 1])];
A = spones(sparse(e(:,1),e(:,2),ones(size(e,1),1),nn,nn));
A = spones(A+A.');
W = A(free,:);
W = spdiags(1./sum(W,2),0,numel(free),numel(free))*W;
for sweep = 1:o.SmoothSteps
    % Use the smallest incident edge as a relative scale for convergence.
    d = p(e(:,1),:)-p(e(:,2),:);
    scale = accumarray(e(:,1),hypot(d(:,1),d(:,2)),[nn 1],@min);
    step = o.Relaxation*(W*p-p(free,:));
    active = hypot(step(:,1),step(:,2))>o.MoveTolerance*scale(free);
    if ~any(active), break; end

    % An element above the target may trade surplus quality for a better
    % neighbor. A deficient element must never deteriorate in this sweep.
    floorQ = min(o.MinQuality,quality(p,t));
    trial = p;
    trial(free(active),:) = p(free(active),:)+step(active,:);
    while any(active)
        q = quality(trial,t);
        reject = ~isfinite(q) | q<=0 | q+64*eps<floorQ;
        if ~any(reject), break; end
        % Undo all moves touching failed triangles. Recheck neighboring
        % triangles because a partial rollback changes their shapes too.
        touch = unique(t(reject,:));
        touch = touch(touch>fixed);
        if ~any(active(touch-fixed))
            trial = p;
            break
        end
        active(touch-fixed) = false;
        trial(touch,:) = p(touch,:);
    end
    if isequal(trial,p), break; end
    p = trial;
end
end

function q = quality(p,t)
% Signed, dimensionless shape measure for a trial node displacement.
u = p(t(:,2),:)-p(t(:,1),:);
v = p(t(:,3),:)-p(t(:,1),:);
q = 2*sqrt(3)*(u(:,1).*v(:,2)-u(:,2).*v(:,1))./...
    sum(u.^2+v.^2+(u-v).^2,2);
end
