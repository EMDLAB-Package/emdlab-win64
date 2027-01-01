% EMDLAB | Electrical Machines Design Laboratory
% =========================================================================
% emdlab_mcs_arcAirGapInterfaceSliding
% Sliding air-gap interface for two-dimensional electrical machine sectors
% =========================================================================
%
% Object description
%   This handle object builds the triangular air-gap mesh between two
%   concentric arcs. It divides the gap at the mean radius and attaches
%   one half to each machine domain. The two halves have separate nodes
%   along the sliding contact, even when their coordinates coincide.
%
%   Rotation changes the relationship between the magnetic vector
%   potentials on the two sides. The element connectivity, reference
%   coordinates and number of independent interface values remain fixed.
%   The calling solver applies the constraints during assembly.
%
% Construction
%   ag = emdlab_mcs_arcAirGapInterfaceSliding(center,ips,ops)
%   ag = emdlab_mcs_arcAirGapInterfaceSliding(center,ips,ops,Nlayer, ...
%                                             movingBoundary,s)
%
% Input arguments
%   center          Common center of the arcs, supplied as [xc yc].
%   ips, ops        Inner and outer boundary coordinates, one [x y] per
%                   row. Use the same length unit throughout the model.
%                   Include both endpoints. The point counts may differ.
%   Nlayer          Requested radial layer count (default 2). An odd count
%                   increases by one so each half has the same thickness
%                   and the same number of layers.
%   movingBoundary  'inner' (default) or 'outer'. The other side is fixed.
%   s               Sector sign, +1 for periodic conditions (default) or
%                   -1 for anti-periodic conditions. Choose the sign from
%                   the symmetry of the geometry and excitation.
%
% Geometry and motion
%   Each arc must span the same angle. The unsampled opening must be the
%   unique largest angular gap on each circle. Use the circular air-gap
%   class for a full ring. All angular inputs and outputs use radians.
%   Positive motion is counterclockwise about center.
%
%   The initial offset is the shortest signed difference between the
%   moving and stationary start angles. A displacement of zero restores
%   this initial configuration. The stored displacement is unwrapped.
%
% Interface equations
%   Each trace has N angular divisions and N+1 physical nodes in CCW
%   order. The last potential equals s times the first. After eliminating
%   that endpoint on each trace, As and Ar each have N entries.
%
%       As = P * Ar                    stationary and rotating potentials
%       C  = [I, -P]                   C * [As; Ar] = 0
%       T  = [E * P; E]                [As_full; Ar_full] = T * Ar
%
%   E appends the signed endpoint to an independent vector. T acts only
%   on the two traces. Apply the remaining sector boundary conditions
%   separately and avoid imposing the same endpoint constraint twice.
%
% Mesh assembly
%   Keep the two contact traces distinct during global node numbering.
%   Supply the complete local-to-global map before reducing boundary
%   conditions. Local IDs refer to rows of referenceNodes. Coordinates
%   in both meshes remain fixed. Use getCurrentNodes for the displaced geometry.
%
% Example
%   % Build a 90-degree sector with an anti-periodic inner rotor.
%   a = linspace(0,pi/2,101).';
%   xy = [cos(a),sin(a)];
%   ag = emdlab_mcs_arcAirGapInterfaceSliding([0 0],40*xy,41*xy, ...
%                                             2,'inner',-1);
%   ag.setRotorPosition(deg2rad(3));
%   P = ag.getSlidingMatrix();
%   [S,R] = ag.getInterfaceLocalIDs();
%   % P maps values at R(1:end-1) to values at S(1:end-1).
%   ag.show();
%
% See also emdlab_mcs_arcAirGap, emdlab_m2d_tmz
% =========================================================================

classdef emdlab_mcs_arcAirGapInterfaceSliding < handle & emdlab_g2d_constants & matlab.mixin.SetGet
    % EMDLAB_MCS_ARCAIRGAPINTERFACESLIDING Couple two sector meshes by angular interpolation.
    % Use setRotorPosition for absolute motion and rotate for increments.
    % Call getSlidingMatrix to obtain the current map from Ar to As.
    properties (SetAccess=private)

        % Inner and outer triangular meshes, each with local numbering.
        imesh
        omesh

        % Maps from zone-local node numbers to rows of referenceNodes.
        % For example, referenceNodes(innerRows,:) gives the inner nodes.
        innerRows
        outerRows

        % Contact node IDs in each zone's own local numbering, in CCW order.
        innerTraceIDs
        outerTraceIDs

        % Sorted inner boundary coordinates in the reference frame.
        ips (:,2) double

        % Sorted outer boundary coordinates in the reference frame.
        ops (:,2) double

        % Unwrapped inner boundary angles in CCW order [rad].
        ipas (:,1) double

        % Unwrapped outer boundary angles in CCW order [rad].
        opas (:,1) double

        % Common center of rotation [xc yc].
        center (1,2) double

        % Mean chord length of the two sampled boundaries combined.
        h0 (1,1) double

        % Even number of radial layers used to construct the mesh.
        Nlayer (1,1) double = 2

        % Original layer count supplied by the caller.
        requestedNlayer (1,1) double = 2

        % Radius of the inner boundary.
        rin (1,1) double

        % Radius of the outer boundary.
        rout (1,1) double

        % Number of inner boundary nodes, including both endpoints.
        Nips (1,1) double

        % Number of outer boundary nodes, including both endpoints.
        Nops (1,1) double

        % Mechanical sector span shared by the two arcs [rad].
        angle (1,1) double

        % Boundary attached to the rotating domain.
        movingBoundary = 'inner'

        % Number of angular divisions per contact trace.
        N (1,1) double

        % Sliding contact radius, halfway between rin and rout.
        rm (1,1) double

        % Sign applied when crossing one sector boundary.
        periodicity (1,1) double

        % Absolute mechanical displacement from the initial position [rad].
        theta (1,1) double = 0

        % Initial moving start angle minus fixed start angle [rad].
        initialOffset (1,1) double

        % Sparse N-by-N interpolation matrix at the current position.
        P

        % Local node IDs along the fixed trace, including both endpoints.
        stationaryIDs

        % Local node IDs along the moving trace, including both endpoints.
        rotatingIDs

        % Reference coordinates of all local nodes, one [x y] per row.
        referenceNodes

        % CCW triangle connectivity, three local node IDs per row.
        connectivity
    end
    properties (Dependent, SetAccess=private)

        % Plural alias for the effective radial layer count.
        Nlayers

        % Plural alias for the original radial layer request.
        requestedNlayers

        % Current angular offset between the two start rays [rad].
        relativeAngle
    end
    properties (Access=private)

        % Angular resolution used for arc and alignment checks [rad].
        angleTol

        % All local nodes that move rigidly with the selected boundary.
        movingIDs

        % Parent mesh ID for each local node before boundary reduction.
        globalIDs
    end

    methods
        function obj = emdlab_mcs_arcAirGapInterfaceSliding(center,ips,ops,Nlayer,movingBoundary,s)
            % Construct the reference mesh and initialize the contact at theta = 0.
            % The first three arguments define the concentric boundary arcs.
            narginchk(3,6);
            if nargin<6, s = 1; end
            validateattributes(s,{'numeric'},{'real','scalar','finite'});
            assert(abs(s)==1,'Use +1 periodic or -1 anti-periodic.');
            obj.periodicity = double(s);
            if nargin<4, Nlayer = 2; end
            if nargin<5, movingBoundary = 'inner'; end
            validateattributes(center,{'numeric'},{'real','finite','numel',2});
            validateattributes(ips,{'numeric'},{'real','finite','2d','ncols',2});
            validateattributes(ops,{'numeric'},{'real','finite','2d','ncols',2});
            validateattributes(Nlayer,{'numeric'},{'scalar','real','finite','integer','positive'});
            assert(size(ips,1)>=2 && size(ops,1)>=2,'Each arc needs at least two points.');
            obj.center = reshape(double(center),1,2);
            obj.ips = double(ips);
            obj.ops = double(ops);
            obj.Nips = size(ips,1);
            obj.Nops = size(ops,1);
            obj.requestedNlayer = double(Nlayer);
            side = convertStringsToChars(movingBoundary);
            assert(ischar(side) && isrow(side) && any(strcmpi(side,{'inner','outer'})), ...
                'movingBoundary must be inner or outer.');
            obj.movingBoundary = lower(side);
            obj.rin = obj.get_rin();
            obj.rout = obj.get_rout();
            assert(obj.rin>obj.gleps && obj.rout-obj.rin>obj.gleps, ...
                'The radii must satisfy 0 < rin < rout.');
            obj.angleTol = max(obj.gaeps,obj.gleps/obj.rin);
            obj.sortPoints();

            % Use an even layer count to place the contact exactly at mid-gap.
            obj.h0 = mean([vecnorm(diff(obj.ips),2,2);vecnorm(diff(obj.ops),2,2)]);
            obj.Nlayer = obj.requestedNlayer+mod(obj.requestedNlayer,2);
            obj.rm = (obj.rin+obj.rout)/2;
            dr = (obj.rout-obj.rin)/obj.Nlayer;

            % Limit the angular step using both the boundary spacing and the
            % radial deviation of a chord from the corresponding circular arc.
            maxStep = min(obj.h0/obj.rm,2*acos(1-0.45*dr/obj.rout));
            assert(maxStep>0 && dr>obj.gleps,'Radial spacing is too small.');
            obj.N = max(3,ceil(obj.angle/maxStep)+2);

            % Measure the initial offset in the stationary frame. Reversing
            % the moving side reverses the sign of the start-angle difference.
            d = obj.ipas(1)-obj.opas(1);
            if strcmp(obj.movingBoundary,'outer'), d = -d; end
            d = atan2(sin(d),cos(d));
            if abs(d)<=obj.angleTol, d = 0; end
            obj.initialOffset = d;
            obj.buildMesh();
            obj.setRotorPosition(0);
        end

        function n = get.Nlayers(obj)
            % Return the layer count used in the generated mesh.
            n = obj.Nlayer;
        end
        function n = get.requestedNlayers(obj)
            % Return the layer count before adjustment to an even number.
            n = obj.requestedNlayer;
        end
        function r = get_rin(obj)
            % Check and return the mean inner radius.
            r = obj.radius(obj.ips);
        end
        function r = get_rout(obj)
            % Check and return the mean outer radius.
            r = obj.radius(obj.ops);
        end

        function d = get.relativeAngle(obj)
            % Return initialOffset + theta without reducing it modulo the sector.
            d = obj.initialOffset+obj.theta;
        end

        function setRotorPosition(obj,theta)
            % Set an absolute displacement [rad] and refresh the sparse map.
            % Compute the new matrix first so an invalid angle leaves state intact.
            validateattributes(theta,{'numeric'},{'real','scalar','finite'});
            theta = double(theta);
            Pnew = obj.interpolate(obj.initialOffset+theta);
            obj.theta = theta;
            obj.P = Pnew;
        end

        function rotate(obj,alpha,varargin)
            % Advance the moving boundary by alpha [rad]. An optional center
            % may be supplied as [xc yc] or as two scalars and must match center.
            validateattributes(alpha,{'numeric'},{'real','scalar','finite'});
            if ~isempty(varargin)
                c = varargin{1};
                if numel(varargin)==2, c = [c varargin{2}]; end
                validateattributes(c,{'numeric'},{'real','finite','numel',2});
                assert(numel(varargin)<=2 && norm(c(:)-obj.center(:))<=obj.gleps, ...
                    'Rotation must use the original arc center.');
            end
            obj.setRotorPosition(obj.theta+double(alpha));
        end

        function obj = rotateInner(obj,alpha,varargin)
            % Advance an inner rotor by alpha [rad] and return this handle.
            assert(strcmp(obj.movingBoundary,'inner'),'Moving boundary is outer.');
            obj.rotate(alpha,varargin{:});
        end

        function obj = rotateOuter(obj,alpha,varargin)
            % Advance an outer rotor by alpha [rad] and return this handle.
            assert(strcmp(obj.movingBoundary,'outer'),'Moving boundary is inner.');
            obj.rotate(alpha,varargin{:});
        end

        function P = getSlidingMatrix(obj,theta)
            % Return the current N-by-N matrix P, or evaluate it at theta [rad].
            % A query with an explicit displacement leaves the object unchanged.
            if nargin==1
                P = obj.P;
            else
                validateattributes(theta,{'numeric'},{'real','scalar','finite'});
                P = obj.interpolate(obj.initialOffset+double(theta));
            end
        end

        function C = getSlidingConstraints(obj)
            % Return the N-by-2N constraint matrix for reduced traces.
            % Stack stationary values first so that C * [As; Ar] = 0.
            C = [speye(obj.N),-obj.P];
        end

        function T = getTransformationMatrix(obj)
            % Return the (2N+2)-by-N map from Ar to both complete traces.
            % The last row of E restores the signed value on the ending ray.
            n = obj.N;
            E = [speye(n);sparse(1,1,obj.periodicity,1,n)];
            T = [E*obj.P;E];
        end

        function [S,R] = getInterfaceLocalIDs(obj)
            % Return local stationary and rotating ID columns in CCW order.
            % Each includes N+1 entries. Use the first N with P.
            S = obj.stationaryIDs;
            R = obj.rotatingIDs;
        end

        function setGlobalNodeIDs(obj,ids,outerIDs)
            % Register one positive, distinct global ID per reference node.
            % Use the raw parent numbering before pairing the sector endpoints.
            % Pass either one map in referenceNodes order or two maps in
            % zone-local order, inner first, even when the outer side moves.
            if nargin==3
                validateattributes(ids,{'numeric'},{'real','finite','vector', ...
                    'positive','integer','numel',numel(obj.innerRows)});
                validateattributes(outerIDs,{'numeric'},{'real','finite','vector', ...
                    'positive','integer','numel',numel(obj.outerRows)});
                joint = zeros(size(obj.referenceNodes,1),1);
                joint(obj.innerRows) = double(ids(:));
                joint(obj.outerRows) = double(outerIDs(:));
                ids = joint;
            end
            validateattributes(ids,{'numeric'},{'real','finite','vector', ...
                'positive','integer','numel',size(obj.referenceNodes,1)});
            ids = double(ids(:));
            assert(numel(unique(ids))==numel(ids), ...
                'EMDLAB:Sliding:MergedIDs','Keep the two traces and sector ends independent.');
            obj.globalIDs = ids;
        end

        function [S,R] = getInterfaceGlobalIDs(obj)
            % Return global IDs in the same order as getInterfaceLocalIDs.
            % Call setGlobalNodeIDs again if the parent mesh is renumbered.
            assert(~isempty(obj.globalIDs),'Call setGlobalNodeIDs after mesh assembly.');
            S = obj.globalIDs(obj.stationaryIDs);
            R = obj.globalIDs(obj.rotatingIDs);
        end

        function X = getCurrentNodes(obj)
            % Return displaced coordinates in local node order. Compute the
            % rotation from the reference mesh to avoid cumulative roundoff.
            X = obj.referenceNodes;
            k = obj.movingIDs;
            a = obj.theta;
            Q = [cos(a),sin(a);-sin(a),cos(a)];
            X(k,:) = (X(k,:)-obj.center)*Q+obj.center;
        end

        function showArcs(obj)
            % Plot the inner and outer boundaries at the current displacement.
            X = obj.getCurrentNodes();
            i = 1:obj.Nips; o = obj.Nips+(1:obj.Nops);
            figure;
            plot(X(i,1),X(i,2),'.-',X(o,1),X(o,2),'.-');
            axis equal;
            legend('Inner','Outer');
        end

        function show(obj)
            % Plot the actual displaced sectors and highlight both traces.
            % The display leaves the moving sector unwrapped across the edges.
            X = obj.getCurrentNodes();
            [S,R] = obj.getInterfaceLocalIDs();
            figure;
            triplot(obj.connectivity,X(:,1),X(:,2),'Color',[.65 .65 .65]);
            hold on;
            h1 = plot(X(S,1),X(S,2),'bo-');
            h2 = plot(X(R,1),X(R,2),'r.-');
            axis equal;
            legend([h1 h2],{'Stationary','Rotating'});
            hold off;
        end
    end

    methods (Access=private)
        function P = interpolate(obj,d)
            % Build P for a total relative displacement d [rad]. Express d in
            % node pitches and snap near-integer shifts to exact alignment.
            % The floor operation keeps the fractional weight in [0,1) for
            % negative displacements as well as positive displacements.
            n = obj.N;
            q = d/obj.angle*n;
            assert(isfinite(q) && abs(q)<flintmax/4,'Angle exceeds index precision.');
            if abs(q-round(q))<=8*eps(max(1,abs(q))), q = round(q); end
            k = floor(q);
            beta = q-k;

            % At station i, the rotating coordinate is i-q in node pitches.
            % Its upper neighbor is i-k and its lower neighbor is i-k-1.
            i = (0:n-1)';
            j = [i-k;i-k-1];
            % Each neighbor wraps independently across either sector edge.
            w = obj.periodicity.^floor(j/n);
            v = w.*[repmat(1-beta,n,1);repmat(beta,n,1)];
            P = sparse([i;i]+1,mod(j,n)+1,v,n,n);
        end

        function buildMesh(obj)
            % Generate both halves once. The first two node blocks preserve
            % the sorted inner and outer boundaries. Intermediate rows follow.
            n = obj.Nlayer;
            M = obj.N;
            dr = (obj.rout-obj.rin)/n;
            ni = obj.Nips;
            no = obj.Nops;
            nodes = zeros(ni+no+n*(M+1),2);
            nodes(1:ni,:) = obj.ips;
            nodes(ni+(1:no),:) = obj.ops;
            t = zeros(size(nodes,1),1);
            t(1:ni) = obj.ipas-obj.ipas(1);
            t(ni+(1:no)) = obj.opas-obj.opas(1);
            inside = false(size(t));
            inside(1:ni) = true;
            inner = cell(n,1);
            outer = cell(n,1);
            inner{1} = 1:ni;
            outer{n} = ni+(1:no);
            phi = linspace(0,obj.angle,M+1)';
            h = n/2;

            % Build n intermediate rows for n layers. Rows h and h+1 occupy
            % the same radius. Each belongs exclusively to its own half-gap.
            for k = 1:n
                ids = ni+no+(k-1)*(M+1)+(1:M+1);
                t(ids) = phi;
                if k<=h
                    inside(ids) = true;
                    theta = obj.ipas(1)+phi;
                    r = obj.rin+k*dr;
                    outer{k} = ids;
                    if k<h, inner{k+1} = ids; end
                else
                    theta = obj.opas(1)+phi;
                    r = obj.rin+(k-1)*dr;
                    inner{k} = ids;
                    if k>h+1, outer{k-1} = ids; end
                end
                if k==h || k==h+1, r = obj.rm; end
                nodes(ids,:) = obj.center+r*[cos(theta),sin(theta)];
            end
            I = outer{h}(:);
            O = inner{h+1}(:);
            if obj.initialOffset==0, nodes(O,:) = nodes(I,:); end
            if strcmp(obj.movingBoundary,'inner')
                obj.rotatingIDs = I;
                obj.stationaryIDs = O;
                obj.movingIDs = find(inside);
            else
                obj.rotatingIDs = O;
                obj.stationaryIDs = I;
                obj.movingIDs = find(~inside);
            end
            % Join consecutive radii without inserting boundary vertices.
            strips = cell(n,1);
            for k = 1:n

                % Triangulate each strip in its own angular coordinates.
                strips{k} = obj.connect(inner{k},outer{k},t);
            end
            cl = vertcat(strips{:});
            a = nodes(cl(:,2),:)-nodes(cl(:,1),:);
            b = nodes(cl(:,3),:)-nodes(cl(:,1),:);
            twiceArea = a(:,1).*b(:,2)-a(:,2).*b(:,1);
            if any(~isfinite(twiceArea) | twiceArea<=0)
                error('EMDLAB:Sliding:InvalidMesh', ...
                    'Invalid triangle. Refine the arc boundary points or reduce the layer count.');
            end
            obj.referenceNodes = nodes;
            obj.connectivity = cl;
            % The combined arrays above support plotting and interface
            % lookup. Only the two local meshes enter the mesh database.
            obj.innerRows = find(inside);
            obj.outerRows = find(~inside);
            local = zeros(size(inside));
            local(obj.innerRows) = (1:numel(obj.innerRows))';
            local(obj.outerRows) = (1:numel(obj.outerRows))';
            obj.innerTraceIDs = local(I);
            obj.outerTraceIDs = local(O);

            % Each element must belong entirely to one radial half.
            isInner = inside(cl(:,1));
            assert(all(all(inside(cl)==isInner)), ...
                'A triangle crosses the sliding contact.');
            icl = local(cl(isInner,:));
            ocl = local(cl(~isInner,:));
            obj.imesh = emdlab_m2d_tmz(icl,nodes(obj.innerRows,:));
            obj.omesh = emdlab_m2d_tmz(ocl,nodes(obj.outerRows,:));
        end

        function sortPoints(obj)
            % Order each arc independently and check that their spans agree.
            [P,a] = obj.ordered(obj.ips);
            [Q,b] = obj.ordered(obj.ops);
            span = a(end)-a(1);
            assert(abs(span-(b(end)-b(1)))<=obj.angleTol, ...
                'Inner and outer arcs must subtend the same angle.');
            obj.angle = span;
            obj.ips = P;
            obj.ops = Q;
            obj.ipas = a;
            obj.opas = b;
        end

        function r = radius(obj,P)
            % Return the mean distance to center after checking circularity.
            radii = vecnorm(P-obj.center,2,2);
            r = mean(radii);
            assert(max(abs(radii-r))<=obj.gleps,'Points must lie on a circle about the supplied center.');
        end

        function [P,t] = ordered(obj,P)
            % Locate the unsampled opening and start immediately after it.
            % Unwrap across zero so that the resulting angles increase CCW.
            z = P-obj.center;
            [t,idx] = sort(mod(atan2(z(:,2),z(:,1)),2*pi));
            gaps = diff([t;t(1)+2*pi]);
            [opening,j] = max(gaps);
            assert(min(gaps)>obj.angleTol,'Repeated or unresolved angular samples.');
            assert(nnz(abs(gaps-opening)<=obj.angleTol)==1, ...
                'Ambiguous arc endpoints. Refine the arc or use the full-circle class.');
            order = [j+1:numel(t),1:j];
            P = P(idx(order),:);
            t = [t(j+1:end);t(1:j)+2*pi];
            t = t-2*pi*floor(t(1)/(2*pi));
        end

        function cl = connect(~,a,b,t)
            % Connect the inner row a to the outer row b in CCW order.
            % Advance one row at a time using the smaller angular separation
            % to select the next diagonal. No boundary nodes are inserted.
            na = numel(a); nb = numel(b);
            cl = zeros(na+nb-2,3);
            i = 1; j = 1;
            for k = 1:size(cl,1)
                if j==nb || (i<na && abs(t(a(i+1))-t(b(j)))<=abs(t(b(j+1))-t(a(i))))
                    cl(k,:) = [a(i),b(j),a(i+1)];
                    i = i+1;
                else
                    cl(k,:) = [a(i),b(j),b(j+1)];
                    j = j+1;
                end
            end
        end

    end
end
