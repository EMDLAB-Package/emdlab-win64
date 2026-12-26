classdef emdlab_mcs_arcAirGap < handle & emdlab_g2d_constants & matlab.mixin.SetGet
    % EMDLAB | Layered air gap between two concentric, equal-span arcs.
    % ag = emdlab_mcs_arcAirGap(center,ips,ops,Nlayer,movingBoundary)
    % Coordinates use one [x y] row per node. Angles are in radians.
    % The unsampled opening must be the unique largest angular interval
    % of each point set. Use the circular air-gap class for full rings.
    %
    % Full overlap uses the requested count. Partial overlap promotes an
    % odd request to the next even count, with a shared mid-radius row.
    % Realignment restores the request. Rotation is physical, without
    % wrapping at one sector pitch. Disjoint or split overlaps are invalid.
    % Rebuild the parent mesh and solver if the layer count changes.
    % For fixed node counts across rotations, request an even count.

    properties (SetAccess=private)
        m
        ips (:,2) double
        ops (:,2) double
        ipas (:,1) double
        opas (:,1) double
        center (1,2) double
        h0 (1,1) double
        Nlayer (1,1) double = 2
        requestedNlayer (1,1) double = 2
        rin (1,1) double
        rout (1,1) double
        Nips (1,1) double
        Nops (1,1) double
        angle (1,1) double
        movingBoundary = 'inner'
        isFullOverlap (1,1) logical = true
        relativeAngle (1,1) double = 0  % inner start minus outer start
        overlapAngle (1,1) double = 0
        imesh
        omesh
    end
    properties (Dependent, SetAccess=private)
        Nlayers
        requestedNlayers
    end
    properties (Access=private)
        segments
        angleTol
    end

    methods
        function obj = emdlab_mcs_arcAirGap(center,ips,ops,Nlayer,movingBoundary)
            narginchk(3,5);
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
            obj.h0 = mean([vecnorm(diff(obj.ips),2,2);vecnorm(diff(obj.ops),2,2)]);
            % Reserve the same node budget on each intermediate circle
            % for all rotation angles, including the stepped middle row.
            rm = (obj.rin+obj.rout)/2;
            worstN = obj.requestedNlayer+mod(obj.requestedNlayer,2);
            dr = (obj.rout-obj.rin)/worstN;
            maxStep = min(obj.h0/rm,2*acos(1-0.45*dr/obj.rout));
            assert(maxStep>0 && dr>obj.gleps,'Radial spacing is too small.');
            obj.segments = max(3,ceil(obj.angle/maxStep)+2);
            obj.updateMesh();
        end

        function n = get.Nlayers(obj)
            n = obj.Nlayer;
        end
        function n = get.requestedNlayers(obj)
            n = obj.requestedNlayer;
        end
        function r = get_rin(obj)
            r = obj.radius(obj.ips);
        end
        function r = get_rout(obj)
            r = obj.radius(obj.ops);
        end

        function sortPoints(obj)
            % Unwrap each arc from the first point after its largest gap.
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

        function updateMesh(obj)
            % Work in the angular frame of the outer starting ray.
            D = obj.ipas(1)-obj.opas(1);
            d = atan2(sin(D),cos(D));
            L = obj.angle;
            tol = obj.angleTol;
            full = abs(d)<=tol;
            if L-abs(d)<=tol
                error('EMDLAB:arcAirGap:NoOverlap','The arcs have no resolved angular overlap.');
            end
            if L+abs(d)>=2*pi-tol
                error('EMDLAB:arcAirGap:SplitOverlap','Two disjoint overlap intervals are unsupported.');
            end
            n = obj.requestedNlayer;
            if full
                d = 0;
            else
                n = n+mod(n,2);
            end
            dr = (obj.rout-obj.rin)/n;
            M = obj.segments;
            ni = obj.Nips;
            no = obj.Nops;
            % Original boundary nodes always occupy the first two blocks.
            nodes = zeros(ni+no+(n-1)*(M+1),2);
            t = zeros(size(nodes,1),1);
            nodes(1:ni,:) = obj.ips;
            nodes(ni+(1:no),:) = obj.ops;
            t(1:ni) = obj.ipas-obj.ipas(1)+d;
            t(ni+(1:no)) = obj.opas-obj.opas(1);
            inner = cell(n,1);
            outer = cell(n,1);
            inner{1} = 1:ni;
            outer{n} = ni+(1:no);
            for k = 1:n-1
                if ~full && 2*k==n
                    [phi,below,above] = obj.middleArc(d);
                else
                    start = d*double(2*k<n);
                    phi = start+linspace(0,L,M+1);
                    below = 1:M+1;
                    above = below;
                end
                ids = ni+no+(k-1)*(M+1)+(1:M+1);
                t(ids) = phi(:);
                theta = obj.opas(1)+phi(:);
                nodes(ids,:) = obj.center+(obj.rin+k*dr)*[cos(theta),sin(theta)];
                outer{k} = ids(below);
                inner{k+1} = ids(above);
            end

            % Join consecutive radii without inserting boundary vertices.
            strips = cell(n,1);
            for k = 1:n
                strips{k} = obj.connect(inner{k},outer{k},t);
            end
            cl = vertcat(strips{:});
            a = nodes(cl(:,2),:)-nodes(cl(:,1),:);
            b = nodes(cl(:,3),:)-nodes(cl(:,1),:);
            twiceArea = a(:,1).*b(:,2)-a(:,2).*b(:,1);
            if any(~isfinite(twiceArea) | twiceArea<=0)
                error('EMDLAB:arcAirGap:InvalidMesh', ...
                    'Invalid triangle. Refine the arc boundary points or reduce the layer count.');
            end
            candidate = emdlab_m2d_tmz(cl,nodes);
            obj.m = candidate;
            obj.Nlayer = n;
            obj.relativeAngle = d;
            obj.overlapAngle = L-abs(d);
            obj.isFullOverlap = full;
        end

        function obj = rotateInner(obj,alpha,varargin)
            obj.turn(alpha,true,varargin{:});
        end
        function obj = rotateOuter(obj,alpha,varargin)
            obj.turn(alpha,false,varargin{:});
        end
        function rotate(obj,alpha,varargin)
            obj.turn(alpha,strcmp(obj.movingBoundary,'inner'),varargin{:});
        end
        function showArcs(obj)
            figure;
            plot(obj.ips(:,1),obj.ips(:,2),'.-',obj.ops(:,1),obj.ops(:,2),'.-');
            axis equal;
            legend('Inner','Outer');
        end
    end

    methods (Access=private)
        function r = radius(obj,P)
            radii = vecnorm(P-obj.center,2,2);
            r = mean(radii);
            assert(max(abs(radii-r))<=obj.gleps,'Points must lie on a circle about the supplied center.');
        end

        function [P,t] = ordered(obj,P)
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

        function [phi,below,above] = middleArc(obj,d)
            % Three consecutive intervals cover the two exposed ends
            % and the common part. Only the common part joins both halves.
            L = obj.angle;
            ends = sort([0,d,L,L+d]);
            M = obj.segments;
            side = max(1,min(floor((M-1)/2),round(M*abs(d)/(L+abs(d)))));
            cuts = [1,side+1,M-side+1,M+1];
            phi = zeros(1,M+1);
            for j = 1:3
                ix = cuts(j):cuts(j+1);
                phi(ix) = linspace(ends(j),ends(j+1),numel(ix));
            end
            left = 1:cuts(3);
            right = cuts(2):M+1;
            if d>0
                below = right;
                above = left;
            else
                below = left;
                above = right;
            end
        end

        function cl = connect(~,a,b,t)
            % a is the smaller radius, b is the larger radius. Angular
            % order is CCW. Prefer the shorter candidate diagonal.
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

        function turn(obj,alpha,isInner,varargin)
            validateattributes(alpha,{'numeric'},{'real','scalar','finite'});
            if ~isempty(varargin)
                c = varargin{1};
                if numel(varargin)==2, c = [c varargin{2}]; end
                validateattributes(c,{'numeric'},{'real','finite','numel',2});
                assert(numel(varargin)<=2 && norm(c(:)-obj.center(:))<=obj.gleps, ...
                    'Rotation must use the original arc center.');
            end
            oldI = obj.ips; oldO = obj.ops;
            oldA = obj.ipas; oldB = obj.opas;
            delta = rem(double(alpha),2*pi);
            R = [cos(delta),sin(delta);-sin(delta),cos(delta)];
            try
                if isInner
                    obj.ips = (oldI-obj.center)*R+obj.center;
                    obj.ipas = oldA+delta;
                else
                    obj.ops = (oldO-obj.center)*R+obj.center;
                    obj.opas = oldB+delta;
                end
                obj.updateMesh();
            catch ME
                obj.ips = oldI; obj.ops = oldO;
                obj.ipas = oldA; obj.opas = oldB;
                rethrow(ME);
            end
        end
    end
end
