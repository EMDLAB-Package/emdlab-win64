classdef emdlab_mcs_lineAirGap < handle & emdlab_g2d_constants & matlab.mixin.SetGet
    % EMDLAB | Straight air gap between two parallel, equal-length lines.
    % obj = emdlab_mcs_lineAirGap(sps,mps,ux,uy,Nlayers)
    % Full overlap: use the requested strip count, odd or even.
    % Partial overlap: round an odd request up by one. The two halves
    % then meet on a shared row at exactly half the signed gap.
    % Realignment restores the requested count. Zero overlap is invalid.
    % Input boundary nodes are preserved, even at unequal pitches.
    % Forms: (sps,mps), (sps,mps,Nlayers), (sps,mps,ux,uy[,Nlayers]).
    % Defaults are direction [1 0] and two layers.
    % Read requestedNlayers for the input and Nlayers for the actual mesh.
    % Shift methods rebuild obj.m. A mesh previously copied into another
    % database must be updated there separately.

    properties (SetAccess=private)
        m
        spts (:,2) double
        mpts (:,2) double
        spds (:,1) double
        mpds (:,1) double
        h0 (1,1) double
        svec (1,2) double
        mvec (1,2) double
        uvec (1,2) double
        nvec (1,2) double
        g (1,1) double
        requestedNlayers (1,1) double = 2
        Nlayers (1,1) double = 2
        isFullOverlap (1,1) logical = true
        overlapLength (1,1) double = 0
        displacement (1,1) double = 0
    end
    properties (Dependent)
        Nsps
        Nmps
    end

    methods
        function obj = emdlab_mcs_lineAirGap(sps,mps,ux,uy,Nlayers)
            narginchk(2,5);
            if nargin==2
                ux = 1; uy = 0; Nlayers = 2;
            elseif nargin==3
                Nlayers = ux; ux = 1; uy = 0;
            elseif nargin==4
                Nlayers = 2;
            end
            validateattributes(Nlayers,{'numeric'},{'real','finite','scalar','positive','integer'});
            validateattributes(ux,{'numeric'},{'real','finite','scalar'});
            validateattributes(uy,{'numeric'},{'real','finite','scalar'});
            validateattributes(sps,{'numeric'},{'real','finite','2d','ncols',2});
            validateattributes(mps,{'numeric'},{'real','finite','2d','ncols',2});
            assert(size(sps,1)>=2 && size(mps,1)>=2,'Each boundary needs at least two points.');
            u = double([ux uy]);
            assert(norm(u)>0,'The air-gap direction must be nonzero.');
            obj.uvec = u/norm(u);
            obj.nvec = [-obj.uvec(2),obj.uvec(1)];
            obj.requestedNlayers = double(Nlayers);
            sps = double(sps); mps = double(mps);
            [~,i] = sort(sps*obj.uvec.');
            [~,j] = sort(mps*obj.uvec.');
            obj.spts = sps(i,:);
            obj.mpts = mps(j,:);
            obj.svec = obj.spts(end,:)-obj.spts(1,:);
            obj.mvec = obj.mpts(end,:)-obj.mpts(1,:);
            obj.spds = (obj.spts-obj.spts(1,:))*obj.uvec.';
            obj.mpds = (obj.mpts-obj.mpts(1,:))*obj.uvec.';
            obj.g = (obj.mpts(1,:)-obj.spts(1,:))*obj.nvec.';
            tol = max(1e-9,1e-10*norm(obj.svec));
            assert(all(diff(obj.spds)>tol) && all(diff(obj.mpds)>tol), ...
                'Duplicate or unresolved boundary points.');
            assert(norm(obj.svec-obj.mvec)<=max(1e-6,tol),'Boundary spans must match.');
            assert(max(abs((obj.spts-obj.spts(1,:))*obj.nvec.'))<=tol && ...
                max(abs((obj.mpts-obj.mpts(1,:))*obj.nvec.'))<=tol, ...
                'Both boundaries must be straight and parallel to the supplied direction.');
            obj.h0 = mean([diff(obj.spds);diff(obj.mpds)]);
            obj.updateMesh();
        end

        function y = get.Nsps(obj)
            y = size(obj.spts,1);
        end
        function y = get.Nmps(obj)
            y = size(obj.mpts,1);
        end

        function updateMesh(obj)
            % Project the two equal spans onto the direction of travel.
            % The geometric tolerance is independent of the mesh pitch.
            L = obj.spds(end);
            d = (obj.mpts(1,:)-obj.spts(1,:))*obj.uvec.';
            tol = max(obj.gleps,64*eps(max([L;abs(obj.spts(:));abs(obj.mpts(:))])));
            aligned = abs(d)<=tol;
            overlap = L-abs(d);
            if ~isfinite(d) || overlap<=tol
                error('EMDLAB:lineAirGap:NoOverlap', ...
                    'The air-gap boundaries must overlap by more than %.8g.',tol);
            end
            n = obj.requestedNlayers;
            if aligned
                overlap = L;
            else
                n = n+mod(n,2);
            end
            if abs(obj.g)/n<=tol
                error('EMDLAB:lineAirGap:Spacing', ...
                    'The effective count of %d layers gives insufficient spacing.',n);
            end

            % Store the two original rows first. Each strip uses its own
            % pair of node lists, allowing stepped ends at the middle row.
            nodes = [obj.spts;obj.mpts];
            lower = cell(n,1);
            upper = cell(n,1);
            lower{1} = 1:obj.Nsps;
            upper{n} = obj.Nsps+(1:obj.Nmps);
            xBase = linspace(0,L,max(1,ceil(L/obj.h0))+1);
            for k = 1:n-1
                if ~aligned && 2*k==n
                    % Only the overlap belongs to both halves. The two
                    % overhangs remain exposed at the center plane.
                    [x,below,above] = obj.middleRow(L,d);
                else
                    x = xBase;
                    if ~aligned && 2*k>n
                        x = x+d;
                    end
                    below = 1:numel(x);
                    above = below;
                end
                ids = size(nodes,1)+(1:numel(x));
                nodes(ids,:) = obj.spts(1,:)+x(:)*obj.uvec+(obj.g*k/n)*obj.nvec;
                upper{k} = ids(below);
                lower{k+1} = ids(above);
            end
            t = (nodes-obj.spts(1,:))*obj.uvec.';
            pieces = cell(n,1);
            for k = 1:n
                pieces{k} = obj.connectRows(lower{k},upper{k},t);
            end
            cl = vertcat(pieces{:});
            if obj.g<0
                cl = cl(:,[1 3 2]);
            end
            v = nodes(cl(:,2),:)-nodes(cl(:,1),:);
            w = nodes(cl(:,3),:)-nodes(cl(:,1),:);
            area2 = v(:,1).*w(:,2)-v(:,2).*w(:,1);
            assert(all(area2>0),'Invalid air-gap triangle orientation.');
            assert(abs(sum(area2)/2-L*abs(obj.g))<=max(1e-8*L,1e-6)*abs(obj.g), ...
                'The air-gap area does not match the boundary spans.');
            % Commit the mesh and overlap state only after validation.
            candidate = emdlab_m2d_tmz(cl,nodes);
            obj.m = candidate;
            obj.Nlayers = n;
            obj.isFullOverlap = aligned;
            obj.overlapLength = overlap;
            obj.displacement = d;
        end

        function obj = shiftStationaryPoints(obj,value)
            obj.shiftRow(value,true);
        end
        function obj = shiftMovingPoints(obj,value)
            obj.shiftRow(value,false);
        end
    end

    methods (Access=private)
        function [x,below,above] = middleRow(obj,L,d)
            % Split the union of [0,L] and [d,L+d] into three intervals.
            % Use indices at both junctions to avoid floating-point tests.
            ends = sort([0,d,L,L+d]);
            ne = max(1,ceil(diff(ends)/obj.h0));
            cuts = [1,1+cumsum(ne)];
            x = zeros(1,cuts(end));
            for j = 1:3
                x(cuts(j):cuts(j+1)) = linspace(ends(j),ends(j+1),ne(j)+1);
            end
            left = cuts(1):cuts(3);
            right = cuts(2):cuts(4);
            if d>0
                below = left;
                above = right;
            else
                below = right;
                above = left;
            end
        end

        function shiftRow(obj,value,stationary)
            validateattributes(value,{'numeric'},{'real','finite','scalar'});
            oldS = obj.spts; oldM = obj.mpts;
            if stationary
                obj.spts = oldS+double(value)*obj.uvec;
            else
                obj.mpts = oldM+double(value)*obj.uvec;
            end
            try
                obj.updateMesh();
            catch ME
                obj.spts = oldS; obj.mpts = oldM;
                rethrow(ME);
            end
        end

        function cl = connectRows(~,a,b,t)
            % Each advance consumes exactly one edge from one row.
            % Choose the shorter candidate diagonal for unequal pitches.
            na = numel(a); nb = numel(b);
            assert(na>=2 && nb>=2,'Insufficient nodes on a strip boundary.');
            cl = zeros(na+nb-2,3);
            i = 1; j = 1;
            for k = 1:size(cl,1)
                if j==nb || (i<na && abs(t(a(i+1))-t(b(j)))<=abs(t(b(j+1))-t(a(i))))
                    cl(k,:) = [a(i),a(i+1),b(j)];
                    i = i+1;
                else
                    cl(k,:) = [a(i),b(j+1),b(j)];
                    j = j+1;
                end
            end
        end
    end
end
