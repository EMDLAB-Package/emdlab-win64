% EMDLAB | Electrical Machines Design Laboratory
% Full 360-degree circular sliding air gap for rotating electrical machines.
%
% Two concentric triangular mesh zones meet at a circular sliding interface.
% Each zone retains its own nodes and connectivity in its reference frame.
% Rotation updates the mechanical angles without rebuilding either mesh.
% The center is fixed. Eccentric motion and sector models are unsupported.
%
% Construction
%   ag = emdlab_mcs_circularAirGapSliding(center, ips, ops)
%   ag = emdlab_mcs_circularAirGapSliding(center, ips, ops, Nlayer)
%   ag = emdlab_mcs_circularAirGapSliding(center, ips, ops, Nlayer, movingBoundary)
%
% Inputs
%   center          Two coordinates [xc yc] shared by both physical circles,
%                   the sliding interface and the axis of rotation.
%   ips             Nips-by-2 array of inner boundary coordinates [x y].
%   ops             Nops-by-2 array of outer boundary coordinates [x y].
%                   Use the same length unit for center, ips and ops.
%                   Supply at least three distinct points per full circle.
%                   Omit the repeated closing point. Input order is arbitrary
%                   and the two circles may have different node counts.
%   Nlayer          Positive integer giving the total number of radial strips.
%                   The default is 2. A value of 1 is promoted to 2 so each
%                   zone has at least one strip. For odd totals the outer
%                   zone receives the extra strip, preserving equal pitch.
%   movingBoundary  'inner' (default) or 'outer'. Selects the zone advanced
%                   by rotate(). The names m1 and m2 always refer to the
%                   inner and outer zones, respectively.
%
% Motion
%   ag.rotate(deg2rad(0.35)) advances the selected zone by 0.35 degrees.
%   All angle arguments are increments in mechanical radians, positive
%   counterclockwise about center. Use getSpatialNodes() for plotting.
%
% Assembly
%   Keep both copies of the interface nodes separate during global numbering.
%   The transient solver must supply the electromagnetic coupling equations.
%   Mesh generation uses emdlab_mcs_circularAirGap and emdlab_m2d_tmz.

classdef emdlab_mcs_circularAirGapSliding < handle & emdlab_g2d_constants & matlab.mixin.SetGet
    % Two independent air-gap meshes rotating about one fixed center.

    properties (SetAccess = private)

        % Reference geometry in model length units
        center          % 1-by-2 common center [xc yc] in global coordinates
        ips             % Nips-by-2 inner surface points in initial CCW order
        ops             % Nops-by-2 outer surface points in initial CCW order
        Nips            % Number of distinct inner surface points
        Nops            % Number of distinct outer surface points
        rin             % Mean distance from center to the inner surface points
        rout            % Mean distance from center to the outer surface points
        h0              % Mean chord length over both closed surfaces, diagnostic only

        % Radial discretization and local triangular meshes
        Nlayer          % Actual total strip count after enforcing the minimum of two
        layersInner     % Number of strips from rin to rSlide, floor(Nlayer/2)
        layersOuter     % Number of strips from rSlide to rout, Nlayer - layersInner
        rSlide          % Interface radius, rin + layersInner*(rout-rin)/Nlayer
        m1              % Inner mesh zone with the interface on its outer edge
        m2              % Outer mesh zone with the interface on its inner edge
        minQuality      % Lowest dimensionless triangle quality reported by either builder

        % Interface indexing in the reference position
        Nslide          % Nodes per interface copy, max(Nips,Nops)
        theta0          % Nslide-by-1 uniform angles in [0,2*pi), measured from +x
        slide1          % Nslide-by-1 local row indices into m1.nodes in theta0 order
        slide2          % Nslide-by-1 local row indices into m2.nodes in theta0 order

        % Accumulated mechanical rotations in radians, including complete turns
        angleInner = 0  % Displacement of m1 from its reference position
        angleOuter = 0  % Displacement of m2 from its reference position
    end

    properties
        movingBoundary = 'inner'  % Zone advanced by rotate(), 'inner' or 'outer'
    end

    properties (Dependent, SetAccess = private)
        relativeAngle   % Unwrapped inner rotation minus outer rotation [rad]
        ipas            % Nips-by-1 current angles in [0,2*pi), in ips row order
        opas            % Nops-by-1 current angles in [0,2*pi), in ops row order
    end

    methods
        function obj = emdlab_mcs_circularAirGapSliding(center,ips,ops,Nlayer,movingBoundary)
            % Validate both circles about the same fixed axis before meshing.
            narginchk(3,5);
            if nargin < 4, Nlayer = 2; end
            if nargin < 5, movingBoundary = 'inner'; end
            validateattributes(Nlayer,{'numeric'},{'scalar','finite','real','integer','positive'});
            obj.movingBoundary = movingBoundary;
            obj.center = obj.point(center);
            [obj.ips,obj.rin] = obj.readCircle(ips);
            [obj.ops,obj.rout] = obj.readCircle(ops);
            obj.Nips = size(obj.ips,1);
            obj.Nops = size(obj.ops,1);
            obj.Nlayer = max(2,double(Nlayer));
            obj.layersInner = floor(obj.Nlayer/2);
            obj.layersOuter = obj.Nlayer-obj.layersInner;
            obj.checkInside();

            % Equal radial pitches also for an odd number of strips.
            dr = (obj.rout-obj.rin)/obj.Nlayer;
            obj.rSlide = obj.rin + obj.layersInner*dr;
            di = circshift(obj.ips,-1,1)-obj.ips;
            dOuter = circshift(obj.ops,-1,1)-obj.ops;
            obj.h0 = mean([hypot(di(:,1),di(:,2));hypot(dOuter(:,1),dOuter(:,2))]);

            % Use the denser boundary resolution for the common trace.
            % No point is repeated at 2*pi.
            obj.Nslide = max(obj.Nips,obj.Nops);
            obj.theta0 = (0:obj.Nslide-1).'*(2*pi/obj.Nslide);
            obj.updateMesh();
        end

        function set.movingBoundary(obj,value)
            % Normalize a character vector or scalar string to a lowercase zone name.
            value = convertStringsToChars(value);
            if ~ischar(value) || ~isrow(value) || ~any(strcmpi(value,{'inner','outer'}))
                error('EMDLAB:Sliding:Boundary','Choose inner or outer.');
            end
            obj.movingBoundary = lower(value);
        end

        function checkInside(obj)
            % Require each radial pitch to exceed the geometry tolerance gleps.
            if obj.rout-obj.rin <= obj.Nlayer*obj.gleps
                error('EMDLAB:Sliding:Clearance', ...
                    'Outer radius must exceed inner radius by more than Nlayer times gleps.');
            end
        end

        function updateMesh(obj)
            % Build both zones before replacing either handle. Rebuilding an
            % attached mesh would invalidate global IDs and solver references.
            if ~isempty(obj.m1) && (~isempty(obj.m1.l2g) || ~isempty(obj.m2.l2g))
                error('EMDLAB:Sliding:Attached','Rebuild only before global assembly.');
            end
            obj.checkInside();
            c = obj.center;
            p = c + obj.rSlide*[cos(obj.theta0),sin(obj.theta0)];
            % The existing strip builder expects a center for each circle.
            % Pass the same point twice to keep both surfaces concentric.
            inner = emdlab_mcs_circularAirGap(c,obj.ips,c,p,obj.layersInner,'inner');
            outer = emdlab_mcs_circularAirGap(c,p,c,obj.ops,obj.layersOuter,'outer');

            % Recover IDs by matching the original coordinates. Do not rely
            % on offsets or assume the mesh builder preserves input ordering.
            [ok1,id1] = ismember(p,inner.m.nodes,'rows');
            [ok2,id2] = ismember(p,outer.m.nodes,'rows');
            if ~all(ok1 & ok2) || numel(unique(id1)) ~= obj.Nslide || ...
                    numel(unique(id2)) ~= obj.Nslide
                error('EMDLAB:Sliding:Trace','Interface nodes were lost or duplicated.');
            end
            obj.checkTrace(inner.m,id1);
            obj.checkTrace(outer.m,id2);
            obj.m1 = inner.m;
            obj.m2 = outer.m;
            obj.slide1 = id1;
            obj.slide2 = id2;
            obj.minQuality = min(inner.minQuality,outer.minQuality);
        end

        function [g1,g2] = getInterfaceGlobalIDs(obj)
            % Return global node IDs g1 and g2 in slide1 and slide2 order.
            % Call after independent global numbering of the two domains.
            if numel(obj.m1.l2g) ~= obj.m1.Nn || numel(obj.m2.l2g) ~= obj.m2.Nn
                error('EMDLAB:Sliding:Unassembled','Global numbering is incomplete.');
            end
            g1 = obj.m1.l2g(obj.slide1);
            g2 = obj.m2.l2g(obj.slide2);
            ids = [g1(:);g2(:)];
            if any(~isfinite(ids) | ids<1 | ids~=fix(ids)) || ...
                    numel(unique(ids)) ~= 2*obj.Nslide
                error('EMDLAB:Sliding:Merged', ...
                    'Invalid or merged interface IDs. Number both traces independently.');
            end
        end

        function a = get.relativeAngle(obj)
            a = obj.angleInner-obj.angleOuter;
        end

        function a = get.ipas(obj)
            a = mod(obj.polarAngles(obj.ips)+obj.angleInner,2*pi);
        end

        function a = get.opas(obj)
            a = mod(obj.polarAngles(obj.ops)+obj.angleOuter,2*pi);
        end

        function [theta1,theta2] = getInterfaceAngles(obj)
            % Return current m1 and m2 interface angles in [0,2*pi) radians.
            % Angles follow slide1 and slide2. A wrap does not reorder IDs.
            theta1 = mod(obj.theta0+obj.angleInner,2*pi);
            theta2 = mod(obj.theta0+obj.angleOuter,2*pi);
        end

        function [p1,p2] = getSpatialNodes(obj)
            % Return p1 and p2 as global [x y] rows in each local mesh order.
            % Spatial copies for graphics. Keep m1.nodes and m2.nodes fixed.
            p1 = obj.spin(obj.m1.nodes,obj.angleInner);
            p2 = obj.spin(obj.m2.nodes,obj.angleOuter);
        end

        function obj = rotate(obj,alpha,varargin)
            % alpha is the signed increment in radians. An optional legacy pivot
            % [xc yc] or xc,yc must match center and cannot change the axis.
            % Apply an incremental mechanical displacement to the selected side.
            if strcmp(obj.movingBoundary,'inner')
                obj.rotateInner(alpha,varargin{:});
            else
                obj.rotateOuter(alpha,varargin{:});
            end
        end

        function obj = rotateInner(obj,alpha,varargin)
            % Advance m1 by alpha radians, regardless of movingBoundary.
            % Optional pivot arguments follow rotate().
            obj.angleInner = obj.nextAngle(obj.angleInner,alpha,varargin{:});
        end

        function obj = rotateOuter(obj,alpha,varargin)
            % Advance m2 by alpha radians, regardless of movingBoundary.
            % Optional pivot arguments follow rotate().
            obj.angleOuter = obj.nextAngle(obj.angleOuter,alpha,varargin{:});
        end

        function obj = rotateInnerStatic(obj,alpha)
            % Compatibility entry point for an inner increment of alpha radians.
            obj.rotateInner(alpha);
        end

        function obj = rotateOuterStatic(obj,alpha)
            % Compatibility entry point for an outer increment of alpha radians.
            obj.rotateOuter(alpha);
        end

        function obj = shiftInner(obj,varargin) %#ok<INUSD>
            % Reject any inner translation because it would separate the axes.
            error('EMDLAB:Sliding:Shift','Use emdlab_mcs_circularAirGap for eccentric motion.');
        end

        function obj = shiftOuter(obj,varargin) %#ok<INUSD>
            % Reject any outer translation because it would separate the axes.
            error('EMDLAB:Sliding:Shift','Use emdlab_mcs_circularAirGap for eccentric motion.');
        end

        function r = get_rin(obj)
            % Return the inner radius in model length units.
            r = obj.rin;
        end

        function r = get_rout(obj)
            % Return the outer radius in model length units.
            r = obj.rout;
        end
    end

    methods (Access = private)
        function [p,r] = readCircle(obj,p)
            % Return CCW coordinates p and mean radius r about the shared center.
            % Validate every radius, then sort once and preserve node order.
            validateattributes(p,{'numeric'},{'real','finite','2d','ncols',2});
            if size(p,1)<3
                error('EMDLAB:Sliding:Samples','Each circle requires at least three points.');
            end
            p = double(p);
            u = p-obj.center;
            radius = hypot(u(:,1),u(:,2));
            r = mean(radius);
            if ~isfinite(r) || r<=obj.gleps || any(abs(radius-r)>obj.gleps)
                error('EMDLAB:Sliding:Circle','Check the circle center and radii.');
            end
            [angle,id] = sort(obj.polarAngles(p));
            delta = diff([angle;angle(1)+2*pi]);
            if any(delta*r<=obj.gleps) || any(delta>=pi)
                error('EMDLAB:Sliding:Samples','Use distinct points covering the full circle.');
            end
            p = p(id,:);
        end

        function a = polarAngles(obj,p)
            % Convert [x y] rows p to CCW angles from the positive x-axis [rad].
            u = p-obj.center;
            a = mod(atan2(u(:,2),u(:,1)),2*pi);
        end

        function angle = nextAngle(obj,current,alpha,varargin)
            % Add alpha to the current unwrapped angle, both in radians.
            % Accept an omitted pivot, [xc yc], or separate xc and yc.
            validateattributes(alpha,{'numeric'},{'scalar','real','finite'});
            if ~isempty(varargin)
                pivot = obj.point(varargin{:});
                if norm(pivot-obj.center)>obj.gleps
                    error('EMDLAB:Sliding:Pivot','The pivot must be the common center.');
                end
            end
            angle = current+double(alpha);
            if ~isfinite(angle)
                error('EMDLAB:Sliding:Angle','Accumulated angle exceeds the numeric range.');
            end
        end

        function p = spin(obj,p,a)
            % Rotate the coordinate rows p by a radians about center.
            if a == 0, return; end
            R = [cos(a),sin(a);-sin(a),cos(a)];
            p = obj.center+(p-obj.center)*R;
        end

        function c = point(~,x,y)
            % Normalize a two-element vector or two scalar coordinates to a row.
            if nargin == 3
                validateattributes(x,{'numeric'},{'scalar','finite','real'});
                validateattributes(y,{'numeric'},{'scalar','finite','real'});
                x = [double(x),double(y)];
            end
            validateattributes(x,{'numeric'},{'real','finite','vector','numel',2});
            c = reshape(double(x),1,2);
        end

        function checkTrace(~,zone,ids)
            % ids lists the local interface nodes of zone in reference CCW order.
            % Every consecutive pair, including the closing edge, must be
            % a boundary edge in the local triangular mesh.
            pairs = sort([ids,circshift(ids,-1,1)],2);
            boundary = sort(zone.edges(zone.bedges,:),2);
            if ~all(ismember(pairs,boundary,'rows'))
                error('EMDLAB:Sliding:Edges','Incomplete sliding boundary in local mesh.');
            end
        end
    end
end
