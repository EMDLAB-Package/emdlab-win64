classdef emdlab_mcs_circularAirGap < handle & emdlab_g2d_constants & matlab.mixin.SetGet
    % EMDLAB_MCS_CIRCULARAIRGAP Mesh the full annulus between two circles.
    % EMDLAB - Electrical Machines Design Laboratory
    %
    % Create a handle object with a local triangular mesh in ag.m. The circles may be
    % eccentric and may have different angular sampling. Use a single length unit for
    % coordinates, shifts and the inherited geometry tolerance gleps. Positive
    % rotation is counterclockwise (CCW).
    %
    % ag = emdlab_mcs_circularAirGap(icc,ips,occ,ops,Nlayer,movingBoundary)
    % Centers are [x y]. Each N-by-2 array samples one full circle once.
    % Nlayer counts radial strips (default 1). Both parities are valid.
    % movingBoundary is 'inner' (default) or 'outer'. Angles are radians.
    % rotateInner/Outer(alpha) use the global origin by default. Supply
    % [xc yc] as a second argument or use rotateInnerStatic/OuterStatic
    % to spin about the respective circle center.
    %
    % Local numbering is fixed after construction, including across 2*pi.
    % ipas/opas follow node IDs and can therefore wrap during rotation.
    % Direct motion replaces ag.m only. Use solver motion methods to
    % refresh an assembled system and its local-to-global connectivity.
    %
    % See also emdlab_m2d_tmz, test_circularAirGap.

    properties (SetAccess=private)
        % Current emdlab_m2d_tmz. Each row of m.nodes is [x y]. Each row of m.cl
        % contains three one-based local node indices in CCW order.
        m

        % Inner boundary coordinates, Nips by 2, ordered CCW at construction.
        ips

        % Outer boundary coordinates, Nops by 2, ordered CCW at construction.
        ops

        % Inner polar angles about icc in radians, in [0, 2*pi).
        ipas

        % Outer polar angles about occ in radians, in [0, 2*pi).
        opas

        % Current center of the inner circle in global coordinates.
        icc

        % Current center of the outer circle in global coordinates.
        occ

        % Mean inner radius measured at construction. Rigid motion preserves it.
        rin

        % Mean outer radius measured at construction.
        rout

        % Number of original inner nodes, excluding a repeated endpoint.
        Nips

        % Number of original outer nodes, independent of Nips.
        Nops

        % Fixed number of radial strips. One strip has no internal rings.
        Nlayer

        % Mean over all boundary edges, including each closing chord. This diagnostic
        % does not set the internal node count.
        h0                    % Mean input chord length

        % Number of vertices per internal ring. Zero for a single strip.
        nodesPerRing          % Internal rings only

        % Smallest dimensionless triangle quality. An equilateral element scores 1.
        % Values close to zero indicate very thin or nearly collapsed elements.
        minQuality            % 4*sqrt(3)*area/sum(edge lengths squared)
    end
    properties
        % Boundary selected by rotate and shift. Set to 'outer' for an outer rotor.
        % Explicit inner and outer methods ignore this selection.
        movingBoundary = 'inner'
    end
    properties (Dependent, SetAccess=private)
        % Distance between the two centers in model length units.
        eccentricity

        % Smallest clearance between the ideal circular surfaces.
        minGap

        % Largest clearance between the ideal circular surfaces.
        maxGap
    end

    methods

        function obj = emdlab_mcs_circularAirGap(icc,ips,occ,ops,Nlayer,movingBoundary)
            % EMDLAB_MCS_CIRCULARAIRGAP Validate both rings and build the initial
            % mesh.
            % icc and occ are the inner and outer centers. ips and ops are global
            % coordinates with at least three distinct points per ring. Input rows may
            % be unordered. Omit the duplicate sample at 2*pi.
            % Nlayer and movingBoundary are optional. Both odd and even counts work
            % because each strip closes around the full circumference.
            %
            % Example with a 0.2 mm center offset and three strips
            %   t = (0:179)'*(2*pi/180);
            %   u = [cos(t),sin(t)];
            %   ag = emdlab_mcs_circularAirGap([0.2 0],30*u+[0.2 0],[0 0],31*u,3);
            %   ag.rotateInnerStatic(pi/12);
            %   triplot(ag.m.cl,ag.m.nodes(:,1),ag.m.nodes(:,2));
            %   axis equal
            narginchk(4,6);
            if nargin<5, Nlayer = 1; end
            if nargin<6, movingBoundary = 'inner'; end
            validateattributes(Nlayer,{'numeric'},{'real','finite','scalar','positive','integer'});
            obj.Nlayer = double(Nlayer);
            obj.movingBoundary = movingBoundary;

            % Normalize both centers to row vectors before subtracting them from
            % coordinate arrays. Assign permanent local IDs after angular sorting.
            icc = obj.vector2(icc);
            occ = obj.vector2(occ);
            [ips,obj.rin] = obj.readCircle(ips,icc);
            [ops,obj.rout] = obj.readCircle(ops,occ);
            obj.Nips = size(ips,1);
            obj.Nops = size(ops,1);

            % Include the edge from the last point back to the first point. Pool the
            % lengths so every edge carries the same weight.
            di = circshift(ips,-1,1)-ips;
            deltaOuter = circshift(ops,-1,1)-ops;
            obj.h0 = mean([hypot(di(:,1),di(:,2));hypot(deltaOuter(:,1),deltaOuter(:,2))]);

            % Use the denser boundary count for every intermediate ring. This keeps
            % the mesh size constant as the boundaries rotate.
            obj.nodesPerRing = 0;
            if Nlayer>1
                obj.nodesPerRing = max(obj.Nips,obj.Nops);
            end

            % Build the first mesh through the same checks used for later moves.
            obj.rebuild(icc,ips,occ,ops);
        end

        function set.movingBoundary(obj,value)
            % SET.MOVINGBOUNDARY Accept a character row or string scalar. Store a
            % lowercase value so dispatch uses an exact comparison.
            value = convertStringsToChars(value);
            if ~ischar(value) || ~isrow(value) || ~any(strcmpi(value,{'inner','outer'}))
                error('EMDLAB:Gap:Boundary','Choose inner or outer.');
            end
            obj.movingBoundary = lower(value);
        end

        function v = get.eccentricity(obj)
            % GET.ECCENTRICITY Evaluate the center offset after the latest move.
            v = norm(obj.icc-obj.occ);
        end

        function v = get.minGap(obj)
            % GET.MINGAP Subtract the center offset on the narrow side. Chord
            % clearance is checked separately during triangulation.
            v = obj.rout-obj.rin-obj.eccentricity;
        end

        function v = get.maxGap(obj)
            % GET.MAXGAP Add the center offset on the wide side.
            v = obj.rout-obj.rin+obj.eccentricity;
        end

        function r = get_rin(obj)
            % GET_RIN Return the cached inner radius for existing EMDLAB callers.
            r = obj.rin;
        end

        function r = get_rout(obj)
            % GET_ROUT Return the cached outer radius for existing EMDLAB callers.
            r = obj.rout;
        end

        function checkInside(obj)
            % CHECKINSIDE Check continuous circle containment and layer spacing. Raise
            % an error if the narrow side cannot accommodate all layers.
            obj.checkClearance(obj.icc,obj.occ);
        end

        function sortPoints(obj)
            % SORTPOINTS Refresh angular coordinates after rigid motion. Only
            % readCircle performs the initial permutation.
            % Already cyclically ordered. Keep the same first node after motion.
            obj.ipas = obj.angles(obj.ips-obj.icc);
            obj.opas = obj.angles(obj.ops-obj.occ);
        end

        function updateMesh(obj)
            % UPDATEMESH Regenerate the local zone at the current position. Any
            % reference to the previous mesh still points to the old zone.
            obj.rebuild(obj.icc,obj.ips,obj.occ,obj.ops);
        end

        function obj = rotateInnerStatic(obj,alpha)
            % ROTATEINNERSTATIC Spin the inner ring by alpha radians about icc. The
            % direction and magnitude of the eccentricity remain fixed.
            obj.rotateInner(alpha,obj.icc);
        end

        function obj = rotateOuterStatic(obj,alpha)
            % ROTATEOUTERSTATIC Spin the outer ring by alpha radians about occ. Both
            % circle centers remain fixed.
            obj.rotateOuter(alpha,obj.occ);
        end

        function obj = rotateInner(obj,alpha,varargin)
            % ROTATEINNER Rotate the inner points and center together. The optional
            % pivot is [xc yc] or two scalars xc,yc. The default is [0 0]. A pivot at
            % occ models an orbit with constant eccentricity magnitude.
            [c,p] = obj.spin(obj.icc,obj.ips,alpha,varargin{:});
            obj.rebuild(c,p,obj.occ,obj.ops);
        end

        function obj = rotateOuter(obj,alpha,varargin)
            % ROTATEOUTER Rotate the outer points and center about the origin or a
            % supplied pivot [xc yc] or xc,yc. The inner circle stays fixed.
            [c,p] = obj.spin(obj.occ,obj.ops,alpha,varargin{:});
            obj.rebuild(obj.icc,obj.ips,c,p);
        end

        function obj = shiftInner(obj,varargin)
            % SHIFTINNER Translate the inner circle by [dx dy] or dx,dy. The
            % displacement is incremental and expressed in global axes.
            d = obj.vector2(varargin{:});
            obj.rebuild(obj.icc+d,obj.ips+d,obj.occ,obj.ops);
        end

        function obj = shiftOuter(obj,varargin)
            % SHIFTOUTER Translate the outer circle by [dx dy] or dx,dy while holding
            % the inner circle fixed.
            d = obj.vector2(varargin{:});
            obj.rebuild(obj.icc,obj.ips,obj.occ+d,obj.ops+d);
        end

        function obj = rotate(obj,varargin)
            % ROTATE Apply an incremental angle in radians to movingBoundary. Forward
            % the optional pivot to the selected method. This handle is modified in
            % place and may also be returned for chaining.
            if strcmp(obj.movingBoundary,'inner')
                obj.rotateInner(varargin{:});
            else
                obj.rotateOuter(varargin{:});
            end
        end

        function obj = shift(obj,varargin)
            % SHIFT Apply a global displacement vector or two scalar components to
            % movingBoundary. The same handle is returned.
            if strcmp(obj.movingBoundary,'inner')
                obj.shiftInner(varargin{:});
            else
                obj.shiftOuter(varargin{:});
            end
        end
    end

    methods (Access=private)

        function [p,r] = readCircle(obj,p,c)
            % READCIRCLE Return the CCW coordinates p and mean radius r about c. This
            % is the only step that permutes the supplied boundary rows.
            validateattributes(p,{'numeric'},{'real','finite','2d','ncols',2});
            if size(p,1)<3
                error('EMDLAB:Gap:Samples','Each circle needs at least three points.');
            end

            % Measure distances from the supplied center. Check each sample so a
            % single misplaced point cannot be hidden by averaging.
            p = double(p);
            v = p-c;
            radii = hypot(v(:,1),v(:,2));
            r = mean(radii);
            if ~isfinite(r) || r<=obj.gleps || any(abs(radii-r)>obj.gleps)
                error('EMDLAB:Gap:Circle','Check the circle center and the radial deviations.');
            end

            % Append the first angle plus one turn to test the closing interval.
            % Convert angular spacing to arc length for the gleps comparison. A gap of
            % pi or more leaves the center outside or on the polygon.
            [a,id] = sort(obj.angles(v));
            da = diff([a;a(1)+2*pi]);
            if any(da*r<=obj.gleps) || any(da>=pi)
                error('EMDLAB:Gap:Samples','Sample a full circle without duplicates or a repeated endpoint.');
            end
            p = p(id,:);
        end

        function checkClearance(obj,ci,co)
            % CHECKCLEARANCE Test the proposed centers before allocating the mesh.
            % Linear interpolation divides the narrowest ideal gap into Nlayer equal
            % clearances. Each must exceed the geometric tolerance.
            clearance = obj.rout-obj.rin-norm(ci-co);
            if ~isfinite(clearance) || clearance<=obj.Nlayer*obj.gleps
                error('EMDLAB:Gap:Clearance','Minimum clearance per layer must exceed gleps.');
            end
        end

        function rebuild(obj,ci,pii,co,po)
            % REBUILD Generate a candidate zone for centers ci, co and boundary arrays
            % pii, po. The temporary arrays use local node numbers.
            % Stage the complete mesh locally. A rejected motion leaves
            % the previous coordinates, mesh and diagnostics intact.
            obj.checkClearance(ci,co);
            n = obj.Nlayer;
            ni = obj.Nips;
            no = obj.Nops;
            nr = obj.nodesPerRing;

            % Reserve the first ni entries for inner nodes and the next no for outer
            % nodes. Internal rings follow in order of increasing radius. This layout
            % preserves boundary IDs when connectivity changes.
            nodes = zeros(ni+no+(n-1)*nr,2);
            a = (1:ni)';
            outer = ni+(1:no)';
            nodes(a,:) = pii;
            nodes(outer,:) = po;

            % Use a common angular grid referenced to the global x-axis. Exclude 2*pi
            % because the closing edge returns to the first point.
            if n>1
                t = (0:nr-1)'*(2*pi/nr);
                unit = [cos(t),sin(t)];
            end

            % One triangle is generated for every edge of each strip boundary.
            % Internal edges belong to two strips, so each internal ring contributes
            % 2*nr triangles. offset counts completed rows of cl.
            cl = zeros(ni+no+2*(n-1)*nr,3);
            offset = 0;

            % March outward. Ring a starts the strip and ring b ends it.
            for k = 1:n
                if k==n

                    % Reuse the supplied outer coordinates, including nonuniform
                    % spacing.
                    b = outer;
                else
                    % At fraction f through the gap, interpolate the center and radius
                    % together. At any fixed polar angle the resulting point lies a
                    % fraction f along the segment between corresponding circle
                    % points.
                    f = k/n;
                    c = ci+f*(co-ci);
                    r = obj.rin+f*(obj.rout-obj.rin);
                    b = ni+no+(k-1)*nr+(1:nr)';
                    nodes(b,:) = c+r*unit;
                end

                % Write this strip into its reserved rows. Reuse its outer nodes as
                % the inner boundary of the next strip to avoid duplicate interfaces.
                count = numel(a)+numel(b);
                cl(offset+(1:count),:) = obj.strip(nodes,a,b);
                offset = offset+count;
                a = b;
            end

            % The signed cross product of the two edges from vertex 1 is twice the
            % triangle area. A negative sign indicates reversed orientation.
            u = nodes(cl(:,2),:)-nodes(cl(:,1),:);
            v = nodes(cl(:,3),:)-nodes(cl(:,1),:);
            twiceArea = u(:,1).*v(:,2)-u(:,2).*v(:,1);

            % Normalize by all three squared edge lengths. This scale-independent
            % check detects near collapse and inverted triangles even when the ideal
            % circles have positive clearance.
            q = 2*sqrt(3)*twiceArea./sum(u.^2+v.^2+(u-v).^2,2);
            if any(~isfinite(q) | q<=64*eps)
                error('EMDLAB:Gap:Mesh', ...
                    'Invalid strip. Refine the circle sampling or reduce Nlayer to avoid crossing chords.');
            end

            % Construct the EMDLAB zone before committing the new state. Refresh the
            % angles in node order and record the worst element quality.
            mesh = emdlab_m2d_tmz(cl,nodes);
            obj.icc = ci;
            obj.occ = co;
            obj.ips = pii;
            obj.ops = po;
            obj.sortPoints();
            obj.minQuality = min(q);
            obj.m = mesh;
        end
    end

    methods (Static, Access=private)

        function cl = strip(nodes,a,b)
            % STRIP Return a (na+nb)-by-3 connectivity array. The column vectors a and
            % b index the inner and outer vertices in nodes. Both run CCW.
            % Sweep outward edge normals of two convex CCW polygons.
            % At each event advance one edge and connect it to the current
            % support vertex of the opposite polygon. Modular indices close
            % the seam without duplicating any point. Inner edges reverse.
            na = numel(a);
            nb = numel(b);

            % Store the start and end IDs of every edge. Shift the two rings
            % separately so each closing edge stays on its own ring.
            ids = [a;b];
            next = [circshift(a,-1);circshift(b,-1)];
            e = nodes(next,:)-nodes(ids,:);

            % For a CCW edge [dx dy], the outward normal is [dy -dx]. Sorting the
            % normal angles merges the two sequences of edge directions.
            phi = mod(atan2(-e(:,1),e(:,2)),2*pi);
            [~,order] = sort(phi);

            % Identify which ring advances at each angle. ia and ib are positions
            % within each ring. Subtract na to recover outer positions.
            in = order<=na;
            ia = order(in);
            ib = order(~in)-na;

            % A convex CCW ring advances one edge at a time in this sweep. Check the
            % wrap from the final edge back to the first as well.
            if any(mod(diff([ia;ia(1)]),na)~=1) || any(mod(diff([ib;ib(1)]),nb)~=1)
                error('EMDLAB:Gap:Convexity','Each sampled ring must be strictly convex and CCW.');
            end

            % Count advances strictly before each event by removing the current flag
            % from the cumulative sum. Wrap in zero-based arithmetic, then add one to
            % recover MATLAB indices. i and j select the current vertices.
            i = 1+mod(ia(1)-1+cumsum(in)-double(in),na);
            j = 1+mod(ib(1)-1+cumsum(~in)-double(~in),nb);

            % For an outer edge, use the current inner vertex as the third point. For
            % an inner edge reverse its direction so the air region remains on the
            % left, then connect to the current outer vertex.
            cl = [ids(order),next(order),a(i)];
            cl(in,:) = [next(ia),a(ia),b(j(in))];
        end

        function t = angles(v)
            % ANGLES Convert center-relative [x y] rows to a column of polar angles.
            % Wrapping individual angles preserves the input row order.
            t = mod(atan2(v(:,2),v(:,1)),2*pi);
        end

        function v = vector2(x,y)
            % VECTOR2 Return one double row [x y] from two finite scalars or a
            % two-element row or column. Used for centers, pivots and shifts.
            if nargin==2
                validateattributes(x,{'numeric'},{'real','finite','scalar'});
                validateattributes(y,{'numeric'},{'real','finite','scalar'});
                v = [double(x),double(y)];
            else
                validateattributes(x,{'numeric'},{'real','finite','vector','numel',2});
                v = reshape(double(x),1,2);
            end
        end

        function [c,p] = spin(c,p,alpha,varargin)
            % SPIN Rotate center c and point array p through alpha radians. Return
            % candidate coordinates without changing the object.
            validateattributes(alpha,{'numeric'},{'real','finite','scalar'});

            % An omitted pivot means rotation about the global origin.
            pivot = [0 0];
            if ~isempty(varargin)
                pivot = emdlab_mcs_circularAirGap.vector2(varargin{:});
            end
            alpha = double(alpha);

            % Coordinates are row vectors, so multiply on the right by the transpose
            % of the usual column-vector rotation matrix. Translate to the pivot first
            % and translate back after the rotation.
            R = [cos(alpha),sin(alpha);-sin(alpha),cos(alpha)];
            c = pivot+(c-pivot)*R;
            p = pivot+(p-pivot)*R;
        end
    end
end
