function emdlab_assembleSlidingTL3(m)
% EMDLAB | Assemble a full TL3 mesh with independent sliding rings.
%
% Call once after adding all zones and before creating the solver or any
% global node/edge selections. Repeat after any mesh topology change.
%   ag = m.aux_addCircularAirGapSlidingInterface('ag',0,0,ri,ro,4,'inner');
%   emdlab_assembleSlidingTL3(m);
%   s = emdlab_solvers_mt2d_tl3_ihnlwm_sliding(m);
%
% Rebuild from local zone data even if a cached global mesh already exists.
% This leaves the installed database class unchanged. Its ggmesh method
% returns immediately while isGlobalMeshGenerated remains true.

    if ~isa(m,'emdlab_m2d_tmdb') || ~m.isTL3
        error('Expected an EMDLAB TL3 triangular mesh database.');
    end
    keys = fieldnames(m.imzs);
    keys = keys(cellfun(@(k) isa(m.imzs.(k), ...
        'emdlab_mcs_circularAirGapSliding'),keys));
    if isempty(keys), error('Add a circular sliding interface first.'); end
    names = fieldnames(m.mzs);
    zones = cellfun(@(k) m.mzs.(k),names,'UniformOutput',false);
    nn = cellfun(@(z) z.Nn,zones);
    ne = cellfun(@(z) z.Ne,zones);
    off = [0;cumsum(nn(:))];
    eoff = [0;cumsum(ne(:))];
    p = zeros(off(end),2);
    keepSeparate = false(off(end),1);
    rings = cell(numel(keys),2);

    % Match actual zone handles, independent of the chosen base name.
    for k = 1:numel(keys)
        gap = m.imzs.(keys{k});
        sides = {gap.m1,gap.m2};
        ids = {gap.slide1,gap.slide2};
        for j = 1:2
            z = sides{j};
            iz = find(cellfun(@(q) q==z,zones));
            if numel(iz)~=1
                error('Gap %s side %d must be registered once using its original mesh handle.',keys{k},j);
            end
            local = ids{j}(:);
            if numel(local)~=gap.Nslide || numel(unique(local))~=gap.Nslide || ...
                    any(~isfinite(local) | local<1 | local>z.Nn | local~=fix(local))
                error('Invalid local sliding indices in gap %s side %d.',keys{k},j);
            end
            rows = off(iz)+local;
            if any(keepSeparate(rows)), error('A local ring is registered twice.'); end
            keepSeparate(rows) = true;
            rings{k,j} = rows;
        end
    end

    for i = 1:numel(zones)
        z = zones{i};
        if size(z.cl,2)~=3, error('Zone %s must contain TL3 triangles.',names{i}); end
        p(off(i)+1:off(i+1),:) = z.nodes;
    end
    % Ordinary rotor and stator junctions still share their physical nodes.
    ordinary = ~keepSeparate;
    [nodes,~,map] = uniquetol(p(ordinary,:),m.gleps,'ByRows',true);
    globalID = zeros(size(ordinary));
    globalID(ordinary) = map;
    globalID(keepSeparate) = size(nodes,1)+(1:nnz(keepSeparate)).';
    nodes = [nodes;p(keepSeparate,:)];
    cl = zeros(eoff(end),3);
    elements = zeros(eoff(end),4);
    for i = 1:numel(zones)
        z = zones{i};
        rows = eoff(i)+1:eoff(i+1);
        cl(rows,:) = reshape(globalID(off(i)+z.cl),[],3);
        elements(rows,4) = i;
    end
    if any(any(diff(sort(cl,2),1,2)==0))
        error('Global node merging collapsed a triangle. Check mesh resolution and tolerance.');
    end

    % Invalidate cached FEM operators before replacing connectivity.
    m.makeFalse_isGlobalMeshGenerated();
    m.nodes = nodes;
    m.cl = cl;
    m.elements = elements;
    for i = 1:numel(zones)
        z = zones{i};
        z.zi = i;
        z.l2g = globalID(off(i)+1:off(i+1));
        z.props.cl = cl(eoff(i)+1:eoff(i+1),:);
    end
    m.setdata();
    m.evalezi();
    % The two rings have one-sided neighbors, but neither is an external
    % boundary. Exclude exactly their cyclic edges from both free-edge lists.
    be = find(m.bedges);
    edgePairs = sort(m.edges(be,1:2),2);
    for k = 1:numel(keys)
        gap = m.imzs.(keys{k});
        [a,b] = gap.getInterfaceGlobalIDs();
        if ~isequal(a(:),globalID(rings{k,1})) || ~isequal(b(:),globalID(rings{k,2}))
            error('Inconsistent local-to-global numbering for %s.',keys{k});
        end
        for ring = {a,b}
            v = ring{1}(:);
            [found,loc] = ismember(sort([v,circshift(v,-1)],2),edgePairs,'rows');
            if ~all(found), error('Missing contact edge in gap %s.',keys{k}); end
            m.bedges(be(loc)) = false;
        end
        fprintf('Gap %s: %d nodes per side, %d distinct global IDs, %d shared.\n', ...
            keys{k},gap.Nslide,numel(unique([a(:);b(:)])),numel(intersect(a,b)));
    end
    m.edgeNamedSelections.none = find(m.bedges);
    if any(ismember(reshape(m.edges(m.bedges,1:2),[],1),globalID(keepSeparate)))
        error('An exposed edge still touches a sliding ring. Check local connectivity.');
    end
    m.isGlobalMeshGenerated = true;
end
