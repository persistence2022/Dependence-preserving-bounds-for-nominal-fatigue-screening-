function release = lt_legacy_releases(typeCode, topology)
nElement = numel(typeCode);
release = false(nElement, 12);
web = find(abs(typeCode - 0.1) < 1e-8);
cross = find(abs(typeCode - 0.2) < 1e-8);
topCross = find(abs(typeCode - 0.22) < 1e-8);
switch topology
    case 1
        release(cross, 7 + 4) = true;
        release(cross(1:2:end), 7 + 3) = true;
        members = [topCross; web];
        release(members, 5) = true;
        release(members, 7 + 3) = true;
        release(members, 7 + 4) = true;
    case 2
        release(web, 7 + 4) = true;
        release(web(1:4:end), 7 + 3) = true;
        for first = 1:4:numel(web)
            local = first:min(first + 3, numel(web));
            if numel(local) >= 3
                members = web(local([2, 3]));
                release(members, 5) = true;
                release(members, 7 + 3) = true;
                release(members, 7 + 4) = true;
            end
        end
        release(topCross, 5) = true;
        release(topCross, 7 + 3) = true;
        release(topCross, 7 + 4) = true;
    case 3
        release(web, 7 + 4) = true;
        release(web(1:4:end), 7 + 3) = true;
        for first = 1:4:numel(web)
            local = first:min(first + 3, numel(web));
            if numel(local) >= 3
                members = web(local([2, 3]));
                release(members, 5) = true;
                release(members, 7 + 3) = true;
                release(members, 7 + 4) = true;
            end
        end
        release(cross, 5) = true;
        release(cross, 7 + 3) = true;
        release(cross, 7 + 4) = true;
    case 4
        release(cross, 7 + 4) = true;
        release(cross(1:2:end), 7 + 3) = true;
        release(web, 5) = true;
        release(web, 7 + 3) = true;
        release(web, 7 + 4) = true;
    case {5, 6}
        members = [cross; web];
        release(members, 5) = true;
        release(members, 7 + 3) = true;
        release(members, 7 + 4) = true;
    otherwise
        error('LatticeTowerOptimization:InvalidTopology', ...
            'Unsupported topology index %d.', topology);
end
end
