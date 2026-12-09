function [fDesign, fy] = lt_material_strength(thickness, material)
thickness = thickness(:);
fDesign = zeros(size(thickness));
fy = zeros(size(thickness));
for i = 1:numel(thickness)
    index = find(thickness(i) <= material.ThicknessUpper_mm, 1, 'first');
    if isempty(index)
        error('LatticeTowerOptimization:MaterialThicknessOutOfRange', ...
            'No material strength is defined for t = %.3f mm.', thickness(i));
    end
    fDesign(i) = material.FDesign_MPa(index);
    fy(i) = material.Fy_MPa(index);
end
end
