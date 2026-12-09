function check = lt_check_element_batch(pLocal, section, length_mm, ...
    memberClass, cfg)
if size(pLocal, 1) ~= 12
    error('LatticeTowerOptimization:InvalidElementForceShape', ...
        'Element force input must contain 12 rows.');
end
if memberClass == 1
    effectiveLengthFactor = cfg.Design.EffectiveLengthFactorLeg;
    slendernessLimit = cfg.Design.LegSlendernessLimit;
else
    effectiveLengthFactor = cfg.Design.EffectiveLengthFactorBrace;
    slendernessLimit = cfg.Design.BraceSlendernessLimit;
end
axialForce = max(abs(pLocal([1, 7], :)), [], 1);
compressionForce = max([zeros(1, size(pLocal, 2)); ...
    pLocal(1, :); -pLocal(7, :)], [], 1);
moment2Ends = pLocal([5, 11], :);
moment3Ends = pLocal([6, 12], :);
bendingMoment = max(hypot(moment2Ends, moment3Ends), [], 1);
area = section.Area_mm2;
inertia = section.I_mm4;
modulus = section.W_mm3;
designStrength = section.FDesign_MPa;
yieldStrength = section.Fy_MPa;
stress = axialForce / area + bendingMoment / modulus;
strength = stress / designStrength;
effectiveLength = effectiveLengthFactor * length_mm;
lambda = effectiveLength / section.RadiusGyration_mm;
slenderness = lambda / slendernessLimit;
phi = lt_stability_phi(lambda, yieldStrength, cfg.Material.E, ...
    cfg.Design.ColumnCurve);
eulerLoad = pi^2 * cfg.Material.E * inertia / effectiveLength^2;
stability = zeros(1, size(pLocal, 2));
compression = compressionForce > 0;
overEuler = compressionForce >= eulerLoad;
stability(overEuler) = inf;
valid = compression & ~overEuler;
if any(valid)
    switch lower(char(cfg.Design.StabilityEquation))
        case 'legacy-paper'
            beta2 = equivalentMomentFactorBatch(moment2Ends(:, valid), ...
                compressionForce(valid), eulerLoad);
            beta3 = equivalentMomentFactorBatch(moment3Ends(:, valid), ...
                compressionForce(valid), eulerLoad);
            beta = beta2 .* beta3;
            denominator = max(1 - 0.88 * compressionForce(valid) ...
                / eulerLoad, cfg.Design.EulerDenominatorFloor);
            stability(valid) = compressionForce(valid) ...
                / (phi * area * designStrength) ...
                + beta .* bendingMoment(valid) ...
                ./ (modulus * designStrength .* denominator);
        case 'conservative-resultant'
            denominator = max(1 - compressionForce(valid) / eulerLoad, ...
                cfg.Design.EulerDenominatorFloor);
            stability(valid) = compressionForce(valid) ...
                / (phi * area * designStrength) ...
                + bendingMoment(valid) ...
                ./ (modulus * designStrength .* denominator);
        otherwise
            error('LatticeTowerOptimization:InvalidStabilityEquation', ...
                'Unsupported stability equation.');
    end
end
codeDoverTLimit = lt_round_tube_dover_t_limit(section, cfg);
doverTRatio = section.DoverT / codeDoverTLimit;
doverTLibraryRatio = section.DoverT / cfg.Section.MaxDoverT;
check.Strength = strength;
check.Stability = stability;
check.Slenderness = slenderness;
check.DoverTRatio = doverTRatio;
check.DoverTCodeLimit = codeDoverTLimit;
check.DoverTLibraryBoundRatio = doverTLibraryRatio;
check.AxialForce_N = axialForce;
check.CompressionForce_N = compressionForce;
check.BendingMoment_Nmm = bendingMoment;
check.Stress_MPa = stress;
check.Lambda = lambda;
check.Phi = phi;
check.NEuler_N = eulerLoad;
end
function beta = equivalentMomentFactorBatch(momentEnds, compression, ...
    eulerLoad)
absoluteMoments = abs(momentEnds);
maximumMoment = max(absoluteMoments, [], 1);
minimumMoment = min(absoluteMoments, [], 1);
direction = sign(momentEnds(1, :) .* momentEnds(2, :));
nearZeroEnd = any(absoluteMoments <= 1e-12, 1);
direction(nearZeroEnd) = 1;
momentRatio = zeros(size(maximumMoment));
nonzero = maximumMoment > 1e-12;
momentRatio(nonzero) = minimumMoment(nonzero) ...
    ./ maximumMoment(nonzero) .* direction(nonzero);
rootRatio = sqrt(max(compression / eulerLoad, 0));
beta = 1 - 0.35 * rootRatio + 0.35 * rootRatio .* momentRatio;
beta(~nonzero) = 1;
beta = max(beta, 0);
end
