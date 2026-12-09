function [lower, upper, details] = fatigue_interval(lo, hi, bins, beta, Scorr, fat, parameters)
if nargin < 6
    fat = 45;
end
if nargin < 7, parameters=struct; end
assert(isequal(size(lo),size(hi)), 'Fatigue:IntervalShape', 'Endpoints must have identical sizes.');
validateattributes(lo, {'numeric'}, {'real','finite'}, mfilename, 'lo');
validateattributes(hi, {'numeric'}, {'real','finite'}, mfilename, 'hi');
assert(all(lo <= hi,'all'), 'Fatigue:ReversedInterval', 'Every lower coefficient endpoint must not exceed its upper endpoint.');
closest = max(lo,min(zeros(size(lo)),hi));
[lower, invalidClosest] = fatigue_damage(closest,bins,beta,Scorr,fat,parameters);
[left, invalidLeft] = fatigue_damage(lo,bins,beta,Scorr,fat,parameters);
[right, invalidRight] = fatigue_damage(hi,bins,beta,Scorr,fat,parameters);
upper = max(left,right);
details = struct('nearest_zero_coefficient',closest, ...
    'lower_endpoint_damage',left,'upper_endpoint_damage',right, ...
    'invalid_nearest_zero',invalidClosest, ...
    'invalid_endpoint',invalidLeft | invalidRight);
end
