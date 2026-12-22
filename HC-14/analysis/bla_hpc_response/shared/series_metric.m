function row = series_metric(metric, value, observations, unit, reason, low, high)
% Return one standard session metric, retaining an explicit reason when unavailable.
if nargin < 5, reason = ""; end
if nargin < 7, low = NaN; high = NaN; end
row = table(string(metric),value,observations,string(unit),string(reason),low,high, ...
    'VariableNames',{'metric','estimate','observations','unit','reason','ci_low','ci_high'});
end
