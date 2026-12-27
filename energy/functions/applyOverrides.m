function prm = applyOverrides(prm, stepName)
%APPLYOVERRIDES Replace default parameters of a step with values set by a driver script.
%
%   prm = applyOverrides(prm, stepName)
%
%   Every step collects its parameters in the struct prm and then calls this
%   function. Without a driver nothing changes. runRobustness.m reruns the
%   steps under alternative choices without editing them: it stores, e.g.,
%       ov.step2 = struct('productSelection', 'window');
%       ov.step3 = struct('q', 1);
%       setappdata(groot, 'energyOverrides', ov)
%   and each step replaces the fields listed for it. A field that the step
%   does not define is an error, so a misspelt parameter cannot be silently
%   ignored. Each override is printed, so that the log shows which run is
%   not the default one.
%
%   Inputs : prm struct of default parameters; stepName e.g. 'step2'
%   Output : prm with the overrides applied

    if ~isappdata(groot, 'energyOverrides')
        return;
    end
    ov = getappdata(groot, 'energyOverrides');
    if ~isfield(ov, stepName)
        return;
    end
    fields = fieldnames(ov.(stepName));
    for k = 1:numel(fields)
        f = fields{k};
        if ~isfield(prm, f)
            error('applyOverrides:unknown', '%s has no parameter "%s".', stepName, f);
        end
        prm.(f) = ov.(stepName).(f);
        fprintf('[override] %s.%s = %s\n', stepName, f, strtrim(evalc('disp(prm.(f))')));
    end
end
