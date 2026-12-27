function testOverrides()
%TESTOVERRIDES Parameter overrides and redirection of the results folder used by runRobustness.
%   Without settings nothing changes; a listed field is replaced; an unknown
%   field is an error; the results folder follows energyResultsDir. The
%   settings are removed at the end, also if an assertion fails.
    cleanup = onCleanup(@() clearSettings());
    clearSettings();
    prm = struct('q', 5, 'mode', 'cover');
    assert(isequal(applyOverrides(prm, 'step3'), prm), 'changed without overrides');
    setappdata(groot, 'energyOverrides', struct('step3', struct('q', 1)));
    out = evalc('p3 = applyOverrides(prm, ''step3'');');
    assert(p3.q == 1 && strcmp(p3.mode, 'cover'), 'override not applied');
    assert(contains(out, 'step3.q'), 'override not printed');
    assert(isequal(applyOverrides(prm, 'step2'), prm), 'override applied to the wrong step');
    setappdata(groot, 'energyOverrides', struct('step3', struct('qq', 1)));
    failed = false;
    try
        applyOverrides(prm, 'step3');
    catch err
        failed = strcmp(err.identifier, 'applyOverrides:unknown');
    end
    assert(failed, 'unknown parameter not rejected');
    tmp = tempname;
    setappdata(groot, 'energyResultsDir', tmp);
    [resDir, ~, tabDir] = projectFolders('C:/unused');
    assert(strcmp(resDir, tmp) && exist(tabDir, 'dir') == 7, 'results folder not redirected');
    rmdir(tmp, 's');
end

function clearSettings()
    if isappdata(groot, 'energyOverrides'),  rmappdata(groot, 'energyOverrides');  end
    if isappdata(groot, 'energyResultsDir'), rmappdata(groot, 'energyResultsDir'); end
end
