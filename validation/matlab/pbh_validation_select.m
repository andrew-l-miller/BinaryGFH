function pbh_validation_select(out,coinname)
% Validation-only wrapper for MATLAB Compiler. No changes to the selector.
% Usage: pbh_validation_select('/path/to/validation/workdir','COIN_....mat')
% Both arguments are strings when invoked via MATLAB Runtime.
out = char(out);
coinname = char(coinname);
coin_dir = fullfile(out,'matlab_coin');
files = dir(fullfile(coin_dir,'COIN_*.mat'));
assert(numel(files)==1 && strcmp(files(1).name,coinname), ...
       'Expected exactly the specified original MATLAB coincidence file');

% Make an independent v7 copy for SciPy, leaving the original untouched.
C = load(fullfile(coin_dir,coinname));
save(fullfile(coin_dir,'comparison_v7.mat'),'-struct','C','-v7');
clear C

% Call the real production selector for both validation thresholds.
for thr = [5 1]
    source_dir = fullfile(out,sprintf('matlab_sources_CR%d',thr));
    if ~isfolder(source_dir), mkdir(source_dir); end
    result = fullfile(source_dir,sprintf('O4a_SUMMARY_fu_cands_CRthr_%d.mat',thr));
    comparison = fullfile(source_dir,sprintf('comparison_CR%d.mat',thr));
    if isfile(result)
        S = load(result);
        fields = {'sours_L','sours_H','L_cand_to_fu','H_cand_to_fu','keep_veto'};
        for j=1:numel(fields)
            if ~isfield(S,fields{j})
                assert(isempty(S.tL_to_fu) && isempty(S.tH_to_fu), ...
                       'Incomplete nonempty selection result');
                S.(fields{j})=[];
            end
        end
    else
        [sours_L,sours_H,L_cand_to_fu,H_cand_to_fu,keep_veto] = ...
            pbh_search_get_sig_coin_cands_v2(coin_dir,source_dir,0.01,thr,0,0);
        S = load(result);
        S.sours_L=sours_L; S.sours_H=sours_H;
        S.L_cand_to_fu=L_cand_to_fu; S.H_cand_to_fu=H_cand_to_fu; S.keep_veto=keep_veto;
    end
    save(comparison,'-struct','S','-v7');
end
end
