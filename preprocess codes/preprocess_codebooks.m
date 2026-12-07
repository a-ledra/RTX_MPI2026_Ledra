%{
preprocess_codebooks.m

Preprocessing for fading: build a lookup table of the most accurate
codebooks for every SNR and every fading condition, so a receiver that
has estimated the conditions (e.g. from known training words) can switch
to the right codebooks with pick_codebooks.m.

Offline, for every SNR in snrList:
  1. Faithful set (cached in faithful_cache/, so a rerun at the same SNR
     skips the slow AWGN runs).
  2. For every fading condition (TfadeGrid x TgapGrid):
     a. Per algorithm: pick as many disjoint codebooks as it can
        (select_multiple_codebooks) and score each one.
     b. Mixed pick: at every step try all six algorithms on the faithful
        rows that are left, keep the candidate with the best score,
        remove its rows, repeat until no algorithm can pick another
        codebook (or, with stopBelow = true, until the best is below pMin).
        The codebooks come out ordered best first.

Score of a codebook = fraction of its words decoded correctly under that
fading condition.  Same Markov-chain fading as fade_multi_codebooks.m
(T_fade = average fade length, T_gap = average time between fades), and
every candidate sees the same fading realizations, so scores are directly
comparable.  decoder = 'normal' (nearest Walsh score) or 'bias' (nearest
calibrated centre, as in fade_bias_decoder.m).  Ties count as errors.

It also reports which single algorithm gives the most usable codebooks
in each SNR range (rangeLo/rangeHi), per fading condition and overall.

Output: preprocess_lookup.mat with the struct array LUT(snr, condition):
  LUT(q,c).snr, .Tfade, .Tgap      the conditions
  LUT(q,c).codebooks               esize-by-K, best codebook first
  LUT(q,c).methods, .scores, .mindist
  LUT(q,c).perAlg                  table: codebooks and score per algorithm

Needs select_multiple_codebooks.m, select_codebook.m and the six
select_*.m files on the path (same folder is easiest).
%}

clear all

%% Inputs
snrList = [-9 -6 -3 0 1.5 3 4 5 8 10 12 15 20 Inf];   % SNRs to test (dB); Inf = no noise
rangeLo = [-Inf 0 3 5 15];       % SNR ranges to report (dB): [lo, hi)
rangeHi = [-3   3 5 15 Inf];     % first range includes -3, last includes Inf
TfadeGrid = [0.002 0.02 0.2];    % Fade lengths to tabulate (s)
TgapGrid  = [0.02 0.2 2];        % Times between fades to tabulate (s)
decoder = 'normal';              % 'normal' or 'bias'
pMin = 0.5;                      % "Usable" codebook: score >= pMin
stopBelow = false;               % true: mixed pick stops at the first codebook below pMin

%% Parameters (same as fade_multi_codebooks.m)
n = 512;          % Size of Hadamard matrix
omegaw = 10;      % Word transmission rate
fmax = 512;       % Analog bandwidth (Hz)
maxrun = 50;      % Noisy runs for the faithful set
w = 4;            % Word length (bits)
esize = 2^w;      % Codebook size
faderun = 300;    % Fading test runs per condition
calrun = 200;     % Calibration runs per condition (bias decoder only)
Tchip = 1/(n*omegaw);
algs = {'greedy_first','greedy_last','maxgap_backward', ...
        'maxgap_forward','greedy_rows','quantile_rows'};

rng(1);
h = n*fwht(eye(n));
staypr = @(T) 1 - Tchip./T;

%% Fading conditions and their patterns (drawn once, shared by everything)
[TF,TG] = ndgrid(TfadeGrid,TgapGrid);
conds = [TF(:) TG(:)];            % one row per condition: [Tfade Tgap]
nc = size(conds,1);
S = cell(nc,1);
Scal = cell(nc,1);
for c = 1:nc
    S{c} = drawpatterns(esize,n,staypr(conds(c,2)),staypr(conds(c,1)),faderun);
    if strcmpi(decoder,'bias')
        Scal{c} = drawpatterns(esize,n,staypr(conds(c,2)),staypr(conds(c,1)),calrun);
    end
end

%% Main loop
if ~isfolder('faithful_cache'), mkdir('faithful_cache'); end
nsnr = numel(snrList);
LUT = struct('snr',{},'Tfade',{},'Tgap',{},'codebooks',{},'methods',{}, ...
             'scores',{},'mindist',{},'perAlg',{});
usable = zeros(nsnr,nc);          % usable codebooks in the mixed pick
bestAlg = strings(nsnr,nc);       % best single algorithm per condition

for q = 1:nsnr
    snr = snrList(q);
    tag = snrtag(snr);

    % 1. Faithful set (cached)
    cfile = fullfile('faithful_cache',sprintf('faithful_n%d_w%g_f%g_runs%d_snr_%s.mat', ...
        n,omegaw,fmax,maxrun,tag));
    if isfile(cfile)
        load(cfile,'feasible');
    elseif snr == -Inf
        feasible = zeros(0,1);
    else
        runs = maxrun;
        if ~isfinite(snr), runs = 1; end
        ok = true(1,n);
        for run = 1:runs
            ok = ok & getfaithful(h,omegaw,fmax,snr);
        end
        feasible = find(ok)';
        save(cfile,'feasible');
    end
    fprintf('\n===== SNR = %g dB: %d of %d faithful rows =====\n',snr,length(feasible),n);

    % Codebooks each algorithm picks on its own do not depend on fading.
    algCbs = cell(numel(algs),1);
    for a = 1:numel(algs)
        algCbs{a} = zeros(esize,0);
        if length(feasible) >= esize
            algCbs{a} = sort(select_multiple_codebooks(feasible,esize,Inf,algs{a}),1);
        end
    end

    for c = 1:nc
        scorefun = @(rows) fadescore(h,rows,S{c},Scal{c},decoder);

        % 2a. Each algorithm on its own
        perAlg = table('Size',[numel(algs) 4], ...
            'VariableTypes',{'string','double','double','double'}, ...
            'VariableNames',{'Algorithm','Codebooks','Usable','MeanScore'});
        for a = 1:numel(algs)
            K = size(algCbs{a},2);
            sc = zeros(1,K);
            for k = 1:K
                sc(k) = scorefun(algCbs{a}(:,k));
            end
            perAlg(a,:) = {algs{a},K,sum(sc >= pMin),mean([sc NaN(1,K==0)])};
        end

        % 2b. Mixed pick: best candidate across algorithms at every step
        remaining = sort(feasible(:));
        codebooks = zeros(esize,0);
        methods = {};
        scores = [];
        while length(remaining) >= esize
            best = -Inf; bestcb = []; bestalg = '';
            for a = 1:numel(algs)
                cb = select_codebook(remaining,esize,algs{a});
                if any(isnan(cb)) || numel(unique(cb)) < esize
                    continue;   % this algorithm cannot pick another full codebook
                end
                cb = sort(cb(:));
                sc = scorefun(cb);
                if sc > best
                    best = sc; bestcb = cb; bestalg = algs{a};
                end
            end
            if isempty(bestcb) || (stopBelow && best < pMin)
                break;
            end
            codebooks(:,end+1) = bestcb; %#ok<SAGROW>
            methods{end+1} = bestalg; %#ok<SAGROW>
            scores(end+1) = best; %#ok<SAGROW>
            remaining = setdiff(remaining,bestcb);
        end
        mindist = zeros(1,0);
        if ~isempty(codebooks)
            mindist = min(diff(codebooks),[],1);
        end

        LUT(q,c) = struct('snr',snr,'Tfade',conds(c,1),'Tgap',conds(c,2), ...
            'codebooks',codebooks,'methods',{methods},'scores',scores, ...
            'mindist',mindist,'perAlg',perAlg);
        usable(q,c) = sum(scores >= pMin);

        % Best single algorithm here: most usable codebooks, then mean score.
        [~,ib] = max(perAlg.Usable + 1e-3*fillmissing(perAlg.MeanScore,'constant',0));
        bestAlg(q,c) = perAlg.Algorithm(ib);
        fprintf('T_fade = %g s, T_gap = %g s: mixed %d codebooks (%d usable); best single algorithm %s (%d usable)\n', ...
            conds(c,1),conds(c,2),numel(scores),usable(q,c),bestAlg(q,c),perAlg.Usable(ib));
    end
end

save('preprocess_lookup.mat','LUT','bestAlg','usable','snrList','conds','decoder','pMin', ...
    'faderun','Tchip','n','omegaw','fmax','maxrun','esize');

%% Summary: usable codebooks for every SNR and fading condition
rowNames = compose('%g dB',snrList(:));
colNames = compose('Tf=%gms,Tg=%gms',1000*conds(:,1),1000*conds(:,2));
fprintf('\nUsable codebooks (score >= %g, %s decoder), mixed pick:\n',pMin,decoder);
disp(array2table(usable,'RowNames',rowNames,'VariableNames',colNames));
fprintf('Best single algorithm:\n');
disp(array2table(bestAlg,'RowNames',rowNames,'VariableNames',colNames));

figure('Color','w');
tiledlayout(1,nsnr,'TileSpacing','compact');
for q = 1:nsnr
    nexttile;
    imagesc(1:numel(TgapGrid),1:numel(TfadeGrid),reshape(usable(q,:),numel(TfadeGrid),[]));
    clim([0 max(usable,[],'all')]);
    xticks(1:numel(TgapGrid)); xticklabels(compose('%g',1000*TgapGrid));
    yticks(1:numel(TfadeGrid)); yticklabels(compose('%g',1000*TfadeGrid));
    xlabel('T_{gap} (ms)'); ylabel('T_{fade} (ms)');
    title(sprintf('r = %g dB',snrList(q)),'FontWeight','normal');
end
cb = colorbar; cb.Layout.Tile = 'east';
cb.Label.String = sprintf('Usable codebooks (score \\geq %g)',pMin);

%% Which algorithm works best in each SNR range
% For each range, add up every algorithm's usable codebooks over the SNRs
% that fall in it (ties broken by mean score), per fading condition and
% over all conditions together.
nr = numel(rangeLo);
na = numel(algs);
rangeNames = strings(nr,1);
rangeBest = strings(nr,nc+1);          % last column: all conditions together
rangeUsable = zeros(nr,na);            % mean usable codebooks per SNR, all conditions
for r = 1:nr
    rangeNames(r) = sprintf('%g to %g dB',rangeLo(r),rangeHi(r));
    inR = snrList >= rangeLo(r) & (snrList < rangeHi(r) | r == 1 & snrList <= rangeHi(r) | r == nr);
    qs = find(inR);
    if isempty(qs)
        rangeBest(r,:) = "(no SNR tested)";
        continue;
    end
    tot = zeros(na,nc); msc = zeros(na,nc);
    for c = 1:nc
        for q = qs
            tot(:,c) = tot(:,c) + LUT(q,c).perAlg.Usable;
            msc(:,c) = msc(:,c) + fillmissing(LUT(q,c).perAlg.MeanScore,'constant',0);
        end
        [~,ib] = max(tot(:,c) + 1e-3*msc(:,c));
        rangeBest(r,c) = algs{ib};
    end
    [~,ib] = max(sum(tot,2) + 1e-3*sum(msc,2));
    rangeBest(r,end) = algs{ib};
    rangeUsable(r,:) = sum(tot,2).'/(numel(qs)*nc);
end
fprintf('\nBest single algorithm per SNR range (most usable codebooks):\n');
disp(array2table(rangeBest,'RowNames',rangeNames, ...
    'VariableNames',[colNames; {'AllConditions'}]));
save('preprocess_lookup.mat','rangeLo','rangeHi','rangeBest','rangeUsable','-append');

figure('Color','w');
bar(categorical(rangeNames,rangeNames),rangeUsable);
legend(strrep(algs,'_','\_'),'Location','eastoutside','Box','off');
ylabel(sprintf('Usable codebooks (score \\geq %g), mean per SNR and condition',pMin));
xlabel('SNR range');
title(sprintf('Which algorithm gives the most usable codebooks (%s decoder)',decoder), ...
    'FontWeight','normal');
grid on;

%%
function S = drawpatterns(esize,n,pc,pe,R)
% R fading runs for esize words sent back to back.  S(i,j,r) = -1 if the
% fade flips the sign relation between chips j and j+1 of word i.

S = zeros(esize,n-1,R,'int8');
for r = 1:R
    flip = reshape(fadingpattern(esize*n,pc,pe),n,esize).';
    sgn = int8(1-2*flip);
    S(:,:,r) = sgn(:,1:end-1).*sgn(:,2:end);
end

end

function p = fadescore(h,rows,S,Scal,decoder)
% Fraction of the words of codebook ROWS decoded correctly under the
% fading runs in S (esize-by-(n-1)-by-R).  Ties count as errors.
% Scal: separate calibration runs, used only by the bias decoder.

esize = length(rows);
R = size(S,3);
H = int8(h(rows,:));
HH = H(:,1:end-1).*H(:,2:end);           % +1 same sign, -1 sign change
outw = reshape(sum(HH.*S == -1, 2),esize,R);     % received Walsh scores
if strcmpi(decoder,'bias')
    Rc = size(Scal,3);
    target = mean(reshape(sum(HH.*Scal == -1, 2),esize,Rc),2);   % centres
else
    target = rows(:) - 1;                % sent Walsh scores
end
outw = double(outw);
D = abs(target - reshape(outw,1,esize,R));       % D(a,b,r): codeword a to received b
dmin = min(D,[],1);
unique1 = sum(D == dmin,1) == 1;
own = reshape(abs(target - outw),1,esize,R);     % distance to the word actually sent
p = mean(unique1 & (own == dmin),'all');

end

function t = snrtag(snr)
if isinf(snr)
    if snr > 0, t = 'inf'; else, t = 'neginf'; end
else
    t = strrep(sprintf('%g',snr),'-','m');
end
end

function flip = fadingpattern(nchips,pc,pe)
% Error pattern of simulate_fading (daefadeplot.mlx): flip(j) = 1 if chip
% j is flipped.

flip = zeros(1,nchips);
pos = runlength(pc);
while pos < nchips
    len = 1 + runlength(pe);
    flip(pos+1:min(pos+len,nchips)) = 1;
    pos = pos + len + 1 + runlength(pc);
end

end

function k = runlength(p)
if p >= 1
    k = Inf;
else
    k = floor(log(rand)/log(p));
end
end

function f = bestmatch(i,h,n,omegaw,fmax,snr)
% Index of the closest encoding to received row i, or 0 if not unique.

fs_sym = n*omegaw;
fs_analog = fs_sym;
x = h(i,:);
x_rec = dae_DAD(x,fs_analog,fs_sym,n,fmax,snr);
d = sum(h ~= x_rec, 2);
f = find(d == min(d));
if length(f)~=1
    f = 0;
end

end

function x_rec = dae_DAD(x,fs_analog,fs_sym,n,fmax,snr)
% Digital-analog-digital: bandlimit, add noise, sample, hard decision.
% David A. Edwards and Copilot.

analog = resample(x,fs_analog,fs_sym);
Wn = fmax/(fs_analog/2);
if Wn < 1
    [b,a] = butter(6, Wn);
    analog = filtfilt(b,a,double(analog));
end
if isfinite(snr)
    analog = awgn(analog, snr, 'measured', 'db');
end
L = round(fs_analog / fs_sym);
recovered_samples = analog(1:L:end);
x_rec = sign(recovered_samples);
x_rec(x_rec==0) = 1;

end

function faithful = getfaithful(h,omegaw,fmax,snr)
% Faithful set of Walsh rows at this SNR (one noisy run).

n = size(h,2);
bestvec = zeros(1,n);
for i = 1:n
    bestvec(i) = bestmatch(i,h,n,omegaw,fmax,snr);
end
faithful = (bestvec == (1:length(bestvec)));

end
