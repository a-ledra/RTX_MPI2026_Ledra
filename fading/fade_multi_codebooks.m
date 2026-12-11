%{
fade_multi_codebooks.m

How fading affects the codebooks picked by main_multi_select.m.

Finds the faithful set, picks as many disjoint codebooks from it as
select_multiple_codebooks allows, then sends every codebook through the
Markov-chain fading from daefadeplot.mlx (Dr. Edwards' two-state model):
  pc: probability a correct chip is followed by a correct chip
  pe: probability a flipped chip is followed by a flipped chip
Lower pc means bursts start more often; higher pe means longer bursts.

The fading is set in TIME, swept over orders of magnitude:
  Tfade: average length of one fade (s)      pe = 1 - Tchip/Tfade
  Tgap:  average time between two fades (s)  pc = 1 - Tchip/Tgap
where Tchip = 1/(n*omegaw) is one chip (0.2 ms for n = 512, omegaw = 10)
and one word lasts n*Tchip = 1/omegaw (0.1 s).  The 16 words of a
codebook are sent back to back, so one run lasts 16 words (1.6 s).

Received words are decoded to the nearest codeword in the SAME codebook
by Walsh score (number of sign changes); a tie counts as an error.
Every codebook sees the same fading realizations, so differences between
codebooks are not run-to-run noise.

Figures (saved to figures/):
  fade_multi_tfade.pdf  fraction correct vs. fade length Tfade
                        (Tgap = TgapFixed), one line per codebook
  fade_multi_tgap.pdf   fraction correct vs. time between fades Tgap
                        (Tfade = TfadeFixed), one line per codebook

Needs select_multiple_codebooks.m, select_codebook.m and the six
select_*.m files on the path (same folder is easiest).

%}

clear all

%% Choose the algorithm(s) and how many codebooks here
method = 'maxgap_forward';   % or a cell array, one name per codebook
nCodebooks = Inf;            % Inf = as many as the faithful set allows

%% Parameters
n = 512;          % Size of Hadamard matrix
omegaw = 10;      % Word transmission rate
fmax = 512;       % Desired analog bandwidth (Hz): also called omegaa
snr = -3;         % Signal-to-noise ratio (dB); Inf means no noise
maxrun = 50;      % Number of noisy runs (use 1 if snr = Inf)
w = 4;            % Word length (bits)
esize = 2^w;      % Size of codebook

faderun = 500;            % Fading runs per point
Tchip = 1/(n*omegaw);     % Length of one chip (s)
Tword = n*Tchip;          % Length of one word (s)
TfadeFixed = 0.02;        % Fade length for the Tgap sweep and the table (s)
TgapFixed = 0.02;         % Time between fades for the Tfade sweep and the table (s)
TList = logspace(log10(Tchip),1,26); % Times to sweep: one chip up to 10 s

rng(1);

%% Find the faithful set
h = n*fwht(eye(n));
if ~isfinite(snr)
    maxrun = 1;
end

faithmat = cell(maxrun,1);
for run = 1:maxrun
    faithmat{run,1} = getfaithful(h,omegaw,fmax,snr);
end
onemat = vertcat(faithmat{:});
feasible = find(all(onemat==1, 1))';
fprintf('Feasible set: %d of %d rows (omegaw=%d, fmax=%d, snr=%g, %d runs)\n', ...
    length(feasible),n,omegaw,fmax,snr,maxrun);

%% Pick the codebooks
[codebooks, remaining, methodsUsed] = ...
    select_multiple_codebooks(feasible, esize, nCodebooks, method);
K = size(codebooks,2);
if K == 0
    error('No codebook could be picked: only %d faithful rows.', length(feasible));
end
codebooks = sort(codebooks,1);
mindist = min(diff(codebooks),[],1);
names = cellstr(compose('CB%d', 1:K));

%% Fading
% Convert a time (s) to the Markov-chain probability of staying in a state.
staypr = @(T) 1 - Tchip./T;

pTable = hitrate(h,codebooks,staypr(TgapFixed),staypr(TfadeFixed),faderun);

nt = length(TList);
pVsTfade = NaN(nt,K);   % pVsTfade(t,k): Tfade = TList(t), Tgap = TgapFixed
pVsTgap = NaN(nt,K);    % pVsTgap(t,k):  Tgap = TList(t), Tfade = TfadeFixed
for t = 1:nt
    pVsTfade(t,:) = hitrate(h,codebooks,staypr(TgapFixed),staypr(TList(t)),faderun);
    pVsTgap(t,:) = hitrate(h,codebooks,staypr(TList(t)),staypr(TfadeFixed),faderun);
    fprintf('T = %.3g s done\n',TList(t));
end
save('fade_multi_codebooks.mat','codebooks','methodsUsed','mindist', ...
    'pTable','pVsTfade','pVsTgap','TList','TfadeFixed','TgapFixed', ...
    'Tchip','faderun','snr');

%% Report
summary = table(names(:), string(methodsUsed(:)), mindist(:), round(pTable(:),3), ...
    'VariableNames',{'Codebook','Method','MinDistance','FracCorrect'});
fprintf(['%d codebooks, %d faithful rows unused, %d fade runs, ' ...
    'Tfade = %g s, Tgap = %g s:\n'], ...
    K,length(remaining),faderun,TfadeFixed,TgapFixed);
disp(summary);

%% Plots
if ~isfolder('figures')
    mkdir('figures');
end
legendNames = compose('CB%d (d=%g)',(1:K)',mindist(:));
if isfinite(snr)
    snrText = sprintf('%g',snr);
else
    snrText = '\infty';
end

fig1 = figure('Units','inches','Position',[1 1 9 5.6],'Color','w');
semilogx(TList,pVsTfade,'LineWidth',2);
fadeaxes(gca,'Fade length T_{fade} (s)', ...
    sprintf('vs. fade length (T_{gap} = %g s), r = %s dB',TgapFixed,snrText), ...
    legendNames,Tchip,Tword);
exportgraphics(fig1,fullfile('figures','fade_multi_tfade.pdf'),'ContentType','vector');

fig2 = figure('Units','inches','Position',[1 1 9 5.6],'Color','w');
semilogx(TList,pVsTgap,'LineWidth',2);
fadeaxes(gca,'Time between fades T_{gap} (s)', ...
    sprintf('vs. time between fades (T_{fade} = %g s), r = %s dB',TfadeFixed,snrText), ...
    legendNames,Tchip,Tword);
exportgraphics(fig2,fullfile('figures','fade_multi_tgap.pdf'),'ContentType','vector');

%%
function fadeaxes(ax,xname,ttl,legendNames,Tchip,Tword)
% Shared styling for the two fading plots, with dotted lines at one chip
% and one word.

ax.FontSize = 18;
ax.Box = 'off';
ax.TickDir = 'out';
grid(ax,'on');
ylim(ax,[0 1.05]);
xline(ax,Tchip,':','1 chip','HandleVisibility','off');
xline(ax,Tword,':','1 word','HandleVisibility','off');
xlabel(ax,xname);
ylabel(ax,'Fraction decoded correctly');
title(ax,ttl,'FontWeight','normal');
legend(ax,legendNames,'Location','eastoutside','Box','off');

end

function p = hitrate(h,codebook,pc,pe,faderun)
% Fraction of codewords decoded correctly after fading, for every column
% (codebook) of codebook.  All columns see the same fading realizations.

[esize,ncol] = size(codebook);
n = size(h,2);
hits = zeros(1,ncol);
for frun = 1:faderun
    % One error pattern for the 16 words sent back to back.
    flip = reshape(fadingpattern(esize*n,pc,pe),n,esize).';
    for k = 1:ncol
        rows = codebook(:,k);
        faded = h(rows,:).*(1-2*flip);
        % Walsh score of the received words: the number of sign changes.
        outwalsh = sum(faded(:,1:end-1).*faded(:,2:end) == -1, 2);
        % D(a,b): distance from codeword a to received word b.
        D = abs((rows-1) - outwalsh.');
        % Correct only if the sent codeword is the unique nearest one.
        dmin = min(D,[],1);
        unique1 = sum(D == dmin,1) == 1;
        hits(k) = hits(k) + sum(unique1 & (diag(D).' == dmin));
    end
end
p = hits/(faderun*esize);

end

function flip = fadingpattern(nchips,pc,pe)
% Error pattern of simulate_fading (daefadeplot.mlx) for nchips chips in
% a row: flip(j) = 1 if chip j is flipped.  Same Markov chain, but drawn
% one run at a time instead of one chip at a time.

flip = zeros(1,nchips);
pos = runlength(pc);            % correct chips before the first error
while pos < nchips
    len = 1 + runlength(pe);    % length of this error burst
    flip(pos+1:min(pos+len,nchips)) = 1;
    % The chip that ends a burst is correct, then a new correct run.
    pos = pos + len + 1 + runlength(pc);
end

end

function k = runlength(p)
% Number of times in a row an event with probability p happens before it
% fails (geometric).  p = 1 never fails.

if p >= 1
    k = Inf;
else
    k = floor(log(rand)/log(p));
end

end

function f = bestmatch(i,h,n,omegaw,fmax,snr)
% Computes the index of the closest transmitted encoding to the received
% encoding i, or 0 if the minimum is not unique.

fs_sym = n*omegaw;  % symbol/sample rate (Hz)
fs_analog = fs_sym; % analog sampling frequency (Hz)

x = h(i,:);
x_rec = dae_DAD(x,fs_analog,fs_sym,n,fmax,snr);

% Find the encoding with minimum Hamming distance from x_rec.
d = sum(h ~= x_rec, 2);
f = find(d == min(d));
% To be faithful, the minimum must be unique.
if length(f)~=1
    f = 0;
end

end

function x_rec = dae_DAD(x,fs_analog,fs_sym,n,fmax,snr)
% Passes x through the digital-analog-digital process: bandlimit, add
% noise, sample, and make a hard decision.  Written by David A. Edwards
% and Copilot.

analog = resample(x,fs_analog,fs_sym);

% Enforce fmax with a 6th-order Butterworth lowpass.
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

% Decision device (hard decision to +-1)
x_rec = sign(recovered_samples);
x_rec(x_rec==0) = 1;

end

function faithful = getfaithful(h,omegaw,fmax,snr)
% Calculates the faithful set of Walsh matrix rows given a signal-noise
% ratio.

n = size(h,2);
bestvec = zeros(1,n);
for i = 1:n
    bestvec(i) = bestmatch(i,h,n,omegaw,fmax,snr);
end
faithful = (bestvec == (1:length(bestvec)));

end
