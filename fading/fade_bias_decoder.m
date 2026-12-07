%{
fade_bias_decoder.m

Normal vs. bias-corrected decoding under fading, for every codebook saved
by fade_multi_codebooks.m.  Run fade_multi_codebooks.m first.

Why: short fades add sign changes far more often than they remove them,
so a word's received Walsh score drifts UP and it gets decoded as the
next codeword above.  The normal decoder compares the received score with
each codeword's own score.  The bias-corrected decoder compares it with
where that codeword is EXPECTED to land after fading (its calibrated
centre), so the upward drift is taken out before choosing.

  Normal:          nearest to  rows - 1           (the sent Walsh score)
  Bias-corrected:  nearest to  centre(row)        (mean received score)

The centres are measured once per fade setting from calrun separate
calibration runs, the same way a receiver could learn them from known
training words.  The test runs are different random draws.  A tie counts
as an error in both decoders.

Figures (saved to figures/):
  bias_heatmaps.pdf   codebook x fade length, normal | bias-corrected
  bias_average.pdf    fraction correct averaged over codebooks, both
                      decoders, plus the measured upward drift

%}

clear all

%% Parameters
calrun = 200;         % Calibration runs per fade setting
faderun = 500;        % Test runs per fade setting
Tpick = 0.002;        % Fade length for the printed table (s)

load('fade_multi_codebooks.mat');   % codebooks, mindist, TList, Tchip, TgapFixed, snr
rng(2);

n = 512;                            % Same n as fade_multi_codebooks.m
h = n*fwht(eye(n));
[esize,K] = size(codebooks);
nt = length(TList);
staypr = @(T) 1 - Tchip./T;
pc = staypr(TgapFixed);

%% Run both decoders at every fade length
pPlain = NaN(nt,K);   % fraction correct, normal decoder
pBias = NaN(nt,K);    % fraction correct, bias-corrected decoder
drift = NaN(nt,K);    % mean upward drift of the received Walsh score
for t = 1:nt
    pe = staypr(TList(t));
    centres = calibrate(h,codebooks,pc,pe,calrun);
    [pPlain(t,:),pBias(t,:)] = hitrate2(h,codebooks,centres,pc,pe,faderun);
    drift(t,:) = mean(centres - (codebooks-1),1);
    fprintf('T = %.3g s done\n',TList(t));
end
save('fade_bias_decoder.mat','pPlain','pBias','drift','TList','codebooks','mindist');

%% Report at Tpick
[~,ip] = min(abs(TList-Tpick));
names = compose('CB%d',(1:K)');
disp(table(names,mindist(:),round(pPlain(ip,:)',3),round(pBias(ip,:)',3), ...
    round(drift(ip,:)',1),'VariableNames', ...
    {'Codebook','MinDistance','Normal','BiasCorrected','Drift'}));
fprintf('At T_fade = %.3g s: average %.3f (normal) -> %.3f (bias-corrected)\n', ...
    TList(ip),mean(pPlain(ip,:)),mean(pBias(ip,:)));

%% Figure 1: heat maps side by side
if ~isfolder('figures')
    mkdir('figures');
end
ticksT = [1e-3 1e-2 0.1 1 10];
ticksL = {'1 ms','10 ms','0.1 s','1 s','10 s'};
ylab = compose('CB%d (d=%d)',(1:K)',mindist(:));

fig1 = figure('Units','inches','Position',[1 1 13 5],'Color','w');
tl = tiledlayout(fig1,1,2,'TileSpacing','compact','Padding','compact');
data = {pPlain,pBias};
ttl = {'Normal decoder','Bias-corrected decoder'};
for k = 1:2
    ax = nexttile(tl);
    imagesc(ax,log10(TList),1:K,data{k}.');
    clim(ax,[0 1]);
    xticks(ax,log10(ticksT)); xticklabels(ax,ticksL);
    xline(ax,log10(0.1),'w--','1 word','LineWidth',1.5);
    yticks(ax,1:K); yticklabels(ax,ylab);
    ax.FontSize = 14;
    xlabel(ax,'Fade length T_{fade}');
    title(ax,ttl{k},'FontWeight','normal');
end
cb = colorbar; cb.Layout.Tile = 'east';
cb.Label.String = 'Fraction decoded correctly';
exportgraphics(fig1,fullfile('figures','bias_heatmaps.pdf'),'ContentType','vector');

%% Figure 2: average over codebooks, and the drift
fig2 = figure('Units','inches','Position',[1 1 9 5.6],'Color','w');
yyaxis left
semilogx(TList,mean(pPlain,2),'--','LineWidth',2); hold on;
semilogx(TList,mean(pBias,2),'-','LineWidth',2);
ylabel('Fraction correct (average of codebooks)');
ylim([0 1.05]);
yyaxis right
semilogx(TList,mean(drift,2),':','LineWidth',2);
ylabel('Mean upward drift of Walsh score');
hold off;
ax = gca; ax.FontSize = 16; grid on;
xticks(ticksT); xticklabels(ticksL);
xline(0.1,'k:','1 word','HandleVisibility','off');
xlabel('Fade length T_{fade}');
legend({'Normal','Bias-corrected','Drift'},'Location','east','Box','off');
title(sprintf('T_{gap} = %g s, r = %g dB',TgapFixed,snr),'FontWeight','normal');
exportgraphics(fig2,fullfile('figures','bias_average.pdf'),'ContentType','vector');

%%
function centres = calibrate(h,codebook,pc,pe,calrun)
% Mean received Walsh score of every codeword (esize-by-K) after fading,
% from calrun calibration runs.

[esize,K] = size(codebook);
n = size(h,2);
centres = zeros(esize,K);
for frun = 1:calrun
    flip = reshape(fadingpattern(esize*n,pc,pe),n,esize).';
    for k = 1:K
        faded = h(codebook(:,k),:).*(1-2*flip);
        centres(:,k) = centres(:,k) + ...
            sum(faded(:,1:end-1).*faded(:,2:end) == -1, 2);
    end
end
centres = centres/calrun;

end

function [pPlain,pBias] = hitrate2(h,codebook,centres,pc,pe,faderun)
% Fraction of codewords decoded correctly by the normal and the
% bias-corrected decoder.  Both see the same fading realizations.

[esize,K] = size(codebook);
n = size(h,2);
hitsPlain = zeros(1,K);
hitsBias = zeros(1,K);
for frun = 1:faderun
    flip = reshape(fadingpattern(esize*n,pc,pe),n,esize).';
    for k = 1:K
        rows = codebook(:,k);
        faded = h(rows,:).*(1-2*flip);
        outwalsh = sum(faded(:,1:end-1).*faded(:,2:end) == -1, 2);
        hitsPlain(k) = hitsPlain(k) + countcorrect(abs((rows-1) - outwalsh.'));
        hitsBias(k) = hitsBias(k) + countcorrect(abs(centres(:,k) - outwalsh.'));
    end
end
pPlain = hitsPlain/(faderun*esize);
pBias = hitsBias/(faderun*esize);

end

function c = countcorrect(D)
% D(a,b): distance from codeword a to received word b.  Counts the words
% whose sent codeword is the unique nearest one.

dmin = min(D,[],1);
unique1 = sum(D == dmin,1) == 1;
c = sum(unique1 & (diag(D).' == dmin));

end

function flip = fadingpattern(nchips,pc,pe)
% Error pattern of simulate_fading (daefadeplot.mlx), drawn one run at a
% time: flip(j) = 1 if chip j is flipped.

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
