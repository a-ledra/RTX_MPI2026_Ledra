%{
fade_one_codebook.m

Heat maps of fading for ONE codebook.  Run fade_multi_codebooks.m first;
this loads its codebooks from fade_multi_codebooks.mat and reruns only
the fading for the codebook you choose.

  Figure 1: codeword x fade length.  Fraction of times each of the 16
            words is decoded correctly, for every T_fade in TList.
  Figure 2: sent word x decoded word at one fade length (Tpick).  Each
            row shows where that word ends up; a perfect channel is a
            yellow diagonal.  The last column counts ties (errors).

Same fading and decoding as fade_multi_codebooks.m: two-state Markov
chain, decode to the nearest Walsh score, a tie counts as an error.

%}

clear all

%% Parameters
cb = 1;               % Which codebook to look at (1 = CB1)
Tpick = 0.002;        % Fade length for the confusion matrix (s)
faderun = 500;        % Fading runs per point

load('fade_multi_codebooks.mat');   % codebooks, mindist, TList, Tchip, TgapFixed
rng(1);

n = 512;                            % Same n as fade_multi_codebooks.m
h = n*fwht(eye(n));
rows = codebooks(:,cb);
esize = length(rows);
staypr = @(T) 1 - Tchip./T;
pc = staypr(TgapFixed);

%% Figure 1: codeword x fade length
perword = zeros(esize,length(TList));
for t = 1:length(TList)
    [~,hitsum] = fadeconfusion(h,rows,pc,staypr(TList(t)),faderun);
    perword(:,t) = hitsum;
    fprintf('T = %.3g s done\n',TList(t));
end

figure('Color','w');
imagesc(log10(TList),1:esize,perword);
colorbar; clim([0 1]);
xticks(log10([1e-3 1e-2 0.1 1 10]));
xticklabels({'1 ms','10 ms','0.1 s','1 s','10 s'});
xline(log10(0.1),'w--','1 word','LineWidth',1.5);
yticks(1:esize); yticklabels(string(rows-1));
xlabel('Fade length T_{fade}');
ylabel('Codeword (Walsh score)');
title(sprintf('CB%d (d=%d): fraction correct per word, T_{gap} = %g s', ...
    cb,mindist(cb),TgapFixed),'FontWeight','normal');

%% Figure 2: confusion matrix at Tpick
conf = fadeconfusion(h,rows,pc,staypr(Tpick),faderun);

figure('Color','w');
imagesc(conf);
colorbar; clim([0 1]);
xticks(1:esize+1); xticklabels([string(rows-1); "tie"]);
yticks(1:esize); yticklabels(string(rows-1));
xlabel('Decoded as (Walsh score)');
ylabel('Sent (Walsh score)');
title(sprintf('CB%d: where each word ends up, T_{fade} = %g s, T_{gap} = %g s', ...
    cb,Tpick,TgapFixed),'FontWeight','normal');

%%
function [conf,hitrate] = fadeconfusion(h,rows,pc,pe,faderun)
% conf(i,j): fraction of runs word i was decoded as word j; the last
% column is ties.  hitrate(i): fraction word i was decoded correctly.

esize = length(rows);
n = size(h,2);
conf = zeros(esize,esize+1);
for frun = 1:faderun
    flip = reshape(fadingpattern(esize*n,pc,pe),n,esize).';
    faded = h(rows,:).*(1-2*flip);
    % Walsh score of the received words: the number of sign changes.
    outwalsh = sum(faded(:,1:end-1).*faded(:,2:end) == -1, 2);
    % D(a,b): distance from codeword a to received word b.
    D = abs((rows-1) - outwalsh.');
    for b = 1:esize
        best = find(D(:,b) == min(D(:,b)));
        if length(best) == 1
            conf(b,best) = conf(b,best) + 1;
        else
            conf(b,end) = conf(b,end) + 1;
        end
    end
end
conf = conf/faderun;
hitrate = diag(conf(:,1:esize));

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
