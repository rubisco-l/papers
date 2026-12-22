function [d,metric] = cox_dpac(source,target,c,cfg,seed)
% Calculate phase-to-amplitude dPAC and test positive clusters across 60 s blocks.
n = cfg.tf_fs*cfg.pac_block_s;
nf = numel(cfg.freq);
nTotal = sum(ceil(c.count/(c.fs/cfg.tf_fs)));
d.blocks = floor(nTotal/n);
metric = {NaN,NaN,NaN,NaN,NaN,0,0,NaN,"insufficient_PAC_blocks"};
if d.blocks<2, return; end
rng(seed,'twister');
valid = cfg.freq(:)>2*cfg.freq(:)';
d.frequency_hz = cfg.freq;
d.valid = valid;
d.shift_samples = randi(round(cfg.pac_shift_s*cfg.tf_fs),cfg.n_pac_surrogates,d.blocks);
d.seed = seed;
d.reps_z = nan(nnz(valid),d.blocks,'single');
rows = any(valid,2);
cols = any(valid,1);
keep = valid(rows,cols);
for block=1:d.blocks
    at = (block-1)*n+(1:n);
    p = coefficients(source,at,n,nf);
    a = abs(coefficients(target,at,n,nf));
    p = p./max(abs(p),realmin('single'));
    % Subtracting each series' mean is algebraically Cox eqs. 3–4.
    a = a(:,rows);
    centered = (a-mean(a,1))';
    phase = [real(p(:,cols)) imag(p(:,cols))];
    realPac = coupling(centered,phase,1:n,keep);
    null = zeros(nnz(valid),cfg.n_pac_surrogates,'single');
    for k=1:cfg.n_pac_surrogates
        reordered = mod((0:n-1)-d.shift_samples(k,block),n)+1;
        null(:,k) = coupling(centered,phase,reordered,keep);
    end
    sd = std(null,0,2);
    d.reps_z(:,block) = (realPac-mean(null,2))./sd;
    if mod(block,25)==0
        fprintf('    dPAC blocks %d/%d\n',block,d.blocks);
    end
end
[d.mean_z,d.t,d.labels,d.p,d.null_max_mass] = cox_pac_test(d.reps_z,valid,cfg);
[peak,j] = max(d.t(:),[],'omitnan');
if ~isfinite(peak), return; end
[f2,f1] = ind2sub([nf nf],j);
nSig = nnz(d.p<cfg.pac_alpha);
minP = NaN;
if ~isempty(d.p), minP = min(d.p); end
metric = {d.mean_z(j),peak,NaN,cfg.freq(f1),cfg.freq(f2),nnz(d.labels),nSig,minP, ...
    "one_sided_cluster_p_lt_0p05"};
end

function z = coefficients(w,at,n,nf)
% Read only this 60 s slice from the complex convolution cache.
q = w.Data.z(at,:,:);
z = complex(reshape(q(:,1,:),n,nf),reshape(q(:,2,:),n,nf));
end

function v = coupling(a,phase,at,keep)
% Evaluate the debiased complex average vector lengths with one matrix product.
products = a*phase(at,:);
cols = size(keep,2);
x = products(:,1:cols);
y = products(:,cols+1:end);
v = hypot(x(keep),y(keep))/size(a,2);
end

function [mu,t,labels,p,null] = cox_pac_test(z,valid,cfg)
% Use one-sample sign flips and the largest positive cluster t-mass.
good = all(isfinite(z),2);
at = find(valid);
at = at(good);
z = double(z(good,:));
n = size(z,2);
mu = nan(size(valid));
mu(at) = mean(z,2);
threshold = tinv(1-cfg.pac_cluster_alpha,n-1);
square = sum(z.^2,2);
t = t_map(sum(z,2),square,n,at,size(valid));
[~,labels,mass] = masses(t,threshold,cfg.pac_cluster_extent);
signs = 2*randi([0 1],n,cfg.n_pac_permutations)-1;
signedSum = z*signs;
null = zeros(cfg.n_pac_permutations,1);
for j=1:cfg.n_pac_permutations
    map = t_map(signedSum(:,j),square,n,at,size(valid));
    [~,~,m] = masses(map,threshold,cfg.pac_cluster_extent);
    if ~isempty(m), null(j) = max(m); end
end
p = zeros(1,0);
if ~isempty(mass), p = (1+sum(null>=mass,1))/(numel(null)+1); end
end

function map = t_map(total,square,n,at,sz)
% Derive t from the signs' sum and invariant sum of squares.
map = nan(sz);
v = (square-total.^2/n)/(n-1);
stat = total./sqrt(n*v);
stat(v<=0) = NaN;
map(at) = stat;
end

function [groups,labels,mass] = masses(t,threshold,extent)
% Sum positive t-values within each eligible two-dimensional cluster.
[groups,labels] = cox_clusters(t>threshold,extent);
mass = cellfun(@(ix) sum(t(ix)),groups);
end
