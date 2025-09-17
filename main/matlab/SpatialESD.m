function Label = SpatialESD(baseCls, K, t)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% This is the implementation of SpatialESD, which is %
% an ensemble clustering algorithm proposed in the following paper:       %
%                                                                         %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Set default parameter if not provided
if nargin < 3
    t = 20;
end

% Get all segments from base clusterings
[bcs, baseClsSegs] = getAllSegs(baseCls);

% Build cluster similarity matrix using Jaccard coefficient
clsSim = full(simxjac(baseClsSegs));

% Perform random walks to obtain enhanced cluster-wise similarity matrix
clsSimRW = computePTS_II(clsSim, t);

% Compute enhanced co-association matrix
ECA = getECA(bcs, clsSimRW);

% Perform hierarchical clustering
Label = runHC(ECA, K);

% Nested function for hierarchical clustering
function Label = runHC(S, ks)
    N = size(S, 1);
    d = stod(S); % Convert similarity matrix to distance vector
    Zal = linkage(d, 'average'); % Average linkage clustering
    Label = cluster(Zal, 'maxclust', ks);
end

% Nested function to convert similarity to distance
function d = stod(S)
    N = size(S, 1);
    s = zeros(1, (1+N-1)*(N-1)/2);
    nextIdx = 1;
    for a = 1:N-1
        s(nextIdx:nextIdx+(N-a-1)) = S(a, [a+1:end]);
        nextIdx = nextIdx + N - a;
    end
    d = 1 - s;
end

end % End of main function

% Sub-function: Compute enhanced similarity via random walks
function [newS] = computePTS_II(S, paraT)
    N = size(S, 1);
    
    for i = 1:size(S, 1)
        S(i, i) = 0;
    end
    
    rowSum = sum(S, 2);
    rowSums = repmat(rowSum, 1, N);
    rowSums(rowSums==0) = -1; % Find and label isolated points
    P = S ./ rowSums; % Transition probability
    P(P<0) = 0; % Remove isolated points
    
    % Compute PTS
    tmpP = P;
    inProdP = P * P';
    for ii = 1:(paraT-1)
        tmpP = tmpP * P;
        inProdP = inProdP + tmpP * tmpP';
    end
    inProdPii = repmat(diag(inProdP), 1, N);
    inProdPjj = inProdPii';
    newS = inProdP ./ sqrt(inProdPii .* inProdPjj);
    
    sr = sum(P');
    isolatedIdx = find(sr < 10e-10);
    if numel(isolatedIdx) > 0
        newS(isolatedIdx, :) = 0;
        newS(:, isolatedIdx) = 0;
    end
end

% Sub-function: Get all segments from base clusterings
function [bcs, baseClsSegs] = getAllSegs(baseCls)
    [N, nBC] = size(baseCls);
    
    bcs = baseCls;
    nClsOrig = max(bcs, [], 1);
    C = cumsum(nClsOrig); 
    bcs = bsxfun(@plus, bcs, [0 C(1:end-1)]);
    nCls = nClsOrig(end) + C(end-1);
    baseClsSegs = zeros(nCls, N);
    
    for i = 1:nBC 
        if i == 1
            startK = 1;
        else
            startK = (C(i-1) + 1);
        end
        endK = C(i);
        searchVec = startK:endK;
        F = bsxfun(@eq, bcs(:, i), searchVec);
        baseClsSegs(searchVec, :) = F';
    end
end

% Sub-function: Compute enhanced co-association matrix
function ECA = getECA(bcs, Sim)
    [N, M] = size(bcs);
    ECA = zeros(N, N);
    Sim = Sim - diag(diag(Sim)) + diag(ones(size(Sim, 1), 1));
    
    for m = 1:M
        ECA = ECA + Sim(bcs(:, m), bcs(:, m));
    end
    
    ECA = ECA / M;
end

% Sub-function: Compute Jaccard similarity
function s = simxjac(a, b)
    if ~exist('b', 'var')
        b = a;
    end
    
    n = size(a, 1);
    m = size(b, 1);
    d = size(a, 2);
    if (d ~= size(b, 2))
        error('simxjac: data dimensions do not match');
    end
    
    temp = a * 1 * b'; 
    asquared = sum((a.^2), 2); 
    bsquared = sum((b.^2), 2); 
    s = temp ./ ((asquared * ones(1, m)) + (ones(n, 1) * bsquared') - temp);
end


