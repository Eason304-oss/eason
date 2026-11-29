function [coeff,info]=tailHadamardOptimizeCoefficients(A,y,coeff,lambda,p)
% Complex-valued adaptation of TailHadamardL1_fixedSupp.
% The reference code assumes real A/y. Here x=u.*v is updated with
% conjugate-aware normal equations for the complex vital-sign dictionary.
N=size(A,2);
headCount=6;
if isfield(p,'vitalTailHadamardHeadAtoms') && isfinite(p.vitalTailHadamardHeadAtoms)
    headCount=max(1,round(p.vitalTailHadamardHeadAtoms));
end
headCount=min(headCount,N);
outerIterations=3;
if isfield(p,'vitalTailHadamardOuterIterations') && isfinite(p.vitalTailHadamardOuterIterations)
    outerIterations=max(1,round(p.vitalTailHadamardOuterIterations));
end
maxIterations=25;
if isfield(p,'vitalTailHadamardIterations') && isfinite(p.vitalTailHadamardIterations)
    maxIterations=max(5,round(p.vitalTailHadamardIterations));
end
tolerance=1e-5;
if isfield(p,'vitalTailHadamardTolerance') && isfinite(p.vitalTailHadamardTolerance)
    tolerance=max(1e-10,p.vitalTailHadamardTolerance);
end

% Start from the BP solution, as requested, and factor it into two complex
% vectors. The small floor avoids division by zero during initialization.
x=coeff(:);
if numel(x)~=N || ~any(abs(x)>0)
    x=A\y;
end
u=sqrt(abs(x)+eps);
v=x./u;
Q=A'*A;
l=A'*y;
head=[]; totalIterations=0; lastChange=Inf;
for outer=1:outerIterations
    [~,order]=sort(abs(x),'descend');
    head=order(1:headCount);
    weights=ones(N,1);
    weights(head)=0;
    omega=diag(weights);
    % The oversampled frequency dictionary is highly coherent. A small
    % scale-aware ridge keeps the unpenalized head solve well-conditioned.
    ridge=1e-6*max(real(diag(Q)));
    regularizer=lambda/2*omega + ridge*eye(N);
    xOld=x;
    for iteration=1:maxIterations
        old=x;
        % For complex A, diag(conj(v))*Q*diag(v) is represented by the
        % Hadamard product Q .* (conj(v)*v.').
        u=(Q.*(conj(v)*v.')+regularizer)\(conj(v).*l);
        v=(Q.*(conj(u)*u.')+regularizer)\(conj(u).*l);
        x=u.*v;
        lastChange=norm(x-old)/max(norm(old),1);
        totalIterations=totalIterations+1;
        if lastChange<=tolerance, break; end
    end
    if norm(x-xOld)/max(norm(xOld),1)<=tolerance, break; end
end

tail=setdiff((1:N).',head);
info=struct('enabled',true,'variant','complex TailHadamardL1 fixed support', ...
    'headAtoms',head,'tailAtoms',tail,'outerIterations',outer, ...
    'innerIterations',totalIterations,'finalRelativeChange',lastChange, ...
    'tailEnergyRatio',norm(x(tail))/max(norm(x),eps));
coeff=x;
end
