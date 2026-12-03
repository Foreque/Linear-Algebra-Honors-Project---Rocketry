function A = buildA(M, q, m, nodes, S)
n  = numel(nodes);
dM = nodes(2) - nodes(1);
Ns = numel(M);
A  = zeros(Ns, n);
for r = 1:Ns
    j  = floor((M(r) - nodes(1))/dM) + 1;
    j  = min(j, n-1);
    s  = (M(r) - nodes(j))/dM;
    wq = q(r)*S/m(r);
    A(r,j)   = (1-s)*wq;
    A(r,j+1) =    s *wq;
end
end