function M = assemble_M_v(Pb,Tb,gauss,weight,p,coef)
% ASSEMBLE_M_V Assemble scalar mass matrix for velocity space.
%   M_ij = coef * int_Omega phi_j phi_i dx

Np = size(Pb,1);
[Ne,Nlb] = size(Tb);
Ng = size(gauss,1);

phi = basis_function(p,0,0,gauss);

M = sparse(Np,Np);

for ne = 1:Ne
    x1 = Pb(Tb(ne,1),1);  y1 = Pb(Tb(ne,1),2);
    x2 = Pb(Tb(ne,2),1);  y2 = Pb(Tb(ne,2),2);
    x3 = Pb(Tb(ne,3),1);  y3 = Pb(Tb(ne,3),2);

    detJ = (x2-x1)*(y3-y1) - (x3-x1)*(y2-y1);

    S = zeros(Nlb,Nlb);
    for i = 1:Nlb
        for j = 1:Nlb
            for k = 1:Ng
                S(i,j) = S(i,j) + abs(detJ)*weight(k)*phi(i,k)*phi(j,k);
            end
        end
    end

    M(Tb(ne,:),Tb(ne,:)) = M(Tb(ne,:),Tb(ne,:)) + S;
end

M = coef * M;
end
