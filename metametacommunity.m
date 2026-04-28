function [A]=metametacommunity(m,n,c,sigma,s,d,p1,p2,p3)
% Generating spatially interaction matrices of metametacommunity
% n: number of species
% c: connectance probability
% sigma: standard deviation 
% s: self-regulation coefficient  
% d: dispersal rate
% p1: proportion of random interactions
% p2: proportion of predator–prey interactions
% p3: proportion of competitive interactions
% 1−p1−p2−p3: proportion of mutualistic interactions

A=cell(m);

for i=1:m
    for j=1:m
        if i==j
            A{i,i}=ecosystem(n,c,sigma,p1,p2,p3)-(s+(m-1)*d)*eye(n);
        else
            A{i,j}=d*eye(n);
        end
    end
end

A=cell2mat(A);

end