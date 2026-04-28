function [A]=heterogeneous_meta(m,n,c,sigma,s,d,p1,p2,p3,l,h,gamma,f)
% Generating heterogeneous spatially interaction matrices of meta-ecosystem
% m: number of patch
% n: number of species 
% c: connectance probability
% sigma: standard deviation
% s: self-regulation coefficient  
% d: dispersal rate
% p1: proportion of random interactions
% p2: proportion of predator–prey interactions
% p3: proportion of competitive interactions
% 1−p1−p2−p3: proportion of mutualistic interactions  
% l: number of long-range dispersal
% h: number of neighbor
% gamma: power exponents
% f: species heterogeneity

A=cell(m);

for k=1:m
    for j=1:m
        if (abs(k-j)<h+1)|((m+k-j)<h+1)|((m+j-k)<h+1)
            pa=min([abs(k-j),(m+k-j),(m+j-k)]);
            A{k,j}=diag((pa(1)^(-gamma))*(f*2*d*rand(n,1)+(1-f)*d*ones(n,1)));
            C(k,j)=0;
            C(k,k)=0;
        else
            A{k,j}=diag(zeros(n,1));
            C(k,k)=0;
            C(k,j)=rand(1,1);
        end
    end
end

for i=1:l
    [x,y]=find(C==max(max(C)));
    pa=min([abs(x-y),(m+x-y),(m+y-x)]);
    A{x,y}=diag((pa(1)^(-gamma))*(f*2*d*rand(n,1)+(1-f)*d*ones(n,1)));
    A{y,x}=diag((pa(1)^(-gamma))*(f*2*d*rand(n,1)+(1-f)*d*ones(n,1)));
    C(x,y)=0;
    C(y,x)=0;
end

for k=1:m
    A{k,k}=ecosystem(n,c,sigma,p1,p2,p3)-s*eye(n);
    for j=1:m
        if k==j
            0;
        else
            A{k,k}=A{k,k}-A{k,j};
        end
    end
end

A=cell2mat(A);

end