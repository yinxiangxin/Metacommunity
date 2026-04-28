function [A]=hatbitat_loss(m,m1,n,c,sigma,s,d,p1,p2,p3,h,gamma,f)
% Generating heterogeneous spatially interaction matrices of meta-ecosystem
% m: number of patch
% m1: number of patch after hatbitat_loss
% n: number of species 
% c: connectance probability
% sigma: standard deviation
% s: self-regulation coefficient  
% d: dispersal rate
% p1: proportion of random interactions
% p2: proportion of predator–prey interactions
% p3: proportion of competitive interactions
% 1−p1−p2−p3: proportion of mutualistic interactions  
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
A=A(1:m1*n,1:m1*n);

for i=1:m1*n
     A(i,i)=-s;
    a1=fix(i/n);
    a2=i-a1*n;
    if a2==0
        a1=a1-1;
        a2=n;
    end
    for j=0:m1-1
        if j==a1
            0;
        else
            A(i,i)=A(i,i)-A(i,a2+j*n);
        end
    end
end

end