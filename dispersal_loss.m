function [A]=dispersal_loss(m,n,c,sigma,p1,p2,p3,s,d,p,h,gamma,f)
% Generating heterogeneous spatially interaction matrices of meta-ecosystem
% after dispersal loss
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
% p: probability of dispersal loss
% h: number of neighbor 
% gamma: power exponents
% f: species heterogeneity

A=cell(m);

for k=1:m
    for j=1:m
        if (abs(k-j)<h+1)|((m+k-j)<h+1)|((m+j-k)<h+1)
            pa=min([abs(k-j),(m+k-j),(m+j-k)]);
            A{k,j}=diag((pa(1)^(-gamma))*(f*2*d*rand(n,1)+(1-f)*d*ones(n,1)));
            C(k,j)=rand(1,1);
            C(k,k)=1;
            D(k,j)=1;
        else
            A{k,j}=diag(zeros(n,1));
            C(k,k)=1;
            C(k,j)=0;
            D(k,k)=0;
            D(k,j)=0;
        end
    end
end

for i=1:m
    for j=1:i
        if C(i,j)<p
            A{i,j}=diag(zeros(n,1));
            A{j,i}=diag(zeros(n,1));
            D(i,j)=0;
            D(j,i)=0;
        else
            0;
        end
    end
end



G = graph(D); 
[bin, binsize] = conncomp(G);
[~, idx] = max(binsize);
largest_component_nodes = find(bin == idx);
node_sequence = sort(largest_component_nodes);
degree_centrality = degree(G);
[~, order] = sort(degree_centrality(largest_component_nodes), 'descend');
node_sequence = largest_component_nodes(order);
B=A(node_sequence,node_sequence);
n1=size(B);

for k=1:n1
      B{k,k}=ecosystem(n,c,sigma,p1,p2,p3)-s*eye(n);
      for j=1:n1
          if k==j
              0;
          else
            B{k,k}=B{k,k}-B{k,j};
          end
      end
end

A=cell2mat(B);

end
