function [V,Sf,St,branch,k] = p3(mpc)
mpc.branch(mpc.branch(:,1)==2 & mpc.branch(:,2)==4,:) = [];
[V,Sf,St,~,~,k] = p2(mpc);
branch = mpc.branch;
end
