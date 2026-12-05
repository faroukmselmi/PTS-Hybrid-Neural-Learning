function Z=additional_oracle_design(X)
z=X(:,2:5);
Z=[X,sin(pi*z(:,1)),z(:,2).^2-1/48,z(:,1).*z(:,3)];
end
