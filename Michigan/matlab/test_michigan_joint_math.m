function test_michigan_joint_math()
% Synthetic shape/domain/gradient/nesting checks; real workbook not required.
a=.26;l=300;eta=[-.5;-.2;-.04];[K,m,v]=pts_canonical(eta,a,l);
assert(all(isfinite(K))&&all(m>0)&&all(v>=m));
net=pts_init_hybrid(2,100);X=[ones(3,1),[1;0;-1],[0;1;-1]];
b=[-.2;.01;.01];[e,mm,vv,c]=pts_hybrid_predict(net,b,X,a,l);
assert(max(abs(e-X*b))<1e-10);
assert(max(abs(mm-pts_eta_mean(X*b,a,l)))<1e-10);
h=1e-6;net.bout=h;[~,mp]=pts_hybrid_predict(net,b,X,a,l);
net.bout=-h;[~,mn]=pts_hybrid_predict(net,b,X,a,l);
err=abs((mp-mn)/(2*h)-vv.*c.der); % at raw=0, central difference
assert(all(err<1e-4));
assert(all(isfinite(pts_pgf_logpmf([0;1;5],e,a,l))));
fprintf('PASS: Michigan canonical K prime, softplus nesting and PGF.\n');
end
function mm=pts_eta_mean(e,a,l)
[~,mm]=pts_canonical(e,a,l);
end
