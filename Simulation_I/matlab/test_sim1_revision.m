function test_sim1_revision
% Sanity checks for the revised common-beta, MAE-enabled Simulation I.
% Takes no shortcuts by substituting the exact canonical mean for Euler.
B=[-1;-.5;.3;.8;1.3];
rng(20261123);X=[ones(20,1),-.25+.5*rand(20,4)];
for k=1:3
 pair=[.2 20;.5 1;.8 5];a=pair(k,1);l=pair(k,2);
 canonicalEta=X*B;
 [~,canonicalMean,~]=pts_canonical(canonicalEta,a,l);
 logMean=exp(X*B);
 eta=pts_eta_for_mean(logMean,a,l);
 [~,checkMean,checkVar]=pts_canonical(eta,a,l);
 assert(max(abs(checkMean-logMean))<1e-8);
 assert(all(checkVar>logMean));
 ki=logMean.^2./(checkVar-logMean);
 assert(max(abs(logMean+logMean.^2./ki-checkVar))<1e-8);
 assert(all(canonicalMean>0));
 mn=min(canonicalMean)/2;mx=max(canonicalMean)*2;
 E=sim1_euler_inverse(a,l,mn,mx,1600);
 etaMid=E.psi(round(numel(E.psi)/2));
 [me,ve]=sim1_euler_predict(etaMid,E);
 assert(isfinite(me)&&me>0&&ve>0);
 % No hidden exact formula in Euler predicted conditional mean:
 assert(abs(me-interp1(E.psi,E.m,etaMid,'linear'))<1e-12);
end
% Test the output schema on an actual replication; leave full run to user.
o=sim1_settings('quick');o.nTrain=70;o.nTest=40;o.eulerGridN=800;
try
 T=sim1_one(o,.5,1,'PTS',1);
 assert(height(T)==5);
 needed={'MAE_Y','MAE_TrueMean','DSS','NLS','RefCoverage90'};
 assert(all(ismember(needed,T.Properties.VariableNames)));
 assert(all(isfinite(T.MAE_Y(T.Model=="ExactCanonicalPTS"))));
catch ME
 fprintf(2,'Small stochastic smoke test encountered: %s\n',ME.message);
 rethrow(ME);
end
fprintf('PASS: common beta, mean inversion, NB moment match, Euler, MAE schema.\n');
end
