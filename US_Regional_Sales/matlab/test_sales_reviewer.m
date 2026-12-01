function test_sales_reviewer()
o=sales_joint_settings('quick');o.predictionSetting='order_time';
[T,~]=sales_review_load('US_Regional_Sales_Data.csv',o);
[ia,iv,it]=sales_split(height(T),20261117);
o.maxCategories=[20 30 20 4 6];
[A,B,C,meta]=sales_review_design(T,ia,iv,it,o);
assert(~meta.postOrderDeliveryIncluded);
assert(size(A.X,2)==1+meta.p);
assert(size(A.X,2)==size(B.X,2) && size(B.X,2)==size(C.X,2));
assert(all(isfinite(A.X(:)))&&all(isfinite(B.X(:)))&&all(isfinite(C.X(:))));
assert(all(abs(A.X(:,1)-1)<1e-12));
% One-hot category block never turns an ID into a real-valued ordered predictor.
b=sales_pts_poisson_glm(A.X(1:1000,:),A.y(1:1000));
net=pts_init_hybrid(size(A.X,2)-1,123);
pred=sales_poisson_nn_predict(net,b,A.X(1:30,:));
assert(all(isfinite(pred)&pred>0));
o.predictionSetting='retrospective';
[~,~,~,meta2]=sales_review_design(T,ia,iv,it,o);
assert(meta2.postOrderDeliveryIncluded && meta2.p==meta.p+1);
disp('PASS reviewer Sales loading/encoding, leakage setting, neural prediction.');
end
