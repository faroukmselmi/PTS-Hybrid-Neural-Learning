function net=pts_init_hybrid(p,seed,h)
if nargin<3||isempty(h),h=16;end
rng(seed,'twister');
net=struct('W1',.08*randn(p,h),'b1',zeros(h,1), ...
 'W2',.08*randn(h,h),'b2',zeros(h,1), ...
 'v',zeros(h,1),'bout',0);
end
