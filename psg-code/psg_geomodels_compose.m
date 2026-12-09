function txz=psg_geomodels_compose(txy,tyz)
% txz=psg_geomodels_compose(txy,tyz) composes two transformation structures, with txy applied before tyz
% inputs:
%  txy: first transformation structure
%  tyz: second transformation structure
%
% outputs:
%  txz: result of applying txy and then tyz
%
% transformation structures have fields
%   model_class: one of {'mean','procrustes','affine','projective','pwaffine','pwprojective'}
%   transform: parameters b, T, c, optionally p, vcut, acut (see psg_geomodels_apply)
%
% the composite structure has txz.transform.b=1
%
% See also:  PSG_GEOMODELS_APPLY, PSG_GEOMODELS_COMPOSE_TEST, PSG_GFEOMODELS_COMPOSE_CHECK.
%
% *****************************************************************
% provisional version, works if neither transformation is piecewise
% *****************************************************************
% 
txz=struct;
%create augmented matrices
[Mxy,pxy]=psg_geomodels_makeaugment(txy,1);
[Myz,pyz]=psg_geomodels_makeaugment(tyz,1);
Mxz=Mxy*Myz;
Mxz=Mxz/Mxz(end,end);
%
txz.transform.b=1;
txz.transform.T=Mxz(1:end-1,1:end-1);
txz.transform.c=Mxz(end,1:end-1);
if pxy | pyz
    txz.model_class='projective';
    txz.transform.p=Mxz(1:end-1,end);
else
    txz.model_class='affine';
end
return
end

function [M,ifp]=psg_geomodels_makeaugment(t,seg)
%t: a transform structure
%seg: which segment to use, [1:2^ncuts] for t.model_class=pwaffine or pwprojective
M=zeros(size(t.transform.T,1)+1,size(t.transform.T,2)+1);
M(1:end-1,1:end-1)=t.transform.T(:,:,seg)*t.transform.b; %absorb scale factor into T
M(end,end)=1;
ifp=0;
if isfield (t.transform,'p')
    M(1:end-1,end)=t.transform.p(:,seg);
    ifp=1;
end
M(end,1:end-1)=t.transform.c(seg,:);
return
end

