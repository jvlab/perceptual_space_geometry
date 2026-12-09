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
txz=struct;
if ~isfield(txy,'model_class') | ~isfield(tyz,'model_class')
    return
end
pw_xy=double(contains(txy.model_class,'pw'));
pw_yz=double(contains(tyz.model_class,'pw'));
if ~pw_xy & ~pw_yz 
    txz=psg_geomodels_compose_nocut(txy,tyz);
elseif ~pw_xy % post-transform has cutpoints
    %******************************************************
    %provisional and incorrect: only consider first segment
    %******************************************************
    txz=struct;
    tpost=tyz;
    tpost.model_class=strrep(tyz.model_class,'pw','');
    tpost.transform.c=tpost.transform.c(1,:);
    tpost.transform.T=tpost.transform.T(:,:,1);
    if isfield(tpost.transform,'p')
        tpost.transform.p=tpost.transform.p(:,1);
    end
    txz=psg_geomodels_compose_nocut(txy,tpost);
elseif ~pw_yz % pre-transform has cutpoints
    txz=struct;
    if contains(txy.model_class,'projective') | contains(tyz.model_class,'projective')
        txz.model_class='pwprojective';
    else
        txz.model_class='pwaffine';
    end
    txz.transform.acut=txy.transform.acut;
    txz.transform.vcut=txy.transform.vcut;
    ncuts=length(txy.transform.acut);
    %do each cut
    for iseg=1:2^ncuts
        tpre=struct;
        tpre.model_class=strrep(txy.model_class,'pw','');
        tpre.transform.b=txy.transform.b;
        tpre.transform.T=txy.transform.T(:,:,iseg);
        tpre.transform.c=txy.transform.c(iseg,:);
        if contains(txy.model_class,'projective')
            tpre.transform.p=txy.transform.p(:,iseg);
        end
        tcomp=psg_geomodels_compose_nocut(tpre,tyz);
        txz.transform.b=tcomp.transform.b;
        txz.transform.T(:,:,iseg)=tcomp.transform.T;
        txz.transform.c(iseg,:)=tcomp.transform.c;
        if contains(tcomp.model_class,'projective')
            txz.transform.p(:,iseg)=tcomp.transform.p;
        end
    end
else %both transforms have cutpoints
    warning(' cannot compose two transforms that each have cutpoints');
end
return
end

function txz=psg_geomodels_compose_nocut(txy,tyz)
%compose transformations with no cutpoints
txz=struct;
%create augmented matrices
[Mxy,pxy]=psg_geomodels_makeaugment(txy);
[Myz,pyz]=psg_geomodels_makeaugment(tyz);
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

function [M,ifp]=psg_geomodels_makeaugment(t)
%t: a transform structure
%seg: which segment to use, [1:2^ncuts] for t.model_class=pwaffine or pwprojective
M=zeros(size(t.transform.T,1)+1,size(t.transform.T,2)+1);
M(1:end-1,1:end-1)=t.transform.T*t.transform.b; %absorb scale factor into T
M(end,end)=1;
ifp=0;
if isfield (t.transform,'p')
    M(1:end-1,end)=t.transform.p;
    ifp=1;
end
M(end,1:end-1)=t.transform.c;
return
end

