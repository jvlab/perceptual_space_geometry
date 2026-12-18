function [errs,trs,details,warnings,opts_used]=psg_geomodels_compose_check(opts)
% [errs,trs,details,,warnings,opts_used]=psg_geomodels_compose_check(opts) checks composition of geometric transformations
%   from a set of coordinates w to x to y to z
% w to x and y to z are specified by the 'comp_class' (typically 'affine' or 'projective')
% x to y step through all model classes {'mean','procrustes','affine','projective','pwaffine','pwprojective'};
%  compares w->y with w->x->y, x->z with x->y->z, w->z with w->x->y->z either as with w->y->z or as w->x->z
% 
% input:
%   opts: structure, optional, with optional fields
%      comp_class: 'affine' (default) or 'projective' or 'procrustes' or 'main'
%      if_frozen: 1 (default) for frozen random numbers, 0 for new each time, -1 for specific seed
%      npts: number of points to transform, default is 20
%      max_dim: maximum dimension, default is 6, can be overridden by dimlist_[w|x|y|z]
%      dimlist_[w|x|y|z]: list of dimensions for w, x, y, z, defaults to [1:max_dim] (must all have same length)
%      max_cuts: maximum number of cutplanes forpwaffine and pwprojective
%      max_range: max absolute value of coordinates and the p-vector for projective transformations
%  
% output:
%   errs: errs.[y_from_x|z_from_x|z_from_w_via_x|z_from_w_via_y] is an array whose rows are the model classes and
%      whose columns are the max coordinate error for each set of values in dimlist*
%   trs: structure with fields 
%      pre{:}: transformation structures (of model class comp_class) for w->x
%      post{:}: transformation structures (of model class comp_class) for y->z
%      main_names{:}: model names for x->y, including number of cuts for pwaffine and pwprojective
%      main_models{imodel}{idimset}: transformation structures for each model and dimension set
%   details{imodel,idimset}: dimension set, coordinate values, original transformation structures, and composite transformation structures
%   warnings: error messages
%   opts_used: options used
%
% See also: PSG_GEOMODELS_COMPOSE, PSG_GEOMODELS_COMPOSE_TEST, PSG_GEOMODELS_APPLY.
%
if nargin==0
    opts=struct;
end
opts=filldefault(opts,'comp_class','affine');
opts=filldefault(opts,'if_frozen',1);
opts=filldefault(opts,'npts',20);
opts=filldefault(opts,'max_dim',6);
opts=filldefault(opts,'dimlist_w',1:opts.max_dim);
opts=filldefault(opts,'dimlist_x',1:opts.max_dim);
opts=filldefault(opts,'dimlist_y',1:opts.max_dim);
opts=filldefault(opts,'dimlist_z',1:opts.max_dim);
opts=filldefault(opts,'max_cuts',3);
opts=filldefault(opts,'max_range',0.5); %maximum range (+/-) for coordinates
opts_used=opts;
%
warnings=[];
errs=struct;
trs=struct;
comp_class=opts.comp_class;
npts=opts.npts;
dimlist_w=opts.dimlist_w;
dimlist_x=opts.dimlist_x;
dimlist_y=opts.dimlist_y;
dimlist_z=opts.dimlist_z;
max_cuts=opts.max_cuts;
if_frozen=opts.if_frozen;
%
if (if_frozen~=0) 
    rng('default');
    if (if_frozen<0)
        rand(1,abs(if_frozen));
    end
else
    rng('shuffle');
end
%
%data
w_all=opts.max_range*(-1+2*rand(npts,max(dimlist_w)));
%pre- and post- transforms: always one model class
trs.pre=psg_transforms_make(dimlist_w,dimlist_x,opts.comp_class,0,opts);
trs.post=psg_transforms_make(dimlist_y,dimlist_z,opts.comp_class,0,opts);
%main transform
model_classes={'mean','procrustes','affine','projective','pwaffine','pwprojective'};
n_models=length(model_classes)+2*(max_cuts-1);
%
trs.main_names=cell(1,n_models);
trs.main_models=cell(1,n_models);
%
imodel=0;
for iclass=1:length(model_classes)
    npw=0;
    if contains(model_classes{iclass},'pw')
        npw=max_cuts;
    end
    for ipw=min(npw,1):npw
        model_string=sprintf('%s, npw=%1.0f',model_classes{iclass},ipw);
        imodel=imodel+1;
        trs.main_names{imodel}=model_string;
        trs.main_models{imodel}=psg_transforms_make(dimlist_x,dimlist_y,model_classes{iclass},ipw,opts);
    end
end
%
%carry out each transformation
%
n_dimcombs=length(dimlist_w);
details=cell(n_models,n_dimcombs);
for dim_ptr=1:length(dimlist_w)
    dimw=dimlist_w(dim_ptr);
    dimx=dimlist_x(dim_ptr);
    dimy=dimlist_y(dim_ptr);
    dimz=dimlist_z(dim_ptr);
    for imodel=1:n_models
        disp(sprintf(' analyzing %25s, [dimw, dimx dimy dimz]=[%2.0f %2.0f %2.0f %2.0f]',trs.main_names{imodel},dimw,dimx,dimy,dimz));
        d=struct;
        d.dims=[dimw dimx dimy dimz];
        d.w_orig=w_all(:,1:dimw);
        d.twx=trs.pre{dim_ptr};
        d.txy=trs.main_models{imodel}{dim_ptr};
        d.tyz=trs.post{dim_ptr};
        d.x_orig=psg_geomodels_apply(d.twx.model_class,d.w_orig,d.twx.transform);
        d.y_orig=psg_geomodels_apply(d.txy.model_class,d.x_orig,d.txy.transform);
        d.z_orig=psg_geomodels_apply(d.tyz.model_class,d.y_orig,d.tyz.transform);
        %composed transforms
        [d.twy,wmsg]=psg_geomodels_compose(d.twx,d.txy);
        if ~isempty(wmsg) warnings=strvcat(warnings,cat(2,'dwy      : ',wmsg)); end
        [d.txz,wmsg]=psg_geomodels_compose(d.txy,d.tyz);
        if ~isempty(wmsg) warnings=strvcat(warnings,cat(2,'dxz      : ',wmsg)); end
        %
        if isfield(d.twy,'model_class')
            d.y_from_w=psg_geomodels_apply(d.twy.model_class,d.w_orig,d.twy.transform);
            errs.y_from_w(imodel,dim_ptr)=max(abs(d.y_from_w(:)-d.y_orig(:)));
        end
        if isfield(d.txz,'model_class')
            d.z_from_x=psg_geomodels_apply(d.txz.model_class,d.x_orig,d.txz.transform);
            errs.z_from_x(imodel,dim_ptr)=max(abs(d.z_from_x(:)-d.z_orig(:)));
        end
        %errors
        %compose the composed transforms
        [d.twz_x,wmsg]=psg_geomodels_compose(d.twx,d.txz);
        if ~isempty(wmsg) warnings=strvcat(warnings,cat(2,'dwz_via_x: ',wmsg)); end
        [d.twz_y,wmsg]=psg_geomodels_compose(d.twy,d.tyz);
        if ~isempty(wmsg) warnings=strvcat(warnings,cat(2,'dwz_via_y: ',wmsg)); end
        %
        if isfield(d.twz_x,'model_class') & isfield(d.twz_y,'model_class')
            d.z_from_w_via_x=psg_geomodels_apply(d.twz_x.model_class,d.w_orig,d.twz_x.transform);
            d.z_from_w_via_y=psg_geomodels_apply(d.twz_y.model_class,d.w_orig,d.twz_y.transform);
            errs.z_from_w_via_x(imodel,dim_ptr)=max(abs(d.z_from_w_via_x(:)-d.z_orig(:)));
            errs.z_from_w_via_y(imodel,dim_ptr)=max(abs(d.z_from_w_via_y(:)-d.z_orig(:)));
        end
        %
        details{imodel,dim_ptr}=d;
    end
end
return
end

function transforms=psg_transforms_make(dimlist_in,dimlist_out,model_class,ncuts,opts)
%make a series of transformations of same class
transforms=cell(length(dimlist_in),1);
b_all=1+rand(1);
T_all=randn(max(dimlist_in),max(dimlist_out),2^ncuts);
c_all=randn(2^ncuts,max(dimlist_out));
vcut_all=randn(ncuts,max(dimlist_in));
vcut_all=vcut_all./repmat(sqrt(sum(vcut_all.^2,2)),1,max(dimlist_in));
acut_all=randn(1,ncuts);
p_all=opts.max_range*(-1+2*rand(max(dimlist_in),2^ncuts));
%
for dim_ptr=1:length(dimlist_in)
    dim_in=dimlist_in(dim_ptr);
    dim_out=dimlist_out(dim_ptr);
    %
    transforms{dim_ptr}.model_class=model_class;
    t=struct();
    switch model_class
        case 'mean' %as per rs_xform_apply
            t.b=1;
            t.T=zeros(dim_in,dim_out);
            t.c=c_all(1,1:dim_out);
        case 'procrustes'
            t.b=1;
            [gs,gsn]=grmscmdt(T_all(1:dim_in,1:min(dim_in,dim_out),1)); %orthonormalize
            t.T=[gsn,zeros(dim_in,max(dim_out-dim_in,0))];
            t.c=c_all(1:dim_out);
        case 'affine'
            t.b=b_all;
            t.T=T_all(1:dim_in,1:dim_out,1);
            t.c=c_all(1:dim_out);
        case 'projective'
            t.b=b_all;
            t.T=T_all(1:dim_in,1:dim_out,1);
            t.c=c_all(1:dim_out);
            t.p=p_all(1:dim_in,1);
        case 'pwaffine'
            t.b=b_all;
            t.T=T_all(1:dim_in,1:dim_out,1:2^ncuts);
            t.c=c_all(1:2^ncuts,1:dim_out);
            t.vcut=vcut_all(1:ncuts,1:dim_in);
            t.acut=acut_all(1:ncuts);
        case 'pwprojective'
            t.b=b_all;
            t.T=T_all(1:dim_in,1:dim_out,1:2^ncuts);
            t.c=c_all(1:2^ncuts,1:dim_out);
            t.vcut=vcut_all(1:ncuts,1:dim_in);
            t.acut=acut_all(1:ncuts);
            t.p=p_all(1:dim_in,1:2^ncuts);
    end
    transforms{dim_ptr}.transform=t;
end
return
end
