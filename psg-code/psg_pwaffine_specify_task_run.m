%psg_pwaffine_specify_task_run:  automated version of psg_pwaffine_specify_task
%
%? add projective
%
%  See also:  PSG_NATCOORDS, RS_GEOFIT, RS_XFORM_APPLY, PSG_PWAFFINE_SPECIFY_TASK.
%
% 30 Nov26: change cutplanes to be defined by natural coordinates
%
dim_model=getinp('dimension to analyze','d',[1 7],4);
if_nat=getinp('1 to use natural coords for cutplanes','d',[0 1]);
nparams=getinp('number of parameters','d',[1 10],4);
nshuffs=getinp('nshuffs','d',[1 1000]);
%
have_model={'BL','DF','JD','MC','NF','SN','SAW','ZK'};
%
coord_sets={'bgca','dgea'};
%
sub_list=struct;
subj_list.bgca.std={'BL','MC','NF','SN','SAW','ZK'};
subj_list.bgca.br={'BL','MC','NF','SN','ZK'};
subj_list.bgca.wm1000={'BL','MC','ZK'};
subj_list.bgca.gm={'BL','MC','ZK'};
%
subj_list.dgea.std={'BL','MC','NF','SN','ZK'};
subj_list.dgea.br={'BL','MC','NF','SN','ZK'};
subj_list.dgea.wm1000={'BL','MC','ZK'};
subj_list.dgea.gm={'BL','MC','ZK'};
%
task_pairs={'thr','std';'std','br';'std','wm1000';'std','gm'};


%btc_allraysfixedb_avg-bl_100surrs_madj.mat   btc_allraysfixedb_avg-zk_100surrs_madj.mat   btc_allraysfixedb_jd_100surrs_madj.mat       
%btc_allraysfixedb_avg-nf_100surrs_madj.mat   btc_allraysfixedb_avg_100surrs_madj.mat      btc_allraysfixedb_mc_100surrs_madj.mat       
%btc_allraysfixedb_avg-saw_100surrs_madj.mat  btc_allraysfixedb_df_100surrs_madj.mat       
%btc_allraysfixedb_avg-sn_100surrs_madj.mat   btc_allraysfixedb_dt_100surrs_madj.mat       

%
if ~exist('ref_file') ref_file='psg_data/bgca3pt_coords_6subjs_consensus.mat'; end
if ~exist('adj_file') adj_file=ref_file; end
%
opts_read=struct();
disp('enter the reference coordinate set');
[sets_ref,ds_ref,sas_ref,rayss_ref,opts_read_used_ref]=psg_get_coordsets(setfield(opts_read,'data_fullname_def',ref_file),[],[],1);
%
disp(' ');
disp('enter the coordinate set to be adjusted (typically a qform model)');
opts_read.setup_fullname_def=opts_read_used_ref{1}.setup_fullname;
[sets_adj,ds_adj,sas_adj,rayss_adj,opts_read_used_adj]=psg_get_coordsets(setfield(opts_read,'data_fullname_def',adj_file),[],[],1);

%
%
data_in_raw=struct;
data_in_raw.ds=ds_adj;
data_in_raw.sas=sas_adj;
data_in_raw.sets=sets_adj;
%
data_out=struct;
data_out.ds=ds_ref;
data_out.sas=sas_ref;
data_out.sets=sets_ref;
%
%move rand to origin
%
rand_ptr=strmatch('rand',sas_adj{1}.typenames,'exact');
xforms=struct;
for k=1:length(data_in_raw.ds{1})
    if ~isempty(data_in_raw.ds{1}{k})
        xforms.ts{1}{k}.b=1;
        xforms.ts{1}{k}.T=eye(k);
        xforms.ts{1}{k}.c=-data_in_raw.ds{1}{k}(rand_ptr,:); %subtract mean
    end
end
%
[data_in,aux_out_xform]=rs_xform_apply(data_in_raw,xforms);
%
%find natural coordinates
%
[natcoords,opts_used_natcoords]=psg_natcoords(data_in.ds{1}{dim_model},data_in.sas{1},rayss_adj{1},setfield(struct(),'if_origin',0));
%
aux=struct;
aux.opts_geof.dim_max_in=dim_model;
aux.opts_geof.dim_max_out=dim_model;
aux.opts_geof.dimpairs_method='list';
aux.opts_geof.dimpairs_list=[dim_model dim_model];
%aux.opts_geof.model_list={'procrustes_noscale_offset','procrustes_scale_offset','affine_offset','projective','pwaffine'};
aux.opts_geof.model_list={'procrustes_noscale_offset','procrustes_scale_offset','affine_offset','pwaffine'};
aux.opts_geof.nshuffs=nshuffs;
for k=1:dim_model
    aux.opts_geof.vcut_specified{k}=double(k==[1:k]); % {[1],[1 0],[1 0 0],[0 0 0 1]}; %change last entry to [0 1 0 0], etc, to cut on other axes
    aux.opts_geof.acut_specified{k}=0;
end

%aux.opts_geof
disp('*****************');
results_cut=cell(1,dim_model);
switch if_nat
    case 0
        cut_axis_max=dim_model;
    case 1
        cut_axis_max=nparams;
end
normal_vecs=zeros(cut_axis_max,dim_model);
labels=cell(1,cut_axis_max);
for cut_axis=1:cut_axis_max
    disp(sprintf('if_nat=%1.0f, dim_model=%1.0f: examining cut axis %2.0f in %s',if_nat,dim_model,cut_axis,opts_read_used_ref{1}.setup_fullname));
    switch if_nat
        case 0
            normal_vecs(cut_axis,:)=double([1:dim_model]==cut_axis);
            labels{cut_axis}=[];
        case 1
            normal_vecs(cut_axis,:)=natcoords.tangents(cut_axis,:);
            labels{cut_axis}=natcoords.labels{cut_axis};
    end
    aux.opts_geof.vcut_specified{dim_model}=normal_vecs(cut_axis,:); %set cut dimension orthogonal to the cut axis
    [rs,xs,aux_out]=rs_geofit(data_in,data_out,aux);
    results_cut{cut_axis}=rs{1}.gf;
end
disp('   ');
disp('reference (output) dataset');
disp(data_out.sets{1}.label);
disp('adjusted (input) dataset')
disp(data_in.sets{1}.label);
disp(sprintf('if_nat=%1.0f, dim_model=%1.0f: examining cut axis %2.0f in %s',if_nat,dim_model,cut_axis,opts_read_used_ref{1}.setup_fullname));
mod_af=strmatch('affine_offset',aux.opts_geof.model_list,'exact'); %pointer to affine
mod_pw=strmatch('pwaffine',aux.opts_geof.model_list,'exact'); %pointer to pwaffine
for cut_axis=1:cut_axis_max
    s=results_cut{cut_axis}{dim_model,dim_model};
    disp('normal vector specified:')
    disp(normal_vecs(cut_axis,:));
    disp(sprintf('cut on dim %3.0f %s:  d (affine) %7.5f d (pwaffine, cut specified) %7.5f counts %3.0f of %3.0f',...
        cut_axis,labels{cut_axis},s.d(mod_af),s.d(mod_pw),s.surrogate_count(mod_pw,mod_af,1),aux.opts_geof.nshuffs));
end
