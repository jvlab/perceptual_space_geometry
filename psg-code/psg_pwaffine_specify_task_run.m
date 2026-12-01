%psg_pwaffine_specify_task_run:  automated version of psg_pwaffine_specify_task
% and adds comparison of procrustes, scaled procrustes, and affine models
%
%  See also:  PSG_NATCOORDS, RS_GEOFIT, RS_XFORM_APPLY, PSG_PWAFFINE_SPECIFY_TASK.
%
%
dim_model=getinp('dimension to analyze','d',[1 7],4);
if_nat=getinp('1 to use natural coords for cutplanes','d',[0 1],1);
nparams=getinp('number of parameters','d',[1 10],4);
nshuffs=getinp('nshuffs','d',[1 1000],10);
if_frozen=getinp('1 for frozen random numbers, 0 for new random numbers each time, <0 for a specific seed','d',[-10000 1],1);
%
if ~exist('have_model') have_model={'BL','DF','JD','MC','NF','SN','SAW','ZK'}; end
if ~exist('use_avg') use_avg={'BL','NF','SN','SAW','ZK'}; end %use customized average
if ~exist ('coord_sets') coord_sets={'bgca','dgea'}; end
if ~exist('task_pairs') task_pairs={'thr','std';'std','br';'std','wm1000';'std','gm'}; end
if ~exist('qform_path') qform_path='../stim/'; end
if ~exist('setup_path') setup_path='../psg/psg_data/'; end
if ~exist('data_path') data_path=setup_path; end
%
if ~exist('subj_list')
    subj_list=struct;
    subj_list.bgca.thr=have_model;
    subj_list.bgca.std={'BL','MC','NF','SN','SAW','ZK'};
    subj_list.bgca.br={'BL','MC','NF','SN','ZK'};
    subj_list.bgca.wm1000={'BL','MC','ZK'};
    subj_list.bgca.gm={'BL','MC','ZK'};
    %
    subj_list.dgea.thr=have_model;
    subj_list.dgea.std={'BL','MC','NF','SN','ZK'};
    subj_list.dgea.br={'BL','MC','NF','SN','ZK'};
    subj_list.dgea.wm1000={'BL','MC','ZK'};
    subj_list.dgea.gm={'BL','MC','ZK'};
end
%
ar_string={'adj','ref'};
%
ncoord_sets=length(coord_sets);
n_task_pairs=size(task_pairs,1);
for icoord_set=1:ncoord_sets
    coord_set_string=coord_sets{icoord_set};
    for task_pair=1:length(task_pairs)
        task_pair_string=cat(2,task_pairs{task_pair,1},'_to_',task_pairs{task_pair,2});
        s_adj=subj_list.(coord_set_string).(task_pairs{task_pair,1});
        s_ref=subj_list.(coord_set_string).(task_pairs{task_pair,2});
        s_both=cell(0);
        for k=1:length(s_adj)
            if ~isempty(strmatch(s_adj{k},s_ref,'exact'))
                s_both{end+1}=s_adj{k};
            end
        end
        for isubj=1:length(s_both)
            if (if_frozen~=0) 
               rng('default');
               if (if_frozen<0)
                    rand(1,abs(if_frozen));
               end
            else
                rng('shuffle');
            end
            disp('*****************');
            disp(sprintf(' coords %s        task pair %16s   subject %s',coord_set_string,task_pair_string,s_both{isubj}));
            for iar=1:2
                opts_read=struct;
                opts_read.if_auto=1;
                opts_read.if_log=0;
                opts_read.setup_fullname_def=cat(2,setup_path,coord_set_string,'3pt9.mat');
                opts_rays=struct;
                opts_qpred=struct;
                if strcmp(task_pairs{task_pair,iar},'thr') %qform file
                    if ~isempty(strmatch(s_both{isubj},use_avg,'exact'))
                        avg_string='_avg-';
                    else
                        avg_string='_';
                    end
                    qform_fn=cat(2,'btc_allraysfixedb',avg_string,lower(s_both{isubj}),'_100surrs_madj.mat'); %e.g., btc_allraysfixedb_avg-zk_100surrs_madj.mat or btc_allraysfixedb_mc_100surrs_madj.mat  
                    opts_read.input_type=2;
                    opts_qpred.qform_datafile_def=cat(2,qform_path,qform_fn);
                 else %data file
                    opts_read.input_type=1;
                    if strmatch(task_pairs{task_pair,iar},'std')
                        tp_string='';
                    else
                        tp_string=cat(2,'-',task_pairs{task_pair,iar});
                    end
                    opts_read.data_fullnames{1}=cat(2,data_path,coord_set_string,'3pt_coords_',s_both{isubj},tp_string,'_sess01_10.mat'); %e.g., dgea3pt_coords_MC-wm1000_sess01_10.mat
                end %thr or not
                [sets,ds,sas,rayss,opts_read_used]=psg_get_coordsets(opts_read,opts_rays,opts_qpred,1);
                data=struct;
                data.ds=ds;
                data.sas=sas;
                data.sets=sets;
                disp(sprintf('%s file: %s',ar_string{iar},sets{1}.label));
                switch ar_string{iar}
                    case 'adj'
                        data_in_raw=data;
                        %
                        %move rand to origin
                        %
                        rand_ptr=strmatch('rand',data_in_raw.sas{1}.typenames,'exact');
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
                        %find natural coordinates for adjusted dataset
                        %
                        [natcoords,opts_used_natcoords]=psg_natcoords(data_in.ds{1}{dim_model},data_in.sas{1},rayss{1},setfield(struct(),'if_origin',0));
                    case 'ref'
                        data_out=data;
                end %adj or ref
            end %iar

            aux=struct;
            aux.opts_geof.dim_max_in=dim_model;
            aux.opts_geof.dim_max_out=dim_model;
            aux.opts_geof.dimpairs_method='list';
            aux.opts_geof.dimpairs_list=[dim_model dim_model];
            aux.opts_geof.model_list={'procrustes_noscale_offset','procrustes_scale_offset','affine_offset','pwaffine'};
            aux.opts_geof.nshuffs=nshuffs;
            aux.opts_geof.if_log=0;
            aux.opts_geof.if_fit_summary=0;
            for k=1:dim_model
                aux.opts_geof.vcut_specified{k}=double(k==[1:k]); % {[1],[1 0],[1 0 0],[0 0 0 1]}; %change last entry to [0 1 0 0], etc, to cut on other axes
                aux.opts_geof.acut_specified{k}=0;
            end

            %aux.opts_geof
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
                disp(sprintf('if_nat=%1.0f, dim_model=%1.0f: examining cut axis %2.0f in %s',if_nat,dim_model,cut_axis,data_in.sets{1}.label));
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
            %summarize
            mod_pn=strmatch('procrustes_noscale_offset',aux.opts_geof.model_list,'exact'); %pointer to procrustes_noscale_offset
            mod_ps=strmatch('procrustes_scale_offset',aux.opts_geof.model_list,'exact'); %pointer to procrustes_scale_offset
            mod_af=strmatch('affine_offset',aux.opts_geof.model_list,'exact'); %pointer to affine
            mod_pw=strmatch('pwaffine',aux.opts_geof.model_list,'exact'); %pointer to pwaffine
            for cut_axis=1:cut_axis_max
                disp(cat(2,sprintf('cut on dim %3.0f, normal vector specified:',cut_axis),'  ',sprintf('%7.4f ',normal_vecs(cut_axis,:))));
            end
            %procrustes scale affine vs procrustes noscale
            for cut_axis=1:1
                rc=results_cut{cut_axis}{dim_model,dim_model};
                surr_mean=mean(rc.d_shuff(mod_ps,:,mod_pn,1));
                surr_quantile_05=quantile(rc.d_shuff(mod_ps,:,mod_pn,1),.05);
                disp(sprintf('                        d (noscal) %7.5f d (scaled,  cut irrelevant) %7.5f surrogate mean %7.5f counts %5.0f of %5.0f quantile_05 %7.5f',...
                    rc.d(mod_pn),rc.d(mod_ps),surr_mean,rc.surrogate_count(mod_ps,mod_pn,1),aux.opts_geof.nshuffs,surr_quantile_05));
            end
            %affine vs procrustes_scale
            for cut_axis=1:1
                rc=results_cut{cut_axis}{dim_model,dim_model};
                surr_mean=mean(rc.d_shuff(mod_af,:,mod_ps,1));
                surr_quantile_05=quantile(rc.d_shuff(mod_af,:,mod_ps,1),.05);
                disp(sprintf('                        d (scaled) %7.5f d (affine,  cut irrelevant) %7.5f surrogate mean %7.5f counts %5.0f of %5.0f quantile_05 %7.5f',...
                    rc.d(mod_ps),rc.d(mod_af),surr_mean,rc.surrogate_count(mod_af,mod_ps,1),aux.opts_geof.nshuffs,surr_quantile_05));
            end
            %piecwise affine vs affine
            for cut_axis=1:cut_axis_max
                rc=results_cut{cut_axis}{dim_model,dim_model};
                surr_mean=mean(rc.d_shuff(mod_pw,:,mod_af,1));
                surr_quantile_05=quantile(rc.d_shuff(mod_pw,:,mod_af,1),.05);
                disp(sprintf('cut on dim %3.0f %s:  d (affine) %7.5f d (pwaffine, cut specified) %7.5f surrogate mean %7.5f counts %5.0f of %5.0f quantile_05 %7.5f',...
                    cut_axis,labels{cut_axis},rc.d(mod_af),rc.d(mod_pw),surr_mean,rc.surrogate_count(mod_pw,mod_af,1),aux.opts_geof.nshuffs,surr_quantile_05));
            end
       end %isubj
    end %task pair
end %coord set
