% psg_task_std_scaling: get scaling models, standard to brightness, working memory, standard to grouping
%
%   See also:  RS_AUX_FORCE, RS_READ_COORDDATA.
%
%section to force btc defaults, even if rs_aux_defaults.mat has been created or modified
%
if ~exist('aux_force_filename') aux_force_filename='rs_aux_defaults_btc.mat'; end
auxs_force=struct;
opts_needed={'opts_read','opts_rays','opts_check'};
for k=1:length(opts_needed)
    auxs_force.(opts_needed{k})=rs_aux_force(opts_needed{k},[],aux_force_filename);
end
%
subjs={'BL','MC','ZK'};
opts_geof=struct;
opts_geof.dim_max_in=4;
opts_geof.model_list={'procrustes_noscale_offset','procrustes_scale_offset','affine_offset'};
scaling_ptr=strmatch('procrustes_scale_offset',opts_geof.model_list','exact');
nested_ptr=strmatch('procrustes_noscale_offset',opts_geof.model_list','exact');
opts_geof.if_log=0;
opts_geof.if_fit_summary=0;
gfs=cell(length(subjs),3,2); % subject, task, coord set
cs={'bgca3pt','dgea3pt'};
tasks={'br','wm-1000','gm'};
for isubj=1:length(subjs)
    for ics=1:length(cs)
        auxs=auxs_force;
        auxs.opts_read=setfields(auxs_force.opts_read,{'input_type','if_auto','if_log'},{1,1,0});
        %
        filename_std={strrep('../psg/psg_data/X_coords_*_sess01_10.mat','*',subjs{isubj})};
        filename_std=strrep(filename_std,'X',cs{ics});
        [data_std,aux_std]=rs_read_coorddata(filename_std,auxs);
        disp(sprintf(' %s read',filename_std{1}));
        %
        filename_br={strrep('../psg/psg_data/X_coords_*-br_sess01_10.mat','*',subjs{isubj})};
        filename_br=strrep(filename_br,'X',cs{ics});
        [data_br,aux_br]=rs_read_coorddata(filename_br,auxs);
        disp(sprintf(' %s read',filename_br{1}));
        gfs{isubj,1,ics}=rs_geofit(data_std,data_br,setfield(struct(),'opts_geof',opts_geof));
        %
        filename_wm={strrep('../psg/psg_data/X_coords_*-wm1000_sess01_10.mat','*',subjs{isubj})};
        filename_wm=strrep(filename_wm,'X',cs{ics});
        [data_wm,aux_wm]=rs_read_coorddata(filename_wm,auxs);
        disp(sprintf(' %s read',filename_wm{1}));
        gfs{isubj,2,ics}=rs_geofit(data_std,data_wm,setfield(struct(),'opts_geof',opts_geof));
        %
        filename_gm={strrep('../psg/psg_data/X_coords_*-gm_sess01_10.mat','*',subjs{isubj})};
        filename_gm=strrep(filename_gm,'X',cs{ics});
        [data_gm,aux_gm]=rs_read_coorddata(filename_gm,auxs);
        disp(sprintf(' %s read',filename_gm{1}));
        gfs{isubj,3,ics}=rs_geofit(data_std,data_gm,setfield(struct(),'opts_geof',opts_geof));
    end %isubj
end
for idim=3:4
    for itask=1:length(tasks)
        for ics=1:length(cs)
            disp(sprintf('analysis for dimension %2.0f, %s, %s',idim,tasks{itask},cs{ics}));
            scaling_val=zeros(1,length(subjs));
            scaling_p=zeros(1,length(subjs));
            for isubj=1:length(subjs)
                g=gfs{isubj,itask,ics}{1}.gf{idim,idim};
                scaling_val(isubj)=g.transforms{scaling_ptr}.b;
                scaling_p(isubj)=g.surrogate_count(scaling_ptr,nested_ptr,1)/size(g.d_shuff,2);
            end %isubj
            disp(subjs);
            disp(scaling_val)
            disp(scaling_p)
            
        end %ics
    end %itask
end %idim
