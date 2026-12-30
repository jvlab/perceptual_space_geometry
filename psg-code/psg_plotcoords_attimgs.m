function opts_used=psg_disp_attimg(imgs,aux_disp_out,opts)
% opts_used=psg_disp_attimg(imgs,aux_disp_out,opts) attaches images as labels to a visualization of a coordinate set
%
% input:
%   imgs: cell array, one for each image, 2-dimensional
%   aux_disp_out, the auxiliary output from rs_disp_coordsets.  Required fields:
%     coords_plotted{img_subp,img_set}
%     callouts_plotted{img_subp,img_set}
%     opts_disp.coord_groups
%     opts_disp.axis_handles
%   opts:
%     img_subp: which subplot to attach images to, default is 1
%     img_set: which record in the subplot to attach images to; default is 1
%     img_view: view orientation, [azimuth elevation], defaults to [-37.5 30]
%     img_att_point: 'center','nearest','x-axis': where the frame of the image meets the callout, default is 'center'
%     img_tilt: angle (deg) to tilt the image; default is 60
%     img_size: size of image, in plotting units; default is 1
%     img_frame:1 to frame the image; default is 1
%     colormap: color map for display; default is 'gray'
%     clim: range for color map; default is [0 1]
%     if_debug: 1 to debug; default is 0
%    
%  See also: MATER_SIMSPACE_PLOT_RS, RS_DISP_COORDSETS.
%
opts=filldefault(opts,'img_subp',1);
opts=filldefault(opts,'img_set',1);
opts=filldefault(opts,'img_view',[-37.5 30]);
opts=filldefault(opts,'img_att_point','center');
opts=filldefault(opts,'img_tilt',60);
opts=filldefault(opts,'img_size',1);
opts=filldefault(opts,'img_frame',1);
opts=filldefault(opts,'colormap','gray');
opts=filldefault(opts,'clim',[0 1]);
opts=filldefault(opts,'if_debug',0);
%
opts_used=opts;
%
ah=aux_disp_out.opts_disp.axis_handles; %get axis handles
axes(ah{opts.img_subp}) %go to target plot
hold on
ci=aux_disp_out.opts_disp.coord_groups(opts.img_subp,:);
%
callouts_plotted_all=aux_disp_out.callouts_plotted{opts.img_subp,opts.img_set};
coords_plotted_all=aux_disp_out.coords_plotted{opts.img_subp,opts.img_set};
n_stims=length(imgs);
%
img_xy=[4 10]; %for debugging
img_xyvals=cell(1,2);
%
for k=1:n_stims
    callouts_plotted=callouts_plotted_all(k,:);
    coords_plotted=coords_plotted_all(k,:);
    coords=callouts_plotted;
    %
    switch opts.img_att_point
        case 'center'
            img_off=[0 0];
        case {'x-axis','nearest'}
            callout_vec=callouts_plotted-coords_plotted;
            maj_dir=1+double(abs(callout_vec(2))>abs(callout_vec(1))); %2 if y displacement is greater than x, 1 otherwise
            img_off(maj_dir)=sign(callout_vec(maj_dir))*(opts.img_size/2);
            min_dir=3-maj_dir;
            img_off(min_dir)=sign(callout_vec(min_dir))*(4/pi)*atan(abs(callout_vec(min_dir)/callout_vec(maj_dir)))*(opts.img_size/2); %frame meets callout according to slope of callout_vec
            if strcmp(opts.img_att_point,'x-axis')
                img_off(2)=opts.img_size/2;
            end
    end
    hinge=callouts_plotted;
    img_tilt_cos=cos(opts.img_tilt*pi/180);
    img_tilt_sin=sin(opts.img_tilt*pi/180);
    %frame around image prior to transform
    xframe_orig=coords(1)+[-1 -1 1 1 -1]*opts.img_size/2+img_off(1);
    yframe_orig=coords(2)+[-1 1 1 -1 -1]*opts.img_size/2+img_off(2);
    zframe_orig=repmat(coords(3),1,5);
    %
    if opts.img_frame
        %rotate in matlab's xz-plane about hinge
        %
        xframe=xframe_orig;
        yframe=hinge(2)+(yframe_orig-hinge(2))*img_tilt_cos+(zframe_orig-hinge(3))*img_tilt_sin;
        zframe=hinge(3)+(yframe_orig-hinge(2))*img_tilt_sin+(zframe_orig-hinge(3))*img_tilt_cos;
        plot3(xframe,yframe,zframe,'k');
    end
    %
    if opts.if_debug
        z=0.1*randn(img_xy);
    else
        img_xy=size(imgs{k});
        z=imgs{k};
    end
    %
    img_xyvals{1}=linspace(min(xframe_orig(:)),max(xframe_orig(:)),img_xy(1));
    img_xyvals{2}=linspace(min(yframe_orig(:)),max(yframe_orig(:)),img_xy(2));
    %
    xvals_orig=repmat(img_xyvals{1},   [length(img_xyvals{2}),1]);
    yvals_orig=repmat(img_xyvals{2}(:),[1 length(img_xyvals{1})]);
    zvals_orig=repmat(coords(3),img_xy)';
    %rotate in matlab's xz-plane about hinge
    %
    xvals=xvals_orig;
    yvals=hinge(2)+(yvals_orig-hinge(2))*img_tilt_cos+(zvals_orig-hinge(3))*img_tilt_sin;
    zvals=hinge(3)+(yvals_orig-hinge(2))*img_tilt_sin+(zvals_orig-hinge(3))*img_tilt_cos;
    surf(xvals,yvals,zvals,z');
    shading flat;
end
set(gca,'view',opts.img_view);
%
if opts.if_debug
    set(gca,'CLim',[-0.2 0.2]);
else
    set(gca,'CLim',opts.clim);
end
colormap(opts.colormap);
legend off;
% 
return
