%psg_geomodels_compose_test: test composition of geometric models
%
% See psg_geomodels_compose_check for documentation of options
%
% See also:  PSG_GEOMODELS_APPLY, RS_XFORM_APPLY, GRMSCHMDT, PSG_GEOMODELS_COMPOSE, PSG_GEOMODELS_COMPOSE_CHECK.
%
if_frozen=getinp('1 for frozen random numbers, 0 for new random numbers each time, <0 for a specific seed','d',[-10000 1],1);
if ~exist('comp_class') comp_class='affine';end
if ~exist('npts') npts=20; end
if ~exist('max_cuts') max_cuts=3; end
if ~exist('dimlist_w') dimlist_w=[1 2 5 6 6 6 7 2 1]; end
if ~exist('dimlist_x') dimlist_x=[1 2 5 5 5 6 7 3 3] ; end
if ~exist('dimlist_y') dimlist_y=[1 2 2 3 5 6 4 4 3]; end
if ~exist('dimlist_z') dimlist_z=[1 2 1 2 5 6 4 5 6]; end
if ~exist('max_range') max_range=0.5; end
%
opts=struct;
opts.comp_class=comp_class;
opts.max_cuts=max_cuts;
opts.npts=npts;
opts.dimlist_w=dimlist_w;
opts.dimlist_x=dimlist_x;
opts.dimlist_y=dimlist_y;
opts.dimlist_z=dimlist_z;
opts.max_range=max_range;
%
[errs,trs,details,warnings,opts_used]=psg_geomodels_compose_check(opts);
%
disp('trs')
disp(trs)
disp('details')
disp(details)
fns=fieldnames(errs);
opts
for ifn=1:length(fns)
    err_fn=errs.(fns{ifn});
    disp(sprintf('errs for %20s: max is %12.8f',fns{ifn},max(errs.(fns{ifn})(:))));
    if max(errs.(fns{ifn}(:)))>0.0001
        disp(err_fn);
    end
end
disp(sprintf('warnings: %4.0f',size(warnings,1)));
