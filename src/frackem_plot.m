function frackem_plot(r)
% FracKEM and ground truth only; rate units and per-frame common color scale.
out=r.output_dir;visible=r.config.figure_visible;shape=size(r.model);frames=r.selected_frames;
fig=figure('Visible',visible,'Color','w','Position',[100 100 740 950]);
for j=1:3
    f=frames(j);vmax=max(r.truth(:,f)/r.dt_minutes(f));
    for col=1:2
        ax=subplot(3,2,(j-1)*2+col);
        if col==1,x=r.truth(:,f);name='True';else,x=r.X(:,f);name='FracKEM';end
        imagesc(ax,reshape(x/r.dt_minutes(f),shape),[0 vmax]);axis(ax,'image','off');
        title(ax,sprintf('%s | Frame %d',name,f));
    end
end
colormap(fig,'hot');
print(fig,fullfile(out,'reconstruction_F2_F12_F24.png'),'-dpng','-r180');
if strcmp(visible,'off'),close(fig);end
end
