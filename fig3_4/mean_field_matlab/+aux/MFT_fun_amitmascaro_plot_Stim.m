function MFT_fun_amitmascaro_plot_Stim(tmpv)
options_main=tmpv;


utils.v2struct(options_main);
ncueset=1;
if cue_mode
    if iscell(cueset)
        ncueset=numel(cueset{1});
    else
        ncueset=numel(cueset);
        cueset={cueset};
    end
elseif any(strcmp(fieldnames(options_main),'InhDensity'))
    ncueset=numel(InhDensity);
    cueset=repmat({1:numel(InhDensity)},1,ncueset);
end
values=repmat(struct('X0',[],'Y0',[],'force',[]),ncueset,numel(stimset));

% plot separately
GainTF=NaN(ncueset,numel(stimset)); % gain of transfer function
for i_c=1:ncueset
    %     cue=cueset(i_c);
    if cue_mode
        for i=1:numel(cue.cue_option); cue.cue_value{i}=cueset{i}(i_c); options_main.cue.cue_value{i}=cueset{i}(i_c); end
    elseif any(strcmp(fieldnames(options_main),'InhDensity'))
        options_main.InhDensity=tmpv.InhDensity{i_c};
    end
    options_main.extra=tmpv.extra{i_c};
    for i_J=1:numel(stimset)
        aux.MFT_preamble;
        Jplus=options_main.Jplus;
        save(paramsfile,'Jplus','-append');
        flg.all_mode=0;
        StimHeight=stimset(i_J);
        save(paramsfile,'StimHeight','-append');
        nn=6;
        Files=auxMFT.File_Info_MFT(nn,p,flg);
        filesave=[Files.file_amitmascaro '' extra '_results.mat'];
        load(filesave);
        utils.v2struct(OUT);
        nbins_grid=[length(nu_grid(1).focus),length(nu_grid(2).focus)];
        %% PLOT
        numfig=10;
        x1=nu_grid(1).focus; %x1=x1-diff(x1(1:2));
        x2=nu_grid(2).focus; %x2=x2-diff(x2(1:2));
        % ENERGY & FORCE
        % find values of nu_out=phi(nu_in) at each point
        force=OUT.nu_out-OUT.nu_in; % dim= [2D components,x1,x2]
        % energy0=atan(squeeze(sum(temp_diff.^2,1)));
        energy0=(squeeze(sum((force.^2),1)));
        % stable states
        [nstates,~]=size(OUT.StableStates); % states
        indselective=find(abs(OUT.StableStates(:,1)-OUT.StableStates(:,2))>0);% find state with one active cluster
        indspont=find(abs(OUT.StableStates(:,1)-OUT.StableStates(:,2))<10^(-5));% find state with two active clusters
        if ~isempty(indselective)
            ratesel=OUT.StableStates(indselective,1:2);
            % find grid point for stable state
            [Y1,indx1]=min(abs(x1-ratesel(1)));
            [Y2,indx2]=min(abs(x2-ratesel(2)));
        elseif ~isempty(indspont)
            ratesel=OUT.StableStates(indspont,1:2);
            % find grid point for stable state
            [Y1,indx1]=min(abs(x1-ratesel(1)));
            [Y2,indx2]=min(abs(x2-ratesel(2)));
        end
        % find energy minimum in the vicinity (within 3Hz) of the fixed point
        indrange=round(2/diff(x1(1:2)));
        indsearch1=max(indx1-indrange,1):min(indx1+indrange,numel(x1));
        indsearch2=max(indx2-indrange,1):min(indx2+indrange,numel(x2));
        localenergy=energy0(indsearch1,indsearch2);
        [Ymin,indmin]=min(localenergy(:));
        [I,J] = ind2sub(size(localenergy),indmin);
        indsearch1=indsearch1(I); indsearch2=indsearch2(J);
        % scan trajectory up and down from the fixed point
        scan=struct('path_ind',[],'landscape',[]);
        scan.path_ind=NaN(2,nbins_grid(2));
        scan.path_ind(2,:)=1:nbins_grid(2); % rows=x1 and x2 components; columns= indices along trajectory
        indx2new=indsearch2;
        scan.path_ind(1,indsearch1)=indsearch2;
        scan.landscape(indsearch1)=energy0(indsearch1,indsearch2);
        % scan from fixed point to upper boundary
        for i1=indsearch1+1:nbins_grid(1)
            % keep search local
            indsearch2new=max(indx2new-indrange,1):min(indx2new+indrange,numel(x2));
            [val,indv]=min(energy0(i1,indsearch2new));
            scan.landscape(i1)=val;
            scan.path_ind(1,i1)=indsearch2new(indv);
            indx2new=indsearch2new(indv);
        end
        % scan from fixed point to middle
        indx2new=indsearch2;
        for i1=fliplr(1:indsearch1-1)
            % keep search local
            indsearch2new=max(indx2new-indrange,1):min(indx2new+indrange,numel(x2));
            [val,indv]=min(energy0(i1,indsearch2new));
            scan.landscape(i1)=val;
            if indsearch2new(indv)>i1
                break
            end
            scan.path_ind(1,i1)=indsearch2new(indv);
            indx2new=indsearch2new(indv);
        end
        % remove boundary values
        indboundary=find(scan.path_ind(1,:)==1,1,'first');
        if ~isempty(indboundary)
%             indextra=max(indboundary-indsearch1);%,indboundary-indsearch2);
            indextra=max(indboundary-indsearch1);%,indboundary-indsearch2);
            indremove=size(scan.path_ind,2)-indboundary+1;
            if indboundary<size(scan.path_ind,2) && indextra>1
                if indremove>0
                    scan.path_ind(:,end-round(indremove/2):end)=[];
                end
            end
        end
        % switch when path intersects diagonal
        % switch at the first diagonal contact coming down from the fixed point; min(abs(...)) picked the
        % lowest-rate diagonal point, so a path riding the ridge drew a spurious central well
        ind2=find(abs(scan.path_ind(1,:)-scan.path_ind(2,:))<=1,1,'last'); % switch index on nu1
        path_ind=[flipud(fliplr(scan.path_ind(:,ind2+1:end))) scan.path_ind(:,ind2:end)];
        %         landscape=[flipud(fliplr(scan.landscape(:,ind2+1:end))) scan.landscape(:,ind2:end)];
        npoints=size(path_ind,2)-1;
        % trajectory direction at each step
        dx=diff([x1(path_ind(1,:)); x2(path_ind(2,:))],1,2); % rows=x1 and x2 components; columns= indices along trajectory ODD
        dx_norm=dx./repmat(sqrt(sum(dx.^2,1)),2,1); % normalized trajectory vector
        deltax=sqrt(sum(dx.^2,1)); % trajectory increment EVEN
        path_length=cumsum([0 sum(deltax,1)]); % trajectory distance between midbins
        path_length=mean([path_length(1:npoints); path_length(2:npoints+1)],1);
        
        
        % projection of force onto trajectory
        ind_force=sub2ind(nbins_grid,path_ind(1,:),path_ind(2,:));
        f2=squeeze(force(1,:,:));
        f1=squeeze(force(2,:,:));
        force_comp=[f1(ind_force); f2(ind_force)];
        % average consecutive points to get force in midbin
        force_comp=[mean([force_comp(1,1:npoints); force_comp(1,2:npoints+1)],1);...
            mean([force_comp(2,1:npoints); force_comp(2,2:npoints+1)],1)];
        force_path=dot(force_comp,dx_norm); % force projected on trajectory
        % energy
        energy_path=NaN(1,npoints);
        for i=1:npoints
            energy_path(i)=force_path(1:i)*deltax(1:i)';
        end
        
        %--------
        % PLOT 1: Amit-Mascaro potential
        %--------
        figure(numfig); numfig=numfig+1; clf; hold on;
        %         energy=log(0.5+energy0);
        energy=log(0.5+energy0);
        Z=energy;
        Cmin=min(min(Z));
        Cmax=max(max(Z));
        imagesc(x1,x2,Z); axis xy;
        colormap jet
        caxis([Cmin, Cmax]);
        % equal energy contour
        % contour(x1,x2,energy);
        % force
        % subsample x1 and x2 at 1Hz
        [~,ind11]=min(abs(x1-10));
        [~,ind22]=min(abs(x1-12));
        binstep=ind22-ind11+1;
        x1_arrow=x1(1:binstep:end);
        x2_arrow=x2(1:binstep:end);
        f1_arrow=f1(:,1:binstep:end);
        f1_arrow=f1_arrow(1:binstep:end,:);
        f2_arrow=f2(:,1:binstep:end);
        f2_arrow=f2_arrow(1:binstep:end,:);
        [X1,X2] = meshgrid(x1_arrow,x2_arrow);
        h=quiver(X1,X2,f1_arrow,f2_arrow);
        set(h,'color','k','linewidth',1.5,'MaxHeadSize',0.4);
        
        % % trajectory
        plot(x1(path_ind(1,:)),x2(path_ind(2,:)),'w','linewidth',2);
        
        if 0
            % fixed points
            for i_fp=1:size(StableStates,1)
                a=StableStates(i_fp,ind_focus);
                if (a(1)>=x1(1) && a(1)<=x1(end)) && (a(2)>=x2(1) && a(2)<=x2(end))
                    plot(a(1),a(2),'x','color','r','markersize',10,'linewidth',3);
                end
                % symmetric fixed point
                if (a(2)>=x1(1) && a(2)<=x1(end)) && (a(1)>=x2(1) && a(1)<=x2(end))
                    plot(a(2),a(1),'x','color','r','markersize',10,'linewidth',3);
                end
            end
        end
        % colormap gray;
        % colormap(1-colormap);
        t=colorbar; get(t,'ylabel');
        set(get(t,'ylabel'),'String', 'Energy = log\Sigma_i(\nu_i^{in}-\nu_i^{out} )^2');
        hold off
        xlab='\nu_2 [spks/s]';
        ylab='\nu_1 [spks/s]';
        tt=sprintf('J+=%g',Jplus);
        fntsz=15;
        utils.figset(gca,xlab,ylab,tt,fntsz);
        
        filepdf=[Files.file_amitmascaro '' extra 'energy2D.pdf'];
        saveas(gcf,filepdf,'pdf');
        
        %%
        %--------
        % PLOT 2: transfer function
        %--------
        
        binwidth=4;
        [path_length, force_path]=utils.gaussfilt(path_length,force_path,2*binwidth,0);
        [path_length, energy_path]=utils.gaussfilt(path_length,energy_path,binwidth,0);
        Y0=energy_path-min(energy_path);
        X0=path_length;
        % regularize parts with double values of Y0
        ind0=diff(X0)==0;
        Y0(ind0)=[]; X0(ind0)=[]; force_path(ind0)=[];
        
        figure(numfig); numfig=numfig+1; clf; hold on;
        indx=sub2ind(size(nu_in),ones(1,numel(path_ind(2,:))),path_ind(1,:),path_ind(2,:));
        indy=sub2ind(size(nu_out),ones(1,numel(path_ind(2,:))),path_ind(1,:),path_ind(2,:));
        x1=fliplr(squeeze(nu_in(indx))); y1=fliplr(squeeze(nu_out(indy)));
        
        % regularize choppiest parts
        disty=x1-y1;
        ind0=diff(x1)==0;
        disty(ind0+1)=mean([disty(ind0),disty(ind0+1)]);
        disty(ind0)=[]; x1(ind0)=[];
        y1=x1-disty;
        % fit polynomialc
        p = polyfit(x1,y1,7);
        % PLOT
        subplot(2,1,1); % force
        plot(x1,y1,'g','linewidth',1); hold on;
        y1=polyval(p,x1);
        h(1)=plot(x1,polyval(p,x1),'b','linewidth',2);
        hold on;
        line([x1(1) x1(end)],[x1(1) x1(end)],'linestyle','--','color','k');
        utils.figset(gca,'\nu [spk/s]','\phi(\nu) [spk/s]','Transfer ftc.',15);
        
        subplot(2,1,2); % force
        disty=x1-polyval(p,x1);
        h(1)=plot(x1,-x1+y1,'b','linewidth',2);
        hold on;
        line([x1(1) x1(end)],[0 0],'linestyle','--','color','k');
        %         legend(h,'force');
        utils.figset(gca,'\nu [spk/s]','\phi(\nu)-\nu [spk/s]','Force',15);
        %         % gain calculation
        disty=x1-y1;
        absdisty0=abs(disty);
        % add point at 0:
        x1=[0 x1]; y1=[0,y1]; 
        [indforce, forcepeak]=utils.peakseek(-absdisty0); % closest points to diagonal (ideally, the intersection points)
        if numel(indforce)==2; indforce=[1,indforce]; end
        if numel(indforce)>=2
            % take first and last peaks
            interx=indforce(1):indforce(end);
            [indforcemax, forcepeakmax]=utils.peakseek(absdisty0(interx)); % max
            if numel(indforcemax)>=2 % keep only two largest
                [B,Imax] = maxk(forcepeakmax,2); %returns the k largest elements of A.
                Imax=sort(Imax);
                indgain=interx(indforcemax(Imax));
                GainTF(i_c,i_J)=(diff(y1(indgain)))/(abs(diff(x1(indgain))));
            end
            
        end
        filepdf=[Files.file_amitmascaro '' extra 'phi.pdf'];
        saveas(gcf,filepdf,'pdf');        
        
        
        %--------
        % PLOT 2: 1D potential
        %--------
        figure(numfig); numfig=numfig+1; clf; hold on;
        % Gaussian-smoothed path energy; a degree-20 polyfit overshoots on flat-topped barriers
        % and draws spurious central wells
        Yval=Y0;
        h=plot(X0,Y0,'g'); hold on;
        h=plot(X0,Yval,'k'); hold on;
        set(h,'linewidth',2);
        ylim([min(Y0) max(Y0)*1.1]);
        % plot(X0,force_path);
        utils.figset(gca,'Firing rate [spk/s]','Energy = \int[\nu-\phi(\nu)] ','Potential',15);
        % save
        filepdf=[Files.file_amitmascaro '' extra 'energy1D.pdf'];
        saveas(gcf,filepdf,'pdf');
        
        % store values
        values(i_c,i_J).X0=X0;
        values(i_c,i_J).Y0=Yval;
        p = polyfit(X0,force_path,9);
        pathval=polyval(p,X0);
        values(i_c,i_J).force=-pathval;
        if isfield(OUT,'valley'); values(i_c,i_J).valley=OUT.valley; end % results from before MFT_valley_rate lack it

    end
end

if numel(values)==1
    return;
end
%% overlay plots
%--------
% PLOT overlay potentials and transfer function for different parameters
%--------
if 0%any(cueset==0.05)
    cueset(end)=[];
end

figure(numfig); numfig=numfig+1; clf; hold on;
nplot=max(ncueset*numel(stimset),10);
colors=utils.distinguishable_colors(nplot);
TypePlot={'Y0','force'}; TitlePlot={'Energy = \int[\nu-\phi(\nu)] ','\phi(\nu)-\nu'};
figure(numfig); numfig=numfig+1; clf; hold on;

% 1. Define the specific colors from the image
% Dark Orange, Light Orange, Grey
% custom_colors = [
%     0.50, 0.50, 0.50   % Grey
%     1.00, 0.80, 0.55;  % Light Orange
%     0.95, 0.50, 0.15;  % Dark Orange
% ];
r = linspace(0.50, 0.95, ncueset)';
g = linspace(0.50, 0.50, ncueset)';
b = linspace(0.50, 0.15, ncueset)';
my_palette = [r, g, b];

nplot = max(ncueset * numel(stimset), 10);
TypePlot = {'Y0', 'force'}; 

for i_plot = 1:1 % Focusing on the Energy plot
    legs = [];
    plot_cnt = 0;
    
    for i_J = 1:numel(stimset)
        for i_c = 1:ncueset
            plot_cnt = plot_cnt+1;
            X0 = values(i_c,i_J).X0;
            Y0 = values(i_c,i_J).(TypePlot{i_plot});
            
            % 2. Plot with increased Linewidth
            h(plot_cnt) = plot(X0, Y0, 'LineWidth', 4); 
            
            % 3. Assign colors based on index (cycling through our custom palette)
            color_idx = mod(plot_cnt-1, size(my_palette,1)) + 1;
            set(h(plot_cnt), 'Color', my_palette(color_idx, :));
        end
    end
    
    % 4. Style the Axes to match the reference
    ax = gca;
    box off;                         % Remove top and right outlines
    ax.LineWidth = 2;                % Thicker axis lines
    ax.TickDir = 'out';              % Ticks point outwards
    ax.FontSize = 30;                % Large numbers on axes
    
    if options_main.Opt == "InhNet"
        % InhNet
        xlim([0 200]); 
        ylim([0 60]);
        xticks([0 100 200]);
        yticks([0 30 60]);
    elseif options_main.Opt == "DisNet"
        %DisNet
        xlim([0 120]); 
        ylim([0 60]);
        xticks([0 60 120]);
        yticks([0 30 60]);
    end
    
    % 5. Labels with large font sizes
    xlabel('Firing rate [Hz]', 'FontSize', 48, 'FontName', 'Arial');
    ylabel('Energy', 'FontSize', 48, 'FontName', 'Arial');

end

% Improve export quality
set(gcf, 'Color', 'w'); % White background
filepdf = [Files.paperenergy 'potentials1D_summary.pdf'];
exportgraphics(gcf, filepdf, 'ContentType', 'vector');

%--------
% PLOT overlay potentials vs firing rate of cluster 1 (aux.MFT_valley_rate): the left well is the
% low state, the right well the high state, both at their actual rates
%--------
if isfield(values,'valley')
    figure(numfig); numfig=numfig+1; clf; hold on;
    plot_cnt = 0; ymax = 0; xmax = 0;
    for i_J = 1:numel(stimset)
        for i_c = 1:ncueset
            plot_cnt = plot_cnt+1;
            V = values(i_c,i_J).valley;
            if isempty(V); continue; end
            color_idx = mod(plot_cnt-1, size(my_palette,1)) + 1;
            % stop each wall where it first rises above the barrier between the wells
            [~,il] = min(abs(V.nu1-V.nu_low)); [~,ih] = min(abs(V.nu1-V.nu_high));
            Eb = max(V.E(il:ih));
            i1 = find(V.E(1:il)>Eb, 1, 'last'); if isempty(i1); i1 = 1; end
            i2 = ih-1+find(V.E(ih:end)>Eb, 1, 'first'); if isempty(i2); i2 = numel(V.E); end
            plot(V.nu1(i1:i2), V.E(i1:i2), 'LineWidth', 4, 'Color', my_palette(color_idx,:));
            % mark the wells: low- and high-state rates
            plot([V.nu_low V.nu_high], [0 0], 'o', 'MarkerSize', 14, 'MarkerFaceColor', my_palette(color_idx,:), 'MarkerEdgeColor', 'none');
            ymax = max(ymax, Eb); xmax = max(xmax, V.nu1(i2));
        end
    end
    xlim([0 xmax]); ylim([0 1.05*ymax]);
    ax = gca;
    box off;
    ax.LineWidth = 2;
    ax.TickDir = 'out';
    ax.FontSize = 30;
    xlabel('Firing rate of cluster 1 [Hz]', 'FontSize', 48, 'FontName', 'Arial');
    ylabel('Energy', 'FontSize', 48, 'FontName', 'Arial');
    set(gcf, 'Color', 'w');
    exportgraphics(gcf, [Files.paperenergy 'potentialsRate_summary.pdf'], 'ContentType', 'vector');
end

%%
%------------------------------------------------
% PROBABILITY OF SEL CLUSTER ACTIVATION, NON SEL CLUSTER INACTIVATION
%------------------------------------------------
% PLOT probabilities
%--------
% activation of selective cluster: jump the barrier from high to low

flg.stim_mode=1;
res=struct();
if flg.stim_mode
    Delta_nonsel2sel=NaN(ncueset,numel(stimset)); 
    Delta_sel2nonsel=NaN(ncueset,numel(stimset)); 
    
    for i_J=1:numel(stimset)
        for i_c=1:ncueset
            X0=values(i_c,i_J).X0;
            Y0=values(i_c,i_J).Y0;
            force_path=-values(i_c,i_J).force;            
            [indmin, Ymin]=utils.peakseek(-Y0);

            if numel(indmin)<2
                indbarrier1=find(sign(force_path(2:end).*force_path(1:end-1))<0); 
                if numel(indbarrier1)==3
                    Ymin=-Y0(indmin)'; indmin=indbarrier1;
                end
            end
            
            if numel(indmin)>=2
                ind_high=1;
                ind_low=numel(indmin);
                Ymin_high=Y0(indmin(ind_high));
                Ymin_low=Y0(indmin(ind_low));
                if ind_high<ind_low
                    indlow2high=indmin(ind_high):indmin(ind_low);
                else
                    indlow2high=indmin(ind_low):indmin(ind_high);
                end
                [indbarrier, Ybarrier]=utils.peakseek(Y0(indlow2high)); 
                
                Ypeak=NaN;
                if ~isempty(Ybarrier)
                    Ypeak=max(Ybarrier); 
                end
                Eplus=Ypeak-Ymin_high;
                Eminus=Ypeak-Ymin_low;
                Delta_nonsel2sel(i_c,i_J)=Eplus;
                Delta_sel2nonsel(i_c,i_J)=Eminus;
            end
        end
    end
    res=struct('Gain',GainTF,'Delta',Delta_nonsel2sel,'cueset',cueset);
    
    if numel(stimset)==1 && StimHeight==0
        % --- CUE ONLY MODE ---
        LocalColorFactor = (1:ncueset) / ncueset; 
        if ~exist('legs', 'var') || isempty(legs); plot_legs = arrayfun(@(x) sprintf('Cue %d', x), 1:ncueset, 'UniformOutput', false); else; plot_legs = legs; end
        
        figs_to_style = [numfig, numfig+1];
        for fig_idx = 1:2
            figure(figs_to_style(fig_idx)); clf; hold on;
            if fig_idx == 1
                % Barrier Height
                plot(1:ncueset,Delta_nonsel2sel,'-','color','k','linewidth',3);
                for i=1:numel(Delta_nonsel2sel)
                    h(i)=plot(i,Delta_nonsel2sel(i),'.','color',my_palette(i,:),'markersize',60);
                end
                ylabel('Energy barrier', 'FontSize', 48, 'FontName', 'Arial');

                if options_main.Opt == "InhNet"
                    % InhNet
                    ylim([35 56]);
                    yticks([35 45 55]);
                elseif options_main.Opt == "DisNet"
                    ylim([4 55]);
                    yticks([5 30 55]);
                end
                
                % Optional: Set ticks to match the limits
                % --- Filename for Barrier Height ---
                current_file = [Files.file_amitmascaro '' extra 'BarrierHeight_ongoing_summary.pdf'];
            else
                % Gain
                plot(1:ncueset,GainTF,'-','color','k','linewidth',3);
                for i=1:numel(GainTF)
                    h(i)=plot(i,GainTF(i),'.','color',my_palette(i,:),'markersize',60);
                end
                ylabel('Gain', 'FontSize', 48, 'FontName', 'Arial');
                % --- Filename for Gain ---
                current_file = [Files.paperenergy '' extra 'Gain_ongoing_summary.pdf'];
            end
            
            % --- Apply requested Axis Styling ---
            ax = gca;
            box off;
            ax.LineWidth = 2;
            ax.TickDir = 'out';
            ax.FontSize = 30;
            xlabel('Modulation strength', 'FontSize', 48, 'FontName', 'Arial');
            legend(h, plot_legs, 'fontsize', 15, 'Box', 'off');

            % ==========================================
            % ADD SAVING FUNCTION HERE
            % ==========================================
            saveas(gcf, current_file, 'pdf');
            % fprintf('Saved: %s\n', current_file); 
        end
        numfig = numfig + 2;
    end

    try
        if abs(StimHeight)>0
            figure(numfig); numfig=numfig+1; clf; hold on; h=[];
            StimColorFactor = (1:numel(stimset)) / numel(stimset);
            LineStyle={'-','--'};
            
            for i_c=1:ncueset
                % Trend lines (Grey and Light Orange)
                h(i_c)=plot(stimset,Delta_nonsel2sel(i_c,:),'color',my_palette(i_c,:),'linewidth',4,'linestyle',LineStyle{i_c}); 
                plot(stimset,Delta_sel2nonsel(i_c,:),'color',my_palette(i_c,:),'linewidth',4,'linestyle',LineStyle{i_c}); 
                
                % Scatter points (Dark Orange)
                for i_J=1:numel(stimset)
                    plot(stimset(i_J),Delta_nonsel2sel(i_c,i_J),'.','color',my_palette(i_c,:)*StimColorFactor(i_J),'markersize',80);
                    plot(stimset(i_J),Delta_sel2nonsel(i_c,i_J),'.','color',my_palette(i_c,:)*StimColorFactor(i_J),'markersize',80);
                end
            end
            
            % --- Apply requested Axis Styling ---
            ax = gca;
            box off;
            ax.LineWidth = 2;
            ax.TickDir = 'out';
            ax.FontSize = 30;
            xlabel('stim (% baseline)', 'FontSize', 48, 'FontName', 'Arial');
            ylabel('Energy barrier', 'FontSize', 48, 'FontName', 'Arial');
            
            if exist('legs','var'); legend(h,legs,'location','northeast','fontsize',15,'Box','off'); end
            saveas(gcf,[Files.paperenergy '' extra 'BarrierHeight_evoked_summary.pdf'],'pdf');
        end
    catch
        warning('Plotting failed in evoked section.');
    end
end
save([Files.paperenergy '.mat'],'res');
