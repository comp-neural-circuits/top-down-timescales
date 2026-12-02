% Energy along the switching path as a function of the firing rate of cluster 1.
% Same construction as the 1D potential in MFT_fun_amitmascaro_plot_Stim (valley of |nu_out-nu_in|^2,
% energy = line integral of the force), but the valley is traced continuously instead of on the
% nbins_grid lattice: starting at the selective state (cluster 1 high, cluster 2 low), nu1 is stepped
% finely and at each step nu2 is the minimum of |F|^2 over a fine local strip (MFT_RATE_eff). The
% wells therefore sit exactly at the low- and high-state rates.
% Towards the barrier the valley either crosses the diagonal (path cut there) or turns and slides
% along the ridge (nu2 starts to decrease); in that case it is cut at the turning point (a,b) and joined
% to its mirror (b,a) by a straight segment across the diagonal, so nu1 stays monotonic along the path.
% INPUT: Params0 = reduced parameters (ind_focus=1:2) as in MFT_fun_amitmascaro_run_Stim_quench
%        ni_sel = selective fixed point [nu1 nu2 others], nu_edge = upper end of nu1
% OUTPUT: V.nu1, V.nu2 along the path, V.E energy (min 0), V.nu_low, V.nu_high

function V=MFT_valley_rate(Params0,ni_sel,nu_edge,flg)

K=61; w=0.4; % strip: K log-spaced nu2 values within exp(+-w) of the previous minimum
up=track(exp(linspace(log(ni_sel(1)),log(nu_edge),40)),ni_sel,Params0,flg,K,w,0);
[dn,rest]=track(exp(linspace(log(ni_sel(1)),log(ni_sel(2)),300)),ni_sel,Params0,flg,K,w,1);
R=[flipud(dn); up(2:end,:)];      % [nu1 nu2 F1 F2] from the cut point to the upper edge
L=flipud(R(:,[2 1 4 3]));         % mirror: cluster 2 high
a=R(1,1); b=R(1,2);
if a>b % turned before the diagonal: straight segment (b,a) -> (a,b), endpoints excluded
    t=linspace(0,1,23)'; t=t(2:end-1);
    S=[b+t*(a-b), a+t*(b-a), NaN(numel(t),2)];
    for k=1:numel(t)
        g=repmat(struct('focus',[]),1,2); g(1).focus=S(k,1); g(2).focus=S(k,2);
        O=aux.MFT_RATE_eff(rest,Params0,g,flg);
        S(k,3:4)=reshape(O.nu_out-O.nu_in,1,2); rest=reshape(O.rates_eff,1,[]);
    end
    P=[L; S; R];
else                              % on the diagonal: L ends where R starts
    P=[L(1:end-1,:); R];
end
dl=diff(P(:,1:2)); Fm=(P(1:end-1,3:4)+P(2:end,3:4))/2;
E=[0; -cumsum(sum(Fm.*dl,2))];
V=struct('nu1',P(:,1),'nu2',P(:,2),'E',E-min(E),'nu_low',ni_sel(2),'nu_high',ni_sel(1));

end

function [T,rest]=track(nu1set,ni_sel,Params0,flg,K,w,to_barrier)
% follow the valley over nu1set; with to_barrier, stop where it crosses the diagonal (interpolated onto
% it) or where nu2 starts to decrease (returned up to the turning point)
nu2=ni_sel(2); rest=ni_sel(3:end); T=NaN(numel(nu1set),4);
for k=1:numel(nu1set)
    g=repmat(struct('focus',[]),1,2);
    g(1).focus=nu1set(k); g(2).focus=nu2*exp(linspace(-w,w,K));
    O=aux.MFT_RATE_eff(rest,Params0,g,flg);
    f=reshape(O.nu_out-O.nu_in,2,K);
    [~,j]=min(sum(f.^2,1));
    if to_barrier && k>1 && g(2).focus(j)<T(k-1,2) % turned: keep up to the previous point
        T=T(1:k-1,:); break
    end
    nu2=g(2).focus(j); rest=reshape(O.rates_eff(:,1,j),1,[]);
    T(k,:)=[nu1set(k) nu2 f(:,j)'];
    if to_barrier && nu2>=nu1set(k) % crossed the diagonal: interpolate to nu1==nu2
        d=T(k-1:k,1)-T(k-1:k,2); s=d(1)/(d(1)-d(2));
        T(k,:)=T(k-1,:)+s*(T(k,:)-T(k-1,:)); T(k,1:2)=mean(T(k,1:2));
        T=T(1:k,:); break
    end
end
end
