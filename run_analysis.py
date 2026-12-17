"""Milestone 6: exact p-median sensitivity, cost what-ifs, and Monte Carlo.

Reproducibility: all paths are relative to this script; run after prepare_data.py.
The baseline optimization is implemented as exact, exhaustive enumeration of all
site subsets of cardinality p (feasible here for p<=5). An independent Gurobi mixed-integer solve verifies the baseline by default.
Enumeration is used for the repeated pilot scenarios.
"""
from __future__ import annotations
import argparse
import itertools
import json
import math
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

BASE = Path(__file__).resolve().parent
RAW = BASE / 'data' / 'raw'
PREP = BASE / 'data' / 'processed'
OUT = BASE / 'results'
FIG = BASE / 'figures'
for path in (PREP, OUT, FIG): path.mkdir(parents=True, exist_ok=True)
R0 = 1500.0
T0 = 500.0
P0 = 2
RNG_SEED = 4004
SIMULATIONS = 500
CV_LEVELS = [0.10, 0.20, 0.30]

# Two OPPOSING, transparent retrofit-cost narratives, in USD, for exploring
# possible effects of property-specific cost variation. These are deliberately
# hypothetical, with no claim about actual site cost or availability.
HYPOTHETICAL_COST_USD = {
    'reuse_friendly': {'A': 50_000, 'B': 25_000, 'C': 75_000},
    'displacement_risk': {'A': 25_000, 'B': 75_000, 'C': 50_000},
}

plt.rcParams.update({
    'font.family':'DejaVu Sans', 'font.size':10, 'axes.titlesize':12,
    'axes.labelsize':10, 'figure.facecolor':'white', 'axes.facecolor':'white',
    'axes.spines.top':False, 'axes.spines.right':False,
    'axes.grid':True, 'grid.alpha':0.15, 'grid.linewidth':0.6,
    'savefig.bbox':'tight', 'savefig.dpi':180,
})
NAVY='#142D46'; BLUE='#1E6A99'; TEAL='#188677'; ORANGE='#D38132'; GREY='#8694A0'; RED='#C44943'


def load():
    z = pd.read_csv(PREP/'tracts.csv',dtype={'Zone_ID':str}).sort_values('Zone_ID').reset_index(drop=True)
    source = pd.read_csv(RAW/'microhub_COLP_202_Sites_Truck_Route_Proximity.csv',dtype={'SITE_ID':str})
    ss = source.sort_values('SITE_ID').reset_index(drop=True)
    d = pd.read_csv(RAW/'microhub_310x202_Hub_Zone_Distances_m.csv',dtype={'Zone_ID':str}).set_index('Zone_ID')
    pop = z.Population_2020.to_numpy(dtype=np.float64)
    assert len(z)==24 and pop.sum()==120585 and len(ss)==202
    assert ss.SITE_ID.is_unique and z.Zone_ID.is_unique
    assert set(ss.SITE_ID)==set(d.columns)
    distance = d.loc[z.Zone_ID,ss.SITE_ID].to_numpy(dtype=np.float64)
    assert np.isfinite(distance).all() and (distance>=0).all()
    assert ss.BBL.nunique()==202
    return z,ss,pop,distance


def eligible_sites(sites,dist,radius=R0,truck=T0):
    """Service radius changes the candidate set; do not freeze the 19-site list."""
    t=sites.NEAREST_TRUCK_ROUTE_M.to_numpy(dtype=float)
    return np.where((t<=truck)&(np.min(dist,axis=0)<=radius))[0]


def evaluate_pair_matrix(pop,dist,eligible,radius,site_count=2,all_combos=False):
    """Exact enumeration; works for small p. Returns one optimal subset and assignments.

    For fixed open sites and nonnegative weights, assigning each tract to the
    closest open site is optimal (or impossible if the closest exceeds radius).
    """
    elig=list(eligible)
    best_obj=np.inf; best_combo=None; best_idx=None; best_min=None
    feasible=0; nchecked=0
    rows=[]
    for pair in itertools.combinations(elig,site_count):
        nchecked+=1
        sd=dist[:,pair]
        arg=np.argmin(sd,axis=1)
        near=sd[np.arange(len(pop)),arg]
        if near.max()>radius+1e-9: continue
        feasible+=1
        obj=float(np.dot(pop,near))
        if all_combos:
            rows.append((pair,obj,float(obj/pop.sum()),float(near.max())))
        if obj<best_obj-1e-7:
            best_obj=obj; best_combo=tuple(pair)
            best_idx=np.array(pair,dtype=int)[arg]
            best_min=near.copy()
    return {'feasible':feasible,'checked':nchecked,'objective':best_obj,
            'combo':best_combo,'assign_idx':best_idx,'min_dist':best_min,
            'mean':best_obj/pop.sum() if feasible else np.nan,'rows':rows}


def save_df(df,name): df.to_csv(OUT/name,index=False,float_format='%.6f')

def json_float(v):
    if isinstance(v,(np.integer,)): return int(v)
    if isinstance(v,(np.floating,)): return float(v)
    if isinstance(v,np.ndarray): return v.tolist()
    raise TypeError(str(type(v)))


def baseline_run(z,ss,pop,d):
    elig=eligible_sites(ss,d)
    res=evaluate_pair_matrix(pop,d,elig,R0,2,all_combos=True)
    assert (len(elig),len(res['rows']),res['checked'])==(19,12,171), (len(elig),len(res['rows']),res['checked'])
    hubs=[ss.iloc[k].SITE_ID for k in res['combo']]
    assert set(hubs)=={'H021','H029'},hubs
    assert abs(res['mean']-692.95)<0.1,res['mean']
    assert np.max(res['min_dist'])<=R0
    assert len(np.unique(z.Zone_ID))==24
    assert np.sum(np.less_equal(d[:,elig],R0))==204
    assignments=z[['Zone_ID','Neighborhood','Population_2020','Representative_Latitude','Representative_Longitude']].copy()
    assignments['Site_ID']=ss.iloc[res['assign_idx']].SITE_ID.to_numpy()
    assignments['Distance_m']=res['min_dist']
    assignments['Weighted_Distance_person_m']=pop*res['min_dist']
    save_df(assignments,'baseline_assignments.csv')
    selected=ss.iloc[list(res['combo'])][['SITE_ID','ADDRESS','USE_TYPES','SCREENING_TIER','LATITUDE','LONGITUDE','NEAREST_TRUCK_ROUTE_M']].copy()
    selected['Assigned_Tracts']=[(assignments.Site_ID==sid).sum() for sid in selected.SITE_ID]
    selected['Assigned_Population']=[assignments.loc[assignments.Site_ID==sid,'Population_2020'].sum() for sid in selected.SITE_ID]
    save_df(selected,'baseline_hubs.csv')
    # Honest candidate audit; cannot recreate pre-screening of 17,298 raw COLP
    audit=ss.iloc[elig][['SITE_ID','ADDRESS','BBL','USE_TYPES','SCREENING_TIER','AGENCIES','SITE_ELIGIBILITY','NEAREST_TRUCK_ROUTE_M']].copy()
    audit['Nearest_Study_Tract_m']=np.min(d[:,elig],axis=0)
    audit['Tracts_within_1500m']=(d[:,elig]<=R0).sum(axis=0)
    save_df(audit,'candidate_site_audit.csv')
    return elig,res,assignments,selected


def sensitivity_hub_count(z,ss,pop,d):
    elig=eligible_sites(ss,d)
    rows=[]
    for p in [1,2,3,4,5]:
        r=evaluate_pair_matrix(pop,d,elig,R0,p)
        rows.append({'Hubs_p':p,'Eligible_Sites':len(elig),'Combinations_Checked':r['checked'],
                     'Feasible_Combinations':r['feasible'], 'Feasible':int(r['feasible']>0),
                     'Mean_Distance_m':r['mean'] if r['feasible'] else np.nan,
                     'Max_Assignment_Distance_m':float(max(r['min_dist'])) if r['feasible'] else np.nan,
                     'Selected_Sites':'+'.join(ss.iloc[list(r['combo'])].SITE_ID) if r['feasible'] else ''})
    df=pd.DataFrame(rows)
    df['Improvement_vs_previous_m']=df.Mean_Distance_m.shift(1)-df.Mean_Distance_m
    df.loc[df.Hubs_p==2,'Improvement_vs_previous_m']=np.nan
    save_df(df,'hub_count_sensitivity.csv')
    return df


def sensitivity_radius(z,ss,pop,d):
    rows=[]
    for r0 in [1000,1200,1250,1300,1400,1500,1750,2000,2500]:
        elig=eligible_sites(ss,d,r0,T0)
        r=evaluate_pair_matrix(pop,d,elig,r0,2)
        rows.append({'Radius_m':r0,'Eligible_Sites':len(elig),
                     'Site_Pairs_Checked':r['checked'],'Feasible_Pairs':r['feasible'],
                     'Mean_Distance_m':r['mean'] if r['feasible'] else np.nan,
                     'Max_Assignment_Distance_m':float(max(r['min_dist'])) if r['feasible'] else np.nan,
                     'Selected_Sites':'+'.join(ss.iloc[list(r['combo'])].SITE_ID) if r['feasible'] else ''})
    df=pd.DataFrame(rows);save_df(df,'radius_sensitivity.csv');return df


def sensitivity_truck(ss,pop,d):
    rows=[]
    for threshold in [50,100,250,500,750,1000]:
        elig=eligible_sites(ss,d,R0,threshold)
        r=evaluate_pair_matrix(pop,d,elig,R0,2)
        rows.append({'Truck_Threshold_m':threshold,'Eligible_Sites':len(elig),'Feasible_Pairs':r['feasible'],
                     'Mean_Distance_m':r['mean'] if r['feasible'] else np.nan,
                     'Selected_Sites':'+'.join(ss.iloc[list(r['combo'])].SITE_ID) if r['feasible'] else ''})
    df=pd.DataFrame(rows);save_df(df,'truck_access_sensitivity.csv');return df


def fixed_pair_weights(pop,d,pair_idx,neighborhoods,shift=None):
    w=pop.copy()
    if shift is not None:
        mask=np.asarray(neighborhoods)==shift
        w[mask]*=1.5
    return w


def neighborhood_stress(z,ss,pop,d):
    elig=eligible_sites(ss,d)
    pair_ids=['H021','H029'];baseline_pair=[int(ss.index[ss.SITE_ID==s][0]) for s in pair_ids]
    rows=[]
    for name,area in [('baseline',None),('LES_plus_50pct','Lower East Side'),('EV_plus_50pct','East Village')]:
        w=fixed_pair_weights(pop,d,baseline_pair,z.Neighborhood,area)
        res=evaluate_pair_matrix(w,d,elig,R0,2)
        baseline_obj=float(np.dot(w,np.min(d[:,baseline_pair],axis=1)))
        rows.append({'Scenario':name,'Optimal_Sites':'+'.join(ss.iloc[list(res['combo'])].SITE_ID),
                     'Optimal_Mean_m':res['mean'],'Fixed_Baseline_Mean_m':baseline_obj/w.sum(),
                     'Fixed_Baseline_Regret_pct':100*(baseline_obj/res['objective']-1)})
    df=pd.DataFrame(rows);save_df(df,'neighborhood_demand_stress.csv');return df


def cost_scenarios(ss,pop,d,base):
    """Compare *hypothetical* cost tiers, no assumed valuation of saved distance."""
    feas=base['rows']
    # Per-site, explicitly hypothetical conversion cost proxies for transparency.
    sitecost=ss.iloc[eligible_sites(ss,d)].copy()
    sitecost['Cost_Tier']=sitecost.SCREENING_TIER.astype(str).str[0]
    for scenario,prices in HYPOTHETICAL_COST_USD.items():
        sitecost[f'Illustrative_Capex_{scenario}_USD']=sitecost.Cost_Tier.map(prices)
    save_df(sitecost[['SITE_ID','ADDRESS','USE_TYPES','SCREENING_TIER','Cost_Tier',
        'Illustrative_Capex_reuse_friendly_USD','Illustrative_Capex_displacement_risk_USD']],
        'site_hypothetical_opening_costs.csv')
    allrows=[];optimal=[];frontier=[]
    for scenario,prices in HYPOTHETICAL_COST_USD.items():
        for pair,obj,mean,maximum in feas:
            types=[str(ss.iloc[k].SCREENING_TIER)[0] for k in pair]
            price=sum(prices[t] for t in types)
            ids=[ss.iloc[k].SITE_ID for k in pair]
            allrows.append({'Assumption_Scenario':scenario,'Site_Pair':'+'.join(ids),
                            'Site_1':ids[0],'Site_2':ids[1],
                            'Opening_Cost_USD_hypothetical':price,
                            'Cost_Tier_1':types[0],'Cost_Tier_2':types[1],
                            'Weighted_Mean_Distance_m':mean,'Maximum_Distance_m':maximum})
    df=pd.DataFrame(allrows).sort_values(['Assumption_Scenario','Weighted_Mean_Distance_m']).reset_index(drop=True)
    save_df(df,'cost_tradeoff_all_feasible_pairs.csv')
    for scenario,sub in df.groupby('Assumption_Scenario'):
        candidates=sub.sort_values(['Opening_Cost_USD_hypothetical','Weighted_Mean_Distance_m'])
        best=np.inf
        for _,r in candidates.iterrows():
            if float(r.Weighted_Mean_Distance_m)<best-1e-6:
                frontier.append(r.to_dict());best=float(r.Weighted_Mean_Distance_m)
        for budget in [50_000,75_000,100_000,125_000,150_000]:
            eligible=candidates[candidates.Opening_Cost_USD_hypothetical<=budget]
            if eligible.empty:
                optimal.append({'Assumption_Scenario':scenario,'Budget_USD_hypothetical':budget,
                                'Feasible':0,'Selected_Sites':'','Min_Mean_Distance_m':np.nan,
                                'Opening_Cost_USD_hypothetical':np.nan})
            else:
                r=eligible.sort_values('Weighted_Mean_Distance_m').iloc[0]
                optimal.append({'Assumption_Scenario':scenario,'Budget_USD_hypothetical':budget,
                                'Feasible':1,'Selected_Sites':r.Site_Pair,
                                'Min_Mean_Distance_m':r.Weighted_Mean_Distance_m,
                                'Opening_Cost_USD_hypothetical':r.Opening_Cost_USD_hypothetical})
    frontier_df=pd.DataFrame(frontier).sort_values(['Assumption_Scenario','Opening_Cost_USD_hypothetical'])
    budgets=pd.DataFrame(optimal)
    save_df(frontier_df,'cost_pareto_frontier.csv');save_df(budgets,'cost_budget_sensitivity.csv')
    return df,frontier_df,budgets


def monte_carlo(z,ss,pop,d,base):
    # Only feasible pairs are relevant; their membership is fixed for all draws
    # since this simulation changes *weights*, not coordinates or distances.
    pair_list=[pair for pair,_,_,_ in base['rows']]
    pair_nearest=np.stack([np.min(d[:,pair],axis=1) for pair in pair_list],axis=0)
    baseline_pair=tuple(base['combo']);baseline_idx=pair_list.index(baseline_pair)
    rng=np.random.default_rng(RNG_SEED)
    simrows=[];summary=[];freqrows=[]
    for cv in CV_LEVELS:
        sigma=np.sqrt(np.log(1+cv**2))
        # Generated independent across census tracts as a scenario assumption.
        zdraw=rng.standard_normal((SIMULATIONS,len(pop)))
        multipliers=np.exp(-0.5*sigma**2+sigma*zdraw)
        w=pop[None,:]*multipliers
        values=w@pair_nearest.T
        best=np.argmin(values,axis=1)
        oracle=values[np.arange(SIMULATIONS),best]
        fixed=values[:,baseline_idx]
        regret_pct=100*(fixed/oracle-1)
        common_weight=np.sum(w,axis=1)
        assert np.all(regret_pct>=-1e-8)
        freqs=Counter()
        for b,idx in enumerate(best):
            pair=pair_list[int(idx)];names=[ss.iloc[k].SITE_ID for k in pair]
            for n in names:freqs[n]+=1
            simrows.append({'CV':cv,'Trial':b+1,'Optimal_Pair':'+'.join(names),
                            'Baseline_Pair':'H021+H029','Optimal_Weighted_Mean_m':oracle[b]/common_weight[b],
                            'Fixed_Baseline_Weighted_Mean_m':fixed[b]/common_weight[b],
                            'Regret_pct':regret_pct[b]})
        for s in ss.iloc[eligible_sites(ss,d)].SITE_ID:
            freqrows.append({'CV':cv,'Site_ID':s,'Selection_Frequency_pct':100*freqs[s]/SIMULATIONS})
        pairs=[pair_list[int(i)] for i in best]
        pct_same=100*np.mean([p==baseline_pair for p in pairs])
        summary.append({'CV':cv,'Simulations':SIMULATIONS,'Baseline_Pair_Selection_pct':pct_same,
                        'Mean_Regret_pct':np.mean(regret_pct),'P95_Regret_pct':np.quantile(regret_pct,0.95),
                        'Max_Regret_pct':np.max(regret_pct),'Mean_Baseline_Distance_m':np.mean(fixed/common_weight),
                        'Mean_Oracle_Distance_m':np.mean(oracle/common_weight),
                        'Unique_Optimal_Pairs':len(set(pairs))})
    sim=pd.DataFrame(simrows); summ=pd.DataFrame(summary);freq=pd.DataFrame(freqrows)
    save_df(sim,'monte_carlo_trials.csv');save_df(summ,'monte_carlo_summary.csv');save_df(freq,'monte_carlo_site_frequency.csv')
    return sim,summ,freq


def independent_gurobi_check(z,ss,pop,d):
    """Solve the pilot sparse binary model independently of enumeration."""
    import gurobipy as gp
    from gurobipy import GRB
    elig=eligible_sites(ss,d)
    arcs=[(i,j) for i in range(len(pop)) for j in range(len(elig)) if d[i,elig[j]]<=R0]
    with gp.Model('pilot_p_median') as model:
        model.Params.OutputFlag=0
        model.Params.Threads=1
        model.Params.MIPGap=0
        y=model.addVars(range(len(elig)),vtype=GRB.BINARY)
        x=model.addVars(arcs,vtype=GRB.BINARY)
        model.setObjective(gp.quicksum(float(pop[i]*d[i,elig[j]])*x[i,j] for i,j in arcs),GRB.MINIMIZE)
        model.addConstrs((x.sum(i,'*')==1 for i in range(len(pop))))
        model.addConstrs((x[i,j]<=y[j] for i,j in arcs))
        model.addConstr(y.sum()==P0)
        model.optimize()
        if model.Status!=GRB.OPTIMAL:
            raise RuntimeError(f'Gurobi status {model.Status}; expected OPTIMAL')
        return {'solver':'Gurobi','version':'.'.join(map(str,gp.gurobi.version())),'status':'OPTIMAL',
                'objective_person_m':float(model.ObjVal),'sites':[ss.iloc[elig[j]].SITE_ID for j in range(len(elig)) if y[j].X>.5],
                'mip_gap':float(model.MIPGap),'variables':model.NumVars,'constraints':model.NumConstrs}


def make_figures(z,ss,pop,d,baseline,assignments,hubdf,hubs,radii,trucks,cost,cfront,c_budget,mc,mc_summary,mc_freq):
    # 1: geographic point plot (not true street map)
    fig,ax=plt.subplots(figsize=(8.6,5.45))
    colors={'H021':BLUE,'H029':ORANGE}
    # Geographic x-scale corrected by latitude for visual shape, not distances
    meanlat=float(z.Representative_Latitude.mean())
    factor=np.cos(np.deg2rad(meanlat))
    for sid,cc in colors.items():
        subs=assignments[assignments.Site_ID==sid]
        hub=hubdf[hubdf.SITE_ID==sid].iloc[0]
        xh=(hub.LONGITUDE+73.99)*factor;yh=hub.LATITUDE-40.72
        for _,r in subs.iterrows():
            ax.plot([(r.Representative_Longitude+73.99)*factor,xh],[r.Representative_Latitude-40.72,yh],
                    color=cc,lw=1,alpha=.25,zorder=1)
        ax.scatter((subs.Representative_Longitude+73.99)*factor,subs.Representative_Latitude-40.72,
                   s=15+1.4*np.sqrt(subs.Population_2020),c=cc,alpha=.8,
                   edgecolors='white',linewidth=.7,label=f'Tracts assigned to {sid}',zorder=3)
    elig=eligible_sites(ss,d)
    ax.scatter((ss.iloc[elig].LONGITUDE+73.99)*factor,ss.iloc[elig].LATITUDE-40.72,
               marker='x',color=GREY,s=30,alpha=.65,label='Other screened candidates',zorder=2)
    for _,h in hubdf.iterrows():
        x=(h.LONGITUDE+73.99)*factor;y=h.LATITUDE-40.72
        ax.scatter([x],[y],marker='*',s=370,color=colors[h.SITE_ID],edgecolors=NAVY,linewidth=1.0,zorder=6)
        ax.annotate(f'{h.SITE_ID}\n{h.ADDRESS.title()}',xy=(x,y),xytext=(5,8),textcoords='offset points',
                    fontsize=9,color=NAVY,weight='normal')
    ax.set_xlabel('Longitude (adjusted for map aspect)')
    ax.set_ylabel('Latitude (relative scale)')
    ax.set_title('Recommended locations and tract assignments',loc='left',weight='normal',color=NAVY,pad=12)
    ax.legend(loc='upper left',frameon=False,fontsize=8.5)
    ax.text(.99,.02,'Geographic point diagram; not a road-network map',transform=ax.transAxes,
            ha='right',va='bottom',fontsize=8,color=GREY)
    ax.set_aspect('equal',adjustable='datalim');fig.tight_layout();fig.savefig(FIG/'01_baseline_geography.png');plt.close(fig)

    # 2: hub count
    fig,ax=plt.subplots(figsize=(8.6,4.0))
    v=hubs[hubs.Feasible==1]
    ax.plot(v.Hubs_p,v.Mean_Distance_m,marker='o',lw=2.2,color=BLUE)
    ax.scatter([2],[float(hubs.loc[hubs.Hubs_p==2,'Mean_Distance_m'].iloc[0])],s=115,color=ORANGE,zorder=5)
    for _,r in v.iterrows():ax.annotate(f'{r.Mean_Distance_m:,.0f}m',(r.Hubs_p,r.Mean_Distance_m),xytext=(0,9),textcoords='offset points',ha='center',fontsize=9)
    ax.set_xticks([1,2,3,4,5]);ax.set_xlabel('Number of microhubs (p)');ax.set_ylabel('Population-weighted mean distance (m)')
    ax.set_title('More hubs reduce distance, but additional gains shrink',loc='left',weight='normal',color=NAVY)
    ax.set_ylim(0,820);fig.tight_layout();fig.savefig(FIG/'02_hub_count.png');plt.close(fig)

    # 3 Radius sensitivity: show infeasible and feasible explicitly
    fig,axs=plt.subplots(1,2,figsize=(9.2,3.75),gridspec_kw={'width_ratios':[1.2,1]})
    rr=radii.copy()
    axs[0].bar(rr.Radius_m/1000,rr.Feasible_Pairs,width=.13,color=[TEAL if r>0 else RED for r in rr.Feasible_Pairs])
    axs[0].set_xlabel('Maximum service radius (km)');axs[0].set_ylabel('Feasible two-hub pairs')
    axs[0].set_title('Feasible site combinations',loc='left',fontsize=10,weight='normal')
    ok=rr[rr.Feasible_Pairs>0]
    axs[1].plot(ok.Radius_m/1000,ok.Mean_Distance_m,color=BLUE,lw=2,marker='o')
    axs[1].set_xlabel('Maximum service radius (km)');axs[1].set_ylabel('Optimal mean distance (m)')
    axs[1].set_title('Delivery-distance outcome',loc='left',fontsize=10,weight='normal')
    fig.suptitle('A tighter service limit can eliminate all feasible two-hub plans',x=.02,y=1.03,ha='left',fontweight='normal',color=NAVY)
    fig.tight_layout();fig.savefig(FIG/'03_radius_sensitivity.png');plt.close(fig)

    # 4 Cost outcomes: honest hypothetical assumptions
    fig,axs=plt.subplots(1,2,figsize=(9.0,4),sharey=True)
    names={'reuse_friendly':'Reuse-friendly tier costs','displacement_risk':'Existing-use displacement risk'}
    for ax,(scene,g) in zip(axs,cost.groupby('Assumption_Scenario')):
        ax.scatter(g.Opening_Cost_USD_hypothetical/1000,g.Weighted_Mean_Distance_m,c=GREY,alpha=.7,s=38)
        fr=cfront[cfront.Assumption_Scenario==scene].sort_values('Opening_Cost_USD_hypothetical')
        ax.plot(fr.Opening_Cost_USD_hypothetical/1000,fr.Weighted_Mean_Distance_m,marker='o',c=TEAL,ms=7,lw=1.6,label='Pareto frontier')
        br=g[g.Site_Pair=='H021+H029'].iloc[0]
        ax.scatter([br.Opening_Cost_USD_hypothetical/1000],[br.Weighted_Mean_Distance_m],marker='*',c=ORANGE,s=230,zorder=5,label='Distance-optimal pair')
        ax.set_xlabel('Illustrative combined opening cost ($000s)')
        ax.set_title(names[scene],loc='left',fontweight='normal',fontsize=10)
        ax.legend(frameon=False,fontsize=7.5,loc='upper right')
    axs[0].set_ylabel('Population-weighted mean distance (m)')
    fig.suptitle('Cost comparisons depend on unverified retrofit assumptions',x=.02,y=1.04,ha='left',weight='normal',color=NAVY)
    fig.tight_layout();fig.savefig(FIG/'04_cost_frontiers.png');plt.close(fig)

    # 5 MC robustness; pair selection and regret hist
    fig,axs=plt.subplots(1,2,figsize=(9.0,4.0))
    axs[0].bar([f'{cv:.0%}' for cv in mc_summary.CV],mc_summary.Baseline_Pair_Selection_pct,
               color=[BLUE,TEAL,ORANGE],width=.55)
    for i,(_,r) in enumerate(mc_summary.iterrows()):
        axs[0].text(i,r.Baseline_Pair_Selection_pct+2,f'{r.Baseline_Pair_Selection_pct:.1f}%',ha='center',fontsize=9)
    axs[0].set_ylim(0,110);axs[0].set_ylabel('Baseline pair remains optimal (%)')
    axs[0].set_xlabel('Assumed tract-demand coefficient of variation')
    high=mc[mc.CV==max(CV_LEVELS)]
    axs[1].hist(high.Regret_pct,bins=23,color=BLUE,alpha=.85,edgecolor='white')
    axs[1].axvline(float(high.Regret_pct.quantile(.95)),ls='--',color=ORANGE,lw=2,label='95th percentile')
    axs[1].set_xlabel('Regret from keeping baseline sites (%)')
    axs[1].set_ylabel('Simulation count')
    axs[1].legend(frameon=False,fontsize=8)
    fig.suptitle('Demand variation: how stable is the two-hub recommendation?',x=.02,y=1.04,ha='left',weight='normal',color=NAVY)
    fig.tight_layout();fig.savefig(FIG/'05_monte_carlo.png');plt.close(fig)

    # 6: entirely auditable screening flow from supplied processed snapshots.
    # We cannot verify original raw-COLP total or recreate pre-202 filtering.
    fig,ax=plt.subplots(figsize=(8.5,4.7));ax.axis('off')
    verified_steps=[
        ('202','Previously screened unique site IDs / BBLs', 'Tier A: 74   |   Tier B: 54   |   Tier C: 74'),
        ('192','Sites within 500m of NYC truck routes', 'Threshold is an assumed proxy for truck accessibility'),
        ('19','Sites within 1,500m of at least one study tract', 'Pilot covers 10 LES + 14 East Village populated tracts'),
        ('204','Admissible site-to-tract assignment arcs', '24 tracts x 19 sites = 456 total distance entries'),
    ]
    for i,(count,title,detail) in enumerate(verified_steps):
        y=.82-i*.215
        ax.add_patch(plt.Rectangle((.025,y-.06),.19,.115,transform=ax.transAxes,
                     fc=BLUE if i==3 else '#E8EFF4',ec='none'))
        ax.text(.12,y,count,transform=ax.transAxes,ha='center',va='center',
                fontsize=20,fontweight='normal',color='white' if i==3 else NAVY)
        ax.text(.24,y+.023,title,transform=ax.transAxes,ha='left',va='center',fontsize=10,
                fontweight='normal',color=NAVY)
        ax.text(.24,y-.029,detail,transform=ax.transAxes,ha='left',va='center',fontsize=8.6,color=GREY)
        if i<3:
            ax.annotate('',xy=(.12,y-.165),xytext=(.12,y-.074),xycoords=ax.transAxes,
                        arrowprops=dict(arrowstyle='->',color=ORANGE,lw=1.4))
    ax.text(.025,.98,'Verified screening from the three supplied CSV snapshots',
            transform=ax.transAxes,fontsize=12,fontweight='normal',va='top',color=NAVY)
    ax.text(.025,.025,'Earlier raw-COLP property-use filtering cannot be independently reconstructed from the uploaded files.',
            transform=ax.transAxes,fontsize=8.4,va='bottom',color=GREY)
    fig.tight_layout();fig.savefig(FIG/'06_candidate_funnel.png');plt.close(fig)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--skip-gurobi-check',action='store_true',help='Only run enumeration if a Gurobi license is unavailable')
    args=parser.parse_args()
    z,ss,pop,d=load()
    elig,base,assignments,selected=baseline_run(z,ss,pop,d)
    hubs=sensitivity_hub_count(z,ss,pop,d)
    radii=sensitivity_radius(z,ss,pop,d)
    trucks=sensitivity_truck(ss,pop,d)
    shocks=neighborhood_stress(z,ss,pop,d)
    costs,frontier,budgets=cost_scenarios(ss,pop,d,base)
    simulations,mc_summary,mc_freq=monte_carlo(z,ss,pop,d,base)
    gurobi_check={'solver':'Not run'}
    if not args.skip_gurobi_check:
        gurobi_check=independent_gurobi_check(z,ss,pop,d)
        assert abs(gurobi_check['objective_person_m']-base['objective'])<1e-4
        assert set(gurobi_check['sites'])=={'H021','H029'},gurobi_check
    make_figures(z,ss,pop,d,base,assignments,selected,hubs,radii,trucks,costs,frontier,budgets,simulations,mc_summary,mc_freq)
    summary={
        'baseline':{'tracts':len(z),'candidate_sites':len(elig),'total_population':int(pop.sum()),
                    'site_ids':[ss.iloc[k].SITE_ID for k in base['combo']],
                    'objective_person_m':base['objective'],'mean_distance_m':base['mean'],
                    'max_assigned_distance_m':float(np.max(base['min_dist'])),
                    'feasible_hub_pairs':base['feasible'],'all_hub_pairs':base['checked'],
                    'assignment_arcs':int((d[:,elig]<=R0).sum())},
        'independent_milp_check':gurobi_check,
        'monte_carlo':{'simulations_per_cv':SIMULATIONS,'seed':RNG_SEED,'cv_levels':CV_LEVELS},
        'costs':{'status':'ILLUSTRATIVE HYPOTHETICAL COSTS, NOT MARKET ESTIMATES',
                 'dollars_by_site_screening_tier':HYPOTHETICAL_COST_USD},
        'source_reproduction_limit':'Original 17,298→202 COLP filtering cannot be reproduced from supplied 202-site snapshots alone.'
    }
    (OUT/'summary.json').write_text(json.dumps(summary,indent=2,default=json_float)+'\n')
    print('=== BASELINE ===',json.dumps(summary['baseline'],indent=2))
    for name,df in [('hubs',hubs),('radius',radii),('truck',trucks),('cost frontier',frontier),('cost budget',budgets),('MC summary',mc_summary),('shock',shocks)]:
        print('\n===',name,'===\n',df.to_string(index=False))
    print('\nGurobi independent validation:',gurobi_check)
    print('All computations finished successfully.')

if __name__=='__main__':main()
