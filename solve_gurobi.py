"""Optional, genuine Gurobi MILP independent verification of the p-median model.

Usage: python solve_gurobi.py --p 2 --radius 1500 --truck 500
"""
import argparse
from pathlib import Path
import pandas as pd
import gurobipy as gp
from gurobipy import GRB

BASE=Path(__file__).resolve().parent
RAW=BASE/'data'/'raw'
PREP=BASE/'data'/'processed'

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--p',type=int,default=2)
    ap.add_argument('--radius',type=float,default=1500)
    ap.add_argument('--truck',type=float,default=500)
    args=ap.parse_args()
    z=pd.read_csv(PREP/'tracts.csv',dtype={'Zone_ID':str}).sort_values('Zone_ID')
    allsites=pd.read_csv(RAW/'microhub_COLP_202_Sites_Truck_Route_Proximity.csv')
    matrix=pd.read_csv(RAW/'microhub_310x202_Hub_Zone_Distances_m.csv',dtype={'Zone_ID':str}).set_index('Zone_ID')
    ss=allsites[allsites.NEAREST_TRUCK_ROUTE_M<=args.truck].copy()
    c=matrix.loc[z.Zone_ID,ss.SITE_ID]
    ss=ss[ss.SITE_ID.isin(c.columns[c.min(axis=0)<=args.radius])].copy()
    I=z.Zone_ID.tolist();J=sorted(ss.SITE_ID)
    pop=dict(zip(z.Zone_ID,z.Population_2020))
    arcs=[(i,j) for i in I for j in J if matrix.loc[i,j]<=args.radius]
    model=gp.Model('microhub_p_median')
    y=model.addVars(J,vtype=GRB.BINARY,name='open')
    x=model.addVars(arcs,vtype=GRB.BINARY,name='assign')
    model.setObjective(gp.quicksum(pop[i]*matrix.loc[i,j]*x[i,j] for (i,j) in arcs),GRB.MINIMIZE)
    for i in I:model.addConstr(gp.quicksum(x[i,j] for j in J if (i,j) in x)==1,name='one_'+i)
    for i,j in arcs:model.addConstr(x[i,j]<=y[j])
    model.addConstr(gp.quicksum(y[j] for j in J)==args.p,name='number_open')
    model.optimize()
    if model.Status==GRB.INFEASIBLE:
        print('INFEASIBLE under the requested p/radius/truck limits');return
    if model.Status!=GRB.OPTIMAL:raise RuntimeError(f'Expected proven optimal solution; got status {model.Status}')
    hubs=sorted(j for j in J if y[j].X>.5)
    assigns={i:j for i,j in arcs if x[i,j].X>.5}
    assert len(hubs)==args.p and len(assigns)==len(I)
    assert all(j in hubs and matrix.loc[i,j]<=args.radius for i,j in assigns.items())
    independent=sum(pop[i]*matrix.loc[i,j] for i,j in assigns.items())
    assert abs(independent-model.ObjVal)<1e-4
    print('OPTIMAL:',hubs,'objective person-m',round(model.ObjVal,2),'mean m',round(model.ObjVal/sum(pop.values()),3))

if __name__=='__main__':main()
