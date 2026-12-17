"""Count model dimensions and geographic coverage; never optimize Manhattan."""
from pathlib import Path
from math import comb
import pandas as pd
import numpy as np
BASE=Path(__file__).resolve().parent
RAW=BASE/'data/raw'
OUT=BASE/'results'
def main():
    OUT.mkdir(exist_ok=True)
    z=pd.read_csv(RAW/'microhub_Tracts_With_2020_Population_Demand.csv',dtype={'Zone_ID':str})
    s=pd.read_csv(RAW/'microhub_COLP_202_Sites_Truck_Route_Proximity.csv',dtype={'SITE_ID':str,'BBL':str})
    d=pd.read_csv(RAW/'microhub_310x202_Hub_Zone_Distances_m.csv',dtype={'Zone_ID':str}).set_index('Zone_ID')
    assert z.Zone_ID.is_unique and s.SITE_ID.is_unique and s.BBL.is_unique
    assert d.shape==(310,202) and set(z.Zone_ID)==set(d.index) and set(s.SITE_ID)==set(d.columns)
    assert np.isfinite(d.to_numpy()).all() and (d.to_numpy()>=0).all()
    assert z.Population_2020.notna().all() and (z.Population_2020>=0).all()
    truck=s.loc[s.NEAREST_TRUCK_ROUTE_M<=500,'SITE_ID']
    rows=[]; combos=[]; uncovered=[]
    for label,tracts in [('LES/EV',z[(z.Population_2020>0)&z.Neighborhood.isin(['Lower East Side','East Village'])]),('Manhattan',z[z.Population_2020>0])]:
        matrix=d.loc[tracts.Zone_ID,truck]
        allowed=matrix<=1500
        active=allowed.columns[allowed.any(axis=0)]
        a=allowed.loc[:,active]
        m,n=len(tracts),len(active); k=int(a.to_numpy().sum())
        bad=a.index[~a.any(axis=1)]
        rows.append(dict(area=label,tracts=m,population=int(tracts.Population_2020.sum()),candidates=n,dense_pairs=m*n,arcs=k,binary_variables=n+k,constraints=m+k+1,uncovered_tracts=len(bad),uncovered_population=int(tracts.loc[tracts.Zone_ID.isin(bad),'Population_2020'].sum()),max_nearest_m=float(matrix.min(axis=1).max())))
        for p in [2,3,5,10,15,20]:
            combos.append(dict(area=label,p=p,site_subsets=comb(n,p) if p<=n else 0))
        for i in bad:
            uncovered.append(dict(area=label,Zone_ID=i,nearest_m=matrix.loc[i].min(),population=int(tracts.loc[tracts.Zone_ID==i,'Population_2020'].iloc[0])))
    for name,data in [('model_size_comparison',rows),('hub_combination_counts',combos),('uncovered_tracts',uncovered)]:
        pd.DataFrame(data).to_csv(OUT/(name+'.csv'),index=False)
        print(pd.DataFrame(data).to_string(index=False))
    print('Only data screening and combinatorial counting performed; no Manhattan solver run.')
if __name__=='__main__':main()
