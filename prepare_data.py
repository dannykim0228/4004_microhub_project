"""Prepare pilot inputs from the THREE CSVs uploaded by the project author.

Run: python prepare_data.py
The initial NYC COLP -> 202 site screening is upstream of these snapshots:
we audit the unique IDs, use tiers, and BBLs but cannot regenerate raw COLP.
"""
from __future__ import annotations
from pathlib import Path
import pandas as pd
import numpy as np

BASE=Path(__file__).resolve().parent
RAW=BASE/'data'/'raw'
OUT=BASE/'data'/'processed'
OUT.mkdir(parents=True,exist_ok=True)

POP='microhub_Tracts_With_2020_Population_Demand.csv'
SITE='microhub_COLP_202_Sites_Truck_Route_Proximity.csv'
DIST='microhub_310x202_Hub_Zone_Distances_m.csv'

def main():
    tracts=pd.read_csv(RAW/POP,dtype={'Zone_ID':str})
    sites=pd.read_csv(RAW/SITE,dtype={'BBL':str,'SITE_ID':str})
    dist=pd.read_csv(RAW/DIST,dtype={'Zone_ID':str}).set_index('Zone_ID')
    assert tracts.Zone_ID.is_unique and tracts.shape[0]==310
    assert len(sites)==202 and sites.SITE_ID.is_unique and sites.BBL.is_unique
    assert dist.index.is_unique and dist.shape==(310,202)
    assert set(tracts.Zone_ID)==set(dist.index)
    assert set(sites.SITE_ID)==set(dist.columns)
    assert sites.NEAREST_TRUCK_ROUTE_M.notna().all()
    assert all(np.isfinite(dist.to_numpy().ravel()))
    assert (dist.to_numpy()>=0).all()

    tr=tracts.loc[tracts.Neighborhood.isin(['Lower East Side','East Village']) & (tracts.Population_2020>0)].copy()
    tr=tr.sort_values('Zone_ID')
    assert (len(tr),int(tr.Population_2020.sum()))==(24,120585)
    assert tr.Neighborhood.value_counts().to_dict()=={'East Village':14,'Lower East Side':10}

    truck_ok=sites[sites.NEAREST_TRUCK_ROUTE_M<=500].copy()
    assert len(truck_ok)==192
    sub=dist.loc[tr.Zone_ID,truck_ok.SITE_ID]
    valid_ids=sub.columns[(sub<=1500).any(axis=0)]
    eligible=truck_ok[truck_ok.SITE_ID.isin(valid_ids)].sort_values('SITE_ID').copy()
    assert len(eligible)==19
    small=dist.loc[tr.Zone_ID,eligible.SITE_ID]
    long=small.stack().rename('Distance_m').reset_index()
    long.columns=['Zone_ID','SITE_ID','Distance_m']
    arcs=long[long.Distance_m<=1500].copy()
    assert (len(long),len(arcs))==(456,204)
    assert arcs.Zone_ID.nunique()==24
    cols=['Zone_ID','Neighborhood','Population_2020','Representative_Latitude','Representative_Longitude']
    tr[cols].to_csv(OUT/'tracts.csv',index=False)
    cols2=['SITE_ID','ADDRESS','LATITUDE','LONGITUDE','SCREENING_TIER','USE_TYPES','NEAREST_TRUCK_ROUTE_M','SITE_ELIGIBILITY','BBL']
    eligible[cols2].to_csv(OUT/'sites.csv',index=False)
    long.to_csv(OUT/'distances.csv',index=False)
    arcs.to_csv(OUT/'eligible_assignments.csv',index=False)
    print(f'REPRODUCED: {len(sites)} unique COLP sites -> {len(truck_ok)} truck-accessible -> {len(eligible)} pilot sites')
    print(f'{len(tr)} populated tracts, {len(long)} distance pairs, {len(arcs)} eligible arcs, population={tr.Population_2020.sum():,}')
    print('Note: original COLP source records and upstream filter script were NOT supplied.')

if __name__=='__main__': main()
