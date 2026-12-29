"""Audit PVP numeric survey labels before use. A text label is not necessarily
its survey point: estimate correspondence from separately mapped markers but
never tune labels to LiDAR heights. Do not assign registration from a fit alone.
"""
from pathlib import Path
import gzip,json,numpy as np
from scipy.spatial import cKDTree
from acquire_terrain import to_xy
ROOT=Path(__file__).resolve().parents[1];D=ROOT/'data';F=ROOT/'proof'
def records(name):return json.load(gzip.open(D/name,'rt'))['records']
def xy(r):
 p=r['geo_point_2d'];return to_xy(p['lon'],p['lat'])
def qv(x):
 x=np.asarray(x,float)
 return {'n':len(x),'median':float(np.median(x)) if len(x) else None,'p95_abs':float(np.quantile(abs(x),.95)) if len(x) else None}
labels=[r for r in records('survey_altitudes_cp16_60m.json.gz') if isinstance(r.get('altitude_en_metre'),(float,int)) and 27<=r['altitude_en_metre']<=75]
marks=records('survey_markers_cp16_60m.json.gz')
L=np.array([xy(r) for r in labels]);Z=np.array([r['altitude_en_metre']-33.88 for r in labels])
M=np.array([xy(r) for r in marks]);d,i=cKDTree(M).query(L,k=2,workers=1)
# Separate nearest marker, broad label association diagnostics. Perpendicular
# text anchor may be offset, and marker itself lacks a numeric key.
clear=(d[:,0]<=.65)&(d[:,1]-d[:,0]>=.25)
G=np.load(D/'lidar_joined_ground_cp8.npz')['vertices']
gt=cKDTree(G[:,:2]);ld,li=gt.query(L,k=3,workers=1);md,mi=gt.query(M[i[:,0]],k=3,workers=1)
zf=lambda j:np.median(G[j,2],axis=1)
def assess(dist,idx,mask):
 support=dist[:,2]<.45
 spread=np.ptp(G[idx,2],axis=1);good=mask&support&(spread<.18)
 # Strict flat local source neighbourhood only; no grade correlation across wall.
 residual=Z-zf(idx)
 return {'count':int(mask.sum()),'source_flat_support_count':int(good.sum()),'signed_error_m':qv(residual[good]),'absolute_error_m':qv(abs(residual[good]))}
audit={'valid_label_records':len(L),'marker_records':len(M),'label_to_marker_nearest_m':qv(d[:,0]),'unambiguous_within_.65m':int(clear.sum()),'label_anchor_direct_vs_lidar':assess(ld,li,np.ones(len(L),bool)),'closest_distinct_marker_vs_lidar':assess(md,mi,clear),'limits':'Coordinates of text anchors may not equal survey points, labels on curb/wall/other heights may not represent bare earth. No Z coordinates are transferred before association independently validated. Both source layers ODbL, no date correspondence claim.'}
(F/'survey_grade_audit_cp16.json').write_text(json.dumps(audit,indent=2)+'\n')
print(json.dumps(audit,indent=2))
