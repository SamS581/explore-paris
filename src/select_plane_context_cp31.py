"""Select CP24 independently matched municipal London plane context trees
with additional coarse open orthophoto vegetation-color corroboration.
No canopy shape from the image; no source pixels used in material."""
import pathlib,json,gzip,numpy as np,hashlib
from PIL import Image
from shapely.geometry import Point,Polygon
from scipy.spatial import cKDTree
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';P=R/'proof'
REG=json.load(open(P/'municipal_tree_context_cp24.json'));meta=json.load(open(D/'ortho_ign_meta.json'));src=D/'ortho_ign_open.jpg'
assert hashlib.sha256(src.read_bytes()).hexdigest()==meta['sha256']
I=np.asarray(Image.open(src).convert('RGB')).astype(float);x0,y0,x1,y1=meta['bounds_xy_m'];H,W=I.shape[:2]
G=json.load(gzip.open(D/'osm_extract_odbl.json.gz','rt'));trees=np.array([r['xy_m']for r in G['trees']]);tr=cKDTree(trees)
river=Polygon(next(r['ring_m']for r in G['surfaces']if r['kind']=='river'))
buildings=[Polygon(r['ring_m'])for r in G['buildings']]
inv=json.load(gzip.open(D/'paris_tree_inventory_cp5_odbl.json.gz','rt'));lookup={q['idbase']:q for q in inv['records']}
records=[];rejected=[]
for r in REG['records'][:32]:
 assert r['source_genus']=='Platanus'
 x,y=r['osm_xy_m'];xx,yy=np.meshgrid(np.arange(x-5,x+5,.65),np.arange(y-5,y+5,.65));p=np.c_[xx.ravel(),yy.ravel()];p=p[np.linalg.norm(p-[x,y],axis=1)<5]
 a=((p[:,0]-x0)/(x1-x0)*W).astype(int);b=((y1-p[:,1])/(y1-y0)*H).astype(int);assert a.min()>=0 and b.min()>=0 and a.max()<W and b.max()<H
 co=I[b,a];green=(co[:,1]>co[:,0]*1.06)&(co[:,1]>co[:,2]*1.09);frac=float(green.mean());d=float(tr.query([x,y],k=2)[0][1]);pt=Point(x,y)
 reasons=[]
 if frac<.25:reasons.append('coarse aerial vegetation corroboration low (possibly shadow/date), preserve prior')
 if river.contains(pt)or any(p.is_valid and p.contains(pt)for p in buildings):reasons.append('source trunk overlaps water/building polygon')
 if r['route_distance_m']<20:reasons.append('outside current clearance-qualified context scope')
 q={**r,'municipal_stage':lookup[r['municipal_id']]['stadedeveloppement'],'aerial_5m_green_fraction_diagnostic':frac,'aerial_5m_rgb_median_not_albedo':np.median(co,axis=0).tolist(),'nearest_other_osm_tree_distance_m':d}
 if reasons:rejected.append({**q,'reasons':reasons});continue
 # conservative original crown form, not measured. Neighbor distance affects
 # minor width variation only; mature adjacent crowns may overlap naturally.
 h=r['source_height_m'];rad=r['source_circumference_cm']/(200*np.pi);q['modeled_trunk_radius_at_1.3m_m']=float(rad);q['inferred_crown_radius_m']=float(h*.255*np.clip(d/5.5,.91,1.08));records.append(q)
j={'municipal_catalog_source_modified':inv['source_modified'],'municipal_retrieval_date':inv['retrieval_date'],'municipal_unit_fields':'hauteurenm height m, circonferenceencm circumference cm; catalog modified date not individual measurement date','source_registry_commit':'dc1259b64ec000e2fb3054dab349acf26c7251f1','source_registry':'Municipal ODbL tree inventory + mutually matched OSM tree positions; additional IGN Licence Ouverte coarse aerial color support is a conservative contextual check, not a classifier or measured canopy.','botanical_references':['https://www.rhs.org.uk/plants/96764/platanus-%C3%97-hispanica/details','https://www.kew.org/plants/london-plane'],'selected_tree_count':len(records),'rejected_tree_count':len(rejected),'records':records,'rejected':rejected,'limits':'Measured position/municipal height/circumference, approximate inventory measurement datum/date, independent 5m color corroboration, original modeled generic London plane branching/crown radius/leaf sprays. No site-specific scanned crown, individual leaf distribution, measured bark, or current season claim. Existing measured/yew trees untouched.'}
(P/'plane_context_selection_cp31.json').write_text(json.dumps(j,indent=2)+'\n');print(len(records),len(rejected),np.median([q['aerial_5m_green_fraction_diagnostic']for q in records]),np.quantile([q['inferred_crown_radius_m']for q in records],[0,.5,1]))
