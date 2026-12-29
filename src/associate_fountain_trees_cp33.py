"""Newly available CP8 classified vegetation outside original CP5 tree crop.
Associate only mutually matched municipal+OSM positions, nearest source
canopy points and independent original blocked source checks. No unassigned
voxel interpreted as tree, no inferred unsupported crowd/event vegetation."""
import gzip,json,pathlib,numpy as np
from scipy.spatial import cKDTree
from acquire_terrain import to_xy
from shapely.geometry import Point,Polygon
from PIL import Image
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';P=R/'proof'
A=np.load(D/'lidar_fountain_crop_cp8_05m_open.npz');V=A['local_xyz_m'][A['classification']==5].astype(float);G=A['local_xyz_m'][A['classification']==2].astype(float);GT=cKDTree(G[:,:2]);bb=np.array([G[:,:2].min(0),G[:,:2].max(0)])
old=np.load(D/'lidar_trocadero_crop_cp5_05m_open.npz');ob=np.array([old['local_xyz_m'][:,:2].min(0),old['local_xyz_m'][:,:2].max(0)])
I=json.load(gzip.open(D/'paris_tree_inventory_cp5_odbl.json.gz','rt'));M=[r for r in I['records']if r.get('geo_point_2d') and (r.get('hauteurenm')or 0)>0 and(r.get('circonferenceencm')or 0)>0];p=np.array([to_xy(r['geo_point_2d']['lon'],r['geo_point_2d']['lat'])for r in M])
OS=json.load(gzip.open(D/'osm_extract_odbl.json.gz','rt'));oq=np.array([r['xy_m']for r in OS['trees']]);OT=cKDTree(oq);mt=cKDTree(p)
nearest=mt.query(V[:,:2],k=2);nd,ni=nearest
exists={t['idbase']for t in json.load(gzip.open(D/'measured_vegetation_pilot_cp5.json.gz','rt'))['trees']}
O=json.load(open(D/'ortho_ign_meta.json'));im=np.asarray(Image.open(D/'ortho_ign_open.jpg').convert('RGB')).astype(float);H,W=im.shape[:2];x0,y0,x1,y1=O['bounds_xy_m']
out=[];rejected=[]
for i in np.flatnonzero(np.all(p>=bb[0],1)&np.all(p<=bb[1],1)&~(np.all(p>=ob[0],1)&np.all(p<=ob[1],1))):
 r=M[i];x,y=p[i];h=r['hauteurenm'];cc=r['circonferenceencm'];dd,jj=OT.query([x,y],k=2);od=OS['trees'][jj[0]]
 back=mt.query(oq[jj[0]],k=2);reasons=[]
 if r['idbase']in exists:reasons.append('original tree component exists')
 if dd[0]>2 or dd[1]-dd[0]<.50 or back[1][0]!=i or back[0][1]-back[0][0]<.5:reasons.append('ambiguous position match')
 gd,gi=GT.query([x,y],k=8);z=float(np.median(G[gi,2]))
 if gd[0]>.75:reasons.append('ground support too distant')
 lim=min(8,max(1.5,h*.47))
 # additional near neighbor margin protects crown association in close rows.
 mask=(ni[:,0]==i)&(nd[:,0]<lim)&(nd[:,1]-nd[:,0]>.25)&(V[:,2]>z+.7)&(V[:,2]<z+h*1.5)
 q=V[mask];data={'municipal_id':r['idbase'],'municipal_xy_m':[x,y],'osm_id':od['source'],'osm_xy_m':od['xy_m'],'position_agreement_m':float(dd[0]),'source_genus':r['genre'],'source_species':r['espece'],'source_height_m':h,'source_circumference_cm':cc,'source_ground_z_m':z,'ground_nearest_m':float(gd[0]),'unambiguous_class5_points':len(q)}
 if len(q)<35:reasons.append('too few associated high-veg returns')
 else:
  # reserve whole 0.7m spatial XY blocks; envelope learned from remaining
  # observed voxels only, held support not fitted.
  cells=np.floor(q[:,:2]/.7).astype(int);held=(cells[:,0]+3*cells[:,1])%4==0;t=q[~held];Hq=q[held]
  if len(t)<22 or len(Hq)<8:reasons.append('too few spatial heldouts')
  else:
   lo,hi=np.quantile(t,[.05,.95],axis=0);cent=(lo+hi)/2;radius=(hi-lo)/2;top=float(np.quantile(t[:,2],.98)-z)
   outside=np.maximum(abs(Hq-cent)-radius,0);support=np.linalg.norm(outside,axis=1)
   if top<.45*h or top>1.5*h:reasons.append('source crown height inconsistent')
   if min(radius[:2])<.4 or np.linalg.norm(cent[:2]-np.array([x,y]))>lim*.85:reasons.append('source envelope insufficient or displaced')
   if np.mean(support<.65)<.85:reasons.append('withheld occupancy lies outside source envelope')
   data.update({'train_points':len(t),'spatial_held_points':len(Hq),'canopy_05_95_bounds_m':[lo.tolist(),hi.tolist()],'canopy_top_above_source_ground_m':top,'held_points_within_.65m_envelope_fraction':float(np.mean(support<.65)),'held_envelope_distance_p90_m':float(np.quantile(support,.9))})
 # coarse independent green/color context around nominal location (not classifier)
 rx=max(1.4,min(3.0,h*.23));xx,yy=np.meshgrid(np.arange(x-rx,x+rx,.5),np.arange(y-rx,y+rx,.5));pts=np.c_[xx.ravel(),yy.ravel()];pts=pts[np.linalg.norm(pts-[x,y],axis=1)<rx]
 a=((pts[:,0]-x0)/(x1-x0)*W).astype(int);b=((y1-pts[:,1])/(y1-y0)*H).astype(int);col=im[b,a];green=(col[:,1]>col[:,0]*1.05)&(col[:,1]>col[:,2]*1.06);frac=float(green.mean());data['coarse_aerial_green_fraction_diagnostic']=frac
 if frac<.18:reasons.append('coarse aerial context ambiguous/low vegetation corroboration')
 if reasons:rejected.append({**data,'reasons':reasons})
 else:out.append(data)
j={'source':'IGN CP8 class5 sample crop, City of Paris ODbL tree inventory and OSM tree point mutual match; IGN open aerial context check; original measured CP5 trees excluded.','qualified_count':len(out),'rejected_count':len(rejected),'qualified':out,'rejected':rejected,'limits':'Source high-vegetation classification and spatial association provisional; held points are same flight spatial blocks, not independent exact individual crown surface. No unassigned points, no tree source claims from ambiguous temporary event. No actual rendering yet.'}
(P/'fountain_tree_association_cp33.json').write_text(json.dumps(j,indent=2)+'\n')
print('QUALIFIED',len(out))
for q in out:print(q['municipal_id'],q['source_genus'],q['source_height_m'],q['unambiguous_class5_points'],q['spatial_held_points'],round(q['held_points_within_.65m_envelope_fraction'],2),round(q['coarse_aerial_green_fraction_diagnostic'],2))
for q in rejected:print('reject',q['municipal_id'],q['source_genus'],q['unambiguous_class5_points'],q['reasons'])
