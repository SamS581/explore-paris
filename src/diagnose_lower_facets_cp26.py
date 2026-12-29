"""CP25 translated normal-eye lower foreground source-only ray audit.
Nearest known source intersection is diagnostic, not actual framebuffer IDs.
Retain raw class2 source and all previous selected geometry unchanged."""
import json,pathlib,numpy as np
from scipy.spatial import cKDTree
import terrace_cp2 as TC
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';P=R/'proof'
cam=next(c for c in json.load(open(P/'scene_audit_cp25.json'))['camera_checks'] if c['name']=='lower_a_translate2m')
o=np.array(cam['position_m']);d=np.array(cam['target_m'])-o;d/=np.linalg.norm(d);right=np.cross(d,[0,0,1]);right/=np.linalg.norm(right);up=np.cross(right,d)
a=np.load(D/'lidar_joined_ground_cp8.npz');v=a['vertices'];f=np.concatenate([a['faces'],np.load(D/'adaptive_ground_gap_faces_cp9.npz')['faces']])
t=v[f];m=np.all(t[:,:,:2].min(1)<o[:2]+90,1)&np.all(t[:,:,:2].max(1)>o[:2]-90,1);t=t[m].astype(float);F=f[m]
l=np.load(D/'lidar_trocadero_crop_cp5_05m_open.npz');g=l['local_xyz_m'][l['classification']==2];tree=cKDTree(g[:,:2])
e1=t[:,1]-t[:,0];e2=t[:,2]-t[:,0];norm=np.cross(e1,e2);slope=np.linalg.norm(norm[:,:2],axis=1)/np.maximum(abs(norm[:,2]),1e-12)
records=[]
for y in (265,280,295,310,325,340,355):
 for x in (35,90,145,200,255,310,365,420,475,530,585,630):
  r=d+right*((x+.5-320)*36/640/27)+up*((180-y-.5)*36/640/27);r/=np.linalg.norm(r)
  h=np.cross(r,e2);aa=(e1*h).sum(1);good=abs(aa)>1e-9;q0=np.zeros(len(t));q0[good]=1/aa[good];ss=o-t[:,0];u=(ss*h).sum(1)*q0;q=np.cross(ss,e1);w=(r*q).sum(1)*q0;dd=(e2*q).sum(1)*q0;ok=good&(u>=-1e-6)&(w>=-1e-6)&(u+w<=1+1e-6)&(dd>0)
  hit=None
  if ok.any():
   i=int(np.argmin(np.where(ok,dd,np.inf)));pt=o+r*dd[i];near=g[tree.query_ball_point(pt[:2],.8)];st,cr=TC.station(pt[:2]);hit={'xyz_m':pt.tolist(),'station_cross_m':[st,cr],'source_depth_m':float(dd[i]),'slope':float(slope[i]),'source_triangle_vertex_ids':F[i].tolist(),'source_triangle_height_span_m':float(np.ptp(t[i,:,2])),'source_ground_returns_within_.8m':len(near),'source_local_height_quantiles_m':np.quantile(near[:,2],[0,.25,.50,.75,1]).tolist() if len(near) else None}
  records.append({'pixel_xy':[x,y],'source_terrain':hit})
H=[r['source_terrain']for r in records if r['source_terrain']]
j={'camera':cam,'ray_count':len(records),'source_ground_hits':len(H),'source_slopes_over_.5':sum(h['slope']>.5 for h in H),'records':records,'limits':'Measured ground source geometry only; nearest source triangle does not guarantee visible surface due other render meshes. Slopes alone not errors. Diagnostic, no changes.'}
(P/'lower_facets_source_rays_cp26.json').write_text(json.dumps(j,indent=2)+'\n')
for r in records:
 h=r['source_terrain'];print(r['pixel_xy'], np.round(h['station_cross_m'],2) if h else 'none', round(h['slope'],2)if h else '',round(h['source_triangle_height_span_m'],2)if h else '', np.round(h['source_local_height_quantiles_m'],2) if h and h['source_local_height_quantiles_m'] else '')
print('total',len(H),j['source_slopes_over_.5'])
