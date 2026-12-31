"""CP91 bounded roof solid source mesh preparation. No Blender/network.
Native integer cell union first (no run seam/tiny sliver), transform all
actual source union boundary vertices using official L93 semantics, clip
to original mapped footprint, preserve actual low-cell depression.
No contour smoothing/extension beyond source footprint.
"""
import pathlib,gzip,json,hashlib,subprocess,sys,math,numpy as np
import shapely
from shapely.geometry import Polygon,box,Point
from shapely.geometry.polygon import orient
from shapely.ops import unary_union
from shapely import constrained_delaunay_triangles,get_parts
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
sys.path.insert(0,str(R/'src'));from acquire_terrain import to_xy
import terrace_cp2 as TC
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
Q=D/'left_palace_mns_tier_fit_cp91.json';assert sha(Q)=='1925a80e59b14163f6148675850759c0d86b34fc4134f58793c28383ce876b68'
A=F/'left_palace_native_preflight_cp91.json.gz';assert sha(A)=='41030f10e606aa41c267a12c791cc40b32e3ab03b5ad8fd8d57fcd5d3ea781b1'
T=json.load(open(Q));J=json.load(gzip.open(A))
P=Polygon(T['source_polygon_world_xy_m']);assert P.is_valid
def poly_parts(g):
 return [p for p in get_parts(g)if p.geom_type=='Polygon' and p.area>1e-8] if not g.is_empty else []
def coords(rc):
 raw=subprocess.check_output(['gdaltransform','-s_srs','EPSG:2154','-t_srs','EPSG:4326'],input=''.join(f'{647716.75+.5*i:.9f} {6862712.75-.5*j:.9f}\n' for i,j in rc).encode()).decode()
 return [to_xy(*map(float,l.split()[:2]))for l in raw.splitlines()]
def make_poly(k):
 n=unary_union([box(r['columns_half_open'][0],r['row'],r['columns_half_open'][1],r['row']+1)for r in T[k]['native_runs']])
 assert n.area==T[k]['selected_cells'],(k,n.area)
 # Actual digital native cells, no source extrapolation. Use each native
 # pixel edge vertex; mathematical nonlinearity over .5m negligible,
 # but transform all original boundary points, never relabel the TIFF.
 p=[]
 for g in poly_parts(n):
  ro=[list(g.exterior.coords)]+[list(r.coords)for r in g.interiors]
  # Shared boundaries must have the exact same native .5m edge
  # vertices before nonlinear local conversion. A long transformed chord
  # versus individual neighboring segments caused a 7.015e-9m2 sliver
  # and original strict covers gate failed. Densify only existing native
  # edges, no buffer/offset or source extrapolation.
  def dense(r):
   out=[]
   for a,b in zip(r,r[1:]):
    n=int(max(abs(a[0]-b[0]),abs(a[1]-b[1])));assert n>=1
    out.extend([(a[0]+(b[0]-a[0])*i/n,a[1]+(b[1]-a[1])*i/n)for i in range(n)])
   return out+[out[0]]
  q=[coords(dense(r))for r in ro];p.append(Polygon(q[0],q[1:]))
 raw=unary_union(p);assert raw.is_valid
 clip=raw.intersection(P);assert clip.is_valid
 return raw,clip
mr,m=make_poly('intermediate');ur,u=make_poly('upper')
# upper source cells are subset of mid. Numerical boundary transforms can
# produce millimetric slivers due local projection; explicitly clip to mid
# and quantify, no outward fill. Interior inferred upper sides join mid.
u0=u;assert m.covers(u) and u.difference(m).is_empty;u=u.intersection(m)
assert u.is_valid and m.covers(u)
assert ur.area-u.area<2.0 and mr.area-m.area<5.0
protect=J['source_cell_actual_supports']['protected_lower']['rows']
assert len(protect)==876 and all(not m.covers(Point(q['xy_m'])) and not u.covers(Point(q['xy_m']))for q in protect)
for k,poly in [('intermediate',m),('upper',u)]:
 rows=J['source_cell_actual_supports'][k]['rows']
 assert len(rows)==T[k]['selected_cells']
 assert all(q['hit']['object']=='roof' and 49.5<=q['hit']['xyz_m'][2]<=50.05 for q in rows)
 assert all(poly.buffer(1e-6).covers(Point(q['xy_m']))for q in rows),(k,sum(poly.buffer(1e-6).covers(Point(q['xy_m']))for q in rows))
for p in T['intermediate']['held_actual_probes']:assert m.covers(Point(p['xy_m']))and not u.covers(Point(p['xy_m']))
for p in T['upper']['held_actual_probes']:assert u.covers(Point(p['xy_m']))
def zfit(f,p):
 s,c=TC.station(p);a=f['coeff_rel_z_at_s_minus55_c_minus50'];return float(a[0]+a[1]*(s+55)+a[2]*(c+50))
def solid(g,top,lower,name):
 # exact constrained top+bottom triangles, all rings closed, weld
 # coordinate equality across triangulation and side walls.
 v=[];f=[];mi=[];keys={}
 def vid(p,z):
  key=(round(float(p[0]),8),round(float(p[1]),8),round(float(z),8))
  if key not in keys:keys[key]=len(v);v.append(list(key))
  return keys[key]
 def cap(p,path,rev,material):
  ids=[vid(q,path(q))for q in p]
  f.append(ids[::-1]if rev else ids);mi.append(material)
 for q in poly_parts(g):
  q=orient(q,sign=1)
  tt=[p for p in get_parts(constrained_delaunay_triangles(q))if p.geom_type=='Polygon'and p.area>1e-10]
  assert abs(sum(p.area for p in tt)-q.area)<1e-6*max(1,q.area)
  for p in tt:
   p=orient(p,sign=1);vv=list(p.exterior.coords)[:-1];assert len(vv)==3 and q.buffer(1e-8).covers(p)
   cap(vv,top,False,0);cap(vv,lower,True,0)
  for ring in [q.exterior]+list(q.interiors):
   pts=list(ring.coords)
   for a,b in zip(pts,pts[1:]):
    assert top(a)-lower(a)>4.0 and top(b)-lower(b)>4.0
    f.append([vid(a,lower(a)),vid(b,lower(b)),vid(b,top(b)),vid(a,top(a))]);mi.append(1)
 # Verify every actual mesh edge appears twice (closed, no interior walls).
 from collections import Counter
 cnt=Counter(tuple(sorted((a,b)))for q in f for a,b in zip(q,q[1:]+q[:1]))
 assert all(n==2 for n in cnt.values()),(name,Counter(cnt.values()))
 return {'name':name,'vertices':v,'faces':f,'material_indices':mi,'vertex_count':len(v),'face_count':len(f),'projected_area_m2':g.area,'components':len(poly_parts(g)),'holes':sum(len(x.interiors)for x in poly_parts(g)),'closed_edge_count':len(cnt)}
mid=lambda p:zfit(T['fits'][1],p);up=lambda p:zfit(T['fits'][2],p)
M=solid(m,mid,lambda p:49.40,'cp91_left_palace_intermediate_source_shell')
U=solid(u,up,lambda p:mid(p)-.03,'cp91_left_palace_upper_source_shell')
O={'source_fit_sha':sha(Q),'source_actual_preflight_sha':sha(A),'source_mapped_polygon_clip_m2':[mr.area-m.area,ur.area-u.area],'upper_mid_contact_overlap_z_m':.03,'old_roof_contact_bottom_z_m':49.40,'source_centers_all_inside':5912,'all_protected_lower_centers_outside':876,'solids':[M,U],'limits':'Original generic building roof remains unmodified; intermediate shell begins 49.40m inside source-associated prior roof at 49.55–50.02m; upper connects to intermediate by .03m overlap. Broad horizontal levels source constrained; vertical stone fascia illustrative inferred between actual levels, generic zinc top and weathered limestone sides; .5m raster footprint uncertainty and unknown acquisition epoch. No inferred thin rim, court plan/use, rooftop access or protected ornament.'}
with gzip.open(D/'left_palace_source_solids_cp91.json.gz','wt') as f:json.dump(O,f,separators=(',',':'))
print('PASS source solids',[(x['name'],x['vertex_count'],x['face_count'],x['projected_area_m2'],x['components'],x['holes'],x['closed_edge_count'])for x in (M,U)],flush=True)
print('PASS all 5912 source centers,876 protected, source footprint clipping',O['source_mapped_polygon_clip_m2'],flush=True)
