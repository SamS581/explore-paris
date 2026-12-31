"""CP106 distinct larger context to qualify CP105 unregistered upper parvis.
Frozen official municipal ground corner group candidates and train/holdout,
not target motif corners. No source selection from this acquisition alone."""
import pathlib,json,gzip,urllib.parse,urllib.request,hashlib,argparse
from acquire_terrain import to_geo,to_xy
from PIL import Image
from io import BytesIO
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof';REF=R/'references'
A=argparse.ArgumentParser();A.add_argument('--acquire',action='store_true');args=A.parse_args()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def gitblob(p):
 q=p.read_bytes();return hashlib.sha1(b'blob '+str(len(q)).encode()+b'\0'+q).hexdigest()
m=D/'upper_survey_walls_cp21.json.gz';assert gitblob(m)=='bd88974acc1190a168d884fcaeffa0de92422085'
data=json.load(gzip.open(m,'rt'));lookup={r['objectid']:r for r in data['records']}
# Distinct ground features, not arbitrary component points along a line.
# All are merely candidates until actually identifiable in both crops.
# Ground edge endpoints accepted only when actual permanent ground corner
# evident from imagery, not where the wall/roof top/shadow projects.
groups=[
 (4429797,4,'train','west boundary permanent ground junction; may be shadowed'),
 (4395256,1,'held','southwest stepped enclosure ground corner; may be obscured'),
 (4705100,1,'train','south stair/retaining border junction'),
 (4710223,0,'held','south outer stair boundary ground endpoint if actual corner identifiable'),
 (4275203,1,'train','north boundary angular ground corner'),
 (4387047,4,'held','north-east angular stair ground corner'),
 (4445403,2,'train','east rectangular enclosure ground corner; not target motif'),
 (4653063,2,'held','east northward L-shaped mapped ground enclosure corner'),
 (4249594,1,'train','far east stair border ground junction, may be obscured'),
 (4441517,1,'held','far east boundary ground endpoint only if actual distinct corner')]
C=[]
for oid,ix,split,why in groups:
 r=lookup[oid];g=r['geo_shape']['geometry'];assert g['type']=='LineString'
 xy=to_xy(*g['coordinates'][ix][:2]);C.append({'objectid':oid,'native_vertex_index':ix,'split':split,'source_xy_m':xy,'hypothesis':why,'eligible_only_if_both_epochs_show_ground_level_same_permanent_corner':True})
assert len(C)==10
# Expand around exact original target and surrounding source controls, not
# around image features; same epoch layers and requested native 0.20m.
lo=(-520,355);hi=(-355,495);wh=(825,700)
west,south=to_geo(*lo);east,north=to_geo(*hi);out=[];total=0
for year in ('2016-2020','2021-2023'):
 q={'SERVICE':'WMS','VERSION':'1.3.0','REQUEST':'GetMap','LAYERS':'ORTHOIMAGERY.ORTHOPHOTOS'+year,'STYLES':'','CRS':'CRS:84','BBOX':','.join(map(str,(west,south,east,north))),'WIDTH':str(wh[0]),'HEIGHT':str(wh[1]),'FORMAT':'image/jpeg'}
 url='https://data.geopf.fr/wms-r/wms?'+urllib.parse.urlencode(q);file=f'visible_palace_ground_context_ortho_{year}_cp106.jpg'
 rec={'layer_epoch_range':year,'url':url,'archive':file,'bbox_lonlat':[west,south,east,north],'bounds_xy_m':[*lo,*hi],'size_px':wh,'requested_spacing_m':.2,'license':'IGN BD ORTHO Licence Ouverte 2.0, source reference only'}
 if args.acquire:
  with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'ExploreParis bounded independent ground registration context'}),timeout=35)as response:
   b=response.read(2_000_001-total);typ=response.headers.get_content_type()
  assert typ=='image/jpeg' and total+len(b)<=2_000_000 and b[:2]==b'\xff\xd8'
  im=Image.open(BytesIO(b));assert im.size==wh;im.verify();(REF/file).write_bytes(b)
  rec['sha256']=hashlib.sha256(b).hexdigest();rec['bytes']=len(b);total+=len(b)
 out.append(rec)
O={'original_CP105_registration_rejected':True,'source_municipal_wall_blob':gitblob(m),'predeclared_ground_controls':C,'epoch_crops':out,'combined_max_bytes':2000000,'combined_downloaded_bytes':total,'registration_gate':'Require ≥4 train and ≥2 held, distinct spatially separated static ground features unambiguous in BOTH epochs. Verify same ground-level feature, exclude roof projection, shadows, pixels obscured by transient structure, vegetation, unidentifiable endpoints, and target diamonds. Translation-only alignment per epoch to surveyed source because same fixed georeferenced service; holdout worst Euclidean residual ≤0.60m EACH epoch; train max .60m too. Require convex hull of qualified controls contains both target motif centers (approx original crop image locations fixed before expansion; numeric map points -436.6,424.4 and -448.4,412.4); no extrapolation. If any requirement fails, reject, no retry or lower threshold. Then only persistent independently observed source motif boundary agreement <=1m and mapped OSM upper parvis scope >=200 actual hits each; no image overlay.','limits':'Control candidates are official plan wall/ground junction hypotheses, not guaranteed visible or exact imagery feature; visual eligibility and source semantics must be verified. Requested pixel scale is not guaranteed native GSD, no independent survey assertion. No scene changes.'}
if args.acquire:(F/'visible_palace_ground_context_source_cp106.json').write_text(json.dumps(O,indent=2)+'\n')
print(json.dumps(O,indent=2),flush=True)
