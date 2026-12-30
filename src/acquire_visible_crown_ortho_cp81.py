"""CP81 optional source-only independent higher-resolution aerial corroboration.
Frozen candidates rejected solely by coarse aerial context, not ambiguous
identities, existing trees, height conflict, or other rejected reasons.
Default is metadata plan only, no network. --acquire explicit later.
"""
import pathlib,json,urllib.parse,urllib.request,hashlib,math,argparse
from acquire_terrain import to_geo
from PIL import Image
from io import BytesIO
R=pathlib.Path(__file__).resolve().parents[1] if '__file__'in globals()and __file__!='<stdin>' else pathlib.Path('.');F=R/'proof';REF=R/'references'
A=argparse.ArgumentParser();A.add_argument('--acquire',action='store_true');args=A.parse_args()
P=F/'distal_crown_source_association_cp79.json';assert hashlib.sha256(P.read_bytes()).hexdigest()=='3f22e436d866b3d3ea6c0edc045dea42a135a2f6339d59b8a540593291255df6'
Q=json.load(open(P));sel=[q for q in Q['rejected']if q['rejections']==['coarse aerial crown context insufficient']and q['actual_visible_hit_count']>=3];assert len(sel)==12 and sum(q['actual_visible_hit_count']for q in sel)==117
# Whole bounded region, not a crop/threshold tuned to one candidate.
lo=[math.floor(min(q['municipal_xy_m'][i]for q in sel)-10)for i in range(2)];hi=[math.ceil(max(q['municipal_xy_m'][i]for q in sel)+10)for i in range(2)];wh=[math.ceil((hi[i]-lo[i])/.15)for i in range(2)];assert max(wh)<=1300
west,south=to_geo(*lo);east,north=to_geo(*hi);out=[]
for year in ('2016-2020','2021-2023'):
 q={'SERVICE':'WMS','VERSION':'1.3.0','REQUEST':'GetMap','LAYERS':'ORTHOIMAGERY.ORTHOPHOTOS'+year,'STYLES':'','CRS':'CRS:84','BBOX':','.join(map(str,(west,south,east,north))),'WIDTH':str(wh[0]),'HEIGHT':str(wh[1]),'FORMAT':'image/jpeg'};url='https://data.geopf.fr/wms-r/wms?'+urllib.parse.urlencode(q);file=f'visible_crown_ortho_{year}_cp81.jpg';rec={'source_epoch_layer':year,'file':file,'url':url,'bounds_xy_m':[*lo,*hi],'bbox_lonlat':[west,south,east,north],'size_px':wh,'max_bytes_per_crop':2000000,'license':'IGN BD ORTHO Licence Ouverte 2.0; same verified public WMS as CP63; interpretation only, no rendered pixels.'}
 if args.acquire:
  with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'ExploreParis bounded source tree context reference'}),timeout=35)as response:
   b=response.read(2_000_001);typ=response.headers.get_content_type()
  assert typ=='image/jpeg' and len(b)<=2_000_000 and b[:2]==b'\xff\xd8';im=Image.open(BytesIO(b));assert im.size==tuple(wh)
  (REF/file).write_bytes(b);rec['archive_sha256']=hashlib.sha256(b).hexdigest();rec['archive_bytes']=len(b)
 out.append(rec)
O={'source_CP79_association_sha256':hashlib.sha256(P.read_bytes()).hexdigest(),'frozen_candidate_count':len(sel),'frozen_actual_raw_hit_count':117,'frozen_candidates':[{'municipal_id':q['municipal_id'],'osm_id':q['osm_id'],'municipal_xy_m':q['municipal_xy_m'],'source_height_m':q['source_height_m'],'old_coarse_green_fraction':q['aerial_green_fraction_diagnostic'],'actual_raw_hit_count':q['actual_visible_hit_count']}for q in sel],'epoch_requests':out,'qualification_predeclared':'Both independent epoch layers must be valid, sufficiently registered using static non-tree feature agreement, and same exact source tree centered physical disk sample radius max(1.2,min(3.5,h*.22)), spacing .5m, green channel > red*1.05 and > blue*1.06, fraction >=.18 in EACH epoch; no threshold lowering. Require independent actual visually tree-like local source canopy context, no transient roof or source identity disagreement. Green fraction alone is contextual and not exact canopy shape/diameter or albedo. Keep source rejected if epoch invalid, no leaf-on context, or registration ambiguous.','limits':'Source query plan only unless explicit --acquire. Requested15cm is not necessarily native resolution or source position accuracy. No new source identity selected, no geometry/render or image embedding.'}
if args.acquire:(F/'visible_crown_ortho_epochs_cp81.json').write_text(json.dumps(O,indent=2)+'\n')
print(json.dumps(O,separators=(',',':')))
