"""CP105 source-only bounded orthophoto epoch acquisition for actual foreground.
No image placement/render. Two independent dated imagery layers, total2MB cap.
Exact projected bounds fixed from CP104 native ground footprint; request
0.2m local sample, not a claim of source native resolution or registration."""
import pathlib,json,urllib.parse,urllib.request,hashlib,argparse
from acquire_terrain import to_geo
from PIL import Image
from io import BytesIO
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';REF=R/'references'
A=argparse.ArgumentParser();A.add_argument('--acquire',action='store_true');args=A.parse_args()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
p=F/'west_pavilion_native_identity_cp102.json.gz'
assert sha(p)=='a4086ac6e780db7dc442d01157cc05207d6e33491f0bd71ff4c040b8a44a4c06'
# Ground hits x[-488.525,-428.658], y[389.246,428.271]. Same CP104 frozen region.
lo=(-492,386);hi=(-425,432);wh=(335,230)
west,south=to_geo(*lo);east,north=to_geo(*hi)
out=[];total=0
for year in ('2016-2020','2021-2023'):
 q={'SERVICE':'WMS','VERSION':'1.3.0','REQUEST':'GetMap','LAYERS':'ORTHOIMAGERY.ORTHOPHOTOS'+year,'STYLES':'','CRS':'CRS:84','BBOX':','.join(map(str,(west,south,east,north))),'WIDTH':str(wh[0]),'HEIGHT':str(wh[1]),'FORMAT':'image/jpeg'}
 url='https://data.geopf.fr/wms-r/wms?'+urllib.parse.urlencode(q);file=f'visible_palace_ground_ortho_{year}_cp105.jpg'
 rec={'layer_epoch_range':year,'url':url,'archive':file,'bbox_lonlat':[west,south,east,north],'bounds_xy_m':[*lo,*hi],'size_px':wh,'sample_spacing_m':.2,'license':'IGN BD ORTHO Licence Ouverte 2.0, source-reference only; no image embedding.'}
 if args.acquire:
  with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'ExploreParis bounded public source paving audit'}),timeout=35)as response:
   b=response.read(2_000_001-total);typ=response.headers.get_content_type()
  assert typ=='image/jpeg' and total+len(b)<=2_000_000 and b[:2]==b'\xff\xd8'
  im=Image.open(BytesIO(b));assert im.size==wh;im.verify()
  (REF/file).write_bytes(b);rec['sha256']=hashlib.sha256(b).hexdigest();rec['bytes']=len(b);total+=len(b)
 out.append(rec)
O={'source_CP102_sha256':sha(p),'fixed_native_ground_hits':461,'translated_native_ground_hits':438,'native_ground_already_source_grade_CP104':True,'epoch_crops':out,'combined_max_bytes':2000000,'combined_downloaded_bytes':total,'official_material_source':'OPPIC 2017 https://www.oppic.fr/IMG/pdf/170915-chaillot-fiche_technique_palais_oppic_parvis_et_theatre.pdf#page=3 identifies stone paving and separately asphalt waterproofing for lower Joseph Wresinski esplanade, not exact visual joint pattern or all upper surfaces.','qualification_frozen':'Before any material/geometry candidate establish exact geographic surface identity by mapped static ground controls independent of image pattern, no roof-edge parallax used as ground control. Register both epochs with >=6 spatially separated permanent ground-level features, >=4 train and >=2 held, held max .6m, no transient events, people, shadows or vegetation as controls. Source support must show coherent same-site paving pattern in both epochs within 1m geometric tolerance, or two independent same-location documentary ground photographs for visible joint material features only. Compare exact 899 actual ray XY to supported area; >=200 each view for broad change. No extrapolation beyond matched ground polygon, no upper patterned pavement transferred to adjoining lower terrace. Native source plan/actual first hit separate preflight before change.','limits':'Crop requested 20cm spacing not guaranteed native GSD or geodetic accuracy; independent imagery layers may be reused flight epochs, not independent survey. Official material documents only source semantic context. No scene mutation.'}
if args.acquire:(F/'visible_palace_ground_ortho_source_cp105.json').write_text(json.dumps(O,indent=2)+'\n')
print(json.dumps(O,indent=2),flush=True)
